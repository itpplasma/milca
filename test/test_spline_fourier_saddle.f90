program test_spline_fourier_saddle
    ! A known saddle: the circular tokamak of
    ! examples/nested-equilibrium/spline-fourier-saddle.nml, iota = -2 on every
    ! surface with a pressure gradient. With toroidal modes the axisymmetric
    ! equilibrium stays stationary (the energy is invariant under rotation in
    ! phi, so its gradient there has no n /= 0 part) and has negative
    ! directions. Checks:
    ! - the minimiser stops with SF_NO_MINIMUM and k > 0 negative directions;
    ! - with the soft modes held at zero (sf_smooth_solve) the result is the axisymmetric
    !   equilibrium (W of the map without toroidal modes) with k negative directions;
    ! - k equals the count of negative eigenvalues of the dense reduced
    !   Hessian A - B C^-1 B^T over the free coefficients (LAPACK dsyev), an
    !   oracle independent of the LDL^T inertia.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_profiles, &
        sf_map_set_boundary, sf_map_initial, sf_map_centroid_axis, sf_map_solve, &
        sf_map_report_t, sf_map_hessian, sf_map_dof, SF_OK, &
        SF_NO_MINIMUM, SF_R, SF_Z
    use milca_spline_fourier_smooth, only: sf_smooth_solve
    use milca_toroidal_profile, only: toroidal_profile_t
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4e-7_dp*pi
    type(sf_map_t) :: map, axisymmetric
    type(sf_map_report_t) :: report
    real(dp) :: w0
    integer :: status, k, dense
    logical :: ok
    ok = .true.
    call setup(map, 0)
    call sf_map_solve(map, 1e-10_dp, 100, report, status)
    w0 = report%energy; axisymmetric = map
    print '(a,i0,a,i0,es24.15)', 'axisymmetric minimiser: status ', status, &
        ', negative directions ', report%negative, w0
    ok = ok .and. status == SF_OK .and. report%negative == 0
    call setup(map, 2)
    call sf_map_solve(map, 1e-10_dp, 100, report, status)
    print '(a,i0,a,i0)', 'minimiser with toroidal modes: status ', status, &
        ', negative directions ', report%negative
    ok = ok .and. status == SF_NO_MINIMUM .and. report%negative > 0
    call setup(map, 2)
    map%y(:map%nbasis - 1, :, :) = 0
    do k = 1, axisymmetric%nmode
        map%y(:, findloc(map%m == axisymmetric%m(k) .and. map%n == 0, .true., 1), :) = &
            axisymmetric%y(:, k, :)
    end do
    call sf_smooth_solve(map, 1e-10_dp, 50, report, status)
    k = report%negative
    dense = dense_negative(map)
    print '(a,i0,a,i0,a,i0,a,es10.2)', 'smooth solve: status ', status, &
        ', negative directions ', k, ' (dense eigenvalues ', dense, '), W/W_axisymmetric - 1 ', &
        report%energy/w0 - 1
    ok = ok .and. status == SF_OK .and. k > 0 .and. k == dense .and. report%inertia_reliable
    ok = ok .and. abs(report%energy/w0 - 1) < 1e-12_dp
    if (.not. ok) error stop 'FAIL spline-Fourier saddle'
    print '(a)', 'PASS spline-Fourier saddle'
contains

    subroutine setup(map, ntor)
        type(sf_map_t), intent(out) :: map
        integer, intent(in) :: ntor
        type(toroidal_profile_t) :: profile
        real(dp) :: boundary(4, 0:0, 0:1), raxis(0:ntor), zaxis(0:ntor)
        integer :: st
        call sf_map_init(map, 1, 4, ntor, 8, 3, 0, 0, 0, st, harmonic=.true.)
        if (st /= SF_OK) error stop 'test_spline_fourier_saddle: init'
        profile%iota = [-2.0_dp]
        profile%pressure = mu0*[1.0e5_dp, -1.0e5_dp]
        call sf_map_set_profiles(map, profile, 1.0_dp)
        boundary = 0
        boundary(1, 0, 0) = 1; boundary(1, 0, 1) = 0.3_dp; boundary(4, 0, 1) = 0.3_dp
        call sf_map_set_boundary(map, boundary, 0, st)
        if (st /= SF_OK) error stop 'test_spline_fourier_saddle: boundary'
        call sf_map_centroid_axis(map, raxis, zaxis)
        call sf_map_initial(map, raxis, zaxis, st)
        if (st /= SF_OK) error stop 'test_spline_fourier_saddle: start'
    end subroutine

    integer function dense_negative(map) result(negatives)
        ! negative eigenvalues of A - B C^-1 B^T over the free R, Z and
        ! lambda coefficients, below 1e-10 of the largest magnitude
        type(sf_map_t), intent(in) :: map
        interface
            subroutine dposv(uplo, n, nrhs, a, lda, b, ldb, info)
                import :: dp
                character, intent(in) :: uplo
                integer, intent(in) :: n, nrhs, lda, ldb
                real(dp), intent(inout) :: a(lda, *), b(ldb, *)
                integer, intent(out) :: info
            end subroutine
            subroutine dsyev(jobz, uplo, n, a, lda, w, work, lwork, info)
                import :: dp
                character, intent(in) :: jobz, uplo
                integer, intent(in) :: n, lda, lwork
                real(dp), intent(inout) :: a(lda, *)
                real(dp), intent(out) :: w(*), work(*)
                integer, intent(out) :: info
            end subroutine
        end interface
        real(dp), allocatable :: ab(:, :), border(:, :), corner(:, :), a(:, :), b(:, :), c(:, :)
        real(dp), allocatable :: cb(:, :), w(:), work(:)
        integer, allocatable :: free(:)
        integer :: n, kd, nf, nl, i, j, slot, kk, f, info
        n = map%nbasis*map%nband*map%nmode
        kd = (map%degree + 1)*map%nband*map%nmode - 1
        allocate (ab(kd + 1, n), border(n, map%nmode), corner(map%nmode, map%nmode))
        call sf_map_hessian(map, ab, .false., border, corner)
        allocate (free(n))
        nf = 0
        do slot = 1, map%nbasis
            do f = SF_R, SF_Z
                do kk = 1, map%nmode
                    if (map%fixed(slot, kk, f)) cycle
                    nf = nf + 1
                    free(nf) = sf_map_dof(map, slot, kk, f)
                end do
            end do
        end do
        nl = map%nmode - 1
        allocate (a(nf, nf), b(nf, nl), c(nl, nl))
        do j = 1, nf
            do i = 1, nf
                if (free(i) >= free(j)) then
                    if (free(i) - free(j) > kd) then
                        a(i, j) = 0
                    else
                        a(i, j) = ab(1 + free(i) - free(j), free(j))
                    end if
                else
                    if (free(j) - free(i) > kd) then
                        a(i, j) = 0
                    else
                        a(i, j) = ab(1 + free(j) - free(i), free(i))
                    end if
                end if
            end do
        end do
        b = border(free(:nf), 2:)
        c = corner(2:, 2:)
        cb = transpose(b)
        call dposv('L', nl, nf, c, nl, cb, nl, info)
        if (info /= 0) error stop 'test_spline_fourier_saddle: H_lambda,lambda not positive definite'
        a = a - matmul(b, cb)
        a = 0.5_dp*(a + transpose(a))
        allocate (w(nf), work(64*nf))
        call dsyev('N', 'L', nf, a, nf, w, work, size(work), info)
        if (info /= 0) error stop 'test_spline_fourier_saddle: dsyev'
        negatives = count(w < -1e-10_dp*maxval(abs(w)))
        print '(a,3es11.3)', 'dense reduced Hessian: two smallest eigenvalues, largest ', &
            w(1:2), maxval(abs(w))
    end function
end program test_spline_fourier_saddle
