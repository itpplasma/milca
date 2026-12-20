!> GK2's operators d/dz and |d/dz| on the periodically extended chains of
!! linked modes (gk_nl_t option par_fourier and nu_v_kpar): on every chain
!! of n links the extended field exp(i m theta/n), theta running through the
!! links from the left end, is an eigenfunction with eigenvalues i m/n and
!! m/n. Links taken in the wrong order or a wrong segment offset break the
!! continuity of theta and fail the check.
!! usage: test_gk_tube_chain CBC32_EIK
program test_gk_tube_chain
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_eik, only: gk_eik_t, gk_eik_read
    use milca_gk_tube_nonlinear, only: gk_nl_geometry_t, gk_nl_t, gk_nl_init, gk_nl_segment, gk_nl_chain_apply
    implicit none
    integer, parameter :: nz = 32
    real(dp), parameter :: pi = 4*atan(1.0_dp)
    type(gk_eik_t) :: e
    type(gk_nl_geometry_t) :: g
    type(gk_nl_t) :: s
    character(512) :: path
    complex(dp), allocatable :: x(:, :, :, :, :), y(:, :, :, :, :), ref(:, :, :, :, :)
    real(dp) :: th, err(2)
    integer :: st, c, p, k, m, kind, nlong
    call get_command_argument(1, path)
    call gk_eik_read(trim(path), e, st)
    if (st /= 0) error stop 'eik'
    call gk_nl_segment(e, nz + 1, nz, g)
    s%nx = 32; s%ny = 16; s%nv = 4; s%nmu = 2; s%y0 = 10
    s%par_fourier = .true.; s%nu_v_kpar = .true.
    call gk_nl_init(s, g, st)
    if (st /= 0) error stop 'init'
    nlong = maxval(s%ch_n(:s%nchain))
    print '(a, i4, a, i3)', 'chains', s%nchain, '  longest', nlong
    if (nlong < 3) error stop 'FAIL: no chain of three links to test'
    allocate (x, y, ref, mold=s%q)
    err = 0
    do m = 1, 2
        x = 0
        do c = 1, s%nchain
            do p = 0, s%ch_n(c) - 1
                do k = 1, nz
                    th = 2*pi*(k - 1)/nz + 2*pi*p
                    x(:, :, k, s%ch_i(p + 1, c), s%ch_j(c)) = exp(cmplx(0, m*th/s%ch_n(c), dp))
                end do
            end do
        end do
        do kind = 1, 2
            call gk_nl_chain_apply(s, kind, x, y)
            do c = 1, s%nchain
                do p = 1, s%ch_n(c)
                    associate (xs => x(:, :, :, s%ch_i(p, c), s%ch_j(c)), ys => y(:, :, :, s%ch_i(p, c), s%ch_j(c)))
                        if (kind == 1) then
                            err(1) = max(err(1), maxval(abs(ys - (0, 1)*real(m, dp)/s%ch_n(c)*xs)))
                        else
                            err(2) = max(err(2), maxval(abs(ys - real(m, dp)/s%ch_n(c)*xs)))
                        end if
                    end associate
                end do
            end do
        end do
    end do
    print '(a, es10.2, a, es10.2)', 'd/dz error', err(1), '   |d/dz| error', err(2)
    if (any(err > 1e-12_dp)) error stop 'FAIL: chain operators'
end program test_gk_tube_chain
