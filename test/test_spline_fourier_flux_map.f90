program test_spline_fourier_flux_map
    ! CEMV on the spline-Fourier basis (milca_spline_fourier_flux_map) on the
    ! rotating ellipse of test_spline_fourier_map (nfp 3, mpol 3, ntor 2,
    ! 4 elements, degree 3), chart = the initial map:
    ! 1. the gradient against central differences of W at a generic state;
    ! 2. the Hessian action against central differences of the gradient;
    ! 3. Newton from u = rho e^(i theta) converges, |u| = 1 on the wall, and
    !    the energy agrees with the VMEC-direction spline-Fourier map of the
    !    same resolution (both are upper bounds of the same minimum).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_profiles, &
        sf_map_set_boundary, sf_map_initial, sf_map_solve, sf_map_report_t, SF_OK
    use milca_spline_fourier_flux_map, only: sfu_map_t, sfu_report_t, sfu_init, sfu_start, &
        sfu_energy, sfu_hessian, sfu_solve, sfu_dof, sfu_point, SFU_OK
    use milca_ideal_seed_3d, only: toroidal_profile_t
    implicit none
    type(sf_map_t) :: chart, basis, vmec
    type(sfu_map_t) :: fm
    type(toroidal_profile_t) :: profile
    type(sf_map_report_t) :: vreport
    type(sfu_report_t) :: report
    real(dp) :: bnd(4, -1:1, 0:1), h, wv, wc, sgn
    real(dp), allocatable :: y0(:, :, :)
    integer :: status, failures
    failures = 0
    h = 1e-6_dp
    call sf_map_init(chart, 3, 3, 2, 4, 3, 0, 0, 0, status)
    if (status /= SF_OK) error stop 'init'
    profile%iota = [0.4_dp, 0.05_dp]
    profile%pressure = [1e-3_dp, -2e-3_dp, 1e-3_dp]
    call sf_map_set_profiles(chart, profile, 1.0_dp)
    bnd = 0
    bnd(1, 0, 0) = 5; bnd(1, 0, 1) = 1; bnd(4, 0, 1) = 1
    bnd(1, -1, 1) = 0.3_dp; bnd(4, -1, 1) = -0.3_dp
    call sf_map_set_boundary(chart, bnd, 1, status)
    call sf_map_initial(chart, [5.0_dp, 0.0_dp, 0.0_dp], [0.0_dp, 0.0_dp, 0.0_dp], status)
    vmec = chart
    call sf_map_solve(vmec, 1e-11_dp, 200, vreport, status)
    if (status /= SF_OK) error stop 'VMEC-direction reference'
    wv = vreport%energy
    print '(a,es24.15,a,i0)', 'VMEC-direction spline-Fourier W ', wv, ', Newton ', vreport%iterations
    call sf_map_init(basis, 3, 3, 2, 4, 3, 0, 0, 0, status)
    sgn = psi_sign()
    call sfu_init(fm, basis, chart, profile, 1.0_dp, sgn, status)
    if (status /= SFU_OK) error stop 'sfu_init'
    call sfu_start(fm)
    y0 = fm%y
    call perturb()
    call check_gradient()
    call check_hessian()
    fm%y = y0
    call sfu_solve(fm, 1e-11_dp, 100, report, status)
    wc = report%energy
    print '(a,es24.15,a,i0,a,es10.2)', 'CEMV spline-Fourier W ', wc, ', Newton ', &
        report%iterations, ', |g|/|g0| ', report%gradient/report%initial_gradient
    call verdict('Newton status (0: converged)', real(status, dp), 0.0_dp)
    call verdict('max ||u| - 1| on the wall', wall_defect(), 1e-13_dp)
    call verdict('|W_CEMV/W_VMEC - 1|', abs(wc/wv - 1), 1e-5_dp)
    if (failures > 0) error stop 'CEMV spline-Fourier consistency'
contains
    real(dp) function psi_sign() result(sg)
        ! With tau = Phi'/pi and psi' = iota Phi'/(2 pi) the leaf's field has
        ! the transform of the VMEC-direction map in the counterclockwise
        ! chart. The opposite sign solves the case with -iota: its W is 0.9 %
        ! below the reference, which check 3 would flag.
        sg = 1
    end function

    real(dp) function wall_defect() result(d)
        real(dp) :: u(2), du(2, 3)
        integer :: i, j, st
        d = 0
        do j = 0, 6
            do i = 0, 30
                call sfu_point(fm, 1.0_dp, 0.2_dp*i, 0.1_dp*j, u, du, st)
                d = max(d, abs(norm2(u) - 1))
            end do
        end do
    end function

    subroutine perturb()
        integer :: slot, k, f
        do f = 1, 2
            do k = 1, fm%b%nmode
                do slot = 1, fm%b%nbasis
                    if (.not. fm%fixed(slot, k, f)) fm%y(slot, k, f) = fm%y(slot, k, f) &
                        + 0.01_dp*sin(1.0_dp*slot + 2.0_dp*k + 3.0_dp*f)
                end do
            end do
        end do
    end subroutine

    function direction() result(d)
        real(dp) :: d(fm%b%nbasis, fm%b%nmode, 2)
        integer :: slot, k, f
        do f = 1, 2
            do k = 1, fm%b%nmode
                do slot = 1, fm%b%nbasis
                    d(slot, k, f) = cos(0.7_dp*slot + 1.3_dp*k + 2.1_dp*f)
                end do
            end do
        end do
        where (fm%fixed) d = 0
    end function

    subroutine check_gradient()
        real(dp) :: g(fm%b%nbasis, fm%b%nmode, 2), d(fm%b%nbasis, fm%b%nmode, 2), ys(fm%b%nbasis, &
            fm%b%nmode, 2), w0, wp, wm, w2p, w2m, fd
        ys = fm%y
        d = direction()
        call sfu_energy(fm, w0, status, gradient=g)
        if (status /= SFU_OK) error stop 'perturbed state folds'
        fm%y = ys + h*d; call sfu_energy(fm, wp, status)
        fm%y = ys - h*d; call sfu_energy(fm, wm, status)
        fm%y = ys + 2*h*d; call sfu_energy(fm, w2p, status)
        fm%y = ys - 2*h*d; call sfu_energy(fm, w2m, status)
        fm%y = ys
        fd = (8*(wp - wm) - (w2p - w2m))/(12*h)
        call verdict('gradient against central differences, relative', &
            abs(sum(g*d) - fd)/abs(fd), 1e-8_dp)
    end subroutine

    subroutine check_hessian()
        real(dp), allocatable :: ab(:, :), hv(:), fd(:), dv(:)
        real(dp) :: gp(fm%b%nbasis, fm%b%nmode, 2), gm(fm%b%nbasis, fm%b%nmode, 2)
        real(dp) :: d(fm%b%nbasis, fm%b%nmode, 2), ys(fm%b%nbasis, fm%b%nmode, 2), w
        integer :: n, kd, i, j, slot, k, f
        n = 2*fm%b%nbasis*fm%b%nmode
        kd = (fm%b%degree + 1)*2*fm%b%nmode - 1
        allocate (ab(kd + 1, n), hv(n), fd(n), dv(n))
        ys = fm%y
        d = direction()
        do slot = 1, fm%b%nbasis
            do f = 1, 2
                do k = 1, fm%b%nmode
                    dv(sfu_dof(fm, slot, k, f)) = d(slot, k, f)
                end do
            end do
        end do
        call sfu_hessian(fm, ab)
        hv = 0
        do j = 1, n
            hv(j) = hv(j) + ab(1, j)*dv(j)
            do i = j + 1, min(n, j + kd)
                hv(i) = hv(i) + ab(1 + i - j, j)*dv(j)
                hv(j) = hv(j) + ab(1 + i - j, j)*dv(i)
            end do
        end do
        fm%y = ys + h*d; call sfu_energy(fm, w, status, gradient=gp)
        fm%y = ys - h*d; call sfu_energy(fm, w, status, gradient=gm)
        fm%y = ys
        do slot = 1, fm%b%nbasis
            do f = 1, 2
                do k = 1, fm%b%nmode
                    fd(sfu_dof(fm, slot, k, f)) = (gp(slot, k, f) - gm(slot, k, f))/(2*h)
                end do
            end do
        end do
        ! fixed unknowns carry unit rows and a zero direction
        call verdict('Hessian action against central differences, relative', &
            norm2(hv - fd)/norm2(fd), 1e-6_dp)
    end subroutine

    subroutine verdict(label, value, tolerance)
        character(*), intent(in) :: label
        real(dp), intent(in) :: value, tolerance
        print '(a,es10.2,a,es8.1,a)', '  '//label//': ', value, ' (tolerance ', tolerance, ')'
        if (.not. value <= tolerance) failures = failures + 1
    end subroutine
end program test_spline_fourier_flux_map
