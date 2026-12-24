program test_vmec_flux_gradient
    ! Derivative of an ideal eigenvalue in the Fourier coefficients of a VMEC
    ! state with two field periods (docs/stability-flux-coordinates.md): one
    ! gradient against the derivative along the changed state itself and against
    ! differences of re-solved eigenvalues, for a change of every coefficient
    ! and for each group of data alone. The ballooning limit on one field line
    ! passes the same checks.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_ideal_flux, only: flux_space_t, flux_space_init
    use milca_ideal_families, only: family_mode_t, family_lowest
    use milca_ideal_flux_gradient, only: flux_gradient_t, flux_eigenvalue_gradient, &
        flux_eigenvalue_jvp
    use milca_local_ballooning, only: ballooning_t, local_ballooning, ballooning_gradient
    use milca_ideal_flux_vmec, only: vmec_flux_t
    use milca_vmec_flux_gradient, only: vmec_gradient_t, vmec_flux_pullback
    use milca_vmec_state, only: vmec_state_set, spline_moments
    implicit none
    integer, parameter :: ns = 21, mn = 5, m(6) = [1, 0, 2, 1, 2, 3], n(6) = [-1, -1, -1, 1, 1, 1]
    character(8), parameter :: groups(6) = [character(8) :: 'R, Z', 'lambda', 'iota', &
        'pressure', 'flux', 'all']
    real(dp), parameter :: xm(mn) = [0, 1, 1, 1, 0], xn(mn) = [0, 0, 2, 2, 2], &
        gam = 5.0_dp/3, h = 2.5e-4_dp
    type :: data_t
        real(dp) :: r(mn, ns) = 0, z(mn, ns) = 0, l(mn, ns) = 0, iota(ns) = 0, p(ns) = 0, &
            flux = 0
    end type data_t
    type(data_t) :: base, change
    type(flux_space_t) :: space
    type(family_mode_t) :: mode
    type(flux_gradient_t) :: points
    type(vmec_gradient_t) :: slope
    type(ballooning_t) :: line
    logical :: local = .false.
    real(dp) :: along, product, fine, coarse, s
    integer :: j, ok
    do j = 1, ns
        s = (j - 1.0_dp)/(ns - 1)
        base%r(:, j) = [3.0_dp, sqrt(s), 0.1_dp*sqrt(s), 0.0_dp, 0.05_dp*(1 - s)]
        base%z(:, j) = [0.0_dp, sqrt(s), -0.1_dp*sqrt(s), 0.0_dp, 0.05_dp*(1 - s)]
        if (j > 1) base%l(4, j) = 0.1_dp*sqrt((j - 1.5_dp)/(ns - 1))
        base%iota(j) = 0.7_dp + 0.5_dp*s
        base%p(j) = 0.05_dp*(1 - s)**2
    end do
    base%flux = -0.5_dp
    call flux_space_init(space, [(j/8.0_dp, j=0, 8)], 3, m, n, 2, 16, 10, ok)
    if (ok /= 0) error stop 'space'
    call family_lowest(space, state(base, .false.), gam, 1.0_dp, 1e-6_dp, mode)
    if (mode%status /= 0) error stop 'mode'
    call flux_eigenvalue_gradient(space, state(base, .false.), gam, 1.0_dp, mode%lambda, &
        mode%x, points, ok)
    if (ok /= 0) error stop 'gradient'
    print '(a,es20.12)', 'eigenvalue', mode%lambda
    call compare()
    local = .true.
    call local_ballooning(state(base, .false.), 0.6_dp, 0.7_dp, 0.4_dp, 12.0_dp, 120, 1.0_dp, &
        line, ok)
    if (ok /= 0) error stop 'field line'
    call ballooning_gradient(state(base, .false.), 0.6_dp, line, 12.0_dp, 120, 1.0_dp, points, ok)
    if (ok /= 0) error stop 'ballooning gradient'
    print '(a,es20.12,es10.2)', 'ballooning gamma^2, defect ', line%gamma2, points%defect
    call compare()
    print '(a)', 'PASS growth-rate gradient in the coefficients of a VMEC state'
contains
    subroutine compare()
        integer :: k
        call vmec_flux_pullback(state(base, .false.), points, slope, ok)
        if (ok /= 0) error stop 'pullback'
        do k = 1, size(groups)
            change = direction(k)
            along = flux_eigenvalue_jvp(points, state(change, .true.))
            product = sum(slope%rmnc*change%r) + sum(slope%zmns*change%z) + sum(slope%lmns*change%l) &
                + dot_product(slope%iota, change%iota) + dot_product(slope%pres, change%p) &
                + slope%phis*change%flux
            coarse = (resolved(2*h) - resolved(-2*h))/(4*h)
            fine = (resolved(h) - resolved(-h))/(2*h)
            fine = fine + (fine - coarse)/3
            print '(a,3es20.12)', groups(k), product, along, fine
            if (abs(product - along) > 1e-11_dp*abs(along)) error stop 'transpose'
            if (abs(product - fine) > 1e-7_dp*abs(fine)) error stop 'difference'
        end do
    end subroutine compare

    function state(d, tangent) result(eq)
        ! The change of a state is a state of the changes at zero density.
        type(data_t), intent(in) :: d
        logical, intent(in) :: tangent
        type(vmec_flux_t) :: eq
        call vmec_state_set(eq%state, 2, xm, xn, d%r, d%z, d%l, 0.0_dp)
        eq%phis = d%flux
        eq%iota = reshape(d%iota, [1, ns]); eq%pres = reshape(d%p, [1, ns])
        allocate (eq%iota_m(1, ns), eq%pres_m(1, ns))
        call spline_moments(eq%state%sf, d%iota, eq%iota_m(1, :))
        call spline_moments(eq%state%sf, d%p, eq%pres_m(1, :))
        if (tangent) eq%density_s = 0
    end function state

    function direction(group) result(d)
        ! Smooth in the radius, with every mode at a size of its own.
        integer, intent(in) :: group
        type(data_t) :: d
        integer :: i, c
        real(dp) :: x, w
        do i = 1, ns
            x = (i - 1.0_dp)/(ns - 1)
            do c = 1, mn
                w = 1; if (xm(c) > 0) w = sqrt(x)
                if (any(group == [1, 6])) d%r(c, i) = w*(0.1_dp*c + 0.2_dp*x)
                if (any(group == [1, 6]) .and. c > 1) d%z(c, i) = w*(0.3_dp - 0.05_dp*c*x)
                if (any(group == [2, 6]) .and. c > 1 .and. i > 1) then
                    if (xm(c) > 0) w = sqrt((i - 1.5_dp)/(ns - 1))
                    d%l(c, i) = w*(0.2_dp + 0.1_dp*c*x)
                end if
            end do
            if (any(group == [3, 6])) d%iota(i) = 0.4_dp - 0.3_dp*x**2
            if (any(group == [4, 6])) d%p(i) = 0.05_dp*(1 - x**2)
        end do
        if (any(group == [5, 6])) d%flux = -0.2_dp
    end function direction

    real(dp) function resolved(step)
        real(dp), intent(in) :: step
        type(family_mode_t) :: moved
        type(ballooning_t) :: bent
        type(data_t) :: d
        d%r = base%r + step*change%r; d%z = base%z + step*change%z
        d%l = base%l + step*change%l; d%iota = base%iota + step*change%iota
        d%p = base%p + step*change%p; d%flux = base%flux + step*change%flux
        if (local) then
            call local_ballooning(state(d, .false.), 0.6_dp, 0.7_dp, 0.4_dp, 12.0_dp, 120, &
                1.0_dp, bent, ok)
            if (ok /= 0) error stop 're-solved line'
            resolved = bent%gamma2
            return
        end if
        call family_lowest(space, state(d, .false.), gam, 1.0_dp, 1e-6_dp, moved)
        if (moved%status /= 0) error stop 're-solved mode'
        resolved = moved%lambda
    end function resolved
end program test_vmec_flux_gradient
