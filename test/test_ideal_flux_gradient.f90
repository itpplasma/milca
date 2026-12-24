module flux_tangents
    ! Changes of an equilibrium: the similarity directions, for which the
    ! eigenvalue scales exactly, and differences of an analytic chart.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t
    use ideal_flux_charts, only: twisted_t
    implicit none
    private
    public :: scaled_t, difference_t, shifted

    type, extends(flux_equilibrium_t) :: scaled_t
        type(twisted_t) :: base
        character(8) :: scale = ''
    contains
        procedure :: evaluate => scaled
    end type scaled_t

    type, extends(flux_equilibrium_t) :: difference_t
        type(twisted_t) :: base
        integer :: parameter = 0
    contains
        procedure :: evaluate => difference
    end type difference_t
contains
    subroutine scaled(self, rho, theta, zeta, point)
        class(scaled_t), intent(in) :: self
        real(dp), intent(in) :: rho, theta, zeta
        type(flux_point_t), intent(out) :: point
        type(flux_point_t) :: e
        call self%base%evaluate(rho, theta, zeta, e)
        select case (self%scale)
        case ('density')
            point%density = e%density
        case ('field')
            point%psi1 = e%psi1; point%psi2 = e%psi2
            point%p = 2*e%p; point%pp = 2*e%pp
        case ('length')
            point%xu = e%xu; point%xuu = e%xuu
            point%psi1 = 2*e%psi1; point%psi2 = 2*e%psi2
        end select
    end subroutine scaled

    function shifted(base, parameter, step) result(moved)
        type(twisted_t), intent(in) :: base
        integer, intent(in) :: parameter
        real(dp), intent(in) :: step
        type(twisted_t) :: moved
        moved = base
        if (parameter == 1) moved%a = base%a + step
        if (parameter == 2) moved%r0 = base%r0 + step
        if (parameter == 3) moved%k = base%k + step
    end function shifted

    subroutine difference(self, rho, theta, zeta, point)
        class(difference_t), intent(in) :: self
        real(dp), intent(in) :: rho, theta, zeta
        type(flux_point_t), intent(out) :: point
        real(dp), parameter :: h = 1e-5_dp
        type(flux_point_t) :: up, down
        type(twisted_t) :: moved
        moved = shifted(self%base, self%parameter, h)
        call moved%evaluate(rho, theta, zeta, up)
        moved = shifted(self%base, self%parameter, -h)
        call moved%evaluate(rho, theta, zeta, down)
        point%xu = (up%xu - down%xu)/(2*h); point%xuu = (up%xuu - down%xuu)/(2*h)
        point%lam = (up%lam - down%lam)/(2*h); point%lam0 = (up%lam0 - down%lam0)/(2*h)
        point%psi1 = (up%psi1 - down%psi1)/(2*h); point%psi2 = (up%psi2 - down%psi2)/(2*h)
        point%iota = (up%iota - down%iota)/(2*h); point%iota1 = (up%iota1 - down%iota1)/(2*h)
        point%p = (up%p - down%p)/(2*h); point%pp = (up%pp - down%pp)/(2*h)
        point%density = (up%density - down%density)/(2*h)
    end subroutine difference
end module flux_tangents

program test_ideal_flux_gradient
    ! Derivatives of the internal kink of a screw pinch in a helically twisted
    ! chart with two field periods (docs/stability-flux-coordinates.md). The
    ! eigenvalue scales as 1/rho, B^2 and 1/L^2. The derivatives in the radius,
    ! the length and the twist of the chart are compared with differences of
    ! re-solved eigenvalues. The same checks follow for the ballooning limit on
    ! one field line, which moves with the chart.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_ideal_flux, only: flux_space_t, flux_space_init
    use milca_ideal_families, only: family_mode_t, family_lowest
    use milca_ideal_flux_gradient, only: flux_gradient_t, flux_eigenvalue_gradient, &
        flux_eigenvalue_jvp
    use milca_local_ballooning, only: ballooning_t, local_ballooning, ballooning_gradient
    use ideal_flux_charts, only: twisted_t
    use flux_tangents, only: scaled_t, difference_t, shifted
    implicit none
    character(8), parameter :: scales(3) = [character(8) :: 'density', 'field', 'length']
    character(8), parameter :: names(3) = [character(8) :: 'radius', 'length', 'twist']
    real(dp), parameter :: powers(3) = [-1, 2, -2], gam = 5.0_dp/3, h = 2e-3_dp
    type(twisted_t) :: base
    type(flux_space_t) :: space
    type(family_mode_t) :: mode
    type(flux_gradient_t) :: gradient
    type(ballooning_t) :: line
    logical :: local = .false.
    integer, parameter :: m(9) = [1, 0, 2, 0, 1, 2, 0, 1, 2], &
        n(9) = [-1, -1, -1, 1, 1, 1, -3, -3, -3]
    real(dp) :: exact, slope, coarse, fine
    integer :: j, ok
    base = twisted_t(a=2.0_dp, r0=2.5_dp, profile=1, k=0.05_dp, nper=2)
    call flux_space_init(space, [(j/10.0_dp, j=0, 10)], 3, m, n, 2, 16, 10, ok)
    if (ok /= 0) error stop 'space'
    call family_lowest(space, base, gam, 1.0_dp, 1e-3_dp, mode)
    if (mode%status /= 0) error stop 'mode'
    call flux_eigenvalue_gradient(space, base, gam, 1.0_dp, mode%lambda, mode%x, gradient, ok)
    if (ok /= 0) error stop 'gradient'
    print '(a,es20.12,es10.2)', 'eigenvalue, defect ', mode%lambda, gradient%defect
    if (abs(gradient%defect) > 1e-9_dp*abs(mode%lambda)) error stop 'eigenpair'
    call compare(mode%lambda)
    local = .true.
    call local_ballooning(base, 0.6_dp, 0.7_dp, 0.4_dp, 20.0_dp, 200, 1.0_dp, line, ok)
    if (ok /= 0) error stop 'field line'
    call ballooning_gradient(base, 0.6_dp, line, 20.0_dp, 200, 1.0_dp, gradient, ok)
    if (ok /= 0) error stop 'ballooning gradient'
    print '(a,es20.12,es10.2)', 'ballooning gamma^2, defect ', line%gamma2, gradient%defect
    if (abs(gradient%defect) > 1e-9_dp*abs(line%gamma2)) error stop 'ballooning eigenpair'
    call compare(line%gamma2)
    print '(a)', 'PASS derivatives of an ideal growth rate'
contains
    subroutine compare(value)
        real(dp), intent(in) :: value
        do j = 1, 3
            slope = flux_eigenvalue_jvp(gradient, scaled_t(base, scales(j)))
            exact = powers(j)*value
            print '(a,2es20.12,es10.2)', scales(j), slope, exact, abs(slope/exact - 1)
            if (abs(slope/exact - 1) > 1e-8_dp) error stop 'similarity'
        end do
        do j = 1, 3
            slope = flux_eigenvalue_jvp(gradient, difference_t(base, j))
            coarse = (resolved(j, 2*h) - resolved(j, -2*h))/(4*h)
            fine = (resolved(j, h) - resolved(j, -h))/(2*h)
            exact = (4*fine - coarse)/3
            ! The step from h to its extrapolation bounds the error of the reference.
            print '(a,2es20.12,2es10.2)', names(j), slope, exact, abs(slope/exact - 1), &
                abs(fine/exact - 1)
            ! Rounding in the reference is relative to the eigenvalue.
            if (abs(slope - exact) > 1e-8_dp*abs(value)) error stop 'difference'
        end do
    end subroutine compare

    real(dp) function resolved(parameter, step)
        integer, intent(in) :: parameter
        real(dp), intent(in) :: step
        type(family_mode_t) :: moved
        type(ballooning_t) :: bent
        if (local) then
            call local_ballooning(shifted(base, parameter, step), 0.6_dp, 0.7_dp, 0.4_dp, &
                20.0_dp, 200, 1.0_dp, bent, ok)
            if (ok /= 0) error stop 're-solved line'
            resolved = bent%gamma2
            return
        end if
        call family_lowest(space, shifted(base, parameter, step), gam, 1.0_dp, 1e-3_dp, moved)
        if (moved%status /= 0) error stop 're-solved mode'
        resolved = moved%lambda
    end function resolved
end program test_ideal_flux_gradient
