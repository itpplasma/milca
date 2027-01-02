module test_bent_chart
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t
    implicit none
    private
    public :: bent_t, bent_change
    !> Cylinder with a stream function and a tilt, moved by size_of times bent_change
    type, extends(flux_equilibrium_t) :: bent_t
        real(dp) :: size_of = 0
    contains
        procedure :: evaluate => bent_point
    end type bent_t
contains
    subroutine bent_point(self, rho, theta, zeta, point)
        class(bent_t), intent(in) :: self
        real(dp), intent(in) :: rho, theta, zeta
        type(flux_point_t), intent(out) :: point
        type(flux_point_t) :: d
        d = bent_change(rho, theta, zeta)
        point%xu(:, 1) = 0.7_dp*[cos(theta), sin(theta), 0.0_dp] + self%size_of*d%xu(:, 1)
        point%xu(:, 2) = 0.7_dp*rho*[-sin(theta), cos(theta), 0.3_dp*sin(theta - zeta)] + self%size_of*d%xu(:, 2)
        point%xu(:, 3) = [0.2_dp*rho*cos(zeta), 0.1_dp*rho, 3.0_dp] + self%size_of*d%xu(:, 3)
        point%psi1 = rho + self%size_of*d%psi1
        point%iota = 0.9_dp - 0.5_dp*rho**2 + self%size_of*d%iota
        point%lam(1) = 0.2_dp*rho*cos(theta - zeta) + self%size_of*d%lam(1)
        point%lam(2) = -0.2_dp*rho*cos(theta - zeta) + self%size_of*d%lam(2)
    end subroutine bent_point

    pure function bent_change(rho, theta, zeta) result(d)
        real(dp), intent(in) :: rho, theta, zeta
        type(flux_point_t) :: d
        d%xu(:, 1) = [0.3_dp*cos(2*theta), 0.2_dp*sin(theta + zeta), 0.1_dp*rho]
        d%xu(:, 2) = rho*[0.4_dp*sin(theta), 0.3_dp*cos(theta) + 0.1_dp, 0.2_dp*sin(zeta)]
        d%xu(:, 3) = [0.1_dp*rho*sin(theta), 0.3_dp*rho*cos(theta), 0.5_dp + 0.2_dp*rho*cos(theta)]
        d%psi1 = 0.3_dp*rho + 0.2_dp*rho**3
        d%iota = 0.2_dp + 0.4_dp*rho**2
        d%lam(1) = 0.3_dp*rho*cos(theta); d%lam(2) = 0.1_dp*rho*sin(theta + zeta)
    end function bent_change
end module test_bent_chart

program test_current_diffusion_gradient
    ! Derivatives of the diffused iota against central differences of the solver, with the edge current
    ! held, with a loop voltage and with an inductance outside, one kind of input at a time.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use test_bent_chart, only: bent_t, bent_change
    use milca_flux_chart, only: flux_point_t
    use milca_ideal_flux_gradient, only: flux_point_dot
    use milca_current_diffusion
    implicit none
    integer, parameter :: n = 10, steps = 7
    real(dp), parameter :: duration = 0.6_dp, voltage = 0.02_dp
    character(11), parameter :: names(6) = ['start      ', 'resistivity', 'driven     ', 'voltage    ', 'equilibrium', &
        'inductance ']
    type(current_diffusion_t) :: self
    type(current_diffusion_gradient_t) :: gradient
    type(flux_point_t) :: d
    real(dp) :: seed(n), eta(0:n), driven(0:n), got(6), want, errors(2), h, inductance
    integer :: k, kind, status, step
    logical :: held
    seed = [(cos(1.3_dp*k), k=1, n)]
    eta = [(1.0e-7_dp*(1 + 0.3_dp*k), k=0, n)]; driven = [(2.0e5_dp*(1 + sin(0.7_dp*k)), k=0, n)]
    do step = 1, 4
        held = step == 1 .or. step == 4; inductance = merge(4.0e-6_dp, 0.0_dp, step == 3)
        call current_diffusion_build(bent_t(), 1, 1.5_dp, eta, driven, voltage, held, self, status, inductance, step > 2)
        if (status /= 0) error stop 'build'
        call current_diffusion_gradient(bent_t(), 1, 1.5_dp, self, duration, steps, seed, gradient, status)
        if (status /= 0) error stop 'gradient'
        got = 0
        got(1) = dot_product(gradient%start, [(sin(0.9_dp*k), k=1, n)])
        got(2) = dot_product(gradient%resistivity, eta*[(cos(0.4_dp*k), k=0, n)])
        got(3) = dot_product(gradient%driven, driven*[(cos(0.8_dp*k), k=0, n)])
        got(4) = gradient%voltage*voltage; got(6) = gradient%inductance*inductance
        associate (at => gradient%equilibrium%at)
            do k = 1, size(at, 2)
                d = bent_change(at(1, k), at(2, k), at(3, k))
                got(5) = got(5) + flux_point_dot(gradient%equilibrium%point(k), d)
            end do
        end associate
        do kind = 1, 6
            if (held .and. kind == 4 .or. step /= 3 .and. kind == 6) cycle
            do k = 1, 2
                h = 1.0e-2_dp/2**k
                want = (value(kind, h) - value(kind, -h))/(2*h)
                errors(k) = abs(got(kind) - want)/abs(want)
            end do
            print '(a, i2, es14.6, 2es10.2)', names(kind), step, got(kind), errors
            ! Second order of the differences down to their rounding
            if (errors(2) > max(0.3_dp*errors(1), 1.0e-9_dp) .or. errors(2) > 1.0e-3_dp) error stop 'derivative'
        end do
    end do
contains
    real(dp) function value(kind, h)
        integer, intent(in) :: kind
        real(dp), intent(in) :: h
        type(current_diffusion_t) :: moved
        type(bent_t) :: eq
        real(dp) :: resistivity(0:n), source(0:n), loop, outside
        integer :: j
        resistivity = eta; source = driven; loop = voltage; outside = inductance
        if (kind == 6) outside = inductance*(1 + h)
        if (kind == 2) resistivity = eta*(1 + h*[(cos(0.4_dp*j), j=0, n)])
        if (kind == 3) source = driven*(1 + h*[(cos(0.8_dp*j), j=0, n)])
        if (kind == 4) loop = voltage*(1 + h)
        if (kind == 5) eq%size_of = h
        call current_diffusion_build(eq, 1, 1.5_dp, resistivity, source, loop, held, moved, status, outside, step > 2)
        if (status /= 0) error stop 'moved build'
        if (kind == 1) moved%iota = moved%iota + h*[(sin(0.9_dp*j), j=1, n)]
        call current_diffusion_steps(moved, duration, steps, status)
        if (status /= 0) error stop 'moved steps'
        value = dot_product(seed, moved%iota)
    end function value
end program test_current_diffusion_gradient
