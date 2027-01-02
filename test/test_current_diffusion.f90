module test_cylinder_chart
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t
    implicit none
    private
    public :: cylinder_t
    real(dp), parameter, public :: a = 0.7_dp, r0 = 3, b0 = 2
    type, extends(flux_equilibrium_t) :: cylinder_t
        real(dp) :: root = 0, base = 0, size_of = 0, slope = 0
    contains
        procedure :: evaluate => cylinder_point
    end type cylinder_t
contains
    subroutine cylinder_point(self, rho, theta, zeta, point)
        class(cylinder_t), intent(in) :: self
        real(dp), intent(in) :: rho, theta, zeta
        type(flux_point_t), intent(out) :: point
        real(dp) :: r
        r = a*rho
        point%x = [r*cos(theta), r*sin(theta), r0*zeta]
        point%xu(:, 1) = a*[cos(theta), sin(theta), 0.0_dp]
        point%xu(:, 2) = r*[-sin(theta), cos(theta), 0.0_dp]
        point%xu(:, 3) = [0.0_dp, 0.0_dp, r0]
        point%psi1 = b0*a**2*rho
        ! The current r J_1(root r) through the radius r
        point%iota = self%base + self%size_of*bessel_j1(self%root*rho)/rho + self%slope*rho**2
    end subroutine cylinder_point
end module test_cylinder_chart

program test_current_diffusion
    ! Current diffusion in a straight cylinder of radius a with field b0 and length 2 pi r0 against the
    ! Bessel functions that solve it: without loop voltage the current density J_0(2.405 r/a) decays at
    ! 5.783 eta/(mu0 a^2), at a held current the first change of it at 14.682 eta/(mu0 a^2). A driven
    ! current density j0 without voltage ends in iota = mu0 j0 r0/(2 b0).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use test_cylinder_chart, only: cylinder_t, a, r0, b0
    use milca_current_diffusion
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4.0e-7_dp*pi
    real(dp), parameter :: eta = 1.0e-7_dp
    real(dp), parameter :: zero_j0 = 2.404825557695773_dp, zero_j1 = 3.831705970207512_dp
    type(cylinder_t) :: eq
    real(dp) :: errors(2, 3), outside(3, 4)
    integer :: k
    do k = 1, 2
        eq = cylinder_t(root=zero_j0, base=0, size_of=1)
        errors(k, 1) = decay(50*k, .false.)
        eq = cylinder_t(root=zero_j1, base=0.6_dp, size_of=0.2_dp)
        errors(k, 2) = decay(50*k, .true.)
        errors(k, 3) = drive(50*k)
    end do
    print '(a, 3es11.3)', 'relative error of both decay rates and of the driven iota,  50 cells ', errors(1, :)
    print '(a, 3es11.3)', '                                                           100 cells ', errors(2, :)
    if (any(abs(errors(2, :2)) > 1.0e-4_dp)) error stop 'decay rate'
    if (any(abs(errors(2, :2)) > 0.5_dp*abs(errors(1, :2)))) error stop 'convergence'
    if (abs(errors(2, 3)) > 1.0e-6_dp) error stop 'driven current'
    call ramped()
    do k = 1, 3
        outside(k, :) = [circuit(25*2**k, .false.), circuit(25*2**k, .true.)]
    end do
    print '(a, 6es10.2)', 'decay rate with an inductance outside, 50, 100, 200 cells in s, in sqrt(s) ', outside(:, [1, 3])
    print '(a, 6es10.2)', 'energy of the field against the power of the current ', outside(:, [2, 4])
    if (any(abs(outside(3, :)) > 2.0e-5_dp)) error stop 'circuit'
    if (any(abs(outside(3, :)) > 0.3_dp*abs(outside(2, :)))) error stop 'convergence of the circuit'
contains
    real(dp) function decay(cells, held)
        integer, intent(in) :: cells
        logical, intent(in) :: held
        type(current_diffusion_t) :: self
        real(dp), allocatable :: before(:)
        real(dp) :: time
        integer :: status, at
        call current_diffusion_build(eq, 1, 1.0_dp, spread(eta, 1, cells + 1), spread(0.0_dp, 1, cells + 1), &
            0.0_dp, held, self, status)
        if (status /= 0) error stop 'build'
        time = mu0*a**2/eta/eq%root**2; at = cells/10
        before = self%iota - eq%base
        call current_diffusion_steps(self, time, 4*cells, status)
        if (status /= 0) error stop 'steps'
        decay = -log((self%iota(at) - eq%base)/before(at)) - 1
    end function decay

    real(dp) function drive(cells)
        integer, intent(in) :: cells
        real(dp), parameter :: density = 1.0e6_dp
        type(current_diffusion_t) :: self
        real(dp), allocatable :: enclosed(:)
        integer :: status
        call current_diffusion_build(eq, 1, 1.0_dp, spread(eta, 1, cells + 1), &
            spread(density*b0, 1, cells + 1), 0.0_dp, .false., self, status)
        if (status /= 0) error stop 'build'
        call current_diffusion_steps(self, 100*mu0*a**2/eta, 200, status)
        if (status /= 0) error stop 'steps'
        enclosed = current_diffusion_enclosed(self)
        drive = maxval(abs(self%iota/(mu0*density*r0/(2*b0)) - 1)) &
            + abs(enclosed(cells + 1)/(pi*a**2*density) - 1)
    end function drive

    subroutine ramped()
        !! The poloidal field c t r + c mu0 r^3/(8 eta) solves the equation: iota = base + c' (t + mu0
        !! a^2 s/(8 eta)), which the differences represent exactly. The same with the voltage at the edge
        type(current_diffusion_t) :: self
        real(dp), parameter :: speed = 0.05_dp, time = 1.5_dp
        real(dp), allocatable :: voltage(:), start(:)
        real(dp) :: error(3), loop
        integer :: status, k
        eq = cylinder_t(base=0.3_dp, slope=speed*mu0*a**2/(8*eta))
        do k = 1, 2
            ! eta j along the cylinder at the edge, mu0 j = (1/r) d(r B)/dr with B = b0 a rho iota/r0
            loop = 2*pi*eta*2*b0*(eq%base + 2*eq%slope)/mu0
            if (k == 2) loop = loop + 2*pi*eta*2*b0*speed*time/mu0
            call current_diffusion_build(eq, 1, 1.0_dp, spread(eta, 1, 41), spread(0.0_dp, 1, 41), 0.0_dp, &
                .true., self, status)
            if (status /= 0) error stop 'build'
            ! The build extrapolates the current to the edge
            self%edge_current = self%slope(40)/self%s(40)*(eq%base + eq%slope)
            call current_diffusion_renew(self, spread(eta, 1, 41), spread(0.0_dp, 1, 41), 0.0_dp)
            start = self%iota
            if (k == 2) call current_diffusion_steps(self, time, 9, status, self%edge_current &
                *(eq%base + speed*time + eq%slope)/(eq%base + eq%slope))
            if (status /= 0) error stop 'steps'
            voltage = current_diffusion_voltage(self)
            error(k) = abs(voltage(size(voltage))/loop - 1)
        end do
        error(3) = maxval(abs((self%iota - start)/(speed*time) - 1))
        print '(a, 3es11.3)', 'current that rises linearly: voltage at start and end, change of iota ', error
        if (any(error > 1.0e-8_dp)) error stop 'ramp'
    end subroutine ramped

    function circuit(cells, radial) result(error)
        !! Decay without loop voltage against the inductance l mu0 r0 of the field outside: E ~ J_0(k rho),
        !! J_0(k) = l k J_1(k). Then the energy of the poloidal field inside, whose loss is V I at the
        !! edge less the integral of V dI
        integer, intent(in) :: cells
        logical, intent(in) :: radial !! cells of equal size in sqrt(s)
        real(dp), parameter :: l = 1.7_dp
        real(dp) :: error(2), low, high, k, time, before, after, work
        real(dp), allocatable :: start(:), voltage(:), current(:)
        type(current_diffusion_t) :: self
        integer :: status, i
        low = 0; high = zero_j0
        do i = 1, 60
            k = (low + high)/2
            if (bessel_j0(k) > l*k*bessel_j1(k)) then
                low = k
            else
                high = k
            end if
        end do
        eq = cylinder_t(root=k, size_of=1)
        call current_diffusion_build(eq, 1, 1.0_dp, spread(eta, 1, cells + 1), spread(0.0_dp, 1, cells + 1), &
            0.0_dp, .false., self, status, l*mu0*r0, radial)
        if (status /= 0) error stop 'build'
        time = mu0*a**2/eta/k**2; start = self%iota
        before = energy(self)
        call current_diffusion_steps(self, time/2, 2*cells, status)
        ! Power at the middle of a short time
        before = energy(self)
        call current_diffusion_steps(self, 5.0e-4_dp*time, 1, status)
        voltage = current_diffusion_voltage(self)
        current = [0.0_dp, current_diffusion_enclosed(self)]
        ! Values of the current at the faces
        associate (x => (self%border(1:cells - 1) - self%s(:cells - 1))/(self%s(2:) - self%s(:cells - 1)))
            current(2:cells) = (1 - x)*current(2:cells) + x*current(3:cells + 1)
        end associate
        current(cells + 1) = current(cells + 2)
        work = voltage(cells + 1)*current(cells + 1) - sum((voltage(2:) + voltage(:cells)) &
            *(current(2:cells + 1) - current(:cells)))/2
        call current_diffusion_steps(self, 5.0e-4_dp*time, 1, status)
        after = energy(self)
        error(2) = (after - before)/(1.0e-3_dp*time*work) - 1
        call current_diffusion_steps(self, 0.499_dp*time, 2*cells, status)
        if (status /= 0) error stop 'steps'
        error(1) = -log(self%iota(cells/10)/start(cells/10)) - 1
    end function circuit

    pure real(dp) function energy(self)
        !! Half the integral of the enclosed current over the poloidal flux [J]
        type(current_diffusion_t), intent(in) :: self
        energy = pi*self%psi_s*sum(2*pi/mu0*self%slope*self%iota**2*self%width)
    end function energy
end program test_current_diffusion
