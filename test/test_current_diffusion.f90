module test_cylinder_chart
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t
    implicit none
    private
    public :: cylinder_t
    real(dp), parameter, public :: a = 0.7_dp, r0 = 3, b0 = 2
    type, extends(flux_equilibrium_t) :: cylinder_t
        real(dp) :: root = 0, base = 0, size_of = 0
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
        point%iota = self%base + self%size_of*bessel_j1(self%root*rho)/rho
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
    real(dp) :: errors(2, 3)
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
end program test_current_diffusion
