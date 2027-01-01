!> One fast ion in an infinite plasma of electrons and one kind of ions, from the frequencies of the
!> NRL formulary for Maxwellians: the reference for models of the slowing down.
module fast_ion_life
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: over_life, frequencies
    real(dp), parameter :: pi = acos(-1.0_dp), qe = 1.602176634e-19_dp, &
        eps0 = 8.8541878188e-12_dp, electron = 9.1093837139e-31_dp, dalton = 1.66053906892e-27_dp
contains
    !> Number of ions, energy [J], energy to electrons and to ions [J] and the rate of an ion of one
    !> charge and the mass [u], integrated over its life from the energy [J] on to 3 T/2:
    !> A m' + D/2 m'' = -q with A the mean change of the energy, D = 4 E^2 nu_par its diffusion and
    !> m = 0 at the end, by central differences. Plasma of density [m^-3], temperature [eV], that of
    !> the ions if it differs, and Coulomb logarithms for electrons and ions of the mass target [u].
    function over_life(energy, mass, density, t, target, logarithm, rate, ion_t) result(mean)
        real(dp), intent(in) :: energy, mass, density, t, target, logarithm(2)
        real(dp), intent(in), optional :: ion_t
        interface
            real(dp) function rate(e)
                import :: dp
                real(dp), intent(in) :: e
            end function rate
        end interface
        optional :: rate
        real(dp) :: mean(5)
        integer, parameter :: n = 6000
        real(dp) :: low, h, e, loss(2), turn, spread, x(5, 0:n), c(0:n), a, b, d, q(5), v
        integer :: i
        low = 1.5_dp*t*qe
        if (present(ion_t)) low = 1.5_dp*ion_t*qe
        h = (1.3_dp*energy - low)/n
        x(:, 0) = 0; c(0) = 0
        do i = 1, n
            e = low + i*h
            call frequencies(sqrt(2*e/(mass*dalton)), mass, density, t, target, logarithm, loss, &
                turn, spread, ion_t)
            q = [1.0_dp, e, loss*e, 0.0_dp]
            if (present(rate)) q(5) = rate(e)
            d = 2*e**2*spread/h**2
            a = -d - sum(loss)*e/(2*h); b = 2*d; c(i) = -d + sum(loss)*e/(2*h)
            ! at the top the slope of the last interval continues
            if (i == n) then
                a = -sum(loss)*e/h; b = -a; c(i) = 0
            end if
            ! the solution is x(i) - c(i) m(i + 1)
            b = b - a*c(i - 1)
            x(:, i) = (q - a*x(:, i - 1))/b
            c(i) = c(i)/b
        end do
        do i = n - 1, int((energy - low)/h), -1
            x(:, i) = x(:, i) - c(i)*x(:, i + 1)
        end do
        i = int((energy - low)/h)
        v = (energy - low)/h - i
        mean = (1 - v)*x(:, i) + v*x(:, i + 1)
    end function over_life

    !> Loss of energy to electrons and ions [1/s], of the mean of v_par/v, and spread of the speed
    !> along the motion over v^2
    subroutine frequencies(v, mass, density, t, target, logarithm, loss, turn, spread, &
            ion_t)
        real(dp), intent(in) :: v, mass, density, t, target, logarithm(2)
        real(dp), intent(in), optional :: ion_t
        real(dp), intent(out) :: loss(2), turn
        real(dp), intent(out), optional :: spread
        real(dp) :: mb, tb, x, psi, slope, nu
        integer :: k
        turn = 0
        if (present(spread)) spread = 0
        do k = 1, 2
            mb = merge(electron, target*dalton, k == 1)
            tb = t
            if (k == 2 .and. present(ion_t)) tb = ion_t
            x = mb*v**2/(2*tb*qe)
            slope = 2/sqrt(pi)*sqrt(x)*exp(-x)
            psi = erf(sqrt(x)) - slope
            nu = density*qe**4*logarithm(k)/(4*pi*eps0**2*(mass*dalton)**2*v**3)
            loss(k) = 2*(mass*dalton/mb*psi - slope)*nu
            turn = turn + ((1 - 1/(2*x))*psi + slope)*nu
            if (present(spread)) spread = spread + psi/x*nu
        end do
    end subroutine frequencies
end module fast_ion_life
