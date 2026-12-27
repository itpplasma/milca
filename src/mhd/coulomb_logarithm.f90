module milca_coulomb_logarithm
    !! Coulomb logarithms of electrons and ions, Eqs. (A15) and (A16) of [2] in
    !! docs/bootstrap-current.md. Densities in m^-3, temperatures in eV. At least one, also at an
    !! edge that is cold up to rounding.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: coulomb_electron, coulomb_ion, coulomb_fast
contains
    elemental subroutine coulomb_electron(n, t, value, dn, dt, change)
        !! change: along dn and dt
        real(dp), intent(in) :: n, t
        real(dp), intent(out) :: value
        real(dp), intent(in), optional :: dn, dt
        real(dp), intent(out), optional :: change
        value = 31.3_dp - log(sqrt(n)/t)
        if (present(change)) change = merge(dt/t - dn/(2*n), 0.0_dp, value > 1)
        value = max(1.0_dp, value)
    end subroutine coulomb_electron

    elemental subroutine coulomb_ion(n, t, charge, value, dn, dt, change)
        !! n: density of the ions
        real(dp), intent(in) :: n, t, charge
        real(dp), intent(out) :: value
        real(dp), intent(in), optional :: dn, dt
        real(dp), intent(out), optional :: change
        value = 30 - log(charge**3*sqrt(n)/t**1.5_dp)
        if (present(change)) change = merge(1.5_dp*dt/t - dn/(2*n), 0.0_dp, value > 1)
        value = max(1.0_dp, value)
    end subroutine coulomb_ion

    elemental subroutine coulomb_fast(n, t, energy, mass, charge, target, value, dn, dt, de, &
            change)
        !! An ion of the mass [u], charge and energy [eV] faster than the ions of mass target and
        !! slower than the electrons of density n and temperature t: ln(4 pi eps0 m v^2 l/(Z Z' e^2))
        !! with the reduced mass m and the Debye length l of the electrons. charge = Z Z'.
        real(dp), intent(in) :: n, t, energy, mass, charge, target
        real(dp), intent(out) :: value
        real(dp), intent(in), optional :: dn, dt, de
        real(dp), intent(out), optional :: change
        real(dp), parameter :: eps0 = 8.8541878128e-12_dp, elementary = 1.602176634e-19_dp
        real(dp), parameter :: pi = acos(-1.0_dp)
        value = log(8*pi*(eps0/elementary)**1.5_dp*energy/charge*target/(mass + target) &
            *sqrt(t/n))
        if (present(change)) &
            change = merge(de/energy + dt/(2*t) - dn/(2*n), 0.0_dp, value > 1)
        value = max(1.0_dp, value)
    end subroutine coulomb_fast
end module milca_coulomb_logarithm
