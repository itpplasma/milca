module milca_coulomb_logarithm
    !! Coulomb logarithms of electrons and ions, Eqs. (A15) and (A16) of [2] in
    !! docs/bootstrap-current.md. Densities in m^-3, temperatures in eV. At least one, also at an
    !! edge that is cold up to rounding.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: coulomb_electron, coulomb_ion, coulomb_ions, coulomb_fast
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

    elemental real(dp) function coulomb_ions(screening, charge, mass, t, other, other_t) result(value)
        !! Two kinds of thermal ions, NRL Plasma Formulary (2018), page 34, with the constant of
        !! coulomb_ion and all ions in the Debye length: screening is the sum of n Z^2/T over all of
        !! them, charge the product of both charges, mass and other the masses. For one kind it is
        !! coulomb_ion
        real(dp), intent(in) :: screening, charge, mass, t, other, other_t
        value = max(1.0_dp, 30 - log(charge*(mass + other)/(mass*other_t + other*t)*sqrt(screening)))
    end function coulomb_ions

    elemental subroutine coulomb_fast(n, t, energy, mass, charge, target, value, dn, dt, de, &
            change, dtarget, dcharge)
        !! An ion of the mass [u], charge and energy [eV] faster than the ions of mass target and
        !! slower than the electrons of density n and temperature t: ln(l/b) with the Debye length l
        !! of the electrons and the larger b of Z Z' e^2/(4 pi eps0 m v^2) and hbar/(2 m v), m the
        !! reduced mass. charge = Z Z'.
        real(dp), intent(in) :: n, t, energy, mass, charge, target
        real(dp), intent(out) :: value
        real(dp), intent(in), optional :: dn, dt, de, dtarget, dcharge
        real(dp), intent(out), optional :: change
        real(dp), parameter :: eps0 = 8.8541878128e-12_dp, elementary = 1.602176634e-19_dp
        real(dp), parameter :: pi = acos(-1.0_dp), hbar = 1.054571817e-34_dp, &
            dalton = 1.66053906660e-27_dp
        real(dp) :: speed, reduced, classical, wave
        speed = sqrt(2*energy*elementary/(mass*dalton))
        reduced = mass*target/(mass + target)*dalton
        classical = charge*elementary**2/(4*pi*eps0*reduced*speed**2)
        wave = hbar/(2*reduced*speed)
        value = log(sqrt(eps0*t/(n*elementary))/max(classical, wave))
        if (present(change)) change = merge(de/energy*merge(1.0_dp, 0.5_dp, classical > wave) &
            + dt/(2*t) - dn/(2*n), 0.0_dp, value > 1)
        if (present(change) .and. present(dtarget) .and. value > 1) &
            change = change + mass/(mass + target)*dtarget/target
        if (present(change) .and. present(dcharge) .and. value > 1 .and. classical > wave) &
            change = change - dcharge/charge
        value = max(1.0_dp, value)
    end subroutine coulomb_fast
end module milca_coulomb_logarithm
