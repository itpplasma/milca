module milca_coulomb_logarithm
    !! Coulomb logarithms of electrons and ions, Eqs. (A15) and (A16) of [2] in
    !! docs/bootstrap-current.md. Densities in m^-3, temperatures in eV. At least one, also at an
    !! edge that is cold up to rounding.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: coulomb_electron, coulomb_ion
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
end module milca_coulomb_logarithm
