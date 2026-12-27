!> Closures of zero- and one-dimensional energy balances, each in one place: parallel
!> resistivity, bremsstrahlung and a smooth two-power cooling curve. Temperatures in eV.
!> Fits of real cooling rates: milca_edge_cooling_rate. Heat conductivity along the field:
!> spitzer_conductivity of milca_edge_background.
module milca_plasma_closures
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spitzer_leaves, only: spitzer_conductivity
    implicit none
    private
    public :: spitzer_resistivity, bremsstrahlung, cooling_two_power
contains
    !> Resistivity along the field [ohm m], (18a) of Sauter et al., Phys. Plasmas 6, 2834 (1999).
    pure real(dp) function spitzer_resistivity(t, zeff, lnlambda) result(eta)
        real(dp), intent(in) :: t, zeff, lnlambda
        call spitzer_conductivity(t, zeff, lnlambda, eta)
        eta = 1/eta
    end function spitzer_resistivity

    !> Bremsstrahlung over n_e^2 [W m^3] and its derivative in T.
    pure subroutine bremsstrahlung(t, zeff, l, dl)
        real(dp), intent(in) :: t, zeff
        real(dp), intent(out) :: l, dl
        l = 5.35e-37_dp*zeff*sqrt(t/1000)
        dl = l/(2*t)
    end subroutine bremsstrahlung

    !> Cooling rate that rises as T^low, has its maximum peak at tpeak and falls as T^-high.
    !> A surrogate, no atomic data.
    pure subroutine cooling_two_power(t, peak, tpeak, low, high, l, dl)
        real(dp), intent(in) :: t, peak, tpeak, low, high
        real(dp), intent(out) :: l, dl
        real(dp) :: x, u
        x = t/tpeak
        u = x**(low + high)
        l = peak*(low + high)*x**low/(high + low*u)
        dl = l*(low - low*(low + high)*u/(high + low*u))/t
    end subroutine cooling_two_power
end module milca_plasma_closures
