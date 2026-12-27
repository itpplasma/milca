!> Closures of zero- and one-dimensional energy balances, each in one place: parallel
!> resistivity, bremsstrahlung and a smooth two-power cooling curve. Temperatures in eV.
!> Fits of real cooling rates: milca_edge_cooling_rate. Heat conductivity along the field:
!> spitzer_conductivity of milca_edge_background.
module milca_plasma_closures
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: spitzer_resistivity, bremsstrahlung, cooling_two_power
contains
    !> Resistivity along the field [ohm m]: 1.65e-9 ln(Lambda)/T_keV^(3/2) for charge 1
    !> (Wesson, Tokamaks), times F(Z) with F(Z)/Z = 0.29 + 0.457/(1.077 + Z), normalised to
    !> F(1) = 1.
    pure real(dp) function spitzer_resistivity(t, zeff, lnlambda) result(eta)
        real(dp), intent(in) :: t, zeff, lnlambda
        eta = 1.65e-9_dp*lnlambda*zeff*(0.29_dp + 0.457_dp/(1.077_dp + zeff)) &
            /(0.29_dp + 0.457_dp/2.077_dp)/(t/1000)**1.5_dp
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
