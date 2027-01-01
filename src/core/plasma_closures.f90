!> Closures of zero- and one-dimensional energy balances, each in one place: parallel
!> resistivity, bremsstrahlung and a smooth two-power cooling curve. Temperatures in eV.
!> Fits of real cooling rates: milca_edge_cooling_rate. Heat conductivity along the field:
!> spitzer_conductivity of milca_edge_background.
module milca_plasma_closures
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spitzer_leaves, only: spitzer_conductivity
    implicit none
    private
    public :: spitzer_resistivity, bremsstrahlung, bremsstrahlung_parts, cooling_two_power
contains
    !> Resistivity along the field [ohm m], (18a) of Sauter et al., Phys. Plasmas 6, 2834 (1999).
    pure real(dp) function spitzer_resistivity(t, zeff, lnlambda) result(eta)
        real(dp), intent(in) :: t, zeff, lnlambda
        call spitzer_conductivity(t, zeff, lnlambda, eta)
        eta = 1/eta
    end function spitzer_resistivity

    !> Bremsstrahlung over n_e^2 [W m^3] and its derivative in T, at ions and between electrons,
    !> Svensson, Astrophys. J. 258, 335 (1982), as (2) of arXiv:2304.01476, for T below m_e c^2.
    pure subroutine bremsstrahlung(t, zeff, l, dl)
        real(dp), intent(in) :: t, zeff
        real(dp), intent(out) :: l, dl
        real(dp), parameter :: rest = 510998.95_dp
        real(dp) :: x, bracket, slope
        x = t/rest
        bracket = zeff*(1 + 1.78_dp*x**1.34_dp) &
            + 2.12_dp*x*(1 + 1.1_dp*x + x**2 - 1.25_dp*x**2.5_dp)
        slope = zeff*1.78_dp*1.34_dp*x**0.34_dp &
            + 2.12_dp*(1 + 2.2_dp*x + 3*x**2 - 4.375_dp*x**2.5_dp)
        l = 5.35e-37_dp*sqrt(t/1000)*bracket
        dl = l/(2*t) + 5.35e-37_dp*sqrt(t/1000)*slope/rest
    end subroutine bremsstrahlung

    !> The same at ions of zeff = 1 and between electrons.
    pure subroutine bremsstrahlung_parts(t, l, dl)
        real(dp), intent(in) :: t
        real(dp), intent(out) :: l(2), dl(2)
        call bremsstrahlung(t, 1.0_dp, l(1), dl(1))
        call bremsstrahlung(t, 0.0_dp, l(2), dl(2))
        l(1) = l(1) - l(2); dl(1) = dl(1) - dl(2)
    end subroutine bremsstrahlung_parts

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
