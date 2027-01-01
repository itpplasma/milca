!> Closures of zero- and one-dimensional energy balances, each in one place: parallel
!> resistivity, bremsstrahlung and a smooth two-power cooling curve. Temperatures in eV.
!> Fits of real cooling rates: milca_edge_cooling_rate. Heat conductivity along the field:
!> spitzer_conductivity of milca_edge_background.
module milca_plasma_closures
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_plasma_closure_leaves, only: spitzer_conductivity, bremsstrahlung_rate, &
        bremsstrahlung_rate_jvp, two_power_rate, two_power_rate_jvp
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
        call bremsstrahlung_rate(t, zeff, l)
        call bremsstrahlung_rate_jvp(t, zeff, 1.0_dp, 0.0_dp, dl)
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
        call two_power_rate(t, peak, tpeak, low, high, l)
        call two_power_rate_jvp(t, peak, tpeak, low, high, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
            0.0_dp, dl)
    end subroutine cooling_two_power
end module milca_plasma_closures
