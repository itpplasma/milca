!> Parallel force balance of a stagnant impurity population on a prescribed
!> background (docs/edge-impurities.md).
!>
!> Where the impurity flux vanishes and T_z = T_i, the fluid force model
!> gives (Stangeby 2000, Eqs. 6.54-6.58, pp. 309-310)
!>   ln[n_z(s)/n_z(s_a)] = int_{s_a}^{s} [m_z v_i/(kT_i tau_s) + Z e E/(kT_i)
!>       + alpha_e d(kT_e)/ds/(kT_i) + (beta_i - 1) d(kT_i)/ds/(kT_i)] ds',
!> the sum of the friction, electric, electron and ion temperature-gradient
!> factors FFf + FEf + FeGf + FiGf. The integral is taken along b with
!> composite Gauss-Legendre quadrature; profile kinks are panel ends when
!> the panel count is a multiple of the kink positions on the uniform grid,
!> otherwise the error is reported by doubling.
module milca_edge_impurity_balance
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_legendre
    use milca_species, only: elementary_charge_si
    use milca_edge_impurity_leaves, only: impurity_force_coefficients, impurity_collision_times, &
        impurity_balance_integrand
    use milca_edge_impurity_background, only: imp_background_t, imp_state_t, imp_background_eval, &
        amu => amu_si
    implicit none
    private
    public :: imp_balance_ln_ratio, imp_balance_profile

    integer, parameter :: order = 8
contains

    !> ln[n_z(zeta_b)/n_z(zeta_a)] of charge state z (mass m_z, background
    !> mass m_i in amu, ln Lambda), with the four factors separately in
    !> parts = [FFf, FEf, FeGf, FiGf] and the change on doubling the panels
    !> in err.
    subroutine imp_balance_ln_ratio(bg, z, m_z, m_i, lnlambda, zeta_a, zeta_b, panels, ln_ratio, &
        parts, err)
        type(imp_background_t), intent(in) :: bg
        real(dp), intent(in) :: z, m_z, m_i, lnlambda, zeta_a, zeta_b
        integer, intent(in) :: panels
        real(dp), intent(out) :: ln_ratio, parts(4), err
        real(dp) :: p2(4)
        call integrate(panels, parts)
        call integrate(2*panels, p2)
        err = abs(sum(p2) - sum(parts))
        parts = p2
        ln_ratio = sum(parts)
    contains
        subroutine integrate(np, f)
            integer, intent(in) :: np
            real(dp), intent(out) :: f(4)
            real(dp) :: xg(order), wg(order), h, zeta
            integer :: i, k
            call gauss_legendre(order, xg, wg)
            h = (zeta_b - zeta_a)/np
            f = 0
            do i = 1, np
                do k = 1, order
                    zeta = zeta_a + h*(i - 1 + (xg(k) + 1)/2)
                    f = f + wg(k)*h/2*integrand(bg, z, m_z, m_i, lnlambda, zeta)
                end do
            end do
        end subroutine
    end subroutine

    !> ln n_z on nodes zeta(:) relative to zeta(1) (cumulative integral).
    subroutine imp_balance_profile(bg, z, m_z, m_i, lnlambda, zeta, panels, ln_n)
        type(imp_background_t), intent(in) :: bg
        real(dp), intent(in) :: z, m_z, m_i, lnlambda, zeta(:)
        integer, intent(in) :: panels
        real(dp), intent(out) :: ln_n(:)
        real(dp) :: parts(4), err, piece
        integer :: i
        ln_n(1) = 0
        do i = 2, size(zeta)
            call imp_balance_ln_ratio(bg, z, m_z, m_i, lnlambda, zeta(i - 1), zeta(i), panels, &
                piece, parts, err)
            ln_n(i) = ln_n(i - 1) + piece
        end do
    end subroutine

    ! The four force factors per unit length along b (1/m).
    function integrand(bg, z, m_z, m_i, lnlambda, zeta) result(f)
        type(imp_background_t), intent(in) :: bg
        real(dp), intent(in) :: z, m_z, m_i, lnlambda, zeta
        real(dp) :: f(4)
        type(imp_state_t) :: st
        real(dp) :: tau_s, tau_par, tau_t, mu, alpha_e, beta_i
        call imp_background_eval(bg, zeta, st)
        call impurity_collision_times(m_z, m_i, st%ti, st%ti, st%n, z, lnlambda, tau_s, tau_par, tau_t)
        call impurity_force_coefficients(z, m_z, m_i, mu, alpha_e, beta_i)
        call impurity_balance_integrand(m_z*amu, st%v_b, elementary_charge_si, st%ti, tau_s, z, &
            st%e_b, alpha_e, st%dte, beta_i, st%dti, f(1), f(2), f(3), f(4))
    end function
end module milca_edge_impurity_balance
