!> Charge-state distribution of a trace impurity X^0, ..., X^Z in electrons
!> of temperature T_e and density n_e (docs/edge-physics.md, "Charge-state
!> balance").
!>
!> With S_k the ionization rate coefficient of X^k+ and alpha_k the
!> recombination rate coefficient of X^(k+1)+ to X^k+, k = 0, ..., Z-1,
!> the fractions f_k obey df/d(n_e t) = A f with
!>   (A f)_k = S_(k-1) f_(k-1) - (S_k + alpha_(k-1)) f_k + alpha_k f_(k+1).
!> Coronal equilibrium is A f = 0, f_(k+1)/f_k = S_k/alpha_k. With a
!> residence time tau, atoms enter at the rate N/tau and every state leaves
!> at the rate 1/tau, so that in steady state (I - n_e tau A) f = e_0; this
!> tends to coronal equilibrium as n_e tau -> infinity. Both conserve
!> sum f = 1 (the columns of A sum to zero).
!>
!> Tangents: given the rate tangents dS, dalpha, the coronal tangent is
!> df_k = f_k (g_k - sum_m f_m g_m), g_k = sum_(j<k) (dS_j/S_j -
!> dalpha_j/alpha_j), and the residence tangent solves
!> (I - n_e tau A) df = n_e tau dA f.
module milca_edge_charge_state
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_atomic_data, only: atomic_data_t, atomic_eval, ATOMIC_OK, ATOMIC_RATE
    implicit none
    private
    public :: charge_state_rates, charge_state_coronal, charge_state_residence, &
        charge_state_balance

    integer, parameter, public :: CHARGE_OK = 0, CHARGE_INVALID = 1, CHARGE_DATA = 2
contains

    !> S_k, alpha_k (m^3/s) and their T_e derivatives (m^3/(s eV)) from one
    !> ionization and one recombination dataset per k = 0, ..., Z-1.
    subroutine charge_state_rates(ionization, recombination, te, ne, s, alpha, ds_dte, &
        dalpha_dte, status)
        type(atomic_data_t), intent(in) :: ionization(:), recombination(:)
        real(dp), intent(in) :: te, ne
        real(dp), intent(out) :: s(:), alpha(:), ds_dte(:), dalpha_dte(:)
        integer, intent(out) :: status
        real(dp) :: unused
        integer :: k, st
        status = CHARGE_INVALID
        if (size(ionization) /= size(recombination) .or. size(s) /= size(ionization)) return
        if (size(alpha) /= size(s) .or. size(ds_dte) /= size(s) .or. &
            size(dalpha_dte) /= size(s)) return
        if (any(ionization%quantity /= ATOMIC_RATE) .or. &
            any(recombination%quantity /= ATOMIC_RATE)) return
        status = CHARGE_DATA
        do k = 1, size(s)
            call atomic_eval(ionization(k), te, ne, s(k), ds_dte(k), unused, st)
            if (st /= ATOMIC_OK) return
            call atomic_eval(recombination(k), te, ne, alpha(k), dalpha_dte(k), unused, st)
            if (st /= ATOMIC_OK) return
        end do
        status = CHARGE_OK
    end subroutine

    !> Coronal fractions f(0:Z) for S(Z), alpha(Z); df(0:Z) for the rate
    !> tangents ds, dalpha.
    subroutine charge_state_coronal(s, alpha, f, status, ds, dalpha, df)
        real(dp), intent(in) :: s(:), alpha(:)
        real(dp), intent(out) :: f(0:)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: ds(:), dalpha(:)
        real(dp), intent(out), optional :: df(0:)
        real(dp) :: lf(0:size(s)), g(0:size(s))
        integer :: k, z
        z = size(s)
        status = CHARGE_INVALID
        if (.not. valid(s, alpha) .or. size(f) /= z + 1) return
        if (present(df) .and. .not. (present(ds) .and. present(dalpha))) return
        lf(0) = 0
        g(0) = 0
        do k = 1, z
            ! S = 0 below a threshold leaves the higher states empty.
            lf(k) = lf(k - 1) + log(max(s(k), tiny(1.0_dp))/alpha(k))
            if (present(df)) g(k) = g(k - 1) + merge(ds(k)/s(k), 0.0_dp, s(k) > 0) &
                - dalpha(k)/alpha(k)
        end do
        f = exp(lf - maxval(lf))
        f = f/sum(f)
        if (present(df)) df = f*(g - sum(f*g))
        status = CHARGE_OK
    end subroutine

    !> Fractions f(0:Z) in the steady state with residence time tau, for
    !> ne_tau = n_e tau (s/m^3), and their tangent df for ds, dalpha.
    subroutine charge_state_residence(s, alpha, ne_tau, f, status, ds, dalpha, df)
        real(dp), intent(in) :: s(:), alpha(:), ne_tau
        real(dp), intent(out) :: f(0:)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: ds(:), dalpha(:)
        real(dp), intent(out), optional :: df(0:)
        real(dp) :: lower(0:size(s)), diag(0:size(s)), upper(0:size(s)), rhs(0:size(s))
        integer :: z
        z = size(s)
        status = CHARGE_INVALID
        if (.not. valid(s, alpha) .or. size(f) /= z + 1 .or. .not. ne_tau > 0) return
        if (present(df) .and. .not. (present(ds) .and. present(dalpha))) return
        call matrix(s, alpha, ne_tau, lower, diag, upper)
        rhs = 0
        rhs(0) = 1
        call thomas(lower, diag, upper, rhs, f)
        if (present(df)) then
            rhs = ne_tau*apply(ds, dalpha, f)
            call thomas(lower, diag, upper, rhs, df)
        end if
        status = CHARGE_OK
    end subroutine

    !> Fractions and their T_e derivative from the datasets at (te, ne);
    !> coronal without ne_tau, the residence-time balance with it.
    subroutine charge_state_balance(ionization, recombination, te, ne, f, df_dte, status, &
        ne_tau)
        type(atomic_data_t), intent(in) :: ionization(:), recombination(:)
        real(dp), intent(in) :: te, ne
        real(dp), intent(out) :: f(0:), df_dte(0:)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: ne_tau
        real(dp) :: s(size(ionization)), alpha(size(ionization)), ds(size(ionization)), &
            dalpha(size(ionization))
        call charge_state_rates(ionization, recombination, te, ne, s, alpha, ds, dalpha, status)
        if (status /= CHARGE_OK) return
        if (present(ne_tau)) then
            call charge_state_residence(s, alpha, ne_tau, f, status, ds, dalpha, df_dte)
        else
            call charge_state_coronal(s, alpha, f, status, ds, dalpha, df_dte)
        end if
    end subroutine

    pure logical function valid(s, alpha)
        real(dp), intent(in) :: s(:), alpha(:)
        valid = size(s) >= 1 .and. size(alpha) == size(s) .and. all(s >= 0) .and. all(alpha > 0)
    end function

    !> Tridiagonal I - x A: lower(k) multiplies f(k-1), upper(k) f(k+1).
    pure subroutine matrix(s, alpha, x, lower, diag, upper)
        real(dp), intent(in) :: s(:), alpha(:), x
        real(dp), intent(out) :: lower(0:), diag(0:), upper(0:)
        integer :: k, z
        z = size(s)
        lower = 0; upper = 0
        diag = 1
        do k = 0, z - 1
            diag(k) = diag(k) + x*s(k + 1)
            diag(k + 1) = diag(k + 1) + x*alpha(k + 1)
            lower(k + 1) = -x*s(k + 1)
            upper(k) = -x*alpha(k + 1)
        end do
    end subroutine

    !> A f for the rates s, alpha.
    pure function apply(s, alpha, f) result(y)
        real(dp), intent(in) :: s(:), alpha(:), f(0:)
        real(dp) :: y(0:size(s))
        integer :: k
        y = 0
        do k = 0, size(s) - 1
            y(k) = y(k) - s(k + 1)*f(k) + alpha(k + 1)*f(k + 1)
            y(k + 1) = y(k + 1) + s(k + 1)*f(k) - alpha(k + 1)*f(k + 1)
        end do
    end function

    !> I - x A is a column diagonally dominant M-matrix, so elimination
    !> without pivoting is stable.
    pure subroutine thomas(lower, diag, upper, rhs, x)
        real(dp), intent(in) :: lower(0:), diag(0:), upper(0:), rhs(0:)
        real(dp), intent(out) :: x(0:)
        real(dp) :: c(0:size(diag) - 1), d(0:size(diag) - 1), m
        integer :: k, n
        n = size(diag) - 1
        c(0) = upper(0)/diag(0)
        d(0) = rhs(0)/diag(0)
        do k = 1, n
            m = diag(k) - lower(k)*c(k - 1)
            c(k) = upper(k)/m
            d(k) = (rhs(k) - lower(k)*d(k - 1))/m
        end do
        x(n) = d(n)
        do k = n - 1, 0, -1
            x(k) = d(k) - c(k)*x(k + 1)
        end do
    end subroutine
end module milca_edge_charge_state
