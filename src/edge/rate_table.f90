!> Tabulated rate coefficient k(T_e, n_e) with its derivatives.
!>
!> The table is interpolated by a cubic not-a-knot spline in T_e and, for
!> more than one density column, the tensor-product cubic spline in
!> (T_e, n_e) from FortNum; both reproduce cubic polynomials exactly and are
!> C^2, so implicit solves see continuous Jacobians. A single density column
!> declares a density-independent rate. Queries outside the tabulated domain
!> are rejected, never extrapolated. Units are those of the table axes.
!> A logarithmic table interpolates ln k in (ln T_e, ln n_e) instead, for
!> data that span decades; the axes may then be any positive pair, such as an
!> impact energy for a cross section or a yield.
module milca_edge_rate_table
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_status, only: fortnum_status_t, FORTNUM_OK
    use fortnum_cubic_spline, only: cubic_spline_t, cubic_spline_init, cubic_spline_eval
    use fortnum_tensor_bspline, only: tensor_bspline_t, tensor_bspline_init, &
        tensor_bspline_eval_grad
    implicit none
    private
    public :: rate_table_t, rate_table_build, rate_table_eval

    integer, parameter, public :: RATE_OK = 0, RATE_INVALID_TABLE = 1, &
        RATE_OUT_OF_TABLE = 2, RATE_NOT_BUILT = 3

    type :: rate_table_t
        logical :: built = .false., density_dependent = .false., logarithmic = .false.
        real(dp) :: te_range(2) = 0.0_dp, ne_range(2) = 0.0_dp
        type(cubic_spline_t) :: te_spline
        type(tensor_bspline_t) :: spline
        character(64) :: provenance = ''
    end type
contains
    !> rate(i, j) = k(te(i), ne(j)); grids strictly increasing and positive,
    !> at least four temperatures and either one or at least four densities.
    !> A logarithmic table needs strictly positive rates.
    subroutine rate_table_build(table, te, ne, rate, provenance, status, logarithmic)
        type(rate_table_t), intent(out) :: table
        real(dp), intent(in) :: te(:), ne(:), rate(:, :)
        character(*), intent(in) :: provenance
        integer, intent(out) :: status
        logical, intent(in), optional :: logarithmic
        type(fortnum_status_t) :: spline_status
        integer :: code

        status = RATE_INVALID_TABLE
        if (size(te) < 4 .or. (size(ne) /= 1 .and. size(ne) < 4)) return
        if (size(rate, 1) /= size(te) .or. size(rate, 2) /= size(ne)) return
        if (.not. (increasing_positive(te) .and. increasing_positive(ne))) return
        if (.not. all(rate >= 0)) return
        if (present(logarithmic)) table%logarithmic = logarithmic
        if (table%logarithmic .and. .not. all(rate > 0)) return
        table%density_dependent = size(ne) > 1
        if (table%density_dependent .and. table%logarithmic) then
            call tensor_bspline_init(table%spline, log(te), log(ne), &
                reshape(log(rate), [1, shape(rate)]), 3, [.false., .false.], &
                [0.0_dp, 0.0_dp], spline_status)
            if (spline_status%code /= FORTNUM_OK) return
        else if (table%density_dependent) then
            call tensor_bspline_init(table%spline, te, ne, reshape(rate, [1, shape(rate)]), &
                3, [.false., .false.], [0.0_dp, 0.0_dp], spline_status)
            if (spline_status%code /= FORTNUM_OK) return
        else if (table%logarithmic) then
            call cubic_spline_init(log(te), log(rate), table%te_spline, code)
            if (code /= 0) return
        else
            call cubic_spline_init(te, rate, table%te_spline, code)
            if (code /= 0) return
        end if
        table%te_range = [te(1), te(size(te))]
        table%ne_range = [ne(1), ne(size(ne))]
        table%provenance = provenance
        table%built = .true.
        status = RATE_OK
    end subroutine

    subroutine rate_table_eval(table, te, ne, k, dk_dte, dk_dne, status)
        type(rate_table_t), intent(in) :: table
        real(dp), intent(in) :: te, ne
        real(dp), intent(out) :: k, dk_dte, dk_dne
        integer, intent(out) :: status
        type(fortnum_status_t) :: spline_status
        real(dp) :: f(1, 1), df(2, 1, 1), value(1), slope(1)

        k = 0; dk_dte = 0; dk_dne = 0
        status = RATE_NOT_BUILT
        if (.not. table%built) return
        status = RATE_OUT_OF_TABLE
        if (.not. (te >= table%te_range(1) .and. te <= table%te_range(2))) return
        if (table%density_dependent) then
            if (.not. (ne >= table%ne_range(1) .and. ne <= table%ne_range(2))) return
            if (table%logarithmic) then
                call tensor_bspline_eval_grad(table%spline, reshape([log(te), log(ne)], [2, 1]), &
                    f, df, spline_status)
                if (spline_status%code /= FORTNUM_OK) return
                k = exp(f(1, 1)); dk_dte = k*df(1, 1, 1)/te; dk_dne = k*df(2, 1, 1)/ne
            else
                call tensor_bspline_eval_grad(table%spline, reshape([te, ne], [2, 1]), &
                    f, df, spline_status)
                if (spline_status%code /= FORTNUM_OK) return
                k = f(1, 1); dk_dte = df(1, 1, 1); dk_dne = df(2, 1, 1)
            end if
        else if (table%logarithmic) then
            call cubic_spline_eval(table%te_spline, log(te), value, slope)
            k = exp(value(1)); dk_dte = k*slope(1)/te
        else
            call cubic_spline_eval(table%te_spline, te, value, slope)
            k = value(1); dk_dte = slope(1)
        end if
        status = RATE_OK
    end subroutine

    pure logical function increasing_positive(x) result(ok)
        real(dp), intent(in) :: x(:)
        ok = x(1) > 0
        if (size(x) > 1) ok = ok .and. all(x(2:) > x(:size(x) - 1))
    end function
end module milca_edge_rate_table
