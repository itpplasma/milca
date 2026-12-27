!> Prescribed plasma background for trace-impurity transport
!> (docs/edge-impurities.md), as an in-memory provider.
!>
!> A field line of length l runs along b from a low end (zeta = 0) to a
!> high end (zeta = l). With two targets, s = min(zeta, l - zeta) is the
!> distance to the nearer target and sigma = +1 below the midpoint, -1
!> above; with one target (high end a symmetry plane or open), s = zeta and
!> sigma = +1. Profiles are given as functions of s in the convention of
!> Stangeby (2000), p. 298: s increases upstream, a flow toward the target
!> is negative, E_par = -dphi/ds. Along b: v_b = sigma v_i, E_b = sigma
!> E_par, dT/dzeta = sigma dT/ds.
!>
!> Each temperature is constant, linear in s between s0 and s1 (constant
!> outside), or conduction limited, T^(7/2) = T_t^(7/2) + 7 f q (s - s0)/(2
!> kappa_0) for s > s0 (cf. Stangeby 2000, Eqs. 6.72 and 6.91). The flow
!> is v0 for s < s_v and 0 beyond, the field E0 for s < s_e and 0 beyond;
!> the density is uniform. The analytic background is uniform across the
!> field.
!>
!> A tabulated background (from a background file, imp_table_set) replaces
!> the analytic profiles: n, T_e, T_i, the flow along b and the potential
!> on nodes in zeta for columns at cross-field positions x. Along zeta
!> each column is a not-a-knot cubic spline, on each half of a line with
!> two targets separately (the profiles are functions of the distance to
!> the nearer target and need not be smooth at the midpoint), so the
!> parallel derivatives in E_par and in the thermal forces converge with
!> the node spacing. Between columns the values and their zeta-derivatives
!> are interpolated linearly in x; outside the columns the nearest column
!> holds.
module milca_edge_impurity_background
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_cubic_spline, only: cubic_spline_t, cubic_spline_init, cubic_spline_eval
    use milca_edge_background_leaves, only: conduction_profile
    implicit none
    private
    public :: imp_profile_t, imp_background_t, imp_state_t, imp_background_eval, imp_profile_eval
    public :: imp_table_t, imp_table_set
    public :: amu_si, epsilon0_si

    ! CODATA 2018
    real(dp), parameter :: amu_si = 1.66053906660e-27_dp, epsilon0_si = 8.8541878128e-12_dp

    integer, parameter, public :: PROFILE_CONSTANT = 0, PROFILE_LINEAR = 1, &
        PROFILE_CONDUCTION = 2

    type :: imp_profile_t
        integer :: kind = PROFILE_CONSTANT
        ! value (eV) below s0; gradient (eV/m) of the linear profile up to s1
        real(dp) :: value = 0, s0 = 0, s1 = huge(1.0_dp), gradient = 0
        ! conducted parallel heat flux (W/m^2), kappa_0 (W m^-1 eV^-7/2), f_cond
        real(dp) :: q = 0, kappa0 = 2000, fcond = 1
    end type

    ! value columns of a table
    integer, parameter, public :: TABLE_N = 1, TABLE_TE = 2, TABLE_TI = 3, TABLE_U = 4, &
        TABLE_PHI = 5, TABLE_FIELDS = 5

    !> Tabulated profiles: columns at x(:), splines in zeta on [0, l/2] (low)
    !> and [l/2, l] (high) with two targets, on [0, l] (low) otherwise.
    type :: imp_table_t
        real(dp), allocatable :: x(:)
        type(cubic_spline_t), allocatable :: low(:), high(:)
    end type

    type :: imp_background_t
        real(dp) :: length = 1
        logical :: two_targets = .true.
        real(dp) :: density = 1e19_dp
        type(imp_profile_t) :: te, ti
        ! te follows ti when te_equals_ti
        logical :: te_equals_ti = .true.
        real(dp) :: v0 = 0, s_v = huge(1.0_dp), e0 = 0, s_e = huge(1.0_dp)
        ! tabulated profiles replace the analytic ones when allocated
        type(imp_table_t), allocatable :: table
    end type

    !> Background at one point, along b (m^-3, eV, m/s, V/m, eV/m).
    type :: imp_state_t
        real(dp) :: n = 0, te = 0, ti = 0, v_b = 0, e_b = 0, dte = 0, dti = 0, s = 0, sigma = 1
    end type
contains

    !> Value and ds-derivative of a profile at s.
    pure subroutine imp_profile_eval(p, s, t, dt_ds)
        type(imp_profile_t), intent(in) :: p
        real(dp), intent(in) :: s
        real(dp), intent(out) :: t, dt_ds
        select case (p%kind)
        case (PROFILE_LINEAR)
            t = p%value + p%gradient*(min(max(s, p%s0), p%s1) - p%s0)
            dt_ds = merge(p%gradient, 0.0_dp, s > p%s0 .and. s < p%s1)
        case (PROFILE_CONDUCTION)
            if (s > p%s0) then
                call conduction_profile(min(s, p%s1) - p%s0, p%value, p%q, p%kappa0, p%fcond, t, dt_ds)
                if (s >= p%s1) dt_ds = 0
            else
                t = p%value; dt_ds = 0
            end if
        case default
            t = p%value; dt_ds = 0
        end select
    end subroutine

    !> Background at zeta along b and, for a tabulated background, at the
    !> cross-field position x (the first column when x is absent).
    pure subroutine imp_background_eval(b, zeta, st, x)
        type(imp_background_t), intent(in) :: b
        real(dp), intent(in) :: zeta
        type(imp_state_t), intent(out) :: st
        real(dp), intent(in), optional :: x
        real(dp) :: s, sig, vi, ep
        if (b%two_targets .and. zeta > b%length/2) then
            s = b%length - zeta; sig = -1
        else
            s = zeta; sig = 1
        end if
        st%s = s; st%sigma = sig
        if (allocated(b%table)) then
            if (present(x)) then
                call table_eval(b, zeta, x, st)
            else
                call table_eval(b, zeta, b%table%x(1), st)
            end if
            return
        end if
        st%n = b%density
        call imp_profile_eval(b%ti, s, st%ti, st%dti)
        if (b%te_equals_ti) then
            st%te = st%ti; st%dte = st%dti
        else
            call imp_profile_eval(b%te, s, st%te, st%dte)
        end if
        vi = merge(b%v0, 0.0_dp, s < b%s_v)
        ep = merge(b%e0, 0.0_dp, s < b%s_e)
        st%v_b = sig*vi
        st%e_b = sig*ep
        st%dte = sig*st%dte
        st%dti = sig*st%dti
    end subroutine

    !> Tabulates the background: values(i, j, k) of field k (TABLE_N ...
    !> TABLE_PHI: m^-3, eV, eV, m/s along b, V) at x(i) and zeta(j), zeta
    !> strictly increasing from 0 to b%length; with two targets the
    !> midpoint b%length/2 must be a node. At least four nodes per spline.
    !> status: 0 ok, 1 bad nodes or shapes.
    subroutine imp_table_set(b, x, zeta, values, status)
        type(imp_background_t), intent(inout) :: b
        real(dp), intent(in) :: x(:), zeta(:), values(:, :, :)
        integer, intent(out) :: status
        integer :: i, nz, jm, s1, s2
        real(dp) :: tol
        status = 1
        nz = size(zeta)
        if (size(x) < 1 .or. any(shape(values) /= [size(x), nz, TABLE_FIELDS])) return
        if (nz < 4) return
        if (any(x(2:) <= x(:size(x) - 1)) .or. any(zeta(2:) <= zeta(:nz - 1))) return
        tol = 1e-12_dp*b%length
        if (abs(zeta(1)) > tol .or. abs(zeta(nz) - b%length) > tol) return
        jm = nz
        if (b%two_targets) then
            jm = minloc(abs(zeta - b%length/2), 1)
            if (abs(zeta(jm) - b%length/2) > tol .or. jm < 4 .or. nz - jm + 1 < 4) return
        end if
        if (allocated(b%table)) deallocate (b%table)
        allocate (b%table)
        b%table%x = x
        allocate (b%table%low(size(x)), b%table%high(size(x)))
        do i = 1, size(x)
            call cubic_spline_init(zeta(:jm), values(i, :jm, :), b%table%low(i), s1)
            s2 = 0
            if (b%two_targets) call cubic_spline_init(zeta(jm:), values(i, jm:, :), &
                b%table%high(i), s2)
            if (s1 /= 0 .or. s2 /= 0) then
                deallocate (b%table)
                return
            end if
        end do
        status = 0
    end subroutine

    pure subroutine table_eval(b, zeta, x, st)
        type(imp_background_t), intent(in) :: b
        real(dp), intent(in) :: zeta, x
        type(imp_state_t), intent(inout) :: st
        real(dp) :: v(TABLE_FIELDS), d(TABLE_FIELDS), v2(TABLE_FIELDS), d2(TABLE_FIELDS), w
        integer :: i, n
        n = size(b%table%x)
        i = 1
        do while (i < n - 1 .and. x >= b%table%x(min(i + 1, n)))
            i = i + 1
        end do
        call column_eval(b, i, zeta, v, d)
        if (n > 1) then
            w = min(max((x - b%table%x(i))/(b%table%x(i + 1) - b%table%x(i)), 0.0_dp), 1.0_dp)
            call column_eval(b, i + 1, zeta, v2, d2)
            v = (1 - w)*v + w*v2
            d = (1 - w)*d + w*d2
        end if
        st%n = v(TABLE_N); st%te = v(TABLE_TE); st%ti = v(TABLE_TI)
        st%v_b = v(TABLE_U)
        st%e_b = -d(TABLE_PHI)
        st%dte = d(TABLE_TE); st%dti = d(TABLE_TI)
    end subroutine

    pure subroutine column_eval(b, i, zeta, v, d)
        type(imp_background_t), intent(in) :: b
        integer, intent(in) :: i
        real(dp), intent(in) :: zeta
        real(dp), intent(out) :: v(:), d(:)
        real(dp) :: z
        z = min(max(zeta, 0.0_dp), b%length)
        if (b%two_targets .and. z > b%length/2) then
            call cubic_spline_eval(b%table%high(i), z, v, d)
        else
            call cubic_spline_eval(b%table%low(i), z, v, d)
        end if
    end subroutine
end module milca_edge_impurity_background
