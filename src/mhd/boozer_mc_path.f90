!> Orbits of boozer_mc over steps of fixed length, with their derivatives
!> (docs/markers.md), and the tables of the field in the form that the GPU takes.
!>
!> The state is y = (r cos(theta), r sin(theta), zeta, u = m v_par/(Z e B)), the parameters
!> are w = mu/(Z e) and km = m/(Z e). The steps are those of Dormand and Prince's fifth-order
!> formula in FortNum. JVP and VJP are the exact derivatives of the discrete map from
!> x = (y at the start, w, km) to y at the end: the variational equation in every stage,
!> and its transpose backwards over the stored steps.
module milca_boozer_mc_path
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_cubic_spline, only: cubic_spline_eval
    use fortnum_generated_rk54_dp_finish, only: fortnum_rk54_dp_finish
    use fortnum_generated_rk54_dp_stage2, only: fortnum_rk54_dp_stage2
    use fortnum_generated_rk54_dp_stage3, only: fortnum_rk54_dp_stage3
    use fortnum_generated_rk54_dp_stage4, only: fortnum_rk54_dp_stage4
    use fortnum_generated_rk54_dp_stage5, only: fortnum_rk54_dp_stage5
    use fortnum_generated_rk54_dp_stage6, only: fortnum_rk54_dp_stage6
    use fortnum_generated_rk54_dp_stage7, only: fortnum_rk54_dp_stage7
    use fortnum_status, only: fortnum_status_t
    use fortnum_tensor_bspline, only: tensor_bspline_axis_t, tensor_bspline_eval_hess
    use milca_boozer_mc, only: boozer_mc_field_t, boozer_mc_drift, boozer_mc_axis
    use milca_boozer_orbit_leaves, only: boozer_rates, boozer_rates_tangent, boozer_rates_adjoint
    implicit none
    private
    public :: boozer_mc_tables_t, boozer_mc_tables, boozer_mc_tableau, boozer_mc_path, &
        boozer_mc_path_jvp, boozer_mc_path_vjp
    integer, parameter, public :: PATH_INPUTS = 6
    !> orbits advanced together
    integer, parameter :: lanes = 32

    !> Piecewise polynomials of the field. Cell c = 1 .. cells of the radius holds
    !> (c - 3/2) h <= r <= (c - 1/2) h, h = 1/per_r, and t is the place in a cell from 0 to 1.
    type :: boozer_mc_tables_t
        integer :: degree = 0, cells = 0
        !> cells per unit of r, theta and zeta
        real(dp) :: per(3) = 0
        !> power of t, B-spline in the window, cell. Cells in the angles are all alike.
        real(dp), allocatable :: radial(:, :, :), angular(:, :)
        !> index of the first coefficient of the window, in the angles that of cell 1
        integer, allocatable :: first(:)
        integer :: first_angle(2) = 0
        !> iota, G and I: power of (s - low)/width, quantity, cell
        real(dp), allocatable :: profile(:, :, :), low(:), width(:)
    end type
contains

    subroutine boozer_mc_tables(f, t)
        type(boozer_mc_field_t), intent(in) :: f
        type(boozer_mc_tables_t), intent(out) :: t
        real(dp), allocatable :: copy(:, :)
        real(dp) :: h, ends(3, 2), slopes(3, 2)
        integer :: n, p, c, k
        n = size(f%r); p = f%b%degree
        t%degree = p; t%cells = n
        t%per = [(2*n - 1)/2.0_dp, f%b%axis(2)%n/f%b%axis(2)%period, &
            f%b%axis(3)%n/f%b%axis(3)%period]
        h = 1/t%per(1)
        allocate (t%radial(0:p, 0:p, n), t%first(n), t%profile(0:3, 3, n), t%low(n), t%width(n))
        do c = 1, n
            call pieces(f%b%axis(1), p, (c - 1.5_dp)*h, h, t%radial(:, :, c), t%first(c))
            t%low(c) = merge(0.0_dp, f%r(max(c - 1, 1))**2, c == 1)
            t%width(c) = f%r(c)**2 - t%low(c)
            do k = 1, 2
                associate (s => t%low(c) + (k - 1)*t%width(c))
                    call cubic_spline_eval(f%flux, s, ends(:2, k), slopes(:2, k))
                    call cubic_spline_eval(f%current, s, ends(3:, k), slopes(3:, k))
                end associate
            end do
            slopes = slopes*t%width(c)
            t%profile(0, :, c) = ends(:, 1)
            t%profile(1, :, c) = slopes(:, 1)
            t%profile(2, :, c) = 3*(ends(:, 2) - ends(:, 1)) - 2*slopes(:, 1) - slopes(:, 2)
            t%profile(3, :, c) = 2*(ends(:, 1) - ends(:, 2)) + slopes(:, 1) + slopes(:, 2)
        end do
        allocate (t%angular(0:p, 0:p), copy(0:p, 0:p))
        call pieces(f%b%axis(2), p, 0.0_dp, 1/t%per(2), t%angular, t%first_angle(1))
        call pieces(f%b%axis(3), p, 0.0_dp, 1/t%per(3), copy, t%first_angle(2))
    end subroutine boozer_mc_tables

    !> The B-splines that are not zero in the cell from low to low + h, as polynomials
    !> in (x - low)/h: the recurrence of Cox and de Boor with polynomials for numbers.
    subroutine pieces(ax, p, low, h, c, first)
        type(tensor_bspline_axis_t), intent(in) :: ax
        integer, intent(in) :: p
        real(dp), intent(in) :: low, h
        real(dp), intent(out) :: c(0:p, 0:p)
        integer, intent(out) :: first
        real(dp) :: lower(0:p), kept(0:p), a, b
        integer :: l, j, r
        l = lbound(ax%knots, 1) - 1 + count(ax%knots <= low + h/2)
        first = l - ax%qshift
        c = 0
        c(0, 0) = 1
        do j = 1, p
            kept = 0
            do r = 0, j - 1
                a = ax%knots(l + r + 1); b = ax%knots(l + r + 1 - j)
                lower = c(:, r)/(a - b)
                c(:, r) = kept + (a - low)*lower - h*raised(lower)
                kept = (low - b)*lower + h*raised(lower)
            end do
            c(:, j) = kept
        end do
    contains
        pure function raised(x) result(y)
            real(dp), intent(in) :: x(0:p)
            real(dp) :: y(0:p)
            y(0) = 0
            y(1:) = x(:p - 1)
        end function raised
    end subroutine pieces

    !> Stage i is at y + h sum_j a(j, i) k_j, stage 7 is the result, and h sum_j e(j) k_j its
    !> error. The numbers are read from the stages of FortNum.
    subroutine boozer_mc_tableau(a, e)
        real(dp), intent(out) :: a(7, 7), e(7)
        real(dp) :: k(7, 7), o(7), z(7), trial(7)
        integer :: i
        k = 0; o = 1; z = 0
        do i = 1, 7
            k(i, i) = 1
        end do
        a = 0
        call fortnum_rk54_dp_stage2(z, o, k(:, 1), a(:, 2))
        call fortnum_rk54_dp_stage3(z, o, k(:, 1), k(:, 2), a(:, 3))
        call fortnum_rk54_dp_stage4(z, o, k(:, 1), k(:, 2), k(:, 3), a(:, 4))
        call fortnum_rk54_dp_stage5(z, o, k(:, 1), k(:, 2), k(:, 3), k(:, 4), a(:, 5))
        call fortnum_rk54_dp_stage6(z, o, k(:, 1), k(:, 2), k(:, 3), k(:, 4), k(:, 5), a(:, 6))
        call fortnum_rk54_dp_stage7(z, o, k(:, 1), k(:, 3), k(:, 4), k(:, 5), k(:, 6), a(:, 7))
        call fortnum_rk54_dp_finish(z, o, k(:, 1), k(:, 3), k(:, 4), k(:, 5), k(:, 6), k(:, 7), &
            trial, e)
    end subroutine boozer_mc_tableau

    !> y after the given number of steps of h [s], one per orbit.
    subroutine boozer_mc_path(f, km, w, h, steps, y)
        type(boozer_mc_field_t), intent(in) :: f
        real(dp), intent(in) :: km, w(:), h(:)
        integer, intent(in) :: steps
        real(dp), intent(inout) :: y(:, :)
        real(dp) :: a(7, 7), e(7), k(4, lanes, 6), b(lanes)
        integer :: low, high, n, i
        call boozer_mc_tableau(a, e)
        !$omp parallel do schedule(dynamic) private(high, n, i, k, b)
        do low = 1, size(w), lanes
            high = min(low + lanes - 1, size(w))
            do n = 1, steps
                do i = 1, 6
                    call boozer_mc_drift(f, km, w(low:high), stage(y(:, low:high), h(low:high), &
                        a(:, i), k(:, :high - low + 1, :)), k(:, :high - low + 1, i), &
                        b(:high - low + 1))
                end do
                y(:, low:high) = stage(y(:, low:high), h(low:high), a(:, 7), &
                    k(:, :high - low + 1, :))
            end do
        end do
        !$omp end parallel do
    end subroutine boozer_mc_path

    !> Change dy of y at the end for the change dx of x. y is advanced as in boozer_mc_path.
    subroutine boozer_mc_path_jvp(f, km, w, h, steps, y, dx, dy)
        type(boozer_mc_field_t), intent(in) :: f
        real(dp), intent(in) :: km, w(:), h(:), dx(:, :)
        integer, intent(in) :: steps
        real(dp), intent(inout) :: y(:, :)
        real(dp), intent(out) :: dy(:, :)
        type(boozer_mc_tables_t) :: t
        real(dp) :: a(7, 7), e(7), k(4, lanes, 6), dk(4, lanes, 6)
        integer :: low, high, n, i, m
        call boozer_mc_tableau(a, e)
        call boozer_mc_tables(f, t)
        dy = dx(:4, :)
        !$omp parallel do schedule(dynamic) private(high, n, i, m, k, dk)
        do low = 1, size(w), lanes
            high = min(low + lanes - 1, size(w)); m = high - low + 1
            do n = 1, steps
                do i = 1, 6
                    call linear(f, t, km, w(low:high), stage(y(:, low:high), h(low:high), a(:, i), &
                        k(:, :m, :)), k(:, :m, i), stage(dy(:, low:high), h(low:high), a(:, i), &
                        dk(:, :m, :)), dx(5:, low:high), dk(:, :m, i))
                end do
                y(:, low:high) = stage(y(:, low:high), h(low:high), a(:, 7), k(:, :m, :))
                dy(:, low:high) = stage(dy(:, low:high), h(low:high), a(:, 7), dk(:, :m, :))
            end do
        end do
        !$omp end parallel do
    end subroutine boozer_mc_path_jvp

    !> Gradient g in x of the sum of ly times y at the end. y is advanced as in boozer_mc_path.
    !> All steps are kept, 32 bytes each per orbit.
    subroutine boozer_mc_path_vjp(f, km, w, h, steps, y, ly, g)
        type(boozer_mc_field_t), intent(in) :: f
        real(dp), intent(in) :: km, w(:), h(:), ly(:, :)
        integer, intent(in) :: steps
        real(dp), intent(inout) :: y(:, :)
        real(dp), intent(out) :: g(:, :)
        type(boozer_mc_tables_t) :: t
        real(dp) :: a(7, 7), e(7)
        integer :: low, high
        call boozer_mc_tableau(a, e)
        call boozer_mc_tables(f, t)
        !$omp parallel do schedule(dynamic) private(high)
        do low = 1, size(w), lanes
            high = min(low + lanes - 1, size(w))
            call backwards(f, t, a, km, w(low:high), h(low:high), steps, y(:, low:high), &
                ly(:, low:high), g(:, low:high))
        end do
        !$omp end parallel do
    end subroutine boozer_mc_path_vjp

    !> boozer_mc_path_vjp of one block of orbits
    subroutine backwards(f, t, a, km, w, h, steps, y, ly, g)
        type(boozer_mc_field_t), intent(in) :: f
        type(boozer_mc_tables_t), intent(in) :: t
        real(dp), intent(in) :: a(7, 7), km, w(:), h(:), ly(:, :)
        integer, intent(in) :: steps
        real(dp), intent(inout) :: y(:, :)
        real(dp), intent(out) :: g(:, :)
        real(dp) :: k(4, size(w), 6), at(4, size(w), 6), back(6, size(w), 6), &
            weight(4, size(w)), b(size(w)), last(4, size(w))
        real(dp), allocatable :: kept(:, :, :)
        integer :: n, i, j, o
        allocate (kept(4, size(w), steps))
        do n = 1, steps
            kept(:, :, n) = y
            call step()
        end do
        last = y
        g(:4, :) = ly; g(5:, :) = 0
        do n = steps, 1, -1
            y = kept(:, :, n)
            call step()
            do i = 6, 1, -1
                weight = a(i, 7)*g(:4, :)
                do j = i + 1, 6
                    weight = weight + a(i, j)*back(:4, :, j)
                end do
                do o = 1, size(w)
                    weight(:, o) = h(o)*weight(:, o)
                end do
                call transposed(f, t, km, w, at(:, :, i), weight, back(:, :, i))
            end do
            g = g + sum(back, dim=3)
        end do
        y = last
    contains
        ! One step, whose stages stay in at
        subroutine step()
            integer :: i
            do i = 1, 6
                at(:, :, i) = stage(y, h, a(:, i), k)
                call boozer_mc_drift(f, km, w, at(:, :, i), k(:, :, i), b)
            end do
            y = stage(y, h, a(:, 7), k)
        end subroutine step
    end subroutine backwards

    pure function stage(y, h, a, k) result(z)
        real(dp), intent(in) :: y(:, :), h(:), a(:), k(:, :, :)
        real(dp) :: z(size(y, 1), size(y, 2))
        integer :: j, o
        z = 0
        do j = 1, 6
            if (abs(a(j)) > 0) z = z + a(j)*k(:, :, j)
        end do
        do o = 1, size(h)
            z(:, o) = y(:, o) + h(o)*z(:, o)
        end do
    end function stage

    !> Fields and their derivatives up to the second at y, in the order of boozer_rates_tangent.
    subroutine fields(f, t, km, w, y, x)
        type(boozer_mc_field_t), intent(in) :: f
        type(boozer_mc_tables_t), intent(in) :: t
        real(dp), intent(in) :: km, w(:), y(:, :)
        real(dp), intent(out) :: x(:, :)
        real(dp) :: p(3, size(w)), v(2, size(w)), d(3, 2, size(w)), h(3, 3, 2, size(w)), q(3, 0:2), a(0:3, 3), z
        type(fortnum_status_t) :: fs
        integer :: o, c
        p(1, :) = max(hypot(y(1, :), y(2, :)), boozer_mc_axis)
        p(2, :) = atan2(y(2, :), y(1, :))
        p(3, :) = y(3, :)
        call tensor_bspline_eval_hess(f%b, p, v, d, h, fs)
        do o = 1, size(w)
            c = min(int(p(1, o)*t%per(1) + 0.5_dp) + 1, t%cells)
            z = (p(1, o)**2 - t%low(c))/t%width(c)
            a = t%profile(:, :, c)
            q(:, 0) = a(0, :) + z*(a(1, :) + z*(a(2, :) + z*a(3, :)))
            q(:, 1) = (a(1, :) + z*(2*a(2, :) + 3*z*a(3, :)))/t%width(c)
            q(:, 2) = (2*a(2, :) + 6*z*a(3, :))/t%width(c)**2
            x(:, o) = [cos(p(2, o)), sin(p(2, o)), p(1, o), y(4, o), w(o), km, v(1, o), d(:, 1, o), &
                v(2, o), d(2:, 2, o), q(:, 0), q(2:, 1), f%psi_s, &
                h(1, :, 1, o), h(2, 2:, 1, o), h(3, 3, 1, o), d(1, 2, o), h(1, 2:, 2, o), &
                h(2, 2:, 2, o), h(3, 3, 2, o), q(1, 1), q(2:, 2)]
        end do
    end subroutine fields

    !> Rates k at y and their change dk with dy and with dp = (dw, dkm).
    subroutine linear(f, t, km, w, y, k, dy, dp_, dk)
        type(boozer_mc_field_t), intent(in) :: f
        type(boozer_mc_tables_t), intent(in) :: t
        real(dp), intent(in) :: km, w(:), y(:, :), dy(:, :), dp_(:, :)
        real(dp), intent(out) :: k(:, :), dk(:, :)
        real(dp) :: x(34, size(w))
        integer :: o
        call fields(f, t, km, w, y, x)
        do o = 1, size(w)
            associate (z => x(:, o))
                call boozer_rates(z(1), z(2), z(3), z(4), z(5), z(6), z(7), z(8), z(9), z(10), z(11), &
                    z(12), z(13), z(14), z(15), z(16), z(17), z(18), z(19), k(1, o), k(2, o), &
                    k(3, o), k(4, o))
                call boozer_rates_tangent(z(1), z(2), z(3), z(4), z(5), z(6), z(7), z(8), z(9), &
                    z(10), z(11), z(12), z(13), z(14), z(15), z(16), z(17), z(18), z(19), z(20), &
                    z(21), z(22), z(23), z(24), z(25), z(26), z(27), z(28), z(29), z(30), z(31), &
                    z(32), z(33), z(34), dy(1, o), dy(2, o), dy(3, o), dy(4, o), dp_(1, o), &
                    dp_(2, o), dk(1, o), dk(2, o), dk(3, o), dk(4, o))
            end associate
        end do
    end subroutine linear

    !> The transpose of linear: weights l of the rates to those of y, w and km.
    subroutine transposed(f, t, km, w, y, l, g)
        type(boozer_mc_field_t), intent(in) :: f
        type(boozer_mc_tables_t), intent(in) :: t
        real(dp), intent(in) :: km, w(:), y(:, :), l(:, :)
        real(dp), intent(out) :: g(:, :)
        real(dp) :: x(34, size(w))
        integer :: o
        call fields(f, t, km, w, y, x)
        do o = 1, size(w)
            associate (z => x(:, o))
                call boozer_rates_adjoint(z(1), z(2), z(3), z(4), z(5), z(6), z(7), z(8), z(9), &
                    z(10), z(11), z(12), z(13), z(14), z(15), z(16), z(17), z(18), z(19), z(20), &
                    z(21), z(22), z(23), z(24), z(25), z(26), z(27), z(28), z(29), z(30), z(31), &
                    z(32), z(33), z(34), l(1, o), l(2, o), l(3, o), l(4, o), g(1, o), g(2, o), &
                    g(3, o), g(4, o), g(5, o), g(6, o))
            end associate
        end do
    end subroutine transposed
end module milca_boozer_mc_path
