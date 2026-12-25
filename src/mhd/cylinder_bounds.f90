module milca_cylinder_bounds
    ! Proven bounds of the lowest ideal-MHD eigenvalue omega^2 < 0 of a screw pinch with a
    ! wall on the plasma or in vacuum (docs/stability-flux-coordinates.md, "Bounds in the cylinder").
    !
    ! With z = (r x', x, div xi, xi_z) and a(r; g2) the form of dw_cylinder_form,
    !     E(xi) = int (a_ij z_i z_j) r dr = 2 dW + g2 int |xi|^2.
    ! Lower bound: for any continuous w(r) the edge condition x(a) = 0 gives
    !     E = int [a_ij z_i z_j + 2 w z_1 x + (2 w + r w') x^2] r dr,
    ! the integral of d(r^2 w x^2)/dr being zero. If the matrix of the bracket is positive
    ! definite at every r, then E > 0 and omega^2 >= -g2.
    ! Upper bound: E(xi) < 0 for one displacement xi gives omega^2 < -g2.
    ! m = 0 has z = (r u', u, div xi, t) of dw_axisymmetric_form with x = r u, and u in place of x.
    ! A free edge adds v psi(a)^2 with psi = r b_r = r F x, and v itself is bounded in the same way.
    ! w and xi come from the solution in floating point. Interval arithmetic decides both.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_interval, only: interval_t, interval, operator(+), operator(-), operator(*), &
        operator(/), mid, width
    use fortnum_idual, only: idual_t, operator(+), operator(-), operator(*), operator(/), &
        operator(**)
    use milca_ideal_dw_leaves, only: dw_cylinder_form, dw_cylinder_form_interval, dw_axisymmetric_form, &
        dw_axisymmetric_form_interval
    implicit none
    private
    public :: screw_pinch_t, screw_pinch_bounds

    !> B = r b e_theta + bz e_z with b and bz polynomials in r^2, constant term first, in
    !> units with mu_0 = density = 1, for the harmonic exp(i(m theta + k z)), k /= 0 if m = 0.
    type :: screw_pinch_t
        real(dp), allocatable :: b(:), bz(:)
        !> Radius of plasma and wall, pressure there and adiabatic index
        real(dp) :: a = 1, edge_pressure = 0, gam = 5.0_dp/3
        !> div xi = 0, the limit of a large adiabatic index
        logical :: incompressible = .false.
        integer :: m = 1
        real(dp) :: k = 1
        !> Plasma in vacuum, up to an ideal wall at the radius wall or to infinity (wall = 0).
        !> B is continuous at the edge, so that edge_pressure = 0.
        logical :: free = .false.
        real(dp) :: wall = 0
    end type screw_pinch_t

    !> At the nodes, in units of r^order: x, y (shoot) and their slopes, and div xi and z_4
    type :: solution_t
        real(dp), allocatable :: x(:), dx(:), y(:), dy(:), d(:), z(:)
    end type solution_t

    integer, parameter :: packed(4, 4) = reshape([1, 2, 4, 7, 2, 3, 5, 8, 4, 5, 6, 9, 7, 8, 9, 10], &
        [4, 4])
contains
    subroutine screw_pinch_bounds(pinch, lower, upper, status, tol)
        ! lower <= omega^2 <= upper for the lowest eigenvalue. status 0, 1 for invalid
        ! data, 2 if no growth is found (nothing is proven then), 3 if a bound is missing.
        type(screw_pinch_t), intent(in) :: pinch
        real(dp), intent(out) :: lower, upper
        integer, intent(out) :: status
        !> Aimed (upper - lower)/|omega^2|, default 1e-6. Wider bounds if that fails.
        real(dp), intent(in), optional :: tol
        integer, parameter :: coarse = 200, n = 1000, tries = 6
        real(dp), allocatable :: r(:)
        type(solution_t) :: trial
        type(interval_t) :: edge
        real(dp) :: rate2, from, to, step, weaker, aim
        integer :: i
        logical :: crosses
        lower = -huge(1.0_dp); upper = huge(1.0_dp); status = 1
        aim = 1.0e-6_dp
        if (present(tol)) aim = tol
        if (.not. (allocated(pinch%b) .and. allocated(pinch%bz)) .or. &
            .not. (pinch%a > 0 .and. aim > 0)) return
        if (pinch%m == 0 .and. .not. abs(pinch%k) > 0) return
        if (size(pinch%b) < 1 .or. size(pinch%bz) < 1) return
        edge = interval(0.0_dp)
        if (pinch%free) then
            if (abs(pinch%edge_pressure) > 0) return
            if (pinch%wall > 0 .and. .not. pinch%wall > pinch%a) return
            if (.not. (pinch%wall > 0 .or. abs(pinch%k) > 0)) return
            call vacuum_energy(pinch, edge, status)
            if (status /= 0) return
        end if
        status = 2
        r = grid(pinch%a, coarse)
        from = 1.0e-10_dp
        call shoot(pinch, from, r, crosses, edge)
        if (.not. crosses) return
        to = 2*from
        do
            call shoot(pinch, to, r, crosses, edge)
            if (.not. crosses) exit
            from = to; to = 4*to
        end do
        do while (to - from > 1.0e-13_dp*to)
            rate2 = (from + to)/2
            call shoot(pinch, rate2, r, crosses, edge)
            if (crosses) then
                from = rate2
            else
                to = rate2
            end if
        end do
        status = 0
        r = grid(pinch%a, n)
        do i = 0, tries
            step = aim/3*4.0_dp**i
            ! With P (1 - weaker) the margin of the matrix grows like y^2, which stays large
            ! at the edge, above the errors of the cubics and of rounding.
            weaker = step
            do
                call shoot(pinch, to*(1 + step), r, crosses, edge, trial, weaker)
                if (.not. crosses .or. weaker < 1.0e-6_dp*step) exit
                weaker = weaker/4
            end do
            if (crosses) cycle
            rate2 = to*(1 + 2*step)
            if (.not. positive(pinch, rate2, r, trial, edge)) cycle
            lower = -rate2
            exit
        end do
        call shoot(pinch, to, r, crosses, edge, trial)
        if (.not. pinch%free) trial%x(n) = 0
        do i = 0, tries
            step = aim/3*4.0_dp**i
            rate2 = to*(1 - step)
            if (.not. negative(pinch, rate2, r, trial, edge)) cycle
            upper = -rate2
            exit
        end do
        if (lower <= -huge(1.0_dp) .or. upper >= huge(1.0_dp)) status = 3
    end subroutine screw_pinch_bounds

    pure function grid(a, n) result(r)
        ! Fine at the edge, where w is steep once the rate is close to the eigenvalue.
        real(dp), intent(in) :: a
        integer, intent(in) :: n
        real(dp) :: r(0:n)
        integer :: i
        r = [(a*(1 - (1 - real(i, dp)/n)**2), i=0, n)]
        r(n) = a
    end function grid

    pure integer function order(pinch)
        ! x, or u for m = 0, is r^order times a smooth function next to the axis.
        type(screw_pinch_t), intent(in) :: pinch
        order = max(abs(pinch%m) - 1, 0)
    end function order

    pure subroutine form(pinch, r, g2, a, da)
        ! a_ij(r) and da_ij/dr, enclosed over the interval r.
        type(screw_pinch_t), intent(in) :: pinch
        type(interval_t), intent(in) :: r, g2
        type(interval_t), intent(out) :: a(10), da(10)
        type(interval_t) :: c(8)
        c = profiles(pinch, r)
        if (pinch%m == 0) then
            call dw_axisymmetric_form_interval(r, interval(pinch%k), g2, c(1), c(2), &
                c(3), c(4), c(5), c(6), c(7), c(8), a(1), a(2), a(3), a(4), a(5), a(6), a(7), a(8), &
                a(9), a(10), da(1), da(2), da(3), da(4), da(5), da(6), da(7), da(8), da(9), da(10))
            return
        end if
        call dw_cylinder_form_interval(r, interval(pinch%m), interval(pinch%k), g2, c(1), c(2), &
            c(3), c(4), c(5), c(6), c(7), c(8), a(1), a(2), a(3), a(4), a(5), a(6), a(7), a(8), &
            a(9), a(10), da(1), da(2), da(3), da(4), da(5), da(6), da(7), da(8), da(9), da(10))
    end subroutine form

    pure function profiles(pinch, r) result(c)
        ! b and bz with two derivatives in r, gam p with one
        type(screw_pinch_t), intent(in) :: pinch
        type(interval_t), intent(in) :: r
        type(interval_t) :: c(8), s
        s = r*r
        c(1:3) = jet(pinch%b); c(4:6) = jet(pinch%bz)
        c(7) = pinch%gam*(interval(pinch%edge_pressure) + drop(interval(pinch%a)*interval(pinch%a)) &
            - drop(s))
        c(8) = -(pinch%gam*(c(4)*c(5) + (2.0_dp*c(1) + r*c(2))*r*c(1)))
    contains
        pure function jet(c) result(f)
            ! c(r^2) and its first two derivatives in r
            real(dp), intent(in) :: c(:)
            type(interval_t) :: f(3), ds, dss
            integer :: i
            f(1) = interval(0.0_dp); ds = f(1); dss = f(1)
            do i = size(c), 1, -1
                dss = dss*s + 2.0_dp*ds
                ds = ds*s + f(1)
                f(1) = f(1)*s + interval(c(i))
            end do
            f(2) = 2.0_dp*r*ds
            f(3) = 2.0_dp*ds + 4.0_dp*s*dss
        end function jet

        pure type(interval_t) function drop(t)
            ! p(0) - p(r^2 = t) = bz^2/2 + int (b^2 + (t/2) d(b^2)/dt) dt up to a constant
            type(interval_t), intent(in) :: t
            type(interval_t) :: axial, power
            integer :: i, j, l
            axial = interval(0.0_dp)
            do i = size(pinch%bz), 1, -1
                axial = axial*t + interval(pinch%bz(i))
            end do
            drop = axial*axial/2.0_dp
            power = t
            do l = 0, 2*(size(pinch%b) - 1)
                do i = max(0, l - size(pinch%b) + 1), min(l, size(pinch%b) - 1)
                    j = l - i
                    drop = drop + interval(pinch%b(i + 1))*interval(pinch%b(j + 1))*power &
                        *interval(l + 2)/interval(2*(l + 1))
                end do
                power = power*t
            end do
        end function drop
    end function profiles

    subroutine shoot(pinch, g2, r, crosses, edge, solution, weaker)
        ! The displacement x(r) that leaves E stationary and is regular on the axis, with
        ! y = P r x' + Q x in floating point:
        !     r x' = (y - Q x)/P,   r y' = Q r x' + S x - 2 y.
        ! crosses: x has a zero in (0, a], or its energy with that of the vacuum, edge x^2, is
        ! negative, so that omega^2 < -g2 up to rounding.
        ! weaker: P (1 - weaker) in place of P.
        type(screw_pinch_t), intent(in) :: pinch
        real(dp), intent(in) :: g2, r(0:)
        logical, intent(out) :: crosses
        type(interval_t), intent(in) :: edge
        type(solution_t), intent(out), optional :: solution
        real(dp), intent(in), optional :: weaker
        real(dp) :: at, u(2), c(3), side(2, 2), h
        integer :: i, j, n, power
        integer, parameter :: parts = 4, first = 40
        n = ubound(r, 1); power = order(pinch)
        if (present(solution)) allocate (solution%x(0:n), solution%dx(0:n), solution%y(0:n), &
            solution%dy(0:n), solution%d(0:n), solution%z(0:n))
        crosses = .false.
        call reduced(0.0_dp, c, side)
        u = [1.0_dp, power*c(1) + c(2)]
        if (present(solution)) call store(0)
        ! From the axis to the first node in steps of equal ratio
        at = 1.0e-3_dp*r(1)
        do i = 1, first
            h = at*(1000.0_dp**(1.0_dp/first) - 1)
            if (i == first) h = r(1) - at
            call advance()
        end do
        do i = 1, n
            if (i > 1) then
                h = (r(i) - r(i - 1))/parts
                do j = 1, parts
                    if (j == parts) h = r(i) - at
                    call advance()
                end do
            end if
            at = r(i)
            if (present(solution)) call store(i)
            if (u(1) <= 0) then
                crosses = .true.
                return
            end if
        end do
        if (pinch%free) crosses = u(2) + edge%lo*u(1) <= 0
    contains
        subroutine reduced(at, c, side)
            ! The form at the best z_3 and z_4 = -side (z_1, z_2): P, Q, S
            real(dp), intent(in) :: at
            real(dp), intent(out) :: c(3), side(2, 2)
            real(dp) :: v(4, 4), l, a(10), da(10), p(8)
            integer :: k
            p = mid(profiles(pinch, interval(at)))
            if (pinch%m == 0) then
                call dw_axisymmetric_form(at, pinch%k, g2, p(1), p(2), p(3), p(4), &
                    p(5), p(6), p(7), p(8), a(1), a(2), a(3), a(4), a(5), a(6), a(7), a(8), a(9), &
                    a(10), da(1), da(2), da(3), da(4), da(5), da(6), da(7), da(8), da(9), da(10))
            else
                call dw_cylinder_form(at, real(pinch%m, dp), pinch%k, g2, p(1), p(2), p(3), p(4), &
                    p(5), p(6), p(7), p(8), a(1), a(2), a(3), a(4), a(5), a(6), a(7), a(8), a(9), &
                    a(10), da(1), da(2), da(3), da(4), da(5), da(6), da(7), da(8), da(9), da(10))
            end if
            v = reshape(a([packed]), [4, 4])
            if (pinch%incompressible) then
                side(1, :) = 0
                side(2, :) = v(4, 1:2)/v(4, 4)
            else
                l = v(3, 3)*v(4, 4) - v(3, 4)**2
                do k = 1, 2
                    side(1, k) = (v(4, 4)*v(3, k) - v(3, 4)*v(4, k))/l
                    side(2, k) = (v(3, 3)*v(4, k) - v(3, 4)*v(3, k))/l
                end do
            end if
            c(1) = v(1, 1) - dot_product(v(3:4, 1), side(:, 1))
            if (present(weaker)) c(1) = c(1)*(1 - weaker)
            c(2) = v(1, 2) - dot_product(v(3:4, 1), side(:, 2))
            c(3) = v(2, 2) - dot_product(v(3:4, 2), side(:, 2))
        end subroutine reduced

        function slopes(at, u) result(f)
            ! r du/dr for u = (x, y)/r^power
            real(dp), intent(in) :: at, u(2)
            real(dp) :: f(2), c(3), side(2, 2)
            call reduced(at, c, side)
            f(1) = (u(2) - c(2)*u(1))/c(1)
            f(2) = c(2)*f(1) + c(3)*u(1) - 2*u(2)
            f = f - power*u
        end function slopes

        subroutine advance()
            real(dp) :: k1(2), k2(2), k3(2), k4(2)
            k1 = slopes(at, u)/at
            k2 = slopes(at + h/2, u + h/2*k1)/(at + h/2)
            k3 = slopes(at + h/2, u + h/2*k2)/(at + h/2)
            k4 = slopes(at + h, u + h*k3)/(at + h)
            u = u + h/6*(k1 + 2*k2 + 2*k3 + k4)
            at = at + h
        end subroutine advance

        subroutine store(i)
            integer, intent(in) :: i
            real(dp) :: f(2)
            f = 0
            if (i > 0) f = slopes(r(i), u)
            call reduced(r(i), c, side)
            solution%d(i) = -dot_product(side(1, :), [f(1) + power*u(1), u(1)])
            solution%z(i) = -dot_product(side(2, :), [f(1) + power*u(1), u(1)])
            if (i > 0) f = f/r(i)
            solution%x(i) = u(1); solution%dx(i) = f(1)
            solution%y(i) = u(2); solution%dy(i) = f(2)
        end subroutine store
    end subroutine shoot

    logical function positive(pinch, g2, r, s, edge)
        ! Whether the matrix of the bracket is proven positive definite on [0, a] for
        ! w = -y/x, x and y the cubics with the values and slopes of s at the nodes. Row and
        ! column of the second variable carry the factor x > 0, which removes all quotients
        ! and with them the steep w next to the edge.
        type(screw_pinch_t), intent(in) :: pinch
        real(dp), intent(in) :: g2, r(0:)
        type(solution_t), intent(in) :: s
        type(interval_t), intent(in) :: edge
        type(interval_t) :: rest
        integer :: i
        positive = .true.
        if (pinch%free) then
            ! a^2 (edge - w) x^2 is what the integrated term leaves on the edge
            i = ubound(r, 1)
            rest = interval(s%y(i)) + interval(edge%lo)*interval(s%x(i))
            positive = rest%lo >= 0
        end if
        !$omp parallel do schedule(dynamic, 32) reduction(.and.:positive)
        do i = 1, ubound(r, 1)
            if (positive) positive = part(i, 0.0_dp, 1.0_dp, 0)
        end do
        !$omp end parallel do
    contains
        recursive logical function part(i, from, to, depth) result(yes)
            ! On the part from..to, in [0, 1], of cell i
            integer, intent(in) :: i, depth
            real(dp), intent(in) :: from, to
            integer, parameter :: deepest = 14
            real(dp) :: centre
            type(idual_t) :: pivots(4), middle(4)
            type(interval_t) :: last
            centre = (from + to)/2
            pivots = eliminate(i, interval(from, to))
            middle = eliminate(i, interval(centre))
            ! Mean value theorem for the last pivot, which is small everywhere
            last = middle(4)%v + (interval(from, to) - interval(centre))*pivots(4)%d(1)
            yes = all(pivots(1:3)%v%lo > 0) .and. last%lo > 0
            if (yes .or. depth == deepest) return
            yes = part(i, from, centre, depth + 1)
            if (yes) yes = part(i, centre, to, depth + 1)
        end function part

        function eliminate(i, t) result(pivots)
            ! Pivots of xi_z, div xi, r x' and x with their derivatives in t
            integer, intent(in) :: i
            type(interval_t), intent(in) :: t
            type(idual_t) :: pivots(4)
            integer, parameter :: order(4) = [4, 3, 1, 2]
            type(idual_t) :: v(4, 4), x, dx, y, dy, rt, factor
            type(interval_t) :: h, a(10), da(10), jet(3)
            integer :: p, q, l
            h = interval(r(i)) - interval(r(i - 1))
            rt = dual(interval(r(i - 1)) + h*t, h)
            call form(pinch, rt%v, interval(g2), a, da)
            do q = 1, 4
                do p = 1, 4
                    v(p, q) = dual(a(packed(p, q)), da(packed(p, q))*h)
                end do
            end do
            jet = cubic(s%x(i - 1), s%x(i), s%dx(i - 1), s%dx(i), h, t)
            x = dual(jet(1), jet(2)); dx = dual(jet(2)/h, jet(3)/h)
            jet = cubic(s%y(i - 1), s%y(i), s%dy(i - 1), s%dy(i), h, t)
            y = dual(jet(1), jet(2)); dy = dual(jet(2)/h, jet(3)/h)
            pivots = dual(interval(0.0_dp), interval(0.0_dp))
            if (.not. x%v%lo > 0) return
            v(2, :) = x*v(2, :); v(:, 2) = v(:, 2)*x
            v(1, 2) = v(1, 2) - y; v(2, 1) = v(1, 2)
            v(2, 2) = v(2, 2) - 2.0_dp*(x*y) - rt*(x*dy - y*dx)
            pivots(2) = dual(interval(1.0_dp), interval(0.0_dp))
            do l = 1, 3
                p = order(l)
                if (p == 3 .and. pinch%incompressible) cycle
                pivots(l) = v(p, p)
                if (.not. pivots(l)%v%lo > 0) return
                do q = l + 1, 4
                    factor = v(p, order(q))/v(p, p)
                    v(order(q), order(q:)) = v(order(q), order(q:)) - factor*v(p, order(q:))
                    v(order(q:), order(q)) = v(order(q), order(q:))
                end do
            end do
            pivots(4) = v(2, 2)
        end function eliminate
    end function positive

    logical function negative(pinch, g2, r, s, edge)
        ! Whether E < 0 is proven for x = r^order times the cubic with the values and
        ! slopes of s at the nodes, and z_3 and z_4 linear between their values there,
        ! times the same power.
        type(screw_pinch_t), intent(in) :: pinch
        real(dp), intent(in) :: g2, r(0:)
        type(solution_t), intent(in) :: s
        type(interval_t), intent(in) :: edge
        type(interval_t) :: total
        type(idual_t) :: f
        integer, parameter :: parts = 32 ! a power of two, so that the ends are exact
        real(dp), parameter :: l = 1.0_dp/parts
        type(interval_t) :: cell(ubound(r, 1))
        integer :: i, j
        !$omp parallel do schedule(static) private(j, f, total)
        do i = 1, ubound(r, 1)
            total = interval(0.0_dp)
            do j = 1, parts
                f = density(i, interval((j - 0.5_dp)*l))
                total = total + f%v*l
                ! |int f dt - l f(middle)| <= l^2 (max f' - min f')/8 on a part of length l
                f = density(i, interval((j - 1)*l, j*l))
                total = total + interval(-1.0_dp, 1.0_dp)*interval(width(f%d(1)))*(l*l/8)
            end do
            cell(i) = total
        end do
        !$omp end parallel do
        total = interval(0.0_dp)
        if (pinch%free) then
            total = interval(s%x(ubound(r, 1)))
            total = interval(edge%hi)*(total*total)
            do i = 1, 2*(order(pinch) + 1)
                total = total*interval(pinch%a)
            end do
        end if
        do i = 1, size(cell)
            total = total + cell(i)
        end do
        negative = total%hi < 0
    contains
        function density(i, t) result(f)
            ! a_jk v_j v_k r dr/dt and its derivative in t
            integer, intent(in) :: i
            type(interval_t), intent(in) :: t
            type(idual_t) :: f, v(4), rt, row, x
            type(interval_t) :: h, a(10), da(10), jet(3)
            integer :: j, k
            h = interval(r(i)) - interval(r(i - 1))
            rt = dual(interval(r(i - 1)) + h*t, h)
            call form(pinch, rt%v, interval(g2), a, da)
            jet = cubic(s%x(i - 1), s%x(i), s%dx(i - 1), s%dx(i), h, t)
            x = dual(jet(1), jet(2))
            v(1) = rt*dual(jet(2)/h, jet(3)/h) + interval(order(pinch))*x
            v(2) = x
            v(3) = line(s%d(i - 1), s%d(i), t); v(4) = line(s%z(i - 1), s%z(i), t)
            f = dual(interval(0.0_dp), interval(0.0_dp))
            do j = 1, 4
                row = dual(interval(0.0_dp), interval(0.0_dp))
                do k = 1, 4
                    row = row + dual(a(packed(j, k)), da(packed(j, k))*h)*v(k)
                end do
                f = f + v(j)*row
            end do
            f = f*rt**(2*order(pinch) + 1)*h
        end function density

        type(idual_t) function line(left, right, t)
            real(dp), intent(in) :: left, right
            type(interval_t), intent(in) :: t
            type(interval_t) :: rise
            rise = interval(right) - interval(left)
            line = dual(interval(left) + rise*t, rise)
        end function line
    end function negative

    subroutine vacuum_energy(pinch, edge, status)
        ! edge = F^2 v, F = m b + k bz at r = a, or (a F)^2 v for m = 0, with the least energy
        ! v psi(a)^2 of the vacuum
        !     int [P psi'^2 + psi^2/r] dr,   P = r/(m^2 + k^2 r^2),   psi = r b_r,
        ! where div b = 0 and the best b_theta and b_z are used. psi = 0 on the wall. With a
        ! function W >= 0 the energy is
        !     int [P psi'^2 + 2 W psi psi' + (W' + 1/r) psi^2] dr + W(a) psi(a)^2 - W psi^2 at the end,
        ! hence v >= W(a) if the bracket is positive. W = 1/(|k| r + max(|m|, 1)) is such a function for
        ! all r and bounds the energy beyond the last node without a wall.
        type(screw_pinch_t), intent(in) :: pinch
        type(interval_t), intent(out) :: edge
        integer, intent(out) :: status
        integer, parameter :: n = 1000, parts = 32, tries = 8
        real(dp), parameter :: l = 1.0_dp/parts, first = 1.0e-9_dp
        real(dp) :: r(0:n), last, weaker
        type(solution_t) :: s
        type(interval_t) :: low, high, squared, total, cell(n), start
        type(idual_t) :: f
        integer :: i, j
        logical :: proven
        status = 3
        last = pinch%wall
        if (.not. last > 0) last = pinch%a + 14/abs(pinch%k)
        r = [(pinch%a*(last/pinch%a)**(real(i, dp)/n), i=0, n)]
        r(0) = pinch%a; r(n) = last
        proven = .false.
        do i = 1, tries
            weaker = first*8.0_dp**i
            if (pinch%wall > 0) then
                call inwards(1.0e-8_dp, -1.0_dp, weaker)
            else
                start = interval(1.0_dp)/(interval(abs(pinch%k))*interval(last) + interval(max(abs(pinch%m), 1)))
                call inwards(1.0_dp, -start%lo*(1 - 1.0e-12_dp), weaker)
            end if
            proven = .true.
            if (.not. pinch%wall > 0) then
                low = -(interval(s%y(n))/interval(s%x(n)))
                proven = low%hi <= start%lo
            end if
            !$omp parallel do schedule(dynamic, 32) reduction(.and.:proven)
            do j = 1, n
                if (proven) proven = part(j, 0.0_dp, 1.0_dp, 0)
            end do
            !$omp end parallel do
            if (proven) exit
        end do
        if (.not. proven) return
        low = -(interval(s%y(0))/interval(s%x(0)))
        ! One flux with psi = 0 at the last node, and beyond
        call inwards(0.0_dp, -1.0_dp, 0.0_dp)
        !$omp parallel do schedule(static) private(j, f, total)
        do i = 1, n
            total = interval(0.0_dp)
            do j = 1, parts
                f = density(i, interval((j - 0.5_dp)*l))
                total = total + f%v*l
                f = density(i, interval((j - 1)*l, j*l))
                total = total + interval(-1.0_dp, 1.0_dp)*interval(width(f%d(1)))*(l*l/8)
            end do
            cell(i) = total
        end do
        !$omp end parallel do
        total = interval(0.0_dp)
        do i = 1, n
            total = total + cell(i)
        end do
        high = total/(interval(s%x(0))*interval(s%x(0)))
        squared = resonance()
        if (pinch%m == 0) squared = squared*interval(pinch%a) ! x = a u at the edge
        squared = squared*squared
        edge = squared*interval(max(low%lo, 0.0_dp), high%hi)
        status = 0
    contains
        pure function resonance() result(f)
            type(interval_t) :: f, c(8)
            c = profiles(pinch, interval(pinch%a))
            f = interval(pinch%m)*c(1) + interval(pinch%k)*c(4)
        end function resonance

        subroutine inwards(psi, eta, weaker)
            ! psi' = eta/((1 - weaker) P), eta' = psi/r from the last node to the edge, so that
            ! W = -eta/psi leaves the margin weaker eta^2 in the determinant of the bracket.
            ! Scaled to psi = 1 at the edge.
            real(dp), intent(in) :: psi, eta, weaker
            integer, parameter :: steps = 4
            real(dp) :: u(2), k1(2), k2(2), k3(2), k4(2), at, h, scale
            integer :: i, j
            s%x = r; s%dx = r; s%y = r; s%dy = r
            u = [psi, eta]
            do i = n, 0, -1
                if (i < n) then
                    h = (r(i) - r(i + 1))/steps
                    do j = 1, steps
                        at = r(i + 1) + (j - 1)*h
                        k1 = slope(at, u, weaker); k2 = slope(at + h/2, u + h/2*k1, weaker)
                        k3 = slope(at + h/2, u + h/2*k2, weaker); k4 = slope(at + h, u + h*k3, weaker)
                        u = u + h/6*(k1 + 2*k2 + 2*k3 + k4)
                    end do
                end if
                k1 = slope(r(i), u, weaker)
                s%x(i) = u(1); s%dx(i) = k1(1); s%y(i) = u(2); s%dy(i) = k1(2)
            end do
            scale = 1/u(1)
            s%x = scale*s%x; s%dx = scale*s%dx; s%y = scale*s%y; s%dy = scale*s%dy
        end subroutine inwards

        pure function slope(at, u, weaker) result(du)
            real(dp), intent(in) :: at, u(2), weaker
            real(dp) :: du(2)
            du = [u(2)*(pinch%m**2 + (pinch%k*at)**2)/(at*(1 - weaker)), u(1)/at]
        end function slope

        subroutine jets(i, t, radius, weight, psi, dpsi, eta, deta)
            integer, intent(in) :: i
            type(interval_t), intent(in) :: t
            type(idual_t), intent(out) :: radius, weight, psi, dpsi, eta, deta
            type(interval_t) :: h, jet(3), k2
            h = interval(r(i)) - interval(r(i - 1))
            radius = dual(interval(r(i - 1)) + h*t, h)
            k2 = interval(pinch%k)*interval(pinch%k)
            weight = radius/(radius*radius*k2 + dual(interval(real(pinch%m, dp)**2), interval(0.0_dp)))
            jet = cubic(s%x(i - 1), s%x(i), s%dx(i - 1), s%dx(i), h, t)
            psi = dual(jet(1), jet(2)); dpsi = dual(jet(2)/h, jet(3)/h)
            jet = cubic(s%y(i - 1), s%y(i), s%dy(i - 1), s%dy(i), h, t)
            eta = dual(jet(1), jet(2)); deta = dual(jet(2)/h, jet(3)/h)
        end subroutine jets

        recursive logical function part(i, from, to, depth) result(yes)
            ! psi^2 times the determinant of the bracket on the part from..to of cell i
            integer, intent(in) :: i, depth
            real(dp), intent(in) :: from, to
            integer, parameter :: deepest = 14
            real(dp) :: centre
            type(idual_t) :: whole, middle, psi, radius, weight, dpsi, eta, deta
            type(interval_t) :: value
            centre = (from + to)/2
            call jets(i, interval(centre), radius, weight, psi, dpsi, eta, deta)
            middle = weight*(psi*psi/radius - (deta*psi - eta*dpsi)) - eta*eta
            call jets(i, interval(from, to), radius, weight, psi, dpsi, eta, deta)
            whole = weight*(psi*psi/radius - (deta*psi - eta*dpsi)) - eta*eta
            value = middle%v + (interval(from, to) - interval(centre))*whole%d(1)
            yes = psi%v%lo > 0 .and. value%lo > 0
            if (yes .or. depth == deepest) return
            yes = part(i, from, centre, depth + 1)
            if (yes) yes = part(i, centre, to, depth + 1)
        end function part

        function density(i, t) result(f)
            integer, intent(in) :: i
            type(interval_t), intent(in) :: t
            type(idual_t) :: f, psi, radius, weight, dpsi, eta, deta
            call jets(i, t, radius, weight, psi, dpsi, eta, deta)
            f = (weight*(dpsi*dpsi) + psi*psi/radius)*(interval(r(i)) - interval(r(i - 1)))
        end function density
    end subroutine vacuum_energy

    pure function cubic(left, right, dleft, dright, h, t) result(jet)
        ! Cubic in t with the values and the slopes per length at both ends of a cell of
        ! length h, and its first two derivatives in t
        real(dp), intent(in) :: left, right, dleft, dright
        type(interval_t), intent(in) :: h, t
        type(interval_t) :: jet(3), c(0:3), rise, s0, s1
        rise = interval(right) - interval(left)
        s0 = interval(dleft)*h; s1 = interval(dright)*h
        c(0) = interval(left); c(1) = s0
        c(2) = 3.0_dp*rise - 2.0_dp*s0 - s1
        c(3) = s0 + s1 - 2.0_dp*rise
        jet(1) = c(0) + t*(c(1) + t*(c(2) + t*c(3)))
        jet(2) = c(1) + t*(2.0_dp*c(2) + t*(3.0_dp*c(3)))
        jet(3) = 2.0_dp*c(2) + 6.0_dp*c(3)*t
    end function cubic

    pure type(idual_t) function dual(v, d)
        type(interval_t), intent(in) :: v, d
        dual%n = 1; dual%v = v; dual%d(1) = d
    end function dual
end module milca_cylinder_bounds
