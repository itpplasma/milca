module milca_conductor_field
    !! Largest field at a conductor of finite size (docs/magnets.md): straight legs of the
    !! toroidal field coils of a tokamak, and coils of any shape given as closed lines.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_coils_3d, only: coil_set_t, coil_set_from_polylines, coil_set_b_cart, coil_set_b_jacobian, coil_mu0
    use milca_magnet_leaves, only: bar_field, bar_field_jvp, bar_curvature, bar_curvature_jvp, &
        filament_pair, filament_pair_jvp, filament_self, filament_self_jvp
    implicit none
    private
    public :: peak_field_t, leg_peak_field, coil_peak_field, coil_field_error, coil_self_field, lines_refined

    real(dp), parameter :: pi = acos(-1.0_dp), unit_field = coil_mu0/(4*pi)
    !> Share of the half width by which a point lies inside of the surface, off the corners where
    !> single terms of the closed form are singular and only their sum is not
    real(dp), parameter :: inside = 1 - 1.0e-9_dp

    type :: peak_field_t
        real(dp) :: field = 0 !! largest |B| at the surface of the conductor [T]
        !> Derivatives: legs in the radius of the inner and of the outer leg, depth, width, current
        !> of one coil. Coils in depth, width, common factor of all currents, scale of all lengths.
        real(dp) :: slope(5) = 0
        real(dp) :: u = 0, v = 0 !! place in the section: share of the half depth and half width
        integer :: node = 0 !! point of the line
        real(dp) :: curvature = 0 !! of the line at that point [1/m], 0 for straight legs
        !> Largest force per length [N/m] and the point of the line where it acts
        real(dp) :: force = 0
        integer :: force_node = 0
    end type peak_field_t
contains
    !> n coils with straight inner legs at the radius inner and outer legs at the radius outer,
    !! depth along the radius, width along the torus, far from their ends. Exact for straight
    !! legs. The return of the current far outside changes the field by (inner/outer)^n.
    subroutine leg_peak_field(n, inner, outer, depth, width, current, peak)
        integer, intent(in) :: n
        real(dp), intent(in) :: inner, outer, depth, width, current
        type(peak_field_t), intent(out) :: peak
        integer, parameter :: points = 200
        real(dp) :: b(2), db(2, 5), largest, x(2)
        integer :: side, i
        largest = -1
        ! The field is symmetric about the plane through the coil, so half of the surface suffices
        do side = 1, 3
            do i = 0, points
                select case (side)
                case (1); x = [1.0_dp, real(i, dp)/points]
                case (2); x = [-1.0_dp, real(i, dp)/points]
                case (3); x = [2*real(i, dp)/points - 1, 1.0_dp]
                end select
                call legs(x, b)
                if (norm2(b) > largest) then
                    largest = norm2(b); peak%u = x(1); peak%v = x(2)
                end if
            end do
        end do
        call legs([peak%u, peak%v], b, db)
        peak%field = norm2(b)
        peak%slope = matmul(b, db)/peak%field
    contains
        subroutine legs(at, bb, slopes)
            real(dp), intent(in) :: at(2)
            real(dp), intent(out) :: bb(2)
            real(dp), intent(out), optional :: slopes(2, 5)
            real(dp) :: p(2), e(2), s(2), q(2), f(2), d(2), da, db_, dp_(2, 5), dr(5), part(2), sign_
            integer :: k, leg, j
            da = depth/2; db_ = width/2
            p = [inner + inside*at(1)*da, inside*at(2)*db_]
            dp_ = 0
            dp_(1, 1) = 1; dp_(1, 3) = inside*at(1)/2; dp_(2, 4) = inside*at(2)/2
            bb = 0
            if (present(slopes)) slopes = 0
            do leg = 1, 2
                sign_ = merge(1.0_dp, -1.0_dp, leg == 1)
                dr = 0
                dr(leg) = 1
                do k = 0, n - 1
                    e = [cos(2*pi*k/n), sin(2*pi*k/n)]
                    s = p - merge(inner, outer, leg == 1)*e
                    q = [dot_product(s, e), e(1)*s(2) - e(2)*s(1)]
                    call bar_field(q(1), q(2), da, db_, f(1), f(2))
                    bb = bb + sign_*[e(1)*f(1) - e(2)*f(2), e(2)*f(1) + e(1)*f(2)]
                    if (.not. present(slopes)) cycle
                    do j = 1, 4
                        d = dp_(:, j) - dr(j)*e
                        call bar_field_jvp(q(1), q(2), da, db_, dot_product(d, e), &
                            e(1)*d(2) - e(2)*d(1), merge(0.5_dp, 0.0_dp, j == 3), &
                            merge(0.5_dp, 0.0_dp, j == 4), part(1), part(2))
                        slopes(:, j) = slopes(:, j) + sign_ &
                            *[e(1)*part(1) - e(2)*part(2), e(2)*part(1) + e(1)*part(2)]
                    end do
                end do
            end do
            bb = unit_field*current*bb
            if (present(slopes)) then
                slopes = unit_field*current*slopes
                slopes(:, 5) = bb/current
            end if
        end subroutine legs
    end subroutine leg_peak_field

    !> Coil number coil of a set with the currents [A]: a rectangular section with its depth in the
    !! direction away from the centre of the coil and its width across. The section must be small
    !! against the radius of curvature and the distance between coils, which act as lines.
    !! profile is the largest field in each section along the line.
    subroutine coil_peak_field(set, current, coil, depth, width, peak, profile)
        type(coil_set_t), intent(in) :: set
        real(dp), intent(in) :: current(:), depth, width
        integer, intent(in) :: coil
        type(peak_field_t), intent(out) :: peak
        real(dp), allocatable, intent(out), optional :: profile(:)
        integer, parameter :: points = 8 !! on each of the four sides
        real(dp) :: others(size(current)), largest, b(3), slopes(3, 2), x(2), frame(3, 3), &
            centre(3), regular(3), dregular(3, 2), k1, k2, force, corner(3, 4), highest, place(2)
        integer :: i, j, first, n
        others = current
        others(coil) = 0
        first = set%first(coil); n = set%first(coil + 1) - first
        largest = -1
        if (present(profile)) allocate (profile(n), source=0.0_dp)
        centre = sum(set%a(:, first:first + n - 1), dim=2)/n
        do i = 1, n
            call coil_self_field(set%a(:, first:first + n - 1), i, centre, depth, width, frame, &
                k1, k2, regular, dregular)
            call coil_set_b_cart(set, others, set%a(:, first + i - 1), b)
            force = norm2(cross(frame(:, 3), b + unit_field*current(coil)*regular))*abs(current(coil))
            if (force > peak%force) then
                peak%force = force; peak%force_node = i
            end if
            ! The field of the other lines, costly and smooth, is interpolated between the corners to
            ! find the place on the surface
            do j = 1, 4
                x = around(real(j - 1, dp))
                call coil_set_b_cart(set, others, set%a(:, first + i - 1) &
                    + matmul(frame(:, 1:2), x*[depth, width]/2), corner(:, j))
            end do
            highest = -1
            do j = 0, 4*points - 1
                x = around(real(j, dp)/points)
                call own(x, b)
                b = b + matmul(corner, [(1 - x(1))*(1 - x(2)), (1 - x(1))*(1 + x(2)), &
                    (1 + x(1))*(1 + x(2)), (1 + x(1))*(1 - x(2))]/4)
                if (norm2(b) > highest) then
                    highest = norm2(b); place = x
                end if
            end do
            call total(place, b)
            if (present(profile)) profile(i) = norm2(b)
            if (norm2(b) > largest) then
                largest = norm2(b); peak%node = i; peak%u = place(1); peak%v = place(2)
            end if
        end do
        call coil_self_field(set%a(:, first:first + n - 1), peak%node, centre, depth, width, frame, &
            k1, k2, regular, dregular)
        i = peak%node
        peak%curvature = hypot(k1, k2)
        do j = 0, 4*points - 1
            x = around(real(j, dp)/points)
            call total(x, b)
            if (norm2(b) > largest) then
                largest = norm2(b); peak%u = x(1); peak%v = x(2)
            end if
        end do
        call total([peak%u, peak%v], b, slopes)
        peak%field = norm2(b)
        peak%slope(1:2) = matmul(b, slopes)/peak%field
        peak%slope(3) = peak%field
        ! B = I/L f(depth/L, width/L), derivative in L at L = 1
        peak%slope(4) = -peak%field - depth*peak%slope(1) - width*peak%slope(2)
    contains
        pure function around(s) result(at)
            real(dp), intent(in) :: s
            real(dp) :: at(2), r
            r = 2*(s - int(s)) - 1
            select case (int(s))
            case (0); at = [-1.0_dp, r]
            case (1); at = [r, 1.0_dp]
            case (2); at = [1.0_dp, -r]
            case default; at = [-r, -1.0_dp]
            end select
        end function around

        !> Field of the coil itself
        subroutine own(at, bb)
            real(dp), intent(in) :: at(2)
            real(dp), intent(out) :: bb(3)
            real(dp) :: p(2), half(2), f(2), g(2), reg
            half = [depth, width]/2
            p = inside*at*half
            call bar_field(p(1), p(2), half(1), half(2), f(1), f(2))
            call bar_curvature(p(1), p(2), half(1), half(2), k1, k2, g(1), g(2), reg)
            bb = unit_field*current(coil)*(regular + matmul(frame(:, 1:2), f + g))
        end subroutine own

        subroutine total(at, bb, dbb)
            real(dp), intent(in) :: at(2)
            real(dp), intent(out) :: bb(3)
            real(dp), intent(out), optional :: dbb(3, 2)
            real(dp) :: p(2), half(2), reg, far(3), place(3), jac(3, 3), df(2), dg(2), dreg, d(4)
            integer :: m
            half = [depth, width]/2
            p = inside*at*half
            call own(at, bb)
            place = set%a(:, first + i - 1) + matmul(frame(:, 1:2), p)
            call coil_set_b_cart(set, others, place, far)
            bb = bb + far
            if (.not. present(dbb)) return
            call coil_set_b_jacobian(set, others, place, far, jac)
            do m = 1, 2
                d = 0
                d(m) = inside*at(m)/2; d(2 + m) = 0.5_dp
                call bar_field_jvp(p(1), p(2), half(1), half(2), d(1), d(2), d(3), d(4), df(1), df(2))
                call bar_curvature_jvp(p(1), p(2), half(1), half(2), k1, k2, d(1), d(2), d(3), d(4), &
                    0.0_dp, 0.0_dp, dg(1), dg(2), dreg)
                dbb(:, m) = matmul(jac, matmul(frame(:, 1:2), d(1:2))) + unit_field*current(coil) &
                    *(dregular(:, m) + matmul(frame(:, 1:2), df + dg))
            end do
        end subroutine total
    end subroutine coil_peak_field

    !> Relative error of the largest field at a coil that coil_peak_field found: second order in the larger
    !! side over the radius of curvature (the factor 0.19 is that of a circular coil, docs/magnets.md),
    !! sections of the other coils, that the field of a line leaves out, and points of the lines
    subroutine coil_field_error(set, current, coil, depth, width, peak, error, status)
        type(coil_set_t), intent(in) :: set
        real(dp), intent(in) :: current(:), depth, width
        integer, intent(in) :: coil
        type(peak_field_t), intent(in) :: peak
        real(dp), intent(out) :: error
        integer, intent(out) :: status
        type(coil_set_t) :: finer
        type(peak_field_t) :: again
        real(dp) :: points(3, 2*size(set%a, 2)), others, nearest, at(3), centre(3), frame(3, 3), k1, k2, regular(3), &
            dregular(3, 2), curvature
        integer :: k, i, start, last
        error = huge(1.0_dp)
        start = set%first(coil); last = set%first(coil + 1) - 1
        at = set%a(:, start + peak%node - 1)
        call lines_refined(set%a, set%first, points)
        call coil_set_from_polylines(finer, [(2*(set%first(k + 1) - set%first(k)), k=1, set%ncoil)], points, status=status)
        if (status /= 0) return
        call coil_peak_field(finer, current, coil, depth, width, again)
        ! Line at the distance r instead of a bar with the sides d and w: |d^2 - w^2|/(12 r^2) of its field
        others = 0
        do k = 1, set%ncoil
            if (k == coil) cycle
            nearest = huge(1.0_dp)
            do i = set%first(k), set%first(k + 1) - 1
                nearest = min(nearest, norm2(set%a(:, i) - at))
            end do
            others = others + 2*unit_field*abs(current(k))/nearest*abs(depth**2 - width**2)/(12*nearest**2)
        end do
        ! A bend that begins beside the point counts
        centre = sum(set%a(:, start:last), dim=2)/(last - start + 1)
        curvature = 0
        do i = start, last
            if (norm2(set%a(:, i) - at) > max(depth, width)) cycle
            call coil_self_field(set%a(:, start:last), i - start + 1, centre, depth, width, frame, k1, k2, regular, dregular)
            curvature = max(curvature, hypot(k1, k2))
        end do
        ! The parts can have the same sign
        error = 0.19_dp*(max(depth, width)*curvature)**2 + others/peak%field + abs(again%field/peak%field - 1)
    end subroutine coil_field_error

    !> Closed lines x, line c from first(c), with a point more between each two, by a polynomial of
    !! fifth degree in the number of the point
    pure subroutine lines_refined(x, first, finer)
        real(dp), intent(in) :: x(:, :)
        integer, intent(in) :: first(:)
        real(dp), intent(out) :: finer(:, :)
        integer :: c, i, n
        do c = 1, size(first) - 1
            n = first(c + 1) - first(c)
            do i = 0, n - 1
                finer(:, 2*(first(c) + i) - 1) = at(i)
                finer(:, 2*(first(c) + i)) = (150*(at(i) + at(i + 1)) - 25*(at(i - 1) + at(i + 2)) &
                    + 3*(at(i - 2) + at(i + 3)))/256
            end do
        end do
    contains
        pure function at(m) result(p)
            integer, intent(in) :: m
            real(dp) :: p(3)
            p = x(:, first(c) + modulo(m, n))
        end function at
    end subroutine lines_refined

    !> Field at point i of a closed line that acts on the coil as a whole, for the current
    !! 4 pi/mu0, with the directions along depth, width and current, the curvature along the first
    !! two, and the derivatives in depth and width.
    subroutine coil_self_field(x, i, centre, depth, width, frame, k1, k2, field, dfield)
        real(dp), intent(in) :: x(:, :), centre(3), depth, width
        integer, intent(in) :: i
        real(dp), intent(out) :: frame(3, 3), k1, k2, field(3), dfield(3, 2)
        real(dp) :: first(3), second(3), source(3), skip(3), c(3), length2, h, reg, dreg(2), f(3), &
            g(3), away(3), b1, b2, d1, d2, curvature(3)
        integer :: n, j
        n = size(x, 2)
        h = 2*pi/n
        call derivatives(i, first, second)
        length2 = dot_product(first, first)
        frame(:, 3) = first/sqrt(length2)
        away = x(:, i) - centre
        away = away - dot_product(away, frame(:, 3))*frame(:, 3)
        frame(:, 1) = away/norm2(away)
        frame(:, 2) = cross(frame(:, 3), frame(:, 1))
        curvature = (second - dot_product(second, frame(:, 3))*frame(:, 3))/length2
        k1 = dot_product(curvature, frame(:, 1)); k2 = dot_product(curvature, frame(:, 2))
        call bar_curvature(0.1_dp*depth, 0.1_dp*width, depth/2, width/2, k1, k2, b1, b2, reg)
        call bar_curvature_jvp(0.1_dp*depth, 0.1_dp*width, depth/2, width/2, k1, k2, 0.0_dp, 0.0_dp, &
            0.5_dp, 0.0_dp, 0.0_dp, 0.0_dp, d1, d2, dreg(1))
        call bar_curvature_jvp(0.1_dp*depth, 0.1_dp*width, depth/2, width/2, k1, k2, 0.0_dp, 0.0_dp, &
            0.0_dp, 0.5_dp, 0.0_dp, 0.0_dp, d1, d2, dreg(2))
        c = cross(first, second)
        call filament_self(c(1), c(2), c(3), length2, reg, field(1), field(2), field(3))
        call filament_self_jvp(c(1), c(2), c(3), length2, reg, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
            1.0_dp, g(1), g(2), g(3))
        do j = 1, n
            if (j == i) cycle ! both parts of the integrand vanish there
            call derivatives(j, source, skip)
            away = x(:, i) - x(:, j)
            call filament_pair(source(1), source(2), source(3), away(1), away(2), away(3), c(1), c(2), &
                c(3), length2, 1 - cos(h*(j - i)), reg, f(1), f(2), f(3))
            field = field + h*f
            call filament_pair_jvp(source(1), source(2), source(3), away(1), away(2), away(3), c(1), &
                c(2), c(3), length2, 1 - cos(h*(j - i)), reg, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
                0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, f(1), f(2), f(3))
            g = g + h*f
        end do
        dfield(:, 1) = g*dreg(1); dfield(:, 2) = g*dreg(2)
    contains
        !> Central differences of sixth order in the number of the point times h
        pure subroutine derivatives(k, d1_, d2_)
            integer, intent(in) :: k
            real(dp), intent(out) :: d1_(3), d2_(3)
            real(dp) :: s(3, -3:3)
            integer :: m
            do m = -3, 3
                s(:, m) = x(:, modulo(k + m - 1, n) + 1)
            end do
            d1_ = (45*(s(:, 1) - s(:, -1)) - 9*(s(:, 2) - s(:, -2)) + s(:, 3) - s(:, -3))/(60*h)
            d2_ = (270*(s(:, 1) + s(:, -1)) - 27*(s(:, 2) + s(:, -2)) + 2*(s(:, 3) + s(:, -3)) &
                - 490*s(:, 0))/(180*h**2)
        end subroutine derivatives
    end subroutine coil_self_field

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function cross
end module milca_conductor_field
