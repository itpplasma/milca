!> Mesh of a plasma with magnetic surfaces in an axisymmetric field, from quadrilateral cells whose
!> sides lie on the surfaces or across them (docs/transport-3d.md). It fills the same fa_mesh_t as the
!> grid in (R, Z): a leg joins the cells of one flux tube and needs no interpolation.
module milca_aligned_mesh
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_field, only: edge_field_t, edge_field_cyl, FIELD_OK
    use milca_field_aligned_mesh, only: fa_mesh_t, fa_span, FA_OK, FA_BAD_INPUT, FA_FIELD
    implicit none
    private
    public :: aligned_cells_t, aligned_build

    real(dp), parameter :: pi = acos(-1.0_dp)

    !> Corners (R, Z) and the four of each cell in order around it. The sides between corners 1 and 2
    !> and between 3 and 4 lie on surfaces. Cells that share two corners are neighbours.
    type :: aligned_cells_t
        real(dp), allocatable :: corner(:, :)
        integer, allocatable :: cell(:, :)
    end type
contains

    !> The sides 1 to 4 of a cell run from its corner s to the next. Field lines pass 2 and 4.
    subroutine aligned_build(m, field, cells, status)
        type(fa_mesh_t), intent(out) :: m
        class(edge_field_t), intent(in) :: field
        type(aligned_cells_t), intent(in) :: cells
        integer, intent(out) :: status
        integer, allocatable :: beside(:, :)
        real(dp), allocatable :: middle(:, :, :), b(:, :, :), flux(:, :), span(:, :)
        real(dp) :: at(3), p(2, 4), d(2), xa(2), side(2, 2), part(2)
        integer :: a, s, c, l, k, bad, st, pair(2)
        status = FA_BAD_INPUT
        m%n = size(cells%cell, 2); m%stored = 1; m%before = [0, m%n]
        if (m%n == 0 .or. size(cells%cell, 1) /= 4) return
        if (any(cells%cell < 1 .or. cells%cell > size(cells%corner, 2))) return
        call neighbours(cells, beside)
        if (any(beside < 0)) return
        allocate (m%x(3, m%n), m%b(3, m%n), m%vol(m%n), m%side(m%n), m%span(m%n), source=0.0_dp)
        allocate (middle(2, 4, m%n), b(3, 4, m%n), flux(4, m%n), span(4, m%n))
        bad = 0
        do a = 1, m%n
            p = cells%corner(:, cells%cell(:, a))
            call centroid(p, xa, m%vol(a))
            if (.not. m%vol(a) > 0) return
            m%x(:, a) = [xa(1), 0.0_dp, xa(2)]
            call edge_field_cyl(field, xa(1), 0.0_dp, xa(2), m%b(:, a), st)
            if (st /= FIELD_OK) bad = bad + 1
            m%span(a) = fa_span(xa(1), m%b(:, a), .true.)
            do s = 1, 4
                call through(p(:, s), p(:, modulo(s, 4) + 1), middle(:, s, a), b(:, s, a), flux(s, a))
                call edge_field_cyl(field, p(1, s), 0.0_dp, p(2, s), at, st)
                if (st /= FIELD_OK) bad = bad + 1
                span(s, a) = fa_span(p(1, s), at, .true.)
                if (modulo(s, 2) == 1 .and. beside(s, a) == 0) m%side(a) = m%side(a) + &
                    2*pi*middle(1, s, a)*norm2(p(:, modulo(s, 4) + 1) - p(:, s))
            end do
        end do
        status = FA_FIELD
        if (bad > 0) return
        status = FA_OK

        ! Both legs between two cells carry half of the flux, as do those between planes.
        m%nlegs = 2*m%n
        allocate (m%from(m%nlegs), m%dir(m%nlegs), m%tri(m%nlegs), m%first(m%nlegs + 1), &
            m%length(m%nlegs), m%area(m%nlegs), m%bend(m%nlegs), m%bmean(m%nlegs), &
            m%xend(3, m%nlegs))
        m%tri = 0
        m%node = pack(beside([2, 4], :), beside([2, 4], :) > 0)
        m%weight = spread(1.0_dp, 1, size(m%node)); m%share = m%weight
        l = 0; k = 1
        do a = 1, m%n
            do s = 2, 4, 2
                l = l + 1
                m%from(l) = a; m%first(l) = k
                ! Along the field where it leaves the cell.
                m%dir(l) = merge(1, -1, flux(s, a) > 0)
                part = half(a, s)
                c = beside(s, a)
                if (c > 0) then
                    part = part + half(c, findloc(beside(:, c), a, 1, [1, 2, 3, 4] == 2 .or. &
                        [1, 2, 3, 4] == 4))
                    k = k + 1
                    m%bend(l) = norm2(m%b(:, c)); m%xend(:, l) = m%x(:, c)
                else
                    m%tri(l) = 1
                    m%bend(l) = norm2(b(:, s, a))
                    m%xend(:, l) = [middle(1, s, a), 0.0_dp, middle(2, s, a)]
                end if
                m%length(l) = part(1); m%bmean(l) = part(2)/part(1)
                m%area(l) = abs(flux(s, a))*merge(0.5_dp, 1.0_dp, c > 0)/m%bmean(l)
            end do
        end do
        m%first(m%nlegs + 1) = k
        m%near = [(any(beside([2, 4], a) == 0), a=1, m%n)]

        ! Each quarter of a cell adds the energy of the two differences that meet at its centre, with
        ! the tensor I + b_p b_p/b_phi^2 as in the grid in (R, Z).
        allocate (m%link(3, 4*m%n), m%c(3, 4*m%n))
        m%nlinks = 0
        do a = 1, m%n
            do s = 1, 3, 2
                do c = 2, 4, 2
                    pair = beside([c, s], a)
                    if (all(pair == 0)) cycle
                    do k = 1, 2
                        d = merge(m%x([1, 3], max(pair(k), 1)) - m%x([1, 3], a), &
                            2*(middle(:, merge(c, s, k == 1), a) - m%x([1, 3], a)), pair(k) > 0)
                        side(:, k) = d
                    end do
                    m%nlinks = m%nlinks + 1
                    m%link(:, m%nlinks) = [a, pair]
                    m%c(:, m%nlinks) = m%vol(a)/4*tensor(side, m%b(:, a))
                    if (pair(1) == 0) m%c(1:2, m%nlinks) = 0
                    if (pair(2) == 0) m%c(2:3, m%nlinks) = 0
                end do
            end do
        end do
        m%link = m%link(:, :m%nlinks); m%c = m%c(:, :m%nlinks)
        call faces(m, cells, beside, span)
    contains
        !> Length of a field line from the centre of the cell a1 to its side s1, and the integral of
        !> |B| along it.
        function half(a1, s1) result(y)
            integer, intent(in) :: a1, s1
            real(dp) :: y(2), way, b1(3)
            b1 = (m%b(:, a1) + b(:, s1, a1))/2
            way = norm2(middle(:, s1, a1) - m%x([1, 3], a1))
            y = way*norm2(b1)/norm2(b1([1, 3]))*[1.0_dp, norm2(b1)]
        end function half

        !> Flux of B [T m^2] out of a cell through the side from p1 to p2, which runs around the cell
        !> against the clock, by Simpson's rule, and the field in its middle.
        subroutine through(p1, p2, centre, b1, f)
            real(dp), intent(in) :: p1(2), p2(2)
            real(dp), intent(out) :: centre(2), b1(3), f
            real(dp) :: q(2), bq(3)
            integer :: i
            f = 0
            do i = 0, 2
                q = p1 + (p2 - p1)*i/2
                call edge_field_cyl(field, q(1), 0.0_dp, q(2), bq, st)
                if (st /= FIELD_OK) bad = bad + 1
                if (i == 1) then
                    centre = q; b1 = bq
                end if
                f = f + merge(4, 1, i == 1)*2*pi*q(1)/6* &
                    (bq(1)*(p2(2) - p1(2)) - bq(3)*(p2(1) - p1(1)))
            end do
        end subroutine through
    end subroutine aligned_build

    !> E x B moves the volume 2 pi span (phi_2 - phi_1) per time out of a cell through the
    !> side from corner 1 to 2, which runs around it against the clock (fa_span). Each corner has
    !> one potential, so that the sum around a cell vanishes for a constant span.
    subroutine faces(m, cells, beside, span)
        type(fa_mesh_t), intent(inout) :: m
        type(aligned_cells_t), intent(in) :: cells
        integer, intent(in) :: beside(:, :)
        real(dp), intent(in) :: span(:, :)   !< fa_span at the first corner of each side
        integer, allocatable :: around(:, :), many(:)
        real(dp), allocatable :: share(:, :)
        real(dp) :: w
        integer :: i, j, v, top, n1, n2, other, ends(2), id(2), past(2)
        allocate (many(size(cells%corner, 2)), source=0)
        do i = 1, m%n
            many(cells%cell(:, i)) = many(cells%cell(:, i)) + 1
        end do
        allocate (around(maxval(many), size(many)), source=0)
        allocate (share(maxval(many), size(many)), source=0.0_dp)
        many = 0
        do i = 1, m%n
            do j = 1, 4
                v = cells%cell(j, i)
                many(v) = many(v) + 1
                around(many(v), v) = i
            end do
        end do
        do v = 1, size(many)
            if (many(v) > 0) share(:many(v), v) = corner_weights( &
                m%x([1, 3], around(:many(v), v)) - spread(cells%corner(:, v), 2, many(v)))
        end do
        top = 2*maxval(many) + 2
        n1 = count(beside > 0)/2; n2 = count(beside == 0)
        allocate (m%face(top, n1), m%beyond(2, n1), m%rim(top, n2), m%span_rim(n2), m%lift(n2))
        allocate (m%turn(top, n1), m%turn_rim(top, n2), source=0.0_dp)
        allocate (m%door(m%nlegs), source=0)
        allocate (m%doorway(m%n), m%ending(m%n), m%part(m%nlegs), source=0.0_dp)
        n1 = 0; n2 = 0
        do i = 1, m%n
            do j = 1, 4
                other = beside(j, i)
                if (other > 0 .and. other < i) cycle
                ends = cells%cell([j, modulo(j, 4) + 1], i)
                if (other > 0) then
                    n1 = n1 + 1
                    past = [beside(modulo(j + 1, 4) + 1, i), 0]
                    v = findloc(beside(:, other), i, 1)
                    past(2) = beside(modulo(v + 1, 4) + 1, other)
                    m%beyond(:, n1) = past
                    id = [i, other]
                    w = pi*sum(m%span(id))
                    call stencil(m%face(:, n1), m%turn(:, n1))
                else
                    n2 = n2 + 1
                    id = i
                    m%span_rim(n2) = (span(j, i) + span(modulo(j, 4) + 1, i))/2
                    w = 2*pi*m%span_rim(n2)
                    call stencil(m%rim(:, n2), m%turn_rim(:, n2))
                    m%lift(n2) = -2*pi*(span(modulo(j, 4) + 1, i) - span(j, i))
                end if
            end do
        end do
        ! What E x B brings to a plate leaves through the sheath on the same side.
        do i = 1, m%nlegs
            if (m%tri(i) == 0) cycle
            j = m%from(i)
            m%door(i) = j; m%part(i) = 1
            m%ending(j) = m%area(i)*m%bmean(i)/m%bend(i)
            m%doorway(j) = m%ending(j)
        end do
    contains
        subroutine stencil(node, turn)
            integer, intent(out) :: node(:)
            real(dp), intent(out) :: turn(:)
            integer :: e, q, at, k1
            node = id(1); turn = 0
            node(:2) = id
            k1 = 2
            do e = 1, 2
                do q = 1, many(ends(e))
                    at = findloc(node(:k1), around(q, ends(e)), 1)
                    if (at == 0) then
                        k1 = k1 + 1; at = k1
                        node(at) = around(q, ends(e))
                    end if
                    turn(at) = turn(at) + w*(2*e - 3)*share(q, ends(e))
                end do
            end do
        end subroutine stencil
    end subroutine faces

    !> Cells behind the four sides, 0 without one. -1 marks a side of more than two cells, or one that
    !> lies on a surface for one cell and across it for the other.
    subroutine neighbours(cells, beside)
        type(aligned_cells_t), intent(in) :: cells
        integer, allocatable, intent(out) :: beside(:, :)
        integer, allocatable :: first(:), next(:)
        integer :: a, s, k, other, place, ends(2), ends2(2)
        allocate (beside(4, size(cells%cell, 2)), source=0)
        ! Sides in a list for each of their lower corners.
        allocate (first(size(cells%corner, 2)), next(4*size(cells%cell, 2)), source=0)
        do a = 1, size(cells%cell, 2)
            do s = 1, 4
                ends = cells%cell([s, modulo(s, 4) + 1], a)
                k = first(minval(ends))
                do while (k > 0)
                    other = (k - 1)/4 + 1; place = k - 4*(other - 1)
                    ends2 = cells%cell([place, modulo(place, 4) + 1], other)
                    if (maxval(ends2) == maxval(ends)) then
                        if (beside(place, other) /= 0 .or. modulo(place - s, 2) /= 0) then
                            beside(s, a) = -1
                        else
                            beside(place, other) = a; beside(s, a) = other
                        end if
                    end if
                    k = next(k)
                end do
                k = 4*(a - 1) + s
                next(k) = first(minval(ends)); first(minval(ends)) = k
            end do
        end do
    end subroutine neighbours

    !> Centroid (R, Z) of a quadrilateral against the clock and the volume of its ring, by Pappus.
    pure subroutine centroid(p, x, volume)
        real(dp), intent(in) :: p(2, 4)
        real(dp), intent(out) :: x(2), volume
        real(dp) :: w, area
        integer :: i, j
        x = 0; area = 0
        do i = 1, 4
            j = modulo(i, 4) + 1
            w = (p(1, i) - p(1, 1))*(p(2, j) - p(2, 1)) - (p(1, j) - p(1, 1))*(p(2, i) - p(2, 1))
            area = area + w/2
            x = x + w/6*(p(:, i) + p(:, j) - 2*p(:, 1))
        end do
        x = p(:, 1) + x/area
        volume = 2*pi*x(1)*area
    end subroutine centroid

    !> Weights of the cells around a corner, at the distances d from it, that are closest to the mean
    !> and give a linear field exactly. Fewer than four cells at an edge of the plasma take the mean.
    pure function corner_weights(d) result(w)
        real(dp), intent(in) :: d(:, :)
        real(dp) :: w(size(d, 2)), a(3, size(d, 2)), g(3, 4)
        integer :: k
        w = 1.0_dp/size(d, 2)
        if (size(d, 2) < 4) return
        a(1, :) = 1; a(2:, :) = d/maxval(abs(d))
        g(:, :3) = matmul(a, transpose(a))
        g(:, 4) = [1.0_dp, 0.0_dp, 0.0_dp] - matmul(a, w)
        do k = 1, 3
            g(k, :) = g(k, :)/g(k, k)
            g(modulo(k, 3) + 1, :) = g(modulo(k, 3) + 1, :) - g(modulo(k, 3) + 1, k)*g(k, :)
            g(modulo(k + 1, 3) + 1, :) = g(modulo(k + 1, 3) + 1, :) - g(modulo(k + 1, 3) + 1, k)*g(k, :)
        end do
        w = w + matmul(g(:, 4), a)
    end function corner_weights

    !> (aa, ab, bb) of grad u . (I + b_p b_p/b_phi^2) . grad u for the differences of u along the
    !> columns of e.
    pure function tensor(e, b) result(c)
        real(dp), intent(in) :: e(2, 2), b(3)
        real(dp) :: c(3), g(2, 2), v(2)
        g(:, 1) = [e(2, 2), -e(1, 2)]
        g(:, 2) = [-e(2, 1), e(1, 1)]
        g = g/(e(1, 1)*e(2, 2) - e(1, 2)*e(2, 1))
        v = matmul(transpose(g), b([1, 3]))/b(2)
        c = [sum(g(:, 1)**2) + v(1)**2, sum(g(:, 1)*g(:, 2)) + v(1)*v(2), sum(g(:, 2)**2) + v(2)**2]
    end function tensor
end module milca_aligned_mesh
