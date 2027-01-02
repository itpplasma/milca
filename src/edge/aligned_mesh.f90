!> Mesh of a plasma with magnetic surfaces in an axisymmetric field, from quadrilateral cells whose
!> sides lie on the surfaces or across them (docs/transport-3d.md). It fills the same fa_mesh_t as the
!> grid in (R, Z): a leg joins the cells of one flux tube and needs no interpolation.
module milca_aligned_mesh
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_field, only: edge_field_t, edge_field_cyl, FIELD_OK
    use milca_field_aligned_mesh, only: fa_mesh_t, FA_OK, FA_BAD_INPUT, FA_FIELD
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
        real(dp), allocatable :: middle(:, :, :), b(:, :, :), flux(:, :)
        real(dp) :: p(2, 4), d(2), xa(2), side(2, 2), part(2)
        integer :: a, s, c, l, k, bad, st, pair(2)
        status = FA_BAD_INPUT
        m%n = size(cells%cell, 2); m%stored = 1; m%before = [0, m%n]
        if (m%n == 0 .or. size(cells%cell, 1) /= 4) return
        if (any(cells%cell < 1 .or. cells%cell > size(cells%corner, 2))) return
        call neighbours(cells, beside)
        if (any(beside < 0)) return
        allocate (m%x(3, m%n), m%b(3, m%n), m%vol(m%n), m%side(m%n), source=0.0_dp)
        allocate (middle(2, 4, m%n), b(3, 4, m%n), flux(4, m%n))
        bad = 0
        do a = 1, m%n
            p = cells%corner(:, cells%cell(:, a))
            call centroid(p, xa, m%vol(a))
            if (.not. m%vol(a) > 0) return
            m%x(:, a) = [xa(1), 0.0_dp, xa(2)]
            call edge_field_cyl(field, xa(1), 0.0_dp, xa(2), m%b(:, a), st)
            if (st /= FIELD_OK) bad = bad + 1
            do s = 1, 4
                call through(p(:, s), p(:, modulo(s, 4) + 1), middle(:, s, a), b(:, s, a), flux(s, a))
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
