!> Cells of a cylindrical grid on which volume sources are given and Monte
!> Carlo tallies are returned (docs/wall-loads.md). They cover the full
!> torus; planes = 1 is an axisymmetric quantity. Quadrilaterals in (R, Z) may take the place of
!> the grid, which then only finds them.
module milca_edge_cells
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_rng, only: rng_t, rng_uniform
    implicit none
    private
    public :: edge_cells_t, cells_build, cells_quads, cells_read, quad_ring, cell_in_hole, &
        cell_of, cell_empty, cell_volume, cell_centre, cells_draw

    real(dp), parameter :: pi = acos(-1.0_dp)

    !> Cells between the edges r(1:nr+1), z(1:nz+1) [m] and planes sectors
    !> of the torus; cell index i + nr ((k - 1) + planes (j - 1)).
    type :: edge_cells_t
        integer :: nr = 0, nz = 0, planes = 1, n = 0
        real(dp), allocatable :: r(:), z(:)
        !> Cells beyond the surfaces that end the plasma. None are empty if it is not allocated.
        logical, allocatable :: empty(:)
        !> Corners (R, Z) and the four of each quadrilateral. Those that may hold a point of a cell
        !> of the grid are some(first(i):first(i + 1) - 1), and edge(:, :) are the pairs of corners
        !> around the hole in the middle. What lies outside of both is empty.
        real(dp), allocatable :: corner(:, :)
        integer, allocatable :: quad(:, :), first(:), some(:), edge(:, :)
    end type
contains

    !> Quadrilaterals that fill a part of the plane without overlap, those of cells_read or
    !> aligned_build, around a hole with the sides edge(2, :).
    subroutine cells_quads(c, corner, quad, edge)
        type(edge_cells_t), intent(out) :: c
        real(dp), intent(in) :: corner(:, :)
        integer, intent(in) :: quad(:, :), edge(:, :)
        real(dp) :: lo(2), hi(2), h(2)
        integer :: i, j, a, k, from(2), to(2), nr, nz
        integer, allocatable :: many(:)
        lo = minval(corner, 2); hi = maxval(corner, 2)
        h = sqrt(product(hi - lo)/(4*size(quad, 2)))
        nr = ceiling((hi(1) - lo(1))/h(1)); nz = ceiling((hi(2) - lo(2))/h(2))
        call cells_build(c, [lo(1), hi(1)], [lo(2), hi(2)], nr, nz, 1)
        c%n = size(quad, 2); c%corner = corner; c%quad = quad; c%edge = edge
        allocate (many(0:nr*nz), source=0)
        do k = 1, 2
            do a = 1, c%n
                associate (p => corner(:, quad(:, a)))
                    from = max(floor((minval(p, 2) - lo)/[c%r(2) - c%r(1), c%z(2) - c%z(1)]), 0)
                    to = min(floor((maxval(p, 2) - lo)/[c%r(2) - c%r(1), c%z(2) - c%z(1)]), &
                        [nr, nz] - 1)
                end associate
                do j = from(2), to(2)
                    do i = from(1), to(1)
                        many(1 + i + nr*j) = many(1 + i + nr*j) + 1
                        if (k == 2) c%some(c%first(1 + i + nr*j) + many(1 + i + nr*j) - 1) = a
                    end do
                end do
            end do
            if (k == 2) return
            c%first = [(1 + sum(many(:i - 1)), i=1, nr*nz + 1)]
            allocate (c%some(sum(many)))
            many = 0
        end do
    end subroutine cells_quads

    !> Cells of a text file (docs/transport-3d.md): comments that start with #, the numbers of
    !> corners and cells, R and Z [m] of each corner, the four corners of each cell.
    subroutine cells_read(file, corner, quad, ok)
        character(len=*), intent(in) :: file
        real(dp), allocatable, intent(out) :: corner(:, :)
        integer, allocatable, intent(out) :: quad(:, :)
        logical, intent(out) :: ok
        character(len=256) :: line
        integer :: unit, io, n(2)
        ok = .false.
        open (newunit=unit, file=file, status='old', action='read', iostat=io)
        if (io /= 0) return
        do
            read (unit, '(a)', iostat=io) line
            if (io /= 0) exit
            if (line(1:1) /= '#') exit
        end do
        if (io == 0) read (line, *, iostat=io) n
        if (io == 0) then
            if (minval(n) > 0) then
                allocate (corner(2, n(1)), quad(4, n(2)))
                read (unit, *, iostat=io) corner, quad
                if (io == 0) ok = all(quad >= 1 .and. quad <= n(1))
            end if
        end if
        close (unit)
    end subroutine cells_read

    subroutine cells_build(c, r, z, nr, nz, planes)
        type(edge_cells_t), intent(out) :: c
        real(dp), intent(in) :: r(2), z(2)
        integer, intent(in) :: nr, nz, planes
        integer :: i
        c%nr = nr; c%nz = nz; c%planes = planes; c%n = nr*nz*planes
        c%r = [(r(1) + (r(2) - r(1))*i/nr, i=0, nr)]
        c%z = [(z(1) + (z(2) - z(1))*i/nz, i=0, nz)]
    end subroutine cells_build

    !> Cell of the Cartesian point x, 0 outside of the grid.
    pure integer function cell_of(c, x) result(n)
        type(edge_cells_t), intent(in) :: c
        real(dp), intent(in) :: x(3)
        integer :: i, j, k
        n = 0
        i = floor((hypot(x(1), x(2)) - c%r(1))/(c%r(2) - c%r(1)))
        j = floor((x(3) - c%z(1))/(c%z(2) - c%z(1)))
        if (i < 0 .or. i >= c%nr .or. j < 0 .or. j >= c%nz) return
        if (allocated(c%quad)) then
            k = 1 + i + c%nr*j
            do i = c%first(k), c%first(k + 1) - 1
                n = c%some(i)
                if (within(c%corner, c%quad(:, n), [hypot(x(1), x(2)), x(3)])) return
            end do
            n = 0
            return
        end if
        k = 0
        if (c%planes > 1) &
            k = min(c%planes - 1, int(modulo(atan2(x(2), x(1)), 2*pi)/(2*pi)*c%planes))
        n = 1 + i + c%nr*(k + c%planes*j)
    end function cell_of

    !> Whether p lies inside the polygon through the given corners.
    pure logical function within(corner, around, p)
        real(dp), intent(in) :: corner(:, :), p(2)
        integer, intent(in) :: around(:)
        integer :: i
        within = .false.
        do i = 1, size(around)
            within = within .neqv. left_of(corner, around(i), around(modulo(i, size(around)) + 1), p)
        end do
    end function within

    !> Whether the ray from p towards large R meets the side between two corners. Their order does
    !> not matter, so that a point near a side is in one of its two cells only.
    pure logical function left_of(corner, c1, c2, p)
        real(dp), intent(in) :: corner(:, :), p(2)
        integer, intent(in) :: c1, c2
        left_of = .false.
        associate (a => corner(:, min(c1, c2)), b => corner(:, max(c1, c2)))
            if ((a(2) > p(2)) .eqv. (b(2) > p(2))) return
            left_of = p(1) < a(1) + (p(2) - a(2))/(b(2) - a(2))*(b(1) - a(1))
        end associate
    end function left_of

    !> Whether the Cartesian point x lies in the hole inside the quadrilaterals.
    pure logical function cell_in_hole(c, x) result(inside)
        type(edge_cells_t), intent(in) :: c
        real(dp), intent(in) :: x(3)
        integer :: i
        inside = .false.
        if (.not. allocated(c%edge)) return
        do i = 1, size(c%edge, 2)
            inside = inside .neqv. left_of(c%corner, c%edge(1, i), c%edge(2, i), &
                [hypot(x(1), x(2)), x(3)])
        end do
    end function cell_in_hole

    !> Whether the Cartesian point x lies beyond the plasma.
    pure logical function cell_empty(c, x) result(empty)
        type(edge_cells_t), intent(in) :: c
        real(dp), intent(in) :: x(3)
        integer :: n
        empty = .false.
        if (allocated(c%quad)) then
            if (cell_of(c, x) == 0) empty = .not. cell_in_hole(c, x)
            return
        end if
        if (.not. allocated(c%empty)) return
        n = cell_of(c, x)
        if (n > 0) empty = c%empty(n)
    end function cell_empty

    pure subroutine cell_split(c, n, i, k, j)
        type(edge_cells_t), intent(in) :: c
        integer, intent(in) :: n
        integer, intent(out) :: i, k, j
        i = mod(n - 1, c%nr) + 1
        k = mod((n - 1)/c%nr, c%planes) + 1
        j = (n - 1)/(c%nr*c%planes) + 1
    end subroutine cell_split

    pure real(dp) function cell_volume(c, n) result(v)
        type(edge_cells_t), intent(in) :: c
        integer, intent(in) :: n
        real(dp) :: x(2)
        integer :: i, k, j
        if (allocated(c%quad)) then
            call quad_ring(c%corner(:, c%quad(:, n)), x, v)
            return
        end if
        call cell_split(c, n, i, k, j)
        v = pi*(c%r(i + 1)**2 - c%r(i)**2)*(c%z(j + 1) - c%z(j))/c%planes
    end function cell_volume

    !> Cartesian centre of a cell.
    pure function cell_centre(c, n) result(x)
        type(edge_cells_t), intent(in) :: c
        integer, intent(in) :: n
        real(dp) :: x(3), r, phi, p(2)
        integer :: i, k, j
        if (allocated(c%quad)) then
            call quad_ring(c%corner(:, c%quad(:, n)), p, r)
            x = [p(1), 0.0_dp, p(2)]
            return
        end if
        call cell_split(c, n, i, k, j)
        r = (c%r(i) + c%r(i + 1))/2
        phi = 2*pi*(k - 0.5_dp)/c%planes
        x = [r*cos(phi), r*sin(phi), (c%z(j) + c%z(j + 1))/2]
    end function cell_centre

    !> Uniform point in the volume of a cell.
    subroutine cells_draw(c, n, g, x)
        type(edge_cells_t), intent(in) :: c
        integer, intent(in) :: n
        type(rng_t), intent(inout) :: g
        real(dp), intent(out) :: x(3)
        real(dp) :: a(3), r, phi, lo(2), hi(2)
        integer :: i, k, j
        if (allocated(c%quad)) then
            lo = minval(c%corner(:, c%quad(:, n)), 2); hi = maxval(c%corner(:, c%quad(:, n)), 2)
            do
                do i = 1, 3
                    call rng_uniform(g, a(i))
                end do
                r = sqrt(lo(1)**2 + a(1)*(hi(1)**2 - lo(1)**2))
                x = [r*cos(2*pi*a(2)), r*sin(2*pi*a(2)), lo(2) + a(3)*(hi(2) - lo(2))]
                if (cell_of(c, x) == n) return
            end do
        end if
        do i = 1, 3
            call rng_uniform(g, a(i))
        end do
        call cell_split(c, n, i, k, j)
        r = sqrt(c%r(i)**2 + a(1)*(c%r(i + 1)**2 - c%r(i)**2))
        phi = 2*pi*(k - 1 + a(2))/c%planes
        x = [r*cos(phi), r*sin(phi), c%z(j) + a(3)*(c%z(j + 1) - c%z(j))]
    end subroutine cells_draw

    !> Centroid (R, Z) of a quadrilateral against the clock and the volume of its ring, by Pappus.
    pure subroutine quad_ring(p, x, volume)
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
    end subroutine quad_ring
end module milca_edge_cells
