!> Spatial discretisation of the whole plasma from the axis to the wall
!> (docs/transport-3d.md): nodes of a grid (R, Z) on poloidal planes, links
!> between neighbours in a plane and field-line legs between planes.
!>
!> A leg starts at a node and follows the field line to the next plane in
!> either direction, where interpolation gives the state, or to the wall.
!> Magnetic coordinates, nested surfaces and a separatrix do not enter, so
!> islands, stochastic regions and open lines need no treatment. Every link
!> moves one conserved flux from one end to the other. The interpolation
!> weights that read the state at the far end also distribute the flux
!> there, so that the sum over all nodes is exact and conduction symmetric.
!>
!> Volumes and areas are those of the full torus. The mesh knows no
!> equation: any fluid field or velocity-space node uses the same links.
module milca_field_aligned_mesh
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_field, only: edge_field_t, edge_field_cyl, FIELD_OK
    use milca_edge_targets, only: edge_mesh_t, mesh_inside, mesh_segment_hit
    use milca_edge_fieldline, only: fieldline_step, fieldline_follow, LINE_HIT, LINE_FAILED
    implicit none
    private
    public :: fa_mesh_t, fa_grid_t, fa_trace_t, fa_build, fa_boxes, fa_foot, fa_trace, fa_span, fa_cut, fa_onto, &
        fa_from

    integer, parameter, public :: FA_OK = 0, FA_BAD_INPUT = 1, FA_FIELD = 2
    integer, parameter :: SHORT = 1, LONG = 2
    real(dp), parameter :: pi = acos(-1.0_dp)

    type :: fa_grid_t
        !> Nodes in every stored plane, by (node, plane). One plane serves for all.
        real(dp), allocatable :: r(:, :), z(:, :)
        !> Planes around the whole torus and field-line steps between them.
        integer :: planes = 16, substeps = 8
        !> Even number of interpolation nodes in each direction.
        integer :: order = 6
        !> Nodes on lines that are shorter than this between two walls [m] are left out.
        !> Their neighbours next to a longer line stay for the interpolation.
        real(dp) :: shortest = 0
        !> Nodes to keep, by (R, Z, plane), if allocated.
        logical, allocatable :: keep(:, :, :)
        !> Nodes on open lines, by (R, Z, plane), if allocated.
        logical, allocatable :: open(:, :, :)
    end type

    type :: fa_mesh_t
        integer :: n = 0, nlegs = 0, nlinks = 0, stored = 0, reduced = 0
        type(fa_grid_t) :: grid
        integer, allocatable :: id(:, :, :)                !< node of (i, j, plane), 0 outside
        integer, allocatable :: before(:)                  !< nodes before each plane
        real(dp), allocatable :: x(:, :), b(:, :), vol(:)  !< (R, phi, Z), (B_R, B_phi, B_Z)
        !> Links in the plane: node, neighbours in R and in Z (0 where one is
        !> missing) and the conductances aa, ab, bb for unit diffusivity [m].
        integer, allocatable :: link(:, :)
        real(dp), allocatable :: c(:, :)
        !> Legs: node, direction +-1, triangle of the wall or 0, length [m],
        !> mean cross section [m^2], |B| at the end and in the mean, end position.
        integer, allocatable :: from(:), dir(:), tri(:), first(:), node(:)
        real(dp), allocatable :: weight(:), length(:), area(:), bend(:), bmean(:), &
            xend(:, :)
        !> Weights for a flow. It deposits particles with them, which would remove them where
        !> a weight is negative and the density falls over a few cells. Next to open lines
        !> they are the positive weights of order 2, else the same as weight.
        real(dp), allocatable :: share(:)
        !> Faces between neighbours 1 and 2 in the plane, which look from 1 to 2, and the nodes
        !> around their two ends, six in a grid in (R, Z). turn times a potential in V at these nodes is the volume
        !> per time [m^3/s] that E x B carries through the face.
        integer, allocatable :: face(:, :)
        real(dp), allocatable :: turn(:, :)
        !> Nodes before neighbour 1 and after neighbour 2 on the line through both, 0 without one.
        integer, allocatable :: beyond(:, :)
        !> The same out of cell rim(1) through faces without a neighbour. No plasma passes them, but
        !> the divergence of a flow along the wall needs them.
        integer, allocatable :: rim(:, :)
        real(dp), allocatable :: turn_rim(:, :)
        real(dp), allocatable :: span_rim(:)    !< span there
        real(dp), allocatable :: span(:)        !< fa_span of every node
        integer, allocatable :: past(:, :)      !< place (i, j, plane) in the grid behind it
        !> Volume per time and eV that the gradient and curvature of the field move out through
        !> it, -2 pi times the change of span from its first to its second end.
        real(dp), allocatable :: lift(:)
        !> Side faces of cells next to the wall [m^2], per node.
        real(dp), allocatable :: side(:)
        !> Cell with a face at the wall next to the end of a leg there, 0 without, and the cross
        !> section [m^2] of the flux tubes through the faces of a cell, and that of the legs that
        !> end next to it.
        integer, allocatable :: door(:)
        real(dp), allocatable :: doorway(:), ending(:)
        real(dp), allocatable :: part(:)    !< of a leg in the legs next to the same cell
        !> Ends (R, Z) of the sides where the legs of cells along the surfaces meet a plate.
        real(dp), allocatable :: plate(:, :, :)
        !> Nodes whose line meets the wall within one step.
        logical, allocatable :: near(:)
    end type

    type :: fa_trace_t
        real(dp) :: x(3) = 0, length = 0, bint = 0, bend = 0
        integer :: tri = 0
        logical :: ok = .false.
    end type
contains

    subroutine fa_build(m, field, wall, grid, status)
        type(fa_mesh_t), intent(out) :: m
        class(edge_field_t), intent(in) :: field
        type(edge_mesh_t), intent(in) :: wall
        type(fa_grid_t), intent(in) :: grid
        integer, intent(out) :: status
        type(fa_trace_t), allocatable :: t(:, :)
        real(dp), allocatable :: w(:, :, :), w2(:, :, :)
        real(dp), allocatable :: leaving(:, :)    ! flux of the field through the faces at the wall
        logical, allocatable :: open_line(:)
        integer, allocatable :: ids(:, :, :), cnt(:, :), kinds(:, :, :)
        real(dp) :: dphi, copies, flux, wp(4)
        integer :: id2(4), c2
        integer :: nr, nz, i, j, k, l, d, a, periods, bad, st, q, m2
        status = FA_BAD_INPUT
        nr = size(grid%r, 1); nz = size(grid%z, 1)
        periods = max(field%periods, 1)
        if (min(nr, nz) < grid%order .or. mod(grid%order, 2) /= 0) return
        if (grid%order < 2 .or. grid%substeps < 1 .or. grid%planes < 1) return
        if (mod(grid%planes, periods) /= 0) return
        m%grid = grid
        dphi = 2*pi/grid%planes
        ! An axisymmetric field needs one plane, whatever the step along the line.
        m%stored = grid%planes/periods
        if (field%periods == 0) m%stored = 1
        copies = real(grid%planes, dp)/m%stored
        if (size(grid%r, 2) == 1) m%grid%r = spread(grid%r(:, 1), 2, m%stored)
        if (size(grid%z, 2) == 1) m%grid%z = spread(grid%z(:, 1), 2, m%stored)
        if (any([size(m%grid%r, 2), size(m%grid%z, 2)] /= m%stored)) return
        if (allocated(grid%keep)) then
            if (any(shape(grid%keep) /= [nr, nz, m%stored])) return
        end if
        if (allocated(grid%open)) then
            if (any(shape(grid%open) /= [nr, nz, m%stored])) return
        end if

        allocate (m%id(nr, nz, m%stored), source=0)
        !$omp parallel do collapse(3) schedule(dynamic, 64)
        do k = 1, m%stored
            do j = 1, nz
                do i = 1, nr
                    if (allocated(grid%keep)) then
                        if (.not. grid%keep(i, j, k)) cycle
                    end if
                    associate (x => [m%grid%r(i, k), (k - 1)*dphi, m%grid%z(j, k)])
                        m%id(i, j, k) = node_kind(field, wall, m%grid, x)
                    end associate
                end do
            end do
        end do
        ! Cells around long lines are complete, also where a short line passes a corner.
        kinds = m%id
        do k = 1, m%stored
            do j = 1, nz
                do i = 1, nr
                    if (kinds(i, j, k) == SHORT) m%id(i, j, k) = maxval(kinds( &
                        max(i - 1, 1):min(i + 1, nr), max(j - 1, 1):min(j + 1, nz), k)) - SHORT
                end do
            end do
        end do
        do k = 1, m%stored
            do j = 1, nz
                do i = 1, nr
                    if (m%id(i, j, k) == 0) cycle
                    m%n = m%n + 1
                    m%id(i, j, k) = m%n
                end do
            end do
        end do
        if (m%n == 0) return
        m%before = [(count(m%id(:, :, :k) > 0), k=0, m%stored)]
        allocate (m%x(3, m%n), m%b(3, m%n), m%vol(m%n), m%side(m%n), m%span(m%n))
        do k = 1, m%stored
            do j = 1, nz
                do i = 1, nr
                    if (m%id(i, j, k) > 0) m%x(:, m%id(i, j, k)) = &
                        [m%grid%r(i, k), (k - 1)*dphi, m%grid%z(j, k)]
                end do
            end do
        end do
        status = FA_FIELD
        allocate (t(-1:1, m%n))
        bad = 0
        !$omp parallel do schedule(dynamic, 64) private(d, st) reduction(+:bad)
        do a = 1, m%n
            call edge_field_cyl(field, m%x(1, a), m%x(2, a), m%x(3, a), m%b(:, a), st)
            if (st /= FIELD_OK) bad = bad + 1
            do d = -1, 1, 2
                call fa_trace(field, wall, m%x(:, a), d*dphi, grid%substeps, t(d, a))
                if (.not. t(d, a)%ok) bad = bad + 1
            end do
        end do
        if (bad > 0) return
        call plane_links(m, dphi*copies)
        m%span = [(fa_span(m%x(1, a), m%b(:, a), m%stored == 1), a=1, m%n)]
        call plane_faces(m, field, dphi*copies, leaving, bad)
        if (bad > 0) return
        m%near = [(max(t(-1, a)%tri, t(1, a)%tri) > 0, a=1, m%n)]
        open_line = m%near
        if (allocated(grid%open)) open_line = open_line .or. pack(grid%open, m%id > 0)

        m2 = grid%order**2
        allocate (w(m2, -1:1, m%n), w2(m2, -1:1, m%n), ids(m2, -1:1, m%n), cnt(-1:1, m%n))
        cnt = 0
        !$omp parallel do schedule(dynamic, 64) private(d, k, i, id2, wp, c2)
        do a = 1, m%n
            do d = -1, 1, 2
                if (t(d, a)%tri > 0) cycle
                k = modulo(nint(m%x(2, a)/dphi) + d, m%stored) + 1
                call fa_foot(m, k, t(d, a)%x([1, 3]), ids(:, d, a), w(:, d, a), cnt(d, a))
                w2(:, d, a) = w(:, d, a)
                if (.not. any(open_line(ids(:cnt(d, a), d, a)))) cycle
                call fa_foot(m, k, t(d, a)%x([1, 3]), id2, wp, c2, order=2)
                do i = 1, cnt(d, a)
                    w2(i, d, a) = sum(wp(:c2), mask=id2(:c2) == ids(i, d, a))
                end do
            end do
        end do
        m%nlegs = 2*m%n
        allocate (m%from(m%nlegs), m%dir(m%nlegs), m%tri(m%nlegs), m%first(m%nlegs + 1), &
            m%length(m%nlegs), m%area(m%nlegs), m%bend(m%nlegs), &
            m%bmean(m%nlegs), m%xend(3, m%nlegs), m%node(sum(cnt)), m%weight(sum(cnt)), &
            m%share(sum(cnt)))
        l = 0; q = 1
        do a = 1, m%n
            do d = -1, 1, 2
                l = l + 1
                m%from(l) = a; m%dir(l) = d; m%tri(l) = t(d, a)%tri
                m%length(l) = t(d, a)%length
                m%bend(l) = t(d, a)%bend; m%xend(:, l) = t(d, a)%x
                ! Both directions cover the volume between two planes, each with half of
                ! the flux. The volume in front of a wall is reached from one side only.
                flux = abs(m%b(2, a))*m%vol(a)/(dphi*m%x(1, a))
                if (t(d, a)%tri == 0) flux = flux/2
                m%bmean(l) = t(d, a)%bint/t(d, a)%length
                m%area(l) = flux/m%bmean(l)
                m%first(l) = q
                m%node(q:q + cnt(d, a) - 1) = ids(:cnt(d, a), d, a)
                m%weight(q:q + cnt(d, a) - 1) = w(:cnt(d, a), d, a)
                m%share(q:q + cnt(d, a) - 1) = w2(:cnt(d, a), d, a)
                q = q + cnt(d, a)
                if (t(d, a)%tri == 0 .and. cnt(d, a) < m2) m%reduced = m%reduced + 1
            end do
        end do
        m%first(m%nlegs + 1) = q
        call doors(m, leaving)
        status = FA_OK
    end subroutine fa_build

    !> 0 where no node can be, SHORT on a line shorter than the grid allows, LONG else.
    integer function node_kind(field, wall, grid, x) result(kind)
        class(edge_field_t), intent(in) :: field
        type(edge_mesh_t), intent(in) :: wall
        type(fa_grid_t), intent(in) :: grid
        real(dp), intent(in) :: x(3)
        real(dp), parameter :: strayed = 1e-4_dp    ! [m]
        type(fa_trace_t) :: leg, back
        real(dp) :: s, length, xe(3), dphi
        integer :: d, tri, hit
        kind = 0
        if (.not. mesh_inside(wall, cart(x))) return
        dphi = 2*pi/grid%planes
        length = 0
        do d = -1, 1, 2
            s = 0
            if (grid%shortest > 0) then
                call fieldline_follow(field, wall, cart(x), d, dphi/grid%substeps, &
                    grid%shortest, s, xe, tri, hit)
                ! The field may end between the wall and the coils.
                if (hit == LINE_FAILED) return
            end if
            call fa_trace(field, wall, x, d*dphi, grid%substeps, leg)
            if (.not. leg%ok) return
            ! Steps close to a coil may land anywhere. The way back reveals them.
            if (leg%tri == 0) then
                call fa_trace(field, wall, leg%x, -d*dphi, grid%substeps, back)
                if (.not. back%ok .or. norm2(back%x([1, 3]) - x([1, 3])) > strayed) return
            end if
            length = length + s
        end do
        kind = merge(LONG, SHORT, length >= grid%shortest)
    end function node_kind

    !> Nodes (n(1), n(2)) in every stored plane over the box around the lines that surround
    !> the axis, (R, Z) in the first plane, and are longer than closed [m], with a margin
    !> [m]. The surfaces of a stellarator turn, so a common box would be mostly empty.
    subroutine fa_boxes(grid, field, wall, lo, hi, n, axis, closed, margin)
        type(fa_grid_t), intent(inout) :: grid
        class(edge_field_t), intent(in) :: field
        type(edge_mesh_t), intent(in) :: wall
        real(dp), intent(in) :: lo(2), hi(2), axis(2), closed, margin
        integer, intent(in) :: n(2)
        integer, parameter :: probes = 40
        type(fa_grid_t) :: probe
        type(fa_trace_t) :: t
        real(dp) :: step(2), box(2, 2), dphi, x(3)
        logical :: hit(probes, probes)
        integer :: i, j, k, planes
        planes = 1
        if (field%periods > 0 .and. grid%shortest > 0) planes = grid%planes/field%periods
        if (allocated(grid%r)) deallocate (grid%r, grid%z)
        allocate (grid%r(n(1), planes), grid%z(n(2), planes))
        dphi = 2*pi/grid%planes
        step = (hi - lo)/probes
        probe = grid; probe%shortest = closed
        t%x = [axis(1), 0.0_dp, axis(2)]
        do k = 1, planes
            hit = .true.
            if (planes > 1) then
                !$omp parallel do collapse(2) schedule(dynamic, 8) private(x)
                do j = 1, probes
                    do i = 1, probes
                        x = [lo(1) + step(1)*(i - 0.5_dp), (k - 1)*dphi, &
                            lo(2) + step(2)*(j - 0.5_dp)]
                        hit(i, j) = node_kind(field, wall, probe, x) == LONG
                    end do
                end do
                hit = connected(hit, 1 + int((t%x([1, 3]) - lo)/step))
                x = t%x
                call fa_trace(field, wall, x, dphi, grid%substeps, t)
            end if
            box(:, 1) = [findloc(any(hit, 2), .true., 1), findloc(any(hit, 1), .true., 1)] - 1
            box(:, 2) = [findloc(any(hit, 2), .true., 1, back=.true.), &
                findloc(any(hit, 1), .true., 1, back=.true.)]
            box(:, 1) = max(lo + step*box(:, 1) - margin, lo)
            box(:, 2) = min(lo + step*box(:, 2) + margin, hi)
            grid%r(:, k) = [(box(1, 1) + (box(1, 2) - box(1, 1))*(i - 0.5_dp)/n(1), i=1, n(1))]
            grid%z(:, k) = [(box(2, 1) + (box(2, 2) - box(2, 1))*(i - 0.5_dp)/n(2), i=1, n(2))]
        end do
    end subroutine fa_boxes

    !> The part of yes that hangs together with the point p, which always belongs to it.
    function connected(yes, p) result(part)
        logical, intent(in) :: yes(:, :)
        integer, intent(in) :: p(2)
        logical :: part(size(yes, 1), size(yes, 2))
        integer :: i, j, before
        part = .false.
        part(p(1), p(2)) = .true.
        do
            before = count(part)
            do j = 1, size(yes, 2)
                do i = 1, size(yes, 1)
                    if (yes(i, j)) part(i, j) = any(part(max(i - 1, 1):min(i + 1, size(yes, 1)), &
                        max(j - 1, 1):min(j + 1, size(yes, 2))))
                end do
            end do
            if (count(part) == before) exit
        end do
    end function connected

    !> Field line from x = (R, phi, Z) over the angle h in n steps, or to the
    !> wall. bint is the integral of |B| along it.
    subroutine fa_trace(field, wall, x, h, n, t)
        class(edge_field_t), intent(in) :: field
        type(edge_mesh_t), intent(in) :: wall
        real(dp), intent(in) :: x(3), h
        integer, intent(in) :: n
        type(fa_trace_t), intent(out) :: t
        real(dp) :: y(3), y1(3), b0, b1, bm, f, phi, p0(3), p1(3), ym(3)
        integer :: i, st
        y = [x(1), x(3), 0.0_dp]
        phi = x(2)
        call modulus(y, phi, b0)
        do i = 1, n
            st = LINE_HIT
            call fieldline_step(field, phi, y, h/n, y1, st)
            if (st /= LINE_HIT) return
            p0 = cart([y(1), phi, y(2)]); p1 = cart([y1(1), phi + h/n, y1(2)])
            call mesh_segment_hit(wall, p0, p1, f, t%tri)
            if (t%tri > 0) call fieldline_step(field, phi, y, f*h/n, y1, st)
            if (t%tri == 0) f = 1
            if (st /= LINE_HIT) return
            call fieldline_step(field, phi, y, f*h/(2*n), ym, st)
            if (st /= LINE_HIT) return
            call modulus(ym, phi + f*h/(2*n), bm)
            phi = phi + f*h/n
            call modulus(y1, phi, b1)
            if (st /= LINE_HIT) return
            t%bint = t%bint + (y1(3) - y(3))*(b0 + 4*bm + b1)/6
            y = y1; b0 = b1
            if (t%tri > 0) exit
        end do
        t%x = [y(1), phi, y(2)]
        t%length = y(3); t%bend = b0
        t%ok = t%length > 0
    contains
        subroutine modulus(u, angle, bmod)
            real(dp), intent(in) :: u(3), angle
            real(dp), intent(out) :: bmod
            real(dp) :: bc(3)
            integer :: s
            call edge_field_cyl(field, u(1), angle, u(2), bc, s)
            bmod = norm2(bc)
            if (s /= FIELD_OK) st = LINE_HIT + 1
        end subroutine modulus
    end subroutine fa_trace

    !> Tensor Lagrange weights at p = (R, Z) in the stored plane k. Next to
    !> the wall the order drops.
    !> The state jumps between a line that meets the wall and its neighbour that
    !> passes, so that only the positive weights of order 2 are allowed there.
    !> The last resort is the nearest node of the cell.
    subroutine fa_foot(m, k, p, node, w, count, order)
        type(fa_mesh_t), intent(in) :: m
        integer, intent(in) :: k
        real(dp), intent(in) :: p(2)
        integer, intent(in), optional :: order
        integer, intent(out) :: node(:), count
        real(dp), intent(out) :: w(:)
        integer :: top, ic, jc, o, i0, j0, a, b, ib, jb
        real(dp) :: wr(m%grid%order), wz(m%grid%order), best, d
        associate (r => m%grid%r(:, k), z => m%grid%z(:, k))
            ic = locate(r, p(1)); jc = locate(z, p(2))
            top = m%grid%order
            if (present(order)) top = order
            do o = top, 2, -2
                i0 = ic - o/2; j0 = jc - o/2
                if (min(i0, j0) < 0 .or. i0 + o > size(r) .or. j0 + o > size(z)) cycle
                if (any(m%id(i0 + 1:i0 + o, j0 + 1:j0 + o, k) == 0)) cycle
                if (o > 2) then
                    if (any(m%near([m%id(i0 + 1:i0 + o, j0 + 1:j0 + o, k)]))) cycle
                end if
                call lagrange(r(i0 + 1:i0 + o), p(1), wr(:o))
                call lagrange(z(j0 + 1:j0 + o), p(2), wz(:o))
                count = o*o
                do b = 1, o
                    do a = 1, o
                        node(a + o*(b - 1)) = m%id(i0 + a, j0 + b, k)
                        w(a + o*(b - 1)) = wr(a)*wz(b)
                    end do
                end do
                return
            end do
            best = huge(best); count = 0
            do o = 1, max(size(r), size(z))
                do jb = max(1, jc + 1 - o), min(size(z), jc + o)
                    do ib = max(1, ic + 1 - o), min(size(r), ic + o)
                        if (m%id(ib, jb, k) == 0) cycle
                        d = hypot(r(ib) - p(1), z(jb) - p(2))
                        if (d >= best) cycle
                        best = d; count = 1; node(1) = m%id(ib, jb, k); w(1) = 1
                    end do
                end do
                if (count > 0) return
            end do
        end associate
    end subroutine fa_foot

    pure integer function locate(x, p) result(i)
        real(dp), intent(in) :: x(:), p
        integer :: hi, mid
        i = 1; hi = size(x)
        do while (hi - i > 1)
            mid = (i + hi)/2
            if (x(mid) <= p) then
                i = mid
            else
                hi = mid
            end if
        end do
    end function locate

    pure subroutine lagrange(x, p, w)
        real(dp), intent(in) :: x(:), p
        real(dp), intent(out) :: w(:)
        integer :: i, j
        w = 1
        do i = 1, size(x)
            do j = 1, size(x)
                if (j /= i) w(i) = w(i)*(p - x(j))/(x(i) - x(j))
            end do
        end do
    end subroutine lagrange

    !> E x B reaches the wall through the faces of the cells there, the flow along the field
    !> through the ends of the legs, which lie within one step of it. Each end belongs to the
    !> nearest cell at the wall that has one itself.
    !> Whole rows of nodes lie within this step, so that the flux of the field in their legs is not
    !> that through the wall, which those next to each other get here together. Otherwise the
    !> density at the wall would be wrong by the ratio of both.
    subroutine doors(m, leaving)
        type(fa_mesh_t), intent(inout) :: m
        real(dp), intent(in) :: leaving(:, :)
        logical :: edge(m%n)
        integer :: l, a, b, k
        real(dp) :: wide(2), gap, far, tubes(3), carried(m%n), ratio(m%n)
        real(dp), parameter :: near = 3.5_dp    ! in cells
        allocate (m%door(m%nlegs), source=0)
        allocate (m%doorway(m%n), m%ending(m%n), source=0.0_dp)
        allocate (m%part(m%nlegs), source=0.0_dp)
        edge = .false.
        edge(m%rim(1, :)) = .true.
        edge = edge .and. m%near
        !$omp parallel do schedule(dynamic, 64) private(a, k, wide, gap, far)
        do l = 1, m%nlegs
            if (m%tri(l) == 0) cycle
            k = count(m%before < m%from(l))
            wide = [m%grid%r(2, k) - m%grid%r(1, k), m%grid%z(2, k) - m%grid%z(1, k)]
            gap = 2
            do a = m%before(k) + 1, merge(m%before(min(k + 1, m%stored)), m%n, k < m%stored)
                if (.not. edge(a)) cycle
                far = norm2((m%x([1, 3], a) - m%xend([1, 3], l))/wide)
                if (far < gap) m%door(l) = a
                gap = min(gap, far)
            end do
        end do
        carried = 0
        do l = 1, m%nlegs
            a = m%door(l)
            if (a > 0) carried(a) = carried(a) + m%area(l)*m%bmean(l)
        end do
        ratio = 0
        !$omp parallel do schedule(dynamic, 64) private(b, k, wide, tubes)
        do a = 1, m%n
            if (.not. carried(a) > 0) cycle
            k = count(m%before < a)
            wide = [m%grid%r(2, k) - m%grid%r(1, k), m%grid%z(2, k) - m%grid%z(1, k)]
            tubes = 0
            do b = m%before(k) + 1, merge(m%before(min(k + 1, m%stored)), m%n, k < m%stored)
                if (.not. edge(b)) cycle
                if (norm2((m%x([1, 3], b) - m%x([1, 3], a))/wide) < near) &
                    tubes = tubes + [leaving(:, b), carried(b)]
            end do
            ! Where the field runs along the wall, what passes the faces of a staircase cancels,
            ! and their sum says nothing.
            if (abs(tubes(1)) > tubes(2)/2) ratio(a) = abs(tubes(1))/tubes(3)
            if (ratio(a) < 0.3_dp .or. ratio(a) > 3) ratio(a) = 0
        end do
        do l = 1, m%nlegs
            a = m%door(l)
            if (a == 0) cycle
            if (.not. ratio(a) > 0) then
                m%door(l) = 0
                cycle
            end if
            m%area(l) = m%area(l)*ratio(a)
            m%part(l) = m%area(l)*m%bmean(l)/(ratio(a)*carried(a))
            m%ending(a) = m%ending(a) + m%area(l)*m%bmean(l)/m%bend(l)
            m%doorway(a) = m%doorway(a) + m%part(l)*abs(leaving(1, a))/m%bend(l)
        end do
    end subroutine doors

    !> Weight of the drifts in the plane. Out of a cell the potential phi carries the volume
    !> 2 pi span (phi_2 - phi_1) through the face from 1 to 2, and the gradient and curvature of
    !> the field carry -2 pi T/e (span_2 - span_1).
    !> In axisymmetry both are exact with R B_phi/B^2, which is the flux of curl(B/B^2) for a
    !> vacuum field. In the planes of a stellarator it is R/B_phi: with b . grad(phi) = 0 the
    !> drift moves plasma through the plane with e_phi x grad(phi)/B_phi, and the rest goes along
    !> the field.
    pure real(dp) function fa_span(r, b, axisymmetric) result(span)
        real(dp), intent(in) :: r, b(3)
        logical, intent(in) :: axisymmetric
        span = r/b(2)
        if (axisymmetric) span = r*b(2)/dot_product(b, b)
    end function fa_span

    !> The difference of the potential between the ends of a face, each the mean of the nodes
    !> around it, makes a uniform plasma flow without divergence but for the gradient of span.
    !> leaving is the flux of B [T m^2] out of each cell through faces without a neighbour and the
    !> sum of its magnitudes.
    subroutine plane_faces(m, field, angle, leaving, bad)
        type(fa_mesh_t), intent(inout) :: m
        class(edge_field_t), intent(in) :: field
        real(dp), intent(in) :: angle
        real(dp), allocatable, intent(out) :: leaving(:, :)
        integer, intent(out) :: bad        !< ends of faces where the field failed
        integer :: i, j, k, l, pass, along, a, b, e(2), id(6), rims, way
        real(dp) :: c(6), wide, step(2), at(2), b3(3), span(2)
        integer :: s, st
        allocate (leaving(2, m%n), source=0.0_dp)
        bad = 0
        do pass = 1, 2
            l = 0; rims = 0
            do k = 1, m%stored
                do j = 1, size(m%grid%z, 1)
                    do i = 1, size(m%grid%r, 1)
                        do along = 1, 2
                            e = merge([1, 0], [0, 1], along == 1)
                            a = node(i, j); b = node(i + e(1), j + e(2))
                            if (a == 0) cycle
                            do way = -1, 1, 2
                                if (node(i + way*e(1), j + way*e(2)) > 0) cycle
                                rims = rims + 1
                                if (pass == 1) cycle
                                call ends(way*e)
                                m%rim(:, rims) = merge(id, a, id > 0)
                                m%past(:, rims) = [i + way*e(1), j + way*e(2), k]
                                step = [m%grid%r(2, k) - m%grid%r(1, k), &
                                    m%grid%z(2, k) - m%grid%z(1, k)]/2
                                do s = 1, 2
                                    at = m%x([1, 3], a) + step*(way*e + (2*s - 3)*(1 - e))
                                    call edge_field_cyl(field, at(1), m%x(2, a), at(2), b3, st)
                                    if (st /= FIELD_OK) bad = bad + 1
                                    span(s) = fa_span(at(1), b3, m%stored == 1)
                                end do
                                m%span_rim(rims) = sum(span)/2
                                m%lift(rims) = -way*(3 - 2*along)*angle*(span(2) - span(1))
                                wide = way*angle*m%x(1, a)*merge(m%b(1, a)*(m%grid%z(2, k) - &
                                    m%grid%z(1, k)), m%b(3, a)*(m%grid%r(2, k) - m%grid%r(1, k)), along == 1)
                                leaving(:, a) = leaving(:, a) + [wide, abs(wide)]
                                m%turn_rim(:, rims) = way*c*angle*(3 - 2*along)*m%span_rim(rims)
                            end do
                            if (b == 0) cycle
                            l = l + 1
                            if (pass == 1) cycle
                            call ends(e)
                            m%face(:, l) = merge(id, a, id > 0)
                            m%beyond(:, l) = [node(i - e(1), j - e(2)), node(i + 2*e(1), j + 2*e(2))]
                            m%turn(:, l) = c*angle*(3 - 2*along)*sum(m%span([a, b]))/2
                        end do
                    end do
                end do
            end do
            if (pass == 1) allocate (m%face(6, l), m%turn(6, l), m%beyond(2, l), m%rim(6, rims), &
                m%turn_rim(6, rims), m%span_rim(rims), m%past(3, rims), m%lift(rims))
        end do
    contains
        !> Nodes around the face towards the cell at the distance to, and the difference between its
        !> ends.
        subroutine ends(to)
            integer, intent(in) :: to(2)
            integer :: s, up(2)
            id(1:2) = [a, node(i + to(1), j + to(2))]
            c = 0
            do s = 1, 2
                up = (2*s - 3)*[e(2), e(1)]
                id(2*s + 1:2*s + 2) = [node(i + up(1), j + up(2)), &
                    node(i + up(1) + to(1), j + up(2) + to(2))]
                associate (q => id([1, 2, 2*s + 1, 2*s + 2]))
                    c([1, 2, 2*s + 1, 2*s + 2]) = c([1, 2, 2*s + 1, 2*s + 2]) &
                        + (2*s - 3)*merge(1.0_dp, 0.0_dp, q > 0)/count(q > 0)
                end associate
            end do
        end subroutine ends

        pure integer function node(i1, j1)
            integer, intent(in) :: i1, j1
            node = 0
            if (min(i1, j1) >= 1 .and. i1 <= size(m%id, 1) .and. j1 <= size(m%id, 2)) &
                node = m%id(i1, j1, k)
        end function node
    end subroutine plane_faces

    !> Volumes and links. With b.grad u = 0 the angle derivative of u is
    !> -(b_R u_R + b_Z u_Z) R/b_phi, so that |grad u|^2 in the plane carries the
    !> tensor I + b_p b_p/b_phi^2. Each quarter of a cell adds the energy of the
    !> two differences that meet at its node.
    subroutine plane_links(m, angle)
        type(fa_mesh_t), intent(inout) :: m
        real(dp), intent(in) :: angle
        integer :: i, j, k, a, si, sj, na, nb, nr, nz, pass, l
        real(dp) :: hr, hz, br, bz, q
        nr = size(m%grid%r, 1); nz = size(m%grid%z, 1)
        do pass = 1, 2
            l = 0
            m%vol = 0; m%side = 0
            do k = 1, m%stored
                do j = 1, nz
                    do i = 1, nr
                        a = m%id(i, j, k)
                        if (a == 0) cycle
                        br = m%b(1, a)/m%b(2, a); bz = m%b(3, a)/m%b(2, a)
                        do sj = -1, 1, 2
                            hz = m%grid%z(clip(j + sj, nz), k) - m%grid%z(clip(j, nz), k)
                            if (clip(j + sj, nz) == j) hz = m%grid%z(j, k) - m%grid%z(j - sj, k)
                            nb = neighbour(i, j + sj, k)
                            do si = -1, 1, 2
                                hr = m%grid%r(clip(i + si, nr), k) - m%grid%r(clip(i, nr), k)
                                if (clip(i + si, nr) == i) hr = m%grid%r(i, k) - m%grid%r(i - si, k)
                                na = neighbour(i + si, j, k)
                                q = m%x(1, a)*angle*abs(hr*hz)/4
                                m%vol(a) = m%vol(a) + q
                                if (na == 0) m%side(a) = m%side(a) + 2*q/abs(hr)
                                if (nb == 0) m%side(a) = m%side(a) + 2*q/abs(hz)
                                if (na == 0 .and. nb == 0) cycle
                                l = l + 1
                                if (pass == 1) cycle
                                m%link(:, l) = [a, na, nb]
                                m%c(:, l) = q*[(1 + br**2)/hr**2, br*bz/(hr*hz), &
                                    (1 + bz**2)/hz**2]
                                if (na == 0) m%c(1:2, l) = 0
                                if (nb == 0) m%c(2:3, l) = 0
                            end do
                        end do
                    end do
                end do
            end do
            if (pass == 1) then
                m%nlinks = l
                allocate (m%link(3, l), m%c(3, l))
            end if
        end do
    contains
        pure integer function clip(q1, n)
            integer, intent(in) :: q1, n
            clip = min(max(q1, 1), n)
        end function clip
        pure integer function neighbour(i1, j1, k1) result(id)
            integer, intent(in) :: i1, j1, k1
            id = 0
            if (min(i1, j1) >= 1 .and. i1 <= nr .and. j1 <= nz) id = m%id(i1, j1, k1)
        end function neighbour
    end subroutine plane_links

    !> Values v of fields at the nodes from those, old, at the places x = (R, phi, Z) of another grid
    !> in square cells: a quadratic fit in R and Z to the cells around in the nearest plane, within
    !> their range. A mean of them would be of first order, and its errors in the temperature and the
    !> potential drive heat and currents along the field that only very short steps follow. A
    !> node at a place of the other grid takes the values there. same: all do.
    subroutine fa_from(m, x, old, v, same)
        type(fa_mesh_t), intent(in) :: m
        real(dp), intent(in) :: x(:, :), old(:, :)
        real(dp), intent(out) :: v(:, :)
        logical, intent(out) :: same
        real(dp) :: d2(size(x, 2)), h, a(6, 6), b(6, size(old, 1)), p(6), w
        integer :: near(size(x, 2)), count1, i, j, k, c
        logical :: all_same
        all_same = .true.
        !$omp parallel do schedule(static) private(d2, h, a, b, p, w, near, count1, j, k, c) &
        !$omp reduction(.and.: all_same)
        do i = 1, m%n
            associate (plane => x(2, minloc(abs(x(2, :) - m%x(2, i)), 1)))
                d2 = (x(1, :) - m%x(1, i))**2 + (x(3, :) - m%x(3, i))**2
                where (abs(x(2, :) - plane) > 1e-9_dp) d2 = huge(1.0_dp)
                c = minloc(d2, 1)
                v(:, i) = old(:, c)
                if (d2(c) + (m%x(1, i)*(plane - m%x(2, i)))**2 < 1e-12_dp) cycle
            end associate
            all_same = .false.
            h = sqrt(minval((x(1, :) - x(1, c))**2 + (x(3, :) - x(3, c))**2, &
                d2 < huge(1.0_dp) .and. [(j /= c, j=1, size(x, 2))]))
            count1 = 0; a = 0; b = 0
            do j = 1, size(x, 2)
                if (d2(j) > (3*h)**2) cycle
                count1 = count1 + 1; near(count1) = j
                p(:3) = [1.0_dp, (x(1, j) - m%x(1, i))/h, (x(3, j) - m%x(3, i))/h]
                p(4:) = [p(2)**2, p(2)*p(3), p(3)**2]
                w = exp(-d2(j)/h**2)
                do k = 1, 6
                    a(:, k) = a(:, k) + w*p*p(k)
                end do
                do k = 1, size(old, 1)
                    b(:, k) = b(:, k) + w*p*old(k, j)
                end do
            end do
            ! At an edge with few cells around the fit is undetermined. This chooses the flat one.
            do k = 2, 6
                a(k, k) = a(k, k) + merge(1e-6_dp, 1e-4_dp, k < 4)*a(1, 1)
            end do
            do k = 1, 5
                do j = k + 1, 6
                    w = a(j, k)/a(k, k)
                    a(j, k:) = a(j, k:) - w*a(k, k:); b(j, :) = b(j, :) - w*b(k, :)
                end do
            end do
            do k = 6, 1, -1
                b(k, :) = (b(k, :) - matmul(a(k, k + 1:), b(k + 1:, :)))/a(k, k)
            end do
            associate (around => pack(near(:count1), d2(near(:count1)) < (1.6_dp*h)**2))
                if (size(around) == 0) cycle
                v(:, i) = min(max(b(1, :), minval(old(:, around), 2)), maxval(old(:, around), 2))
            end associate
        end do
        same = all_same
    end subroutine fa_from

    !> Weights share of the nodes beside(:, l) that continue a field linearly from the cell a at the
    !> face m%rim(:, l) to a surface at the distance depth(a) [m] along normal(:, a) in (R, Z),
    !> with the gradient of least squares over its eight neighbours in the grid, or those with a
    !> common side where there is none. The cell has the share 1 and no
    !> part in the gradient. With a larger share a flow from the surface into a cell would grow
    !> faster than what the cell holds, and an excess would feed itself. With a smaller one a flow
    !> out of an empty cell would go on. Without three neighbours that are not on a line the field
    !> keeps the value of the cell.
    subroutine fa_onto(m, normal, depth, beside, share)
        type(fa_mesh_t), intent(in) :: m
        real(dp), intent(in) :: normal(:, :), depth(:)
        integer, allocatable, intent(out) :: beside(:, :)
        real(dp), allocatable, intent(out) :: share(:, :)
        real(dp) :: d(2, 9), q(3), det, g(2)
        integer :: place(3, m%n), around(4, m%n), l, a, b, i, j, k, s
        allocate (beside(9, size(m%rim, 2)), share(9, size(m%rim, 2)))
        around = 0
        if (allocated(m%id)) then
            do k = 1, m%stored
                do j = 1, size(m%id, 2)
                    do i = 1, size(m%id, 1)
                        if (m%id(i, j, k) > 0) place(:, m%id(i, j, k)) = [i, j, k]
                    end do
                end do
            end do
        else
            do l = 1, size(m%face, 2)
                do i = 1, 2
                    a = m%face(i, l)
                    around(findloc(around(:, a), 0, 1), a) = m%face(3 - i, l)
                end do
            end do
        end if
        do l = 1, size(m%rim, 2)
            a = m%rim(1, l)
            beside(:, l) = a; share(:, l) = [1.0_dp, spread(0.0_dp, 1, 8)]
            d = 0; s = 1
            do i = 1, 9
                if (allocated(m%id)) then
                    b = 0
                    associate (at => place(1:2, a) + [modulo(i - 1, 3), (i - 1)/3] - 1)
                        if (all(at >= 1 .and. at <= shape(m%id(:, :, 1)))) &
                            b = m%id(at(1), at(2), place(3, a))
                    end associate
                else
                    b = merge(around(min(i, 4), a), 0, i <= 4)
                end if
                if (b == 0 .or. b == a) cycle
                s = s + 1
                beside(s, l) = b; d(:, s) = m%x([1, 3], b) - m%x([1, 3], a)
            end do
            if (s < 4) cycle
            d(:, 2:s) = d(:, 2:s) - spread(sum(d(:, 2:s), 2)/(s - 1), 2, s - 1)
            q = [sum(d(1, :)**2), sum(d(1, :)*d(2, :)), sum(d(2, :)**2)]
            det = q(1)*q(3) - q(2)**2
            if (.not. det > 1e-6_dp*q(1)*q(3)) cycle
            g = depth(a)*[q(3)*normal(1, a) - q(2)*normal(2, a), &
                q(1)*normal(2, a) - q(2)*normal(1, a)]/det
            share(2:s, l) = matmul(g, d(:, 2:s))
        end do
    end subroutine fa_onto

    !> Area [m^2] per node of the surface with the unit vector normal(:, i, j, plane) in (R, Z)
    !> that separates the nodes from the places beyond of the grid. The faces to these places form
    !> stairs, whose area exceeds that of the surface, but whose projection on it does not.
    function fa_cut(m, beyond, normal) result(area)
        type(fa_mesh_t), intent(in) :: m
        logical, intent(in) :: beyond(:, :, :)
        real(dp), intent(in) :: normal(:, :, :, :)
        real(dp) :: area(m%n), h(2), angle
        integer :: i, j, k, a, s
        area = 0; angle = 2*pi/m%stored
        do k = 1, m%stored
            h = [m%grid%r(2, k) - m%grid%r(1, k), m%grid%z(2, k) - m%grid%z(1, k)]
            do j = 1, size(m%id, 2)
                do i = 1, size(m%id, 1)
                    a = m%id(i, j, k)
                    if (a == 0) cycle
                    do s = -1, 1, 2
                        if (i + s >= 1 .and. i + s <= size(m%id, 1)) then
                            if (beyond(i + s, j, k)) area(a) = area(a) + &
                                s*sum(normal(1, [i, i + s], j, k))/2*angle* &
                                (m%x(1, a) + s*h(1)/2)*h(2)
                        end if
                        if (j + s >= 1 .and. j + s <= size(m%id, 2)) then
                            if (beyond(i, j + s, k)) area(a) = area(a) + &
                                s*sum(normal(2, i, [j, j + s], k))/2*angle*m%x(1, a)*h(1)
                        end if
                    end do
                end do
            end do
        end do
    end function fa_cut

    pure function cart(x) result(p)
        real(dp), intent(in) :: x(3)
        real(dp) :: p(3)
        p = [x(1)*cos(x(2)), x(1)*sin(x(2)), x(3)]
    end function cart
end module milca_field_aligned_mesh
