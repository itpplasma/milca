module milca_thin_wall
    ! Eddy currents in thin conductors of any shape and topology
    ! (docs/wall-model.md, W2). The sheet current of a triangulated surface is
    !   K = n x grad psi
    ! with psi linear on each triangle, so K is constant there and flows along the
    ! boundary of the conductor. The unknowns are psi at the inner vertices, one
    ! value for each opening and the net currents round the handles of the
    ! surface. psi is fixed at one point of each separate part.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortfem_laplace_galerkin_3d, only: assemble_laplace_single_layer_p0_block_3d, &
        laplace_single_layer_p0_vertex_gradient_3d, laplace_triangle_potential
    use fortfem_triangle_duffy_quadrature, only: triangle_duffy_quadrature
    use fortnum_lapack_syev, only: fortnum_dsygv
    implicit none
    private
    public :: thin_wall_t, thin_wall_build, thin_wall_inductance, thin_wall_resistance, &
        thin_wall_decay, thin_wall_linkage, thin_wall_field, thin_wall_family, &
        thin_wall_stations, thin_wall_family_gradient

    type :: thin_wall_t
        integer :: unknowns = 0, handles = 0, parts = 0
        real(dp), allocatable :: vertices(:, :), area(:)
        ! Vertices of each triangle, oriented alike within a part
        integer, allocatable :: triangles(:, :)
        ! Unknown of each vertex, zero where psi = 0
        integer, allocatable :: unknown(:)
        ! psi is equal at the vertices with the same group
        integer, allocatable :: group(:)
        ! Part of each triangle
        integer, allocatable :: part(:)
        ! current(:, k, t): K on triangle t for psi = 1 at its vertex k
        real(dp), allocatable :: current(:, :, :)
        ! handle(:, t, j): K on triangle t for unit net current round handle j, the
        ! unknown unknowns - handles + j
        real(dp), allocatable :: handle(:, :, :)
    end type thin_wall_t

    !> Wall that repeats in each period, for one mode family: the first base triangles are those
    !> of one period, and triangle t carries the current sum_k factor(k, t) sheet(:, k, t) of the
    !> unknown column(k, t), none for column 0.
    type :: wall_family_t
        type(thin_wall_t) :: wall
        integer :: base = 0, unknowns = 0
        integer, allocatable :: column(:, :)
        complex(dp), allocatable :: factor(:, :)
        real(dp), allocatable :: sheet(:, :, :)
    end type wall_family_t
    real(dp), parameter :: twopi = 2*acos(-1.0_dp)
    !> Order of the triangle rules between the parts of a wall and for fields from outside
    integer, parameter :: order = 2, station_order = 4
contains
    subroutine thin_wall_build(vertices, triangles, wall, status)
        ! status 1: not a surface (an edge with more than two triangles, a
        ! triangle without area or a one-sided surface).
        real(dp), intent(in) :: vertices(:, :)
        integer, intent(in) :: triangles(:, :)
        type(thin_wall_t), intent(out) :: wall
        integer, intent(out) :: status
        integer, allocatable :: edge(:, :), sides(:, :), of(:, :), group(:), label(:), &
            parent(:), order(:), queue(:), first(:), next(:)
        logical, allocatable :: tree(:), cotree(:), rim(:), seen(:)
        real(dp), allocatable :: jump(:)
        integer :: nv, nt, ne, t, k, e, head, tail, j, a, b, g, other, count
        status = 1
        nv = size(vertices, 2); nt = size(triangles, 2)
        if (size(vertices, 1) /= 3 .or. size(triangles, 1) /= 3 .or. nt < 1) return
        if (any(triangles < 1) .or. any(triangles > nv)) return
        wall%vertices = vertices; wall%triangles = triangles
        call find_edges(triangles, nv, edge, sides, of, status)
        if (status /= 0) return
        status = 1
        ne = size(edge, 2)
        rim = sides(2, :) == 0

        ! Orient the triangles of each part alike and find a dual tree later on the
        ! same graph. orientation is stored in the order of the vertices.
        allocate (wall%part(nt), source=0)
        allocate (queue(max(nt, nv)))
        do t = 1, nt
            if (wall%part(t) > 0) cycle
            wall%parts = wall%parts + 1
            wall%part(t) = wall%parts
            head = 1; tail = 1; queue(1) = t
            do while (head <= tail)
                a = queue(head); head = head + 1
                do k = 1, 3
                    e = of(k, a)
                    if (rim(e)) cycle
                    other = sum(sides(:, e)) - a
                    if (wall%part(other) == 0) then
                        if (direction(a, e) == direction(other, e)) &
                            wall%triangles(2:3, other) = wall%triangles([3, 2], other)
                        wall%part(other) = wall%parts
                        tail = tail + 1; queue(tail) = other
                    else if (direction(a, e) == direction(other, e)) then
                        return
                    end if
                end do
            end do
        end do

        ! psi has one value on each connected rim: shrink every opening to a point.
        group = [(k, k=1, nv)]
        do e = 1, ne
            if (rim(e)) call merge_groups(edge(1, e), edge(2, e))
        end do
        do k = 1, nv
            group(k) = root(k)
        end do

        ! Tree through the points of each part. Its root has psi = 0.
        allocate (tree(ne), cotree(ne), source=.false.)
        allocate (seen(nv), source=.false.)
        allocate (label(nv), source=0)
        call edges_of_groups(first, next)
        count = 0
        do t = 1, nt
            g = group(wall%triangles(1, t))
            if (seen(g)) cycle
            seen(g) = .true.
            head = 1; tail = 1; queue(1) = g
            do while (head <= tail)
                g = queue(head); head = head + 1
                j = first(g)
                do while (j /= 0)
                    e = (j + 1)/2
                    if (.not. rim(e)) then
                        a = group(edge(1, e)); b = group(edge(2, e))
                        other = a + b - g
                        if (.not. seen(other)) then
                            seen(other) = .true.; tree(e) = .true.
                            count = count + 1; label(other) = count
                            tail = tail + 1; queue(tail) = other
                        end if
                    end if
                    j = next(j)
                end do
            end do
        end do
        wall%unknown = [(label(group(k)), k=1, nv)]
        wall%group = group

        ! Tree through the triangles across the other edges. An edge in neither
        ! tree closes a loop round a handle.
        allocate (parent(nt), source=0)
        allocate (order(nt))
        deallocate (seen)
        allocate (seen(nt), source=.false.)
        tail = 0; head = 1
        do t = 1, nt
            if (seen(t)) cycle
            seen(t) = .true.; tail = tail + 1; order(tail) = t
            do while (head <= tail)
                a = order(head); head = head + 1
                do k = 1, 3
                    e = of(k, a)
                    if (rim(e) .or. tree(e)) cycle
                    other = sum(sides(:, e)) - a
                    if (seen(other)) cycle
                    seen(other) = .true.; cotree(e) = .true.; parent(other) = e
                    tail = tail + 1; order(tail) = other
                end do
            end do
        end do

        allocate (wall%area(nt), wall%current(3, 3, nt))
        do t = 1, nt
            call unit_currents(wall%vertices(:, wall%triangles(:, t)), wall%area(t), &
                wall%current(:, :, t))
            if (.not. wall%area(t) > 0) return
        end do
        wall%handles = count_handles()
        allocate (wall%handle(3, nt, wall%handles))
        j = 0
        do e = 1, ne
            if (rim(e) .or. tree(e) .or. cotree(e)) cycle
            j = j + 1
            ! Steps of psi along the edges: one on e, zero on the tree and the rims,
            ! and on the others so that they add up to zero round each triangle.
            if (allocated(jump)) deallocate (jump)
            allocate (jump(ne), source=0.0_dp)
            jump(e) = 1
            do k = nt, 1, -1
                t = order(k)
                if (parent(t) == 0) cycle
                jump(parent(t)) = -direction(t, parent(t))*around(t)
            end do
            do t = 1, nt
                wall%handle(:, t, j) = wall%current(:, 2, t)*step(t, 1) &
                    - wall%current(:, 3, t)*step(t, 3)
            end do
        end do
        wall%unknowns = count + wall%handles
        status = 0
    contains
        integer function direction(t, e)
            ! 1 if triangle t runs along edge e from its first to its second vertex
            integer, intent(in) :: t, e
            integer :: l
            direction = -1
            do l = 1, 3
                if (wall%triangles(l, t) == edge(1, e) .and. &
                    wall%triangles(modulo(l, 3) + 1, t) == edge(2, e)) direction = 1
            end do
        end function direction

        real(dp) function step(t, l)
            ! Step of psi from vertex l of triangle t to the next one
            integer, intent(in) :: t, l
            integer :: i, from, to
            from = wall%triangles(l, t); to = wall%triangles(modulo(l, 3) + 1, t)
            step = 0
            do i = 1, 3
                if (all(edge(:, of(i, t)) == [min(from, to), max(from, to)])) &
                    step = merge(jump(of(i, t)), -jump(of(i, t)), from < to)
            end do
        end function step

        real(dp) function around(t)
            integer, intent(in) :: t
            around = step(t, 1) + step(t, 2) + step(t, 3)
        end function around

        integer function count_handles()
            integer :: i
            count_handles = 0
            do i = 1, ne
                if (.not. (rim(i) .or. tree(i) .or. cotree(i))) count_handles = count_handles + 1
            end do
        end function count_handles

        integer function root(k)
            integer, intent(in) :: k
            root = k
            do while (group(root) /= root)
                root = group(root)
            end do
        end function root

        subroutine merge_groups(a, b)
            integer, intent(in) :: a, b
            integer :: ra, rb
            ra = root(a); rb = root(b)
            group(max(ra, rb)) = min(ra, rb)
        end subroutine merge_groups

        subroutine edges_of_groups(first, next)
            ! Linked lists of the edge ends 2 e - 1, 2 e at each group
            integer, allocatable, intent(out) :: first(:), next(:)
            integer :: i, l
            allocate (first(nv), next(2*ne), source=0)
            do i = 1, ne
                do l = 1, 2
                    next(2*i - 2 + l) = first(group(edge(l, i)))
                    first(group(edge(l, i))) = 2*i - 2 + l
                end do
            end do
        end subroutine edges_of_groups
    end subroutine thin_wall_build

    subroutine find_edges(triangles, nv, edge, sides, of, status)
        ! edge(:, e) sorted vertices, sides(:, e) its one or two triangles, of(k, t)
        ! edges of a triangle
        integer, intent(in) :: triangles(:, :), nv
        integer, allocatable, intent(out) :: edge(:, :), sides(:, :), of(:, :)
        integer, intent(out) :: status
        integer, allocatable :: first(:), next(:)
        integer :: nt, ne, t, k, a, b, e
        nt = size(triangles, 2)
        allocate (edge(2, 3*nt), sides(2, 3*nt), of(3, nt), first(nv), next(3*nt), source=0)
        ne = 0
        status = 1
        do t = 1, nt
            do k = 1, 3
                a = triangles(k, t); b = triangles(modulo(k, 3) + 1, t)
                if (a == b) return
                if (a > b) then
                    e = a; a = b; b = e
                end if
                e = first(a)
                do while (e /= 0)
                    if (edge(2, e) == b) exit
                    e = next(e)
                end do
                if (e == 0) then
                    ne = ne + 1; e = ne
                    edge(:, e) = [a, b]; sides(1, e) = t
                    next(e) = first(a); first(a) = e
                else
                    if (sides(2, e) /= 0) return
                    sides(2, e) = t
                end if
                of(k, t) = e
            end do
        end do
        edge = edge(:, :ne); sides = sides(:, :ne)
        status = 0
    end subroutine find_edges

    pure subroutine unit_currents(x, area, current)
        real(dp), intent(in) :: x(3, 3)
        real(dp), intent(out) :: area, current(3, 3)
        integer :: k
        area = norm2(cross(x(:, 2) - x(:, 1), x(:, 3) - x(:, 1)))/2
        current = 0
        if (.not. area > 0) return
        do k = 1, 3
            current(:, k) = (x(:, modulo(k, 3) + 1) - x(:, modulo(k + 1, 3) + 1))/(2*area)
        end do
    end subroutine unit_currents

    subroutine thin_wall_inductance(wall, mu, matrix, status)
        ! matrix(i, j) = mu int int K_i.K_j/(4 pi r), the flux of current j through
        ! the unknown i
        type(thin_wall_t), intent(in) :: wall
        real(dp), intent(in) :: mu
        real(dp), allocatable, intent(out) :: matrix(:, :)
        integer, intent(out) :: status
        real(dp), allocatable :: pairs(:, :), potential(:, :), part(:, :)
        integer :: c, nt
        nt = size(wall%area)
        call assemble_laplace_single_layer_p0_block_3d(wall%vertices, wall%triangles, &
            wall%triangles, 2, pairs, status)
        if (status /= 0) return
        allocate (matrix(wall%unknowns, wall%unknowns), source=0.0_dp)
        do c = 1, 3
            call gather(wall, c, pairs, potential)
            call gather(wall, c, transpose(potential), part)
            matrix = matrix + mu*part
        end do
        matrix = (matrix + transpose(matrix))/2
    end subroutine thin_wall_inductance

    subroutine gather(wall, c, values, sums)
        ! sums(:, j) = sum over the triangles t of values(:, t) K_j(c, t)
        type(thin_wall_t), intent(in) :: wall
        integer, intent(in) :: c
        real(dp), intent(in) :: values(:, :)
        real(dp), allocatable, intent(out) :: sums(:, :)
        integer :: t, k, j
        allocate (sums(size(values, 1), wall%unknowns), source=0.0_dp)
        do t = 1, size(wall%area)
            do k = 1, 3
                j = wall%unknown(wall%triangles(k, t))
                if (j > 0) sums(:, j) = sums(:, j) + values(:, t)*wall%current(c, k, t)
            end do
            do j = 1, wall%handles
                k = wall%unknowns - wall%handles + j
                sums(:, k) = sums(:, k) + values(:, t)*wall%handle(c, t, j)
            end do
        end do
    end subroutine gather

    subroutine thin_wall_resistance(wall, resistance, matrix)
        ! matrix(i, j) = int resistance K_i.K_j, with the resistivity over the
        ! thickness of each triangle
        type(thin_wall_t), intent(in) :: wall
        real(dp), intent(in) :: resistance(:)
        real(dp), allocatable, intent(out) :: matrix(:, :)
        real(dp) :: local(3, 3 + wall%handles)
        integer :: id(3 + wall%handles), t, i, j
        allocate (matrix(wall%unknowns, wall%unknowns), source=0.0_dp)
        id(4:) = [(wall%unknowns - wall%handles + j, j=1, wall%handles)]
        do t = 1, size(wall%area)
            id(:3) = wall%unknown(wall%triangles(:, t))
            local(:, :3) = wall%current(:, :, t)
            local(:, 4:) = wall%handle(:, t, :)
            do j = 1, size(id)
                do i = 1, size(id)
                    if (id(i) == 0 .or. id(j) == 0) cycle
                    matrix(id(i), id(j)) = matrix(id(i), id(j)) + resistance(t) &
                        *wall%area(t)*dot_product(local(:, i), local(:, j))
                end do
            end do
        end do
    end subroutine thin_wall_resistance

    subroutine thin_wall_decay(inductance, resistance, time, current, status)
        ! Decay times of the free currents, longest first, with current(:, j) of unit
        ! dissipation
        real(dp), intent(in) :: inductance(:, :), resistance(:, :)
        real(dp), allocatable, intent(out) :: time(:), current(:, :)
        integer, intent(out) :: status
        real(dp), allocatable :: copy(:, :), work(:)
        integer :: n
        n = size(inductance, 1)
        current = -inductance; copy = resistance
        allocate (time(n), work(34*n))
        call fortnum_dsygv(1, 'V', 'U', n, current, n, copy, n, time, work, size(work), status)
        time = -time
    end subroutine thin_wall_decay

    subroutine thin_wall_linkage(wall, mu, path, flux)
        ! Flux of the unit currents through the closed polygon path(3, :), equal to the
        ! flux of a unit current in this polygon through the unknowns
        type(thin_wall_t), intent(in) :: wall
        real(dp), intent(in) :: mu, path(:, :)
        real(dp), allocatable, intent(out) :: flux(:)
        ! Gauss-Legendre points on [0, 1]
        real(dp), parameter :: s(3) = 0.5_dp + sqrt(0.15_dp)*[-1, 0, 1], &
            w(3) = [5, 8, 5]/18.0_dp
        real(dp), allocatable :: potential(:, :), sums(:, :)
        real(dp) :: x(3), along(3), value
        integer :: t, i, k, c, n
        n = size(path, 2)
        allocate (potential(3, size(wall%area)), source=0.0_dp)
        !$omp parallel do private(i, k, x, along, value)
        do t = 1, size(wall%area)
            do i = 1, n
                along = path(:, modulo(i, n) + 1) - path(:, i)
                do k = 1, 3
                    x = path(:, i) + s(k)*along
                    call laplace_triangle_potential(x, &
                        wall%vertices(:, wall%triangles(:, t)), value)
                    potential(:, t) = potential(:, t) + mu*w(k)*value*along
                end do
            end do
        end do
        allocate (flux(wall%unknowns), source=0.0_dp)
        do c = 1, 3
            call gather(wall, c, potential(c:c, :), sums)
            flux = flux + sums(1, :)
        end do
    end subroutine thin_wall_linkage

    subroutine thin_wall_field(wall, mu, points, field)
        ! field(c, p, j): magnetic field of the unit current j at points(:, p)
        type(thin_wall_t), intent(in) :: wall
        real(dp), intent(in) :: mu, points(:, :)
        real(dp), allocatable, intent(out) :: field(:, :, :)
        real(dp), allocatable :: gradient(:, :, :), sums(:, :)
        real(dp) :: value
        integer :: t, p, c, d
        allocate (gradient(size(points, 2), size(wall%area), 3))
        !$omp parallel do private(p, value)
        do t = 1, size(wall%area)
            do p = 1, size(points, 2)
                call laplace_triangle_potential(points(:, p), &
                    wall%vertices(:, wall%triangles(:, t)), value, gradient(p, t, :))
            end do
        end do
        allocate (field(3, size(points, 2), wall%unknowns), source=0.0_dp)
        ! B = curl int mu K/(4 pi r) = grad(potential) x mu K
        do c = 1, 3
            d = modulo(c, 3) + 1
            call gather(wall, 6 - c - d, gradient(:, :, d), sums)
            field(c, :, :) = field(c, :, :) + mu*sums
            call gather(wall, d, gradient(:, :, 6 - c - d), sums)
            field(c, :, :) = field(c, :, :) - mu*sums
        end do
    end subroutine thin_wall_field

    subroutine thin_wall_family(points, nt, np, nfp, n0, kept, mu, resistance, targets, &
            inductance, dissipation, field, status, stations, potential, vector)
        ! Currents of a toroidal wall whose shape and openings repeat in each of its
        ! nfp periods, for the family psi(phi + 2 pi/nfp) = psi(phi) exp(2 pi i n0/nfp).
        ! points(3, nt*np): one period on a grid of poloidal times toroidal angle.
        ! kept(nt, np): cells with metal, cell (i, j) between the points (i, j) and
        ! (i + 1, j + 1). resistance is the resistivity over the thickness.
        ! inductance and dissipation are per period. field(:, j, p) is the field of
        ! the unit current j at targets(:, p) in the first period and potential(:, j, p)
        ! its vector potential at stations(:, p), vector(:, j, p) that at targets(:, p).
        ! The last unknowns of the family n0 = 0 mod nfp are the net currents of a wall
        ! that closes round the torus.
        real(dp), intent(in) :: points(:, :), mu, resistance, targets(:, :)
        integer, intent(in) :: nt, np, nfp, n0
        logical, intent(in) :: kept(:, :)
        complex(dp), allocatable, intent(out) :: inductance(:, :), dissipation(:, :), &
            field(:, :, :)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: stations(:, :)
        complex(dp), allocatable, intent(out), optional :: potential(:, :, :), vector(:, :, :)
        type(wall_family_t) :: family
        real(dp), allocatable :: pairs(:, :)
        complex(dp), allocatable :: average(:, :)
        real(dp) :: gradient(3), value
        integer :: i, j, k, l, t, c, q
        call family_build(points, nt, np, nfp, n0, kept, family, status)
        if (status /= 0) return
        associate (wall => family%wall, base => family%base, unknowns => family%unknowns, &
                column => family%column, factor => family%factor, sheet => family%sheet)
        allocate (inductance(unknowns, unknowns), dissipation(unknowns, unknowns), &
            source=(0.0_dp, 0.0_dp))
        do t = 1, base
            do k = 1, size(column, 1)
                do l = 1, size(column, 1)
                    i = column(k, t); j = column(l, t)
                    if (i == 0 .or. j == 0) cycle
                    dissipation(i, j) = dissipation(i, j) + conjg(factor(k, t))*factor(l, t) &
                        *resistance*wall%area(t) &
                        *dot_product(sheet(:, k, t), sheet(:, l, t))
                end do
            end do
        end do
        call assemble_laplace_single_layer_p0_block_3d(wall%vertices, &
            wall%triangles(:, :base), wall%triangles, order, pairs, status)
        if (status /= 0) return
        do c = 1, 3
            if (allocated(average)) deallocate (average)
            allocate (average(base, unknowns), source=(0.0_dp, 0.0_dp))
            do t = 1, size(wall%area)
                do k = 1, size(column, 1)
                    j = column(k, t)
                    if (j > 0) average(:, j) = average(:, j) &
                        + pairs(:, t)*(mu*factor(k, t)*sheet(c, k, t))
                end do
            end do
            do t = 1, base
                do k = 1, size(column, 1)
                    i = column(k, t)
                    if (i > 0) inductance(i, :) = inductance(i, :) &
                        + conjg(factor(k, t))*sheet(c, k, t)*average(t, :)
                end do
            end do
        end do
        inductance = (inductance + conjg(transpose(inductance)))/2
        allocate (field(3, unknowns, size(targets, 2)), source=(0.0_dp, 0.0_dp))
        if (present(vector)) allocate (vector(3, unknowns, size(targets, 2)), &
            source=(0.0_dp, 0.0_dp))
        !$omp parallel do private(t, k, j, value, gradient)
        do q = 1, size(targets, 2)
            do t = 1, size(wall%area)
                call laplace_triangle_potential(targets(:, q), &
                    wall%vertices(:, wall%triangles(:, t)), value, gradient)
                do k = 1, size(column, 1)
                    j = column(k, t)
                    if (j == 0) cycle
                    field(:, j, q) = field(:, j, q) &
                        + mu*factor(k, t)*cross(gradient, sheet(:, k, t))
                    if (present(vector)) vector(:, j, q) = vector(:, j, q) &
                        + mu*factor(k, t)*value*sheet(:, k, t)
                end do
            end do
        end do
        if (.not. (present(stations) .and. present(potential))) return
        allocate (potential(3, unknowns, size(stations, 2)), source=(0.0_dp, 0.0_dp))
        !$omp parallel do private(t, k, j, value)
        do q = 1, size(stations, 2)
            do t = 1, size(wall%area)
                call laplace_triangle_potential(stations(:, q), &
                    wall%vertices(:, wall%triangles(:, t)), value)
                do k = 1, size(column, 1)
                    j = column(k, t)
                    if (j > 0) potential(:, j, q) = potential(:, j, q) &
                        + mu*factor(k, t)*value*sheet(:, k, t)
                end do
            end do
        end do
        end associate
    end subroutine thin_wall_family

    subroutine family_build(points, nt, np, nfp, n0, kept, family, status)
        ! Arguments as in thin_wall_family
        real(dp), intent(in) :: points(:, :)
        integer, intent(in) :: nt, np, nfp, n0
        logical, intent(in) :: kept(:, :)
        type(wall_family_t), intent(out) :: family
        integer, intent(out) :: status
        integer, allocatable :: triangles(:, :)
        real(dp), allocatable :: x(:, :)
        integer :: p, i, j, k, t, q
        status = 1
        if (any(shape(kept) /= [nt, np]) .or. size(points, 2) /= nt*np) return
        family%base = 2*count(kept)
        if (family%base == 0) return
        allocate (x(3, nt*np*nfp), triangles(3, family%base*nfp))
        t = 0
        do p = 0, nfp - 1
            do k = 1, nt*np
                x(:, k + p*nt*np) = turned(points(:, k), twopi*p/nfp)
            end do
            do j = 1, np
                do i = 1, nt
                    if (.not. kept(i, j)) cycle
                    triangles(:, t + 1) = [node(i, j), node(i + 1, j), node(i + 1, j + 1)]
                    triangles(:, t + 2) = [node(i, j), node(i + 1, j + 1), node(i, j + 1)]
                    t = t + 2
                end do
            end do
        end do
        call thin_wall_build(x, triangles, family%wall, status)
        if (status /= 0) return
        associate (wall => family%wall, base => family%base, unknowns => family%unknowns)
            call family_unknowns(wall, base, unknowns, family%column, family%factor, family%sheet)
        end associate
    contains
        integer function node(i, j)
            integer, intent(in) :: i, j
            node = modulo(i - 1, nt) + 1 + modulo(j - 1 + p*np, np*nfp)*nt
        end function node

        subroutine family_unknowns(wall, base, unknowns, column, factor, sheet)
            ! column(k, t) and factor(k, t): psi at vertex k of triangle t is factor
            ! times the unknown column, zero for column 0.
            type(thin_wall_t), intent(in) :: wall
            integer, intent(in) :: base
            integer, intent(out) :: unknowns
            integer, allocatable, intent(out) :: column(:, :)
            complex(dp), allocatable, intent(out) :: factor(:, :)
            real(dp), allocatable, intent(out) :: sheet(:, :, :)
            integer :: v, g, h, turns(nt*np*nfp), first(nt*np*nfp), id(nt*np*nfp)
            logical :: used(nt*np*nfp), done(wall%parts), constant
            complex(dp) :: phase(0:nfp - 1)
            real(dp) :: mean(3)
            phase = [(exp(cmplx(0, twopi*modulo(n0*q, nfp)/nfp, dp)), q=0, nfp - 1)]
            used = .false.
            do t = 1, size(triangles, 2)
                used(wall%group(triangles(:, t))) = .true.
            end do
            ! A group follows from its copy with the smallest index. A group that a
            ! turn maps to itself, such as a rim all round the torus, has psi = 0.
            id = 0
            do v = 1, size(id)
                first(v) = v; turns(v) = 0
                if (.not. used(v)) cycle
                do q = 1, nfp - 1
                    g = wall%group(modulo(v - 1 - q*nt*np, size(id)) + 1)
                    if (g < first(v)) then
                        first(v) = g; turns(v) = q
                    end if
                    if (g == v .and. modulo(n0*q, nfp) /= 0) id(v) = -1
                end do
                if (first(v) == v .and. id(v) == 0) id(v) = 1
            end do
            ! psi may be constant on a part that no turn with another phase maps to
            ! itself. Fix it there.
            done = .false.
            do t = 1, base
                g = wall%part(t)
                if (done(g)) cycle
                constant = .true.
                do q = 0, nfp - 1
                    h = wall%part(modulo(t - 1 + q*base, size(wall%part)) + 1)
                    done(h) = .true.
                    if (h == g .and. modulo(n0*q, nfp) /= 0) constant = .false.
                end do
                if (constant) id(first(wall%group(triangles(1, t)))) = -1
            end do
            unknowns = 0
            do v = 1, size(id)
                if (id(v) == 1) then
                    unknowns = unknowns + 1; id(v) = unknowns
                else
                    id(v) = 0
                end if
            end do
            ! The mean over all turns of a net current belongs to the family n0 = 0.
            h = 0
            if (modulo(n0, nfp) == 0) h = wall%handles
            allocate (column(3 + h, size(triangles, 2)), factor(3 + h, size(triangles, 2)), &
                sheet(3, 3 + h, size(triangles, 2)))
            sheet(:, :3, :) = wall%current
            do k = 1, h
                do t = 1, base
                    mean = 0
                    do q = 0, nfp - 1
                        mean = mean + turned(wall%handle(:, t + q*base, k), -twopi*q/nfp)/nfp
                    end do
                    do q = 0, nfp - 1
                        sheet(:, 3 + k, t + q*base) = turned(mean, twopi*q/nfp)
                    end do
                end do
                column(3 + k, :) = unknowns + k; factor(3 + k, :) = 1
            end do
            unknowns = unknowns + h
            do t = 1, size(triangles, 2)
                do k = 1, 3
                    g = wall%group(wall%triangles(k, t))
                    column(k, t) = id(first(g)); factor(k, t) = phase(turns(g))
                end do
            end do
        end subroutine family_unknowns
    end subroutine family_build

    function thin_wall_stations(points, nt, np, nfp, kept) result(x)
        ! Points on the triangles of one period for thin_wall_family_gradient
        real(dp), intent(in) :: points(:, :)
        integer, intent(in) :: nt, np, nfp
        logical, intent(in) :: kept(:, :)
        real(dp), allocatable :: x(:, :), xi(:), eta(:), weights(:)
        type(wall_family_t) :: family
        integer :: t, q, status
        allocate (x(3, 0))
        call family_build(points, nt, np, nfp, 0, kept, family, status)
        if (status /= 0) return
        call triangle_duffy_quadrature(station_order, xi, eta, weights, status)
        if (status /= 0) return
        deallocate (x)
        allocate (x(3, size(xi)*family%base))
        do t = 1, family%base
            associate (v => family%wall%vertices(:, family%wall%triangles(:, t)))
                do q = 1, size(xi)
                    x(:, q + size(xi)*(t - 1)) = matmul(v, [1 - xi(q) - eta(q), xi(q), eta(q)])
                end do
            end associate
        end do
    end function thin_wall_stations

    subroutine thin_wall_family_gradient(points, nt, np, nfp, n0, kept, mu, resistance, rate, &
            left, right, field_left, field_right, gradient, status)
        ! Derivative of the energy per period, stationary in all currents and fields, in points,
        ! which move alike in each period. left, right: currents y and x of thin_wall_family,
        ! field_left, field_right: fields of all other sources with them at thin_wall_stations.
        ! With psi fixed at the vertices the change is that of
        !   -Re int int mu K_y^*.K_x/(4 pi r) - Re int resistance K_y^*.K_x/rate
        ! and of the flux from outside, int d.(K x B) for a displacement d.
        real(dp), intent(in) :: points(:, :), mu, resistance
        integer, intent(in) :: nt, np, nfp, n0
        logical, intent(in) :: kept(:, :)
        complex(dp), intent(in) :: rate, left(:), right(:), field_left(:, :), field_right(:, :)
        real(dp), allocatable, intent(out) :: gradient(:, :)
        integer, intent(out) :: status
        type(wall_family_t) :: family
        real(dp), allocatable :: pairs(:, :), factors(:, :), at(:, :), shrink(:), &
            xi(:), eta(:), weights(:)
        complex(dp), allocatable :: ky(:, :), kx(:, :), ay(:, :), ax(:, :)
        real(dp) :: force(3), share(3)
        integer :: t, k, q, c, base
        call family_build(points, nt, np, nfp, n0, kept, family, status)
        if (status /= 0) return
        base = family%base
        associate (wall => family%wall)
            allocate (ky(3, size(wall%area)), kx(3, size(wall%area)), source=(0.0_dp, 0.0_dp))
            do t = 1, size(wall%area)
                do k = 1, size(family%column, 1)
                    c = family%column(k, t)
                    if (c == 0) cycle
                    ky(:, t) = ky(:, t) + family%factor(k, t)*left(c)*family%sheet(:, k, t)
                    kx(:, t) = kx(:, t) + family%factor(k, t)*right(c)*family%sheet(:, k, t)
                end do
            end do
            call assemble_laplace_single_layer_p0_block_3d(wall%vertices, &
                wall%triangles(:, :base), wall%triangles, order, pairs, status)
            if (status /= 0) return
            factors = -mu*real(matmul(conjg(transpose(ky(:, :base))), kx), dp)
            call laplace_single_layer_p0_vertex_gradient_3d(wall%vertices, &
                wall%triangles(:, :base), wall%triangles, order, factors, at, status)
            if (status /= 0) return
            ! K = k/area with k linear in the vertices. shrink: derivative in log(1/area)
            allocate (shrink(size(wall%area)), source=0.0_dp)
            shrink(:base) = sum(factors*pairs, 2)
            shrink = shrink + sum(factors*pairs, 1)
            ! Derivatives in k_y^* of the first and in k_x of the second triangle
            allocate (ax(3, size(wall%area)), ay(3, size(wall%area)), source=(0.0_dp, 0.0_dp))
            ax(:, :base) = -mu*matmul(kx, transpose(pairs))
            ay = -mu*matmul(ky(:, :base), pairs)
            do t = 1, merge(base, 0, resistance > 0)
                associate (weight => resistance*wall%area(t)/rate)
                    shrink(t) = shrink(t) - real(weight*dot_product(ky(:, t), kx(:, t)), dp)
                    ax(:, t) = ax(:, t) - weight*kx(:, t)
                    ay(:, t) = ay(:, t) - conjg(weight)*ky(:, t)
                end associate
            end do
            do t = 1, size(wall%area)
                call move_current(ky(:, t), ax(:, t))
                call move_current(kx(:, t), ay(:, t))
            end do
            call triangle_duffy_quadrature(station_order, xi, eta, weights, status)
            if (status /= 0) return
            if (any([size(field_left, 2), size(field_right, 2)] /= size(xi)*base)) then
                status = 1; return
            end if
            do t = 1, base
                do q = 1, size(xi)
                    k = q + size(xi)*(t - 1)
                    force = -2*wall%area(t)*weights(q)*( &
                        across(ky(:, t), field_right(:, k)) + across(kx(:, t), field_left(:, k)))
                    share = [1 - xi(q) - eta(q), xi(q), eta(q)]
                    do c = 1, 3
                        at(:, wall%triangles(c, t)) = at(:, wall%triangles(c, t)) + share(c)*force
                    end do
                end do
            end do
            allocate (gradient(3, nt*np), source=0.0_dp)
            do k = 1, size(at, 2)
                c = modulo(k - 1, nt*np) + 1
                gradient(:, c) = gradient(:, c) + turned(at(:, k), -twopi*((k - 1)/(nt*np))/nfp)
            end do
        end associate
    contains
        subroutine move_current(current, slope)
            ! current = sum_k psi_k (x_(k+1) - x_(k+2))/(2 area) with psi_1 = 0 on triangle t and
            ! Re slope^*.d(area current)/area, with the area in shrink once for each of both
            complex(dp), intent(in) :: current(3), slope(3)
            complex(dp) :: psi(3)
            real(dp) :: e2(3), e3(3), normal(3), pull(3)
            integer :: l
            associate (v => family%wall%triangles(:, t), area => family%wall%area(t))
                e2 = family%wall%vertices(:, v(2)) - family%wall%vertices(:, v(1))
                e3 = family%wall%vertices(:, v(3)) - family%wall%vertices(:, v(1))
                normal = cross(e2, e3)/(2*area)
                ! 2 area current = psi_2 e3 - psi_3 e2
                psi = [cmplx(0, 0, dp), sum(current*cross(normal, e2)), sum(current*cross(normal, e3))]
                do l = 1, 3
                    pull = real(conjg(psi(modulo(l + 1, 3) + 1) - psi(modulo(l, 3) + 1))*slope, dp) &
                        /(2*area)
                    at(:, v(l)) = at(:, v(l)) + pull
                    pull = cross(normal, family%wall%vertices(:, v(modulo(l + 1, 3) + 1)) &
                        - family%wall%vertices(:, v(modulo(l, 3) + 1)))/(2*area)
                    at(:, v(l)) = at(:, v(l)) - 0.5_dp*shrink(t)*pull
                end do
            end associate
        end subroutine move_current

        pure function across(k, b) result(f)
            ! Re(k^* x b)
            complex(dp), intent(in) :: k(3), b(3)
            real(dp) :: f(3)
            f = cross(real(k, dp), real(b, dp)) + cross(aimag(k), aimag(b))
        end function across
    end subroutine thin_wall_family_gradient

    pure function turned(x, angle) result(y)
        real(dp), intent(in) :: x(3), angle
        real(dp) :: y(3)
        y = [x(1)*cos(angle) - x(2)*sin(angle), x(1)*sin(angle) + x(2)*cos(angle), x(3)]
    end function turned

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function cross
end module milca_thin_wall
