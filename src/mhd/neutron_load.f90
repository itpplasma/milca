module milca_neutron_load
    !! Load of the first wall by uncollided neutrons (docs/neutron-load.md). The source is constant
    !! on nested surfaces, the wall is a triangulated surface that may block the line of sight.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_legendre
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t, flux_jacobian
    use milca_edge_targets, only: edge_mesh_t, mesh_add_triangles, mesh_finalize, mesh_segment_hit
    use milca_edge_obj_mesh, only: mesh_add_obj
    use milca_neutron_load_leaves, only: neutron_kernel, neutron_kernel_jvp, neutron_shadow, &
        neutron_shadow_jvp, neutron_cell, neutron_cell_jvp, neutron_cell_area, &
        neutron_cell_area_jvp
    implicit none
    private
    public :: neutron_source_t, neutron_wall_t, neutron_load_t
    public :: neutron_source, neutron_wall_offset, neutron_wall_grid, &
        neutron_wall_obj, neutron_load, neutron_mean

    real(dp), parameter :: pi = acos(-1.0_dp)
    !> Share of the way to the source at which a line of sight starts, off its own cell
    real(dp), parameter :: off = 1.0e-7_dp

    !> Points of the source: poloidal, once around the torus, radial
    type :: neutron_source_t
        integer :: periods = 1 !! The points repeat under a rotation by 2 pi/periods
        logical :: mirrored = .false. !! and under (x, y, z) -> (x, -y, -z)
        real(dp), allocatable :: rho(:), weight(:) !! radial nodes, weights of the integral in rho
        real(dp), allocatable :: x(:, :, :, :) !! (3, theta, zeta, rho) [m]
        real(dp), allocatable :: volume(:, :, :) !! volume per unit of rho [m^3]
    end type neutron_source_t

    type :: neutron_wall_t
        type(edge_mesh_t) :: mesh !! the whole wall, blocks the line of sight
        !> Cells on which the load is evaluated, each stands for copies equal ones: centre, area
        !> vector away from the plasma and their derivatives in the displacement of the wall
        integer :: copies = 1
        real(dp), allocatable :: centre(:, :), area(:, :), dcentre(:, :), darea(:, :)
        real(dp), allocatable :: shift(:, :, :) !! displacement of the corners, as mesh%v
        logical :: two_sided = .false. !! orientation of the triangles unknown
    end type neutron_wall_t

    type :: neutron_load_t
        !> Load of cell p per emission density at node k, times the weight of the node [m], and its
        !> derivative in the displacement of the wall
        real(dp), allocatable :: matrix(:, :), dmatrix(:, :)
        real(dp), allocatable :: area(:), darea(:) !! of the cells [m^2]
        integer :: copies = 1
    end type neutron_load_t
contains
    subroutine neutron_source(eq, periods, nrho, ntheta, nzeta, source)
        !! Gauss nodes in rho, equidistant ones in theta and in zeta, nzeta per period. Axisymmetric
        !! surfaces are a torus of many periods with one plane each.
        class(flux_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: periods, nrho, ntheta, nzeta
        type(neutron_source_t), intent(out) :: source
        type(flux_point_t) :: p
        integer :: i, j, k, m
        source%periods = periods
        allocate (source%rho(nrho), source%weight(nrho), source%x(3, ntheta, nzeta*periods, nrho), &
            source%volume(ntheta, nzeta*periods, nrho))
        call gauss_legendre(nrho, source%rho, source%weight)
        source%rho = (1 + source%rho)/2; source%weight = source%weight/2
        !$omp parallel do collapse(3) default(none) private(p, m) &
        !$omp shared(eq, source, periods, nrho, ntheta, nzeta)
        do k = 1, nrho
            do j = 1, nzeta
                do i = 1, ntheta
                    call eq%evaluate(source%rho(k), 2*pi*(i - 1)/ntheta, &
                        2*pi*(j - 1)/(nzeta*periods), p)
                    do m = 0, periods - 1
                        source%x(:, i, j + m*nzeta, k) = turned(p%x, 2*pi*m/periods)
                        source%volume(i, j + m*nzeta, k) = abs(flux_jacobian(p))*(2*pi)**2 &
                            /(ntheta*nzeta*periods)
                    end do
                end do
            end do
        end do
        !$omp end parallel do
        source%mirrored = .true.
        do k = 1, nrho
            source%mirrored = source%mirrored .and. mirrored(source%x(:, :, :nzeta, k), periods)
        end do
    end subroutine neutron_source

    subroutine neutron_wall_offset(eq, periods, distance, ntheta, nzeta, points, shift)
        !! Corners of the wall at the distance [m] along the normal of the plasma edge, on one
        !! period, and their derivative in the distance
        class(flux_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: periods, ntheta, nzeta
        real(dp), intent(in) :: distance
        real(dp), allocatable, intent(out) :: points(:, :, :), shift(:, :, :)
        type(flux_point_t) :: p
        real(dp) :: normal(3)
        integer :: i, j
        allocate (points(3, ntheta, nzeta), shift(3, ntheta, nzeta))
        do j = 1, nzeta
            do i = 1, ntheta
                call eq%evaluate(1.0_dp, 2*pi*(i - 1)/ntheta, 2*pi*(j - 1)/(nzeta*periods), p)
                associate (a => p%xu(:, 2), b => p%xu(:, 3))
                    normal = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), &
                        a(1)*b(2) - a(2)*b(1)]
                end associate
                normal = sign(1.0_dp, dot_product(normal, p%xu(:, 1)))*normal/norm2(normal)
                points(:, i, j) = p%x + distance*normal
                shift(:, i, j) = normal
            end do
        end do
    end subroutine neutron_wall_offset

    subroutine neutron_wall_grid(points, periods, wall, shift, reduce)
        !! Closed wall from its corners on one period, poloidal index first
        real(dp), intent(in) :: points(:, :, :) !! (3, theta, zeta) [m]
        integer, intent(in) :: periods
        type(neutron_wall_t), intent(out) :: wall
        real(dp), intent(in), optional :: shift(:, :, :) !! displacement, default the normal
        logical, intent(in), optional :: reduce !! use the mirror symmetry, default true
        real(dp), allocatable :: full(:, :, :), move(:, :, :), displacement(:, :, :)
        real(dp) :: corner(3, 5), change(3, 5), area(3), darea(3), enclosed
        integer :: nt, nz, all, i, j, k, m, n, cells
        logical :: half
        nt = size(points, 2); nz = size(points, 3); all = nz*periods
        displacement = points
        if (present(shift)) displacement = shift
        if (.not. present(shift)) call grid_normal(points, periods, displacement)
        allocate (full(3, nt, 0:all), move(3, nt, 0:all))
        do j = 0, all
            do i = 1, nt
                full(:, i, j) = turned(points(:, i, mod(j, nz) + 1), 2*pi*(j/nz)/periods)
                move(:, i, j) = turned(displacement(:, i, mod(j, nz) + 1), 2*pi*(j/nz)/periods)
            end do
        end do
        half = mod(nz, 2) == 0 .and. mirrored(points, periods)
        if (half) half = mirrored(displacement, periods)
        if (present(reduce)) half = half .and. reduce
        wall%copies = periods*merge(2, 1, half)
        cells = nt*nz*periods/wall%copies
        allocate (wall%centre(3, cells), wall%area(3, cells), wall%dcentre(3, cells), &
            wall%darea(3, cells), wall%shift(3, 3, 4*nt*all))
        block
            real(dp), allocatable :: triangle(:, :, :)
            allocate (triangle(3, 3, 4*nt*all))
            enclosed = 0; n = 0
            do j = 0, all - 1
                do i = 1, nt
                    k = mod(i, nt) + 1
                    corner(:, 1:4) = reshape([full(:, i, j), full(:, k, j), full(:, k, j + 1), &
                        full(:, i, j + 1)], [3, 4])
                    change(:, 1:4) = reshape([move(:, i, j), move(:, k, j), move(:, k, j + 1), &
                        move(:, i, j + 1)], [3, 4])
                    call cell_geometry(corner(:, 1:4), change(:, 1:4), corner(:, 5), area, &
                        change(:, 5), darea)
                    enclosed = enclosed + dot_product(corner(:, 5), area)
                    m = i + j*nt
                    if (m <= cells) then
                        wall%centre(:, m) = corner(:, 5); wall%dcentre(:, m) = change(:, 5)
                        wall%area(:, m) = area; wall%darea(:, m) = darea
                    end if
                    ! Around the centre, which keeps the mirror symmetry
                    do k = 1, 4
                        n = n + 1
                        triangle(:, :, n) = corner(:, [k, mod(k, 4) + 1, 5])
                        wall%shift(:, :, n) = change(:, [k, mod(k, 4) + 1, 5])
                    end do
                end do
            end do
            call mesh_add_triangles(wall%mesh, 1, triangle, spread(0, 1, n))
        end block
        if (enclosed < 0) then
            wall%area = -wall%area; wall%darea = -wall%darea
        end if
        call mesh_finalize(wall%mesh, max(16, all/2))
    end subroutine neutron_wall_grid

    subroutine neutron_wall_obj(path, size_, wall, status)
        !! Wall from a Wavefront OBJ file [m], triangles with edges up to size_. A displacement is
        !! not defined, the derivatives are zero.
        character(*), intent(in) :: path
        real(dp), intent(in) :: size_
        type(neutron_wall_t), intent(out) :: wall
        integer, intent(out) :: status
        integer :: n
        call mesh_add_obj(wall%mesh, 1, path, size_, status)
        if (status /= 0) return
        n = wall%mesh%ntri
        call mesh_finalize(wall%mesh, max(16, nint(sqrt(real(n, dp))/4)))
        wall%two_sided = .true.
        wall%centre = sum(wall%mesh%v, dim=2)/3
        wall%area = wall%mesh%normal*spread(wall%mesh%area, 1, 3)
        allocate (wall%dcentre(3, n), wall%darea(3, n), wall%shift(3, 3, n), source=0.0_dp)
    end subroutine neutron_wall_obj

    subroutine neutron_load(source, wall, load, shadow)
        !! Equations (4) to (7) of docs/neutron-load.md
        type(neutron_source_t), intent(in) :: source
        type(neutron_wall_t), intent(in) :: wall
        type(neutron_load_t), intent(out) :: load
        logical, intent(in), optional :: shadow !! .false. leaves the blocking out
        integer :: p, i, k, cells
        logical :: blocking
        real(dp) :: value, change
        blocking = .true.
        if (present(shadow)) blocking = shadow
        cells = size(wall%centre, 2)
        load%copies = wall%copies
        load%area = norm2(wall%area, dim=1)
        load%darea = sum(wall%area*wall%darea, dim=1)/load%area
        allocate (load%matrix(cells, size(source%rho)), load%dmatrix(cells, size(source%rho)), &
            source=0.0_dp)
        !$omp parallel do default(none) schedule(dynamic) private(i, k, value, change) &
        !$omp shared(source, wall, load, blocking, cells)
        do p = 1, cells
            do k = 1, size(source%rho)
                do i = 1, size(source%x, 2)
                    call ring(source%x(:, i, :, k), source%volume(i, :, k), wall, p, blocking, &
                        value, change)
                    load%matrix(p, k) = load%matrix(p, k) + source%weight(k)*value
                    load%dmatrix(p, k) = load%dmatrix(p, k) + source%weight(k)*change
                end do
            end do
        end do
        !$omp end parallel do
    end subroutine neutron_load

    pure subroutine neutron_mean(load, q, dq, mean, dmean)
        !! Average over the wall and its derivative
        type(neutron_load_t), intent(in) :: load
        real(dp), intent(in) :: q(:), dq(:)
        real(dp), intent(out) :: mean, dmean
        mean = dot_product(q, load%area)/sum(load%area)
        dmean = (dot_product(dq, load%area) + dot_product(q - mean, load%darea))/sum(load%area)
    end subroutine neutron_mean

    pure subroutine ring(x, volume, wall, p, blocking, value, change)
        !! Current through cell p from a closed line of sources and its derivative
        real(dp), intent(in) :: x(:, :), volume(:)
        type(neutron_wall_t), intent(in) :: wall
        integer, intent(in) :: p
        logical, intent(in) :: blocking
        real(dp), intent(out) :: value, change
        real(dp) :: g(size(volume)), dg(size(volume)), f, part, dpart
        integer :: j, next, hit, n
        logical :: hidden(size(volume))
        n = size(volume)
        hidden = .false.
        associate (c => wall%centre(:, p), a => wall%area(:, p), dc => wall%dcentre(:, p), &
                da => wall%darea(:, p))
            do j = 1, n
                call neutron_kernel(c(1), c(2), c(3), a(1), a(2), a(3), x(1, j), x(2, j), x(3, j), &
                    g(j))
                if (wall%two_sided .and. g(j) < 0) then
                    g(j) = -g(j)
                else if (g(j) <= 0) then
                    ! Behind the cell
                    g(j) = 0; dg(j) = 0
                    cycle
                end if
                call neutron_kernel_jvp(c(1), c(2), c(3), a(1), a(2), a(3), x(1, j), x(2, j), &
                    x(3, j), dc(1), dc(2), dc(3), da(1), da(2), da(3), 0.0_dp, 0.0_dp, 0.0_dp, &
                    dg(j))
                if (.not. blocking) cycle
                call mesh_segment_hit(wall%mesh, c + off*(x(:, j) - c), x(:, j), f, hit)
                hidden(j) = hit > 0
            end do
        end associate
        g = g*volume; dg = dg*volume
        value = 0; change = 0
        do j = 1, n
            next = mod(j, n) + 1
            if (.not. (hidden(j) .or. hidden(next))) then
                value = value + (g(j) + g(next))/2
                change = change + (dg(j) + dg(next))/2
            else if (hidden(j) .and. hidden(next)) then
                cycle
            else if (hidden(next)) then
                call part_seen(x(:, j), x(:, next), g(j), g(next), dg(j), dg(next), wall, p, part, &
                    dpart)
                value = value + part; change = change + dpart
            else
                call part_seen(x(:, next), x(:, j), g(next), g(j), dg(next), dg(j), wall, p, part, &
                    dpart)
                value = value + part; change = change + dpart
            end if
        end do
    end subroutine ring

    pure subroutine part_seen(seen, hidden, g1, g2, dg1, dg2, wall, p, value, change)
        !! Integral over the visible share of the line between a visible and a hidden source
        real(dp), intent(in) :: seen(3), hidden(3), g1, g2, dg1, dg2
        type(neutron_wall_t), intent(in) :: wall
        integer, intent(in) :: p
        real(dp), intent(out) :: value, change
        !> Halvings before the edge is looked for, and at most
        integer, parameter :: first = 10, last = 40
        real(dp) :: low, high, middle, share, dshare, trial, f, x(3), y(3), dy(3)
        integer :: i, k, hit, triangle, edge
        low = 0; high = 1; triangle = 0; edge = 0
        share = 0; dshare = 0
        associate (c => wall%centre(:, p), dc => wall%dcentre(:, p))
            search: do i = 0, last
                middle = merge(1.0_dp, (low + high)/2, i == 0)
                x = seen + middle*(hidden - seen)
                call mesh_segment_hit(wall%mesh, c + off*(x - c), x, f, hit)
                if (hit > 0) then
                    high = middle; triangle = hit
                else
                    low = middle
                end if
                share = (low + high)/2
                if (i < first .or. triangle == 0) cycle
                ! The edge of the blocking triangle at which the shadow ends
                do k = 1, 3
                    associate (a => wall%mesh%v(:, k, triangle), &
                            b => wall%mesh%v(:, mod(k, 3) + 1, triangle))
                        y = b - a
                        call neutron_shadow(c(1), c(2), c(3), a(1), a(2), a(3), y(1), y(2), y(3), &
                            seen(1), seen(2), seen(3), hidden(1), hidden(2), hidden(3), trial)
                    end associate
                    if (trial >= low .and. trial <= high) then
                        share = trial; edge = k
                        exit search
                    end if
                end do
            end do search
            if (edge > 0) then
                associate (a => wall%mesh%v(:, edge, triangle), da => wall%shift(:, edge, triangle), &
                        b => wall%mesh%v(:, mod(edge, 3) + 1, triangle), &
                        db => wall%shift(:, mod(edge, 3) + 1, triangle))
                    y = b - a; dy = db - da
                    call neutron_shadow_jvp(c(1), c(2), c(3), a(1), a(2), a(3), y(1), y(2), y(3), &
                        seen(1), seen(2), seen(3), hidden(1), hidden(2), hidden(3), dc(1), dc(2), &
                        dc(3), da(1), da(2), da(3), dy(1), dy(2), dy(3), 0.0_dp, 0.0_dp, 0.0_dp, &
                        0.0_dp, 0.0_dp, 0.0_dp, dshare)
                end associate
            end if
        end associate
        call neutron_cell(share, g1, g2, value)
        call neutron_cell_jvp(share, g1, g2, dshare, dg1, dg2, change)
    end subroutine part_seen

    pure subroutine cell_geometry(x, dx, centre, area, dcentre, darea)
        real(dp), intent(in) :: x(3, 4), dx(3, 4)
        real(dp), intent(out) :: centre(3), area(3), dcentre(3), darea(3)
        call neutron_cell_area(x(1, 1), x(2, 1), x(3, 1), x(1, 2), x(2, 2), x(3, 2), x(1, 3), &
            x(2, 3), x(3, 3), x(1, 4), x(2, 4), x(3, 4), centre(1), centre(2), centre(3), area(1), &
            area(2), area(3))
        call neutron_cell_area_jvp(x(1, 1), x(2, 1), x(3, 1), x(1, 2), x(2, 2), x(3, 2), x(1, 3), &
            x(2, 3), x(3, 3), x(1, 4), x(2, 4), x(3, 4), dx(1, 1), dx(2, 1), dx(3, 1), dx(1, 2), &
            dx(2, 2), dx(3, 2), dx(1, 3), dx(2, 3), dx(3, 3), dx(1, 4), dx(2, 4), dx(3, 4), &
            dcentre(1), dcentre(2), dcentre(3), darea(1), darea(2), darea(3))
    end subroutine cell_geometry

    pure subroutine grid_normal(points, periods, normal)
        !! Unit normals away from the plasma at the corners from the cells around them
        real(dp), intent(in) :: points(:, :, :)
        integer, intent(in) :: periods
        real(dp), intent(out) :: normal(:, :, :)
        real(dp) :: a(3), b(3), turn, enclosed
        integer :: i, j, nt, nz
        nt = size(points, 2); nz = size(points, 3); turn = 2*pi/periods
        enclosed = 0
        do j = 1, nz
            do i = 1, nt
                a = points(:, mod(i, nt) + 1, j) - points(:, mod(i - 2 + nt, nt) + 1, j)
                b = turned(points(:, i, mod(j, nz) + 1), merge(turn, 0.0_dp, j == nz)) &
                    - turned(points(:, i, mod(j - 2 + nz, nz) + 1), merge(-turn, 0.0_dp, j == 1))
                normal(:, i, j) = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), &
                    a(1)*b(2) - a(2)*b(1)]
                enclosed = enclosed + dot_product(points(:, i, j), normal(:, i, j))
                normal(:, i, j) = normal(:, i, j)/norm2(normal(:, i, j))
            end do
        end do
        if (enclosed < 0) normal = -normal
    end subroutine grid_normal

    pure logical function mirrored(x, periods) result(same)
        !! Whether (x, y, z) -> (x, -y, -z) maps point (i, j) to (-i, -j) of the grid
        real(dp), intent(in) :: x(:, :, :)
        integer, intent(in) :: periods
        real(dp) :: image(3)
        integer :: i, j, nt, nz
        nt = size(x, 2); nz = size(x, 3)
        same = .true.
        do j = 0, nz - 1
            do i = 0, nt - 1
                image = turned(x(:, mod(nt - i, nt) + 1, mod(nz - j, nz) + 1), &
                    merge(-2*pi/periods, 0.0_dp, j > 0))
                same = same .and. norm2(image*[1, -1, -1] - x(:, i + 1, j + 1)) &
                    < 1.0e-8_dp*maxval(abs(x))
            end do
        end do
    end function mirrored

    pure function turned(x, angle) result(y)
        real(dp), intent(in) :: x(3), angle
        real(dp) :: y(3)
        y = [cos(angle)*x(1) - sin(angle)*x(2), sin(angle)*x(1) + cos(angle)*x(2), x(3)]
    end function turned
end module milca_neutron_load
