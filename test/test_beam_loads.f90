!> Lines of a beam from a grid of beamlets on a wall, the largest load and the temperature of a
!> plate against solutions that use none of these routines (docs/beam-loads.md).
program test_beam_loads
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_beam_source, only: beam_grid_t, grid_lines, line_on_wall
    use milca_edge_targets, only: edge_mesh_t, mesh_add_triangles, mesh_add_revolution, mesh_finalize
    use milca_wall_heat
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), degree = pi/180
    logical :: failed = .false.
    call tilted_plane()
    call cylinder()
    call choice_of_the_peak()
    call plate(0.0_dp)
    call plate(2.0e4_dp)
    if (failed) error stop 1
contains
    subroutine check(name, value, bound)
        character(*), intent(in) :: name
        real(dp), intent(in) :: value, bound
        print '(a, 2es12.3)', name, value, bound
        if (.not. abs(value) <= bound) failed = .true.
    end subroutine check

    !> Load by lines from grid on the mesh, for a beam of 1 W
    subroutine shine(mesh, grid, from, along, port, load)
        type(edge_mesh_t), intent(in) :: mesh
        type(beam_grid_t), intent(in) :: grid
        real(dp), intent(in) :: from(3), along(3), port
        type(wall_load_t), intent(out) :: load
        real(dp), allocatable :: weight(:), x(:, :), d(:, :)
        real(dp) :: l
        integer :: k, t, status
        call grid_lines(grid, from, along, weight, x, d, status)
        call load%start(mesh%ntri, 0)
        do k = 1, size(weight)
            call line_on_wall(mesh, x(:, k), d(:, k), port, l, t)
            call load%add(t, weight(k), [real(dp) ::])
        end do
    end subroutine shine

    !> Mean square of the difference over its variance for triangles with at least 25 expected lines
    subroutine compare(name, load, expected, lines)
        character(*), intent(in) :: name
        type(wall_load_t), intent(in) :: load
        real(dp), intent(in) :: expected(:)
        integer, intent(in) :: lines
        logical :: many(size(expected))
        integer :: n
        many = expected*lines > 25
        n = count(many)
        call check(name//', square of the deviation over its variance', sum((load%power &
            - expected)**2/(expected*(1 - expected)/lines), many)/n - 1, 4*sqrt(2.0_dp/n))
        call check(name//', standard error', sum(load%square, many) &
            /sum(expected/lines, many) - 1, 0.02_dp)
    end subroutine compare

    !> Two different focal lengths and divergences on a plane that is tilted in both directions.
    !> Reference: sum over the grid of the density of the directions at the points of the plane
    subroutine tilted_plane()
        integer, parameter :: n = 40, lines = 400000, q = 24
        type(beam_grid_t) :: grid
        type(edge_mesh_t) :: mesh
        type(wall_load_t) :: load
        real(dp) :: tri(3, 3, 2*n*n), e(3, 2), axis(3), from(3), c(3, 4), side(3, 2), normal(3), &
            s(3), u(3), a(2), place(2), expected(2*n*n), y(3), part
        integer :: i, j, k, m, t
        grid = beam_grid_t(lines, 7, [0.22_dp, 0.5_dp], [6.5_dp, 8.5_dp], [1.0_dp, 0.7_dp]*degree)
        from = [7.0_dp, 1.0_dp, 0.4_dp]; axis = [-0.96_dp, 0.28_dp, 0.0_dp]
        e(:, 1) = [-0.28_dp, -0.96_dp, 0.0_dp]; e(:, 2) = [0.0_dp, 0.0_dp, 1.0_dp]
        side(:, 1) = (e(:, 1) + 0.6_dp*axis)*2; side(:, 2) = (e(:, 2) - 0.4_dp*axis)*2
        k = 0
        do i = 1, n
            do j = 1, n
                do m = 1, 4
                    c(:, m) = from + 7.5_dp*axis + side(:, 1)*((i - merge(0, 1, m == 2 .or. m == 3)) &
                        /real(n, dp) - 0.5_dp) + side(:, 2)*((j - merge(0, 1, m > 2))/real(n, dp) &
                        - 0.5_dp)
                end do
                tri(:, :, k + 1) = c(:, [1, 2, 3]); tri(:, :, k + 2) = c(:, [1, 3, 4])
                k = k + 2
            end do
        end do
        call mesh_add_triangles(mesh, 1, tri, spread(0, 1, k))
        call mesh_finalize(mesh, 64)
        call shine(mesh, grid, from, axis, 1.0_dp, load)
        call check('power on the plane', load%beside + sum(load%power) - 1, 1.0e-12_dp)
        normal = [side(2, 1)*side(3, 2) - side(3, 1)*side(2, 2), side(3, 1)*side(1, 2) &
            - side(1, 1)*side(3, 2), side(1, 1)*side(2, 2) - side(2, 1)*side(1, 2)]
        normal = normal/norm2(normal)
        expected = 0
        do t = 1, size(expected)
            ! three points of a triangle, exact for a quadratic load
            do m = 1, 3
                y = (sum(tri(:, :, t), 2) - tri(:, m, t))/2
                do i = 1, q
                    do j = 1, q
                        place = grid%width*([i, j] - 0.5_dp - 0.5_dp*q)/q
                        s = from + e(:, 1)*place(1) + e(:, 2)*place(2)
                        u = y - s
                        part = dot_product(u, axis)
                        a = (matmul(u, e)/part + place/grid%focus)/grid%divergence
                        expected(t) = expected(t) + exp(-sum(a**2))/(pi*product(grid%divergence)) &
                            *abs(dot_product(u, normal))/part**3*mesh%area(t)/(3*q*q)
                    end do
                end do
            end do
        end do
        call check('power of the reference', sum(expected) + load%beside - 1, 2.0e-3_dp)
        call compare('tilted plane', load, expected, lines)
    end subroutine tilted_plane

    !> Parallel lines of uniform density from the axis of a cylinder: load = density times the
    !> cosine of the incidence on each facet
    subroutine cylinder()
        integer, parameter :: lines = 200000
        type(beam_grid_t) :: grid
        type(edge_mesh_t) :: mesh
        type(wall_load_t) :: load
        real(dp) :: rz(2, 41), along(3), expected(80*180)
        logical :: covered(80*180)
        integer :: k
        rz(1, :) = 1; rz(2, :) = [((k - 21)*0.025_dp, k=1, 41)]
        call mesh_add_revolution(mesh, 1, rz, 0.0_dp, 2*pi, 180)
        call mesh_finalize(mesh, 64)
        grid = beam_grid_t(lines, 3, [1.4_dp, 0.6_dp])
        along = [cos(0.3_dp), sin(0.3_dp), 0.0_dp]
        call shine(mesh, grid, [0.0_dp, 0.0_dp, 0.0_dp], along, 0.0_dp, load)
        call check('power on the cylinder', sum(load%power) - 1, 1.0e-12_dp)
        expected = 0
        do k = 1, mesh%ntri
            associate (v => mesh%v(:, :, k))
                covered(k) = all(matmul(along, v) > 0) .and. all(abs(v(3, :)) < 0.3_dp) .and. &
                    all(abs(along(1)*v(2, :) - along(2)*v(1, :)) < 0.7_dp)
            end associate
            if (covered(k)) expected(k) = mesh%area(k)*abs(dot_product(mesh%normal(:, k), along)) &
                /product(grid%width)
        end do
        call compare('cylinder', load, expected, lines)
    end subroutine cylinder

    !> A uniform load: the largest sum is above it, the load chosen by the other half is not
    subroutine choice_of_the_peak()
        integer, parameter :: n = 10, runs = 400, lines = 4000
        type(beam_grid_t) :: grid
        type(edge_mesh_t) :: mesh
        type(wall_load_t) :: load
        type(wall_peak_t) :: peak(runs)
        real(dp) :: tri(3, 3, 2*n*n), x(3, 4), mean, most, part, below
        integer :: i, j, k
        do i = 1, n
            do j = 1, n
                x(:, 1) = [1.0_dp, (i - 1.0_dp)/n, (j - 1.0_dp)/n]
                x(:, 2) = x(:, 1) + [0.0_dp, 1.0_dp/n, 0.0_dp]
                x(:, 3) = x(:, 1) + [0.0_dp, 1.0_dp/n, 1.0_dp/n]
                x(:, 4) = x(:, 1) + [0.0_dp, 0.0_dp, 1.0_dp/n]
                k = 2*(i - 1)*n + 2*j
                tri(:, :, k - 1) = x(:, [1, 2, 3]); tri(:, :, k) = x(:, [1, 3, 4])
            end do
        end do
        call mesh_add_triangles(mesh, 1, tri, spread(0, 1, 2*n*n))
        call mesh_finalize(mesh, 16)
        do k = 1, runs
            grid = beam_grid_t(lines, k, [1.0_dp, 1.0_dp])
            call shine(mesh, grid, [0.0_dp, 0.5_dp, 0.5_dp], [1.0_dp, 0.0_dp, 0.0_dp], 0.0_dp, load)
            peak(k) = wall_peak(mesh, load)
        end do
        call check('load without the bias of the choice', sum(peak%fair)/runs - 1, &
            4*sqrt(200.0_dp/lines/runs))
        ! the largest of 200 numbers of Poisson with the mean 20, standard deviation below 0.15
        mean = 20; most = 0; part = exp(-mean); below = part
        do k = 0, 100
            most = most + (1 - below**(2*n*n))/mean
            part = part*mean/(k + 1); below = min(below + part, 1.0_dp)
        end do
        call check('bias of the largest sum', sum(peak%largest)/runs - most, &
            4*0.15_dp/sqrt(real(runs, dp)))
    end subroutine choice_of_the_peak

    !> Crank-Nicolson steps of the heat equation in the plate
    subroutine plate(cooling)
        real(dp), intent(in) :: cooling
        integer, parameter :: n = 200
        real(dp), parameter :: load = 5.0e6_dp
        type(wall_plate_t) :: p
        real(dp) :: t(0:n), old(0:n), low(0:n), mid(0:n), up(0:n), rhs(0:n), h, dt, r, bi, time, &
            rise, rate, worst, f
        integer :: i, k
        p = wall_plate_t(100.0_dp, 3.0e6_dp, 0.02_dp, cooling)
        h = p%thickness/n; bi = cooling*h/p%conductivity
        dt = 2.0e-4_dp*p%capacity*p%thickness**2/p%conductivity
        r = dt*p%conductivity/(p%capacity*h**2)
        t = 0; worst = 0
        do k = 1, 10000
            old = t
            ! half cells at both faces
            low = -r/2; up = -r/2; mid = 1 + r
            up(0) = -r; low(n) = -r; mid(n) = 1 + r + r*bi
            rhs(1:n - 1) = old(1:n - 1) + r/2*(old(:n - 2) - 2*old(1:n - 1) + old(2:))
            rhs(0) = old(0) + r*(old(1) - old(0)) + 2*r*load*h/p%conductivity
            rhs(n) = old(n) + r*(old(n - 1) - old(n)) - r*bi*old(n)
            do i = 1, n
                f = low(i)/mid(i - 1)
                mid(i) = mid(i) - f*up(i - 1); rhs(i) = rhs(i) - f*rhs(i - 1)
            end do
            t(n) = rhs(n)/mid(n)
            do i = n - 1, 0, -1
                t(i) = (rhs(i) - up(i)*t(i + 1))/mid(i)
            end do
            time = k*dt
            call plate_rise(p, load, time, rise, rate)
            if (k >= 100) worst = max(worst, abs(rise/t(0) - 1))
            if (k == 2000) then
                call check('time until the temperature', plate_time(p, load, rise)/time - 1, 1.0e-9_dp)
                call check('rate of the temperature', rate*dt/(t(0) - old(0)) - 1, 1.0e-3_dp)
            end if
        end do
        call check('temperature of a plate', worst, 1.0e-3_dp)
    end subroutine plate
end program test_beam_loads
