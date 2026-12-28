!> Loss of given alpha particles without collisions (README.md).
!> Usage: benchmark_alpha_loss FIELD WALL STARTS RESULT TIME STEP GYRO
program alpha_loss
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_field, only: FIELD_OK
    use milca_edge_grid_field, only: edge_grid_field_t, grid_field_from_values
    use milca_edge_orbit, only: orbit_t, orbit_space_t, orbit_move, MOVE_CENTRE
    use milca_edge_targets, only: edge_mesh_t, mesh_add_triangles, mesh_finalize
    implicit none
    real(dp), parameter :: qe = 1.602176634e-19_dp, mass = 6.6446573450e-27_dp, &
        speed = sqrt(2*3.5e6_dp*qe/mass)
    type(edge_grid_field_t), target :: field
    type(edge_mesh_t), target :: mesh
    type(orbit_space_t) :: space
    type(orbit_t) :: o
    character(512) :: arg(7)
    real(dp), allocatable :: bc(:, :, :, :), tri(:, :, :), start(:, :), x_end(:, :), t(:), b0(:)
    real(dp) :: r(2), z(2), b(3), used, t_max, step, length, drift
    integer :: unit, n(4), k, m, hit, status, periods
    do k = 1, 7
        call get_command_argument(k, arg(k))
    end do
    read (arg(5), *) t_max
    read (arg(6), *) length
    open (newunit=unit, file=arg(1), access='stream', status='old')
    read (unit) n
    allocate (bc(3, n(2), n(3), n(4)))
    read (unit) r, z, bc
    close (unit)
    periods = n(1)
    call grid_field_from_values(field, periods, r, z, bc, status)
    if (status /= 0) error stop 'field'
    open (newunit=unit, file=arg(2), access='stream', status='old')
    read (unit) k
    allocate (tri(3, 3, k))
    read (unit) tri
    close (unit)
    call mesh_add_triangles(mesh, 1, tri, spread(1, 1, k))
    call mesh_finalize(mesh, 64)
    open (newunit=unit, file=arg(3), access='stream', status='old')
    read (unit) m
    allocate (start(4, m), x_end(3, m), t(m), b0(m))
    read (unit) start
    close (unit)
    space%field => field
    space%mesh => mesh
    space%gyro = arg(7) == 'T'
    step = length/speed
    drift = 0
    !$omp parallel do schedule(dynamic) private(o, b, status, used, hit) reduction(max:drift)
    do k = 1, m
        o = orbit_t()
        o%mass = mass; o%charge = 2
        o%x = start(1:3, k)
        call field%eval(o%x, b, status)
        b0(k) = norm2(b)
        o%u = speed*start(4, k)
        o%w = mass*speed**2*(1 - start(4, k)**2)/(2*b0(k)*2*qe)
        t(k) = 0; hit = 0
        do while (t(k) < t_max .and. hit == 0)
            call orbit_move(space, o, step, modulo(0.618_dp*k, 1.0_dp), used, hit, status)
            if (status /= FIELD_OK) exit
            t(k) = t(k) + used
        end do
        if (status /= FIELD_OK) t(k) = -1
        x_end(:, k) = o%x
        if (o%motion /= MOVE_CENTRE) cycle
        call field%eval(o%x, b, status)
        drift = max(drift, abs((mass*o%u**2/2 + o%w*2*qe*norm2(b))/(mass*speed**2/2) - 1))
    end do
    !$omp end parallel do
    print '(a,f8.4,a,es9.2,a,i5)', 'lost', count(t < t_max)/real(m, dp), '  energy', drift, &
        '  out of the grid', count(t < 0)
    open (newunit=unit, file=arg(4), access='stream', status='replace')
    write (unit) t, x_end, b0
    close (unit)
end program alpha_loss
