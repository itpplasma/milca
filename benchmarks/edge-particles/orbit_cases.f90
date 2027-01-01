program orbit_cases
    ! End points of guiding centres without collisions for the wall cases of
    ! https://github.com/itpplasma/plasma-edge, cases/particles.
    ! Usage: benchmark_orbit_cases CASE.nml BIRTHS.csv STEP_M T_MAX_S FACTOR > ends.csv
    ! CASE.nml has the group &geometry of docs/edge-divertor.md, FACTOR multiplies the field,
    ! BIRTHS.csv has id,r,phi,z,v_par,v_perp behind its comments and the header.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_species, only: qe => elementary_charge_si
    use milca_edge_case, only: geometry_read, geometry_setup, field, mesh
    use milca_edge_field, only: edge_scaled_field_t, FIELD_OK
    use milca_edge_orbit, only: orbit_t, orbit_space_t, orbit_move, MOVE_CENTRE
    use milca_edge_impurity_background, only: amu_si
    implicit none
    real(dp), parameter :: mass = 2.014_dp*amu_si
    character(len=256) :: path, births, word, message
    character(len=512) :: line
    type(edge_scaled_field_t), target :: scaled
    type(orbit_space_t) :: space
    type(orbit_t) :: o
    real(dp), allocatable :: y(:, :), table(:, :)
    real(dp) :: a(6), step, t_max, factor, b(3), t, used, v
    integer :: unit, st, i, n, tri, status
    character(len=6), allocatable :: ends(:)
    call get_command_argument(1, path); call get_command_argument(2, births)
    call get_command_argument(3, word); read (word, *) step
    call get_command_argument(4, word); read (word, *) t_max
    call get_command_argument(5, word); read (word, *) factor
    open (newunit=unit, file=path, status='old', action='read')
    call geometry_read(unit, st, message)
    close (unit)
    if (st /= 0) error stop 'geometry'
    call geometry_setup(path)
    scaled%a => field; scaled%factor = factor; scaled%periods = field%periods
    space%field => scaled; space%mesh => mesh
    allocate (table(6, 0))
    open (newunit=unit, file=births, status='old', action='read')
    do
        read (unit, '(a)', iostat=st) line
        if (st /= 0) exit
        read (line, *, iostat=st) a
        if (st == 0) table = reshape([table, a], [6, size(table, 2) + 1])
    end do
    close (unit)
    n = size(table, 2)
    allocate (y(5, n), ends(n))
    !$omp parallel do schedule(dynamic, 1) private(o, b, t, used, v, tri, status)
    do i = 1, n
        associate (q => table(:, i))
            o = orbit_t(motion=MOVE_CENTRE, mass=mass, charge=1.0_dp, x=[q(2)*cos(q(3)), &
                q(2)*sin(q(3)), q(4)], u=q(5))
            call scaled%eval(o%x, b, status)
            o%w = mass/qe*q(6)**2/(2*norm2(b))
            v = norm2(q(5:6))
        end associate
        t = 0; ends(i) = 'open'
        do while (t < t_max)
            call orbit_move(space, o, step/v, 0.0_dp, used, tri, status)
            t = t + used
            if (status /= FIELD_OK) ends(i) = 'field'
            if (tri > 0) ends(i) = 'wall'
            if (status /= FIELD_OK .or. tri > 0) exit
        end do
        y(:, i) = [norm2(o%x(1:2)), atan2(o%x(2), o%x(1)), o%x(3), o%u, t]
    end do
    !$omp end parallel do
    print '(a)', 'id,end,r_m,phi_rad,z_m,v_par_m_s,time_s'
    do i = 1, n
        print '(i0, 2a, 3(",", f0.7), ",", f0.2, ",", es14.7)', i, ',', trim(ends(i)), y(:, i)
    end do
end program orbit_cases
