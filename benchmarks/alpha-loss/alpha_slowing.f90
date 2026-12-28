!> Loss of fusion alpha particles until they are slowed down (README.md). Reads
!> &plasma from the standard input and the files of slowing.py.
program alpha_slowing
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_background_3d, only: edge_bg3d_t, bg3d_given, BG_NF, BG_N, BG_T, BG_RHO
    use milca_edge_grid_field, only: edge_grid_field_t, grid_field_from_values
    use milca_edge_orbit, only: orbit_space_t
    use milca_edge_targets, only: edge_mesh_t, mesh_add_triangles, mesh_finalize
    use milca_plasma_mc, only: mc_plasma_t, mc_particle_t, mc_control_t, mc_point_source_t, &
        mc_result_t, mc_run, MC_OK, MC_TIME, MC_THERMAL, MC_LOST, TRI_COUNT, TRI_ENERGY, &
        TRI_COUNT2, TRI_ENERGY2
    implicit none
    real(dp), parameter :: qe = 1.602176634e-19_dp, dalton = 1.66053906892e-27_dp, &
        alpha_energy = 3.52e6_dp*qe
    integer, parameter :: knots = 21
    !> n [m^-3] and T [eV] at s = 0, 0.05, .. 1, times [s] of the output
    real(dp) :: density(knots), temperature(knots), times(20), step, dt_factor, coulomb_log
    integer :: markers
    logical :: gyration
    namelist /plasma/ density, temperature, times, step, dt_factor, coulomb_log, markers, gyration
    type(edge_grid_field_t), target :: field
    type(edge_mesh_t), target :: mesh
    type(edge_bg3d_t), target :: bg
    type(orbit_space_t) :: space
    type(mc_plasma_t) :: ions
    type(mc_particle_t) :: alpha
    type(mc_control_t) :: control
    type(mc_point_source_t) :: source
    type(mc_result_t) :: res
    real(dp), allocatable :: share(:)
    real(dp) :: born
    integer :: k, n, unit
    times = 0; step = 0.2_dp; dt_factor = 0.05_dp; coulomb_log = 17; markers = 1000
    gyration = .false.
    read (*, nml=plasma)
    call read_field()
    open (newunit=unit, file='births.bin', access='stream', status='old')
    read (unit) n
    allocate (source%x(3, n), share(n), source%cdf(n))
    read (unit) source%x, share
    close (unit)
    source%cdf(1) = share(1)
    do k = 2, n
        source%cdf(k) = source%cdf(k - 1) + share(k)
    end do
    source%energy = alpha_energy; source%charge = 2; source%rate = 1
    born = source%rate*alpha_energy
    space%field => field
    space%mesh => mesh
    space%gyro = gyration
    ions%bg => bg
    ions%mass = [2.0141_dp, 3.0160_dp]*dalton; ions%charge = [1.0_dp, 1.0_dp]
    ions%share = [0.5_dp, 0.5_dp]; ions%coulomb_log = coulomb_log
    alpha%mass = 4.0015_dp*dalton; alpha%nuclear = 2
    control%markers = markers; control%step_length = step/dt_factor; control%dt_factor = dt_factor
    control%thermal_factor = 1.5_dp
    do k = 1, count(times > 0)
        control%t_max = times(k)
        call mc_run(space, ions, alpha, source, control, res)
        if (res%status /= MC_OK) error stop 'orbits'
        print '(es9.2,6(",",f8.5),",",es9.2)', times(k), sum(res%tri(TRI_COUNT, :)), &
            sqrt(sum(res%tri(TRI_COUNT2, :))), sum(res%tri(TRI_ENERGY, :))/born, &
            sqrt(sum(res%tri(TRI_ENERGY2, :)))/born, res%ends(1, MC_THERMAL), &
            res%ends(1, MC_TIME), res%ends(1, MC_LOST)
    end do
contains

    subroutine read_field()
        real(dp), allocatable :: bc(:, :, :, :), s(:, :, :), values(:, :, :, :), tri(:, :, :)
        real(dp) :: r(2), z(2), x
        integer :: h(4), i, j, l, m, status
        open (newunit=unit, file='field.bin', access='stream', status='old')
        read (unit) h
        allocate (bc(3, h(2), h(3), h(4)), s(h(2), h(3), h(4)), values(BG_NF, h(2), h(3), h(4)))
        read (unit) r, z, bc, s
        close (unit)
        call grid_field_from_values(field, h(1), r, z, bc, status)
        if (status /= 0) error stop 'field'
        values = 0
        do l = 1, h(4)
            do j = 1, h(3)
                do i = 1, h(2)
                    x = min(max(s(i, j, l), 0.0_dp), 1.0_dp)*(knots - 1)
                    m = min(int(x), knots - 2)
                    x = x - m
                    values(BG_N, i, j, l) = density(m + 1) + x*(density(m + 2) - density(m + 1))
                    values(BG_T, i, j, l) = qe*(temperature(m + 1) + &
                        x*(temperature(m + 2) - temperature(m + 1)))
                    values(BG_RHO, i, j, l) = s(i, j, l) - 1
                end do
            end do
        end do
        call bg3d_given(bg, 2*acos(-1.0_dp)/h(1), [(r(1) + (r(2) - r(1))*i/(h(2) - 1), i=0, &
            h(2) - 1)], [(z(1) + (z(2) - z(1))*i/(h(4) - 1), i=0, h(4) - 1)], values, status)
        if (status /= 0) error stop 'plasma'
        open (newunit=unit, file='wall.bin', access='stream', status='old')
        read (unit) i
        allocate (tri(3, 3, i))
        read (unit) tri
        close (unit)
        call mesh_add_triangles(mesh, 1, tri, spread(1, 1, i))
        call mesh_finalize(mesh, 64)
    end subroutine read_field
end program alpha_slowing
