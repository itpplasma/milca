!> Radial diffusion of colliding guiding centres in a stellarator against the
!> drift kinetic equation at one energy (README.md). Reads &orbits from the
!> standard input and the files of compare.py.
program radial_diffusion
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use milca_dk_mono, only: mono_coefficients_3d, mono_coefficients_t, MONO_OK
    use milca_edge_background_3d, only: edge_bg3d_t, bg3d_given, bg3d_eval, BG_NF, BG_N, BG_T, &
        BG_RHO, BG_PHI
    use milca_edge_grid_field, only: edge_grid_field_t, grid_field_from_values
    use milca_edge_orbit, only: orbit_space_t
    use milca_edge_targets, only: edge_mesh_t, mesh_add_triangles, mesh_finalize
    use milca_plasma_mc, only: mc_plasma_t, mc_particle_t, mc_control_t, mc_point_source_t, &
        mc_result_t, mc_run, MC_OK, MC_TIME
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), qe = 1.602176634e-19_dp, &
        deuteron = 3.3435837768e-27_dp, eps0 = 8.8541878128e-12_dp
    integer, parameter :: batches = 20
    character(256) :: field_file, wall_file, births_file, surface_file
    !> energy [eV], nu = nu_D/v [1/m], slope d Phi/d s [V] of the potential,
    !> times in 1/(nu v) between which the variance grows
    real(dp) :: energy, nu, slope, step, dt_factor, times(2)
    integer :: markers, seed, legendre
    namelist /orbits/ field_file, wall_file, births_file, surface_file, energy, nu, slope, step, &
        dt_factor, times, markers, seed, legendre
    type(edge_grid_field_t), target :: field
    type(edge_mesh_t), target :: mesh
    type(edge_bg3d_t), target :: bg
    type(orbit_space_t) :: space
    type(mc_plasma_t) :: plasma
    type(mc_particle_t) :: particle
    type(mc_control_t) :: control
    type(mc_point_source_t) :: source
    type(mc_result_t) :: early, late
    type(mono_coefficients_t) :: c
    real(dp), allocatable :: b(:, :), share(:)
    real(dp) :: iota, g, current, psi_edge, v, b0, kinetic, classical, omega, d(batches), mean, error
    integer :: k, m, n, unit, status, periods, nt, nz
    integer(int64) :: t0, t1, clock
    field_file = 'field.bin'; wall_file = 'wall.bin'; births_file = 'births.bin'
    surface_file = 'surface.bin'
    energy = 1000; nu = 1e-2_dp; slope = 0; step = 0.2_dp; dt_factor = 0.05_dp
    times = [4, 12]; markers = 4000; seed = 1; legendre = 100
    read (*, nml=orbits)
    open (newunit=unit, file=surface_file, access='stream', status='old')
    read (unit) nt, nz, periods, iota, g, current, psi_edge
    allocate (b(nt, nz))
    read (unit) b
    close (unit)
    v = sqrt(2*energy*qe/deuteron)
    call read_field()
    open (newunit=unit, file=births_file, access='stream', status='old')
    read (unit) n
    allocate (source%x(3, n), share(n))
    read (unit) source%x, share
    close (unit)
    source%cdf = [(sum(share(:k)), k=1, n)]
    source%energy = energy*qe; source%charge = 1; source%rate = 1

    b0 = b(1, 1)
    omega = slope/psi_edge*g/(v*(g + iota*current))
    call mono_coefficients_3d(b/b0, periods, 1/iota, current/g, iota*b0/(g + iota*current), nu, &
        legendre, c, status, omega)
    if (status /= MONO_OK) error stop 'drift kinetics'
    ! variance of s = psi/psi_edge per time, over iota for the toroidal flux
    kinetic = (g*deuteron*v/(qe*b0*iota*psi_edge))**2*v*c%d11
    ! the centre moves by dv/Omega when the velocity turns, <dv^2> = 2/3 nu v^3 dt
    ! in one direction
    classical = nu*v/3*(deuteron*v/qe)**2*sum([(share(k)*slope_over_field(source%x(:, k)), &
        k=1, n)])
    kinetic = kinetic + classical

    space%field => field
    space%mesh => mesh
    if (slope /= 0) space%bg => bg
    plasma%bg => bg
    ! ions so heavy and highly charged that the pitch alone changes
    plasma%mass = [1e6_dp*deuteron]; plasma%charge = [100.0_dp]; plasma%share = [1.0_dp]
    particle%mass = deuteron
    control%markers = markers; control%seed = seed; control%places = .true.
    control%step_length = step/dt_factor; control%dt_factor = dt_factor
    call system_clock(t0, clock)
    control%t_max = times(1)/(nu*v)
    call mc_run(space, plasma, particle, source, control, early)
    control%t_max = times(2)/(nu*v)
    call mc_run(space, plasma, particle, source, control, late)
    call system_clock(t1)
    if (late%status /= MC_OK .or. abs(late%ends(1, MC_TIME) - 1) > 1e-10_dp) &
        error stop 'losses'
    d = 0
    do m = 1, markers
        k = mod(m, batches) + 1
        d(k) = d(k) + (label(late%place(:, 2, m)) - label(late%place(:, 1, m)))**2 - &
            (label(early%place(:, 2, m)) - label(early%place(:, 1, m)))**2
    end do
    d = d*batches/markers/(2*(times(2) - times(1))/(nu*v))
    mean = sum(d)/batches
    error = sqrt(sum((d - mean)**2)/(batches*(batches - 1)))
    print '(es10.3,",",es10.3,",",f7.4,",",es12.5,",",es12.5,",",f8.4,",",f7.4,",",es9.2,",",f8.1)', nu, omega, &
        classical/kinetic, kinetic/v, mean/v, mean/kinetic, error/kinetic, sqrt(2*kinetic*times(2)/(nu*v)), &
        real(t1 - t0, dp)/clock
contains

    subroutine read_field()
        real(dp), allocatable :: bc(:, :, :, :), s(:, :, :), values(:, :, :, :), tri(:, :, :)
        real(dp) :: r(2), z(2)
        integer :: h(4), i
        open (newunit=unit, file=field_file, access='stream', status='old')
        read (unit) h
        allocate (bc(3, h(2), h(3), h(4)), s(h(2), h(3), h(4)), values(BG_NF, h(2), h(3), h(4)))
        read (unit) r, z, bc, s
        close (unit)
        call grid_field_from_values(field, h(1), r, z, bc, status)
        if (status /= 0) error stop 'field'
        values = 0
        ! deflection Z^2 n e^4 L/(4 pi eps0^2 m^2 v^3) with Z = 100
        values(BG_N, :, :, :) = 1e-4_dp*nu*v*4*pi*(eps0*deuteron)**2*v**3/ &
            (qe**4*plasma%coulomb_log)
        values(BG_T, :, :, :) = energy*qe
        values(BG_RHO, :, :, :) = s
        values(BG_PHI, :, :, :) = slope*s
        call bg3d_given(bg, 2*pi/h(1), [(r(1) + (r(2) - r(1))*i/(h(2) - 1), i=0, h(2) - 1)], &
            [(z(1) + (z(2) - z(1))*i/(h(4) - 1), i=0, h(4) - 1)], values, status)
        if (status /= 0) error stop 'plasma'
        open (newunit=unit, file=wall_file, access='stream', status='old')
        read (unit) i
        allocate (tri(3, 3, i))
        read (unit) tri
        close (unit)
        call mesh_add_triangles(mesh, 1, tri, spread(1, 1, i))
        call mesh_finalize(mesh, 64)
    end subroutine read_field

    !> |grad s|^2/B^2 at x.
    real(dp) function slope_over_field(x) result(q)
        real(dp), intent(in) :: x(3)
        real(dp) :: f(BG_NF), df(3, BG_NF), b3(3)
        call bg3d_eval(bg, x, f, df)
        call field%eval(x, b3, status)
        q = sum(df(:, BG_RHO)**2)/sum(b3**2)
    end function slope_over_field

    real(dp) function label(x)
        real(dp), intent(in) :: x(3)
        real(dp) :: f(BG_NF)
        call bg3d_eval(bg, x, f)
        label = f(BG_RHO)
    end function label
end program radial_diffusion
