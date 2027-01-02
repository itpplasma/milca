!> Orbits of fast ions in the confined plasma of a VMEC equilibrium until they are slowed down or
!! lost: fusion alpha particles (docs/wall-loads.md, "Confined region") or the ions of a neutral beam
!! with their heating, pressure, current, reactions and losses (docs/fast-ions.md).
!! Usage: alpha_orbits INPUT, with INPUT a namelist &alpha in SI units (examples/alpha-orbits).
program alpha_orbits
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64, error_unit, output_unit
    use fortnum_rng, only: rng_t
    use milca_edge_impurity_mc, only: marker_rng
    use milca_boozer_mc, only: boozer_mc_field_t, boozer_mc_field, boozer_mc_profiles, &
        boozer_mc_control_t, boozer_mc_end_t, boozer_mc_run, boozer_mc_births, &
        boozer_mc_loss, BOOZER_MC_OK, END_THERMAL, END_LOST, END_EXCHANGE, boozer_mc_tally_t, &
        TALLY_PROMPT, TALLY_ORBIT, TALLY_EXCHANGE
    use milca_boozer_mc_midpoint, only: midpoint_run
    use milca_boozer_mc_gpu, only: boozer_mc_gpu_t, boozer_mc_gpu_init, boozer_mc_gpu_run, boozer_mc_gpu_midpoint, &
        GPU_ABSENT
    use milca_beam_stopping, only: beam_stopping_build
    use milca_chart_file, only: chart_file_read
    use milca_edge_case, only: geometry_read, geometry_setup, wall_field => field, wall_mesh => mesh
    use milca_boozer_mc_score, only: boozer_mc_loss_births
    use milca_booz_xform_file, only: booz_xform_strength
    use milca_fast_ions, only: fast_ion_profiles_t, fast_ion_write, LOSS_SHINE, LOSS_BESIDE, &
        LOSS_PROMPT, LOSS_ORBIT, LOSS_EXCHANGE
    use milca_fast_orbits, only: fast_exchange_t, fast_scatter_t, fast_centres, fast_reactions, &
        fast_ages, fast_orbit_profiles
    use milca_fast_outside, only: fast_outside_t, fast_hit_t
    use milca_flux_chart, only: flux_point_t, flux_equilibrium_t, flux_field
    use milca_flux_sfl, only: sfl_flux_t, sfl_flux_init, SFL_BOOZER
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_neutral_beam, only: beam_space_t, beam_space_build, beam_plasma_t
    use milca_plasma_mc, only: mc_plasma_t, mc_particle_t
    use milca_power_ledger, only: power_ledger_t, reaction, flow => particle, FLOW_INJECTED, &
        ORIGIN_GIVEN, ORIGIN_CALCULATED, ORIGIN_NEGLECTED, W_FAST, DW_FAST, P_BEAM, P_SHINE, &
        P_MISSED, P_FAST_BORN, P_ELECTRON_CYCLOTRON, P_ION_CYCLOTRON, P_OTHER, P_UNABSORBED, &
        P_DIRECT, P_CHARGED, P_PROMPT, P_COLLISIONAL, P_EXCHANGE, P_TO_ELECTRONS, P_TO_IONS, &
        P_THERMALISED, CHANNEL_DT, CHANNEL_DDN, CHANNEL_DDP, CHANNEL_DHE3, PAIR_BEAM_TARGET
    use milca_species, only: qe => elementary_charge_si
    implicit none
    real(dp), parameter :: dalton = 1.66053906892e-27_dp
    real(dp), parameter :: pi = acos(-1.0_dp)
    integer, parameter :: most = 1000
    ! Electron density [m^-3], temperature [eV] and births up to a factor at equal distances of
    ! sqrt(s) from 0 to 1, output times [s], factor of the field
    real(dp) :: density(most) = -1, temperature(most) = -1, births(most) = -1, times(100) = -1
    real(dp) :: energy = 3.52e6_dp, field = 1
    ! Fuel ions: mass in u and share of the electron density for the charge
    real(dp) :: ion_mass(10) = 0, ion_charge(10) = 1, ion_share(10) = 0
    ! Harmonics m and n/nfp of the Boozer angles, radii and angles of the table of |B|
    integer :: boozer(2) = [16, 12], grid(3) = [48, 64, 48], surfaces = 65
    character(1024) :: equilibrium = '', markers_file = '', path, reason
    ! Births given as lines s, theta, zeta, v_par/v in Boozer angles, and their mass in u
    character(1024) :: births_file = ''
    real(dp) :: mass = 4.0015_dp, charge = 2
    ! Births in space from neutral_beam (births_file of &injection), instead of births, births_file
    ! and energy
    character(1024) :: beam_file = ''
    ! Temperature of the ions [eV], that of the electrons if absent. Atoms of hydrogen [m^-3] that
    ! take part in charge exchange, at the same radii. Power of the source [W] without a beam
    real(dp) :: ion_temperature(most) = -1, atoms(most) = -1, power = 1
    ! Table of the fast ions for the transport and its standard errors, number of shells, charge of
    ! the impurity in the stopping of atoms
    character(1024) :: profiles_file = '', errors_file = ''
    integer :: shells = 20, impurity = 6
    ! Factors of the source from given times [s] on and the times of the tables. Steady state if
    ! there are none
    ! Case of edge_divertor with &geometry: field around the plasma and wall, on which ions that
    ! leave the plasma go on to, and the table of the places that they hit
    character(1024) :: wall_file = '', hits_file = ''
    real(dp) :: source_time(100) = huge(1.0_dp), source_factor(100) = 0, profile_times(100) = -1
    ! Field strength from a file of booz_xform. lambda of the equilibrium file even if it leaves a
    ! radial current. Radial covariant component of the field
    character(1024) :: strength_file = ''
    logical :: own_lambda = .false., radial = .true.
    ! Collisions move the guiding centre (classical diffusion)
    logical :: classical_diffusion = .false.
    ! The last gyration in front of the wall as a particle. Without it the centre itself hits the wall,
    ! as in codes that follow guiding centres only
    logical :: wall_gyration = .true.
    ! Largest difference of the fields of the equilibrium and of wall_file at the edge
    real(dp) :: most_field = 0.02_dp
    ! Largest variation of the covariant components on a surface over G
    real(dp) :: most_deviation = 0.02_dp
    type(boozer_mc_control_t) :: control
    ! 'gpu': rates in single, place and time in double precision. 'gpu-double': all in double.
    character(16) :: device = 'cpu'
    integer :: lanes = 0
    ! Table of the derivatives of the losses by the births
    character(1024) :: slopes_file = ''
    type(boozer_mc_gpu_t) :: card
    integer, allocatable :: steps(:)
    namelist /alpha/ equilibrium, density, temperature, births, times, energy, field, ion_mass, &
        ion_charge, ion_share, boozer, surfaces, grid, control, markers_file, &
        births_file, mass, strength_file, own_lambda, radial, most_deviation, &
        charge, beam_file, ion_temperature, atoms, power, profiles_file, errors_file, shells, &
        impurity, source_time, source_factor, profile_times, wall_file, hits_file, &
        most_field, device, lanes, slopes_file, classical_diffusion, &
        wall_gyration
    class(flux_equilibrium_t), allocatable :: source
    type(vmec_flux_t) :: vmec
    type(sfl_flux_t), target :: chart
    type(flux_point_t) :: place
    type(boozer_mc_field_t) :: f
    type(mc_plasma_t) :: ions
    type(mc_particle_t) :: particle
    type(boozer_mc_end_t), allocatable :: ends(:)
    type(beam_space_t), target :: space
    type(beam_plasma_t) :: plasma
    type(boozer_mc_tally_t), allocatable :: tally
    type(fast_exchange_t), allocatable :: exchange
    type(fast_scatter_t), allocatable :: scatter
    type(fast_outside_t), allocatable, target :: outside
    type(fast_hit_t), allocatable, target :: hit(:)
    integer :: nfp
    real(dp) :: unit
    logical :: axisymmetric
    real(dp), allocatable :: weights(:), energies(:), x(:, :), v(:, :)
    ! power [W] and number [1/s] of the source and of the atoms that cross the plasma or miss it
    real(dp) :: source_total(2) = 0, missed(2, LOSS_SHINE:LOSS_BESIDE) = 0
    integer(int64) :: clock(3), rate
    real(dp), allocatable :: given(:, :), strength(:, :, :)
    real(dp) :: line(4)
    integer :: io, status, k, n
    ion_mass(:2) = [2.0141_dp, 3.0160_dp]; ion_share(:2) = 0.5_dp
    times(:4) = [1e-4_dp, 1e-3_dp, 1e-2_dp, 1.0_dp]
    if (command_argument_count() /= 1) call fail('usage: alpha_orbits INPUT')
    call get_command_argument(1, path)
    open (newunit=io, file=trim(path), status='old', action='read', iostat=status)
    if (status /= 0) call fail('cannot open '//trim(path))
    read (io, nml=alpha, iostat=status, iomsg=reason)
    if (status /= 0) call fail('namelist alpha: '//trim(reason))
    close (io)
    call system_clock(clock(1), rate)
    if (own_lambda) then
        call vmec_flux_read(trim(equilibrium), 1.0_dp, vmec, status, reason, own_lambda=.true.)
        if (status == 0) then
            nfp = vmec%state%nfp; unit = vmec%b0
            allocate (source, source=vmec)
        end if
    else
        call chart_file_read(trim(equilibrium), source, nfp, unit, axisymmetric, status, reason)
    end if
    if (status /= 0) call fail(trim(equilibrium)//': '//trim(reason))
    call sfl_flux_init(chart, source, SFL_BOOZER, nfp, surfaces, boozer(1), boozer(2), &
        4*boozer(1) + 1, 4*boozer(2) + 1, status)
    if (status /= 0) call fail('Boozer angles')
    if (strength_file /= '') then
        call booz_xform_strength(trim(strength_file), &
            [((2*k - 1.0_dp)/(2*grid(1) - 1), k=1, grid(1))], &
            [(2*pi*(k - 1)/grid(2), k=1, grid(2))], &
            [(2*pi*(k - 1)/(grid(3)*nfp), k=1, grid(3))], strength, status)
        if (status /= 0) call fail('cannot read '//trim(strength_file))
        strength = strength*field
    end if
    ! an array that is not allocated is an absent argument
    call boozer_mc_field(f, chart, nfp, unit*field, grid, status, radial, strength, &
        most_deviation)
    if (status /= BOOZER_MC_OK) then
        write (error_unit, '(a, es9.2)') 'covariant components: ', f%deviation
        call fail('field in Boozer angles')
    end if
    if (births_file /= '') then
        open (newunit=io, file=trim(births_file), status='old', action='read', iostat=status)
        if (status /= 0) call fail('cannot open '//trim(births_file))
        n = 0
        do
            read (io, *, iostat=status) line
            if (status /= 0) exit
            n = n + 1
        end do
        if (.not. is_iostat_end(status)) call fail(trim(births_file)//' needs four numbers per line')
        rewind (io)
        allocate (given(4, n))
        read (io, *) given
        close (io)
    end if
    n = count(density >= 0)
    if (n > 0) then
        if (beam_file /= '') births(:n) = 1
        where (ion_temperature(:n) < 0) ion_temperature(:n) = temperature(:n)
        call boozer_mc_profiles(f, density(:n), temperature(:n), births(:n), status, &
            ion_temperature(:n))
        if (status /= BOOZER_MC_OK) call fail('density, temperature and births need the same radii')
    end if
    ions%mass = pack(ion_mass, ion_share > 0)*dalton
    ions%charge = pack(ion_charge, ion_share > 0)
    ions%share = pack(ion_share, ion_share > 0)
    particle%mass = mass*dalton; particle%nuclear = max(nint(charge), 1)
    if (beam_file /= '' .or. profiles_file /= '' .or. any(atoms > 0)) then
        if (n == 0) call fail('profiles need density and temperature')
        call confined_plasma()
    else if (wall_file /= '' .or. classical_diffusion) then
        call plasma_shells()
    end if
    if (classical_diffusion) then
        if (.not. control%collisions) call fail('classical_diffusion needs collisions')
        if (device /= 'cpu') call fail('classical_diffusion is for the CPU')
        allocate (scatter)
        call scatter%build(space)
    end if
    if (beam_file /= '') call read_beam()
    if (slopes_file /= '' .and. allocated(given)) call fail('slopes_file is for births from a profile')
    if (any(atoms > 0)) then
        if (nint(charge) /= 1) call fail('charge exchange is for ions of hydrogen')
        allocate (exchange)
        exchange%space => space; exchange%plasma = plasma; exchange%mass = particle%mass
        call exchange%rings(atoms(:n), energy*qe)
    end if
    if (profiles_file /= '') then
        allocate (tally)
        tally%shells = shells
        if (any(profile_times >= 0)) then
            tally%age = fast_ages(pack(profile_times, profile_times >= 0), &
                pack(source_time, source_time < huge(1.0_dp)), control%t_max)
        else
            tally%age = [0.0_dp, control%t_max]
        end if
        call fast_reactions(tally, mass, charge, energy*qe, pack(ion_mass, ion_share > 0), &
            ions%charge, ions%share, plasma, ion_temperature(:n)/1.0e3_dp)
        if (.not. allocated(weights)) then
            if (allocated(given)) control%markers = size(given, 2)
            allocate (weights(control%markers), source=power/(control%markers*energy*qe))
        end if
    end if
    if (wall_file /= '') then
        call surroundings()
        if (beam_file /= '') call births_outside()
        if (allocated(exchange)) exchange%outside => outside
    end if
    call system_clock(clock(2))
    select case (device)
    case ('cpu')
        if (control%integrator == 'midpoint') then
            call midpoint_steps()
        else
            call boozer_mc_run(f, ions, particle, charge, energy*qe, control, ends, status, given, &
                energies, weights, tally, exchange, outside, scatter)
        end if
    case ('gpu', 'gpu-double')
        call boozer_mc_gpu_init(card, f, device == 'gpu', status)
        if (status == GPU_ABSENT) call fail('no GPU, or built without MILCA_ENABLE_CUDA')
        if (lanes > 0) card%lanes = lanes
        if (status /= BOOZER_MC_OK) call fail('field on the GPU')
        if (control%integrator == 'midpoint') then
            call midpoint_steps()
        else
            call boozer_mc_gpu_run(card, f, particle%mass, charge, energy*qe, control, ends, status, &
                given, energies, weights, steps, ions, tally, exchange, outside)
            if (status == BOOZER_MC_OK) write (error_unit, '(a, es10.3)') 'attempted steps: ', &
                sum(real(steps, dp))
        end if
    case default
        call fail('device is cpu, gpu or gpu-double')
    end select
    if (status /= BOOZER_MC_OK) call fail('orbits')
    call system_clock(clock(3))
    print '(a)', 'time_s,lost,error,energy_lost,error,slowed_down'
    do k = 1, count(times > 0)
        print '(es9.2,5(",",f8.5))', times(k), boozer_mc_loss(ends, times(k)), &
            count(ends%kind == END_THERMAL .and. ends%t <= times(k))/real(size(ends), dp)
    end do
    write (error_unit, '(a, es9.2, a, f7.3, a, f8.2, a, f9.2, a)') 'covariant components: ', &
        f%deviation, ', |B| along the field: ', f%variation, ' 1/m, field ', &
        real(clock(2) - clock(1), dp)/rate, ' s, orbits ', real(clock(3) - clock(2), dp)/rate, ' s'
    if (slopes_file /= '') call write_slopes()
    if (profiles_file /= '') call write_profiles()
    if (allocated(outside)) call write_hits()
    if (markers_file /= '') then
        open (newunit=io, file=trim(markers_file), status='replace')
        write (io, '(a)') 'kind,time_s,energy_J,s,pitch,field_T,theta,zeta,s_end,x_m,y_m,z_m'
        do k = 1, size(ends)
            call chart%evaluate(sqrt(ends(k)%s_end), ends(k)%theta, ends(k)%zeta, place)
            write (io, '(i0,11(",",es15.7))') ends(k)%kind, ends(k)%t, ends(k)%energy, ends(k)%s, &
                ends(k)%pitch, ends(k)%b, ends(k)%theta, ends(k)%zeta, ends(k)%s_end, place%x
        end do
        close (io)
    end if
contains
    !> Orbits without collisions by symplectic steps
    subroutine midpoint_steps()
        real(dp) :: length
        if (control%collisions .or. allocated(tally) .or. allocated(exchange) .or. &
            allocated(outside)) call fail('the midpoint rule is for orbits without collisions, '// &
            'profiles_file, atoms and wall_file')
        if (.not. allocated(given)) then
            if (.not. f%plasma .or. control%markers < 1) call fail('no births')
            allocate (given(4, control%markers))
            call boozer_mc_births(f, control%seed, given)
        end if
        allocate (ends(size(given, 2)))
        ends%born = energy*qe
        if (allocated(energies)) ends%born = energies
        if (allocated(weights)) ends%weight = weights
        if (device == 'cpu') then
            call midpoint_run(f, particle%mass, charge, control, given, ends, status, length)
        else
            call boozer_mc_gpu_midpoint(card, f, particle%mass, charge, control, given, ends, status, length)
        end if
        write (error_unit, '(a, es10.3, a)') 'step of the midpoint rule: ', length, ' m'
    end subroutine midpoint_steps

    ! Derivatives of the shares lost by the logarithm of the births at every point of their profile
    subroutine write_slopes()
        real(dp) :: slope(n, 2), error(n, 2)
        integer :: j
        open (newunit=io, file=trim(slopes_file), status='replace')
        write (io, '(a)') 'time_s,r,births,lost,error,energy_lost,error'
        do k = 1, count(times > 0)
            if (times(k) > control%t_max) cycle
            call boozer_mc_loss_births(f, ends, times(k), slope, error)
            do j = 1, n
                write (io, '(es13.6,6(",",es13.6))') times(k), (j - 1)/real(n - 1, dp), births(j), &
                    slope(j, 1), error(j, 1), slope(j, 2), error(j, 2)
            end do
        end do
        close (io)
    end subroutine write_slopes

    ! The plasma in shells of Boozer angles
    subroutine confined_plasma()
        real(dp) :: hydrogen(10)
        call plasma_shells()
        plasma%rho = [((k - 1)/real(n - 1, dp), k=1, n)]
        plasma%density = max(density(:n), 1.0e10_dp)/1.0e20_dp
        plasma%temperature = max(temperature(:n), 1.0_dp)/1.0e3_dp
        plasma%zeff = sum(ion_share*ion_charge**2)
        hydrogen = merge(ion_share, 0.0_dp, nint(ion_charge) == 1)
        if (.not. sum(hydrogen) > 0) call fail('a plasma without hydrogen')
        plasma%ion = sum(hydrogen*ion_mass)/sum(hydrogen)
        if (abs(sum(ion_share*ion_charge) - 1) > 1.0e-3_dp) &
            call fail('the charges of ion_share do not add up to that of the electrons')
        call beam_stopping_build(plasma%ion, impurity, plasma%stopping, status)
        if (status /= 0) call fail('ion_mass or impurity without a cross section')
    end subroutine confined_plasma

    subroutine plasma_shells()
        call beam_space_build(chart, nfp, unit*field, shells, space, status, boozer(2) == 0)
        if (status /= 0) call fail('surface averages')
    end subroutine plasma_shells

    subroutine surroundings()
        if (abs(field - 1) > 0) call fail('field = 1 with a wall, whose case has its own field')
        open (newunit=io, file=trim(wall_file), status='old', action='read', iostat=status)
        if (status /= 0) call fail('cannot open '//trim(wall_file))
        call geometry_read(io, status, reason)
        if (status /= 0) call fail('namelist geometry: '//trim(reason))
        close (io)
        call geometry_setup(trim(wall_file))
        allocate (outside)
        outside%orbit%field => wall_field; outside%orbit%mesh => wall_mesh
        outside%orbit%gyro = wall_gyration
        outside%space => space; outside%mass = particle%mass; outside%charge = charge
        call outside%build(nfp, status)
        if (status /= 0) call fail('the Boozer angles jump at the edge, more harmonics are needed')
        if (wall_gyration) call outside%rings(energy*qe)
        if (outside%reach < 1) then
            write (error_unit, '(a, f6.3, a)') 'the wall is within a gyration radius of the plasma from the radius ', &
                outside%reach, ' on'
            if (device /= 'cpu') call fail('a wall so close is for the CPU')
        end if
        n = control%markers
        if (allocated(given)) n = size(given, 2)
        allocate (hit(n))
        outside%hit => hit
        call same_field()
    end subroutine surroundings

    ! Ions born with their centre outside of the plasma start in space
    subroutine births_outside()
        type(rng_t) :: g
        logical :: lost
        !$omp parallel do schedule(dynamic) private(g, lost)
        do k = 1, size(given, 2)
            if (given(1, k) < control%edge) cycle
            ! other random numbers than those of the orbit in the plasma
            call marker_rng(control%seed + 1, k, g)
            call outside%start(k, x(:, k), v(:, k), g, given(:, k), lost)
        end do
        !$omp end parallel do
    end subroutine births_outside

    ! Both fields at the edge
    subroutine same_field()
        real(dp) :: b(3), c(3), largest
        integer :: i
        largest = 0
        do i = 1, 200
            call chart%evaluate(1.0_dp, 2*pi*modulo(i*0.569840291_dp, 1.0_dp), &
                2*pi*modulo(i*0.438447187_dp, 1.0_dp), place)
            b = unit*flux_field(place)
            call wall_field%eval(place%x, c, status)
            if (status /= 0) call fail('the field of '//trim(wall_file)//' ends in the plasma')
            largest = max(largest, norm2(b - c)/norm2(b))
        end do
        write (error_unit, '(a, es9.2)') 'field of both files at the edge, largest difference: ', &
            largest
        if (largest > most_field) call fail('the fields of the equilibrium and of the wall differ')
    end subroutine same_field

    subroutine write_hits()
        logical :: lost(size(ends))
        lost = ends%kind == END_LOST .or. ends%kind == END_EXCHANGE
        write (error_unit, '(a, i0, a, i0)') 'ions on the wall: ', count(hit%triangle > 0 .and. &
            lost), ', lost without a wall: ', count(lost .and. hit%triangle == 0)
        if (hits_file == '') return
        open (newunit=io, file=trim(hits_file), status='replace', iostat=status)
        if (status /= 0) call fail('cannot write '//trim(hits_file))
        write (io, '(a)') 'triangle,x_m,y_m,z_m,energy_J,time_s,direction_x,direction_y,'// &
            'direction_z,ions_per_s,visits,loss'
        do k = 1, size(ends)
            if (.not. lost(k)) cycle
            write (io, '(i0, 9(",", es15.7), 2(",", i0))') hit(k)%triangle, hit(k)%x, ends(k)%energy, &
                ends(k)%t, hit(k)%direction, ends(k)%weight, hit(k)%visits, &
                merge(TALLY_EXCHANGE, merge(TALLY_PROMPT, TALLY_ORBIT, ends(k)%prompt), &
                ends(k)%kind == END_EXCHANGE)
        end do
        close (io)
    end subroutine write_hits

    subroutine read_beam()
        character(200) :: text
        integer :: comma, count
        open (newunit=io, file=trim(beam_file), status='old', action='read', iostat=status)
        if (status /= 0) call fail('cannot open '//trim(beam_file))
        count = 0
        do k = 1, 3
            read (io, '(a)', iostat=status) text
            if (status /= 0 .or. text(1:1) /= '#') call fail(trim(beam_file)//' is no file of births')
            comma = index(text, ',')
            read (text(comma + 1:), *) line(1)
            comma = index(text, ',', back=.true.)
            read (text(comma + 1:), *) line(2)
            if (k == 1) source_total = line(:2)
            if (k > 1) missed(:, LOSS_SHINE + k - 2) = line(:2)
        end do
        read (io, '(a)') text
        do
            read (io, '(a)', iostat=status) text
            if (status /= 0) exit
            count = count + 1
        end do
        rewind (io)
        allocate (x(3, count), v(3, count), weights(count))
        do k = 1, 4
            read (io, '(a)') text
        end do
        do k = 1, count
            read (io, *, iostat=status) x(:, k), v(:, k), weights(k)
            if (status /= 0) call fail(trim(beam_file)//' needs seven numbers per line')
        end do
        close (io)
        energies = particle%mass*sum(v**2, 1)/2
        energy = maxval(energies)/qe
        call fast_centres(space, particle%mass, charge, x, v, given)
    end subroutine read_beam

    subroutine write_profiles()
        type(fast_ion_profiles_t) :: o, e
        real(dp) :: factor
        character(8) :: number
        integer :: last
        last = count(profile_times >= 0)
        if (last == 0) then
            call fast_orbit_profiles(space, plasma, tally, o, e)
            call put(o, e, '', 1.0_dp)
            return
        end if
        n = count(source_time < huge(1.0_dp))
        do k = 1, last
            call fast_orbit_profiles(space, plasma, tally, o, e, source_time(:n), source_factor(:n), &
                profile_times(k))
            factor = 0
            if (any(source_time(:n) <= profile_times(k))) &
                factor = source_factor(count(source_time(:n) <= profile_times(k)))
            write (number, '(a, i0)') '-', k
            call put(o, e, trim(number), factor)
        end do
    end subroutine write_profiles

    ! Profiles o with their errors e, with the atoms of the beam that form no ion
    subroutine put(o, e, suffix, factor)
        type(fast_ion_profiles_t), intent(inout) :: o
        type(fast_ion_profiles_t), intent(in) :: e
        character(*), intent(in) :: suffix
        real(dp), intent(in) :: factor
        real(dp) :: born(2)
        born = [o%power, o%source]
        if (source_total(1) > 0) then
            o%power = factor*source_total(1); o%source = factor*source_total(2)
            o%lost(LOSS_SHINE:LOSS_BESIDE) = factor*missed(1, :)
            o%escaped(LOSS_SHINE:LOSS_BESIDE) = factor*missed(2, :)
        end if
        write (error_unit, '(a, 2es10.2)') 'balance of energy and particles: ', &
            o%energy_defect()/max(o%power, abs(o%stored), tiny(1.0_dp)), &
            o%particle_defect()/max(o%source, abs(o%growth), tiny(1.0_dp))
        call print_ledger(o, born, suffix)
        o%mass = particle%mass/dalton; o%charge = charge; o%charges = charge*o%density
        call fast_ion_write(o, named(profiles_file, suffix), status)
        if (status /= 0) call fail('cannot write '//trim(profiles_file))
        if (errors_file /= '') call fast_ion_write(e, named(errors_file, suffix), status)
        if (status /= 0) call fail('cannot write '//trim(errors_file))
    end subroutine put

    ! Account of the fast ions, born(2) in W and 1/s. The external balance tests the births in the
    ! file against the beam, the fast balance tests the orbits
    subroutine print_ledger(o, born, suffix)
        type(fast_ion_profiles_t), intent(in) :: o
        real(dp), intent(in) :: born(2)
        character(*), intent(in) :: suffix
        integer, parameter :: absent(*) = [P_ELECTRON_CYCLOTRON, P_ION_CYCLOTRON, P_OTHER, &
            P_UNABSORBED, P_DIRECT]
        integer, parameter :: channel(*) = [CHANNEL_DT, CHANNEL_DDN, CHANNEL_DDP, CHANNEL_DHE3]
        type(power_ledger_t) :: ledger
        integer :: m
        ledger%title = trim(path)//suffix
        ledger%boundary = sqrt(control%edge)
        if (source_total(1) > 0) then
            do m = 1, size(absent)
                call ledger%set(absent(m), 0.0_dp, ORIGIN_NEGLECTED)
            end do
            call ledger%set(P_BEAM, o%power/1.0e6_dp, ORIGIN_GIVEN)
            call ledger%set(P_SHINE, o%lost(LOSS_SHINE)/1.0e6_dp, ORIGIN_GIVEN)
            call ledger%set(P_MISSED, o%lost(LOSS_BESIDE)/1.0e6_dp, ORIGIN_GIVEN)
            call ledger%set(P_FAST_BORN, born(1)/1.0e6_dp)
            call ledger%set(P_CHARGED, 0.0_dp, ORIGIN_NEGLECTED)
        else
            call ledger%set(P_FAST_BORN, 0.0_dp, ORIGIN_NEGLECTED)
            call ledger%set(P_CHARGED, born(1)/1.0e6_dp, ORIGIN_GIVEN)
        end if
        call ledger%set(P_PROMPT, o%lost(LOSS_PROMPT)/1.0e6_dp)
        call ledger%set(P_COLLISIONAL, o%lost(LOSS_ORBIT)/1.0e6_dp)
        call ledger%set(P_EXCHANGE, o%lost(LOSS_EXCHANGE)/1.0e6_dp, &
            merge(ORIGIN_CALCULATED, ORIGIN_NEGLECTED, allocated(exchange)))
        call ledger%set(P_TO_ELECTRONS, sum(o%electrons*o%volume)/1.0e6_dp)
        call ledger%set(P_TO_IONS, sum(o%ions*o%volume)/1.0e6_dp)
        call ledger%set(P_THERMALISED, sum(o%thermal*o%volume)/1.0e6_dp)
        call ledger%set(DW_FAST, o%stored/1.0e6_dp)
        call ledger%set(W_FAST, sum((o%parallel/2 + o%perpendicular)*o%volume)/1.0e6_dp)
        do m = 1, size(channel)
            if (source_total(1) > 0) call ledger%set(reaction(channel(m), PAIR_BEAM_TARGET), &
                sum(o%reactions(m, :)*o%volume))
        end do
        if (source_total(1) > 0 .and. nint(charge) == 1 .and. any(nint(mass) == [1, 2, 3])) &
            call ledger%set(flow(nint(mass), FLOW_INJECTED), born(2))
        call ledger%write(output_unit)
    end subroutine print_ledger

    ! a suffix before the extension
    pure function named(path, suffix) result(name)
        character(*), intent(in) :: path, suffix
        character(:), allocatable :: name
        integer :: dot
        dot = index(path, '.', back=.true.)
        if (dot <= index(path, '/', back=.true.)) dot = len_trim(path) + 1
        name = path(:dot - 1)//suffix//trim(path(dot:))
    end function named

    subroutine fail(message)
        character(*), intent(in) :: message
        write (error_unit, '(a)') 'alpha_orbits: '//message
        error stop 1
    end subroutine fail
end program alpha_orbits
