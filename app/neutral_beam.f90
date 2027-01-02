!> Deposition of a neutral beam in a nested equilibrium, power to electrons and ions, pressure,
!! driven current and torque of its fast ions (docs/neutral-beams.md).
!! Usage: neutral_beam INPUT, with INPUT a namelist &injection (doc/user/mhd/neutral-beams.md,
!! examples/neutral-beams).
program neutral_beam
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit, output_unit
    use milca_beam_duct, only: beam_duct_t, duct_frames, gas_cross_section, gas_births, line_to_coils
    use milca_coils_3d, only: coil_set_t, coil_set_read
    use milca_beam_source, only: beam_grid_t
    use milca_beam_stopping, only: beam_stopping_build
    use milca_edge_case, only: geometry_read, geometry_setup, wall_mesh => mesh
    use milca_fast_ions, only: fast_ion_profiles_t, fast_ion_write, LOSS_SHINE, LOSS_BESIDE
    use milca_flux_line, only: line_direction
    use milca_chart_file, only: chart_file_read
    use milca_flux_chart, only: flux_equilibrium_t
    use milca_neutral_beam
    use milca_power_ledger
    implicit none
    real(dp), parameter :: degree = acos(-1.0_dp)/180
    !> Accuracy of the stopping cross section, 10 to 15 % (Janev et al., Nucl. Fusion 29, 2125
    !> (1989), for the same data)
    real(dp), parameter :: stopping_error = 0.15_dp
    integer, parameter :: most = 1000, listed = 8
    character(15), parameter :: name(listed) = [character(15) :: 'shine-through', 'to electrons', &
        'to ions', 'fast ions', 'their energy', 'unshielded', 'driven current', 'torque']
    character(8), parameter :: unit(listed) = [character(8) :: 'of 1', 'MW', 'MW', '1e20', 'MJ', &
        'kA', 'kA', 'N m']
    character(1024) :: equilibrium = ''
    ! Table of the fast ions for the transport (docs/fast-ions.md), none if empty
    character(1024) :: profiles_file = ''
    ! Births for alpha_orbits, their number
    character(1024) :: births_file = ''
    integer :: markers = 10000
    ! Energy [keV], mass number, power [MW] and its shares at E, E/2 and E/3
    real(dp) :: energy = 0, mass = 2, power = 1, shares(3) = [1.0_dp, 0.0_dp, 0.0_dp]
    ! Launcher R [m], phi [deg], Z [m], angles [deg] and shape [m] of the beam as in ec_heating
    real(dp) :: launcher(3) = 0, toroidal_angle = 0, poloidal_angle = 0, radius = 0, focus = 0
    integer :: rings = 3, spokes = 8
    ! Grid of beamlets in place of radius, focus, rings and spokes: number of random lines, and
    ! horizontal and vertical size [m], focus [m] and divergence [deg]
    integer :: grid_lines = 0, seed = 1
    real(dp) :: grid_width(2) = 0, grid_focus(2) = 0, divergence(2) = 0
    ! Case with &geometry whose wall the beam meets, distance [m] from the launcher at which it
    ! enters the vessel, or -1 for a wall without an opening, and the power of each line on the
    ! wall for wall_heat
    character(1024) :: wall_file = '', loads_file = ''
    real(dp) :: port = -1
    ! Frames in the duct: distance [m] from the launcher along the axis, full width and height of the
    ! opening [m] and its centre. Gas: molecules [m^-3], linear between distances [m], and the ions
    ! that it makes, for alpha_orbits. Coils with the distance [m] that the beam should keep
    integer, parameter :: frames = 20
    real(dp) :: frame_at(frames) = -1, frame_size(2, frames) = 0, frame_centre(2, frames) = 0
    real(dp) :: gas_at(frames) = -1, gas_density(frames) = 0, clearance = 0
    character(1024) :: gas_births_file = '', coil_file = ''
    ! n_e [m^-3] and T_e [eV] at equidistant rho from 0 to 1, Zeff, charge of the impurity, mass
    ! number of the hydrogen ions
    real(dp) :: density(most) = -1, temperature(most) = -1, zeff = 1.5_dp, ion_mass = 2
    integer :: impurity = 6
    ! Relative errors of density, temperature and energy, error of Zeff
    real(dp) :: density_error = 0, temperature_error = 0, energy_error = 0, zeff_error = 0
    integer :: shells = 20, points = 100
    namelist /injection/ equilibrium, energy, mass, power, shares, launcher, toroidal_angle, &
        poloidal_angle, radius, focus, rings, spokes, density, temperature, zeff, ion_mass, &
        impurity, density_error, temperature_error, energy_error, zeff_error, shells, points, &
        profiles_file, births_file, markers, grid_lines, seed, grid_width, grid_focus, divergence, &
        wall_file, loads_file, port, frame_at, frame_size, frame_centre, gas_at, gas_density, &
        gas_births_file, coil_file, clearance
    class(flux_equilibrium_t), allocatable, target :: source
    type(beam_space_t) :: space
    type(beam_t) :: beam, whole
    type(beam_plasma_t) :: plasma
    type(beam_line_t), allocatable :: lines(:)
    type(beam_result_t) :: result, coarse
    type(beam_duct_t) :: duct
    real(dp), allocatable :: scraped(:)
    real(dp) :: passed(3), ionised = 0, sigma, slope
    real(dp) :: values(listed), numerical(listed), input(listed), model(listed)
    real(dp) :: slopes(listed, beam_inputs), lower(listed), errors(beam_inputs)
    character(1024) :: arg, reason
    logical :: axisymmetric
    real(dp) :: field
    integer :: io, status, i, n, nfp
    if (command_argument_count() /= 1) call fail('usage: neutral_beam INPUT')
    call get_command_argument(1, arg)
    open (newunit=io, file=trim(arg), status='old', action='read', iostat=status)
    if (status /= 0) call fail('cannot open '//trim(arg))
    read (io, nml=injection, iostat=status, iomsg=reason)
    if (status /= 0) call fail('namelist injection: '//trim(reason))
    close (io)
    n = count(density >= 0)
    if (n < 2 .or. count(temperature >= 0) /= n) &
        call fail('density and temperature need the same number of at least two values')
    if (.not. (energy > 0 .and. mass > 0 .and. power > 0 .and. min(rings, spokes) > 0)) &
        call fail('energy, mass, power, rings and spokes must be positive')
    if (abs(sum(shares) - 1) > 1.0e-3_dp .or. any(shares < 0)) call fail('shares must add up to 1')
    if (grid_lines < 0 .or. any(grid_width < 0) .or. any(divergence < 0)) call fail('negative grid')
    if (loads_file /= '' .and. wall_file == '') call fail('loads_file needs wall_file')
    if (shells < 2 .or. points < 4) call fail('shells or points too small')
    call beam_stopping_build(ion_mass, impurity, plasma%stopping, status)
    if (status /= 0) call fail('ion_mass or impurity without a cross section')
    if (zeff < 1 .or. zeff > plasma%stopping%largest) call fail('zeff out of range')
    if (energy/mass/3 < 10 .and. shares(3) > 0 .or. energy/mass < 10 .or. energy/mass > 1.0e4_dp) &
        print '(a)', '# energy per mass number outside 10 to 10^4 keV, the range of the cross section'
    call chart_file_read(trim(equilibrium), source, nfp, field, axisymmetric, status, reason)
    if (status /= 0) call fail(trim(equilibrium)//': '//trim(reason))
    plasma%rho = [(i/real(n - 1, dp), i=0, n - 1)]
    ! 1 eV keeps the logarithms finite at a cold edge
    plasma%density = max(density(:n), 1.0e10_dp)/1.0e20_dp
    plasma%temperature = max(temperature(:n), 1.0_dp)/1.0e3_dp
    plasma%zeff = zeff; plasma%ion = ion_mass
    beam = beam_t(energy, mass, power, shares/sum(shares), &
        [launcher(1)*cos(launcher(2)*degree), launcher(1)*sin(launcher(2)*degree), launcher(3)], &
        line_direction(launcher(2)*degree, toroidal_angle*degree, poloidal_angle*degree), radius, &
        focus, rings, spokes, beam_grid_t(grid_lines, seed, grid_width, grid_focus, &
        divergence*degree))
    if (wall_file /= '') call read_wall()
    call read_duct()
    call beam_space_build(source, merge(1, nfp, axisymmetric), field, shells, &
        space, status, axisymmetric)
    if (status /= 0) call fail('surface averages')
    call beam_lines(space, beam, points/2, lines)
    if (wall_file /= '') call find_wall()
    call duct_frames(duct, whole, lines, scraped, ionised)
    call report_duct()
    call beam_heat(space, lines, beam, plasma, result)
    if (loads_file /= '') call write_loads()
    if (profiles_file /= '') then
        call fast_ion_write(beam_profiles(space, beam, plasma, result), trim(profiles_file), status)
        if (status /= 0) call fail('cannot write '//trim(profiles_file))
    end if
    if (births_file /= '') call write_births()
    beam%rings = max(rings - 1, 1); beam%grid%lines = (grid_lines + 1)/2
    call beam_lines(space, beam, max(points/4, 2), lines)
    if (wall_file /= '') call find_wall()
    call duct_frames(duct, whole, lines, scraped, ionised)
    call beam_heat(space, lines, beam, plasma, coarse)
    if (result%missed >= 1 .and. wall_file == '') call fail('the beam misses the plasma')
    if (result%missed > 0) print '(a, f7.4)', '# share of the power that misses the plasma', &
        result%missed
    call summary(result, values, slopes)
    call summary(coarse, numerical)
    numerical = abs(values - numerical)
    errors = [density_error, temperature_error, zeff_error, energy_error, 0.0_dp]
    input = norm2(slopes*spread(errors, 1, listed), 2)
    ! Stopping, energy that the ions keep, ions born on trapped orbits
    lower = 0; lower(3) = result%thermal; lower(5) = values(5)*result%thermal &
        /max(values(2) + values(3), tiny(1.0_dp))
    lower(6) = (1 - result%passing/sign(max(abs(sum(result%shell(BEAM_CURRENT, :))), &
        tiny(1.0_dp)), sum(result%shell(BEAM_CURRENT, :))))*values(6)
    lower(7) = values(7) - result%passing/1.0e3_dp
    model = hypot(slopes(:, 5)*stopping_error, lower)
    print '(a)', '#                              value   numerical       input       model'
    do i = 1, merge(listed, listed - 1, axisymmetric)
        print '(a, a8, es14.4, 3es12.2)', name(i), unit(i), values(i), numerical(i), input(i), &
            model(i)
    end do
    print '(a, 2f8.4)', '# mean pitch v.B/(v B) of the births, share of them on trapped orbits', &
        result%pitch, result%trapped
    print '(a)', '# left out: orbits, prompt losses and charge exchange of the fast ions, see alpha_orbits'
    print '(a)', '#    rho  births [1/(m^3 s)] electrons [W/m^3] ions [W/m^3]  p_par [Pa]'// &
        '   p_perp [Pa]  current [A/m^2] torque [N/m^2]'
    do i = 1, shells
        associate (o => result%shell(:, i), v => space%volume(i))
            print '(f8.4, 7es15.5)', (i - 0.5_dp)/shells, o(BEAM_BIRTH)*1.0e20_dp/v, &
                o(BEAM_ELECTRONS:BEAM_IONS)*1.0e6_dp/v, &
                o(BEAM_PARALLEL:BEAM_PERPENDICULAR)*1.0e6_dp/v, &
                o(BEAM_CURRENT)*sqrt(space%surface(i)%b2)/space%flux(i), &
                merge(o(BEAM_TORQUE)/v, 0.0_dp, axisymmetric)
        end associate
    end do
    call print_ledger()
contains
    subroutine summary(r, v, d)
        type(beam_result_t), intent(in) :: r
        real(dp), intent(out) :: v(listed)
        real(dp), intent(out), optional :: d(listed, beam_inputs)
        integer :: k
        v = totals(r%shell); v(1) = r%shine
        if (.not. present(d)) return
        do k = 1, beam_inputs
            d(:, k) = totals(r%derivative(:, :, k)); d(1, k) = r%dshine(k)
        end do
    end subroutine summary

    subroutine print_ledger()
        !! Steady beam. Power to fast ions: what neither crosses nor misses the plasma. The power
        !! to electrons and ions comes from the births in the shells, so the fast balance tests
        !! the deposition. It contains the 3 T/2 that an ion keeps when it is thermal.
        integer, parameter :: absent(*) = [P_ELECTRON_CYCLOTRON, P_ION_CYCLOTRON, P_OTHER, &
            P_UNABSORBED, P_DIRECT, P_CHARGED, P_PROMPT, P_COLLISIONAL, P_EXCHANGE, P_THERMALISED]
        type(power_ledger_t) :: ledger
        integer :: k
        ledger%title = trim(arg)
        do k = 1, size(absent)
            call ledger%set(absent(k), 0.0_dp, ORIGIN_NEGLECTED)
        end do
        call ledger%set(DW_FAST, 0.0_dp, ORIGIN_GIVEN)
        call ledger%set(P_BEAM, power, ORIGIN_GIVEN)
        call ledger%set(P_SHINE, beam%power*result%shine)
        ! the gas of the duct keeps its part of the beam away from the plasma
        call ledger%set(P_MISSED, beam%power*result%missed + power - beam%power)
        call ledger%set(P_FAST_BORN, beam%power*(1 - result%shine - result%missed), ORIGIN_REMAINDER)
        call ledger%set(P_TO_ELECTRONS, values(2)); call ledger%set(P_TO_IONS, values(3))
        call ledger%set(W_FAST, values(5))
        if (any(nint(mass) == [1, 2, 3])) call ledger%set(particle(nint(mass), FLOW_INJECTED), &
            1.0e20_dp*sum(result%shell(BEAM_BIRTH, :)))
        call ledger%write(output_unit)
    end subroutine print_ledger

    pure function totals(s) result(v)
        real(dp), intent(in) :: s(:, :)
        real(dp) :: v(listed), t(BEAM_QUANTITIES)
        t = sum(s, 2)
        v = [0.0_dp, t(BEAM_ELECTRONS), t(BEAM_IONS), t(BEAM_FAST), t(BEAM_PARALLEL)/2 &
            + t(BEAM_PERPENDICULAR), t(BEAM_UNSHIELDED)/1.0e3_dp, t(BEAM_CURRENT)/1.0e3_dp, &
            t(BEAM_TORQUE)]
    end function totals

    subroutine write_births()
        real(dp), allocatable :: x(:, :), v(:, :), weight(:)
        call beam_births(space, lines, beam, plasma, markers, x, v, weight, status)
        if (status /= 0) call fail('no births')
        call write_ions(births_file, x, v, weight, beam_profiles(space, beam, plasma, result))
    end subroutine write_births

    subroutine write_ions(path, x, v, weight, o)
        character(*), intent(in) :: path
        real(dp), intent(in) :: x(:, :), v(:, :), weight(:)
        type(fast_ion_profiles_t), intent(in) :: o
        integer :: k
        open (newunit=io, file=trim(path), status='replace', iostat=status)
        if (status /= 0) call fail('cannot write '//trim(path))
        write (io, '(a, es23.15, a, es23.15)') '# source_W,', o%power, ',source_per_s,', o%source
        write (io, '(a, es23.15, a, es23.15)') '# lost_shine_W,', o%lost(LOSS_SHINE), ',per_s,', &
            o%escaped(LOSS_SHINE)
        write (io, '(a, es23.15, a, es23.15)') '# lost_beside_W,', o%lost(LOSS_BESIDE), ',per_s,', &
            o%escaped(LOSS_BESIDE)
        write (io, '(a)') 'x_m,y_m,z_m,vx_m_s,vy_m_s,vz_m_s,ions_per_s'
        do k = 1, size(weight)
            write (io, '(*(es23.15, :, ","))') x(:, k), v(:, k), weight(k)
        end do
        close (io)
    end subroutine write_ions

    subroutine read_duct()
        !! Takes the atoms that the gas ionises out of the beam
        integer :: m
        m = count(frame_at >= 0)
        duct%frame = frame_at(:m); duct%half = frame_size(:, :m)/2; duct%centre = frame_centre(:, :m)
        if (any(duct%frame(2:) <= duct%frame(:m - 1)) .or. any(duct%half <= 0)) &
            call fail('frame_at must increase and frame_size be positive')
        m = count(gas_at >= 0)
        duct%at = gas_at(:m); duct%gas = gas_density(:m)
        if (m == 1 .or. any(duct%at(2:) <= duct%at(:m - 1)) .or. any(duct%gas < 0)) &
            call fail('gas_at must increase and gas_density be positive')
        if (gas_births_file /= '' .and. .not. duct%column(huge(1.0_dp)) > 0) call fail('no gas')
        do i = 1, 3
            call gas_cross_section(energy/i/mass, sigma, slope)
            passed(i) = beam%share(i)*exp(-sigma*duct%column(huge(1.0_dp)))
        end do
        whole = beam
        beam%power = power*sum(passed); beam%share = passed/sum(passed)
    end subroutine read_duct

    subroutine write_gas_births()
        real(dp), allocatable :: x(:, :), v(:, :), weight(:)
        type(fast_ion_profiles_t) :: o
        call gas_births(duct, whole, lines, markers, x, v, weight)
        o%power = 1.0e6_dp*power*ionised; o%source = sum(weight)
        call write_ions(gas_births_file, x, v, weight, o)
    end subroutine write_gas_births

    subroutine report_duct()
        type(coil_set_t) :: coils
        real(dp) :: least, far, close
        do i = 1, size(lines)
            if (.not. lines(i)%stopped < huge(1.0_dp) .or. .not. allocated(lines(i)%way)) cycle
            if (lines(i)%way(0) < lines(i)%stopped) call fail('a frame stands in the plasma')
        end do
        if (size(duct%frame) + size(duct%at) > 0) then
            print '(a, es11.4, a)', '# duct: ', power*ionised, ' MW ionised by the gas'
            do i = 1, size(scraped)
                print '(a, f7.3, a, es11.4, a)', '# duct: frame at ', duct%frame(i), ' m stops ', &
                    power*scraped(i), ' MW'
            end do
            print '(a, es11.4, a)', '# duct: ', power*(1 - ionised - sum(scraped)), ' MW leave it'
        end if
        if (gas_births_file /= '') call write_gas_births()
        if (coil_file == '') return
        call coil_set_read(coils, trim(coil_file), status)
        if (status /= 0) call fail('cannot read '//trim(coil_file))
        least = huge(1.0_dp); close = 0
        !$omp parallel do private(far) reduction(min:least) reduction(+:close)
        do i = 1, size(lines)
            if (lines(i)%stopped < huge(1.0_dp) .or. .not. lines(i)%weight > 0) cycle
            ! up to the wall or the last point in the plasma
            far = 2*norm2(beam%position)
            if (lines(i)%inside) far = lines(i)%way(ubound(lines(i)%way, 1))
            if (lines(i)%triangle > 0) far = lines(i)%wall
            far = line_to_coils(coils, lines(i)%origin, lines(i)%along, far)
            least = min(least, far)
            if (far < clearance) close = close + lines(i)%weight
        end do
        !$omp end parallel do
        print '(a, f8.4, a, es10.3, a, f7.4, a)', '# coils: closest line ', least, &
            ' m from the filaments, ', close, ' of the power closer than ', clearance, ' m'
    end subroutine report_duct

    subroutine read_wall()
        open (newunit=io, file=trim(wall_file), status='old', action='read', iostat=status)
        if (status /= 0) call fail('cannot open '//trim(wall_file))
        call geometry_read(io, status, reason)
        if (status /= 0) call fail('namelist geometry: '//trim(reason))
        close (io)
        call geometry_setup(trim(wall_file))
    end subroutine read_wall

    subroutine find_wall()
        call beam_walls(space, wall_mesh, port, lines, status)
        if (status > 0) call fail('the plasma begins before port or reaches beyond the wall')
    end subroutine find_wall

    ! Power of each line on the wall, and its derivatives in the inputs of beam_heat
    subroutine write_loads()
        integer :: k
        open (newunit=io, file=trim(loads_file), status='replace', iostat=status)
        if (status /= 0) call fail('cannot write '//trim(loads_file))
        write (io, '(a)') 'triangle,x_m,y_m,z_m,power_W,ln_density,ln_temperature,zeff,'// &
            'ln_energy,ln_stopping'
        do k = 1, size(lines)
            associate (o => lines(k))
                ! what a frame stops reaches neither the wall nor the space beside it
                if (.not. o%weight > 0 .or. o%stopped < huge(1.0_dp)) cycle
                write (io, '(i0, *(:, ",", es15.7))') o%triangle, o%origin + merge(o%wall, 0.0_dp, &
                    o%triangle > 0)*o%along, 1.0e6_dp*beam%power*result%behind(:, k)
            end associate
        end do
        close (io)
    end subroutine write_loads

    subroutine fail(message)
        character(*), intent(in) :: message
        write (error_unit, '(a)') 'neutral_beam: '//message
        error stop 1
    end subroutine fail
end program neutral_beam
