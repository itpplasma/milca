!> Can the device be built around this plasma? Radial build and stresses (docs/coil-stress.md),
!! limits of the superconductor (docs/magnets.md), pulse, power, mass and cost (docs/power-plant.md),
!! breeding and neutrons at the coils (docs/shield.md).
!! Usage: device_engineering INPUT, with any number of namelists &radial_build, &coil_stress, &magnet,
!! &pulse, &core_mass, &neutrons and &plant in INPUT (doc/user/device-engineering.md, examples/engineering).
program device_engineering
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit, iostat_end
    use milca_coils_3d, only: coil_set_t, coil_mu0
    use milca_makegrid_circuits, only: makegrid_circuits_read
    use milca_conductor_field
    use milca_superconductor
    use milca_coil_stress
    use milca_power_ledger, only: reaction_energy, neutron_energy, CHANNEL_DT
    use milca_power_plant
    use milca_neutron_shield
    use milca_pulse_length
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    integer, parameter :: most = 64
    character(1024) :: path, reason
    integer :: io, status, count_
    ! Field [T] at the radius [m], mean along the circle around the torus
    character(64) :: title
    real(dp) :: field, major_radius
    ! Tokamak: number of coils, radii of the centres of the inner and the outer legs [m]
    integer :: coils
    real(dp) :: inner_radius, outer_radius
    ! Any coils: MAKEGRID file, factor of its lengths, current of a turn per circuit [A] (0 takes
    ! those of the file as they are, rescaled to field)
    character(1024) :: coils_file
    real(dp) :: scale, circuit_current(most)
    ! Winding pack of one coil: along the radius and along the torus [m]
    real(dp) :: depth, width
    ! Superconductor: NbTi, Nb3Sn or REBCO, its temperature [K] and strain, share of the winding
    ! pack that it fills without copper (REBCO: whole tapes)
    character(8) :: conductor
    real(dp) :: temperature, strain, share
    ! Critical current density [A/m^2] measured on the own strand or tape at 4.2 K: NbTi 5 T, Nb3Sn
    ! 12 T and strain -0.25 %, REBCO 19 T across the tape (needed there, else optional)
    real(dp) :: measured_density
    ! Tape: exponent of the field, slope of the exponential in temperature [K]
    real(dp) :: tape_exponent, tape_slope
    ! Conductor alone, without the geometry of a coil: field at it [T] and current density [A/m^2]
    ! of the area that share refers to
    real(dp) :: given_field, given_density
    ! Relative errors of the field on axis and of the lengths of the winding pack
    real(dp) :: field_error, size_error
    ! Radial build of a tokamak in its midplane [m], from the axis of the torus: solenoid, gap,
    ! toroidal field coil, gaps, vessel, shield, blanket, first wall, scrape-off layer, plasma
    real(dp) :: minor_radius, scrape_off, first_wall, blanket, shield, vessel, gaps, coil_case, nose, &
        solenoid_gap, solenoid, solenoid_field, solenoid_steel
    ! Inner leg of a tokamak: radii of the inner face of the case, of the winding pack and of the
    ! outer face [m], share of the circumference that the sides of the case fill beside the pack
    real(dp) :: radii(4), side_case
    ! Stiffness of the steel, of the pack across and along the conductor [Pa], Poisson's ratio,
    ! share of the vertical force on the inner leg, allowed Tresca stress [Pa]
    real(dp) :: steel_modulus, pack_modulus(2), poisson, inner_share, allowed_stress
    ! Mass of coils and support [kg], density [kg/m^3]
    real(dp) :: structure_mass, structure_density
    ! Pulse of a tokamak: elongation, current [A], part of it that the voltage drives, l_i, Ejima's
    ! coefficient, beta_p, flux of the solenoid and flux lost to breakdown, heating and the end of the pulse [Wb]
    real(dp) :: elongation, current, inductive_share, internal_inductance, ejima, beta_poloidal, flux_swing, &
        lost_flux
    ! Voltage of the flat top [V], or the plasma that gives it: T_e [eV] and n_e [m^-3] on the axis and
    ! at the edge, exponents of their profiles, effective charge, safety factor at the edge
    real(dp) :: loop_volts, temperature_axis, density_axis, temperature_edge, density_edge, peaking(2), zeff, q_edge
    ! Relative errors of the given voltage or of temperature, density, exponents of the profiles and zeff
    real(dp) :: volts_error, temperature_error, density_error, peaking_error, zeff_error
    ! Shells around the plasma from inside: half axes of the inner face of the first [m], thickness inside,
    ! outside and above [m], density [kg/m^3], names. Coils and supports [kg]
    integer, parameter :: shells = 12
    real(dp) :: half_axes(2), inside(shells), outside(shells), above(shells), density(shells), coil_mass
    character(32) :: names(shells)
    ! Power [MW] with the names of the power account (docs/power-ledger.md), plug efficiencies of the
    ! heating in this order, other consumers and heat in the cold parts [MW]
    real(dp) :: p_fusion, p_neutron, p_charged, p_beam, p_electron_cyclotron, p_ion_cyclotron, p_lower_hybrid, &
        p_other, plug_efficiency(5), p_base, p_cold, cold_temperature, carnot_share
    real(dp) :: multiplication, pump_share, pump_efficiency, efficiency
    ! Burn and dwell time [s], share of the year at full power, stage of the technology: first, tenth or
    ! mature, yearly interest, years of construction and of operation
    real(dp) :: burn_time, dwell_time, availability, interest, construction_years, life_years
    character(8) :: maturity
    ! Names of blanket and shield, thicknesses in front of the coil [m], share of the neutrons whose wall
    ! has a blanket, load of the wall in front of the coil [W/m^2], area of this wall [m^2], years at full
    ! power, highest fluence [1/m^2] and heat [W/m^3] of the conductor
    character(16) :: blanket_name, shield_name
    real(dp) :: blanket_thickness, shield_thickness, coverage, wall_load, wall_area, full_power_years, &
        highest_fluence, highest_heat
    namelist /neutrons/ title, blanket_name, shield_name, blanket_thickness, shield_thickness, coverage, &
        wall_load, wall_area, full_power_years, highest_fluence, highest_heat, p_fusion
    namelist /pulse/ title, major_radius, minor_radius, elongation, current, inductive_share, &
        internal_inductance, ejima, beta_poloidal, flux_swing, lost_flux, loop_volts, temperature_axis, &
        density_axis, temperature_edge, density_edge, peaking, zeff, q_edge, &
        volts_error, temperature_error, density_error, peaking_error, zeff_error
    namelist /core_mass/ title, major_radius, half_axes, inside, outside, above, density, names, coil_mass
    namelist /plant/ title, p_fusion, p_neutron, p_charged, p_beam, p_electron_cyclotron, &
        p_ion_cyclotron, p_lower_hybrid, p_other, plug_efficiency, p_base, p_cold, cold_temperature, &
        carnot_share, multiplication, pump_share, pump_efficiency, efficiency, burn_time, dwell_time, &
        availability, interest, construction_years, life_years, maturity
    namelist /radial_build/ title, field, major_radius, minor_radius, scrape_off, first_wall, blanket, &
        shield, vessel, gaps, coil_case, depth, nose, solenoid_gap, solenoid, solenoid_field, solenoid_steel
    namelist /coil_stress/ title, field, major_radius, coils, radii, outer_radius, side_case, steel_modulus, &
        pack_modulus, poisson, inner_share, allowed_stress, coils_file, scale, circuit_current, depth, width, &
        structure_mass, structure_density
    namelist /magnet/ title, field, major_radius, coils, inner_radius, outer_radius, coils_file, scale, &
        circuit_current, depth, width, conductor, temperature, strain, share, measured_density, &
        tape_exponent, tape_slope, field_error, size_error, given_field, given_density
    if (command_argument_count() /= 1) call fail('usage: device_engineering INPUT')
    call get_command_argument(1, path)
    open (newunit=io, file=trim(path), status='old', action='read', iostat=status)
    if (status /= 0) call fail('cannot open '//trim(path))
    count_ = 0
    do
        call defaults
        read (io, nml=radial_build, iostat=status, iomsg=reason)
        if (ended('radial_build')) exit
        call build
    end do
    do
        call defaults
        read (io, nml=coil_stress, iostat=status, iomsg=reason)
        if (ended('coil_stress')) exit
        if (coils_file /= '') then
            call any_stress
        else
            call leg_stress
        end if
    end do
    do
        call defaults
        read (io, nml=magnet, iostat=status, iomsg=reason)
        if (ended('magnet')) exit
        call coil_limits
    end do
    do
        call defaults
        read (io, nml=pulse, iostat=status, iomsg=reason)
        if (ended('pulse')) exit
        call pulse_flux_swing
    end do
    do
        call defaults
        read (io, nml=core_mass, iostat=status, iomsg=reason)
        if (ended('core_mass')) exit
        call masses
    end do
    do
        call defaults
        read (io, nml=neutrons, iostat=status, iomsg=reason)
        if (ended('neutrons')) exit
        call neutron_limits
    end do
    do
        call defaults
        read (io, nml=plant, iostat=status, iomsg=reason)
        if (ended('plant')) exit
        call plant_power
    end do
    if (count_ == 0) call fail('no namelist in '//trim(path))
contains
    logical function ended(name)
        character(*), intent(in) :: name
        ended = status == iostat_end
        if (ended) rewind (io)
        if (status > 0) call fail('namelist '//name//': '//trim(reason))
        if (.not. ended) count_ = count_ + 1
    end function ended

    subroutine defaults
        title = ''; field = 0; major_radius = 0; coils = 0; inner_radius = 0; outer_radius = 0
        coils_file = ''; scale = 1; circuit_current = 0; depth = 0; width = 0
        conductor = ''; temperature = 4.5_dp; strain = 0; share = 0
        measured_density = 0; tape_exponent = 0.65_dp; tape_slope = 25
        field_error = 0; size_error = 0; given_field = 0; given_density = 0
        minor_radius = 0; scrape_off = 0.15_dp; first_wall = 0; blanket = 0; shield = 0; vessel = 0
        gaps = 0; coil_case = 0; nose = 0; solenoid_gap = 0; solenoid = 0; solenoid_field = 0
        solenoid_steel = 0.5_dp; radii = 0; side_case = 0; steel_modulus = 2.05e11_dp
        pack_modulus = [4.0e10_dp, 1.0e11_dp]; poisson = 0.3_dp; inner_share = 0.5_dp; allowed_stress = 6.67e8_dp
        structure_mass = 0; structure_density = 7900
        elongation = 1; current = 0; inductive_share = 1; internal_inductance = 0.85_dp; ejima = 0.45_dp
        beta_poloidal = 0; flux_swing = 0; lost_flux = 30; loop_volts = 0; temperature_axis = 0; density_axis = 0
        temperature_edge = 100; density_edge = 1.0e19_dp; peaking = 1; zeff = 1.5_dp; q_edge = 3
        volts_error = 0.05_dp; temperature_error = 0.1_dp; density_error = 0.1_dp; peaking_error = 0.2_dp; zeff_error = 0.2_dp
        blanket_name = ''; shield_name = ''; blanket_thickness = 0; shield_thickness = 0; coverage = 1
        wall_load = 0; wall_area = 0; full_power_years = 0; highest_fluence = 1.0e23_dp; highest_heat = 2.0e3_dp
        half_axes = 0; inside = 0; outside = 0; above = 0; density = 0; names = ''; coil_mass = 0
        p_fusion = 0; p_neutron = 0; p_charged = 0; p_beam = 0; p_electron_cyclotron = 0; p_ion_cyclotron = 0
        p_lower_hybrid = 0; p_other = 0; plug_efficiency = 0.4_dp; p_base = 0; p_cold = 0
        cold_temperature = 4.5_dp; carnot_share = 0.25_dp; multiplication = 1.2_dp; pump_share = 0
        pump_efficiency = 0.85_dp; efficiency = 0; burn_time = 0; dwell_time = 0; availability = 0.75_dp
        interest = 0.07_dp; construction_years = 7; life_years = 35; maturity = 'tenth'
    end subroutine defaults

    subroutine coil_limits
        type(peak_field_t) :: peak
        real(dp) :: current, slope(2), density, error, bend, model
        print '(a)', '# '//trim(title)
        if (given_field > 0) then
            call superconductor_limits(given_field, field_error*given_field, given_density)
            return
        end if
        if (.not. min(depth, width) > 0) call fail('depth and width of the winding pack are needed')
        if (coils_file /= '') then
            call any_coils(peak, current, model)
        else
            if (.not. (min(field, major_radius, inner_radius) > 0 .and. outer_radius > major_radius &
                .and. coils > 2)) &
                call fail('field, major_radius, coils, inner_radius and outer_radius are needed')
            if (width > 2*(inner_radius - depth/2)*tan(pi/coils)) &
                call fail('the winding packs overlap at the inner leg')
            current = 2*pi*major_radius*field/(coil_mu0*coils)
            call leg_peak_field(coils, inner_radius, outer_radius, depth, width, current, peak)
            call row('axisymmetric field at the winding pack [T]', field*major_radius/(inner_radius + depth/2), 0.0_dp)
            slope = peak%slope(3:4)
            ! Bends at the ends of the legs, racetrack and D-shaped coils
            model = 1.5e-2_dp
        end if
        if (coils_file /= '') slope = peak%slope(1:2)
        bend = max(depth, width)*peak%curvature
        if (bend > 0.3_dp) print '(a, f5.2, a)', 'OUTSIDE OF THE CHECKED RANGE: section over radius of curvature', bend, &
            ', checked up to 0.3, wider error'
        error = norm2([model, field_error, size_error*(slope(1)*depth + slope(2)*width)/peak%field])
        call row('largest field at the conductor [T]', peak%field, error)
        call row('over the field on the axis', peak%field/field, error)
        call row('current of one coil [MA]', current/1e6_dp, field_error)
        density = current/(depth*width)
        call row('current density of the winding pack [A/mm^2]', density/1e6_dp, norm2([field_error, 2*size_error]))
        print '(2x, a, f7.3, a, f7.3)', 'd ln field/d ln depth ', slope(1)*depth/peak%field, ', d ln width ', &
            slope(2)*width/peak%field
        if (conductor /= '') call superconductor_limits(peak%field, error*peak%field, density)
    end subroutine coil_limits

    !> Radii from the plasma inward, what is left for the solenoid and its flux
    subroutine build
        real(dp) :: r, bore, flux, stresses(3, 2, 1), strain
        type(layered_cylinder_t) :: c
        if (.not. (major_radius > minor_radius .and. minor_radius > 0)) &
            call fail('major_radius and minor_radius are needed')
        print '(a)', '# '//trim(title)
        r = major_radius - minor_radius
        print '(2x, a44, f9.3)', 'inner edge of the plasma [m]                ', r
        call layer('scrape-off layer', scrape_off, r)
        call layer('first wall', first_wall, r)
        call layer('blanket', blanket, r)
        call layer('shield', shield, r)
        call layer('vacuum vessel', vessel, r)
        call layer('gaps and thermal shields', gaps, r)
        call layer('front of the coil case', coil_case, r)
        if (field > 0) print '(2x, a44, f9.3)', 'axisymmetric field there [T]                ', field*major_radius/r
        call layer('winding pack', depth, r)
        call layer('nose of the coil case', nose, r)
        call layer('gap to the solenoid', solenoid_gap, r)
        bore = r - solenoid
        if (bore < 0 .or. r < 0) then
            print '(a)', 'DOES NOT FIT: the build passes the axis of the torus'
            return
        end if
        if (.not. solenoid > 0) return
        call layer('solenoid', solenoid, r)
        if (.not. solenoid_field > 0) return
        flux = pi*solenoid_field*(r**2 + r*solenoid + solenoid**2/3)
        ! Field of a long solenoid: a stack as tall as four outer diameters has 3 % less in its middle
        call row('flux swing of the solenoid, both signs [V s]', 2*flux, 0.05_dp)
        c = layered_cylinder_t([r, r + solenoid], [steel_modulus], [steel_modulus], [poisson], &
            reshape(solenoid_load(solenoid_field, r, r + solenoid), [3, 1]), 0.0_dp)
        call layered_cylinder(c, stresses, strain, status)
        if (status /= 0) call fail('stress of the solenoid')
        call row('hoop stress of the steel, solenoid [MPa]', stresses(2, 1, 1)/solenoid_steel/1e6_dp, 0.15_dp)
    end subroutine build

    !> One layer further inward
    subroutine layer(name, thickness, r)
        character(*), intent(in) :: name
        real(dp), intent(in) :: thickness
        real(dp), intent(inout) :: r
        character(44) :: label
        r = r - thickness
        label = name
        if (thickness > 0) print '(2x, a44, f9.3, a, f7.3)', label, r, '   thickness', thickness
    end subroutine layer

    !> Inner legs wedged into a vault: nose, winding pack between the sides of the cases, front
    subroutine leg_stress
        type(layered_cylinder_t) :: c, d
        type(d_coil_t) :: shape
        real(dp) :: s(3, 2, 3), ds(3, 2, 3), strain, current, density, across, along, tresca(2), middle, &
            vertical, hoop, sensitivity(3)
        integer :: i
        if (.not. (min(field, major_radius, radii(1)) > 0 .and. coils > 2 .and. outer_radius > major_radius)) &
            call fail('field, major_radius, coils, radii and outer_radius are needed')
        print '(a)', '# '//trim(title)
        current = 2*pi*major_radius*field/coil_mu0
        density = current/(pi*(radii(3)**2 - radii(2)**2))
        middle = (radii(2) + radii(3))/2
        call d_coil(middle, outer_radius, field*major_radius, shape)
        vertical = shape%force/coils
        across = 1/(side_case/steel_modulus + (1 - side_case)/pack_modulus(1))
        along = side_case*steel_modulus + (1 - side_case)*pack_modulus(2)
        c = layered_cylinder_t([radii(1), radii(2), radii(3), radii(4)], [steel_modulus, across, steel_modulus], &
            [steel_modulus, along, steel_modulus], [poisson, poisson, poisson], &
            reshape([0.0_dp, 0.0_dp, 0.0_dp, toroidal_load(density, radii(2), 0.0_dp), 0.0_dp, 0.0_dp, 0.0_dp], [3, 3]), &
            inner_share*shape%force)
        d = c
        ! Change of the field by one: forces grow with its square
        d%r = 0; d%plane = 0; d%axial = 0; d%nu = 0; d%load = 2*c%load; d%force = 2*c%force
        call layered_cylinder(c, s, strain, status, d, ds)
        if (status /= 0) call fail('radii must grow')
        call intensity(s, ds, tresca(1), sensitivity(1))
        d%load = 0; d%force = 0; d%plane(2) = across*(1 - side_case)*across/pack_modulus(1)
        d%axial(2) = (1 - side_case)*pack_modulus(2)
        call layered_cylinder(c, s, strain, status, d, ds)
        call intensity(s, ds, tresca(2), sensitivity(2))
        ! Nose thicker by its own thickness, towards the axis of the torus
        d%plane = 0; d%axial = 0; d%r(1) = -(radii(2) - radii(1))
        call layered_cylinder(c, s, strain, status, d, ds)
        call intensity(s, ds, tresca(2), sensitivity(3))
        call row('current of one coil [MA]', current/coils/1e6_dp, field_error)
        ! The layers share the hoop force of the load, which pushes all coils together with 2 pi times it
        hoop = hoop_force(c%load(:, 2), radii(2), radii(3))
        call row('centring force per length of a leg [MN/m]', -2*pi*hoop/coils/1e6_dp, 0.02_dp)
        call row('centring force of a coil [MN]', -2*pi*hoop/coils*2*shape%leg/1e6_dp, 0.05_dp)
        call row('vertical force on half a coil [MN]', vertical/1e6_dp, 0.03_dp)
        call row('stored energy of all coils [GJ]', shape%energy/1e9_dp, 0.05_dp)
        call row('half height of a coil [m]', shape%height, 0.05_dp)
        call row('toroidal force in the vault [MN/m]', hoop/1e6_dp, 0.02_dp)
        ! Integral of the hoop stress over a layer, from the balance of forces along the radius
        hoop = (radii(3)*s(1, 2, 2) - radii(2)*s(1, 1, 2))/hoop + 1
        call row('share of the winding pack in it', hoop, 0.15_dp)
        do i = 1, 3
            print '(2x, a, 3(a, f8.1), a)', merge('nose, inside ', merge('pack, inside ', 'front, inside', i == 2), i == 1), &
                '  radial', s(1, 1, i)/1e6_dp, '  toroidal', s(2, 1, i)/1e6_dp, '  vertical', s(3, 1, i)/1e6_dp, ' MPa'
        end do
        call row('largest Tresca stress of the case [MPa]', tresca(1)/1e6_dp, 0.15_dp)
        call row('over the allowed stress', tresca(1)/allowed_stress, 0.15_dp)
        print '(2x, a, 3(a, f6.2))', 'd ln stress/d ln', '  field', sensitivity(1), ',  stiffness of the pack', &
            sensitivity(2), ',  thickness of the nose', sensitivity(3)
        call minimum_mass(shape%energy)
    end subroutine leg_stress

    !> Largest difference of the principal stresses at the inner side of the nose, logarithmic slope
    subroutine intensity(s, ds, tresca, slope)
        real(dp), intent(in) :: s(:, :, :), ds(:, :, :)
        real(dp), intent(out) :: tresca, slope
        integer :: high, low
        high = maxloc(s(:, 1, 1), dim=1); low = minloc(s(:, 1, 1), dim=1)
        tresca = s(high, 1, 1) - s(low, 1, 1)
        slope = (ds(high, 1, 1) - ds(low, 1, 1))/tresca
    end subroutine intensity

    !> Energy of coils of any shape
    subroutine any_stress
        type(coil_set_t) :: set
        real(dp), allocatable :: amperes(:)
        real(dp) :: energy, error
        if (.not. min(depth, width) > 0) call fail('depth and width of the winding pack are needed')
        print '(a)', '# '//trim(title)
        call read_coils(set, amperes)
        call line_energy(set%a, set%first, amperes, depth, width, energy, error)
        call row('mean field at major_radius [T]', field, field_error)
        call row('stored energy of all coils [GJ]', energy/1e9_dp, norm2([error, 2*field_error]))
        call minimum_mass(energy)
    end subroutine any_stress

    !> Virial theorem: the principal stresses, summed and integrated over the structure, give the
    !! stored energy. Tension in one direction at the allowed stress needs this mass.
    subroutine minimum_mass(energy)
        real(dp), intent(in) :: energy
        call row('mass in pure tension, allowed stress [t]', structure_density*energy/allowed_stress/1e3_dp, 0.05_dp)
        if (structure_mass > 0) then
            call row('sum of principal stresses, mean [MPa]', structure_density*energy/structure_mass/1e6_dp, 0.05_dp)
            call row('given mass over that in pure tension', structure_mass*allowed_stress/(structure_density*energy), 0.05_dp)
        end if
    end subroutine minimum_mass

    !> Coils of the file with the current of each [A], scaled to field at major_radius if given
    subroutine read_coils(set, amperes)
        type(coil_set_t), intent(out) :: set
        real(dp), allocatable, intent(out) :: amperes(:)
        real(dp), allocatable :: turns(:)
        integer, allocatable :: circuit(:)
        real(dp) :: mean, linked
        integer :: circuits, k
        call makegrid_circuits_read(trim(coils_file), set, circuit, turns, circuits, status)
        if (status /= 0) call fail('cannot read '//trim(coils_file))
        if (circuits > most) call fail('too many circuits')
        set%a = scale*set%a; set%l = scale*set%l
        amperes = turns
        if (any(abs(circuit_current) > 0)) amperes = turns*circuit_current(circuit)
        ! Ampere's law on the circle of radius R in the midplane: a coil links it if its line turns
        ! once around it
        linked = 0
        do k = 1, set%ncoil
            linked = linked + amperes(k)*nint(turns_around(set, k))
        end do
        mean = coil_mu0*abs(linked)/(2*pi*major_radius)
        if (.not. (major_radius > 0 .and. mean > 0)) call fail('no coil around the circle of major_radius')
        if (field > 0) amperes = amperes*field/mean
        if (.not. field > 0) field = mean
    end subroutine read_coils

    subroutine any_coils(peak, current, error)
        type(peak_field_t), intent(out) :: peak
        real(dp), intent(out) :: current, error
        type(coil_set_t) :: set
        type(peak_field_t), allocatable :: each(:)
        real(dp), allocatable :: amperes(:)
        integer :: k, at
        call read_coils(set, amperes)
        allocate (each(set%ncoil))
        !$omp parallel do schedule(dynamic)
        do k = 1, set%ncoil
            if (abs(amperes(k)) > 0) call coil_peak_field(set, amperes, k, depth, width, each(k))
        end do
        !$omp end parallel do
        at = maxloc(each%field, dim=1)
        peak = each(at)
        current = abs(amperes(at))
        call coil_field_error(set, amperes, at, depth, width, peak, error, status)
        if (status /= 0) call fail('lines of '//trim(coils_file))
        print '(2x, a, i0, a, 3f8.3, a)', 'largest field at coil ', at, ', point', &
            set%a(:, set%first(at) + peak%node - 1), ' m'
        call row('largest force per length [MN/m]', maxval(each%force)/1e6_dp, norm2([2*error, 2*field_error]))
    end subroutine any_coils

    !> Turns of the line of coil k around the circle of major_radius
    real(dp) function turns_around(set, k)
        type(coil_set_t), intent(in) :: set
        integer, intent(in) :: k
        real(dp) :: a(2), b(2)
        integer :: i
        turns_around = 0
        do i = set%first(k), set%first(k + 1) - 1
            a = [norm2(set%a(1:2, i)) - major_radius, set%a(3, i)]
            b = [norm2(set%a(1:2, i) + set%l(1:2, i)) - major_radius, set%a(3, i) + set%l(3, i)]
            turns_around = turns_around + atan2(a(1)*b(2) - a(2)*b(1), dot_product(a, b))/(2*pi)
        end do
    end function turns_around

    !> Flux of the ramp, flux left for the flat top and its length
    subroutine pulse_flux_swing
        type(plasma_pulse_t) :: p
        type(loop_plasma_t) :: plasma, change
        real(dp) :: volts, error, voltage_error, shape_error, parts(4)
        character(9), parameter :: what(9) = [character(9) :: 'R', 'a/R', 'kappa', 'current', 'l_i', 'C_Ejima', &
            'beta_p', 'swing', 'voltage']
        real(dp) :: x(9)
        integer :: i_
        if (.not. (major_radius > minor_radius .and. min(minor_radius, elongation, current, flux_swing) > 0)) &
            call fail('major_radius, minor_radius, elongation, current and flux_swing are needed')
        print '(a)', '# '//trim(title)
        shape_error = 0.03_dp
        if (minor_radius/major_radius > 0.5_dp .or. elongation > 2.2_dp .or. elongation < 1) then
            print '(a)', 'OUTSIDE OF THE RANGE of the inductance, a/R up to 0.5, elongation 1 to 2.2: error doubled'
            shape_error = 2*shape_error
        end if
        volts = loop_volts; voltage_error = volts_error
        if (.not. volts > 0) then
            if (.not. min(temperature_axis, density_axis) > 0) &
                call fail('loop_volts or temperature_axis and density_axis are needed')
            plasma = loop_plasma_t(r=major_radius, a=minor_radius, kappa=elongation, current=inductive_share*current, &
                temperature=temperature_axis, density=density_axis, peaking=peaking, &
                edge=[temperature_edge, density_edge], zeff=zeff, q_edge=q_edge)
            call loop_voltage(plasma, volts, status, change, voltage_error)
            ! No slope in zeff at 1: that in the middle of its error
            if (status == 4) then
                plasma%zeff = 1 + zeff_error/2
                call loop_voltage(plasma, error, status, change)
            end if
            if (status /= 0) call fail('temperatures, densities, peaking above 0, zeff and q_edge from 1 on are needed')
            parts = [(change%temperature*temperature_axis + change%edge(1)*temperature_edge)*temperature_error, &
                (change%density*density_axis + change%edge(2)*density_edge)*density_error, &
                norm2(change%peaking*peaking)*peaking_error, change%zeff*zeff*zeff_error]/volts
            print '(2x, a, 3f6.1, a, f6.1, a, f5.1, a)', 'error of the voltage from temperature, density, profiles', &
                100*abs(parts(1:3)), ', zeff', 100*abs(parts(4)), ', model', 100*voltage_error, ' %'
            voltage_error = norm2([voltage_error, parts])
        end if
        call pulse_length(major_radius, minor_radius/major_radius, elongation, current, internal_inductance, ejima, &
            beta_poloidal, flux_swing, lost_flux, volts, p)
        ! Flux of the ramp: 3 % of the inductance, l_i within 0.05, a quarter of Ejima's coefficient
        error = norm2([shape_error*p%inductance, coil_mu0*major_radius*0.025_dp, coil_mu0*major_radius*ejima/4])*current
        call row('external inductance [uH]', p%inductance*1e6_dp, shape_error)
        call row('flux of the ramp [Wb]', p%ramp, error/p%ramp)
        call row('part from the vertical field [Wb]', p%vertical, 0.1_dp)
        error = norm2([error, 0.1_dp*p%vertical, 0.05_dp*flux_swing])
        print '(2x, a44, es12.4, a, f6.1)', 'flux left for the flat top [Wb]             ', p%left, ' +- ', error
        call row('voltage of the flat top [V]', volts, voltage_error)
        if (p%left < 0) then
            print '(2x, a)', 'the solenoid does not bring the current to its full value'
            return
        end if
        call row('length of the flat top [s]', p%length, hypot(error/p%left, voltage_error))
        x = [major_radius, minor_radius/major_radius, elongation, current, internal_inductance, ejima, &
            beta_poloidal, flux_swing, volts]
        print '(2x, a, 9(1x, a, f6.2))', 'd ln length/d ln', (trim(what(i_)), p%slope(i_)*x(i_)/p%length, i_=1, 9)
    end subroutine pulse_flux_swing

    subroutine masses
        real(dp) :: r, a, b, volume, total
        integer :: i
        if (.not. (major_radius > half_axes(1) .and. all(half_axes > 0))) &
            call fail('major_radius and half_axes are needed')
        print '(a)', '# '//trim(title)
        r = major_radius; a = half_axes(1); b = half_axes(2); total = 0
        do i = 1, shells
            if (.not. max(inside(i), outside(i), above(i)) > 0) cycle
            volume = shell_volume(r, a, b, inside(i), outside(i), above(i))
            r = r + (outside(i) - inside(i))/2; a = a + (outside(i) + inside(i))/2; b = b + above(i)
            if (.not. a < r) call fail('a shell passes the axis of the torus')
            total = total + volume*density(i)
            print '(2x, a32, 2(a, es11.4))', names(i), ' volume [m^3]', volume, '   mass [t]', volume*density(i)/1e3_dp
        end do
        ! Ellipses for D-shaped shells, ports and the divertor left out
        call row('shells around the plasma [t]', total/1e3_dp, 0.25_dp)
        if (coil_mass > 0) call row('with coils and their structure [t]', (total + coil_mass)/1e3_dp, 0.25_dp)
    end subroutine masses

    !> Power from the plasma to the grid, cost by the net power
    subroutine plant_power
        type(plant_t) :: p
        type(plant_balance_t) :: b
        real(dp) :: heating(5), relative(plant_inputs), error, mean, overnight, spread, price(3)
        integer :: stage, i
        if (p_fusion > 0 .and. .not. p_neutron > 0) then
            p_neutron = neutron_energy(CHANNEL_DT)/reaction_energy(CHANNEL_DT)*p_fusion; p_charged = p_fusion - p_neutron
        end if
        if (.not. min(p_neutron, p_charged, efficiency) > 0) &
            call fail('p_fusion, or p_neutron and p_charged, and efficiency are needed')
        print '(a)', '# '//trim(title)
        heating = [p_beam, p_electron_cyclotron, p_ion_cyclotron, p_lower_hybrid, p_other]
        if (any(plug_efficiency <= 0)) call fail('plug_efficiency must be positive')
        p = plant_t(p_neutron, p_charged, sum(heating), sum(heating/plug_efficiency), multiplication, pump_share, &
            pump_efficiency, efficiency, p_cold, cold_temperature, carnot_share, p_base)
        call power_plant(p, b, status)
        if (status /= 0) call fail('powers must not be negative, efficiencies lie between 0 and 1')
        ! Inputs as far as designs of the same kind differ
        relative = [0.0_dp, 0.0_dp, 0.0_dp, 0.2_dp, 0.05_dp, 0.3_dp, 0.05_dp, 0.05_dp, 0.3_dp, 0.3_dp, 0.3_dp]
        if (multiplication < 1 .or. multiplication > 1.4_dp) call outside_range('multiplication 1 to 1.4', relative(5))
        if (pump_share > 0.1_dp) call outside_range('pump_share up to 0.1', relative(6))
        if (efficiency < 0.3_dp .or. efficiency > 0.5_dp) call outside_range('efficiency 0.3 to 0.5', relative(8))
        if (carnot_share < 0.1_dp .or. carnot_share > 0.3_dp) call outside_range('carnot_share 0.1 to 0.3', relative(10))
        error = plant_power_error(p, b, relative)
        call row('heat in the coolant [MW]', b%thermal, relative(5)*multiplication*p_neutron/b%thermal)
        call row('gross electric power [MW]', b%gross, hypot(relative(8), relative(5)*multiplication*p_neutron/b%thermal))
        call row('heating at the plug [MW]', p%plug, relative(4))
        call row('pumps of the coolant [MW]', b%pumps, relative(6))
        call row('refrigerator [MW]', b%refrigerator, hypot(relative(9), relative(10)))
        call row('recirculating share', b%recirculated/b%gross, norm2([relative(4)*p%plug, relative(6)*b%pumps, &
            hypot(relative(9), relative(10))*b%refrigerator, relative(11)*p_base])/b%recirculated)
        print '(2x, a44, es12.4, a, f6.1)', 'net electric power [MW]                     ', b%net, ' +- ', error
        print '(2x, a, 3(a, f6.2))', 'd net/d', ' p_neutron', b%dnet(1), ',  heating', b%dnet(3) + b%dnet(4)*p%plug &
            /max(p%heating, tiny(1.0_dp)), ',  pump power at the plug', -1 + b%gross/b%thermal*pump_efficiency
        if (.not. b%net > 0) return
        mean = b%net
        if (burn_time > 0) then
            ! Between pulses refrigerator and other consumers go on, pumps with a tenth of their power
            mean = (burn_time*b%net - dwell_time*(b%refrigerator + p_base + b%pumps/10))/(burn_time + dwell_time)
            call row('mean net power over a pulse [MW]', mean, error/b%net)
            if (.not. mean > 0) return
        end if
        stage = findloc(['first ', 'tenth ', 'mature'], maturity(:6), dim=1)
        if (stage == 0) call fail('maturity is first, tenth or mature')
        call capital_cost(mean, stage, overnight, spread)
        ! Median and the band of one standard deviation, operation costs of the study (docs/power-plant.md)
        do i = 1, 3
            price(i) = electricity_cost(overnight*exp((i - 2)*spread), interest, construction_years, life_years, &
                availability, 100.0_dp, 15.0_dp)
        end do
        print '(2x, a, 3es11.3)', 'overnight cost [$ of 2018 per kW], low, median, high', overnight*exp([-spread, 0.0_dp, spread])
        print '(2x, a, 3es11.3)', 'overnight cost [10^9 $]                             ', &
            overnight*exp([-spread, 0.0_dp, spread])*mean/1e6_dp
        print '(2x, a, 3es11.3)', 'cost of electricity [$/MWh]                         ', price
    end subroutine plant_power

    !> Breeding, and what the coil behind blanket and shield receives
    subroutine neutron_limits
        type(neutron_shield_t) :: n
        real(dp) :: fluence
        call neutron_shield(blanket_name, shield_name, [blanket_thickness, shield_thickness], coverage, wall_load, &
            n, status)
        if (status /= 0) call fail('blanket_name is lead_lithium, ceramic or flibe, shield_name steel_water, ' &
            //'carbide_water or titanium_hydride, with their thicknesses, wall_load and coverage up to 1')
        print '(a)', '# '//trim(title)
        if (.not. n%inside) print '(a)', 'OUTSIDE OF THE RANGE of the Monte Carlo runs: wider error'
        call row('tritium per neutron', n%tritium, n%tritium_error)
        print '(2x, 2(a, f8.4))', 'change per cm of blanket', n%dtritium(1)/100, ',  per coverage', n%dtritium(2)
        call row('multiplication of the neutron power', n%multiplication, n%multiplication_error)
        if (p_fusion > 0) call row('tritium burned in a year at full power [kg]', &
            tritium_burned(1e6_dp*p_fusion, 3.15576e7_dp), 1.0e-3_dp)
        if (.not. wall_load > 0) return
        call row('heat at the front of the coil [kW/m^3]', n%front/1e3_dp, n%error(1))
        call row('over the highest allowed heat', n%front/highest_heat, n%error(1))
        call row('heat of the coil per area of the wall [W/m^2]', n%coil, n%error(2))
        if (wall_area > 0) call row('heat of the coil [kW]', n%coil*wall_area/1e3_dp, n%error(2))
        call row('flux of fast neutrons at the coil [1/m^2/s]', n%flux, n%error(3))
        if (full_power_years > 0) then
            fluence = n%flux*full_power_years*3.15576e7_dp
            call row('fast fluence over the highest allowed', fluence/highest_fluence, n%error(3))
        end if
        ! Thickness of shield for a tenth
        print '(2x, 2(a, f6.1), a)', 'a tenth of the heat needs', -log(10.0_dp)/n%slope(2, 1)*100, &
            ' cm of shield or', -log(10.0_dp)/n%slope(1, 1)*100, ' cm of blanket more'
    end subroutine neutron_limits

    subroutine outside_range(text, error)
        character(*), intent(in) :: text
        real(dp), intent(inout) :: error
        print '(a)', 'OUTSIDE OF THE RANGE of present designs, '//text//': error doubled'
        error = 2*error
    end subroutine outside_range

    subroutine superconductor_limits(b, db, density)
        real(dp), intent(in) :: b, db, density
        type(superconductor_t) :: s
        real(dp) :: j, dj(3), error, operating, t, dt(3), limits(2)
        logical :: inside
        if (measured_density > 0) then
            call superconductor(trim(conductor), s, status, measured_density, tape_exponent, tape_slope)
        else
            if (conductor == 'REBCO') call fail('measured_density of the tape is needed')
            call superconductor(trim(conductor), s, status)
        end if
        if (status /= 0) call fail('conductor is NbTi, Nb3Sn or REBCO')
        if (.not. (share > 0 .and. share <= 1)) call fail('share of the superconductor must lie between 0 and 1')
        call critical_current(s, b, temperature, strain, j, dj, error, inside)
        if (.not. inside) print '(a)', 'OUTSIDE OF THE RANGE of the measured critical surface: wider error'
        operating = density/share
        call row('critical current density [A/mm^2]', j/1e6_dp, error)
        call row('operating over critical current', operating/max(j, tiny(1.0_dp)), &
            norm2([error, dj(1)*db/max(j, tiny(1.0_dp)), field_error, 2*size_error]))
        call sharing_temperature(s, b, strain, operating, t, dt)
        if (.not. t > 0) then
            print '(2x, a)', 'the conductor does not carry this current at any temperature'
            return
        end if
        ! The error of the margin is absolute: 1 K of 1 K
        error = norm2([dt(3)*operating*[error, field_error, 2*size_error], dt(1)*db])
        print '(2x, a44, es12.4, a, f6.2)', 'temperature margin [K]                      ', t - temperature, ' +- ', error
        if (conductor == 'Nb3Sn') then
            call critical_strain(s, b, temperature, operating, limits)
            print '(2x, a, 2f9.5)', 'strain at which the margin vanishes         ', limits
        end if
    end subroutine superconductor_limits

    subroutine row(name, value, relative)
        character(*), intent(in) :: name
        real(dp), intent(in) :: value, relative
        character(44) :: label
        label = name
        print '(2x, a44, es12.4, a, f6.1, a)', label, value, ' +- ', 100*relative, ' %'
    end subroutine row

    subroutine fail(text)
        character(*), intent(in) :: text
        write (error_unit, '(a)') 'device_engineering: '//text
        error stop 1
    end subroutine fail
end program device_engineering
