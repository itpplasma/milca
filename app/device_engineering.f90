!> Can the device be built around this plasma? Radial build and stresses (docs/coil-stress.md),
!! limits of the superconductor (docs/magnets.md).
!! Usage: device_engineering INPUT, with any number of namelists &radial_build, &coil_stress and
!! &magnet in INPUT (doc/user/device-engineering.md, examples/engineering).
program device_engineering
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit, iostat_end
    use milca_coils_3d, only: coil_set_t, coil_mu0
    use milca_makegrid_circuits, only: makegrid_circuits_read
    use milca_conductor_field
    use milca_superconductor
    use milca_coil_stress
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
    if (count_ == 0) call fail('no namelist radial_build, coil_stress or magnet')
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
    end subroutine defaults

    subroutine coil_limits
        type(peak_field_t) :: peak
        real(dp) :: current, slope(2), density, error, bend
        print '(a)', '# '//trim(title)
        if (given_field > 0) then
            call superconductor_limits(given_field, field_error*given_field, given_density)
            return
        end if
        if (.not. min(depth, width) > 0) call fail('depth and width of the winding pack are needed')
        if (coils_file /= '') then
            call any_coils(peak, current)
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
        end if
        if (coils_file /= '') slope = peak%slope(1:2)
        ! Legs: bends at their ends add up to 1.5 %. Coils of any shape: second order in the section over the radius
        ! of curvature, 0.4 % at 0.15 and 1.3 % at 0.3 against the integral over the volume
        bend = max(depth, width)*peak%curvature
        if (bend > 0.3_dp) print '(a, f5.2, a)', 'OUTSIDE OF THE CHECKED RANGE: section over radius of curvature', bend, &
            ', checked up to 0.3, wider error'
        error = norm2([1.5e-2_dp, 0.19_dp*bend**2, field_error, size_error*(slope(1)*depth + slope(2)*width)/peak%field])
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
        call row('centring force per length of a leg [MN/m]', current**2*coil_mu0/(4*pi*radii(3)*coils)/1e6_dp, 0.02_dp)
        call row('centring force of a coil [MN]', current**2*coil_mu0/(4*pi*radii(3)*coils)*2*shape%leg/1e6_dp, 0.05_dp)
        call row('vertical force on half a coil [MN]', vertical/1e6_dp, 0.03_dp)
        call row('stored energy of all coils [GJ]', shape%energy/1e9_dp, 0.05_dp)
        call row('half height of a coil [m]', shape%height, 0.05_dp)
        ! The whole hoop force is that of the load, the layers share it
        hoop = -current**2*coil_mu0/(8*pi**2*radii(3))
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
        real(dp) :: energy
        if (.not. min(depth, width) > 0) call fail('depth and width of the winding pack are needed')
        print '(a)', '# '//trim(title)
        call read_coils(set, amperes)
        call line_energy(set%a, set%first, amperes, depth, width, energy)
        call row('mean field at major_radius [T]', field, field_error)
        call row('stored energy of all coils [GJ]', energy/1e9_dp, norm2([0.02_dp, 2*field_error]))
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

    subroutine any_coils(peak, current)
        type(peak_field_t), intent(out) :: peak
        real(dp), intent(out) :: current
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
        print '(2x, a, i0, a, 3f8.3, a)', 'largest field at coil ', at, ', point', &
            set%a(:, set%first(at) + peak%node - 1), ' m'
        call row('largest force per length [MN/m]', maxval(each%force)/1e6_dp, norm2([0.02_dp, 2*field_error]))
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
        error = norm2([dt(3)*operating*error, dt(1)*db])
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
