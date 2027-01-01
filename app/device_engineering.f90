!> Can the device be built around this plasma? Limits of the coils (docs/magnets.md).
!! Usage: device_engineering INPUT, with INPUT a namelist &magnet
!! (doc/user/device-engineering.md, examples/engineering). Any number of them.
program device_engineering
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit, iostat_end
    use milca_coils_3d, only: coil_set_t, coil_mu0
    use milca_makegrid_circuits, only: makegrid_circuits_read
    use milca_conductor_field
    use milca_superconductor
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
        read (io, nml=magnet, iostat=status, iomsg=reason)
        if (status == iostat_end) exit
        if (status /= 0) call fail('namelist magnet: '//trim(reason))
        count_ = count_ + 1
        call coil_limits
    end do
    if (count_ == 0) call fail('no namelist magnet')
contains
    subroutine defaults
        title = ''; field = 0; major_radius = 0; coils = 0; inner_radius = 0; outer_radius = 0
        coils_file = ''; scale = 1; circuit_current = 0; depth = 0; width = 0
        conductor = ''; temperature = 4.5_dp; strain = 0; share = 0
        measured_density = 0; tape_exponent = 0.65_dp; tape_slope = 25
        field_error = 0; size_error = 0; given_field = 0; given_density = 0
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

    subroutine any_coils(peak, current)
        type(peak_field_t), intent(out) :: peak
        real(dp), intent(out) :: current
        type(coil_set_t) :: set
        type(peak_field_t), allocatable :: each(:)
        real(dp), allocatable :: turns(:), amperes(:)
        integer, allocatable :: circuit(:)
        real(dp) :: force, mean, d(3), linked
        integer :: circuits, k, at, s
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
        allocate (each(set%ncoil))
        !$omp parallel do schedule(dynamic)
        do k = 1, set%ncoil
            if (abs(amperes(k)) > 0) call coil_peak_field(set, amperes, k, depth, width, each(k))
        end do
        !$omp end parallel do
        at = maxloc(each%field, dim=1)
        peak = each(at)
        force = maxval(each%force)
        current = abs(amperes(at))
        s = set%first(at) + peak%node - 1
        d = set%a(:, s)
        print '(2x, a, i0, a, 3f8.3, a)', 'largest field at coil ', at, ', point', d, ' m'
        call row('largest force per length [MN/m]', force/1e6_dp, norm2([0.02_dp, 2*field_error]))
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
