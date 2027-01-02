!> Power deposition of a beam of electron cyclotron waves in a nested equilibrium
!! (docs/electron-cyclotron-waves.md).
!! Usage: ec_heating INPUT, with INPUT a namelist &heating
!! (doc/user/mhd/electron-cyclotron-heating.md, examples/heating/ec_heating.nml).
program ec_heating
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit, output_unit
    use fortnum_cubic_spline, only: cubic_spline_t, cubic_spline_init, cubic_spline_eval
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t
    use milca_chart_file, only: chart_file_read
    use milca_flux_line, only: line_direction
    use milca_profile_geometry, only: shell_volumes
    use milca_ec_waves, only: ec_wave_t, ec_point_t, ec_ray_t, EC_O_MODE, EC_X_MODE, EC_OK, &
        EC_MISSED, EC_REFLECTED, EC_RESONANCE
    use milca_ec_deposition, only: ec_flux_medium_t, ec_flux_medium, ec_beam_t, ec_result_t, &
        ec_heat, ec_axis_field, EC_OUTPUTS
    use milca_ec_passes, only: ec_wall_t, ec_passes_t, ec_background_t, ec_multipass, ec_background
    use milca_current_drive, only: drive_profile_t, drive_profile
    use milca_ec_bernstein, only: bernstein_t, bernstein_heat
    use milca_neutron_load, only: neutron_wall_t, neutron_wall_offset, neutron_wall_grid, &
        neutron_wall_obj
    use milca_wall_surface, only: wall_surface_read
    use milca_power_ledger, only: power_ledger_t, P_BEAM, P_ELECTRON_CYCLOTRON, P_ION_CYCLOTRON, &
        P_OTHER, P_SHINE, P_MISSED, P_UNABSORBED, P_FAST_BORN, P_DIRECT, ORIGIN_GIVEN, &
        ORIGIN_NEGLECTED
    implicit none
    real(dp), parameter :: degree = acos(-1.0_dp)/180
    !> Width measured in five DIII-D plasmas over the width from ray tracing: smallest, median and
    !> largest (Brookman et al., Phys. Plasmas 28, 042507 (2021), table I)
    real(dp), parameter :: broadening(3) = [1.3_dp, 2.0_dp, 2.7_dp]
    integer, parameter :: most = 1000
    character(1024) :: equilibrium = '', ray = ''
    character(1) :: mode = 'O'
    ! Launcher R [m], phi [deg], Z [m], and the angles [deg] of the beam: towards the axis at 0, 0,
    ! toroidal towards larger phi, poloidal upwards
    real(dp) :: launcher(3) = 0, toroidal_angle = 0, poloidal_angle = 0
    ! Frequency [Hz], power [MW], |B| on the axis at phi = 0 [T] or 0 for that of the file
    real(dp) :: frequency = 0, power = 1, axis_field = 0
    ! Radius of the beam [m], distance of its focus [m], rays in rings and spokes
    real(dp) :: radius = 0, focus = 0
    integer :: rings = 3, spokes = 8
    ! n_e [m^-3] and T_e [eV] at equidistant rho from 0 to 1
    real(dp) :: density(most) = -1, temperature(most) = -1
    ! Relative errors of the plasma and the error [deg] of both angles of the beam
    real(dp) :: density_error = 0, temperature_error = 0, field_error = 0, angle_error = 0
    integer :: shells = 50
    real(dp) :: tolerance = 1.0e-7_dp
    ! Passes with a wall: an OBJ file or one of harmonics, or the distance [m] of the wall from the
    ! plasma with its points in both angles. Resistivity [ohm m], further loss per reflection,
    ! mirrors that keep the mode, launched fraction in `mode` and smallest fraction followed
    integer :: passes = 1, wall_points(2) = [96, 64], background_rays = 1000
    character(1024) :: wall_file = '', branches = ''
    real(dp) :: wall_distance = 0, wall_resistivity = 0, wall_loss = 0, purity = 1
    real(dp) :: smallest = 1.0e-3_dp
    logical :: keep_mode = .false.
    ! Conversion into the Bernstein wave at the cut-off, for an O mode on an overdense plasma
    logical :: bernstein = .false.
    ! Z_eff at the same rho as the density. Above 0 the program calculates the driven current of one
    ! pass or of the Bernstein wave
    real(dp) :: effective_charge(most) = -1
    namelist /heating/ equilibrium, ray, mode, launcher, toroidal_angle, poloidal_angle, &
        frequency, power, axis_field, radius, focus, rings, spokes, density, temperature, &
        density_error, temperature_error, field_error, angle_error, shells, tolerance, &
        passes, wall_file, wall_distance, wall_points, wall_resistivity, wall_loss, keep_mode, &
        purity, smallest, background_rays, branches, bernstein, effective_charge
    class(flux_equilibrium_t), allocatable, target :: source
    type(ec_flux_medium_t), target :: medium
    type(ec_beam_t) :: beam
    type(ec_result_t) :: result, coarse
    type(ec_point_t) :: point
    type(ec_wall_t), target :: wall
    type(ec_passes_t) :: many, fewer
    type(bernstein_t) :: waves, rough
    type(ec_background_t) :: rest
    type(drive_profile_t) :: drive
    real(dp), allocatable :: edges(:), volume(:), rho(:), shared(:)
    real(dp) :: values(4), numerical(4), input(4), field, model, unabsorbed
    character(1024) :: arg, reason
    logical :: axisymmetric, driven
    integer :: io, status, i, n, nfp
    if (command_argument_count() /= 1) call fail('usage: ec_heating INPUT')
    call get_command_argument(1, arg)
    open (newunit=io, file=trim(arg), status='old', action='read', iostat=status)
    if (status /= 0) call fail('cannot open '//trim(arg))
    read (io, nml=heating, iostat=status, iomsg=reason)
    if (status /= 0) call fail('namelist heating: '//trim(reason))
    close (io)
    n = count(density >= 0)
    if (n < 4 .or. count(temperature >= 0) /= n) &
        call fail('density and temperature need the same number of at least four values')
    if (.not. (frequency > 0 .and. shells > 0 .and. rings > 0 .and. spokes > 0)) &
        call fail('frequency, shells, rings and spokes must be positive')
    if (index('OX', mode) == 0) call fail('mode must be O or X')
    if (bernstein .and. (mode /= 'O' .or. passes > 1)) &
        call fail('bernstein needs the mode O and one pass')
    call chart_file_read(trim(equilibrium), source, nfp, field, axisymmetric, status, reason)
    if (status /= 0) call fail(trim(equilibrium)//': '//trim(reason))
    rho = [(i/real(n - 1, dp), i=0, n - 1)]
    call ec_flux_medium(source, field, nfp, rho**2, density(:n), &
        max(temperature(:n), 1.0_dp), medium, status)
    if (status /= 0) call fail('profiles')
    if (axis_field > 0) medium%field = field*axis_field/ec_axis_field(medium)
    beam%wave = ec_wave_t(frequency, merge(EC_O_MODE, EC_X_MODE, mode == 'O'), tolerance)
    beam%position = [launcher(1)*cos(launcher(2)*degree), launcher(1)*sin(launcher(2)*degree), &
        launcher(3)]
    beam%direction = line_direction(launcher(2)*degree, toroidal_angle*degree, &
        poloidal_angle*degree)
    beam%radius = radius; beam%focus = focus; beam%rings = rings; beam%spokes = spokes
    edges = [(i/real(shells, dp), i=0, shells)]
    driven = effective_charge(1) > 0
    if (bernstein) then
        call conversion()
        stop
    end if
    if (driven .and. passes > 1) call fail('the driven current needs one pass')
    if (driven) then
        call make_drive(medium, drive)
        call ec_heat(medium, beam, edges, result, gradient=.true., drive=drive)
    else
        call ec_heat(medium, beam, edges, result, gradient=.true.)
    end if
    if (result%lost > 0) print '(a, f7.4)', &
        '# launched fraction in rays without a path in the plasma', &
        result%lost
    select case (result%status)
    case (EC_OK)
    case (EC_MISSED); print '(a)', '# a ray misses the plasma'
    case (EC_REFLECTED); print '(a)', '# a ray is reflected at the edge'
    case (EC_RESONANCE); print '(a)', '# a ray ends at the upper hybrid resonance'
    case default; print '(a)', '# a ray is trapped in the plasma'
    end select
    if (passes > 1) then
        call make_wall(1)
        call ec_multipass(medium, beam, wall, edges, passes, smallest, many, purity, &
            gradient=.true.)
        call ec_background(medium, beam%wave, wall, edges, background_rays, rest)
    end if
    beam%wave%tolerance = 30*tolerance; beam%rings = max(rings - 1, 1)
    if (driven) then
        call ec_heat(medium, beam, edges, coarse, drive=drive)
    else
        call ec_heat(medium, beam, edges, coarse)
    end if
    if (passes > 1) then
        call make_wall(2)
        call ec_multipass(medium, beam, wall, edges, passes, 3*smallest, fewer, purity)
    end if
    values = outputs(result)
    numerical = abs(values - outputs(coarse))
    call input_error(input)
    ! Rate against the exact relativistic dispersion relation up to 20 keV
    model = max(0.01_dp, 0.005_dp*medium%hottest/1.0e3_dp)*values(2)
    print '(a)', '#                              value   numerical       input       model'
    print '(a, f12.5, 3es12.2)', 'absorbed fraction     ', values(1), numerical(1), input(1), &
        model*exp(-values(2))
    print '(a, f12.5, 3es12.2)', 'optical depth         ', values(2), numerical(2), input(2), model
    print '(a, f12.5, 2es12.2)', 'mean rho              ', values(3), numerical(3), input(3)
    print '(a, f12.5, 2es12.2)', 'width in rho (rms)    ', values(4), numerical(4), input(4)
    if (mode == 'X' .and. maxval(density(:n)) < 1.2e19_dp*ec_axis_field(medium)) print '(a)', &
        '# in this range of density T-10 and TJ-II infer 0.25 to 0.83 of the calculated absorption'
    print '(a, 3f9.5)', &
        '# width with the broadening by edge turbulence on DIII-D (low, median, high)', &
        values(4)*broadening
    print '(a, es9.2)', '# error of the dispersion relation along the rays', result%hamiltonian
    volume = shell_volumes(source, nfp, edges)
    shared = result%power
    unabsorbed = 1 - result%absorbed
    if (passes > 1) then
        call report_passes()
        shared = many%power + many%left*rest%power
        unabsorbed = sum(many%wall) + many%left*(1 - rest%plasma) + many%hybrid
        if (len_trim(branches) > 0) call write_branches()
    end if
    if (driven) then
        call report_current()
    else
        print '(a)', '#     rho    P [MW]   dP/dV [MW/m^3]'
        do i = 1, shells
            print '(f9.4, 2es13.4)', (edges(i) + edges(i + 1))/2, power*shared(i), &
                power*shared(i)/volume(i)
        end do
    end if
    call print_ledger(unabsorbed, shared)
    if (len_trim(ray) > 0) call write_ray(result%axis)
contains
    subroutine make_drive(plasma, response)
        !! Equidistant in sqrt(rho), see milca_current_drive
        type(ec_flux_medium_t), intent(in) :: plasma
        type(drive_profile_t), intent(out) :: response
        integer, parameter :: surfaces = 24
        type(cubic_spline_t) :: charge
        real(dp) :: label(surfaces), values(surfaces, 3), slopes(2), slope(1)
        integer :: k
        if (count(effective_charge > 0) == 1) effective_charge(2:n) = effective_charge(1)
        if (count(effective_charge >= 1) /= n) &
            call fail('effective_charge needs one value or as many as the density, each at least 1')
        call cubic_spline_init(rho**2, reshape(effective_charge(:n), [n, 1]), charge, status)
        if (status /= 0) call fail('effective_charge')
        label = [((0.15_dp + 0.85_dp*(k - 1)/(surfaces - 1))**2, k=1, surfaces)]
        do k = 1, surfaces
            call cubic_spline_eval(plasma%profiles, label(k)**2, values(k, :2), slopes)
            call cubic_spline_eval(charge, label(k)**2, values(k, 3:), slope)
        end do
        call drive_profile(source, plasma%field, nfp, label, values(:, 1), max(values(:, 2), 1.0_dp), &
            values(:, 3), response)
        if (response%status /= 0) call fail('response of the current')
    end subroutine make_drive

    subroutine report_current()
        !! Input error: relative errors of density, temperature, field and both angles by repetition
        type(ec_flux_medium_t) :: other
        type(drive_profile_t) :: response
        type(ec_result_t) :: moved
        type(ec_beam_t) :: turned
        real(dp) :: total, change(5), change_of(5)
        integer :: k
        total = sum(result%current)
        change_of = [density_error, temperature_error, field_error, angle_error*degree, &
            angle_error*degree]
        change = 0
        beam%wave%tolerance = tolerance; beam%rings = rings
        do k = 1, 5
            if (.not. change_of(k) > 0) cycle
            turned = beam
            call ec_flux_medium(source, medium%field*merge(1 + change_of(3), 1.0_dp, k == 3), nfp, &
                rho**2, density(:n)*merge(1 + change_of(1), 1.0_dp, k == 1), &
                max(temperature(:n), 1.0_dp)*merge(1 + change_of(2), 1.0_dp, k == 2), other, status)
            turned%direction = line_direction(launcher(2)*degree, toroidal_angle*degree &
                + merge(change_of(4), 0.0_dp, k == 4), poloidal_angle*degree &
                + merge(change_of(5), 0.0_dp, k == 5))
            call make_drive(other, response)
            call ec_heat(other, turned, edges, moved, drive=response)
            change(k) = sum(moved%current) - total
        end do
        print '(a, f12.5, 2es12.2)', 'driven current [kA]   ', 1.0e3_dp*power*total, &
            1.0e3_dp*power*abs(total - sum(coarse%current)), 1.0e3_dp*power*norm2(change)
        call current_shells(shared, result%current)
    end subroutine report_current

    subroutine current_shells(part, current)
        real(dp), intent(in) :: part(:), current(:) !! Fractions of the power, A per W launched
        integer :: k
        print '(a)', '#     rho    P [MW]   dP/dV [MW/m^3]    I [kA]'
        do k = 1, shells
            print '(f9.4, 3es13.4)', (edges(k) + edges(k + 1))/2, power*part(k), &
                power*part(k)/volume(k), 1.0e3_dp*power*current(k)
        end do
    end subroutine current_shells

    subroutine conversion()
        ! The numerical error is the change with one ring of rays less and a wider tolerance
        if (driven) then
            call make_drive(medium, drive)
            call bernstein_heat(medium, beam, edges, waves, drive)
        else
            call bernstein_heat(medium, beam, edges, waves)
        end if
        beam%wave%tolerance = 30*tolerance; beam%rings = max(rings - 1, 1)
        if (driven) then
            call bernstein_heat(medium, beam, edges, rough, drive)
        else
            call bernstein_heat(medium, beam, edges, rough)
        end if
        if (waves%failed > 0) print '(a, i0)', '# rays without a Bernstein wave behind the cut-off ', &
            waves%failed
        print '(a)', '#                              value   numerical'
        print '(a, f12.5, es12.2)', 'O mode absorbed       ', waves%ordinary, &
            abs(waves%ordinary - rough%ordinary)
        print '(a, f12.5, es12.2)', 'converted             ', waves%converted, &
            abs(waves%converted - rough%converted)
        print '(a, f12.5, es12.2)', 'Bernstein absorbed    ', waves%absorbed, &
            abs(waves%absorbed - rough%absorbed)
        print '(a, f12.5, es12.2)', 'mean rho              ', waves%mean, abs(waves%mean - rough%mean)
        print '(a, f12.5, es12.2)', 'width in rho (rms)    ', waves%width, abs(waves%width - rough%width)
        print '(a, f12.5, es12.2)', 'N along B, absorbed   ', waves%parallel, &
            abs(waves%parallel - rough%parallel)
        print '(a, f12.5)', 'left                  ', waves%left
        print '(a, f9.2, f9.4)', '# k0 times density scale length, rho of the start, central ray', &
            waves%length, waves%rho
        print '(a, es9.2)', '# error of the dispersion relation along the rays', waves%hamiltonian
        volume = shell_volumes(source, nfp, edges)
        if (driven) then
            print '(a, f12.5, es12.2)', 'driven current [kA]   ', 1.0e3_dp*power*sum(waves%current), &
                1.0e3_dp*power*abs(sum(waves%current) - sum(rough%current))
            call current_shells(waves%power, waves%current)
        else
            print '(a)', '#     rho    P [MW]   dP/dV [MW/m^3]'
            do i = 1, shells
                print '(f9.4, 2es13.4)', (edges(i) + edges(i + 1))/2, power*waves%power(i), &
                    power*waves%power(i)/volume(i)
            end do
        end if
        call print_ledger(waves%left, waves%power)
        if (len_trim(ray) > 0) call write_ray(waves%axis)
    end subroutine conversion

    function outputs(r) result(v)
        type(ec_result_t), intent(in) :: r
        real(dp) :: v(4)
        v = [r%absorbed, r%depth, r%mean, r%width]
    end function outputs

    subroutine input_error(e)
        ! Independent relative errors of density, temperature and field and of the two angles
        real(dp), intent(out) :: e(4)
        real(dp) :: change(EC_OUTPUTS, 5)
        integer :: k
        do k = 1, 3
            change(:, k) = result%derivative(:, 7 + k)
        end do
        change(:, 1) = change(:, 1)*density_error; change(:, 2) = change(:, 2)*temperature_error
        change(:, 3) = change(:, 3)*field_error
        change(:, 4:5) = matmul(result%derivative(:, 4:6), angle_turns())
        e = 0
        if (.not. result%absorbed > 0) return
        associate (a => result%absorbed, m => result%mean, w => result%width)
            e(1) = norm2(change(1, :)); e(2) = norm2(change(4, :))
            e(3) = norm2(change(2, :) - m*change(1, :))/a
            ! w^2 = <rho^2> - <rho>^2
            if (w > 0) e(4) = norm2(change(3, :) - 2*m*change(2, :) &
                + (m**2 - w**2)*change(1, :))/(2*w*a)
        end associate
    end subroutine input_error

    function angle_turns() result(turns)
        ! Rotation of the beam by the error of its toroidal and of its poloidal angle
        real(dp), parameter :: step = 1.0e-4_dp
        real(dp) :: turns(3, 2), turn(3), angles(2), shift(2)
        integer :: k
        angles = [toroidal_angle, poloidal_angle]*degree
        do k = 1, 2
            shift = step*[merge(1, 0, k == 1), merge(1, 0, k == 2)]
            turn = line_direction(launcher(2)*degree, angles(1) + shift(1), angles(2) + shift(2)) &
                - line_direction(launcher(2)*degree, angles(1) - shift(1), angles(2) - shift(2))
            turn = turn/(2*step)
            ! The rotation vector d x delta d turns d by delta d
            turns(:, k) = angle_error*degree*[ &
                beam%direction(2)*turn(3) - beam%direction(3)*turn(2), &
                beam%direction(3)*turn(1) - beam%direction(1)*turn(3), &
                beam%direction(1)*turn(2) - beam%direction(2)*turn(1)]
        end do
    end function angle_turns

    subroutine make_wall(coarser)
        integer, intent(in) :: coarser
        type(neutron_wall_t) :: around
        real(dp), allocatable :: points(:, :, :), shift(:, :, :), flat(:, :)
        character(:), allocatable :: message
        integer :: nt, nz
        nt = wall_points(1)/coarser; nz = wall_points(2)/coarser
        if (index(wall_file, '.obj') > 0) then
            call neutron_wall_obj(trim(wall_file), huge(1.0_dp), around, status)
            if (status /= 0) call fail('cannot read '//trim(wall_file))
        else if (len_trim(wall_file) > 0) then
            call wall_surface_read(trim(wall_file), nfp, nt, nz, flat, message)
            if (message /= '') call fail(message)
            points = reshape(flat, [3, nt, nz])
            call neutron_wall_grid(points, nfp, around, reduce=.false.)
        else
            if (.not. wall_distance > 0) call fail('passes > 1 need wall_file or wall_distance')
            call neutron_wall_offset(source, nfp, wall_distance, nt, nz, points, shift)
            call neutron_wall_grid(points, nfp, around, reduce=.false.)
        end if
        wall%mesh = around%mesh
        wall%resistivity = wall_resistivity; wall%loss = wall_loss; wall%keep_mode = keep_mode
    end subroutine make_wall

    subroutine report_passes()
        ! Fractions of the launched power with the numerical error from half the points of the wall,
        ! one ring of rays less and three times the smallest power
        real(dp) :: total, error, change(5), slope(10), hybrid, in_wall
        integer :: k
        print '(a)', '# pass   absorbed    wall after it   (fractions of the launched power)'
        do k = 1, passes
            print '(i6, f12.5, f12.5)', k, many%absorbed(k), many%wall(k)
        end do
        print '(a, f12.5)', 'left after the passes          ', many%left
        if (many%hybrid > 0) print '(a, 2f12.5)', 'upper hybrid in passes, at rho ', many%hybrid, &
            many%hybrid_rho
        print '(a, 3f12.5)', 'background: absorbed per crossing, error, per wall hit', &
            rest%crossing, rest%crossing_error, rest%wall
        total = sum(many%absorbed) + many%left*rest%plasma
        error = abs(sum(many%absorbed) - sum(fewer%absorbed) &
            + (many%left - fewer%left)*rest%plasma)
        ! At a fixed share of the plasma in the background
        slope = many%derivative(1, :) + rest%plasma*many%derivative(4, :)
        change(:3) = slope(8:10)*[density_error, temperature_error, field_error]
        change(4:5) = matmul(slope(4:6), angle_turns())
        hybrid = many%hybrid + many%left*rest%hybrid
        in_wall = sum(many%wall) + many%left*(1 - rest%plasma - rest%hybrid)
        print '(a, f12.5, 2es12.2)', 'absorbed in all                ', total, error, norm2(change)
        print '(a, f12.5)', 'wall in all                    ', in_wall
        if (hybrid > 0) print '(a, f12.5)', 'upper hybrid layer in all      ', hybrid
        print '(a, es12.2)', 'absorbed + wall + hybrid - 1   ', total + in_wall + hybrid - 1
    end subroutine report_passes

    subroutine print_ledger(unabsorbed, shells)
        !! Fractions of the launched power. What the plasma takes is the sum over the shells, and the
        !! rest comes from the rays and the wall, so that the external balance tests the deposition
        real(dp), intent(in) :: unabsorbed, shells(:)
        integer, parameter :: absent(*) = [P_BEAM, P_ION_CYCLOTRON, P_OTHER, P_SHINE, P_MISSED, &
            P_FAST_BORN]
        type(power_ledger_t) :: ledger
        integer :: k
        ledger%title = trim(arg)
        do k = 1, size(absent)
            call ledger%set(absent(k), 0.0_dp, ORIGIN_NEGLECTED)
        end do
        call ledger%set(P_ELECTRON_CYCLOTRON, power, ORIGIN_GIVEN)
        call ledger%set(P_UNABSORBED, power*unabsorbed)
        call ledger%set(P_DIRECT, power*sum(shells))
        call ledger%write(output_unit)
    end subroutine print_ledger

    subroutine write_branches()
        integer :: j
        open (newunit=io, file=trim(branches), status='replace', action='write', iostat=status)
        if (status /= 0) call fail('cannot write '//trim(branches))
        write (io, '(a)') '# pass, mode (1 O, 2 X), fraction of the launched power, optical depth, &
            &start x y z [m] and direction of the line to the plasma'
        do j = 1, size(many%branch, 2)
            write (io, '(2i4, 8es17.9)') nint(many%branch(:2, j)), many%branch(3:, j)
        end do
        close (io)
    end subroutine write_branches

    subroutine write_ray(path)
        type(ec_ray_t), intent(in) :: path
        integer :: j
        open (newunit=io, file=trim(ray), status='replace', action='write', iostat=status)
        if (status /= 0) call fail('cannot write '//trim(ray))
        write (io, '(a)') '# x y z [m], N_x N_y N_z, rho, |B| [T], optical depth of the central ray'
        do j = 1, size(path%t)
            call medium%evaluate(path%z(1:3, j), point)
            write (io, '(9es17.9)') point%x, path%z(4:6, j), point%rho, norm2(point%b), path%z(7, j)
        end do
        close (io)
    end subroutine write_ray

    subroutine fail(message)
        character(*), intent(in) :: message
        write (error_unit, '(a)') 'ec_heating: '//message
        error stop 1
    end subroutine fail
end program ec_heating
