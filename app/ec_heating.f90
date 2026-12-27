!> Power deposition of a beam of electron cyclotron waves in a nested equilibrium
!! (docs/electron-cyclotron-waves.md).
!! Usage: ec_heating INPUT, with INPUT a namelist &heating
!! (doc/user/mhd/electron-cyclotron-heating.md, examples/heating/ec_heating.nml).
program ec_heating
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use milca_flux_chart, only: flux_point_t
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_ec_waves, only: ec_wave_t, ec_point_t, EC_O_MODE, EC_X_MODE, EC_OK, EC_MISSED, &
        EC_REFLECTED, EC_RESONANCE
    use milca_ec_deposition, only: ec_flux_medium_t, ec_flux_medium, ec_beam_t, ec_result_t, &
        ec_heat, ec_shell_volumes, ec_axis_field, EC_OUTPUTS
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
    namelist /heating/ equilibrium, ray, mode, launcher, toroidal_angle, poloidal_angle, &
        frequency, power, axis_field, radius, focus, rings, spokes, density, temperature, &
        density_error, temperature_error, field_error, angle_error, shells, tolerance
    type(vmec_flux_t), target :: source
    type(ec_flux_medium_t) :: medium
    type(ec_beam_t) :: beam
    type(ec_result_t) :: result, coarse
    type(ec_point_t) :: point
    real(dp), allocatable :: edges(:), volume(:), rho(:)
    real(dp) :: values(4), numerical(4), input(4), field, model
    character(1024) :: arg, reason
    integer :: io, status, i, n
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
    call vmec_flux_read(trim(equilibrium), 1.0_dp, source, status, reason)
    if (status /= 0) call fail(trim(equilibrium)//': '//trim(reason))
    rho = [(i/real(n - 1, dp), i=0, n - 1)]
    field = source%b0
    call ec_flux_medium(source, field, source%state%nfp, rho**2, density(:n), &
        max(temperature(:n), 1.0_dp), medium, status)
    if (status /= 0) call fail('profiles')
    if (axis_field > 0) medium%field = field*axis_field/ec_axis_field(medium)
    beam%wave = ec_wave_t(frequency, merge(EC_O_MODE, EC_X_MODE, mode == 'O'), tolerance)
    beam%position = [launcher(1)*cos(launcher(2)*degree), launcher(1)*sin(launcher(2)*degree), &
        launcher(3)]
    beam%direction = aim(toroidal_angle*degree, poloidal_angle*degree)
    beam%radius = radius; beam%focus = focus; beam%rings = rings; beam%spokes = spokes
    edges = [(i/real(shells, dp), i=0, shells)]
    call ec_heat(medium, beam, edges, result, gradient=.true.)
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
    beam%wave%tolerance = 30*tolerance; beam%rings = max(rings - 1, 1)
    call ec_heat(medium, beam, edges, coarse)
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
    volume = ec_shell_volumes(medium, edges)
    print '(a)', '#     rho    P [MW]   dP/dV [MW/m^3]'
    do i = 1, shells
        print '(f9.4, 2es13.4)', (edges(i) + edges(i + 1))/2, power*result%power(i), &
            power*result%power(i)/volume(i)
    end do
    if (len_trim(ray) > 0) call write_ray()
contains
    function aim(toroidal, poloidal) result(d)
        real(dp), intent(in) :: toroidal, poloidal
        real(dp) :: d(3), r, p
        r = -cos(poloidal)*cos(toroidal); p = cos(poloidal)*sin(toroidal)
        associate (phi => launcher(2)*degree)
            d = [r*cos(phi) - p*sin(phi), r*sin(phi) + p*cos(phi), sin(poloidal)]
        end associate
    end function aim

    function outputs(r) result(v)
        type(ec_result_t), intent(in) :: r
        real(dp) :: v(4)
        v = [r%absorbed, r%depth, r%mean, r%width]
    end function outputs

    subroutine input_error(e)
        ! Independent relative errors of density, temperature and field and of the two angles
        real(dp), intent(out) :: e(4)
        real(dp) :: change(EC_OUTPUTS, 5), turn(3), step
        integer :: k
        do k = 1, 3
            change(:, k) = result%derivative(:, 7 + k)
        end do
        change(:, 1) = change(:, 1)*density_error; change(:, 2) = change(:, 2)*temperature_error
        change(:, 3) = change(:, 3)*field_error
        step = 1.0e-4_dp
        do k = 1, 2
            turn = merge(1, 0, k == 1)*(aim(toroidal_angle*degree + step, poloidal_angle*degree) &
                - aim(toroidal_angle*degree - step, poloidal_angle*degree)) &
                + merge(1, 0, k == 2)*(aim(toroidal_angle*degree, poloidal_angle*degree + step) &
                - aim(toroidal_angle*degree, poloidal_angle*degree - step))
            turn = turn/(2*step)
            ! The rotation vector d x delta d turns d by delta d
            turn = [beam%direction(2)*turn(3) - beam%direction(3)*turn(2), &
                beam%direction(3)*turn(1) - beam%direction(1)*turn(3), &
                beam%direction(1)*turn(2) - beam%direction(2)*turn(1)]
            change(:, 3 + k) = matmul(result%derivative(:, 4:6), turn)*angle_error*degree
        end do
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

    subroutine write_ray()
        integer :: j
        open (newunit=io, file=trim(ray), status='replace', action='write', iostat=status)
        if (status /= 0) call fail('cannot write '//trim(ray))
        write (io, '(a)') '# x y z [m], N_x N_y N_z, rho, |B| [T], optical depth of the central ray'
        do j = 1, size(result%axis%t)
            call medium%evaluate(result%axis%z(1:3, j), point)
            write (io, '(9es17.9)') point%x, result%axis%z(4:6, j), point%rho, norm2(point%b), &
                result%axis%z(7, j)
        end do
        close (io)
    end subroutine write_ray

    subroutine fail(message)
        character(*), intent(in) :: message
        write (error_unit, '(a)') 'ec_heating: '//message
        error stop 1
    end subroutine fail
end program ec_heating
