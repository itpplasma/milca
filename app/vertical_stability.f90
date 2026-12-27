!! Growth rate of the vertical instability with wall and coils (docs/vertical-stability.md)
!!
!! Usage: vertical_stability INPUT, with INPUT a namelist &vertical in SI units
!! (doc/user/mhd/vertical-stability.md, examples/vertical-stability/tcv.nml).
program vertical_stability
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_gs_coils, only: gs_circuit_set_t, gs_read_coil_table
    use milca_vertical_stability
    use milca_vertical_transform
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4.0e-7_dp*pi, dalton = 1.66053906660e-27_dp
    integer, parameter :: circuits_max = 400
    character(1024) :: equilibrium = '', boundary_file = '', circuit_file = '', arg, reason
    real(dp) :: major_radius = 0, minor_radius = 0, elongation = 1, triangularity = 0, height = 0, &
        current = 0, poloidal_beta = 0.5_dp, internal_inductance = 1, edge = 1
    real(dp) :: field = 0, density = 5.0e19_dp, ion_mass = 2
    ! Zero sheet resistance: no wall. Zero half width: at the distance wall_gap from the plasma
    real(dp) :: wall_gap = 0, wall_half_width = 0, wall_half_height = 0, wall_centre = 0, &
        wall_height = 0, wall_triangularity = 0, wall_sheet_resistance = 0
    integer :: wall_exponent = 2
    real(dp) :: circuit_resistivity(circuits_max) = 0, wire_radius = 0, voltage = 0, delay = 0
    integer :: active_circuit = 0, points = 64, wall_points = 192
    ! Measured over computed growth rate in 19 equilibria of TCV: median, smallest, largest
    ! (docs/vertical-stability.md)
    real(dp), parameter :: measured(3) = [1.57_dp, 1.15_dp, 2.34_dp]
    ! Standard deviations of the input: lengths and gap [m], the others relative
    real(dp) :: elongation_error = 0.02_dp, triangularity_error = 0.03_dp, &
        position_error = 0.01_dp, beta_error = 0.1_dp, inductance_error = 0.1_dp, &
        wall_error = 0.1_dp
    namelist /vertical/ equilibrium, boundary_file, circuit_file, major_radius, minor_radius, &
        elongation, triangularity, height, current, poloidal_beta, internal_inductance, edge, &
        field, density, ion_mass, wall_gap, wall_half_width, wall_half_height, wall_centre, &
        wall_height, wall_triangularity, wall_sheet_resistance, wall_exponent, &
        circuit_resistivity, wire_radius, voltage, delay, active_circuit, points, wall_points, &
        elongation_error, triangularity_error, position_error, beta_error, &
        inductance_error, wall_error
    character(*), parameter :: names(PARAMETERS) = [character(26) :: 'elongation', &
        'triangularity', 'major radius [m]', 'minor radius [m]', 'poloidal beta', &
        'internal inductance', 'height [m]', 'gap to the wall [m]', 'wall resistance [Ohm]', &
        'plasma mass [kg]', 'plasma current [A]', 'voltage [V]', 'delay [s]']
    type(vertical_wall_t) :: wall
    type(vertical_circuits_t) :: circuits
    type(vertical_result_t) :: fine(2), coarse
    real(dp) :: par(PARAMETERS)
    logical :: own_shape
    integer :: st, io
    if (command_argument_count() /= 1) call fail('usage: vertical_stability INPUT')
    call get_command_argument(1, arg)
    open (newunit=io, file=trim(arg), status='old', action='read', iostat=st)
    if (st /= 0) call fail('cannot open '//trim(arg))
    read (io, nml=vertical, iostat=st, iomsg=reason)
    if (st /= 0) call fail('namelist vertical: '//trim(reason))
    close (io)
    if (points < 16 .or. mod(points, 4) /= 0 .or. mod(wall_points, 4) /= 0) &
        call fail('points and wall_points have to be multiples of 4')
    own_shape = equilibrium == '' .and. boundary_file == ''
    call read_circuits()
    call set_parameters()
    wall = vertical_wall_t(present=wall_sheet_resistance > 0, exponent=wall_exponent, &
        centre=wall_centre, height=wall_height, half_width=wall_half_width, &
        half_height=wall_half_height, triangularity=wall_triangularity)
    call solve(points, wall_points, .false., fine(1))
    call solve(points, wall_points, .true., fine(2))
    call solve(points/2, wall_points/2, .false., coarse)
    call report()
contains
    subroutine fail(message)
        character(*), intent(in) :: message
        write (error_unit, '(a)') 'vertical_stability: '//message
        error stop 1
    end subroutine fail

    subroutine read_circuits()
        type(gs_circuit_set_t) :: set
        integer :: count
        allocate (circuits%r(0), circuits%z(0), circuits%radius(0), circuits%turns(0, 0), &
            circuits%resistance(0))
        if (circuit_file == '') return
        call gs_read_coil_table(trim(circuit_file), set, st, reason)
        if (st /= 0) call fail(trim(circuit_file)//': '//trim(reason))
        count = size(set%incidence, 2)
        if (count > circuits_max) call fail('too many circuits')
        ! One value stands for all circuits
        if (circuit_resistivity(2) <= 0) circuit_resistivity = circuit_resistivity(1)
        call vertical_circuits(set, circuit_resistivity(:count), wire_radius, circuits, st)
        if (st /= VERTICAL_OK) call fail('circuit_resistivity, wire_radius or a coil of '// &
            trim(circuit_file))
    end subroutine read_circuits

    subroutine set_parameters()
        par = 0
        par(PAR_ELONGATION) = elongation; par(PAR_TRIANGULARITY) = triangularity
        par(PAR_MAJOR) = major_radius; par(PAR_MINOR) = minor_radius
        par(PAR_HEIGHT) = height; par(PAR_CURRENT) = current
        par(PAR_BETA) = poloidal_beta; par(PAR_INDUCTANCE) = internal_inductance
        par(PAR_GAP) = wall_gap; par(PAR_SHEET) = wall_sheet_resistance
        par(PAR_VOLTAGE) = voltage; par(PAR_DELAY) = delay
    end subroutine set_parameters

    subroutine solve(n, nw, frozen, result)
        integer, intent(in) :: n, nw
        logical, intent(in) :: frozen
        type(vertical_result_t), intent(out) :: result
        type(vertical_plasma_t) :: plasma
        call build_plasma(n, plasma)
        par(PAR_MASS) = density*ion_mass*dalton*2*pi**2*par(PAR_MAJOR)*par(PAR_MINOR)**2 &
            *par(PAR_ELONGATION)
        call vertical_stability_run(plasma, wall, circuits, active_circuit, frozen, par, nw, result)
        if (result%status == VERTICAL_INVALID) &
            call fail('the wall has to enclose the plasma and not the axis')
        if (result%status /= VERTICAL_OK) &
            call fail('inductances or outer field, conductors may overlap')
    end subroutine solve

    subroutine build_plasma(n, plasma)
        integer, intent(in) :: n
        type(vertical_plasma_t), intent(out) :: plasma
        type(vmec_flux_t) :: eq
        real(dp), allocatable :: rz(:, :), bp(:)
        real(dp) :: scale
        if (own_shape) then
            call vertical_plasma_shape(par, n, plasma, st)
            if (st /= VERTICAL_OK) call fail('major_radius > minor_radius, current > 0 and a '// &
                'boundary field without reversal are needed')
        else if (equilibrium /= '') then
            call vmec_flux_read(trim(equilibrium), 1.0_dp, eq, st, reason)
            if (st /= 0) call fail(trim(equilibrium)//': '//trim(reason))
            call vertical_plasma_chart(eq, eq%b0, edge, n, plasma, par, st)
            if (st /= VERTICAL_OK) call stellarator(eq)
        else
            allocate (rz(2, points), bp(points))
            open (newunit=io, file=trim(boundary_file), status='old', action='read', iostat=st)
            if (st /= 0) call fail('cannot open '//trim(boundary_file))
            do st = 1, points
                read (io, *, iomsg=reason, err=1, end=1) rz(:, st), bp(st)
            end do
            close (io)
            call vertical_plasma_points(rz(:, 1:points:points/n), bp(1:points:points/n), plasma, &
                par)
            return
1           call fail(trim(boundary_file)//': points lines R Z Bp are needed')
        end if
        if (.not. own_shape .and. current > 0) then
            ! Same equilibrium at another current
            scale = current/par(PAR_CURRENT)
            plasma%k = plasma%k*scale
            par(PAR_CURRENT) = current
        end if
    end subroutine build_plasma

    !> Averages over the torus and a straight plasma, which needs no net current
    subroutine stellarator(eq)
        type(vmec_flux_t), intent(in) :: eq
        real(dp) :: u(ELLIPSE_ARGUMENTS), rate, slope(ELLIPSE_ARGUMENTS), kappa, share, iota, &
            major, minor, radius, alfven
        call vertical_surface(eq, eq%state%nfp, eq%b0, kappa, share, iota, major, minor, st)
        if (st /= 0) call fail('averages over the flux surfaces')
        alfven = merge(field, eq%b0/major, field > 0)/sqrt(mu0*density*ion_mass*dalton)
        u = [kappa, share, 0.0_dp, abs(iota)*alfven/major, 0.0_dp]
        if (wall_sheet_resistance > 0) then
            call vertical_confocal_wall(kappa, wall_gap/minor, u(ELLIPSE_WALL), radius)
            u(ELLIPSE_TIME) = mu0*radius*minor/(2*wall_sheet_resistance)
        end if
        call vertical_ellipse_growth(u, rate, slope)
        print '(a)', 'Not axisymmetric: straight ellipse of the toroidally averaged edge'
        print '(a, f8.3, a, f7.3, a, f7.3, a, f8.4)', 'R', major, ' m, a', minor, &
            ' m, elongation', kappa, ', transform', iota
        print '(a, f8.4)', 'share of the transform without net current    ', share
        print '(a, f8.4)', 'share that stabilises without a wall          ', &
            vertical_ellipse_threshold(kappa, 1.0_dp)
        print '(a, es11.3)', 'growth rate [1/s]                          ', rate
        print '(a)', 'Ideal MHD of rotating ellipses becomes stable at a share up to 13 % larger.'
        print '(a, 2es11.3)', 'its change per unit of elongation and share', slope(:2)
        stop
    end subroutine stellarator

    subroutine report()
        character(*), parameter :: labels(OUTPUTS) = [character(34) :: 'growth rate [1/s]', &
            'stability margin', 'field index', 'largest controllable shift [m]']
        real(dp) :: spread_of(PARAMETERS), relative
        integer :: i, p
        print '(a, f7.3, a, f7.3, a, f6.3, a, f6.3, a, es10.3, a)', 'R', par(PAR_MAJOR), ' m, a', &
            par(PAR_MINOR), ' m, elongation', par(PAR_ELONGATION), ', triangularity', &
            par(PAR_TRIANGULARITY), ', I', par(PAR_CURRENT), ' A'
        print '(a, es11.3, a, es10.3, a)', 'vertical field', fine(1)%field, &
            ' T, destabilising force', fine(1)%force, ' N/m'
        print '(a, es11.3, a, es10.3, a)', 'growth rate without conductors', fine(1)%inertial, &
            ' 1/s, L/R time of wall and coils', fine(1)%wall_time, ' s'
        spread_of = 0
        spread_of(PAR_ELONGATION) = elongation_error*par(PAR_ELONGATION)
        spread_of(PAR_TRIANGULARITY) = triangularity_error
        spread_of([PAR_HEIGHT, PAR_GAP]) = position_error
        spread_of(PAR_BETA) = beta_error; spread_of(PAR_INDUCTANCE) = inductance_error
        spread_of(PAR_SHEET) = wall_error*par(PAR_SHEET)
        print '(/, a34, 3a11, a13)', '', 'value', 'numerical', 'input', 'frozen flux'
        do i = 1, OUTPUTS
            if (i == OUT_SHIFT .and. active_circuit < 1) cycle
            print '(a, 3es11.3, es13.3)', labels(i), fine(1)%output(i), &
                abs(fine(1)%output(i) - coarse%output(i)), &
                norm2(fine(1)%gradient(i, :)*spread_of), fine(2)%output(i)
        end do
        if (fine(1)%output(OUT_GROWTH) > 0 .and. fine(1)%ideal < 0) &
            print '(a, 3es10.2)', 'Growth rate at the measured/computed ratio of TCV, median '// &
                'and range [1/s]', measured*fine(1)%output(OUT_GROWTH)
        if (fine(1)%force <= 0) then
            print '(a)', 'Stable without conductors.'
            return
        else if (fine(1)%ideal > 0) then
            print '(a)', 'Unstable with ideal conductors: the plasma moves on the Alfven time.'
        end if
        if (.not. own_shape) print '(a)', &
            'The input error leaves out the plasma, whose boundary is given.'
        if (.not. own_shape .and. .not. wall%present) return
        print '(/, a)', 'Relative change of growth rate and margin per relative change of the input'
        do p = 1, PARAMETERS
            if (.not. own_shape .and. p <= PAR_HEIGHT) cycle
            if (.not. any(abs(fine(1)%gradient(:2, p)*par(p)) > 5.0e-4_dp*fine(1)%output(:2))) cycle
            relative = par(p)
            print '(a, 2f10.3)', names(p), relative*fine(1)%gradient(:2, p)/fine(1)%output(:2)
        end do
    end subroutine report
end program vertical_stability
