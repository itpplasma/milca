!! Current quench and runaway electrons after a thermal quench (docs/disruption-runaways.md)
!!
!! Usage: current_quench INPUT, with INPUT a namelist &quench in SI units
!! (doc/user/mhd/disruption-runaways.md, examples/disruption/iter.nml).
program current_quench
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_current_diffusion, only: current_diffusion_t, current_diffusion_build
    use milca_runaway_rates
    use milca_current_quench
    implicit none
    character(1024) :: equilibrium = '', series_file = '', arg, reason
    real(dp) :: major_radius = 0, minor_radius = 0, elongation = 1, wall_ratio = 1.1_dp, field = 0
    ! Zero current: that of the equilibrium. Otherwise j = (1 - r^profile(1))^profile(2)
    real(dp) :: current = 0, profile(2) = [2, 1]
    real(dp) :: hydrogen_density = 0, tritium_fraction = 0, impurity_density = 0, &
        residence = 1.0e19_dp
    character(2) :: impurity = 'Ne'
    logical :: partial_screening = .true., hold_temperature = .false., dreicer = .false.
    real(dp) :: temperature = 5, photon_flux = 0, seed_current_density = 0
    ! Zero wall time: ideal wall
    real(dp) :: wall_time = 0, duration = 0.15_dp, tolerance = 1.0e-3_dp
    ! Relative standard deviations of the input
    real(dp) :: current_error = 0.02_dp, density_error = 0.2_dp, impurity_error = 0.2_dp, &
        temperature_error = 0.3_dp, seed_error = 1
    integer :: cells = 50
    namelist /quench/ equilibrium, major_radius, minor_radius, elongation, wall_ratio, field, &
        current, profile, hydrogen_density, tritium_fraction, impurity, impurity_density, &
        residence, partial_screening, hold_temperature, dreicer, temperature, photon_flux, &
        seed_current_density, wall_time, duration, tolerance, cells, current_error, &
        density_error, impurity_error, temperature_error, seed_error, series_file

    ! Relative errors of the laws, from the publications named in docs/disruption-runaways.md
    real(dp), parameter :: radiation_error = 0.3_dp, conductivity_error = 0.1_dp, &
        avalanche_error = 0.2_dp, critical_error = 0.1_dp, compton_error = 0.5_dp
    real(dp), parameter :: density_unit = 1.0e20_dp
    character(*), parameter :: names(PARAMETERS) = [character(28) :: 'plasma current', &
        'hydrogen density', 'impurity density', 'tritium density', 'photon flux', &
        'magnetic field', 'radiated power, factor', 'conductivity, factor', 'avalanche, factor', &
        'Dreicer rate, factor', 'critical field, factor', 'cross-section', '1/wall time', &
        'seed current density', 'temperature at the start']
    type(quench_geometry_t) :: geometry
    type(quench_plasma_t) :: plasma
    type(quench_result_t) :: result, coarse, other
    real(dp) :: par(PARAMETERS), changed(PARAMETERS), input(PARAMETERS), law(PARAMETERS), free, &
        effective
    real(dp) :: u(ARGUMENTS)
    integer :: st, io, k
    if (command_argument_count() /= 1) call fail('usage: current_quench INPUT')
    call get_command_argument(1, arg)
    open (newunit=io, file=trim(arg), status='old', action='read', iostat=st)
    if (st /= 0) call fail('cannot open '//trim(arg))
    read (io, nml=quench, iostat=st, iomsg=reason)
    if (st /= 0) call fail('namelist quench: '//trim(reason))
    close (io)
    if (cells < 8 .or. .not. wall_ratio >= 1) call fail('cells >= 8 and wall_ratio >= 1 are needed')
    call quench_plasma_build(impurity, residence, plasma, st)
    if (st /= 0) call fail('impurity has to be Ne or Ar and residence at least 1e16 m^-3 s')
    plasma%partial_screening = partial_screening; plasma%hold_temperature = hold_temperature
    call build(cells, geometry)
    par = 1
    par(PAR_CURRENT) = merge(current, abs(geometry%current), current > 0)
    par(PAR_HYDROGEN:PAR_FIELD) = [hydrogen_density/density_unit, impurity_density/density_unit, &
        tritium_fraction*hydrogen_density/density_unit, photon_flux, field]
    par(PAR_WALL:) = [0.0_dp, seed_current_density, temperature]
    if (wall_time > 0) par(PAR_WALL) = 1/wall_time
    if (.not. dreicer) par(PAR_DREICER) = 0
    call current_quench_run(geometry, plasma, par, duration, tolerance, result)
    call build(cells/2, geometry)
    call current_quench_run(geometry, plasma, par, duration, 3*tolerance, coarse)
    call build(cells, geometry)
    changed = par; changed(PAR_DREICER) = 1 - par(PAR_DREICER)
    call current_quench_run(geometry, plasma, changed, duration, tolerance, other)
    if (any([result%status, coarse%status, other%status] == QUENCH_INVALID)) &
        call fail('densities, temperature or duration outside the range of the model')
    if (any([result%status, coarse%status, other%status] /= QUENCH_OK)) call fail('time step')
    call report()
    if (series_file /= '') call write_series()
contains
    subroutine fail(message)
        character(*), intent(in) :: message
        write (error_unit, '(a)') 'current_quench: '//message
        error stop 1
    end subroutine fail

    subroutine build(n, self)
        integer, intent(in) :: n
        type(quench_geometry_t), intent(out) :: self
        type(vmec_flux_t) :: eq
        type(current_diffusion_t) :: state
        if (equilibrium == '') then
            if (.not. (minor_radius > 0 .and. major_radius > minor_radius .and. elongation > 0)) &
                call fail('equilibrium or major_radius > minor_radius > 0 is needed')
            call quench_cylinder(major_radius, minor_radius, elongation, wall_ratio, n, self)
        else
            call vmec_flux_read(trim(equilibrium), 1.0_dp, eq, st, reason)
            if (st /= 0) call fail(trim(equilibrium)//': '//trim(reason))
            ! Only the averages over the surfaces are used, the resistivity here is arbitrary
            call current_diffusion_build(eq, eq%state%nfp, eq%b0, spread(1.0_dp, 1, n + 1), &
                spread(0.0_dp, 1, n + 1), 0.0_dp, .true., state, st)
            if (st /= 0) call fail('averages over the flux surfaces')
            call quench_surfaces(state, wall_ratio, self, st)
            if (st /= 0) call fail('surfaces of '//trim(equilibrium))
            if (major_radius > 0) then
                ! Same shape at another size. The current per flux does not depend on the size
                self%area = self%area*(major_radius/self%major_radius)**2
                self%shape = self%shape*(self%major_radius/major_radius)**2
                self%minor_radius = self%minor_radius*major_radius/self%major_radius
                self%major_radius = major_radius
            end if
            if (.not. field > 0) field = self%field
        end if
        if (current > 0) then
            call quench_profile(self, profile(1), profile(2))
        else if (.not. abs(self%current) > 1) then
            call fail('without net current there is no current quench and no avalanche')
        end if
    end subroutine build

    subroutine report()
        character(*), parameter :: labels(OUTPUTS) = [character(38) :: &
            'quench time, 80 to 20 % over 0.6 [s]', &
            'largest runaway current [A]', 'runaway current at the end [A]', &
            'loop voltage at 99 % ohmic current [V]']
        real(dp) :: relative(PARAMETERS)
        integer :: i
        u = 0
        u(AT_TEMPERATURE) = log(temperature); u(AT_HYDROGEN:) = par(PAR_HYDROGEN:PAR_CRITICAL)
        call runaway_threshold(plasma, u, free, effective)
        print '(a, f8.3, a, f7.3, a, f7.3, a, es10.3, a)', 'R', geometry%major_radius, ' m, a', &
            geometry%minor_radius, ' m (circle of equal area), B', field, ' T, I', &
            par(PAR_CURRENT), ' A'
        print '(a, es10.3, a, es10.3, a)', 'critical field of the free electrons', free, &
            ' V/m, with bound electrons and radiation', effective, ' V/m'
        print '(a, f8.2)', &
            'e-folds of the avalanche for decay of the whole current, complete screening', &
            runaway_folds(plasma, u, quench_flux(geometry, par(PAR_CURRENT)))
        input = 0; law = 0
        input(PAR_CURRENT) = current_error; input(PAR_HYDROGEN) = density_error
        input(PAR_IMPURITY) = impurity_error; input(PAR_TEMPERATURE) = temperature_error
        input(PAR_SEED) = seed_error; input(PAR_PHOTONS) = compton_error
        law(PAR_RADIATION) = radiation_error; law(PAR_CONDUCTIVITY) = conductivity_error
        law(PAR_AVALANCHE) = avalanche_error; law(PAR_CRITICAL) = critical_error
        print '(/, a38, 4a11)', '', 'value', 'numerical', 'input', 'laws'
        do i = 1, OUTPUTS
            relative = result%gradient(i, :)*par
            print '(a, 4es11.3)', labels(i), result%output(i), &
                abs(result%output(i) - coarse%output(i)), norm2(relative*input), norm2(relative*law)
        end do
        print '(3a, es11.3)', 'largest runaway current ', trim(merge('without', 'with   ', &
            dreicer)), ' the Dreicer rate of complete screening [A]', other%output(OUT_RUNAWAY)
        print '(a, 2es10.2, a)', &
            'measured over computed quench time in four discharges of ASDEX Upgrade: 1.6 &
            &to 1.9, so from', result%output(OUT_TIME), 1.9_dp*result%output(OUT_TIME), ' s'
        if (result%output(OUT_TIME) == 0) print '(a)', &
            'The ohmic current stays above 20 %: a channel &
            &without heat conduction reheats, or the duration is too short.'
        if (minval(result%temperature) < 1) print '(a)', &
            'Below 1 eV on the axis: recombination of hydrogen is missing, outside the range &
            &of the model.'
        print '(/, a)', 'Relative change of the output per relative change of the input: &
            &quench time, runaway current, voltage'
        do i = 1, PARAMETERS
            if (.not. abs(par(i)) > 0) cycle
            relative(:3) = par(i)*result%gradient([OUT_TIME, OUT_RUNAWAY, OUT_VOLTAGE], i) &
                /max(abs(result%output([OUT_TIME, OUT_RUNAWAY, OUT_VOLTAGE])), tiny(1.0_dp))
            print '(a, 3f10.3)', names(i), relative(:3)
        end do
        print '(/, a, 3es11.3)', &
            'heat of the plasma, work on runaway electrons, heat of the wall [J]', &
            2*acos(-1.0_dp)*geometry%major_radius*result%energy
    end subroutine report

    subroutine write_series()
        open (newunit=io, file=trim(series_file), status='replace', action='write', iostat=st)
        if (st /= 0) call fail('cannot write '//trim(series_file))
        write (io, '(a)') &
            '# t [s], current [A], runaway current [A], loop voltage on the axis and at the wall [V], &
            &temperature on the axis [eV]'
        do k = 1, size(result%t)
            write (io, '(6es14.6)') result%t(k), result%current(k), result%runaway(k), &
                result%voltage(k), result%wall_voltage(k), result%temperature(k)
        end do
        close (io)
    end subroutine write_series
end program current_quench
