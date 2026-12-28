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
    use milca_runaway_kinetics, only: runaway_surface_t, runaway_surface, runaway_kinetics_t, &
        kinetics_build, kinetics_cooling, kinetics_dreicer
    implicit none
    character(1024) :: equilibrium = '', series_file = '', arg, reason
    real(dp) :: major_radius = 0, minor_radius = 0, elongation = 1, wall_ratio = 1.1_dp, field = 0
    ! Zero current: that of the equilibrium. Otherwise j = (1 - r^profile(1))^profile(2)
    real(dp) :: current = 0, profile(2) = [2, 1]
    real(dp) :: hydrogen_density = 0, tritium_fraction = 0, impurity_density = 0, &
        residence = 1.0e19_dp
    character(2) :: impurity = 'Ne'
    logical :: partial_screening = .true., hold_temperature = .false.
    ! Dreicer rate, of the kinetic equation or the formula of complete screening
    logical :: dreicer = .true., kinetic_dreicer = .true.
    real(dp) :: temperature = 5, photon_flux = 0, seed_current_density = 0
    ! Thermal quench: exp(-t/thermal_quench_time) from core_temperature (1 - r^a)^b to temperature
    real(dp) :: core_temperature = 0, temperature_profile(2) = [2, 2], thermal_quench_time = 0
    ! Share of these electrons that the stochastic field leaves, then their confinement time [s],
    ! 0: no loss
    real(dp) :: seed_survival = 1, confinement_time = 0
    ! delta B/B of a stochastic field and diffusivity across the field [m^2/s] for the heat
    real(dp) :: stochastic_field = 0, heat_diffusivity = 1
    ! Zero wall time: ideal wall
    real(dp) :: wall_time = 0, duration = 0.15_dp, tolerance = 1.0e-3_dp
    ! Relative standard deviations of the input
    real(dp) :: current_error = 0.02_dp, density_error = 0.2_dp, impurity_error = 0.2_dp, &
        temperature_error = 0.3_dp, seed_error = 1, thermal_quench_error = 0.5_dp
    integer :: cells = 50
    namelist /quench/ equilibrium, major_radius, minor_radius, elongation, wall_ratio, field, &
        current, profile, hydrogen_density, tritium_fraction, impurity, impurity_density, &
        residence, partial_screening, hold_temperature, dreicer, kinetic_dreicer, temperature, &
        photon_flux, &
        seed_current_density, wall_time, duration, tolerance, cells, current_error, &
        density_error, impurity_error, temperature_error, seed_error, core_temperature, &
        temperature_profile, thermal_quench_time, thermal_quench_error, seed_survival, &
        confinement_time, stochastic_field, heat_diffusivity, series_file

    ! Relative errors of the laws, from the publications named in docs/disruption-runaways.md
    real(dp), parameter :: radiation_error = 0.3_dp, conductivity_error = 0.1_dp, &
        avalanche_error = 0.2_dp, critical_error = 0.1_dp, compton_error = 0.5_dp, &
        dreicer_error = 0.4_dp
    real(dp), parameter :: density_unit = 1.0e20_dp
    character(*), parameter :: names(PARAMETERS) = [character(28) :: 'plasma current', &
        'hydrogen density', 'impurity density', 'tritium density', 'photon flux', &
        'magnetic field', 'radiated power, factor', 'conductivity, factor', 'avalanche, factor', &
        'Dreicer rate, factor', 'critical field, factor', 'loss of runaway electrons', &
        'cross-section', '1/wall time', &
        'seed current density', 'temperature at the start', 'stochastic field', &
        'heat diffusivity']
    type(quench_geometry_t) :: geometry
    type(quench_plasma_t) :: plasma
    type(quench_result_t) :: result, coarse, other, longer, shorter
    real(dp) :: par(PARAMETERS), changed(PARAMETERS), input(PARAMETERS), law(PARAMETERS), free, &
        effective
    real(dp) :: u(ARGUMENTS)
    integer, parameter :: radii = 6
    ! Share of the current of runaway electrons at the start, factor for a longer and a shorter
    ! thermal quench
    real(dp) :: fast(radii) = 0, change(2) = 1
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
    if (thermal_quench_time > 0 .and. (seed_current_density > 0 .or. .not. core_temperature > &
        10*temperature)) call fail('a thermal quench needs core_temperature above ten times &
        &temperature and no seed_current_density')
    call build(cells, geometry)
    par = 1
    par(PAR_CURRENT) = merge(current, abs(geometry%current), current > 0)
    par(PAR_HYDROGEN:PAR_FIELD) = [hydrogen_density/density_unit, impurity_density/density_unit, &
        tritium_fraction*hydrogen_density/density_unit, photon_flux, field]
    par(PAR_WALL:) = [0.0_dp, seed_current_density, temperature, stochastic_field, heat_diffusivity]
    par(PAR_LOSS) = 0
    if (wall_time > 0) par(PAR_WALL) = 1/wall_time
    if (confinement_time > 0) par(PAR_LOSS) = 1/confinement_time
    if (.not. dreicer) par(PAR_DREICER) = 0
    if (kinetic_dreicer .and. partial_screening) then
        u = 0; u(AT_HYDROGEN:) = par(PAR_HYDROGEN:PAR_LOSS)
        call kinetics_dreicer(plasma, u, st)
        if (st /= 0) call fail('kinetic Dreicer rate')
    end if
    if (thermal_quench_time > 0) then
        call hot_tail()
        call build(cells, geometry)
    end if
    call current_quench_run(geometry, plasma, par, duration, tolerance, result)
    call build(cells/2, geometry)
    call current_quench_run(geometry, plasma, par, duration, 3*tolerance, coarse)
    call build(cells, geometry)
    changed = par; changed(PAR_DREICER) = 1 - par(PAR_DREICER)
    call current_quench_run(geometry, plasma, changed, duration, tolerance, other)
    if (thermal_quench_time > 0) then
        fast = min(fast*change(1), 1.0_dp)
        call build(cells, geometry)
        call current_quench_run(geometry, plasma, par, duration, tolerance, longer)
        fast = min(fast*(change(2)/change(1)), 1.0_dp)
        call build(cells, geometry)
        call current_quench_run(geometry, plasma, par, duration, tolerance, shorter)
        seed_error = 0
    end if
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
        if (thermal_quench_time > 0) self%seed = self%shape*sum(self%area)*share(self%s)
    end subroutine build

    elemental real(dp) function share(s)
        !! fast(k) is the value at s = (k - 1)/radii, the edge has none
        real(dp), intent(in) :: s
        real(dp) :: x, values(0:radii)
        integer :: i
        ! It changes by decades. 1e-12 is below the accuracy of the kinetic equation
        values = log(max([fast, 0.0_dp], 1.0e-12_dp))
        x = s*radii; i = min(int(x), radii - 1)
        share = seed_survival*exp(values(i) + (x - i)*(values(i + 1) - values(i)))
    end function share

    subroutine hot_tail()
        !! Runaway electrons of the thermal quench from the kinetic equation, with the field lines
        !! of a cylinder as in the conductivity
        type(runaway_surface_t) :: surface
        type(runaway_kinetics_t) :: grid
        real(dp) :: hot, runaway, s, mean
        integer :: i
        mean = par(PAR_CURRENT)/sum(geometry%area)
        call runaway_surface([1.0_dp], [1.0_dp], 0.1_dp, 1, surface)
        call kinetics_build(surface, temperature, core_temperature, 6.0_dp, 1, grid)
        do i = 1, radii
            s = real(i - 1, dp)/radii
            hot = core_temperature*(1 - s**(temperature_profile(1)/2))**temperature_profile(2)
            if (hot < 10*temperature) cycle
            call cooled(grid, s, hot, thermal_quench_time, runaway)
            fast(i) = runaway/u(AT_CURRENT)
            if (i > 1) cycle
            call cooled(grid, s, hot, thermal_quench_time*(1 + thermal_quench_error), change(1))
            call cooled(grid, s, hot, thermal_quench_time/(1 + thermal_quench_error), change(2))
            change = max(change, 1.0_dp)/max(runaway, 1.0_dp)
        end do
        par(PAR_SEED) = mean
        print '(a, es10.3, a, 6es9.1)', 'thermal quench of', thermal_quench_time, &
            ' s, share of the current of runaway electrons from the axis outwards', fast
        print '(a, 2es9.1)', 'factor on the axis for a longer and a shorter thermal quench', change
    end subroutine hot_tail

    subroutine cooled(grid, s, hot, time, runaway)
        type(runaway_kinetics_t), intent(inout) :: grid
        real(dp), intent(in) :: s, hot, time
        real(dp), intent(out) :: runaway
        u = 0
        u(AT_CURRENT) = par(PAR_CURRENT)*geometry%shape(1 + int(s*cells))
        u(AT_TEMPERATURE) = log(temperature)
        u(AT_HYDROGEN:) = par(PAR_HYDROGEN:PAR_LOSS)
        call kinetics_cooling(grid, plasma, u, hot, time, 60, runaway, st)
        if (st /= 0) call fail('kinetic equation of the thermal quench')
    end subroutine cooled

    subroutine report()
        character(*), parameter :: labels(OUTPUTS) = [character(38) :: &
            'quench time, 80 to 20 % over 0.6 [s]', &
            'largest runaway current [A]', 'runaway current at the end [A]', &
            'loop voltage at 99 % ohmic current [V]']
        real(dp) :: relative(PARAMETERS), ends, fraction
        integer :: i
        u = 0
        u(AT_TEMPERATURE) = log(temperature); u(AT_HYDROGEN:) = par(PAR_HYDROGEN:PAR_LOSS)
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
        law(PAR_DREICER) = dreicer_error
        print '(/, a38, 4a11)', '', 'value', 'numerical', 'input', 'laws'
        do i = 1, OUTPUTS
            relative = result%gradient(i, :)*par
            ends = 0
            if (thermal_quench_time > 0) ends = (longer%output(i) - shorter%output(i))/2
            print '(a, 4es11.3)', labels(i), result%output(i), &
                abs(result%output(i) - coarse%output(i)), norm2([relative*input, ends]), &
                norm2(relative*law)
        end do
        print '(3a, es11.3)', 'largest runaway current ', trim(merge('without', 'with   ', &
            dreicer)), ' the Dreicer mechanism [A]', other%output(OUT_RUNAWAY)
        print '(a, 2es10.2, a)', 'computed over measured quench time in four discharges of ASDEX &
            &Upgrade: 0.6 to 1.4, so from', result%output(OUT_TIME)/[1.4_dp, 0.6_dp], ' s'
        if (result%output(OUT_TIME) == 0) print '(a)', &
            'The ohmic current stays above 20 %: a channel reheats or the duration is too short.'
        u(AT_CURRENT) = par(PAR_CURRENT)*maxval(geometry%shape)
        fraction = dreicer_fraction(plasma, u)
        if (dreicer .and. fraction > 0.05_dp) print '(a, f6.3, a)', 'The field at the start is', &
            fraction, ' of the Dreicer field. Above 0.05 the Dreicer rate is not steady: a higher &
            &temperature at the start is needed.'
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
            '# t [s], current [A], runaway current [A], loop voltage on the axis and at the wall &
            &[V], temperature on the axis [eV]'
        do k = 1, size(result%t)
            write (io, '(6es14.6)') result%t(k), result%current(k), result%runaway(k), &
                result%voltage(k), result%wall_voltage(k), result%temperature(k)
        end do
        close (io)
    end subroutine write_series
end program current_quench
