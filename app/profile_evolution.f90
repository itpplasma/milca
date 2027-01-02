!! Profiles of T_e, T_i and n_e in time on nested flux surfaces (docs/profile-evolution.md)
!!
!! Usage: profile_evolution INPUT, with INPUT the namelist &profiles of profile_transport, a
!! namelist &evolution and, for the current as well, &current (doc/user/mhd/profile-evolution.md, examples/profile-transport/iter-heating.nml).
program profile_evolution
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit, output_unit
    use milca_bootstrap_current, only: power_series
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_power_ledger, only: power_ledger_t
    use milca_plasma_evolution, only: plasma_current_t, plasma_current_begin, plasma_current_set, &
        plasma_step, plasma_inductance
    use milca_profile_case, only: profile_case_t, profile_case_read, profile_case_build, &
        profile_case_solve
    use milca_profile_evolution, only: profile_step, profile_begin
    use milca_profile_geometry, only: profile_geometry_t
    use milca_profile_ledger, only: profile_ledger
    use milca_profile_transport, only: profile_input_t, profile_state_t, profile_observables, &
        profile_fluxes, composition, input_name, observable_name, inputs, observables, terms
    implicit none
    integer, parameter :: corners = 50
    real(dp), parameter :: qe = 1.602176634e-19_dp
    character(1024) :: arg, reason
    character(:), allocatable :: message
    real(dp) :: duration = 0, start_te = 0, start_ti = 0
    integer :: steps = 200, outputs = 10
    !> Factors on the sources, the density and the edge temperatures of &profiles at the times time
    !! [s], linear in between and held outside
    real(dp) :: time(corners) = 0
    real(dp), dimension(corners) :: heat_e = 1, heat_i = 1, beam = 1, particles = 1, density = 1, edge = 1
    namelist /evolution/ duration, steps, outputs, start_te, start_ti, time, heat_e, heat_i, beam, &
        particles, density, edge
    !> The current from its diffusion if this namelist is there. amperes: held at the edge at the times
    !! of &evolution, without it that of the equilibrium. Otherwise loop_voltage [V] and
    !! external_inductance [H]. driven_current: coefficients in s of <J.B>/B0 [A/m^2] of beams and
    !! waves, drive: factor on it in time. equilibrium: VMEC file, without it that of &profiles
    character(1024) :: equilibrium = ''
    real(dp), dimension(corners) :: amperes = 0, loop_voltage = 0, drive = 1
    real(dp) :: external_inductance = 0, driven_current(10) = 0
    logical :: hold_current = .true., bootstrap = .true., with_current = .false.
    integer :: helicity = 0
    namelist /current/ equilibrium, amperes, hold_current, loop_voltage, external_inductance, &
        driven_current, drive, bootstrap, helicity
    type(profile_case_t) :: case
    type(vmec_flux_t) :: eq, field
    type(profile_geometry_t) :: g, half
    type(profile_input_t) :: last, unused
    type(profile_state_t) :: state, rough, coarse
    type(power_ledger_t) :: ledger
    real(dp) :: value(observables), change(observables, inputs), other(observables, 2), &
        aside(observables, inputs)
    real(dp), allocatable :: rise(:), none(:), induced(:)
    integer :: io, st, k, i
    integer(8) :: t0, t1, rate
    if (command_argument_count() /= 1) call fail('usage: profile_evolution INPUT')
    call get_command_argument(1, arg)
    call profile_case_read(trim(arg), case, message)
    if (message /= '') call fail(message)
    if (case%mode_radii > 0 .or. case%kinetic_radii > 0 .or. case%tungsten > 0) &
        call fail('mode_radii, kinetic_radii and tungsten hold for steady profiles only')
    open (newunit=io, file=trim(arg), status='old', action='read')
    read (io, nml=evolution, iostat=st, iomsg=reason)
    if (st /= 0) call fail('namelist evolution: '//trim(reason))
    rewind (io)
    read (io, nml=current, iostat=st, iomsg=reason)
    with_current = st == 0
    if (st /= 0 .and. .not. is_iostat_end(st)) call fail('namelist current: '//trim(reason))
    close (io)
    if (.not. duration > 0 .or. outputs < 1 .or. steps < 2 .or. mod(steps, 2*outputs) /= 0) &
        call fail('duration has to be positive and steps a multiple of twice the outputs')
    do k = 2, corners
        ! Times that were not given repeat the last one
        if (time(k) > time(k - 1)) cycle
        if (any(time(k:) > 0)) call fail('time has to rise')
        time(k:) = huge(1.0_dp)
        exit
    end do
    if (case%equilibrium /= '') then
        call vmec_flux_read(trim(case%equilibrium), 1.0_dp, eq, st, reason)
        if (st /= 0) call fail(trim(case%equilibrium)//': '//trim(reason))
    end if
    if (with_current) then
        if (equilibrium == '') equilibrium = case%equilibrium
        if (equilibrium == '') call fail('namelist current needs an equilibrium')
        call vmec_flux_read(trim(equilibrium), 1.0_dp, field, st, reason)
        if (st /= 0) call fail(trim(equilibrium)//': '//trim(reason))
        if (hold_current .and. (any(abs(loop_voltage) > 0) .or. external_inductance > 0)) &
            call fail('loop_voltage and external_inductance need hold_current = .false.')
        if (any(amperes < 0) .or. (.not. hold_current .and. any(amperes(2:) > 0))) &
            call fail('amperes are positive and, with hold_current = .false., those of the start')
        ! The ohmic heat of the model belongs to a current that stays
        case%model%ohmic = .false.
    end if
    call system_clock(t0, rate)
    reason = ''
    if (with_current) reason = ', current, bootstrap, driven current [A], loop voltage at the edge [V], '// &
        'ohmic heat [W], q next to the axis, li(3)'
    print '(2a)', '# time [s], central T_e, T_i [eV], n_e [m^-3], stored energy [J], fusion power, '// &
        'heating power, radiation, power through the edge [W]', trim(reason)
    call evolve(case%cells, steps, .true., g, last, state, rise, induced)
    call system_clock(t1)
    call evolve(case%cells, steps/2, .false., g, last, rough, none)
    call evolve(case%cells/2, steps, .false., half, unused, coarse, none)
    call profile_observables(g, case%model, last, state, value, change)
    call profile_observables(g, case%model, last, rough, other(:, 1), aside)
    call profile_observables(half, case%model, unused, coarse, other(:, 2), aside)
    ! Second order: a third of the change between both resolutions
    print '(/, a)', '# At the end: rho, T_e [eV], T_i [eV], n_e [m^-3], relative errors of T_e, T_i, '// &
        'n_e by the time steps, by the cells'
    do k = 0, case%cells, max(2, 2*(case%cells/40))
        print '(f7.4, 3es12.4, 6es9.1)', g%rho(k), exp(state%u(:, k)), &
            abs(state%u(:, k) - rough%u(:, k))/3, abs(state%u(:, k) - coarse%u(:, k/2))/3
    end do
    print '(/, a)', '# At the end: value, relative errors by the time steps, the cells, the inputs and '// &
        'the model, largest contribution'
    do k = 1, observables
        if (.not. value(k) > 0) cycle
        i = maxloc(abs(change(k, :)*case%spread_input), 1)
        print '(a, t26, es12.4, 4es10.1, 3x, a)', observable_name(k), value(k), &
            abs(value(k)/other(k, :) - 1)/3, &
            norm2(change(k, [1, 2, 3, 4, 5, 13, 17])*case%spread_input([1, 2, 3, 4, 5, 13, 17])), &
            norm2(change(k, [6, 7, 8, 9, 10, 11, 12, 14, 15, 16])* &
            case%spread_input([6, 7, 8, 9, 10, 11, 12, 14, 15, 16])), trim(input_name(i))
    end do
    print '(a, es9.2, a)', 'time ', (t1 - t0)/real(rate, dp), ' s'
    ledger = profile_ledger(g, case%model, last, state, trim(arg), rise, induced)
    ! d/dt of the energy by differences of second order over the last steps
    call ledger%write(output_unit, 1.0e-3_dp)
contains
    subroutine fail(message)
        character(*), intent(in) :: message
        write (error_unit, '(a)') 'profile_evolution: '//message
        error stop 1
    end subroutine fail

    subroutine evolve(cells, steps, report, g, now, state, rise, induced)
        !! now: input at the end. rise: change in time of the energy of each cell there [W].
        !! induced: heat of the current there [W/m^3], which now contains
        integer, intent(in) :: cells, steps
        logical, intent(in) :: report
        type(profile_geometry_t), intent(out) :: g
        type(profile_input_t), intent(out) :: now
        type(profile_state_t), intent(out) :: state
        real(dp), allocatable, intent(out) :: rise(:)
        real(dp), allocatable, intent(out), optional :: induced(:)
        type(plasma_current_t) :: flow
        type(profile_input_t) :: plain, before
        real(dp), allocatable :: energy(:, :)
        real(dp) :: dt, ampere
        integer :: k
        if (case%equilibrium /= '') then
            call profile_case_build(case, cells, g, plain, message, eq, eq%state%nfp, eq%b0)
        else
            call profile_case_build(case, cells, g, plain, message)
        end if
        if (message /= '') call fail(message)
        now = scaled(plain, 0.0_dp)
        if (min(start_te, start_ti) > 0) then
            associate (x => 1 - (g%rho/g%edge)**2)
                call profile_begin(g, now, now%edge_te + (start_te - now%edge_te)*x, &
                    now%edge_ti + (start_ti - now%edge_ti)*x, state)
            end associate
        else
            call profile_case_solve(case, g, now, state, message)
            if (message /= '') call fail('start: '//message)
        end if
        dt = duration/steps
        allocate (energy(0:cells, 0:2), source=0.0_dp)
        energy(:, 2) = energy_of(g, now, state)
        if (with_current) call begin_current(cells, now, state%u, g, flow, ampere)
        if (report) call print_state(0.0_dp, g, now, state, flow)
        do k = 1, steps
            before = now
            now = scaled(plain, k*dt)
            if (with_current) then
                flow%factor = factor(drive, k*dt)
                if (any(amperes > 0)) ampere = factor(amperes, k*dt)
                call plasma_step(flow, case, g, before, now, dt, ampere, &
                    factor(loop_voltage, k*dt), state)
            else
                call profile_step(g, case%model, before, now, dt, state)
            end if
            if (state%status /= 0) call fail('a time step was not solved, more steps are needed')
            energy(:, 0) = energy(:, 1); energy(:, 1) = energy(:, 2); energy(:, 2) = energy_of(g, now, state)
            if (report .and. mod(k, steps/outputs) == 0) call print_state(k*dt, g, now, state, flow)
        end do
        if (with_current) then
            now%heat_e = now%heat_e + flow%heat
            if (present(induced)) induced = flow%heat
        end if
        allocate (rise(0:cells), source=(3*energy(:, 2) - 4*energy(:, 1) + energy(:, 0))/(2*dt))
    end subroutine evolve

    subroutine begin_current(cells, now, u, g, flow, ampere)
        integer, intent(in) :: cells
        type(profile_input_t), intent(in) :: now
        real(dp), intent(in) :: u(:, :)
        type(profile_geometry_t), intent(inout) :: g
        type(plasma_current_t), intent(out) :: flow
        real(dp), intent(out) :: ampere !! current of the start [A]
        real(dp) :: driven(0:cells), unused
        integer :: j
        do j = 0, cells
            call power_series(driven_current, (j/real(cells, dp))**2, driven(j), unused)
        end do
        ampere = amperes(1)
        call plasma_current_begin(field, field%state%nfp, field%b0, cells, &
            driven, hold_current, external_inductance, flow, ampere, st)
        if (st /= 0) call fail('current of the equilibrium')
        flow%bootstrap = bootstrap; flow%helicity = helicity; flow%factor = factor(drive, 0.0_dp)
        call plasma_current_set(flow, case, g, now, u, factor(loop_voltage, 0.0_dp))
    end subroutine begin_current

    function energy_of(g, now, state) result(w)
        type(profile_geometry_t), intent(in) :: g
        type(profile_input_t), intent(in) :: now
        type(profile_state_t), intent(in) :: state
        real(dp) :: w(0:g%n)
        real(dp) :: main, ions, pair
        integer :: k
        do k = 0, g%n
            call composition(case%model, main, ions, pair, input=now, nodes=[k])
            w(k) = 1.5_dp*qe*g%volume(k)*exp(state%u(3, k))*(exp(state%u(1, k)) + ions*exp(state%u(2, k)))
        end do
    end function energy_of

    real(dp) function factor(values, t)
        real(dp), intent(in) :: values(:), t
        integer :: k
        k = count(time <= t)
        if (k == 0) then
            factor = values(1)
        else if (k == corners) then
            factor = values(k)
        else if (time(k + 1) > 0.5_dp*huge(1.0_dp)) then
            factor = values(k)
        else
            factor = values(k) + (values(k + 1) - values(k))*(t - time(k))/(time(k + 1) - time(k))
        end if
    end function factor

    function scaled(plain, t) result(now)
        type(profile_input_t), intent(in) :: plain
        real(dp), intent(in) :: t
        type(profile_input_t) :: now
        integer :: i
        now = plain
        now%heat_e = factor(heat_e, t)*now%heat_e; now%heat_i = factor(heat_i, t)*now%heat_i
        now%particles = factor(particles, t)*now%particles
        now%density = factor(density, t)*now%density
        now%edge_te = factor(edge, t)*now%edge_te; now%edge_ti = factor(edge, t)*now%edge_ti
        if (.not. allocated(now%beam)) return
        do i = 1, size(now%beam)
            now%beam(i)%births = factor(beam, t)*now%beam(i)%births
        end do
    end function scaled

    subroutine print_state(t, g, now, state, flow)
        real(dp), intent(in) :: t
        type(profile_geometry_t), intent(in) :: g
        type(profile_input_t), intent(in) :: now
        type(profile_state_t), intent(in) :: state
        type(plasma_current_t), intent(in) :: flow
        real(dp) :: value(observables), change(observables, inputs), flux(3, terms, g%n), &
            source(2, 0:g%n), dark
        type(profile_input_t) :: full
        full = now
        if (with_current) full%heat_e = full%heat_e + flow%heat
        call profile_observables(g, case%model, full, state, value, change)
        call profile_fluxes(g, case%model, full, state, flux, source, dark)
        if (.not. with_current) then
            print '(f10.4, 9es12.4)', t, value(:6), dark, sum(flux(:2, :, g%n)) + sum(source(:, g%n))
            return
        end if
        print '(f10.4, *(es12.4))', t, value(:6), dark, sum(flux(:2, :, g%n)) + sum(source(:, g%n)), &
            [flow%current, flow%bootstrap_current, flow%driven_current, flow%edge_voltage, &
            flow%ohmic, g%q(1), plasma_inductance(flow, g%major)]
    end subroutine print_state
end program profile_evolution
