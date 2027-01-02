!! Profiles of T_e, T_i and n_e in time on nested flux surfaces (docs/profile-evolution.md)
!!
!! Usage: profile_evolution INPUT, with INPUT the namelist &profiles of profile_transport and a
!! namelist &evolution (doc/user/mhd/profile-evolution.md, examples/profile-transport/iter-heating.nml).
program profile_evolution
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit, output_unit
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_power_ledger, only: power_ledger_t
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
    type(profile_case_t) :: case
    type(vmec_flux_t) :: eq
    type(profile_geometry_t) :: g, half
    type(profile_input_t) :: last, unused
    type(profile_state_t) :: state, rough, coarse
    type(power_ledger_t) :: ledger
    real(dp) :: value(observables), change(observables, inputs), other(observables, 2), &
        aside(observables, inputs)
    real(dp), allocatable :: rise(:), none(:)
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
    call system_clock(t0, rate)
    print '(a)', '# time [s], central T_e, T_i [eV], n_e [m^-3], stored energy [J], fusion power, '// &
        'heating power, radiation, power through the edge [W]'
    call evolve(case%cells, steps, .true., g, last, state, rise)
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
    ledger = profile_ledger(g, case%model, last, state, trim(arg), rise)
    ! d/dt of the energy by differences of second order over the last steps
    call ledger%write(output_unit, 1.0e-3_dp)
contains
    subroutine fail(message)
        character(*), intent(in) :: message
        write (error_unit, '(a)') 'profile_evolution: '//message
        error stop 1
    end subroutine fail

    subroutine evolve(cells, steps, report, g, now, state, rise)
        !! now: input at the end. rise: change in time of the energy of each cell there [W]
        integer, intent(in) :: cells, steps
        logical, intent(in) :: report
        type(profile_geometry_t), intent(out) :: g
        type(profile_input_t), intent(out) :: now
        type(profile_state_t), intent(out) :: state
        real(dp), allocatable, intent(out) :: rise(:)
        type(profile_input_t) :: plain, before
        real(dp), allocatable :: energy(:, :)
        real(dp) :: dt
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
        if (report) call print_state(0.0_dp, g, now, state)
        do k = 1, steps
            before = now
            now = scaled(plain, k*dt)
            call profile_step(g, case%model, before, now, dt, state)
            if (state%status /= 0) call fail('a time step was not solved, more steps are needed')
            energy(:, 0) = energy(:, 1); energy(:, 1) = energy(:, 2); energy(:, 2) = energy_of(g, now, state)
            if (report .and. mod(k, steps/outputs) == 0) call print_state(k*dt, g, now, state)
        end do
        allocate (rise(0:cells), source=(3*energy(:, 2) - 4*energy(:, 1) + energy(:, 0))/(2*dt))
    end subroutine evolve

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

    subroutine print_state(t, g, now, state)
        real(dp), intent(in) :: t
        type(profile_geometry_t), intent(in) :: g
        type(profile_input_t), intent(in) :: now
        type(profile_state_t), intent(in) :: state
        real(dp) :: value(observables), change(observables, inputs), flux(3, terms, g%n), &
            source(2, 0:g%n), dark
        call profile_observables(g, case%model, now, state, value, change)
        call profile_fluxes(g, case%model, now, state, flux, source, dark)
        print '(f10.4, 9es12.4)', t, value(:6), dark, sum(flux(:2, :, g%n)) + sum(source(:, g%n))
    end subroutine print_state
end program profile_evolution
