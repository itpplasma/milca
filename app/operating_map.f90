program operating_map
    !! Fusion power and gain of a device over density and heating with all limits, the best
    !! operating point, its derivatives and the probability of a gain (docs/operating-map.md):
    !!   operating_map CASE.nml [KNOWLEDGE_DIRECTORY [MAP.csv]]
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64, error_unit, output_unit
    use fortnum_rng, only: rng_t, rng_seed, rng_normal
    use fortnum_status, only: fortnum_status_t
    use milca_chain_case, only: chain_case_t
    use milca_fusion_channels, only: channels
    use milca_model_chain, only: NODE_GIVEN, NODE_RELATION, model_chain_t
    use milca_operating_map, only: limit_t, map_input, map_options_t, moments_t, operating_t, &
        operating_map_t
    use milca_operating_ledger, only: operating_ledger
    use milca_power_ledger, only: power_ledger_t
    use milca_next_measurement, only: candidate_t, candidates_read, learned
    use fortinfer_design, only: expected_after
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_operating_profiles, only: profiles_state
    use milca_profile_case, only: profile_case_t, profile_case_read, profile_case_build
    use milca_profile_geometry, only: profile_geometry_t
    use milca_profile_transport, only: inputs, input_name, profile_input_t, profile_state_t
    implicit none
    type(chain_case_t) :: input
    type(map_options_t) :: options
    type(limit_t), allocatable :: limit(:)
    type(candidate_t), allocatable :: candidate(:)
    type(operating_map_t) :: map
    type(operating_t) :: best
    type(operating_t), allocatable :: design(:)
    real(dp), allocatable :: base(:), none(:)
    character(256) :: file, directory
    character(:), allocatable :: message
    real(dp) :: density, heating, installed
    logical :: ignited

    if (command_argument_count() < 1) &
        call fail('usage: operating_map CASE.nml [KNOWLEDGE_DIRECTORY [MAP.csv]]')
    call get_command_argument(1, file)
    directory = 'knowledge'
    if (command_argument_count() > 1) call get_command_argument(2, directory)
    call input%read(trim(file))
    if (input%message /= '') call fail(input%message)
    call map_input(trim(file), options, limit, message)
    if (message /= '') call fail(message)
    call candidates_read(trim(file), trim(directory), candidate, message)
    if (message /= '') call fail(message)
    call map%init(trim(directory), input, options, limit)
    if (map%message /= '') call fail(map%message)
    allocate (none(size(map%middle)), source=0.0_dp)
    base = map%base(none)
    density = exp(map%middle(map%position('density')))
    heating = exp(map%middle(map%position('auxiliary_power')))
    installed = heating
    if (options%design_heating > 0) heating = options%design_heating
    call map%states(base, density, heating, design, .true.)
    ! The errors outside of the tested ranges belong to the hot state
    if (size(design) > 0) call map%chain%widen(design(size(design))%y)
    print '(a)', '# '//trim(input%title), '', '## Steady states with the heating of the design', ''
    call print_states(design)
    if (size(design) > 0) call print_outside(design(size(design)), &
        'Errors that the case does not state grow by the factor 1 + this distance')
    if (size(design) > 0) call print_ledger(design(size(design)), 'heating of the design')
    call print_reactions(design)
    call map%best(base, best, ignited, 6)
    if (size(design) == 0 .and. best%allowed) call map%chain%widen(best%y)
    print '(a)', '', '## Best operating point', ''
    if (best%allowed) then
        call print_best()
        call print_outside(best, 'Errors that the case does not state grow by the factor 1 + the distance at the '// &
            trim(merge('heating of the design', 'best point           ', size(design) > 0)))
        call print_ledger(best, 'best point')
    else
        print '(a)', 'No steady state keeps all limits.'
    end if
    call print_probability()
    if (options%profiles /= '') call print_profiles()
    call print_sizes()
    if (command_argument_count() > 2) call write_map()

contains

    subroutine fail(text)
        character(*), intent(in) :: text
        write (error_unit, '(a)') 'operating_map: '//text
        error stop 1
    end subroutine fail

    subroutine print_states(op)
        type(operating_t), intent(in) :: op(:)
        character(9) :: stable
        integer :: k
        print '(a)', '| n [1e20 m^-3] | <T_e> [keV] | external [MW] | fusion [MW] | gain | ' &
            //'W [MJ] | tau_E [s] | He [%] | Z_eff | beta [%] | radiation [MW] | ' &
            //'growth [1/s] | |', &
            '|'//repeat('---|', 13)
        do k = 1, size(op)
            associate (o => op(k))
                stable = 'stable'
                if (o%growth > 0) stable = 'feedback'
                print '(a, f0.3, a, f0.2, 2(a, f0.1), a, a, a, f0.1, a, f0.2, 3(a, f0.2), a, ' &
                    //'f0.1, a, es9.2, 3a)', '| ', o%density/1.0e20_dp, ' | ', o%temperature, &
                    ' | ', &
                    max(o%needed, 0.0_dp), ' | ', o%fusion, ' | ', gain(o), ' | ', o%energy, &
                    ' | ', &
                    o%confinement, ' | ', 100*o%helium, ' | ', o%zeff, ' | ', 100*o%beta, ' | ', &
                    o%bremsstrahlung + o%line + o%synchrotron, ' | ', o%growth, ' | ', &
                    trim(stable), ' |'
            end associate
        end do
    end subroutine print_states

    subroutine print_outside(o, error)
        ! Relations used beyond the data behind them
        type(operating_t), intent(in) :: o
        character(*), intent(in) :: error
        type(model_chain_t) :: chain
        integer :: i
        chain = map%chain
        call chain%widen(o%y)
        if (.not. any(chain%node%outside > 0)) return
        print '(a)', '', '| Used outside of its tested range | half widths of the range |', '|---|---|'
        do i = 1, size(chain%node)
            if (chain%node(i)%outside > 0) print '(3a, f5.2, 2a)', '| ', label(i), ' | ', &
                chain%node(i)%outside, trim(merge(', error as stated', '                 ', &
                chain%node(i)%stated)), ' |'
        end do
        print '(/, 2a)', error, '.'
    end subroutine print_outside

    subroutine print_ledger(o, state)
        type(operating_t), intent(in) :: o
        character(*), intent(in) :: state
        type(power_ledger_t) :: ledger
        ledger = operating_ledger(map, o, trim(input%title)//', '//state)
        print '(a)', '', '```'
        call ledger%write(output_unit)
        print '(a)', '```'
    end subroutine print_ledger

    subroutine print_reactions(op)
        ! Neutrons and side reactions of a given fuel
        type(operating_t), intent(in) :: op(:)
        integer :: k, j
        if (.not. map%mixed .or. size(op) == 0) return
        print '(a)', '', '| <T_e> [keV] | fuel ions per electron | neutrons [MW] | '// &
            'reactions of D-T [1/s] | D-D to n | D-D to p | D-He3 |', '|'//repeat('---|', 7)
        do k = 1, size(op)
            print '(a, f0.2, a, f0.3, a, es10.3, 4(a, es10.3), a)', '| ', op(k)%temperature, ' | ', &
                op(k)%fuel, ' | ', op(k)%neutron, (' | ', op(k)%rate(j), j=1, channels), ' |'
        end do
        if (.not. map%beamed) return
        print '(a)', '', '| <T_e> [keV] | largest fast part of an isotope | with beam ions: '// &
            'D-T [1/s] | D-D to n | D-D to p | D-He3 |', '|'//repeat('---|', 6)
        do k = 1, size(op)
            print '(a, f0.2, a, f0.3, 4(a, es10.3), a)', '| ', op(k)%temperature, ' | ', &
                op(k)%fast, (' | ', op(k)%beamed(j), j=1, channels), ' |'
        end do
    end subroutine print_reactions

    function gain(o) result(text)
        type(operating_t), intent(in) :: o
        character(:), allocatable :: text
        character(24) :: buffer
        ! A heating below a thousandth of the fusion power is a root of the balance at zero
        if (o%needed < 1.0e-3_dp*o%fusion) then
            text = 'ignited'
        else
            write (buffer, '(f0.2)') o%fusion/o%needed
            text = trim(buffer)
        end if
    end function gain

    subroutine print_best()
        real(dp), allocatable :: slope(:), part(:)
        real(dp) :: free, power, n, t
        type(moments_t) :: m
        integer :: k, at
        call map%moments(base, best%temperature, m, .true.)
        call map%evaluate(base, (best%density), (best%temperature), m, best, .true.)
        call print_states([best])
        print '(a)', '', '| Limit | used [%] |', '|---|---|'
        do k = 1, size(limit)
            print '(3a, f0.1, a)', '| ', trim(limit(k)%quantity)//' '//trim(merge('>= ', '<= ', &
                limit(k)%least))//' '//bound(limit(k)), ' | ', 100*exp(best%used(k)), ' |'
        end do
        print '(a, f0.1, a)', '| external heating <= installed heating | ', &
            100*max(best%needed, 0.0_dp)/installed, ' |'
        call print_reactions([best])
        call map%start_power(base, best, power, n, t)
        if (power > 1.0e6_dp) print '(/, a)', 'No path below the density limit starts the plasma.'
        if (power <= 1.0e6_dp) print '(/, a, f0.1, a, f0.3, a, f0.1, a)', &
            'Start: ', power, ' MW over the pass at ', &
            n/1.0e20_dp, 'e20 m^-3 and ', t, ' keV.'
        if (best%needed < -1.0e-3_dp*best%fusion) print '(/, a, f0.1, a)', 'The limits leave no ' &
            //'steady state without external heating, ', -best%needed, ' MW are to be radiated.'
        if (ignited) return
        call map%best_change(base, best, slope, free)
        print '(a)', '', 'Derivatives of 1/gain with the point readjusted inside of the limits:', &
            '', '| Input or relation | d(1/gain)/d ln | error [%] | ' &
            //'change of 1/gain by the error |', &
            '|---|---|---|---|'
        part = abs(slope)*map%chain%node%sigma
        do k = 1, min(10, size(part))
            at = maxloc(part, 1)
            if (part(at) <= 0) exit
            print '(3a, f0.4, a, f0.1, a, f0.4, a)', '| ', label(at), ' | ', slope(at), ' | ', &
                100*map%chain%node(at)%sigma, ' | ', part(at), ' |'
            part(at) = 0
        end do
        if (free > 1.0e-2_dp) print '(/, a, es9.2, a)', &
            'The point is no smooth optimum, gradient left over ', free, '.'
    end subroutine print_best

    function bound(l) result(text)
        type(limit_t), intent(in) :: l
        character(:), allocatable :: text
        character(24) :: buffer
        write (buffer, '(g0.4)') l%share*merge(1.0_dp, l%value, l%bound /= '')
        text = trim(buffer)
        if (l%bound /= '') text = text//' '//trim(l%bound)
    end function bound

    function label(i) result(text)
        integer, intent(in) :: i
        character(:), allocatable :: text
        associate (node => map%chain%node(i))
            text = trim(map%tables%quantity(node%quantity)%label)
            if (node%kind == NODE_RELATION) &
                text = text//', '//trim(map%tables%relation(node%relation)%label)
        end associate
    end function label

    subroutine sample_gains(delta, samples, at_design, at_best, power, errors)
        !! Gains with the errors of all inputs and relations: of the hot state at the density and
        !! heating of the design, and of the best state inside of the limits. Ignition counts as
        !! the largest number, no state as 0.
        real(dp), intent(in) :: delta(:)
        integer, intent(in) :: samples
        real(dp), allocatable, intent(out) :: at_design(:), at_best(:), power(:), errors(:, :)
        type(operating_map_t) :: coarse
        type(operating_t) :: op
        type(operating_t), allocatable :: states(:)
        type(rng_t) :: random
        type(fortnum_status_t) :: status
        real(dp), allocatable :: b(:)
        real(dp) :: n, p
        integer :: s
        logical :: burns
        allocate (errors(size(delta), samples), at_design(samples), at_best(samples), &
            power(samples), source=0.0_dp)
        call rng_seed(random, 1_int64, status)
        do s = 1, samples
            call map%chain%draw(random, errors(:, s))
        end do
        coarse = map
        coarse%options%points = min([20, 32], options%points)
        coarse%options%density = options%density*exp(delta(map%position('density')))
        !$omp parallel do default(shared) private(b, n, p, states, op, burns) schedule(dynamic, 16)
        do s = 1, samples
            b = coarse%base(delta + errors(:, s))
            n = exp(map%middle(map%position('density')) + delta(map%position('density')))
            p = heating
            call coarse%states(b, n, p, states, .false.)
            if (size(states) > 0) then
                power(s) = states(size(states))%fusion
                at_design(s) = power(s)/p
            end if
            call coarse%best(b, op, burns, 4)
            if (.not. op%allowed) cycle
            at_best(s) = huge(1.0_dp)
            if (.not. burns) at_best(s) = op%fusion/op%needed
        end do
    end subroutine sample_gains

    subroutine print_probability()
        real(dp), allocatable :: fixed(:), free(:), power(:), errors(:, :), none_drawn(:, :)
        real(dp) :: q(3)
        integer(int64) :: start, finish, rate
        if (options%samples < 1) return
        call system_clock(start, rate)
        call sample_gains(none, options%samples, fixed, free, power, errors)
        call system_clock(finish)
        print '(a)', '', '## Probability with the errors of all inputs and relations', '', &
            '| | density and heating of the design | best point inside of the limits |', &
            '|---|---|---|'
        q = quantiles(power)
        print '(a, 3(f0.0, a))', '| fusion power [MW], median (16 % to 84 %) | ', q(2), &
            ' (', q(1), &
            ' to ', q(3), ') | |'
        print '(5a)', '| gain, median (16 % to 84 %) | ', band(fixed), ' | ', band(free), ' |'
        if (options%design_gain > 0) print '(a, f0.1, 2(a, f0.1), a)', '| gain >= ', &
            options%design_gain, ' [%] | ', 100*share(fixed, options%design_gain), ' | ', &
            100*share(free, options%design_gain), ' |'
        print '(2(a, f0.1), a)', '| ignition [%] | | ', 100*share(free, 1.0e6_dp), ' |'
        print '(a, f0.1, a, f0.1, a)', '| no steady state [%] | ', &
            100*(1 - share(fixed, 1.0e-9_dp)), &
            ' | ', 100*(1 - share(free, 1.0e-9_dp)), ' |'
        print '(/, i0, a, f0.1, a)', options%samples, ' samples, ', &
            real(finish - start, dp)/rate, ' s'
        allocate (none_drawn(inputs, 0))
        call print_next(free >= options%design_gain, errors, none_drawn)
    end subroutine print_probability

    subroutine print_next(reached, errors, drawn)
        ! What each candidate measurement adds to the knowledge if the design gain is reached
        logical, intent(in) :: reached(:)
        real(dp), intent(in) :: errors(:, :), drawn(:, :)
        real(dp) :: y(size(reached)), m(size(reached)), belief(size(reached)), sigma, before, q(3)
        real(dp), allocatable :: after(:), row(:, :)
        integer, allocatable :: order(:)
        real(dp), parameter :: least = 1 !! about the noise of 2000 samples [%]
        integer :: k, i, at
        if (size(candidate) == 0 .or. options%design_gain <= 0) return
        y = merge(1.0_dp, 0.0_dp, reached)
        before = sum(y)/size(y); before = sqrt(before*(1 - before))
        if (before <= 0) return
        allocate (after(size(candidate)), source=huge(1.0_dp)); allocate (row(3, size(candidate)))
        do k = 1, size(candidate)
            associate (c => candidate(k))
                i = findloc(input_name, trim(c%quantity), 1)
                if (i > 0) then
                    if (size(drawn, 2) == 0) cycle
                    m = sqrt(c%common)*drawn(i, :)
                    sigma = sqrt(c%error**2 + (1 - c%common)*sum(drawn(i, :)**2)/size(y))
                else if (c%device == '') then
                    at = map%position(c%quantity)
                    if (at == 0) &
                        call fail('candidate_measurement: '//trim(c%quantity)//' is not needed')
                    m = matmul(map%gain(at, :), errors); sigma = c%error
                else
                    call learned(map%tables, c, map%chain, errors, m, sigma, message)
                    if (message /= '') call fail(message)
                end if
            end associate
            call expected_after(y, m, sigma, after(k), belief)
            q = quantiles(belief); row(:, k) = q
        end do
        print '(a)', '', '### Next measurement', '', '| Candidate | narrower by [%] | ' &
            //'P(gain >= design) after it, 16 % to 84 % [%] | cost [MEUR] | months | ' &
            //'narrower per MEUR [%] |', '|---|---|---|---|---|---|'
        allocate (order(0))
        do k = 1, size(candidate)
            at = minloc(after, 1, [(.not. any(order == i) .and. after(i) < huge(1.0_dp), &
                i=1, size(after))])
            if (at == 0) exit
            order = [order, at]
            associate (c => candidate(at), gained => 100*max(0.0_dp, 1 - after(at)/before))
                if (gained < least) cycle
                print '(3a, f0.1, 2(a, f0.0), a, es8.1, a, f0.0, a, es8.1, a)', '| ', &
                    trim(c%label), ' | ', gained, ' | ', 100*row(1, at), ' to ', 100*row(3, at), ' | ', c%cost, &
                    ' | ', c%months, ' | ', gained/c%cost, ' |'
            end associate
        end do
        print '(/, a, f0.0, a)', 'Candidates that narrow it by less than ', least, &
            ' % are left out.'
    end subroutine print_next

    subroutine print_profiles()
        ! The same balance with calculated profiles in place of the law and the assumed shapes
        type(profile_case_t) :: case
        type(vmec_flux_t) :: eq
        type(profile_geometry_t) :: g
        type(profile_input_t) :: data
        type(profile_state_t) :: state
        type(operating_t) :: op, top
        type(rng_t) :: random
        type(fortnum_status_t) :: status
        real(dp), allocatable :: errors(:, :), draw(:, :), power(:), b(:)
        real(dp) :: q(3), n, p
        character(256) :: reason
        integer(int64) :: start, finish, rate
        integer :: s, i, j, st
        call profile_case_read(trim(options%profiles), case, message)
        ! Their power and pressure do not follow the density and heating of the map
        if (case%fast_ions /= '') message = 'the map takes no table of fast ions'
        if (message /= '') call fail(message)
        if (case%equilibrium /= '') then
            call vmec_flux_read(trim(case%equilibrium), 1.0_dp, eq, st, reason)
            if (st /= 0) call fail(trim(case%equilibrium)//': '//trim(reason))
            call profile_case_build(case, case%cells, g, data, message, eq, eq%state%nfp, eq%b0)
        else
            call profile_case_build(case, case%cells, g, data, message)
        end if
        if (message /= '') call fail(message)
        print '(a)', '', '## Calculated profiles with the heating of the design', ''
        call profiles_state(map, base, case, g, data, density, heating, &
            spread(1.0_dp, 1, inputs), op, state)
        call print_states(pack([op], [op%exists]))
        if (op%exists) call print_ledger(op, 'calculated profiles')
        if (op%exists) print '(/, a, f0.1, a)', 'Released outside of the calculated profile: ', &
            heating - op%needed, ' MW'

        ! Best point on a grid, each point a steady state
        top = operating_t()
        do i = 1, 12
            do j = 1, 12
                n = density*options%density(1)*(options%density(2)/options%density(1)) &
                    **((i - 1)/11.0_dp)
                p = installed*0.05_dp**((j - 1)/11.0_dp)
                call profiles_state(map, base, case, g, data, n, p, spread(1.0_dp, 1, inputs), op, &
                    state)
                if (.not. op%exists) cycle
                if (.not. op%allowed) cycle
                if (top%exists) then
                    if (op%fusion/p <= top%fusion/top%needed) cycle
                end if
                top = op
            end do
        end do
        print '(a)', '', 'Best point inside of the limits, 12 densities and 12 powers:', ''
        call print_states(pack([top], [top%exists]))

        allocate (errors(size(base), options%samples), draw(inputs, options%samples), &
            power(options%samples), source=0.0_dp)
        call rng_seed(random, 2_int64, status)
        do s = 1, options%samples
            call map%chain%draw(random, errors(:, s))
            do i = 1, inputs
                ! Without an error of the fuel the samples stay those of the other inputs
                if (i > 17 .and. .not. case%spread_input(i) > 0) cycle
                call rng_normal(random, draw(i, s))
            end do
            ! One error for the temperature of electrons and ions at the edge
            draw(5, s) = draw(4, s)
        end do
        call system_clock(start, rate)
        !$omp parallel do default(shared) private(b, op, state) schedule(dynamic, 4)
        do s = 1, options%samples
            b = map%base(errors(:, s))
            call profiles_state(map, b, case, g, data, density, heating, &
                exp(case%spread_input*draw(:, s)), op, state)
            if (op%exists) power(s) = op%fusion
        end do
        call system_clock(finish)
        q = quantiles(power)
        print '(/, a, 3(f0.0, a))', 'Fusion power [MW], median (16 % to 84 %): ', q(2), &
            ' (', q(1), &
            ' to ', q(3), ')'
        print '(a, f0.1, a, f0.1, a)', 'gain >= ', options%design_gain, ': ', &
            100*share(power/heating, options%design_gain), ' %'
        print '(a, f0.1, a)', 'no steady state: ', 100*(1 - share(power, 1.0e-9_dp)), ' %'
        print '(i0, a, f0.1, a)', options%samples, ' samples, ', real(finish - start, dp)/rate, ' s'
        call print_next(power/heating >= options%design_gain, errors, &
            draw*spread(case%spread_input, 2, options%samples))
    end subroutine print_profiles

    pure real(dp) function share(value, least)
        real(dp), intent(in) :: value(:), least
        share = real(count(value >= least), dp)/size(value)
    end function share

    function band(value) result(text)
        real(dp), intent(in) :: value(:)
        character(:), allocatable :: text
        character(12) :: part(3)
        real(dp) :: q(3)
        integer :: k
        q = quantiles(value)
        do k = 1, 3
            part(k) = 'ignition'
            if (q(k) < 1.0e6_dp) write (part(k), '(f0.2)') q(k)
        end do
        text = trim(part(2))//' ('//trim(part(1))//' to '//trim(part(3))//')'
    end function band

    function quantiles(value) result(q)
        real(dp), intent(in) :: value(:)
        real(dp) :: q(3), low, high, middle
        real(dp), parameter :: part(3) = [0.16_dp, 0.5_dp, 0.84_dp]
        integer :: k, i, wanted
        ! Bisection over the values themselves, which may be infinite
        do k = 1, 3
            wanted = max(1, nint(part(k)*size(value)))
            low = minval(value); high = maxval(value)
            do i = 1, size(value)
                middle = value(i)
                if (middle < low .or. middle > high) cycle
                if (count(value <= middle) >= wanted) high = min(high, middle)
                if (count(value <= middle) < wanted) low = max(low, middle)
            end do
            q(k) = high
        end do
    end function quantiles

    subroutine print_sizes()
        real(dp), allocatable :: delta(:), fixed(:), free(:), power(:), errors(:, :)
        type(operating_map_t) :: scan
        type(operating_t) :: op
        integer :: i, j
        logical :: burns
        character(12) :: radius
        if (size(options%size)*size(options%field) == 0) return
        print '(a)', '', '## Size and field', '', &
            '| R [m] | B [T] | n [1e20 m^-3] | <T_e> [keV] | ' &
            //'external [MW] | fusion [MW] | gain | gain with errors, median (16 % to 84 %) | ' &
            //'P(gain >= design) [%] |', '|'//repeat('---|', 9)
        scan = map
        do i = 1, size(options%size)
            do j = 1, size(options%field)
                delta = map%scaled(options%size(i), options%field(j))
                scan%options%density = options%density*exp(delta(map%position('density')))
                call scan%best(scan%base(delta), op, burns, 4)
                call sample_gains(delta, max(options%samples/10, 1), fixed, free, power, errors)
                write (radius, '(f0.2)') options%size(i) &
                    *exp(map%middle(map%position('major_radius')))
                if (.not. op%allowed) then
                    print '(3a, f0.2, a, f0.1, a)', '| ', trim(radius), ' | ', options%field(j) &
                        *exp(map%middle(map%position('magnetic_field'))), &
                        ' | | | | | none | | ', 100*share(free, options%design_gain), ' |'
                    cycle
                end if
                print '(3a, f0.2, a, f0.3, a, f0.1, 2(a, f0.1), 5a, f0.1, a)', '| ', trim(radius), &
                    ' | ', options%field(j)*exp(map%middle(map%position('magnetic_field'))), &
                    ' | ', &
                    op%density/1.0e20_dp, ' | ', op%temperature, ' | ', &
                    max(op%needed, 0.0_dp), ' | ', op%fusion, &
                    ' | ', gain(op), ' | ', band(free), ' | ', &
                    100*share(free, options%design_gain), ' |'
            end do
        end do
    end subroutine print_sizes

    subroutine write_map()
        type(operating_t) :: op
        type(moments_t) :: m
        real(dp) :: n, t
        integer :: i, j, k, io
        character(256) :: path
        call get_command_argument(3, path)
        open (newunit=io, file=trim(path), status='replace', action='write')
        write (io, '(*(a))') 'density,temperature_kev,external_mw,fusion_mw,helium,beta', &
            (',', trim(limit(k)%quantity), '_over_limit', k=1, size(limit))
        do j = 1, options%points(2)
            t = options%temperature(1)*(options%temperature(2)/options%temperature(1)) &
                **(real(j - 1, dp)/(options%points(2) - 1))
            call map%moments(base, t, m, .false.)
            do i = 1, options%points(1)
                n = density*options%density(1)*(options%density(2)/options%density(1)) &
                    **(real(i - 1, dp)/(options%points(1) - 1))
                call map%evaluate(base, n, t, m, op, .false.)
                if (op%exists) write (io, '(*(es12.5, :, ","))') n, t, op%needed, op%fusion, &
                    op%helium, op%beta, exp(op%used)
            end do
        end do
        close (io)
    end subroutine write_map
end program operating_map
