program test_power_ledger
    !! Account of power, particles and reactions against a balance added up by hand, conservation
    !! of charge and mass, published balances of discharges and central differences.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_power_ledger
    implicit none
    logical :: failed = .false.
    character(16) :: argument

    call get_command_argument(1, argument)
    if (any(argument == [character(16) :: 'unlike', 'share', 'boundary'])) then
        call unlike(argument)
        stop
    end if
    call names()
    call nuclei()
    call by_hand()
    call missing()
    call derivatives()
    call round_trip()
    call averages()
    call jet_hot_ions()
    call jet_optimised_shear(42746, [18.0_dp, 2.0_dp, 0.2_dp, 1.6_dp, 2.6_dp, 0.7_dp, 11.0_dp, &
        9.0_dp], [0.5_dp, 0.05_dp, 0.05_dp, 0.05_dp, 0.05_dp, 0.05_dp, 0.5_dp, 0.5_dp], 1.1_dp)
    call jet_optimised_shear(42940, [20.0_dp, 3.0_dp, 0.3_dp, 1.5_dp, 2.9_dp, 0.5_dp, 10.0_dp, &
        8.4_dp], [0.5_dp, 0.05_dp, 0.05_dp, 0.05_dp, 0.05_dp, 0.05_dp, 0.5_dp, 0.05_dp], 0.8_dp)
    call tftr(68522, 30.8_dp, 5.4_dp, 2.1_dp, 0.19_dp)
    call tftr(76778, 33.7_dp, 6.5_dp, 7.5_dp, 0.24_dp)
    call tftr(80539, 39.6_dp, 6.9_dp, 0.0_dp, 0.18_dp)
    call tftr(83546, 17.4_dp, 4.9_dp, 3.0_dp, 0.34_dp)
    call iter()
    if (failed) error stop 1

contains

    subroutine check(name, value, reference, limit)
        character(*), intent(in) :: name
        real(dp), intent(in) :: value, reference, limit
        print '(a44, 2es15.7, 2es10.2)', name, value, reference, value - reference, limit
        failed = failed .or. .not. abs(value - reference) <= limit
    end subroutine check

    subroutine require(name, holds)
        character(*), intent(in) :: name
        logical, intent(in) :: holds
        if (.not. holds) print '(2a)', 'FAILED: ', name
        failed = failed .or. .not. holds
    end subroutine require

    subroutine unlike(what)
        !! What does not hold the unlike share compares. The last quotient has to stop.
        character(*), intent(in) :: what
        type(power_ledger_t) :: a, b
        real(dp) :: ratio
        a = example(); b = a; b%line_share = 1
        ratio = a%get(LOSS_THERMAL)/b%get(LOSS_THERMAL)
        if (what == 'share') ratio = a%get(LOSS_REDUCED)/b%get(LOSS_REDUCED)
        b%boundary = 0.9_dp
        if (what == 'boundary') ratio = a%get(W_THERMAL)/b%get(W_THERMAL)
        if (what == 'unlike') ratio = a%get(GAIN_INPUT)/a%get(GAIN_AUXILIARY)
        print *, 'no stop', ratio
    end subroutine unlike

    subroutine names()
        type(entry_t) :: e
        integer :: at
        do at = 1, entries
            e = entry_of(at)
            call require('entry '//trim(e%name), entry_find(trim(e%name)) == at .and. &
                e%unit /= '' .and. e%text /= '')
        end do
        call require('unknown name', entry_find('power') == 0)
    end subroutine names

    subroutine nuclei()
        !! One reaction of each channel: charge, nucleons and energy from the masses of the
        !! atomic mass evaluation 2020 as excess over A u in MeV. Two bodies share the energy in
        !! the inverse ratio of their masses.
        real(dp), parameter :: excess(ions) = [7.288971_dp, 13.135723_dp, 14.949811_dp, &
            14.931219_dp, 2.424916_dp], neutron = 8.071318_dp, u = 931.494102_dp
        integer, parameter :: z(ions) = [1, 1, 1, 2, 2], a(ions) = [1, 2, 3, 3, 4]
        real(dp) :: change(ions), row(entries), energy, free
        type(power_ledger_t) :: l
        integer :: channel, ion, pair, other, free_neutrons, partner
        do channel = 1, channels
            do ion = 1, ions
                row = balance_row(BALANCE_NEUTRON + 3*(ion - 1) + 2)
                change(ion) = row(reaction(channel, PAIR_THERMAL))
                row = balance_row(BALANCE_NEUTRON + 3*(ion - 1) + 3)
                change(ion) = change(ion) - row(reaction(channel, PAIR_THERMAL))
            end do
            call check('charge', dot_product(change, real(z, dp)), 0.0_dp, 0.0_dp)
            free = -dot_product(change, real(a, dp)); free_neutrons = nint(free)
            energy = -dot_product(change, excess) - free*neutron
            call check('energy of the reaction [MeV]', reaction_energy(channel), energy, &
                merge(1.0e-3_dp, 5.0e-4_dp, channel == CHANNEL_DT))
            call require('a neutron or none', free_neutrons == merge(1, 0, channel <= CHANNEL_DDN))
            ! Alone in the plasma, each kind of pairs with its own rate
            do other = 1, channels
                do pair = 1, pairs
                    call l%set(reaction(other, pair), merge(real(pair, dp), 0.0_dp, other == channel))
                end do
            end do
            call l%derive()
            call check('neutrons of 6 reactions', l%value(NEUTRON_RATE), 6*free, 1.0e-12_dp)
            if (free_neutrons == 0) cycle
            partner = maxloc(change, 1)
            associate (heavy => a(partner)*u + excess(partner), light => u + neutron)
                ! Energy and momentum with the speed of light. The masses give 14.03 MeV for D-T, the
                ! customary value differs by 0.04 MeV
                call check('energy of the neutron [MeV]', neutron_energy(channel), &
                    energy*(energy + 2*heavy)/(2*(heavy + light + energy)), &
                    merge(5.0e-2_dp, 2.0e-3_dp, channel == CHANNEL_DT))
            end associate
        end do
    end subroutine nuclei

    function example() result(l)
        !! Beams of 40 MW, 10 MW of waves, D-T with beam-target reactions. Added up by hand.
        type(power_ledger_t) :: l
        real(dp), parameter :: rate = 1.0e19_dp, joule = 1.602176634e-19_dp
        real(dp) :: charged
        integer :: ion, flow
        l%title = 'example'
        charged = (2*3.52_dp + 0.5_dp*(3.269_dp - 2.449_dp) + 0.5_dp*4.033_dp)*rate*joule
        call l%set(W_THERMAL, 30.0_dp); call l%set(W_FAST, 6.0_dp)
        call l%set(W_DIAMAGNETIC, 37.0_dp); call l%set(DW_DIAMAGNETIC, 3.5_dp)
        call l%set(P_BEAM, 40.0_dp, ORIGIN_GIVEN)
        call l%set(P_ELECTRON_CYCLOTRON, 7.0_dp, ORIGIN_GIVEN)
        call l%set(P_ION_CYCLOTRON, 3.0_dp, ORIGIN_GIVEN)
        call l%set(P_OTHER, 9.0_dp, ORIGIN_NEGLECTED)
        call l%set(P_OHMIC, 0.5_dp)
        call l%set(P_SHINE, 2.0_dp); call l%set(P_MISSED, 1.0_dp); call l%set(P_UNABSORBED, 0.7_dp)
        call l%set(P_FAST_BORN, 39.5_dp); call l%set(P_DIRECT, 6.8_dp)
        call l%set(P_PROMPT, 1.5_dp); call l%set(P_COLLISIONAL, 0.9_dp)
        call l%set(P_EXCHANGE, 0.6_dp); call l%set(P_FAST_LOST, 0.0_dp, ORIGIN_NEGLECTED)
        call l%set(P_TO_ELECTRONS, 12.0_dp); call l%set(P_TO_IONS, 20.0_dp)
        call l%set(P_THERMALISED, 2.5_dp); call l%set(DW_FAST, 2.0_dp + charged)
        call l%set(P_BREMSSTRAHLUNG, 3.0_dp); call l%set(P_LINE, 1.2_dp)
        call l%set(P_SYNCHROTRON, 0.3_dp); call l%set(P_RADIATED, 0.0_dp, ORIGIN_NEGLECTED)
        call l%set(P_ATOMS, 0.8_dp); call l%set(P_TRANSPORT, 35.5_dp)
        call l%set(DW_THERMAL, 1.0_dp)
        call l%set(reaction(CHANNEL_DT, PAIR_THERMAL), 1.2_dp*rate)
        call l%set(reaction(CHANNEL_DT, PAIR_BEAM_TARGET), 0.8_dp*rate)
        call l%set(reaction(CHANNEL_DT, PAIR_BEAM_BEAM), 0.0_dp, ORIGIN_NEGLECTED)
        call l%set(reaction(CHANNEL_DDN, PAIR_THERMAL), 0.5_dp*rate)
        call l%set(reaction(CHANNEL_DDP, PAIR_THERMAL), 0.5_dp*rate)
        do ion = 2, 3
            call l%set(reaction(ion, PAIR_BEAM_TARGET), 0.0_dp, ORIGIN_NEGLECTED)
            call l%set(reaction(ion, PAIR_BEAM_BEAM), 0.0_dp, ORIGIN_NEGLECTED)
        end do
        do flow = 1, pairs
            call l%set(reaction(CHANNEL_DHE3, flow), 0.0_dp, ORIGIN_NEGLECTED)
        end do
        call l%set(P_CHARGED, charged)
        call l%set(P_NEUTRON, (2*14.07_dp + 0.5_dp*2.449_dp)*rate*joule)
        call l%set(P_FUSION, (2*17.59_dp + 0.5_dp*3.269_dp + 0.5_dp*4.033_dp)*rate*joule)
        call l%set(P_CHARGED_THERMAL, 2.0_dp)
        do ion = 1, ions
            do flow = 1, flows
                call l%set(particle(ion, flow), 0.0_dp)
            end do
        end do
        call l%set(particle(ION_D, FLOW_FUELLED), 9*rate)
        call l%set(particle(ION_D, FLOW_INJECTED), 3*rate)
        call l%set(particle(ION_D, FLOW_BURNT), 4*rate)
        call l%set(particle(ION_D, FLOW_LOST), 6*rate)
        call l%set(particle(ION_D, FLOW_RATE), 2*rate)
        call l%set(particle(ION_T, FLOW_FUELLED), 5*rate)
        call l%set(particle(ION_T, FLOW_BORN), 0.5_dp*rate)
        call l%set(particle(ION_T, FLOW_BURNT), 2*rate)
        call l%set(particle(ION_T, FLOW_LOST), 3.5_dp*rate)
        call l%set(particle(ION_H, FLOW_BORN), 0.5_dp*rate)
        call l%set(particle(ION_H, FLOW_LOST), 0.5_dp*rate)
        call l%set(particle(ION_HE3, FLOW_BORN), 0.5_dp*rate)
        call l%set(particle(ION_HE3, FLOW_LOST), 0.5_dp*rate)
        call l%set(particle(ION_HE4, FLOW_BORN), 2*rate)
        call l%set(particle(ION_HE4, FLOW_LOST), 2*rate)
        call l%derive()
    end function example

    subroutine by_hand()
        type(power_ledger_t) :: l, off
        real(dp), parameter :: tight = 1.0e-13_dp
        real(dp) :: row(entries), defect, relative
        integer :: at, k, status
        l = example()
        do k = 1, balances
            call l%balance(k, defect, relative, status)
            call require('balance '//trim(balance_name(k)), status == VERDICT_CLOSED)
        end do
        ! Each term counts: a change by 1e-9 of it opens every balance it belongs to
        do k = 1, balances
            row = balance_row(k)
            do at = 1, entries
                if (.not. abs(row(at)*l%value(at)) > 0) cycle
                off = l; off%value(at) = off%value(at)*(1 + 1.0e-9_dp)
                call off%balance(k, defect, relative, status)
                call require('change of a term in '//trim(balance_name(k)), &
                    status == VERDICT_VIOLATED)
                call require('closes', .not. off%closes())
            end do
        end do
        associate (v => l%value)
            call check('heat to the plasma less dW/dt', v(LOSS_THERMAL), 40.8_dp, tight*41)
            call check('the same less radiation, a third', v(LOSS_REDUCED), 37.1_dp, tight*41)
            call check('loss of the plasma', v(LOSS_CONFINED), 43.8_dp, tight*50)
            call check('launched less dW/dt', v(LOSS_INPUT), 47.5_dp - v(P_CHARGED), tight*50)
            call check('absorbed', v(LOSS_ABSORBED), 46.8_dp + v(P_CHARGED), tight*50)
            call check('absorbed less exchange and dW/dt', v(LOSS_DIAMAGNETIC), &
                42.7_dp + v(P_CHARGED), tight*50)
            call check('confinement, thermal', v(TAU_THERMAL), 30/40.8_dp, tight)
            call check('confinement, reduced', v(TAU_REDUCED), 30/37.1_dp, tight)
            call check('confinement, input', v(TAU_INPUT), 36/(47.5_dp - v(P_CHARGED)), tight)
            call check('confinement, absorbed', v(TAU_ABSORBED), 37/(46.8_dp + v(P_CHARGED)), tight)
            call check('confinement, all losses', v(TAU_CONFINED), 37/43.8_dp, tight)
            call check('confinement, diamagnetic', v(TAU_DIAMAGNETIC), &
                37/(42.7_dp + v(P_CHARGED)), &
                tight)
            call check('gain, launched', v(GAIN_AUXILIARY), v(P_FUSION)/50, tight)
            call check('gain, with ohmic', v(GAIN_INPUT), v(P_FUSION)/50.5_dp, tight*2)
            call check('gain, absorbed', v(GAIN_ABSORBED), v(P_FUSION)/46.3_dp, tight*2)
            call check('gain, steady', v(GAIN_STEADY), v(P_FUSION)/(43.8_dp - v(P_CHARGED)), &
                tight*2)
            call check('gain, thermal', v(GAIN_THERMAL), (1.2_dp*17.59_dp + 0.5_dp*(3.269_dp &
                + 4.033_dp))*1.602176634_dp/38.8_dp, tight*2)
            call check('neutrons', v(NEUTRON_RATE), 2.5e19_dp, tight*2.5e19_dp)
        end associate
    end subroutine by_hand

    subroutine missing()
        !! An unknown term leaves the balance open and what needs it unknown. A remainder closes
        !! its balance without a test.
        type(power_ledger_t) :: l
        real(dp) :: defect, relative, tangent(entries)
        integer :: status
        l = example()
        l%origin(P_SHINE) = ORIGIN_UNKNOWN ! The derived entries of before have to go
        call l%derive()
        call l%balance(BALANCE_EXTERNAL, defect, relative, status)
        call require('open balance', status == VERDICT_OPEN)
        call require('absorbed power needs the shine-through', &
            all(l%origin([LOSS_ABSORBED, TAU_ABSORBED, GAIN_ABSORBED, &
                GAIN_STEADY]) == ORIGIN_UNKNOWN))
        call require('the input does not', &
            all(l%origin([LOSS_INPUT, GAIN_INPUT, LOSS_THERMAL]) == ORIGIN_CALCULATED))
        call l%set(P_SHINE, 2.0_dp, ORIGIN_REMAINDER)
        call l%balance(BALANCE_EXTERNAL, defect, relative, status)
        call require('trivial balance', status == VERDICT_TRIVIAL)
        call l%set(P_SHINE, 3.0_dp, ORIGIN_REMAINDER)
        call l%balance(BALANCE_EXTERNAL, defect, relative, status)
        call require('wrong remainder', status == VERDICT_VIOLATED)
        ! What the fast ions get, taken as the remainder of the launched power, leaves the fast
        ! balance a test
        l = example(); l%origin(P_FAST_BORN) = ORIGIN_REMAINDER
        call l%balance(BALANCE_EXTERNAL, defect, relative, status)
        call require('balance of the remainder', status == VERDICT_TRIVIAL)
        call l%balance(BALANCE_FAST, defect, relative, status)
        call require('next balance with it', status == VERDICT_CLOSED)
        l%origin(P_SHINE) = ORIGIN_UNKNOWN
        call l%balance(BALANCE_FAST, defect, relative, status)
        call require('next balance if the first is open', status == VERDICT_TRIVIAL)
        ! Radiation and dW/dt that are not split close what treats the parts alike and leave the
        ! rest unknown
        l = example(); l%origin(LOSS_THERMAL:NEUTRON_RATE) = ORIGIN_UNKNOWN
        call contain(l, [P_BREMSSTRAHLUNG, P_LINE, P_SYNCHROTRON])
        call l%balance(BALANCE_THERMAL, defect, relative, status)
        call require('sum is missing', status == VERDICT_VIOLATED)
        call l%set(P_RADIATED, 4.5_dp); call l%derive()
        call l%balance(BALANCE_THERMAL, defect, relative, status)
        call require('sum of the radiation', status == VERDICT_CLOSED)
        call require('parts of the radiation', l%origin(LOSS_REDUCED) == ORIGIN_UNKNOWN .and. &
            l%origin(LOSS_THERMAL) == ORIGIN_CALCULATED)
        l = example(); defect = l%value(LOSS_CONFINED)
        l%origin(LOSS_THERMAL:NEUTRON_RATE) = ORIGIN_UNKNOWN
        call l%set(DW_TOTAL, l%value(DW_THERMAL) + l%value(DW_FAST))
        call contain(l, [DW_THERMAL, DW_FAST]); call l%derive()
        call check('dW/dt as a sum', l%value(LOSS_CONFINED), defect, 1.0e-12_dp)
        call require('dW/dt of the thermal plasma', l%origin(LOSS_THERMAL) == ORIGIN_UNKNOWN)
        call l%balance(BALANCE_FAST, defect, relative, status)
        call require('dW/dt of the fast ions', status == VERDICT_OPEN)
        ! A published value stays as it is and keeps its own change
        l = example(); call l%set(TAU_THERMAL, 0.8_dp, ORIGIN_GIVEN); call l%derive()
        call require('given value', abs(l%value(TAU_THERMAL) - 0.8_dp) <= 0)
        tangent = 0; tangent(W_THERMAL) = 1; tangent = l%change(tangent)
        call require('change of a given value', .not. abs(tangent(TAU_THERMAL)) > 0 .and. &
            tangent(TAU_INPUT) > 0)
        ! Ignited: no launched power, no such gain
        l = example(); l%origin(LOSS_THERMAL:NEUTRON_RATE) = ORIGIN_UNKNOWN
        l%value([P_BEAM, P_ELECTRON_CYCLOTRON, P_ION_CYCLOTRON]) = 0
        call l%derive()
        call require('ignited', l%origin(GAIN_AUXILIARY) == ORIGIN_UNKNOWN)
    end subroutine missing

    subroutine derivatives()
        type(power_ledger_t) :: l, up, down
        real(dp) :: tangent(entries), change(entries), central, step
        integer :: at, k
        l = example(); step = 1.0e-4_dp
        do k = 1, entries
            tangent(k) = l%value(k)*sin(3.0_dp*k)
        end do
        change = l%change(tangent)
        up = l; down = l
        up%value = l%value + step*tangent; down%value = l%value - step*tangent
        call up%derive(); call down%derive()
        do at = LOSS_THERMAL, NEUTRON_RATE
            central = (up%value(at) - down%value(at))/(2*step)
            ! step^2 times the third derivative and rounding over step
            call check('derivative', change(at), central, 1.0e-6_dp*abs(l%value(at)))
        end do
    end subroutine derivatives

    subroutine round_trip()
        type(power_ledger_t) :: l, copy
        character(:), allocatable :: message
        character(80) :: line(4)
        integer :: io, k
        l = example(); l%boundary = 0.9_dp
        open (newunit=io, status='scratch')
        write (io, '(a)') 'a line of the program'
        call l%write(io)
        rewind (io); call copy%read(io, message); close (io)
        call require('read: '//message, message == '')
        call require('same values', all(abs(copy%value - l%value) <= 0) .and. &
            all(copy%origin == l%origin) .and. copy%title == l%title .and. &
            abs(copy%line_share - l%line_share) <= 0 .and. abs(copy%boundary - l%boundary) <= 0)
        line = [character(80) :: 'p_heat 1 MW given', 'p_beam 1 W given', 'p_beam 1 MW guessed', &
            'p_beam one MW given']
        do k = 1, size(line)
            open (newunit=io, status='scratch')
            write (io, '(a)') '# ledger x', trim(line(k)), '# end of ledger'
            rewind (io); call copy%read(io, message); close (io)
            call require('refused: '//trim(line(k)), message /= '')
        end do
        open (newunit=io, status='scratch')
        write (io, '(a)') '# ledger x', 'p_beam 1 MW given', 'p_beam 2 MW given', '# end of ledger'
        rewind (io); call copy%read(io, message); close (io)
        call require('refused: twice', message /= '')
        open (newunit=io, status='scratch')
        write (io, '(a)') '# ledger x', 'p_beam 1 MW given'
        rewind (io); call copy%read(io, message); close (io)
        call require('refused: cut off', message /= '')
    end subroutine round_trip

    subroutine averages()
        !! n = 1 - rho^2 in a cylinder: 2/3 over the radius, 1/2 over the volume. The error of
        !! linear pieces falls with the square of the step.
        real(dp), allocatable :: rho(:)
        real(dp) :: line(2), mean(2)
        integer :: k, i, n
        do k = 1, 2
            n = 20*k
            rho = [(i/real(n, dp), i=0, n)]
            call density_averages(rho, 1 - rho**2, 2*rho, line(k), mean(k))
        end do
        call check('mean over the radius', line(2), 2.0_dp/3, 1.0_dp/(6*40**2)*1.001_dp)
        call check('mean over the volume', mean(2), 0.5_dp, 1.0_dp/(6*40**2)*1.001_dp)
        call check('order, radius', log((line(1) - 2.0_dp/3)/(line(2) - 2.0_dp/3))/log(2.0_dp), &
            2.0_dp, 0.01_dp)
        call check('order, volume', log((mean(1) - 0.5_dp)/(mean(2) - 0.5_dp))/log(2.0_dp), &
            2.0_dp, &
            0.01_dp)
        call check('transform at 2/3', at_two_thirds(rho, 0.3_dp + 0.6_dp*rho - 0.9_dp*rho**2), &
            0.3_dp + 0.4_dp - 0.4_dp, 1.0e-14_dp)
    end subroutine averages

    real(dp) function spread_of(l, half, at) result(width)
        !! Largest change of a derived entry for values anywhere within their printed digits
        type(power_ledger_t), intent(in) :: l
        real(dp), intent(in) :: half(entries)
        integer, intent(in) :: at
        real(dp) :: tangent(entries), change(entries)
        integer :: k
        width = 0
        do k = 1, entries
            if (.not. half(k) > 0) cycle
            tangent = 0; tangent(k) = half(k)
            change = l%change(tangent); width = width + abs(change(at))
        end do
    end function spread_of

    subroutine jet_hot_ions()
        !! JET 42976 at 13.13 s: Keilhacker et al., JET-P(98)36, Table II and its footnote
        type(power_ledger_t) :: l
        real(dp) :: half(entries), rate, share
        l%title = 'JET 42976'; half = 0
        call l%set(P_BEAM, 22.3_dp); call l%set(P_ION_CYCLOTRON, 3.1_dp)
        call l%set(P_OHMIC, 25.7_dp - 22.3_dp - 3.1_dp); half(P_OHMIC) = 0.05_dp
        call l%set(P_ELECTRON_CYCLOTRON, 0.0_dp, ORIGIN_NEGLECTED)
        call l%set(P_OTHER, 0.0_dp, ORIGIN_NEGLECTED)
        ! Heat to the thermal plasma: 21.9 MW from outside, through fast ions or not, with ohmic
        call l%set(P_DIRECT, 21.9_dp - l%value(P_OHMIC)); half(P_DIRECT) = 0.05_dp
        call l%set(P_FAST_HEAT, 1.62_dp); half(P_FAST_HEAT) = 0.005_dp
        call contain(l, [P_TO_ELECTRONS, P_TO_IONS, P_THERMALISED])
        call l%set(DW_THERMAL, 10.3_dp); half(DW_THERMAL) = 0.05_dp
        call l%set(W_THERMAL, 12.0_dp); half(W_THERMAL) = 0.05_dp
        call l%set(P_FUSION, 14.2_dp); half(P_FUSION) = 0.05_dp
        rate = 5.0e18_dp; share = 0.61_dp
        call reactions_of(l, share*rate, (1 - share)*rate)
        call l%set(P_CHARGED_THERMAL, share*1.62_dp)
        call l%derive()
        call check('JET 42976: loss power [MW]', l%value(LOSS_THERMAL), 13.2_dp, &
            spread_of(l, half, LOSS_THERMAL) + 0.05_dp)
        call check('JET 42976: confinement time [s]', l%value(TAU_THERMAL), 0.90_dp, &
            spread_of(l, half, TAU_THERMAL) + 0.005_dp)
        call check('JET 42976: gain, input', l%value(GAIN_INPUT), 0.55_dp, &
            spread_of(l, half, GAIN_INPUT) + 0.005_dp)
        call check('JET 42976: fusion power of the neutrons', -defect_without(l, BALANCE_NEUTRON, &
            P_NEUTRON)*17.59_dp/14.07_dp, 14.2_dp, 14.2_dp*0.01_dp + 0.05_dp)
        call check('JET 42976: alpha power of the neutrons', -defect_without(l, BALANCE_CHARGED, &
            P_CHARGED), 2.83_dp, 2.83_dp*0.01_dp + 0.005_dp)
        ! The source states an error of 0.19
        call check('JET 42976: gain, thermal', l%value(GAIN_THERMAL), 0.69_dp, 0.19_dp)
    end subroutine jet_hot_ions

    subroutine reactions_of(l, thermal_rate, beam_rate)
        type(power_ledger_t), intent(inout) :: l
        real(dp), intent(in) :: thermal_rate, beam_rate
        integer :: channel, pair
        do channel = 1, channels
            do pair = 1, pairs
                call l%set(reaction(channel, pair), 0.0_dp, ORIGIN_NEGLECTED)
            end do
        end do
        call l%set(reaction(CHANNEL_DT, PAIR_THERMAL), thermal_rate)
        call l%set(reaction(CHANNEL_DT, PAIR_BEAM_TARGET), beam_rate)
    end subroutine reactions_of

    real(dp) function defect_without(l, k, at) result(defect)
        !! Less the value that closes balance k with the entry at set to zero
        type(power_ledger_t), intent(in) :: l
        integer, intent(in) :: k, at
        type(power_ledger_t) :: without
        real(dp) :: relative
        integer :: status
        without = l
        call without%set(at, 0.0_dp, ORIGIN_NEGLECTED)
        call without%balance(k, defect, relative, status)
        defect = -defect
    end function defect_without

    subroutine jet_optimised_shear(pulse, value, digits, time)
        !! Same report, Table III: P_NB, P_RF, P_OH, P_alpha, P_SH, P_CX, W_dia, dW_dia/dt
        integer, intent(in) :: pulse
        real(dp), intent(in) :: value(8), digits(8), time
        integer, parameter :: at(8) = [P_BEAM, P_ION_CYCLOTRON, P_OHMIC, P_CHARGED, P_SHINE, &
            P_EXCHANGE, W_DIAMAGNETIC, DW_DIAMAGNETIC]
        type(power_ledger_t) :: l
        real(dp) :: half(entries)
        character(40) :: name
        integer :: k
        half = 0; half(at) = digits
        do k = 1, size(at)
            call l%set(at(k), value(k))
        end do
        call neglect(l, [P_ELECTRON_CYCLOTRON, P_OTHER, P_MISSED, P_UNABSORBED])
        call l%derive()
        write (name, '(a, i0, a)') 'JET ', pulse, ': confinement time [s]'
        call check(trim(name), l%value(TAU_DIAMAGNETIC), time, &
            spread_of(l, half, TAU_DIAMAGNETIC) + 0.05_dp)
        if (pulse /= 42940) return
        ! The digits of this pulse are good enough to see a missing shine-through
        call l%set(P_SHINE, 0.0_dp, ORIGIN_NEGLECTED); call l%derive()
        call require('shine-through counts', abs(l%value(TAU_DIAMAGNETIC) - time) > &
            spread_of(l, half, TAU_DIAMAGNETIC) + 0.05_dp)
    end subroutine jet_optimised_shear

    subroutine neglect(l, at)
        type(power_ledger_t), intent(inout) :: l
        integer, intent(in) :: at(:)
        integer :: k
        do k = 1, size(at)
            call l%set(at(k), 0.0_dp, ORIGIN_NEGLECTED)
        end do
    end subroutine neglect

    subroutine contain(l, at)
        type(power_ledger_t), intent(inout) :: l
        integer, intent(in) :: at(:)
        integer :: k
        do k = 1, size(at)
            call l%set(at(k), 0.0_dp, ORIGIN_CONTAINED)
        end do
    end subroutine contain

    subroutine tftr(shot, beam, energy, rise, time)
        !! Hawryluk, PPPL-3234 (1997), Table IV. The ohmic power is not printed, 0 to 1 MW
        integer, intent(in) :: shot
        real(dp), intent(in) :: beam, energy, rise, time
        type(power_ledger_t) :: l
        real(dp) :: half(entries)
        character(40) :: name
        half = 0; half([P_BEAM, W_TOTAL, DW_TOTAL]) = 0.05_dp; half(P_OHMIC) = 0.5_dp
        call l%set(P_BEAM, beam); call l%set(P_OHMIC, 0.5_dp)
        call l%set(W_TOTAL, energy); call l%set(DW_TOTAL, rise)
        call neglect(l, [P_ELECTRON_CYCLOTRON, P_ION_CYCLOTRON, P_OTHER])
        call contain(l, [W_THERMAL, W_FAST, DW_THERMAL, DW_FAST])
        call l%derive()
        write (name, '(a, i0, a)') 'TFTR ', shot, ': confinement time [s]'
        call check(trim(name), l%value(TAU_INPUT), time, spread_of(l, half, TAU_INPUT) + 0.005_dp)
    end subroutine tftr

    subroutine iter()
        !! ITER-FEAT at 400 MW: design progress report (2000), Table 2.2-1
        type(power_ledger_t) :: l
        real(dp) :: half(entries)
        half = 0
        call l%set(P_BEAM, 33.0_dp); call l%set(P_ION_CYCLOTRON, 7.0_dp)
        call l%set(P_OHMIC, 1.0_dp); call l%set(P_DIRECT, 40.0_dp)
        call l%set(P_FAST_HEAT, 80.0_dp); call l%set(P_BREMSSTRAHLUNG, 22.0_dp)
        call l%set(P_SYNCHROTRON, 7.0_dp); call l%set(P_LINE, 17.0_dp)
        call l%set(W_THERMAL, 323.0_dp); call l%set(P_FUSION, 400.0_dp)
        half([P_OHMIC, P_FAST_HEAT, P_BREMSSTRAHLUNG, P_SYNCHROTRON, P_LINE, W_THERMAL]) = 0.5_dp
        call neglect(l, [P_ELECTRON_CYCLOTRON, P_OTHER, DW_THERMAL])
        call contain(l, [P_TO_ELECTRONS, P_TO_IONS, P_THERMALISED])
        call l%derive()
        call check('ITER: heat to the plasma [MW]', l%value(LOSS_THERMAL), 121.0_dp, 1.0e-12_dp)
        call check('ITER: loss power [MW]', l%value(LOSS_REDUCED), 86.0_dp, 0.5_dp)
        call check('ITER: confinement time [s]', l%value(TAU_REDUCED), 3.7_dp, &
            spread_of(l, half, TAU_REDUCED) + 0.05_dp)
        ! Without the radiation subtracted
        call check('ITER: confinement time, ITPA [s]', l%value(TAU_THERMAL), 323/121.0_dp, &
            1.0e-13_dp)
        call check('ITER: gain', l%value(GAIN_AUXILIARY), 10.0_dp, 1.0e-12_dp)
    end subroutine iter
end program test_power_ledger
