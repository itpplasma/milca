program test_fuel_mixture
    !! Plasmas with any mixture of H, D, T and He-3 (docs/fuel-mixture.md): reactions and their
    !! energies against published tables and nuclear masses, the operating map and the profiles
    !! against one hand calculation, and the map against itself for D-T alone
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_chain_case, only: chain_case_t
    use milca_fusion_channels
    use milca_fusion_reactivity_leaves, only: channel_rates
    use milca_model_chain, only: given_t, chosen_t
    use milca_operating_ledger, only: operating_ledger
    use milca_operating_map, only: limit_t, map_options_t, moments_t, operating_t, operating_map_t
    use milca_power_ledger, only: power_ledger_t, balances, balance_name, particle, reaction, &
        ION_HE3, PAIR_THERMAL, P_CHARGED_THERMAL, FLOW_BORN, P_BEAM, VERDICT_CLOSED, BALANCE_FAST, BALANCE_EXTERNAL
    use milca_profile_geometry, only: profile_geometry_t, geometry_ellipse
    use milca_profile_ledger, only: profile_ledger
    use milca_profile_transport, only: composition, inputs, node_power, profile_input_t, &
        profile_beam_t, profile_beams, profile_mixture, profile_model_t, profile_reactions, &
        profile_state_t, profile_fast_ions, profile_fast_t
    implicit none
    real(dp), parameter :: kev = 1.602176634e-16_dp, pi = acos(-1.0_dp)
    ! Bosch and Hale, Nucl. Fusion 32, 611 (1992), Table VIII [cm^3/s]: D-T, D-D to n, D-D to p,
    ! D-He3. The fits are within 0.35 % and, for D-He3, 2.5 % of them
    real(dp), parameter :: at(6) = [2.0_dp, 5.0_dp, 10.0_dp, 20.0_dp, 30.0_dp, 50.0_dp]
    real(dp), parameter :: table(4, 6) = reshape([ &
        2.977e-19_dp, 3.110e-21_dp, 3.150e-21_dp, 1.399e-23_dp, &
        1.366e-17_dp, 9.128e-20_dp, 9.024e-20_dp, 6.377e-21_dp, &
        1.136e-16_dp, 6.023e-19_dp, 5.781e-19_dp, 2.126e-19_dp, &
        4.330e-16_dp, 2.603e-18_dp, 2.399e-18_dp, 3.482e-18_dp, &
        6.681e-16_dp, 5.271e-18_dp, 4.728e-18_dp, 1.363e-17_dp, &
        8.649e-16_dp, 1.133e-17_dp, 9.838e-18_dp, 5.554e-17_dp], [4, 6])
    real(dp), parameter :: fitted(4) = [0.0025_dp, 0.003_dp, 0.0035_dp, 0.025_dp]
    ! Bremsstrahlung at 10 keV from the cross sections of test_model_pairs, at ions of Z_eff = 1 and
    ! between electrons [W m^3]
    real(dp), parameter :: ions_10 = 1.71022e-36_dp, electrons_10 = 7.065e-38_dp
    ! The plasma of the hand calculation: electrons of 10 keV, ions of 50 keV, amounts of H, D, T
    ! and He-3, an impurity of charge 5, 3 s of confinement, helium held twice as long
    real(dp), parameter :: n = 1.0e20_dp, volume = 100, tau = 3, hold = 2, z = 5, c = 0.02_dp
    real(dp), parameter :: amount(4) = [0.1_dp, 1.0_dp, 0.05_dp, 0.6_dp]
    character(256) :: root
    logical :: failed = .false.
    call get_command_argument(1, root)
    call fits()
    call maxwell()
    call energies()
    call hand()
    call equal_parts()
    call changes()
    call no_reactions()
    call beams_of_map()
    if (failed) error stop 1
contains
    subroutine check(name, value, expected, tolerance)
        character(*), intent(in) :: name
        real(dp), intent(in) :: value, expected, tolerance
        logical :: ok
        ok = abs(value - expected) <= tolerance
        print '(a, 2es22.14, es9.1, l2)', name, value, expected, value - expected, ok
        failed = failed .or. .not. ok
    end subroutine check

    subroutine fits()
        real(dp) :: r(channels)
        ! Table V [mb]
        real(dp), parameter :: energy(3) = [30.0_dp, 100.0_dp, 300.0_dp]
        real(dp), parameter :: section(4, 3) = reshape([1.381e3_dp, 6.857_dp, 6.681_dp, 0.7704_dp, &
            3.427e3_dp, 37.01_dp, 33.04_dp, 102.1_dp, 623.4_dp, 77.32_dp, 63.02_dp, 773.1_dp], &
            [4, 3])
        integer :: i, k
        do i = 1, size(at)
            call channel_rates(at(i), r(1), r(2), r(3), r(4))
            do k = 1, channels
                call check('<sigma v> '//channel_name(k), 1.0e6_dp*r(k), table(k, i), &
                    (fitted(k) + 5.0e-4_dp)*table(k, i))
            end do
        end do
        ! Four digits
        do i = 1, size(energy)
            do k = 1, channels
                call check('sigma '//channel_name(k), 1.0e31_dp*channel_cross_section(k, energy(i)), &
                    section(k, i), 5.0e-4_dp*section(k, i))
            end do
        end do
        ! The paper: both D-T fits agree at 530 keV, and at 900 keV those of D-He3 lie 2.2 % below
        ! and 1.1 % above the data, with a last digit of 0.1 %
        call check('joint D-T', jump(CHANNEL_DT, 530.0_dp), 1.0_dp, 1.0e-3_dp)
        call check('joint D-He3', jump(CHANNEL_DHE3, 900.0_dp), 1.011_dp/0.978_dp, 1.1e-3_dp)
    end subroutine fits

    real(dp) function jump(channel, energy)
        integer, intent(in) :: channel
        real(dp), intent(in) :: energy
        jump = channel_cross_section(channel, energy*(1 + 1.0e-9_dp)) &
            /channel_cross_section(channel, energy)
    end function jump

    subroutine maxwell()
        ! <sigma v> = sqrt(8/(pi m)) T^-1.5 int sigma E exp(-E/T) dE, two separate fits to one set
        ! of data. Midpoint rule in ln E, whose error falls faster than any power
        integer, parameter :: points = 4000
        real(dp), parameter :: unit = 1.66053907e-27_dp
        real(dp) :: e, h, s, r(channels), m
        integer :: i, j, k
        h = log(5000/0.01_dp)/points
        do k = 1, channels
            m = 2.0135532_dp*unit*merge(0.5_dp, 3.01550_dp/(2.0135532_dp + 3.01550_dp), &
                k == CHANNEL_DDN .or. k == CHANNEL_DDP)
            do i = 2, size(at)
                s = 0
                do j = 1, points
                    e = 0.01_dp*exp((j - 0.5_dp)*h)
                    s = s + h*e**2*channel_cross_section(k, e)*exp(-e/at(i))
                end do
                s = s*sqrt(8*kev/(pi*m))/at(i)**1.5_dp
                call channel_rates(at(i), r(1), r(2), r(3), r(4))
                ! Errors of both fits
                call check('average '//channel_name(k), r(k), s, (fitted(k) + 0.02_dp)*s)
            end do
        end do
    end subroutine maxwell

    subroutine energies()
        ! Rest energies of the nuclei, CODATA 2018 [keV]
        real(dp), parameter :: p = 938272.08816_dp, neutron = 939565.42052_dp, d = 1875612.94257_dp, &
            t = 2808921.13298_dp, h = 2808391.60743_dp, a = 3727379.4066_dp
        real(dp), parameter :: before(4) = [d + t, 2*d, 2*d, d + h], &
            heavy(4) = [a, h, t, a], light(4) = [neutron, neutron, p, p]
        real(dp) :: q, kinetic(2)
        integer :: k
        do k = 1, channels
            q = before(k) - heavy(k) - light(k)
            call check('energy of '//channel_name(k), channel_energy(k), q, 1.0_dp)
            ! Two bodies leave with equal momentum
            kinetic(1) = ((before(k) - heavy(k))**2 - light(k)**2)/(2*before(k))
            kinetic(2) = q - kinetic(1)
            if (k == CHANNEL_DDN) call check('helium-3 of D-D', channel_charged(k), kinetic(1), 1.0_dp)
            if (k == CHANNEL_DDP) call check('triton of D-D', charged_product(3)%energy, kinetic(1), &
                1.0_dp)
            if (k == CHANNEL_DDP) call check('proton of D-D', charged_product(4)%energy, kinetic(2), &
                1.0_dp)
            if (k == CHANNEL_DHE3) call check('alpha of D-He3', charged_product(5)%energy, kinetic(1), &
                1.0_dp)
            if (k == CHANNEL_DHE3) call check('proton of D-He3', charged_product(6)%energy, &
                kinetic(2), 1.0_dp)
            ! MILCA keeps the rounded 3.52 MeV, 1.2 % below
            if (k == CHANNEL_DT) call check('alpha of D-T', channel_charged(k), kinetic(1), &
                0.012_dp*kinetic(1))
        end do
    end subroutine energies

    subroutine plain(map, given, limit, options)
        ! A plasma of 100 m^3 at 5 T with flat profiles, where the extra values say nothing else
        type(operating_map_t), intent(out) :: map
        type(given_t), intent(in) :: given(:)
        type(limit_t), intent(in) :: limit(:)
        type(map_options_t), intent(in), optional :: options
        type(chain_case_t) :: case
        type(map_options_t) :: set
        type(given_t) :: usual(17)
        integer :: k
        if (present(options)) set = options
        usual = [given_t('density', n), given_t('volume', volume), &
            given_t('magnetic_field', 5.0_dp), given_t('density_peaking', 1.0_dp), &
            given_t('temperature_over_mean', 1.0_dp), given_t('temperature_ratio', 5.0_dp), &
            given_t('impurity_concentration', c), given_t('impurity_charge', z), &
            given_t('cooling_factor', 1.0e-35_dp), given_t('helium_time_ratio', hold), &
            given_t('alpha_confined_fraction', 0.9_dp), given_t('synchrotron_power', 3.0_dp), &
            given_t('auxiliary_power', 50.0_dp), given_t('ohmic_power', 2.0_dp), &
            given_t('major_radius', 3.0_dp), given_t('minor_radius', 1.0_dp), &
            given_t('confinement_time', tau)]
        case%configuration = 'tokamak'
        case%given = given
        do k = 1, size(usual)
            if (.not. any(given%name == usual(k)%name)) case%given = [case%given, usual(k)]
        end do
        allocate (case%chosen(0), case%correlated(0))
        call map%init(trim(root)//'/knowledge', case, set, limit)
        if (map%message /= '') then
            print '(a)', map%message
            error stop 1
        end if
    end subroutine plain

    function fuel(a) result(given)
        real(dp), intent(in) :: a(4)
        type(given_t), allocatable :: given(:)
        given = [given_t('hydrogen_amount', a(1)), given_t('deuterium_amount', a(2)), &
            given_t('tritium_amount', a(3)), given_t('helium3_amount', a(4))]
        given = pack(given, a > 0)
    end function fuel

    subroutine state(map, delta, op)
        type(operating_map_t), intent(in) :: map
        real(dp), intent(in) :: delta(:)
        type(operating_t), intent(out) :: op
        type(moments_t) :: m
        real(dp) :: base(size(map%middle))
        base = map%base(delta)
        associate (x => [n, 10.0_dp]*exp(delta(map%at(1:2))))
            call map%moments(base, x(2), m, .true.)
            call map%evaluate(base, x(1), x(2), m, op, .true.)
        end associate
    end subroutine state

    subroutine hand()
        type(operating_map_t) :: map
        type(operating_t) :: op
        type(profile_geometry_t) :: g
        type(profile_model_t) :: model
        type(profile_input_t) :: input
        type(profile_state_t) :: profile
        type(power_ledger_t) :: account
        real(dp) :: x(4), r(4), rate(4), helium, f, square, energy, power, neutrons, heating, zeff, &
            brem, total(4), main, ions, pair, z_profile, into(2), by, lost, unused, no(2), here(4)
        integer :: i
        x = amount/sum(amount)
        r = 1.0e-6_dp*table(:, 6)
        helium = 0
        do i = 1, 200
            ! Charge: helium-3 counts twice
            f = (1 - 2*helium - z*c)/(x(1) + x(2) + x(3) + 2*x(4))
            rate = (n*f)**2*[x(2)*x(3)*r(1), x(2)**2/2*r(2), x(2)**2/2*r(3), x(2)*x(4)*r(4)]
            helium = hold*tau*(rate(1) + rate(4))/n
        end do
        square = f*(x(1) + x(2) + x(3) + 4*x(4))
        zeff = square + 4*helium + c*z**2
        energy = 1.5_dp*n*volume*kev*(10 + 50*(f + helium + c))/1.0e6_dp
        power = volume*kev/1.0e6_dp*(17590*rate(1) + 3269*rate(2) + 4033*rate(3) + 18353*rate(4))
        neutrons = volume*kev/1.0e6_dp*((17590 - 3520)*rate(1) + 2449*rate(2))
        brem = (zeff*ions_10 + electrons_10)*n**2*volume/1.0e6_dp
        heating = energy/tau + brem + c*1.0e-35_dp*n**2*volume/1.0e6_dp + 3 - 2 &
            - 0.9_dp*(power - neutrons)
        call plain(map, fuel(amount), [limit_t ::])
        call state(map, 0*map%middle, op)
        ! D-He3 gives the power, so its fit decides, and the helium falls with the fuel
        associate (e => fitted(4) + 5.0e-4_dp)
            call check('helium', op%helium, helium, e*helium)
            call check('fuel ions', op%fuel, f, 2*e*helium*f)
            call check('effective charge', op%zeff, zeff, 4*e*helium)
            call check('stored energy', op%energy, energy, e*helium*energy)
            call check('fusion power', op%fusion, power, e*power)
            call check('power of the neutrons', op%neutron, neutrons, 2*fitted(3)*neutrons)
            call check('heating', op%needed, heating, e*power + 3.0e-3_dp*brem)
            do i = 1, channels
                call check('reactions of '//channel_name(i), op%rate(i), volume*rate(i), &
                    (fitted(i) + 1.0e-3_dp)*volume*rate(i))
            end do
            account = operating_ledger(map, op, 'hand')
            call closes('map', account, [(i, i=BALANCE_EXTERNAL, 6), balances - 2, balances - 1, balances])
            call check('helium-3 born in the ledger', account%value(particle(ION_HE3, FLOW_BORN)), &
                volume*rate(2), (fitted(2) + 1.0e-3_dp)*volume*rate(2))

            ! The same state in the profile solver: 2 pi^2 R a^2 = 100 m^3 and the helium above
            call geometry_ellipse(volume/(2*pi**2), 1.0_dp, 1.0_dp, 5.0_dp, [0.5_dp], 20, 1.0_dp, g)
            model%amount = amount; model%helium = helium
            model%zeff = zeff; model%impurity_charge = z
            call profile_mixture(model)
            call check('mean mass', model%mass, dot_product(x, [1.0078_dp, 2.0141_dp, 3.0160_dp, &
                3.0160_dp]), 1.0e-12_dp)
            call composition(model, main, ions, pair, z_profile)
            call check('fuel in the profiles', main, f, 1.0e-12_dp)
            call check('ions in the profiles', ions, f + helium + c, 1.0e-12_dp)
            call check('effective charge in the profiles', z_profile, zeff, 1.0e-12_dp)
            ! sum of n Z^2/(n_e mass), the impurity with two nucleons per charge
            call check('friction in the profiles', pair, f*(x(1)/1.0078_dp + x(2)/2.0141_dp &
                + (x(3) + 4*x(4))/3.0160_dp) + 4*helium/4.0026_dp + c*z/2, 1.0e-12_dp)
            allocate (input%heat_e(0:20), input%heat_i(0:20), input%loss(0:20), source=0.0_dp)
            allocate (profile%u(3, 0:20))
            profile%u = spread(log([1.0e4_dp, 5.0e4_dp, n]), 2, 21)
            total = profile_reactions(g, model, input, profile)
            do i = 1, channels
                call check('profiles against the map, '//channel_name(i), total(i), op%rate(i), &
                    1.0e-12_dp*op%rate(i) + 2*e*helium*op%rate(i))
            end do
            ! Charged products give their energy to electrons and ions and lose none
            no = 0
            call node_power(g, model, input, 5, exp(profile%u(:, 5)), spread(0.0_dp, 1, 3), &
                spread(0.0_dp, 1, inputs), into, no, by, unused, lost, unused, here)
            call check('power of the charged products', by, kev &
                *dot_product(here, [3520.0_dp, 820.0_dp, 4033.0_dp, 18353.0_dp]), 1.0e-9_dp*by)
            model%alpha_confined = 0.9_dp
            account = profile_ledger(g, model, input, profile, 'hand')
            ! The heat is a sum over the charged products, their energy at birth one over the channels
            call closes('profiles', account, [BALANCE_FAST, 4, 5, 6])
            call beams(g, model, input, profile)
        end associate
    end subroutine hand

    subroutine beams(g, model, input, profile)
        ! Deuterons of 100 keV into the same plasma, where they stay. The profile solver adds the
        ! reactions per ion of one yield and gives all their energy to the plasma
        type(profile_geometry_t), intent(in) :: g
        type(profile_model_t), intent(in) :: model
        type(profile_input_t), intent(inout) :: input
        type(profile_state_t), intent(in) :: profile
        type(profile_beam_t) :: beam
        type(power_ledger_t) :: account
        real(dp) :: thermal(channels), total(channels), fast(channels), s(3), no(3), plain(2), &
            into(2), unused(6)
        integer, parameter :: k = 7
        beam%isotope = DEUTERIUM; beam%energy = 100
        allocate (beam%births(0:g%n), source=5.0e18_dp)
        s = exp(profile%u(:, k)); s(2) = 1.0e4_dp; no = 0
        call node_power(g, model, input, k, s, no, spread(0.0_dp, 1, inputs), plain, unused(:2), &
            unused(3), unused(4), unused(5), unused(6), thermal)
        call profile_beams(input, [beam])
        call node_power(g, model, input, k, s, no, spread(0.0_dp, 1, inputs), into, unused(:2), &
            unused(3), unused(4), unused(5), unused(6), total, beamed=fast)
        call check('heat of a beam', sum(into - plain), kev*(beam%births(k)*beam%energy &
            + 0.9_dp*dot_product(total - thermal, channel_charged)), 1.0e-9_dp*sum(into - plain))
        call check('beams raise D-T', merge(1.0_dp, 0.0_dp, total(1) > thermal(1) &
            .and. fast(1) > total(1) - thermal(1)), 1.0_dp, 0.0_dp)
        ! Ions of 50 keV need faster beams, otherwise they are thermal at birth
        input%beam(1)%energy = 300
        account = profile_ledger(g, model, input, profile, 'beams')
        call closes('profiles with a beam', account, [1, BALANCE_FAST, 4, 5, 6])
        call thermal_heat('profiles with a beam', account, 0.9_dp)
        call check('beam power', account%value(P_BEAM), volume*5.0e18_dp*300*kev/1.0e6_dp, &
            1.0e-9_dp*account%value(P_BEAM))
    end subroutine beams

    subroutine thermal_heat(name, account, confined)
        ! Heat by the products of thermal reactions alone, which the thermal gain leaves out of the
        ! loss power
        character(*), intent(in) :: name
        type(power_ledger_t), intent(in) :: account
        real(dp), intent(in) :: confined
        real(dp) :: heat
        integer :: k
        heat = confined*kev/1.0e6_dp*sum(account%value([(reaction(k, PAIR_THERMAL), k=1, channels)]) &
            *channel_charged)
        call check('heat of thermal reactions, '//name, account%value(P_CHARGED_THERMAL), heat, &
            1.0e-9_dp*heat)
    end subroutine thermal_heat

    subroutine closes(name, account, part)
        character(*), intent(in) :: name
        type(power_ledger_t), intent(in) :: account
        integer, intent(in) :: part(:)
        real(dp) :: defect, relative
        integer :: i, status
        do i = 1, size(part)
            call account%balance(part(i), defect, relative, status)
            call check('ledger of the '//name//', '//trim(balance_name(part(i))), &
                merge(relative, 1.0_dp, status == VERDICT_CLOSED), 0.0_dp, 1.0e-12_dp)
        end do
    end subroutine closes

    subroutine equal_parts()
        ! Amounts of D and T in equal parts add the side reactions to the map without amounts
        type(operating_map_t) :: map
        type(operating_t) :: plain_op, op
        real(dp) :: more
        call plain(map, [given_t('temperature_ratio', 1.0_dp), &
            given_t('helium_time_ratio', 1.0e-6_dp)], [limit_t ::])
        call state(map, 0*map%middle, plain_op)
        call plain(map, [given_t('temperature_ratio', 1.0_dp), &
            given_t('helium_time_ratio', 1.0e-6_dp), fuel([0.0_dp, 2.0_dp, 2.0_dp, 0.0_dp])], &
            [limit_t ::])
        call state(map, 0*map%middle, op)
        call check('D-T reactions', op%rate(1), plain_op%rate(1), 1.0e-12_dp*op%rate(1))
        call check('stored energy', op%energy, plain_op%energy, 1.0e-12_dp*op%energy)
        ! n_D^2/2 over n_D n_T, each branch with its energy
        more = 1 + (3269*table(2, 3) + 4033*table(3, 3))/(2*17590*table(1, 3))
        call check('fusion power with D-D', op%fusion/plain_op%fusion, more, 1.0e-2_dp*(more - 1))
        more = (820*table(2, 3) + 4033*table(3, 3))/(2*table(1, 3))*op%fusion/(17590*more)*0.9_dp
        call check('its charged products', plain_op%needed - op%needed, more, 1.0e-2_dp*more)
    end subroutine equal_parts

    subroutine changes()
        ! Derivatives along every quantity against central differences, truncation h^2
        type(operating_map_t) :: map
        type(operating_t) :: op, up, down
        real(dp), parameter :: h = 1.0e-4_dp
        real(dp), allocatable :: delta(:)
        real(dp) :: together(2)
        integer :: k, j
        character(16) :: names(4)
        names = [character(16) :: 'hydrogen_amount', 'deuterium_amount', 'tritium_amount', &
            'helium3_amount']
        call plain(map, fuel(amount), [limit_t('neutron_power', value=10.0_dp)])
        allocate (delta(size(map%middle)))
        delta = 0
        call state(map, delta, op)
        together = 0
        do k = 1, 4
            j = map%position(names(k))
            delta = 0; delta(j) = h
            call state(map, delta, up)
            call state(map, -delta, down)
            call check('d fusion, '//names(k), op%d_fusion(j), (up%fusion - down%fusion)/(2*h), &
                1.0e-6_dp*op%fusion)
            call check('d heating, '//names(k), op%d_needed(j), (up%needed - down%needed)/(2*h), &
                1.0e-6_dp*op%fusion)
            call check('d neutrons, '//names(k), op%d_used(1, j), (up%used(1) - down%used(1)) &
                /(2*h), 1.0e-6_dp)
            together = together + [op%d_fusion(j), op%d_needed(j)]
        end do
        ! Only ratios count
        call check('all amounts', maxval(abs(together)), 0.0_dp, 1.0e-10_dp*op%fusion)
    end subroutine changes

    subroutine beams_of_map()
        ! A mixture with peaked profiles and ions of two isotopes with two energies each, in the map
        ! and on a fine grid in the profile solver, without ash and with the ash that the map
        ! leaves out of the friction. Then all derivatives of the map against central differences
        type(operating_map_t) :: map
        type(operating_t) :: op, side(2)
        type(map_options_t) :: options
        type(profile_geometry_t) :: g
        type(profile_model_t) :: model
        type(profile_input_t) :: input
        type(profile_state_t) :: profile
        type(profile_beam_t) :: beam(4)
        integer, parameter :: cells = 400
        real(dp), parameter :: width = 0.5_dp, peak(2) = [1.3_dp, 2.0_dp], power = 20, full = 110, &
            h = 1.0e-4_dp, part(4) = [0.5_dp, 0.2_dp, 0.2_dp, 0.1_dp], &
            ratio(2) = [1.0e-9_dp, 70.0_dp], within(2) = [1.0e-3_dp, 1.5e-2_dp]
        real(dp) :: total(channels), fast(channels), worst(3), shape(0:cells), x
        real(dp), allocatable :: delta(:)
        integer :: i, j, k, ash
        options%beam_shares = reshape([0.0_dp, 0.0_dp, 0.0_dp, 0.5_dp, 0.2_dp, 0.0_dp, 0.2_dp, &
            0.1_dp, 0.0_dp], [3, 3])
        options%beam_width = width
        do ash = 1, 2
            call plain(map, [fuel(amount), given_t('absorbed_beam_power', power), &
                given_t('beam_energy', full), given_t('helium_time_ratio', ratio(ash)), &
                given_t('density_peaking', peak(1)), &
                given_t('temperature_over_mean', peak(2)), given_t('temperature_ratio', 1.2_dp)], &
                [limit_t('neutron_power', value=10.0_dp)], options)
            delta = 0*map%middle
            call state(map, delta, op)
            call closes('map with beams', operating_ledger(map, op, 'beams'), &
                [(i, i=BALANCE_EXTERNAL, 6), balances - 1, balances])
            call thermal_heat('map with beams', operating_ledger(map, op, 'beams'), &
                exp(op%y(map%position('alpha_confined_fraction'))))

            call geometry_ellipse(volume/(2*pi**2), 1.0_dp, 1.0_dp, 5.0_dp, [0.5_dp], cells, &
                1.0_dp, g)
            model%amount = amount; model%impurity_charge = z
            model%zeff = op%zeff; model%helium = op%helium
            call profile_mixture(model)
            if (ash == 1) then
                allocate (input%heat_e(0:cells), input%heat_i(0:cells), input%loss(0:cells), &
                    source=0.0_dp)
                allocate (profile%u(3, 0:cells))
            end if
            do i = 0, cells
                x = max(1 - g%rho(i)**2, 1.0e-6_dp)
                profile%u(:, i) = log([1.0e4_dp*peak(2)*x**(peak(2) - 1)*[1.0_dp, 1.2_dp], &
                    op%mean_density*peak(1)*x**(peak(1) - 1)])
                shape(i) = exp(-(g%rho(i)/width)**2)
            end do
            shape = shape/sum(shape*g%volume)
            beam%isotope = [DEUTERIUM, DEUTERIUM, TRITIUM, TRITIUM]
            beam%energy = full/[1, 2, 1, 2]
            do i = 1, 4
                beam(i)%births = power*1.0e6_dp*part(i)/(beam(i)%energy*kev)*shape
            end do
            call profile_beams(input, beam)
            total = profile_reactions(g, model, input, profile)
            fast = profile_reactions(g, model, input, profile, .true.)
            do k = 1, channels
                call check('map with beams against the profiles, '//channel_name(k), op%rate(k), &
                    total(k), within(ash)*total(k))
                call check('their part with the beams', op%beamed(k), fast(k), within(ash)*fast(k))
            end do
        end do
        call check('ash in the friction', op%helium, 0.04_dp, 0.005_dp)
        call check('enough ions of both beams', merge(1.0_dp, 0.0_dp, op%fast <= 1), 1.0_dp, 0.0_dp)
        call missing_isotope(options, g, model, input, profile)

        worst = 0
        do j = 1, size(delta)
            if (any(map%at(3:) == j)) cycle
            do k = 1, 2
                delta = 0; delta(j) = merge(h, -h, k == 2)
                call state(map, delta, side(k))
            end do
            worst(1) = max(worst(1), abs((side(2)%needed - side(1)%needed)/(2*h) &
                - op%d_needed(j))/op%loss)
            worst(2) = max(worst(2), abs((side(2)%fusion - side(1)%fusion)/(2*h) &
                - op%d_fusion(j))/op%fusion)
            worst(3) = max(worst(3), abs((side(2)%used(1) - side(1)%used(1))/(2*h) - op%d_used(1, j)))
        end do
        call check('d heating with beams', worst(1), 0.0_dp, 1.0e-6_dp)
        call check('d fusion with beams', worst(2), 0.0_dp, 1.0e-6_dp)
        call check('d neutrons with beams', worst(3), 0.0_dp, 1.0e-6_dp)
    end subroutine beams_of_map

    subroutine missing_isotope(options, g, model, input, profile)
        ! The ions of a tritium beam are part of the tritium. In a plasma without it the thermal
        ! D-T reactions would be negative, so both programs have to refuse it
        type(map_options_t), intent(in) :: options
        type(profile_geometry_t), intent(in) :: g
        type(profile_model_t), intent(inout) :: model
        type(profile_input_t), intent(in) :: input
        type(profile_state_t), intent(in) :: profile
        type(operating_map_t) :: map
        type(operating_t) :: op
        type(profile_fast_t) :: fast
        real(dp) :: without(4)
        real(dp), allocatable :: delta(:)
        without = amount; without(TRITIUM) = 0
        call plain(map, [fuel(without), given_t('absorbed_beam_power', 20.0_dp), &
            given_t('beam_energy', 110.0_dp), given_t('helium_time_ratio', 1.0e-9_dp)], &
            [limit_t('neutron_power', value=10.0_dp)], options)
        allocate (delta, source=0*map%middle)
        call state(map, delta, op)
        call check('map without the isotope of a beam', merge(1.0_dp, 0.0_dp, op%fast > 1), 1.0_dp, &
            0.0_dp)
        model%amount = without
        call profile_mixture(model)
        fast = profile_fast_ions(g, model, input, profile)
        call check('profiles without it', merge(1.0_dp, 0.0_dp, fast%share > 1), 1.0_dp, 0.0_dp)
    end subroutine missing_isotope

    subroutine no_reactions()
        ! Hydrogen does not burn, and needs all its heating from outside
        type(operating_map_t) :: map
        type(operating_t) :: op
        call plain(map, fuel([1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp]), [limit_t ::])
        call state(map, 0*map%middle, op)
        call check('fusion of hydrogen', op%fusion, 0.0_dp, 0.0_dp)
        call check('helium in hydrogen', op%helium, 0.0_dp, 1.0e-13_dp)
        call check('heating of hydrogen', op%needed, op%energy/tau + op%bremsstrahlung + op%line &
            + 3 - 2, 1.0e-12_dp*op%needed)
        call check('derivatives are numbers', merge(1.0_dp, 0.0_dp, all(abs(op%d_needed) &
            < huge(1.0_dp)) .and. all(abs(op%d_fusion) <= 0)), 1.0_dp, 0.0_dp)
    end subroutine no_reactions
end program test_fuel_mixture
