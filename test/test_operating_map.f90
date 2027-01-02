program test_operating_map
    ! Operating map against closed 0-D solutions, the published table of ITER-FEAT, the published
    ! pass of the start with constant confinement, and differences for all derivatives
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_chain_case, only: chain_case_t
    use milca_model_chain, only: given_t, chosen_t, correlated_t
    use milca_operating_map, only: limit_t, map_input, map_options_t, moments_t, operating_t, &
        operating_map_t
    use milca_operating_ledger, only: operating_ledger
    use milca_operating_profiles, only: profiles_state
    use milca_power_ledger, per_reaction => reaction
    use milca_profile_case, only: profile_case_t, profile_case_read, profile_case_build, &
        profile_case_solve
    use milca_profile_geometry, only: profile_geometry_t
    use milca_profile_ledger, only: profile_ledger
    use milca_profile_transport, only: inputs, profile_input_t, profile_state_t
    implicit none
    real(dp), parameter :: kev = 1.602176634e-16_dp, pi = acos(-1.0_dp)
    real(dp), parameter :: alpha = 3.52e3_dp*kev, reaction = 17.59e3_dp*kev
    ! Bosch and Hale, Nucl. Fusion 32, 611 (1992), Table VIII [m^3/s], four digits
    real(dp), parameter :: rate_10 = 1.136e-22_dp, rate_20 = 4.330e-22_dp, digits = 5.0e-4_dp
    ! Bremsstrahlung at 10 keV from the cross sections of test_model_pairs, at ions of Z_eff = 1 and
    ! between electrons [W m^3]
    real(dp), parameter :: ions_10 = 1.71022e-36_dp, electrons_10 = 7.065e-38_dp
    character(256) :: root
    integer, parameter :: everywhere(*) = [BALANCE_EXTERNAL, BALANCE_FAST, BALANCE_THERMAL, &
        BALANCE_FUSION, BALANCE_CHARGED, BALANCE_NEUTRON, balances - 2, balances - 1]
    logical :: failed = .false.
    call get_command_argument(1, root)
    call hand()
    call ignition()
    call helium_growth()
    call pass()
    call published()
    call jet()
    call derivatives([chosen_t('tau_ipb98y2')], '')
    call derivatives([chosen_t('tau_two_term'), chosen_t('tau_core'), chosen_t('tau_pedestal')], &
        'two terms, ')
    call derivatives([chosen_t('tau_two_term'), chosen_t('tau_core'), chosen_t('tau_pedestal')], &
        'two terms and beams, ', beams=.true.)
    call loop()
    call both_routes()
    if (failed) error stop 1
contains
    subroutine check(name, value, expected, tolerance)
        character(*), intent(in) :: name
        real(dp), intent(in) :: value, expected, tolerance
        logical :: ok
        ok = abs(value - expected) <= tolerance
        print '(a, 2es22.14, l2)', name, value, expected, ok
        failed = failed .or. .not. ok
    end subroutine check

    subroutine check_closed(name, l, part, tolerance)
        ! The balances are known and close, and one without part of its terms would not
        character(*), intent(in) :: name
        type(power_ledger_t), intent(in) :: l
        integer, intent(in) :: part(:)
        real(dp), intent(in) :: tolerance
        real(dp) :: defect, relative
        integer :: i, status
        do i = 1, size(part)
            call l%balance(part(i), defect, relative, status, tolerance)
            call check('ledger of '//name//', '//trim(balance_name(part(i))), relative, 0.0_dp, &
                tolerance)
            if (status /= VERDICT_CLOSED) then
                print *, 'not closed: ', status
                failed = .true.
            end if
        end do
    end subroutine check_closed

    subroutine plain(map, options, given, chosen, limit)
        ! A plasma of 100 m^3 at 5 T with flat profiles, where the extra values say nothing else
        type(operating_map_t), intent(out) :: map
        type(map_options_t), intent(in) :: options
        type(given_t), intent(in) :: given(:)
        type(chosen_t), intent(in) :: chosen(:)
        type(limit_t), intent(in) :: limit(:)
        type(chain_case_t) :: case
        type(given_t) :: usual(16)
        integer :: k
        usual = [given_t('density', 1.0e20_dp), given_t('volume', 100.0_dp), &
            given_t('magnetic_field', 5.0_dp), given_t('density_peaking', 1.0_dp), &
            given_t('temperature_over_mean', 1.0_dp), given_t('temperature_ratio', 1.0_dp), &
            given_t('impurity_concentration', 1.0e-9_dp), given_t('impurity_charge', 7.0_dp), &
            given_t('cooling_factor', 1.0e-35_dp), given_t('helium_time_ratio', 1.0e-6_dp), &
            given_t('alpha_confined_fraction', 1.0_dp), given_t('synchrotron_power', 1.0e-9_dp), &
            given_t('auxiliary_power', 50.0_dp), given_t('ohmic_power', 1.0e-9_dp), &
            given_t('major_radius', 3.0_dp), given_t('minor_radius', 1.0_dp)]
        case%configuration = 'tokamak'
        case%given = given
        do k = 1, size(usual)
            if (.not. any(given%name == usual(k)%name)) case%given = [case%given, usual(k)]
        end do
        case%chosen = chosen
        allocate (case%correlated(0))
        call map%init(trim(root)//'/knowledge', case, options, limit)
        if (map%message /= '') then
            print '(a)', map%message
            error stop 1
        end if
    end subroutine plain

    subroutine state(map, density, temperature, op)
        type(operating_map_t), intent(in) :: map
        real(dp), intent(in) :: density, temperature
        type(operating_t), intent(out) :: op
        type(moments_t) :: m
        real(dp) :: base(size(map%middle))
        base = map%base(0*map%middle)
        call map%moments(base, temperature, m, .true.)
        call map%evaluate(base, density, temperature, m, op, .true.)
    end subroutine state

    subroutine hand()
        ! 1e20 m^-3 and 10 keV with 4 % of an impurity of charge 5, helium held twice as long as
        ! the energy, ions at 20 keV, tau = 0.0562 I^0.93 B^0.15 ... of IPB98(y,2)
        type(operating_map_t) :: map
        type(operating_t) :: op
        real(dp), parameter :: n = 1.0e20_dp, volume = 100, c = 0.04_dp, z = 5
        real(dp) :: tau1, fuel, helium, energy, loss, tau, k, fusion, brem, line, beta
        integer :: i
        call plain(map, map_options_t(line_share=0.25_dp), [given_t('impurity_concentration', c), &
            given_t('impurity_charge', z), given_t('temperature_ratio', 2.0_dp), &
            given_t('helium_time_ratio', 2.0_dp), given_t('cooling_factor', 1.0e-34_dp), &
            given_t('alpha_confined_fraction', 0.9_dp), given_t('synchrotron_power', 3.0_dp), &
            given_t('ohmic_power', 2.0_dp), given_t('confinement_time', 3.0_dp), &
            given_t('plasma_current', 10.0_dp), given_t('elongation', 1.5_dp), &
            given_t('surface_area', 200.0_dp), given_t('ion_mass', 2.5_dp)], &
            [chosen_t('troyon_limit')], [limit_t('density', 'density_limit', share=0.5_dp), &
            limit_t('beta', 'beta_limit'), limit_t('separatrix_power', 'lh_threshold_power', &
            least=.true.), limit_t('fusion_power', value=500.0_dp)])
        call state(map, n, 10.0_dp, op)
        tau = 3; helium = 0
        do i = 1, 200
            fuel = 1 - 2*helium - z*c
            helium = 2*tau*n*fuel**2*rate_20/4
        end do
        energy = 1.5_dp*n*volume*kev*(10 + 20*(fuel + helium + c))/1.0e6_dp
        loss = energy/tau
        fusion = n**2*fuel**2/4*rate_20*reaction*volume/1.0e6_dp
        k = fuel + 4*helium + c*z**2
        brem = (k*ions_10 + electrons_10)*n**2*volume/1.0e6_dp
        line = c*1.0e-34_dp*n**2*volume/1.0e6_dp
        call check('helium', op%helium, helium, digits*helium)
        call check('stored energy', op%energy, energy, digits*energy)
        call check('fusion power', op%fusion, fusion, digits*fusion)
        call check('effective charge', op%zeff, k, digits*k)
        call check('bremsstrahlung', op%bremsstrahlung, brem, 3.0e-3_dp*brem)
        call check('line radiation', op%line, line, 1.0e-12_dp*line)
        ! 3.52 of 17.59 MeV, of which 90 % heat
        call check('external heating', op%needed, loss + brem + 0.25_dp*line + 3 - 2 &
            - 0.9_dp*fusion*alpha/reaction, digits*(loss + fusion))
        call check('separatrix power', op%crossing, loss - 0.75_dp*line, digits*loss)
        call hand_ledger(operating_ledger(map, op, 'hand'))
        beta = 2*4.0e-7_dp*pi*(2.0_dp/3)*energy*1.0e6_dp/volume/25
        call check('beta', op%beta, beta, digits*beta)
        ! 10 MA and 1 m: 3.183e20 m^-3, half of it allowed. Troyon 0.028 I/(a B)
        call check('density limit', exp(op%used(1)), pi/10/0.5_dp, 1.0e-6_dp)
        call check('pressure limit', exp(op%used(2)), beta/0.056_dp, digits)
        ! Martin with 2/M: 0.0488 n20^0.717 B^0.803 S^0.941
        call check('H-mode threshold', exp(op%used(3)), 0.8_dp*0.0488_dp*5.0_dp**0.803_dp &
            *200.0_dp**0.941_dp/op%crossing, 2.0e-3_dp)
        call check('fixed limit', exp(op%used(4)), fusion/500, digits)

        ! tau = tau1 P^-0.69 closes with the stored energy
        call plain(map, map_options_t(), [given_t('plasma_current', 10.0_dp), &
            given_t('elongation', 1.5_dp), given_t('ion_mass', 2.5_dp), &
            given_t('aspect_ratio', 3.0_dp)], [chosen_t('tau_ipb98y2')], [limit_t ::])
        call state(map, n, 10.0_dp, op)
        tau1 = 0.0562_dp*10**0.93_dp*5**0.15_dp*10**0.41_dp*2.5_dp**0.19_dp*3**1.97_dp &
            *3**(-0.58_dp)*1.5_dp**0.78_dp
        call check('IPB98(y,2)', op%confinement, tau1*op%loss**(-0.69_dp), 1.0e-3_dp*op%confinement)
        call check('energy over loss', op%energy, op%loss*op%confinement, 1.0e-9_dp*op%energy)
    end subroutine hand

    subroutine hand_ledger(l)
        ! The same plasma as an account. The reduced loss power is W/3 s, the one without radiation
        ! subtracted has bremsstrahlung, a quarter of the lines and 3 MW of synchrotron on top
        type(power_ledger_t), intent(in) :: l
        call check_closed('the hand case', l, everywhere, 1.0e-12_dp)
        call check('tau, radiation subtracted', l%value(TAU_REDUCED), 3.0_dp, 1.0e-12_dp)
        call check('tau, radiation not subtracted', l%value(TAU_THERMAL), 3/(1 + 3/l%value( &
            W_THERMAL)*(l%value(P_BREMSSTRAHLUNG) + l%value(P_LINE)/4 + 3)), 1.0e-12_dp)
        call check('10 % of the alpha power is lost', l%value(P_FAST_LOST)/l%value(P_FUSION), &
            0.1_dp*alpha/reaction, digits)
        ! The plasma heats itself by more than it loses, so a steady state needs cooling. A gain
        ! over that has no meaning
        call check('heating and gain of a plasma beyond ignition', merge(1.0_dp, 0.0_dp, &
            l%value(P_OTHER) < 0 .and. l%origin(GAIN_INPUT) == ORIGIN_UNKNOWN), 1.0_dp, 0.0_dp)
    end subroutine hand_ledger

    subroutine ignition()
        ! Without radiation n tau = 12 T/(<sigma v> E_alpha) ignites. Bremsstrahlung raises it.
        type(operating_map_t) :: map
        type(operating_t) :: op
        real(dp), parameter :: tau = 2
        real(dp) :: n, brem
        call plain(map, map_options_t(), [given_t('confinement_time', tau)], [chosen_t ::], &
            [limit_t ::])
        brem = ions_10 + electrons_10
        n = 3*10*kev/tau/(rate_10*alpha/4 - brem)
        call state(map, n, 10.0_dp, op)
        ! Four digits of the rate, enhanced by the difference of alpha heating and radiation
        call check('ignition', op%needed/op%loss, 0.0_dp, 1.0e-3_dp)
        ! At fixed density dW/dt = P - needed. With helium that leaves at once the growth rate
        !  is the slope of the needed heating
        associate (at => map%at(2))
            call check('growth', op%growth, -op%d_needed(at)/op%energy, 1.0e-4_dp*abs(op%growth))
        end associate
        if (op%growth < 0) call check('ignition at 10 keV is unstable', op%growth, 0.0_dp, 0.0_dp)
        call state(map, n, 40.0_dp, op)
        if (op%growth > 0) call check('40 keV is stable', op%growth, 0.0_dp, 0.0_dp)
    end subroutine ignition

    subroutine helium_growth()
        ! Growth with helium that stays and a peaked density. A state with another residence time r'
        ! has the helium h of the births h/(r' tau), so at the true time r its helium changes by
        ! h/tau (1/r' - 1/r). Differences over the temperature and r' give both rates
        type(operating_map_t) :: map
        type(operating_t) :: op, side(2)
        type(moments_t) :: m
        real(dp), parameter :: tau = 3, ratio = 5, h = 1.0e-4_dp, n = 1.0e20_dp, t = 20
        real(dp), allocatable :: delta(:), base(:)
        real(dp) :: content(2, 2), rate(2, 2), a(2, 2), x
        integer :: j, k
        call plain(map, map_options_t(), [given_t('confinement_time', tau), &
            given_t('helium_time_ratio', ratio), given_t('density_peaking', 1.8_dp), &
            given_t('temperature_over_mean', 2.5_dp)], [chosen_t ::], [limit_t ::])
        call state(map, n, t, op)
        do j = 1, 2
            do k = 1, 2
                x = merge(h, -h, k == 2)
                delta = 0*map%middle
                if (j == 2) delta(map%position('helium_time_ratio')) = x
                base = map%base(delta)
                associate (hot => merge(t*exp(x), t, j == 1))
                    call map%moments(base, hot, m, .false.)
                    call map%evaluate(base, n, hot, m, side(k), .false.)
                end associate
            end do
            content(:, j) = [side(2)%energy - side(1)%energy, side(2)%helium - side(1)%helium]/(2*h)
            rate(:, j) = [-(side(2)%needed - side(1)%needed)/(2*h), &
                merge(-op%helium/(ratio*tau), 0.0_dp, j == 2)]
        end do
        a = matmul(rate, reshape([content(2, 2), -content(2, 1), -content(1, 2), content(1, 1)], [2, 2])) &
            /(content(1, 1)*content(2, 2) - content(1, 2)*content(2, 1))
        x = (a(1, 1) + a(2, 2))/2
        x = x + sqrt(max(x**2 - a(1, 1)*a(2, 2) + a(1, 2)*a(2, 1), 0.0_dp)) ! real part
        call check('growth with helium and a peaked density', op%growth, x, 1.0e-6_dp*abs(x))
    end subroutine helium_growth

    subroutine pass()
        ! With constant confinement and without radiation the cheapest path to ignition crosses
        ! the pass d ln<sigma v>/d ln T = 2 at 13.5 keV. For 1 s it needs 333 kW/m^3 and fusion
        ! gives five times as much: arXiv:2610.11080, Table 1
        type(operating_map_t) :: map
        type(map_options_t) :: options
        type(operating_t) :: op
        real(dp) :: power, density, temperature, radiation
        options%density = [0.3_dp, 20.0_dp]; options%points = [301, 301]
        options%temperature = [3.0_dp, 40.0_dp]
        call plain(map, options, [given_t('confinement_time', 1.0_dp)], [chosen_t ::], [limit_t ::])
        call state(map, 1.0e21_dp, 25.0_dp, op)
        call map%start_power(map%base(0*map%middle), op, power, density, temperature)
        call state(map, density, temperature, op)
        ! The published case is free of radiation. Its first order effect on the power of a pass
        ! is the radiation there, the second order the square of its share.
        radiation = op%bremsstrahlung
        call check('pass without radiation [kW/m^3]', (power - radiation)*10, 333.0_dp, &
            2*(radiation/power)**2*333)
        ! Both slopes vanish within the curvature times half a step of the grid
        call check('pass, slope in density', op%d_needed(map%at(1))/op%loss, 0.0_dp, 0.02_dp)
        call check('pass, slope in temperature', op%d_needed(map%at(2))/op%loss, 0.0_dp, 0.02_dp)
        ! An impurity with more charge than the electrons leaves no fuel: no state and no path
        options%points = [3, 3]
        call plain(map, options, [given_t('confinement_time', 1.0_dp), given_t('impurity_charge', 20.0_dp), &
            given_t('impurity_concentration', 0.1_dp)], [chosen_t ::], [limit_t('density', value=1.0e22_dp)])
        call map%start_power(map%base(0*map%middle), op, power, density, temperature)
        call check('no path without states', merge(1.0_dp, 0.0_dp, power > 1.0e300_dp), 1.0_dp, 0.0_dp)
    end subroutine pass

    subroutine published()
        ! Table 2.2-1 of the design report of ITER-FEAT with its helium content of 4.3 % and the
        ! range of operation there: 260, 400, 580 MW with 26, 40, 60 MW at 0.70, 0.85, 1.00 of
        ! the Greenwald density
        type(chain_case_t) :: case
        type(map_options_t) :: options
        type(limit_t), allocatable :: limit(:)
        type(operating_map_t) :: map
        type(operating_t), allocatable :: op(:)
        character(:), allocatable :: message, file
        real(dp), allocatable :: delta(:), base(:)
        real(dp), parameter :: share(3) = [0.70_dp, 0.85_dp, 1.00_dp], heating(3) = [26, 40, 60], &
            fusion(3) = [260, 400, 580], &
            zeff(3) = [1.57_dp, 1.69_dp, 1.78_dp]
        real(dp) :: argon, content
        integer :: k
        file = trim(root)//'/examples/operating-map/iter-published.nml'
        call case%read(file)
        call map_input(file, options, limit, message)
        call map%init(trim(root)//'/knowledge', case, options, limit)
        if (map%message//message//case%message /= '') error stop 'iter-published'
        delta = 0*map%middle
        do k = 1, 3
            ! 2 % beryllium and the argon that gives the effective charge of each point, as one
            ! impurity of the same dilution and effective charge
            argon = (zeff(k) - 1 - 2*0.043_dp - 0.02_dp*12)/306
            content = (0.08_dp + 18*argon)**2/(0.32_dp + 324*argon)
            delta(map%position('helium_time_ratio')) = log(6.8_dp/5)
            delta(map%position('impurity_concentration')) = log(content/0.0145_dp)
            delta(map%position('impurity_charge')) = log((0.08_dp + 18*argon)/content/7)
            delta(map%position('cooling_factor')) = log(argon/0.0012_dp*0.0145_dp/content)
            base = map%base(delta)
            call map%states(base, share(k)*15/(4*pi)*1.0e20_dp, heating(k), op, .false.)
            associate (hot => op(size(op)))
                call check('ITER fusion power', hot%fusion, fusion(k), 0.05_dp*fusion(k))
                if (k /= 2) cycle
                call check('ITER helium', hot%helium, 0.043_dp, 5.0e-4_dp)
                call check('ITER effective charge', hot%zeff, 1.69_dp, 0.01_dp)
                ! The report gives no peakings. Changed by 0.1 in the logarithm, that of the density
                ! changes both by 3 %, that of the temperature by 2 %
                call check('ITER stored energy', hot%energy, 323.0_dp, 0.05_dp*323)
                call check('ITER electron temperature', hot%temperature, 9.1_dp, 0.05_dp*9.1_dp)
                call check('ITER bremsstrahlung', hot%bremsstrahlung, 22.0_dp, 0.1_dp*22)
                call check('ITER line radiation', hot%line, 17.0_dp, 0.02_dp*17)
            end associate
        end do
    end subroutine published

    subroutine jet()
        ! JET 42976 at 13.13 s, JET-P(98)36, Table II. Central values and stored energy leave
        ! the peaking of the temperature as unknown, then the reactions follow: 14.2 MW within 8 %
        ! measured, 0.61 +- 0.05 of it thermal according to TRANSP. Tritium of 155 keV came from
        ! one injector with more than 10 MW and deuterium of 78 keV from the other. The other
        ! values are changed by their error or by what is assumed: shares of half and third
        ! energies, width of the births, both peakings, ratio of the temperatures off the axis.
        ! The thermal plasma absorbs 3.8 of the 25.7 MW less than is put in, which bounds what
        ! shine-through and charge exchange take from the beams to 15 %
        character(*), parameter :: input(10) = [character(20) :: 'stored energy', 'density peaking', &
            'carbon', 'width of the births', 'T_i/T_e', 'lower energies', 'share of tritium', &
            'power of tritium', 'central T_e', 'absorbed beam power']
        real(dp), parameter :: middle(10) = [12.0_dp, 1.3_dp, 0.2_dp/6, 0.4_dp, 2.0_dp, 0.0_dp, 0.5_dp, &
            10.5_dp, 14.0_dp, 1.0_dp]
        real(dp), parameter :: change(10) = [1.2_dp, 0.3_dp, 0.04_dp/6, 0.1_dp, -0.3_dp, 0.3_dp, &
            0.07_dp, 1.5_dp, 1.0_dp, -0.15_dp]
        real(dp) :: x(10), fusion(0:10), share(0:10), zeff, error(2)
        integer :: i
        do i = 0, 10
            x = middle
            if (i > 0) x(i) = x(i) + change(i)
            call hot_ions(x, fusion(i), share(i), zeff)
            if (i == 0) call check('JET effective charge', zeff, 1.9_dp, 0.2_dp)
            if (i > 0) print '(3a, f7.3, f8.3)', 'JET ', input(i), ': change of power and share', &
                fusion(i)/fusion(0) - 1, share(i) - share(0)
        end do
        error = [norm2(fusion(1:)/fusion(0) - 1), norm2(share(1:) - share(0))]
        print '(a, 2f7.3)', 'JET errors of power and share', error
        call check('JET error of the power', error(1), 0.15_dp, 0.05_dp)
        call check('JET fusion power', fusion(0), 14.2_dp, 14.2_dp*norm2([error(1), 0.08_dp]))
        call check('JET thermal share', share(0), 0.61_dp, norm2([error(2), 0.05_dp]))
    end subroutine jet

    subroutine hot_ions(x, fusion, share, zeff)
        real(dp), intent(in) :: x(10)
        real(dp), intent(out) :: fusion, share, zeff
        type(operating_map_t) :: map
        type(operating_t) :: op
        type(map_options_t) :: options
        type(moments_t) :: m
        real(dp), parameter :: centre = 4.1e19_dp, beam = 22.3_dp
        real(dp), allocatable :: delta(:), base(:)
        real(dp) :: low, high, peak, line
        integer :: i
        options%beam_width = x(4)
        options%beam_shares = 0
        options%beam_shares(:, 3) = x(8)/beam*[1 - x(6), 0.6_dp*x(6), 0.4_dp*x(6)]
        ! 78 keV is half of 155 keV
        options%beam_shares(2:, 2) = (1 - x(8)/beam)*[1 - x(6), x(6)]
        call plain(map, options, [given_t('volume', 88.0_dp), &
            given_t('absorbed_beam_power', x(10)*beam), given_t('beam_energy', 155.0_dp), &
            given_t('deuterium_amount', 1 - x(7)), given_t('tritium_amount', x(7)), &
            given_t('magnetic_field', 3.6_dp), given_t('confinement_time', 0.9_dp), &
            given_t('density_peaking', x(2)), given_t('temperature_ratio', x(5)), &
            given_t('impurity_charge', 6.0_dp), given_t('impurity_concentration', x(3))], &
            [chosen_t ::], [limit_t ::])
        delta = 0*map%middle
        ! Line average of (1 - x^2)^(peaking - 1) over its centre
        line = gamma(x(2))*gamma(1.5_dp)/gamma(x(2) + 0.5_dp)
        low = 1.2_dp; high = 6
        do i = 1, 40
            peak = (low + high)/2
            delta(map%position('temperature_over_mean')) = log(peak)
            base = map%base(delta)
            call map%moments(base, x(9)/peak, m, .false.)
            call map%evaluate(base, centre*line, x(9)/peak, m, op, .false.)
            if (op%energy > x(1)) low = peak
            if (op%energy <= x(1)) high = peak
        end do
        fusion = op%fusion; share = 1 - op%beamed(1)/op%rate(1); zeff = op%zeff
    end subroutine hot_ions

    subroutine derivatives(chosen, law, beams)
        ! Central differences of a state, and of the readjusted best point, whose own accuracy
        ! after k refinements of the grid is the square of its last step
        type(chosen_t), intent(in) :: chosen(:)
        character(*), intent(in) :: law
        logical, intent(in), optional :: beams !! of 1 MeV deuterium, and the slopes of a state alone
        type(chain_case_t) :: case
        type(map_options_t) :: options
        type(limit_t), allocatable :: limit(:)
        type(operating_map_t) :: map
        type(operating_t) :: op, side(2)
        type(moments_t) :: m
        character(:), allocatable :: message, file
        real(dp), allocatable :: delta(:), base(:), slope(:)
        real(dp), parameter :: h = 1.0e-4_dp, wide = 0.01_dp
        real(dp) :: free, worst(3), change(2), x(2)
        logical :: ignited
        integer :: j, k, kept(4)
        character(24) :: name(4) = [character(24) :: 'confinement_time', 'temperature_over_mean', &
            'plasma_current', 'helium_time_ratio']
        file = trim(root)//'/examples/operating-map/iter-published.nml'
        call case%read(file)
        case%chosen = chosen
        call map_input(file, options, limit, message)
        if (size(chosen) > 1) case%given = [case%given, given_t('shaping_factor', 1.5_dp)]
        if (present(beams)) case%given = [case%given, given_t('deuterium_amount', 1.0_dp), &
            given_t('tritium_amount', 1.0_dp), given_t('absorbed_beam_power', 30.0_dp), &
            given_t('beam_energy', 1000.0_dp)]
        call map%init(trim(root)//'/knowledge', case, options, limit)
        if (map%message /= '') error stop 'case'
        base = map%base(0*map%middle)
        call map%moments(base, 9.0_dp, m, .true.)
        call map%evaluate(base, 1.0e20_dp, 9.0_dp, m, op, .true.)
        if (size(chosen) > 1) call check('core and pedestal', op%confinement, two_terms(op%loss), &
            1.0e-3_dp*op%confinement)
        allocate (delta(size(base)))
        worst = 0
        do j = 1, size(base)
            if (any(map%at(3:) == j)) cycle
            do k = 1, 2
                delta = 0; delta(j) = merge(h, -h, k == 2)
                x = [1.0e20_dp, 9.0_dp]*exp(delta(map%at(1:2)))
                base = map%base(delta)
                call map%moments(base, x(2), m, .false.)
                call map%evaluate(base, x(1), x(2), m, side(k), .false.)
            end do
            worst(1) = max(worst(1), abs((side(2)%needed - side(1)%needed)/(2*h) &
                - op%d_needed(j))/op%loss)
            worst(2) = max(worst(2), abs((side(2)%fusion - side(1)%fusion)/(2*h) &
                - op%d_fusion(j))/op%fusion)
            worst(3) = max(worst(3), maxval(abs((side(2)%used - side(1)%used)/(2*h) &
                - op%d_used(:, j))))
        end do
        ! Third derivatives of order 10 times h^2
        call check(law//'slope of the heating', worst(1), 0.0_dp, 1.0e-6_dp)
        call check(law//'slope of the fusion power', worst(2), 0.0_dp, 1.0e-6_dp)
        call check(law//'slope of the limits', worst(3), 0.0_dp, 1.0e-6_dp)
        if (present(beams)) return

        base = map%base(0*map%middle)
        call map%best(base, op, ignited, 8)
        call map%best_change(base, op, slope, free)
        call check(law//'best point is stationary', free, 0.0_dp, 1.0e-3_dp)
        kept = [(map%position(name(k)), k=1, 4)]
        do j = 1, 4
            do k = 1, 2
                delta = 0; delta(kept(j)) = merge(wide, -wide, k == 2)
                call map%best(map%base(delta), side(k), ignited, 8)
                change(k) = side(k)%needed/side(k)%fusion
            end do
            ! The second derivative cancels, the third is of order one. At 0.02 the density limit no
            ! longer holds the best point
            call check(law//'slope of the best point, '//trim(name(j)), slope(kept(j)), &
                (change(2) - change(1))/(2*wide), 5.0e-3_dp*maxval(abs(slope)))
        end do
    end subroutine derivatives

    subroutine loop()
        ! The target temperature T = C q^2/f(T)^2 takes the law f of the lost momentum, which bends,
        ! and f takes T. Far from the case the slope d ln T/d ln q is 2/(1 + 2 f'), f' = d ln f/d ln T.
        ! Above 20 eV the two laws have no common solution
        type(operating_map_t) :: map
        type(map_options_t) :: options
        type(operating_t) :: op
        type(moments_t) :: m
        real(dp), allocatable :: delta(:), base(:)
        real(dp), parameter :: change = log(1.5_dp), bend = -0.289_dp, slope = 0.295_dp
        real(dp) :: first, t, local, momentum
        integer :: at, k
        call plain(map, options, [given_t('parallel_heat_flux', 125.0_dp), &
            given_t('sol_transmitted_fraction', 0.5_dp), given_t('sheath_transmission', 7.0_dp), &
            given_t('separatrix_density', 6.0e19_dp), given_t('separatrix_temperature', 150.0_dp), &
            given_t('ion_mass', 2.5_dp)], [chosen_t('ed_momentum_loss')], &
            [limit_t('target_temperature', value=10.0_dp)])
        at = map%position('parallel_heat_flux')
        allocate (delta(size(map%middle)))
        do k = 1, 2
            delta = 0
            if (k == 2) delta(at) = change
            base = map%base(delta)
            call map%moments(base, 10.0_dp, m, .true.)
            call map%evaluate(base, 1.0e20_dp, 10.0_dp, m, op, .true.)
            t = op%used(1) + log(10.0_dp)
            local = slope + 2*bend*(t - log(5.0_dp))
            call check('loop with a law that bends, slope', op%d_used(1, at), 2/(1 + 2*local), 1.0e-9_dp)
            momentum = t + 2*(slope*t + bend*(t - log(5.0_dp))**2)
            if (k == 1) first = momentum
        end do
        call check('loop with a law that bends, balance', momentum - first, 2*change, 1.0e-10_dp)
    end subroutine loop

    pure real(dp) function two_terms(loss) result(tau)
        ! Equations 2 and 6 of Cordey 2003 as printed, in MA, T, 1e19 m^-3, MW and m, at the inputs of
        ! the published case and 1e20 m^-3
        real(dp), intent(in) :: loss
        real(dp), parameter :: current = 15, field = 5.3_dp, density = 10, size = 6.2_dp, &
            inverse_aspect = 1/3.1_dp, elongation = 1.7_dp, mass = 2.5_dp, shaping = 1.5_dp
        tau = 0.00053_dp*current**1.57_dp*field**0.24_dp*density**0.05_dp*loss**(-0.84_dp) &
            *size**1.41_dp*elongation**1.74_dp*inverse_aspect**(-2.13_dp)*mass**0.2_dp &
            *shaping**2.46_dp &
            + 0.11_dp*current**0.87_dp*field**0.04_dp*density**0.46_dp*loss**(-0.67_dp) &
            *size**1.94_dp*elongation**0.13_dp*inverse_aspect**1.24_dp*mass**0.25_dp
    end function two_terms

    subroutine compare(name, a, b, at, tolerance)
        ! Quotients of entries, which stop if the two are not defined alike
        character(*), intent(in) :: name
        type(power_ledger_t), intent(in) :: a, b
        integer, intent(in) :: at(:)
        real(dp), intent(in) :: tolerance
        type(entry_t) :: e
        integer :: k
        do k = 1, size(at)
            e = entry_of(at(k))
            call check(name//', '//trim(e%name), a%get(at(k))/b%get(at(k)), 1.0_dp, tolerance)
        end do
    end subroutine compare

    subroutine both_routes()
        ! ITER with calculated profiles. The confinement time, peaking and ratio of the
        ! temperatures found there, given to the 0-D route, have to give the same plasma.
        type(chain_case_t) :: case
        type(map_options_t) :: options
        type(limit_t), allocatable :: limit(:)
        type(operating_map_t) :: map
        type(operating_t) :: op, flat
        type(power_ledger_t) :: found, given
        type(profile_case_t) :: profiles
        type(profile_geometry_t) :: g
        type(profile_input_t) :: data
        type(profile_state_t) :: solved
        character(:), allocatable :: message, file
        real(dp), allocatable :: base(:)
        real(dp) :: ti, te, peak, shell, low, high, edge
        integer :: k
        file = trim(root)//'/examples/operating-map/iter.nml'
        call case%read(file)
        call map_input(file, options, limit, message)
        call map%init(trim(root)//'/knowledge', case, options, limit)
        call profile_case_read(trim(options%profiles), profiles, message)
        profiles%edge_te = 4500; profiles%edge_ti = 4500 !! where the shape (O3) fits the profile
        call profile_case_build(profiles, profiles%cells, g, data, message)
        base = map%base(0*map%middle)
        call profiles_state(map, base, profiles, g, data, 1.0e20_dp, 50.0_dp, &
            spread(1.0_dp, 1, inputs), op, solved)
        if (.not. op%exists) error stop 'no profiles'
        ! The heat through the edge closes the balance there. Outside of it the plasma of line
        ! average density radiates, 19 % of the volume: bremsstrahlung and a third of the lines
        ! less the alpha power, all below the averages of the whole plasma
        found = operating_ledger(map, op, 'profiles')
        call check_closed('the profiles', found, everywhere, 1.0e-12_dp)
        shell = 0.19_dp*(op%bremsstrahlung + op%line/3)
        call check('heat outside of the profile', op%needed - 50, shell/2, shell/2)

        associate (n => ubound(solved%u, 2), t => exp(solved%u))
            te = sum(g%volume*t(1, :))/sum(g%volume); ti = sum(g%volume*t(2, :))/sum(g%volume)
            peak = t(1, 1)/1000/op%temperature
        end associate
        case%given = [case%given, given_t('confinement_time', op%confinement)]
        case%chosen = [chosen_t ::]
        do k = 1, size(case%given)
            if (case%given(k)%name == 'temperature_over_mean') case%given(k)%value = peak
            if (case%given(k)%name == 'temperature_ratio') case%given(k)%value = ti/te
        end do
        ! The shape edge + (peak - edge)(1 - x^2)^alpha with the calculated temperature on the
        ! axis, at the top of the edge barrier (0.9) and in the mean
        low = 0; high = 0.9_dp
        do k = 1, 40
            edge = (low + high)/2
            if (edge + (peak - edge)*0.19_dp**((peak - 1)/(1 - edge)) < 4.5_dp/op%temperature) then
                low = edge
            else
                high = edge
            end if
        end do
        options%edge_temperature = edge
        call map%init(trim(root)//'/knowledge', case, options, limit)
        call state(map, 1.0e20_dp, op%temperature, flat)
        call check('0-D from profiles, energy', flat%energy, op%energy, 0.03_dp*op%energy)
        call check('0-D from profiles, fusion', flat%fusion, op%fusion, 0.05_dp*op%fusion)
        call check('0-D from profiles, helium', flat%helium, op%helium, 0.05_dp*op%helium)
        call check('0-D from profiles, heating', flat%needed, op%needed, 0.03_dp*op%loss)
        given = operating_ledger(map, flat, '0-D')
        call check_closed('0-D', given, everywhere, 1.0e-12_dp)
        call compare('0-D from profiles', given, found, [LOSS_THERMAL, LOSS_REDUCED, TAU_THERMAL, &
            P_TRANSPORT, DENSITY_VOLUME], 0.03_dp)
        call solver_ledger()
    end subroutine both_routes

    subroutine solver_ledger()
        ! The heat that the gradients of the solved profiles carry through the boundary against the
        ! sources inside. The Newton iteration of the solver stops at 1e-9 of them.
        type(profile_case_t) :: profiles
        type(profile_geometry_t) :: g
        type(profile_input_t) :: data
        type(profile_state_t) :: solved
        type(power_ledger_t) :: l
        character(:), allocatable :: message
        call profile_case_read(trim(root)//'/examples/profile-transport/iter.nml', profiles, message)
        call profile_case_build(profiles, profiles%cells, g, data, message)
        call profile_case_solve(profiles, g, data, solved, message)
        l = profile_ledger(g, profiles%model, data, solved, 'ITER inside of 0.9')
        call check_closed('the solver', l, [BALANCE_FAST, BALANCE_THERMAL], 1.0e-7_dp)
        call check('launched power', l%value(P_OTHER), 50.0_dp, 1.0e-9_dp)
    end subroutine solver_ledger
end program test_operating_map
