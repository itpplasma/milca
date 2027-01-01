program test_model_chain
    ! Chains of relations against closed solutions: units, propagation of errors, loops,
    ! measurements, common causes and the tested range
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use milca_knowledge, only: knowledge_t, plasma_t, quantity_t, relation_t, claim_t, unit_of, topics
    use milca_model_chain, only: model_chain_t, given_t, chosen_t, correlated_t
    use milca_model_budget, only: model_budget_t
    implicit none
    integer, parameter :: samples = 40000
    ! 84 % quantile of the normal distribution in standard deviations
    real(dp), parameter :: quantile = 0.994457883209753_dp
    ! Five standard errors of a quantile of the samples, the density at 84 % is 0.2433
    real(dp), parameter :: noise = 5*sqrt(0.16_dp*0.84_dp/samples)/0.2433_dp
    type(knowledge_t) :: tables
    logical :: failed = .false.
    call units()
    call build()
    call pressure()
    call feedback()
    call difference()
    call measurement()
    call common_cause()
    call extrapolation()
    call two_states()
    call bent_law()
    call refusals()
    call plasmas()
    call shipped()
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

    subroutine units()
        real(dp) :: scale, power(4)
        logical :: valid
        call unit_of('MW s m^-0.5 T^2', scale, power, valid)
        call check('unit scale', scale, 1e6_dp, 0.0_dp)
        ! W = kg m^2 s^-3 and T = kg s^-2 A^-1
        call check('unit powers', maxval(abs(power - [1.5_dp, 3.0_dp, -6.0_dp, -2.0_dp])), &
            0.0_dp, 1e-14_dp)
        call unit_of('MW parsec', scale, power, valid)
        call check('unknown unit', merge(1.0_dp, 0.0_dp, valid), 0.0_dp, 0.0_dp)
    end subroutine units

    subroutine build()
        !! p = 2 n T, power = heating + alpha, alpha ~ energy^2, energy = c power^0.31
        tables%quantity = [quantity('density', 'e20 m^-3'), quantity('temperature', 'keV'), &
            quantity('pressure', 'Pa'), quantity('heating', 'MW'), quantity('power', 'MW'), &
            quantity('alpha', 'kW'), quantity('energy', 'MJ'), quantity('left', '1'), &
            quantity('right', '1'), quantity('both', '1'), &
            quantity('spin', 'MW'), quantity('brake', 'MW')]
        tables%relation = [ &
            relation('pressure', [character(12) :: 'density', 'temperature'], [1.0_dp, 1.0_dp], 2.0_dp), &
            relation('power', [character(12) :: 'heating', 'alpha'], [1.0_dp, 1.0_dp], 0.0_dp), &
            relation('alpha', ['energy'], [2.0_dp], 2e3_dp), &
            relation('energy', ['power'], [0.31_dp], 1.0_dp), &
            relation('left', ['heating'], [0.0_dp], 1.0_dp), &
            relation('right', ['heating'], [0.0_dp], 1.0_dp), &
            relation('both', [character(12) :: 'left', 'right'], [1.0_dp, 1.0_dp], 1.0_dp), &
            relation('spin', [character(12) :: 'heating', 'brake'], [1.0_dp, -1.0_dp], 0.0_dp), &
            relation('brake', ['spin'], [1.0_dp], 40.0_dp)]
        tables%relation(1)%dimensional = .true.
        tables%relation([2, 8])%kind = 'sum'
        tables%relation(5:6)%accuracy = 'C'; tables%relation(5:6)%shared = 'cause'
        allocate (tables%claim(0), tables%reference(0), tables%model(0), tables%adjustment(0), &
            tables%rung(0), tables%pair(0), tables%evidence(0), tables%plasma(0), tables%law(0), &
            tables%printed(0), tables%factors(0))
        tables%message = ''
        call tables%check()
        if (tables%message /= '') print '(a)', tables%message
        failed = failed .or. tables%message /= ''
    end subroutine build

    type(quantity_t) function quantity(name, unit)
        character(*), intent(in) :: name, unit
        quantity%name = name; quantity%unit = unit
    end function quantity

    type(relation_t) function relation(target, source, exponent, coefficient)
        character(*), intent(in) :: target, source(:)
        real(dp), intent(in) :: exponent(:), coefficient
        relation%name = target; relation%target = target; relation%kind = 'power'
        relation%source(:size(source)) = source; relation%exponent(:size(source)) = exponent
        relation%coefficient = coefficient; relation%configuration = 'both'
        relation%evidence = 'definition'; relation%accuracy = '0'
    end function relation

    subroutine run(chain, targets, given)
        type(model_chain_t), intent(out) :: chain
        character(*), intent(in) :: targets(:)
        type(given_t), intent(in) :: given(:)
        type(chosen_t) :: none(0)
        call chain%init(tables, 'tokamak', targets, given, none)
        if (chain%message == '') call chain%sample(samples, 7_int64)
        if (chain%message /= '') print '(a)', chain%message
        failed = failed .or. chain%message /= ''
    end subroutine run

    subroutine pressure()
        ! 2 x 1.5e20 m^-3 x 10 keV, independent errors of 10 % and 20 %
        type(model_chain_t) :: chain
        real(dp) :: expected
        call run(chain, ['pressure'], [given_t('density', 1.5_dp, 0.1_dp), &
            given_t('temperature', 10.0_dp, 0.2_dp)])
        expected = 2*1.5e20_dp*10*1.602176634e-16_dp
        call check('pressure', log(chain%node(1)%middle/expected), 0.0_dp, noise*0.224_dp)
        call check('band', log(chain%node(1)%high/chain%node(1)%low)/2, &
            quantile*hypot(0.1_dp, 0.2_dp), noise*0.224_dp)
    end subroutine pressure

    subroutine feedback()
        ! Energy with alpha heating: w = (50 + 2 w^2)^0.31, solved here by repeated insertion
        type(model_chain_t) :: chain
        type(model_budget_t) :: budget
        real(dp) :: w, share
        integer :: k
        call run(chain, ['energy'], [given_t('heating', 50.0_dp, 0.05_dp)])
        w = 1
        do k = 1, 200
            w = (50 + 2*w**2)**0.31_dp
        end do
        call check('energy with feedback', chain%node(1)%middle/w, 1.0_dp, 2e-3_dp)
        ! d ln w = 0.31 (1 - s) d ln P_heating + 0.31 s 2 d ln w with the share s of the alphas
        share = 2*w**2/(50 + 2*w**2)
        call chain%budget(budget)
        call check('gain of the loop', budget%sigma(1), &
            0.05_dp*0.31_dp*(1 - share)/(1 - 0.62_dp*share), 1e-5_dp)
    end subroutine feedback

    subroutine difference()
        ! Rotation braked by a torque proportional to itself: w = 5 - 40 w, w = 5/41. Newton starts
        ! where the brake exceeds the drive.
        type(model_chain_t) :: chain
        call run(chain, ['spin'], [given_t('heating', 5.0_dp, 0.0_dp)])
        call check('difference of torques', chain%node(1)%middle, 5/41.0_dp, 1e-10_dp)
    end subroutine difference

    subroutine measurement()
        ! Two estimates of one logarithm combine by their inverse variances
        type(model_chain_t) :: chain
        real(dp) :: weight
        call run(chain, ['pressure'], [given_t('density', 1.0_dp, 0.3_dp), &
            given_t('temperature', 1.0_dp, 0.0_dp), given_t('density', 1.0_dp, 0.3_dp), &
            given_t('pressure', 2e20_dp*1.602176634e-16_dp*exp(0.4_dp), 0.4_dp, .true.)])
        weight = 0.3_dp**2/(0.3_dp**2 + 0.4_dp**2)
        call check('posterior median', log(chain%node(2)%middle), 0.4_dp*weight, 2*noise*0.24_dp)
        call check('posterior band', log(chain%node(2)%high/chain%node(2)%low)/2, &
            quantile*0.3_dp*0.4_dp/0.5_dp, 2*noise*0.24_dp)
    end subroutine measurement

    subroutine common_cause()
        ! Two factors with errors of 20 % that share half of their variance
        type(model_chain_t) :: chain
        call run(chain, ['both'], [given_t('heating', 1.0_dp, 0.0_dp)])
        call check('common cause', log(chain%node(1)%high/chain%node(1)%low)/2, &
            quantile*0.2_dp*sqrt(3.0_dp), noise*0.35_dp)
        ! The same factors as values with a correlation of -0.6
        call chain%init(tables, 'tokamak', ['both'], [given_t('left', 2.0_dp, 0.2_dp), &
            given_t('right', 3.0_dp, 0.2_dp)], [chosen_t ::])
        call chain%correlate(tables, [correlated_t([character(24) :: 'left', 'right'], -0.6_dp)])
        call chain%sample(samples, 1_int64)
        call check('correlated values', log(chain%node(1)%high/chain%node(1)%low)/2, &
            quantile*0.2_dp*sqrt(2*0.4_dp), noise*0.18_dp)
        ! A stated error replaces the class
        call chain%init(tables, 'tokamak', ['left'], [given_t('heating', 1.0_dp, 0.0_dp)], &
            [chosen_t(tables%relation(5)%name, 0.07_dp)])
        call chain%sample(samples, 1_int64)
        call check('stated error', log(chain%node(1)%high/chain%node(1)%low)/2, &
            quantile*0.07_dp, noise*0.07_dp)
    end subroutine common_cause

    subroutine extrapolation()
        ! Tested between 1 and e^2, used at e^4: two half widths outside, three times the error
        type(model_chain_t) :: chain
        tables%relation(5)%range_of(1) = 'heating'
        tables%relation(5)%range_lo(1) = 1; tables%relation(5)%range_hi(1) = exp(2.0_dp)
        call run(chain, ['left'], [given_t('heating', exp(4.0_dp), 0.0_dp)])
        call check('distance from the tested range', chain%node(1)%excess, 2.0_dp, 1e-9_dp)
        call check('error outside', log(chain%node(1)%high/chain%node(1)%low)/2, quantile*0.6_dp, &
            noise*0.6_dp)
    end subroutine extrapolation

    subroutine two_states()
        ! w = h + a w^2 with h = 1, a = 3/16 has the roots 4/3 and 4
        type(model_chain_t) :: chain
        real(dp) :: exponent, coefficient
        exponent = tables%relation(4)%exponent(1); coefficient = tables%relation(3)%coefficient
        tables%relation(4)%exponent(1) = 1; tables%relation(3)%coefficient = 187.5_dp
        call run(chain, ['energy'], [given_t('heating', 1.0_dp, 0.0_dp)])
        call check('root', min(abs(chain%node(1)%middle - 4/3.0_dp), abs(chain%node(1)%middle - 4)), &
            0.0_dp, 1e-8_dp)
        call check('second root found', chain%several, 1.0_dp, 0.0_dp)
        call chain%sample(20, 7_int64, [3.0_dp, spread(0.0_dp, 1, size(chain%node) - 1)])
        call check('upper root', chain%node(1)%middle, 4.0_dp, 1e-8_dp)
        call chain%sample(20, 7_int64, [1.1_dp, spread(0.0_dp, 1, size(chain%node) - 1)])
        call check('lower root', chain%node(1)%middle, 4/3.0_dp, 1e-8_dp)
        tables%relation(4)%exponent(1) = exponent; tables%relation(3)%coefficient = coefficient
        call run(chain, ['energy'], [given_t('heating', 50.0_dp, 0.1_dp)])
        call check('single root', chain%several, 0.0_dp, 0.0_dp)
    end subroutine two_states

    subroutine bent_law()
        ! right = h^2 exp(-0.8 ln(h/2)^2) at h = 6
        type(model_chain_t) :: chain
        real(dp) :: part
        part = log(3.0_dp)
        tables%relation(6)%exponent(1) = 2; tables%relation(6)%accuracy = '0'
        tables%relation(6)%curvature = -0.8_dp; tables%relation(6)%about = 2
        call run(chain, ['right'], [given_t('heating', 6.0_dp, 0.0_dp)])
        call check('bent law', log(chain%node(1)%middle), 2*log(6.0_dp) - 0.8_dp*part**2, 1e-9_dp)
        call check('its exponent', chain%power(1, chain%position(tables%find('heating'))), 2 - 1.6_dp*part, 1e-9_dp)
        tables%relation(6)%sigma = 0.4_dp
        call run(chain, ['right'], [given_t('heating', 6.0_dp, 0.0_dp)])
        call check('measured error', log(chain%node(1)%high/chain%node(1)%low)/2, quantile*0.4_dp, &
            noise*0.4_dp)
        tables%relation(6)%sigma = 0
        tables%relation(6)%exponent(1) = 0; tables%relation(6)%accuracy = 'C'
        tables%relation(6)%curvature = 0
    end subroutine bent_law

    subroutine shipped()
        ! The tables in knowledge/ have no defects and give the confinement time of 3.7 s that the
        ! ITER Physics Basis, Nucl. Fusion 47 (2007) S1, states for 15 MA and 400 MW
        type(knowledge_t) :: known
        type(model_chain_t) :: chain
        character(256) :: directory
        type(chosen_t) :: none(0)
        integer :: k
        call get_command_argument(1, directory)
        call known%read(trim(directory), topics)
        if (known%message /= '') print '(a)', known%message
        call check('shipped tables', merge(0.0_dp, 1.0_dp, known%message == ''), 0.0_dp, 0.0_dp)
        if (known%message /= '') return
        call chain%init(known, 'tokamak', ['confinement_time'], [ &
            given_t('plasma_current', 15.0_dp, 0.0_dp), given_t('magnetic_field', 5.3_dp, 0.0_dp), &
            given_t('density', 1.01e20_dp, 0.0_dp), given_t('heating_power', 87.0_dp, 0.0_dp), &
            given_t('major_radius', 6.2_dp, 0.0_dp), given_t('minor_radius', 2.0_dp, 0.0_dp), &
            given_t('aspect_ratio', 3.1_dp, 0.0_dp), given_t('elongation', 1.7_dp, 0.0_dp), &
            given_t('ion_mass', 2.5_dp, 0.0_dp)], none)
        if (chain%message == '') call chain%sample(samples, 7_int64)
        if (chain%message /= '') print '(a)', chain%message
        call check('ITER confinement time', chain%node(1)%middle, 3.7_dp, 0.1_dp)
        ! HELIAS 5-B has a major radius of 22 m
        k = known%find('major_radius')
        known%quantity(k)%stellarator(2) = 21.9_dp
        call known%check()
        call check('device outside of the usual range', merge(0.0_dp, 1.0_dp, &
            index(known%message, 'HELIAS 5-B: major_radius outside') > 0), 0.0_dp, 0.0_dp)
    end subroutine shipped

    subroutine plasmas()
        ! The range of another kind of plasma is the span of at least two devices. It is the value
        ! of a quantity without input: 1, 2 and 8 keV give the median 2 sqrt(2) and ln(8)/sqrt(12)
        type(knowledge_t) :: known
        type(model_chain_t) :: chain
        type(chosen_t) :: none(0)
        type(given_t) :: given(1)
        given = [given_t('density', 1.0_dp, 0.0_dp)]
        known = tables
        known%quantity(2)%tokamak = [10.0_dp, 20.0_dp]
        known%plasma = [plasma('A', 'temperature', 1.0_dp, 2.0_dp), plasma('B', 'temperature', 4.0_dp, 8.0_dp), &
            plasma('A', 'heating', 1.0_dp, 9.0_dp)]
        call known%use_plasma('large', 'tokamak')
        call chain%init(known, 'tokamak', ['temperature'], given, none)
        call check('range of large plasmas', exp(chain%node(1)%constant), sqrt(200.0_dp), 1e-12_dp)
        call known%use_plasma('small', 'tokamak')
        call chain%init(known, 'tokamak', ['temperature'], given, none)
        call check('range of small plasmas', exp(chain%node(1)%constant), sqrt(8.0_dp), 1e-12_dp)
        call check('its width', chain%node(1)%sigma, log(8.0_dp)/sqrt(12.0_dp), 1e-12_dp)
        call chain%init(known, 'tokamak', ['heating'], given, none)
        call check('one device gives no range', merge(1.0_dp, 0.0_dp, chain%message == ''), 0.0_dp, 0.0_dp)
        call known%use_plasma('small', 'stellarator')
        call check('no device of this kind', merge(1.0_dp, 0.0_dp, known%message == ''), 0.0_dp, 0.0_dp)
    end subroutine plasmas

    type(plasma_t) function plasma(device, quantity, low, high)
        character(*), intent(in) :: device, quantity
        real(dp), intent(in) :: low, high
        plasma%device = device; plasma%kind = 'small'; plasma%configuration = 'tokamak'
        plasma%reference = 'x'; plasma%read = 'F'
        plasma%quantity(1) = quantity; plasma%low(1) = low; plasma%high(1) = high
    end function plasma

    subroutine refusals()
        type(model_chain_t) :: chain
        type(chosen_t) :: none(0)
        ! 1 - 2 has no positive solution
        call chain%init(tables, 'tokamak', ['spin'], [given_t('heating', 1.0_dp, 0.0_dp), &
            given_t('brake', 2.0_dp, 0.0_dp)], none)
        call chain%sample(10, 1_int64)
        call check('difference below zero', merge(1.0_dp, 0.0_dp, chain%message == ''), 0.0_dp, 0.0_dp)
        call chain%init(tables, 'tokamak', ['pressure'], [given_t('density', 1.0_dp, 0.1_dp)], none)
        call check('input without value', merge(1.0_dp, 0.0_dp, chain%message == ''), 0.0_dp, 0.0_dp)
        tables%relation(1)%exponent(2) = 2
        tables%message = ''
        call tables%check()
        call check('wrong dimensions', merge(1.0_dp, 0.0_dp, tables%message == ''), 0.0_dp, 0.0_dp)
    end subroutine refusals
end program test_model_chain
