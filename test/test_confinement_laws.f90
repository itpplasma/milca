program test_confinement_laws
    ! Published laws of confinement in knowledge/ against values that their papers print, against
    ! their own prefactors in the printed units, and the derivatives of sums and bumps
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_cholesky, only: cholesky_factorization_t
    use fortnum_status, only: fortnum_status_t, FORTNUM_OK
    use milca_knowledge, only: knowledge_t, law_t, relation_t, topics, max_sources, max_parts
    use milca_model_chain, only: model_chain_t, given_t, chosen_t
    implicit none
    type(knowledge_t) :: tables
    character(256) :: directory
    logical :: failed = .false.

    directory = 'knowledge'
    if (command_argument_count() > 0) call get_command_argument(1, directory)
    call tables%read(trim(directory), topics)
    if (tables%message /= '') then
        print '(a)', tables%message
        error stop 1
    end if
    call prefactors()
    call printed_values()
    call similarity()
    call dimensionless()
    call dimensionless_rest()
    call compared()
    call goldston_of_pressure()
    call derivatives()
    call apart()
    call size_outside()
    call elongation_of_itpa20()
    if (failed) error stop 1

contains

    subroutine check(name, error, limit)
        character(*), intent(in) :: name
        real(dp), intent(in) :: error, limit
        print '(a60, 2es10.2, l2)', name, error, limit, abs(error) <= limit
        failed = failed .or. .not. abs(error) <= limit
    end subroutine check

    subroutine prefactors()
        ! The tables hold the density in m^-3. Six digits are stored
        integer :: i, k
        do i = 1, size(tables%law)
            associate (l => tables%law(i))
                if (.not. l%published > 0) cycle
                k = findloc(tables%relation%name, l%relation, 1)
                associate (r => tables%relation(k))
                    call check('prefactor '//trim(l%relation), log(r%coefficient/l%published) &
                        + sum(r%exponent, r%source == 'density')*log(l%density_unit), 1e-5_dp)
                end associate
            end associate
        end do
    end subroutine prefactors

    subroutine printed_values()
        ! Limit: two standard deviations of the rounding of prefactor, exponents and result, each
        ! uniform over its last digit, and the stated error of reading
        integer :: i
        real(dp), allocatable :: gain(:)
        real(dp) :: value
        do i = 1, size(tables%printed)
            associate (p => tables%printed(i))
                call evaluate([p%relation, p%part], p%source, p%value, value, gain)
                call check('printed '//trim(p%relation)//', '//trim(p%place), log(value/p%result), &
                    p%reading + 2*sqrt((p%last_digit/p%result)**2/12 + rounding(p%relation, &
                    p%part, p%source, p%value)))
            end associate
        end do
    end subroutine printed_values

    real(dp) function rounding(name, part, source, value) result(variance)
        character(*), intent(in) :: name, part(:), source(:)
        real(dp), intent(in) :: value(:)
        type(law_t) :: l
        real(dp) :: x
        integer :: i, k, j, r
        variance = 0
        do i = 0, size(part)
            k = tables%law_of(name)
            if (i > 0) then
                if (part(i) == '') cycle
                k = tables%law_of(part(i))
            end if
            if (k == 0) cycle
            l = tables%law(k)
            if (.not. l%published > 0) cycle
            r = findloc(tables%relation%name, l%relation, 1)
            x = (l%last_digit/l%published)**2/12
            do j = 1, size(source)
                if (source(j) == '') cycle
                if (.not. any(tables%relation(r)%source == source(j))) cycle
                x = x + (l%step*log(value(j)/merge(l%density_unit, 1.0_dp, &
                    source(j) == 'density')))**2/12
            end do
            variance = max(variance, x)
        end do
    end function rounding

    subroutine evaluate(name, source, value, result, gain)
        !! Value of a law at the given inputs and its exponents d ln(result)/d ln(source)
        character(*), intent(in) :: name(:), source(:)
        real(dp), intent(in) :: value(:)
        real(dp), intent(out) :: result
        real(dp), allocatable, intent(out) :: gain(:)
        type(model_chain_t) :: chain
        type(given_t), allocatable :: given(:)
        type(chosen_t), allocatable :: chosen(:)
        real(dp), allocatable :: x(:), a(:, :), b(:, :)
        character(32) :: target
        character(16) :: device
        integer :: k, at, r
        allocate (given(0), chosen(0))
        do k = 1, size(source)
            if (source(k) /= '') given = [given, given_t(source(k), value(k))]
        end do
        do k = 1, size(name)
            if (name(k) /= '') chosen = [chosen, chosen_t(name(k))]
        end do
        r = findloc(tables%relation%name, name(1), 1)
        target = tables%relation(r)%target; device = tables%relation(r)%configuration
        call chain%init(tables, device, [target], given, chosen)
        if (chain%message == '') call chain%settle(x)
        allocate (gain(size(source)), source=0.0_dp)
        result = tiny(1.0_dp)
        if (chain%message /= '') then
            print '(a)', trim(name(1))//': '//chain%message
            failed = .true.
            return
        end if
        result = exp(x(1))
        ! Chain rule through the intermediate quantities, whose graph has no loop
        b = chain%power; a = b
        do k = 1, size(x)
            a = b + matmul(b, a)
        end do
        do k = 1, size(source)
            if (source(k) == '') cycle
            at = chain%position(tables%find(source(k)))
            if (at > 0) gain(k) = a(1, at)
        end do
    end subroutine evaluate

    subroutine similarity()
        ! Exponents of laws that were derived with similarity fulfil 4 b_R - 8 b_n - b_I - 3 b_P
        ! - 5 b_B = 5 (Verdoolaege 2021, eq. 3), with b_I in B R at fixed safety factor and the
        ! small radius in b_R. Limit: rounding of the exponents to 0.01, each at most 0.005
        character(32), parameter :: law(*) = [character(32) :: 'tau_ipb98y2', &
            'tau_electrostatic_gyrobohm', 'tau_electrostatic', 'tau_petty08', &
            'tau_spherical_gyrobohm', 'tau_iss04', 'tau_iss95', 'tau_w7x_gyrobohm', &
            'tau_lackner_gottardi', 'tau_lhd_dense', 'tau_pedestal_type1']
        character(32), parameter :: input(6) = [character(32) :: 'major_radius', 'minor_radius', &
            'density', 'plasma_current', 'heating_power', 'magnetic_field']
        real(dp) :: b(6)
        integer :: i, k
        do i = 1, size(law)
            associate (r => tables%relation(findloc(tables%relation%name, law(i), 1)))
                do k = 1, 6
                    b(k) = sum(r%exponent, r%source == input(k))
                end do
                call check('similarity '//trim(law(i)), 4*(b(1) + b(2)) - 8*b(3) - b(4) - 3*b(5) &
                    - 5*b(6) - 5, 0.005_dp*(4 + 4 + 8 + 1 + 3 + 5))
            end associate
        end do
    end subroutine similarity

    subroutine dimensionless()
        ! tau B as powers of rho_*, beta and nu_* at fixed q against those that the papers print:
        ! Kaye 2006, table 2, and Buxton 2019, table 1. The size exponent follows from similarity.
        ! Left out are two rows of Buxton 2019 that do not follow from their own exponents: NSTX
        ! without density, converted with the density exponent 0.27 of the row above, and MAST,
        ! converted with the power exponent +0.61 in place of -0.61.
        ! Columns: exponents of current, field, density, power, then rho_*, beta, nu_*
        real(dp), parameter :: printed(7, 8) = reshape([ &
            0.57_dp, 1.08_dp, 0.44_dp, -0.73_dp, -5.81_dp, -0.65_dp, -0.43_dp, &
            0.58_dp, 1.01_dp, 0.43_dp, -0.70_dp, -5.31_dp, -0.49_dp, -0.41_dp, &
            0.52_dp, 0.87_dp, 0.27_dp, -0.50_dp, -3.75_dp, -0.02_dp, -0.45_dp, &
            0.58_dp, 0.87_dp, 0.48_dp, -0.68_dp, -4.92_dp, -0.30_dp, -0.32_dp, &
            0.93_dp, 0.15_dp, 0.41_dp, -0.69_dp, -2.68_dp, -0.90_dp, 0.00_dp, &
            0.75_dp, 0.30_dp, 0.32_dp, -0.47_dp, -3.00_dp, 0.00_dp, -0.30_dp, &
            0.72_dp, 0.09_dp, 0.51_dp, -0.55_dp, -2.77_dp, 0.00_dp, -0.08_dp, &
            0.54_dp, 0.91_dp, -0.05_dp, -0.38_dp, -3.00_dp, -0.17_dp, -0.53_dp], [7, 8])
        character(32), parameter :: law(8) = [character(32) :: 'tau_nstx', 'tau_nstx_elmy', &
            'tau_nstx_components', '', 'tau_ipb98y2', 'tau_petty08', &
            'tau_electrostatic', 'tau_spherical_gyrobohm'], name(3) = [character(32) :: &
            'rho_*', 'beta', 'nu_*'], input(4) = [character(32) :: 'plasma_current', &
            'magnetic_field', 'density', 'heating_power']
        real(dp) :: x(3), y(3), limit(3), b(4)
        integer :: i, k
        do i = 1, size(law)
            b = printed(:4, i)
            if (law(i) /= '') then
                associate (r => tables%relation(findloc(tables%relation%name, law(i), 1)))
                    b = [(sum(r%exponent, r%source == input(k)), k=1, 4)]
                end associate
            end if
            x = converted(b); limit = 0
            do k = 1, 4
                b(k) = b(k) + 0.005_dp; y = converted(b); b(k) = b(k) - 0.005_dp
                limit = limit + (y - x)**2/3
            end do
            limit = 2*sqrt(limit + 0.005_dp**2/3)
            do k = 1, 3
                call check('dimensionless '//trim(law(i))//' '//trim(name(k)), &
                    x(k) - printed(4 + k, i), limit(k))
            end do
        end do
    end subroutine dimensionless

    subroutine dimensionless_rest()
        ! The same for laws whose papers print tau over the Bohm time a^2 B/T, which has rho_*^-2 in tau B
        ! at fixed size, or tau times the gyration frequency. In this order: eq. 20 of McDonald 2007,
        ! table 6 of Yamada 2005, eq. 3 of Dinklage 2007, eq. 3 of the ISS04v3 paper, eq. 13 of
        ! Stroth 2021 (gyro-Bohm)
        character(32), parameter :: law(5) = [character(32) :: 'tau_errors_in_variables', &
            'tau_iss95', 'tau_iss04_weighted', 'tau_iss04_v3', 'tau_w7x_gyrobohm'], &
            input(4) = [character(32) :: 'plasma_current', 'magnetic_field', 'density', 'heating_power'], &
            name(3) = [character(32) :: 'rho_*', 'beta', 'nu_*']
        real(dp), parameter :: printed(3, 5) = reshape([-2.67_dp, -0.57_dp, -0.14_dp, &
            -2.71_dp, -0.16_dp, -0.04_dp, -3.22_dp, 0.06_dp, -0.11_dp, &
            -2.90_dp, -0.14_dp, -0.01_dp, -3.0_dp, 0.0_dp, 0.0_dp], [3, 5])
        real(dp) :: b(4), x(3), y(3), limit(3)
        integer :: i, k
        do i = 1, size(law)
            associate (r => tables%relation(findloc(tables%relation%name, law(i), 1)))
                b = [(sum(r%exponent, r%source == input(k)), k=1, 4)]
            end associate
            x = converted(b); limit = 0
            do k = 1, 4
                b(k) = b(k) + 0.005_dp; y = converted(b); b(k) = b(k) - 0.005_dp
                limit = limit + (y - x)**2/3
            end do
            limit = 2*sqrt(limit + 0.005_dp**2/3)
            do k = 1, 3
                call check('dimensionless '//trim(law(i))//' '//trim(name(k)), x(k) - printed(k, i), &
                    limit(k))
            end do
        end do
    end subroutine dimensionless_rest

    subroutine compared()
        ! Ratios of two laws that their papers print for a device, for laws whose papers print no
        ! time. Columns: minor and major radius, power, density, field, transform, lowest and highest
        real(dp), parameter :: w7x(6, 2) = reshape([0.51_dp, 5.5_dp, 0.5_dp, 2e19_dp, 2.4_dp, 0.9_dp, &
            0.51_dp, 5.5_dp, 4.0_dp, 7.5e19_dp, 2.4_dp, 0.9_dp], [6, 2])
        real(dp), parameter :: aug(6, 2) = reshape([0.63_dp, 1.6_dp, 0.5_dp, 2e19_dp, 2.3_dp, 0.37_dp, &
            0.63_dp, 1.6_dp, 4.0_dp, 7.5e19_dp, 2.6_dp, 0.57_dp], [6, 2])
        ! Yamada 2005, tables 1 and 2: means of ATF, CHS and Heliotron E
        real(dp), parameter :: heliotrons(6, 2) = reshape([0.19_dp, 0.94_dp, 0.53_dp, 3.23e19_dp, &
            0.79_dp, 0.54_dp, 0.27_dp, 2.17_dp, 1.08_dp, 4.07e19_dp, 1.66_dp, 0.95_dp], [6, 2])
        real(dp), parameter :: w7as(6, 2) = reshape([0.15_dp, 2.0_dp, 0.37_dp, 3.24e19_dp, 2.0_dp, &
            0.34_dp, 0.16_dp, 2.0_dp, 0.49_dp, 5.04e19_dp, 2.0_dp, 0.52_dp], [6, 2])
        ! Fujiwara 1999, first year of LHD
        real(dp), parameter :: lhd(6, 2) = reshape([0.59_dp, 3.75_dp, 0.5_dp, 1e19_dp, 1.5_dp, 0.59_dp, &
            0.59_dp, 3.75_dp, 2.3_dp, 5e19_dp, 1.5_dp, 0.59_dp], [6, 2])
        character(32), parameter :: s(6) = [character(32) :: 'minor_radius', 'major_radius', &
            'heating_power', 'density', 'magnetic_field', 'rotational_transform']
        character(32), parameter :: t(8) = [character(32) :: 'plasma_current', 'magnetic_field', &
            'heating_power', 'density', 'major_radius', 'aspect_ratio', 'elongation', 'ion_mass']
        ! Menard 2019: n = I/(pi a^2)
        real(dp), parameter :: nstx(8) = [0.75_dp, 0.5_dp, 4.0_dp, 7.263e19_dp, 0.86_dp, 1.5_dp, 2.0_dp, &
            2.0_dp], yushmanov(8) = [22.0_dp, 4.9_dp, 150.0_dp, 1.3e20_dp, 6.0_dp, 2.79_dp, 2.21_dp, 2.5_dp]
        real(dp), parameter :: same = 1e-9_dp
        ! Stroth 2021: the measured times are 13 and 30 % below ISS95 for W7-AS and ISS04 in W7-X, 16
        ! and 33 % in ASDEX Upgrade. A regression goes through the mean of its data within its scatter
        ! of 4.7 %
        call ratio('tau_iss04', 'tau_iss95_w7as', s, w7x, 0.87_dp/0.70_dp, 0.018_dp, 0.0_dp)
        call ratio('tau_iss04', 'tau_iss95_w7as', s, aug, 0.84_dp/0.67_dp, 0.019_dp, 0.0_dp)
        call ratio('tau_w7x_common_fit', 'tau_iss95_w7as', s, w7x, 0.87_dp, 0.01_dp, 0.047_dp)
        call ratio('tau_w7x_common_fit', 'tau_iss95_w7as', s, aug, 0.84_dp, 0.01_dp, 0.047_dp)
        ! Stroth 1996: the prefactor of ISS95 is the mean of those of the two families, 0.105 and 0.053
        call ratio('tau_heliotrons', 'tau_iss95', s, heliotrons, 0.053_dp/0.079_dp, 0.019_dp, 0.0_dp)
        ! Stroth 2021: ISS95 with 0.105 describes W7-AS, for which Stroth 1996 has the law of its own
        call ratio('tau_w7as', 'tau_iss95_w7as', s, w7as, 1.0_dp, 0.01_dp, 0.0_dp)
        ! Fujiwara 1999: the same data are 1.5 times ISS95, twice the law of LHD and like the law of
        ! Lackner and Gottardi with its own level, which is 1/0.68 of the one in the tables
        call ratio('tau_iss95', 'tau_lhd_law', s, lhd, 2.0_dp/1.5_dp, 0.35_dp, 0.0_dp)
        call ratio('tau_lackner_gottardi', 'tau_iss95', s, lhd, 0.68_dp*1.5_dp, 0.1_dp, 0.0_dp)
        ! Menard 2019: the prefactor makes both laws identical for a reference scenario of NSTX
        call ratio('tau_nstx_geometry', 'tau_ipb98y2', t, spread(nstx, 2, 2), 1.0_dp, 0.01_dp, 0.0_dp)
        ! Rice 2020: the saturated branch is ITER89-P
        call ratio('tau_ohmic_saturated', 'tau_iter89p', t, spread(yushmanov, 2, 2), 1.0_dp, same, 0.0_dp)
    end subroutine compared

    subroutine ratio(law, other, source, range, printed, last_digit, scatter)
        ! Limit: rounding of both laws and of the printed ratio, the scatter that the paper states
        ! and half of the change of the ratio over the range of the inputs
        character(*), intent(in) :: law, other, source(:)
        real(dp), intent(in) :: range(:, :), printed, last_digit, scatter
        character(32) :: none(1), name(1)
        real(dp) :: middle(size(source)), a, b, change, variance
        real(dp), allocatable :: gain(:), g(:)
        none = ''
        middle = sqrt(range(:, 1)*range(:, 2))
        name = law
        call evaluate(name, source, middle, a, g)
        gain = g
        name = other
        call evaluate(name, source, middle, b, g)
        gain = gain - g
        change = sum(abs(gain)*log(range(:, 2)/range(:, 1)))/2
        variance = rounding(law, none, source, middle) + rounding(other, none, source, middle) &
            + (last_digit/printed)**2/12 + scatter**2/4
        call check('ratio '//trim(law)//' to '//trim(other), log(a/(b*printed)), &
            change + 2*sqrt(variance) + 1e-9_dp)
    end subroutine ratio

    subroutine goldston_of_pressure()
        ! Goldston 1984 eliminates the power from eq. 6 with P = 6 pi^2 R a^2 kappa <n T>/tau and prints
        ! eq. 8, tau = 4.3e2 R^2.5 a^-2.74 I^2/<n T> in cm, A and eV/cm^3. Limit: rounding of 4.3
        ! and 0.037
        real(dp), parameter :: pi = acos(-1.0_dp), i = 0.4_dp, r = 1.65_dp, a = 0.4_dp, k = 1.3_dp, &
            pressure = 3e16_dp ! eV/cm^3
        real(dp), allocatable :: gain(:)
        real(dp) :: c, energy
        call evaluate(['tau_goldston'], [character(32) :: 'plasma_current', 'heating_power', &
            'major_radius', 'minor_radius', 'elongation'], [i, 1.0_dp, r, a, k], c, gain)
        energy = 6*pi**2*r*a**2*k*pressure*1e6_dp*1.602177e-19_dp*1e-6_dp ! MJ
        call check('Goldston with the pressure', log(c**2/energy/(430*(100*r)**2.5_dp &
            *(100*a)**(-2.74_dp)*(i*1e6_dp)**2/pressure)), &
            2*sqrt(((0.1_dp/4.3_dp)**2 + (2*0.001_dp/0.037_dp)**2)/12))
    end subroutine goldston_of_pressure

    pure function converted(b) result(x)
        ! Exponents of rho_* ~ T^1/2/(B R), beta ~ n T/B^2, nu_* ~ n R/T^2 with I ~ B R and
        ! T ~ P tau/(n R^3), from the powers of T, n and B in tau B
        real(dp), intent(in) :: b(4)
        real(dp) :: x(3), t, n, f
        t = b(4)/(1 + b(4)); n = (b(3) + b(4))/(1 + b(4)); f = (b(1) + b(2))/(1 + b(4)) + 1
        x(3) = -(t + f/2)/2; x(2) = n - x(3); x(1) = -f - 2*x(2)
    end function converted

    subroutine derivatives()
        ! Central differences with step h in the logarithm: error of the order h^2 and 1e-10/h
        ! from the tolerance of the solution
        real(dp), parameter :: h = 1e-3_dp
        character(32) :: source(10), name(3)
        real(dp) :: value(10), up, down, v
        real(dp), allocatable :: gain(:), other(:)
        integer :: k, test
        do test = 1, 3
            source = [character(32) :: 'plasma_current', 'magnetic_field', 'density', &
                'heating_power', 'major_radius', 'elongation', 'aspect_ratio', 'ion_mass', &
                'shaping_factor', '']
            value = [15.0_dp, 5.3_dp, 1e20_dp, 87.0_dp, 6.2_dp, 1.75_dp, 3.125_dp, 2.5_dp, &
                1.5_dp, 0.0_dp]
            name = [character(32) :: 'tau_two_term', 'tau_pedestal', 'tau_core']
            if (test > 1) then
                name = [character(32) :: 'tau_symbolic_all', '', '']
                source = [character(32) :: 'minor_radius', 'major_radius', 'heating_power', &
                    'density', 'magnetic_field', 'rotational_transform', 'aspect_ratio', '', '', '']
                value = [0.6_dp, 3.6_dp, 3.0_dp, 3e19_dp, 2.0_dp, 0.6_dp, 6.0_dp, 0.0_dp, &
                    0.0_dp, 0.0_dp]
                if (test == 3) value(7) = 5.2_dp ! other flank of the bump
            end if
            call evaluate(name, source, value, v, gain)
            do k = 1, size(source)
                if (source(k) == '') cycle
                value(k) = value(k)*exp(h); call evaluate(name, source, value, up, other)
                value(k) = value(k)*exp(-2*h); call evaluate(name, source, value, down, other)
                value(k) = value(k)*exp(h)
                call check('derivative '//trim(name(1))//' '//trim(source(k)), &
                    log(up/down)/(2*h) - gain(k), 2e-4_dp)
                if (source(k) == 'aspect_ratio') call check('derivative is not zero', &
                    0.1_dp/gain(k), 1.0_dp)
            end do
        end do
    end subroutine derivatives

    subroutine apart()
        ! Measured configuration factors never enter a law: the chain of a stellarator gives the
        ! law with factor 1, and the definition of the factor returns what was put in
        character(32) :: source(6) = [character(32) :: 'minor_radius', 'major_radius', &
            'heating_power', 'density', 'magnetic_field', 'rotational_transform']
        real(dp) :: value(6) = [0.5_dp, 5.5_dp, 5.0_dp, 5e19_dp, 2.5_dp, 0.9_dp], tau
        real(dp), allocatable :: gain(:)
        type(relation_t) :: r
        integer :: i
        call evaluate(['tau_iss04'], source, value, tau, gain)
        call check('ISS04 with factor 1', log(tau/(0.134_dp*0.5_dp**2.28_dp*5.5_dp**0.64_dp &
            *5.0_dp**(-0.61_dp)*5.0_dp**0.54_dp*2.5_dp**0.84_dp*0.9_dp**0.41_dp)), 1e-5_dp)
        do i = 1, size(tables%relation)
            r = tables%relation(i)
            if (r%target /= 'confinement_time') cycle
            call check('no factor in '//trim(r%name), merge(1.0_dp, 0.0_dp, &
                any(r%source == 'configuration_factor')), 0.0_dp)
        end do
    end subroutine apart

    subroutine size_outside()
        ! The law of MAST has no size in its formula and holds for 0.77 to 0.90 m. A given radius of
        ! 3 m is ln(3/0.90) beyond it, in units of half of ln(0.90/0.77)
        type(model_chain_t) :: chain
        real(dp), allocatable :: x(:)
        real(dp) :: radius, expected
        integer :: k
        do k = 1, 2
            radius = merge(0.85_dp, 3.0_dp, k == 1)
            call chain%init(tables, 'tokamak', [character(32) :: 'confinement_time'], &
                [given_t('plasma_current', 0.9_dp), given_t('magnetic_field', 0.45_dp), &
                given_t('heating_power', 2.0_dp), given_t('major_radius', radius)], &
                [chosen_t('tau_mast')])
            call chain%settle(x)
            expected = merge(0.0_dp, 2*log(3/0.9_dp)/log(0.9_dp/0.77_dp), k == 1)
            call check('size outside of the range of MAST', maxval(chain%node%outside) - expected, &
                1e-12_dp)
        end do
    end subroutine size_outside

    subroutine elongation_of_itpa20()
        ! The least squares of Verdoolaege 2021 on its public data, from sums of products
        ! (benchmarks/scaling-engine/itpa20.py), with the elongation that the table states for
        ! the law, have to give its printed exponents. Limit: the last printed digit, 0.01. Half of it
        ! is rounding, the other half is for the five rows that the public set has less than the paper.
        ! The other definition of the elongation misses the limit, so the check can tell them apart
        character(32), parameter :: input(9) = [character(32) :: 'plasma_current', &
            'magnetic_field', 'density', 'heating_power', 'major_radius', 'triangularity_factor', &
            'elongation', 'aspect_ratio', 'ion_mass']
        integer, parameter :: area = 7, volume = 10
        real(dp) :: s(11, 11), a(9, 9), b(9), printed(9), error(2)
        type(cholesky_factorization_t) :: factor
        type(fortnum_status_t) :: status
        character(512) :: line
        integer :: io, i, k, used(9), state
        open (newunit=io, file=trim(directory)//'/../test/data/itpa20_sums.txt', status='old', &
            action='read')
        i = 0
        do
            read (io, '(a)', iostat=state) line
            if (state /= 0) exit
            if (line(1:1) == '#') cycle
            i = i + 1; read (line, *) s(:, i)
        end do
        close (io)
        associate (r => tables%relation(findloc(tables%relation%name, 'tau_itpa20', 1)), &
                l => tables%law(tables%law_of('tau_itpa20')))
            printed = [(sum(r%exponent, r%source == input(k)), k=1, 9)]
            printed(8) = -printed(8) ! the fit has the inverse aspect ratio
            do i = 1, 2
                used = [(k, k=1, 9)]
                used(7) = merge(area, volume, (l%elongation == 'area') .eqv. i == 1)
                a = s(used, used); b = s(used, 11)
                call factor%factorize(a, status)
                if (status%code == FORTNUM_OK) call factor%solve(b, status)
                failed = failed .or. status%code /= FORTNUM_OK
                error(i) = maxval(abs(b - printed))
            end do
        end associate
        call check('ITPA20 fitted with its elongation', error(1), 0.01_dp)
        call check('the other elongation is told apart', 0.01_dp/error(2), 1.0_dp)
    end subroutine elongation_of_itpa20
end program test_confinement_laws
