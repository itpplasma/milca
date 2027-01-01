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
            'tau_lackner_gottardi', 'tau_lhd_dense']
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
