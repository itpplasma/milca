program test_confinement_factor
    ! Factors over confinement laws in the conventions of the loss power, against the laws as
    ! printed and against published factors
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_confinement_factor, only: law_time, factor_ratio, set_factors
    use milca_knowledge, only: knowledge_t, topics
    use milca_power_ledger
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), six = 1.0e-5_dp !! six digits in the tables
    type(knowledge_t) :: tables
    character(256) :: root
    real(dp), allocatable :: value(:)
    logical :: failed = .false.
    call get_command_argument(1, root)
    call tables%read(trim(root)//'/knowledge', topics)
    allocate (value(size(tables%quantity)), source=0.0_dp)
    call iter()
    call w7x()
    if (failed) error stop 1
contains
    subroutine check(name, value, expected, tolerance)
        character(*), intent(in) :: name
        real(dp), intent(in) :: value, expected, tolerance
        logical :: ok
        ok = abs(value - expected) <= tolerance
        print '(a46, 3es13.5, l2)', name, value, expected, tolerance, ok
        failed = failed .or. .not. ok
    end subroutine check

    subroutine give(name, number)
        character(*), intent(in) :: name
        real(dp), intent(in) :: number
        value(tables%find(name)) = number
    end subroutine give

    subroutine iter()
        ! Design progress report of ITER-FEAT (2000), Table 2.2-1: HH = 1.0 with 86 MW, from which
        ! radiation is subtracted. IPB98(y,2) with 0.0562, MA, T, 1e19 m^-3, MW, m
        type(power_ledger_t) :: l
        real(dp) :: law, time, exponent, kappa
        real(dp), parameter :: thermal = 121, reduced = 80 + 40 + 1 - 22 - 7 - 17/3.0_dp
        kappa = 815/(2*pi**2*6.2_dp*2**2)
        law = 0.0562_dp*15**0.93_dp*5.3_dp**0.15_dp*10.2_dp**0.41_dp*6.2_dp**1.97_dp &
            *kappa**0.78_dp*(2/6.2_dp)**0.58_dp*2.5_dp**0.19_dp
        value = 0
        call give('plasma_current', 15.0_dp); call give('magnetic_field', 5.3_dp)
        call give('density', 1.02e20_dp); call give('major_radius', 6.2_dp)
        call give('elongation', kappa); call give('aspect_ratio', 3.1_dp)
        call give('ion_mass', 2.5_dp)
        call law_time(tables, 'tau_ipb98y2', value, reduced, time, exponent)
        call check('ITER: IPB98(y,2) at 86 MW [s]', time, law*reduced**(-0.69_dp), six*time)
        call check('exponent of the power', exponent, -0.69_dp, 1.0e-12_dp)
        call l%set(P_OTHER, 40.0_dp); call l%set(P_DIRECT, 40.0_dp); call l%set(P_OHMIC, 1.0_dp)
        call l%set(P_FAST_HEAT, 80.0_dp); call l%set(P_BREMSSTRAHLUNG, 22.0_dp)
        call l%set(P_SYNCHROTRON, 7.0_dp); call l%set(P_LINE, 17.0_dp)
        call l%set(W_THERMAL, 323.0_dp); call l%set(DW_THERMAL, 0.0_dp)
        call l%set(P_TO_ELECTRONS, 0.0_dp, ORIGIN_CONTAINED)
        call l%set(P_TO_IONS, 0.0_dp, ORIGIN_CONTAINED)
        call l%set(P_THERMALISED, 0.0_dp, ORIGIN_CONTAINED)
        call l%derive(); call set_factors(l, tables, value)
        ! Half of the last printed digit
        call check('ITER: HH of the design', l%value(FACTOR_IPB98_REDUCED), 1.0_dp, 0.05_dp)
        call check('ITER: factor of the database', l%value(FACTOR_IPB98), &
            323/thermal/(law*thermal**(-0.69_dp)), six)
        call check('ITER: ratio of the two', factor_ratio(l, TAU_REDUCED, TAU_THERMAL, exponent), &
            (reduced/thermal)**0.31_dp, 1.0e-12_dp)
        call check('the same from the factors', l%value(FACTOR_IPB98)/l%value(FACTOR_IPB98_REDUCED), &
            (reduced/thermal)**0.31_dp, 1.0e-12_dp)
        if (any(l%origin([FACTOR_ISS95, FACTOR_ISS04]) /= ORIGIN_UNKNOWN)) then
            print '(a)', 'factor without rotational transform'
            failed = .true.
        end if
    end subroutine iter

    subroutine w7x()
        ! Bannmann et al., Phys. Rev. E 114, 015201 (2026), Tables I and II, 20241204.072:
        ! 1.8 MJ, 3.5 MW of electron cyclotron waves and 3.5 MW of beams, 260 +- 15 ms and 251 ms of
        ! ISS04, factor 1.04. The density is not printed. ISS04 with 0.134, m, MW, 1e19 m^-3, T
        type(power_ledger_t) :: l
        real(dp) :: law, n, time, exponent
        call l%set(W_DIAMAGNETIC, 1.8_dp)
        call l%no_beam(); call l%set(P_ELECTRON_CYCLOTRON, 3.5_dp); call l%set(P_BEAM, 3.5_dp)
        call l%set(P_OTHER, 0.0_dp); call l%set(P_OHMIC, 0.0_dp); call l%set(P_CHARGED, 0.0_dp)
        call l%derive()
        ! Half of the last digit of the energy and of both powers, and the printed error
        call check('W7-X: confinement time [s]', l%value(TAU_CONFINED), 0.260_dp, &
            0.257_dp*(0.05_dp/1.8_dp + 0.1_dp/7) + 0.015_dp)
        ! Density at which the law gives the printed 251 ms. a and iota of Table II, 2.5 T assumed
        law = 0.134_dp*0.55_dp**2.28_dp*5.5_dp**0.64_dp*7**(-0.61_dp)*2.5_dp**0.84_dp &
            *0.91_dp**0.41_dp
        n = (0.251_dp/law)**(1/0.54_dp)
        value = 0
        call give('minor_radius', 0.55_dp); call give('major_radius', 5.5_dp)
        call give('density', n*1.0e19_dp); call give('magnetic_field', 2.5_dp)
        call give('rotational_transform', 0.91_dp)
        call law_time(tables, 'tau_iss04', value, 7.0_dp, time, exponent)
        call check('W7-X: ISS04 [s]', time, 0.251_dp, six*time)
        print '(a, f5.1, a)', 'density for 251 ms: ', n, ' 1e19 m^-3'
        call l%set(TAU_CONFINED, 0.260_dp, ORIGIN_GIVEN); call set_factors(l, tables, value)
        call check('W7-X: factor over ISS04', l%value(FACTOR_ISS04), 1.04_dp, 0.005_dp)
        ! ISS95, 0.079 and its exponents
        call check('W7-X: ISS04 over ISS95', l%value(FACTOR_ISS95)/l%value(FACTOR_ISS04), &
            0.251_dp/(0.079_dp*0.55_dp**2.21_dp*5.5_dp**0.65_dp*7**(-0.59_dp)*n**0.51_dp &
            *2.5_dp**0.83_dp*0.91_dp**0.4_dp), 2*six*2)
    end subroutine w7x
end program test_confinement_factor
