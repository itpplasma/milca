!> Owned fits of published formulas, as atomic datasets.
!>
!> janev_h_ionization: ln<sigma v> = sum_{n=0}^{8} b_n (ln T)^n, T in eV,
!> <sigma v> in cm^3/s, for e + H(1s) -> e + H+ + e (reaction 2.1.5) of
!> Janev, Langer, Evans and Post, "Elementary Processes in Hydrogen-Helium
!> Plasmas" (Springer 1987): fit form Sect. 8.2, p. 256, coefficients and
!> T_min = 2 eV p. 258. The book fits over 0.1 eV to 20 keV from T_min on.
!>
!> yamamura_tawara: the normal-incidence sputtering yield of Yamamura and
!> Tawara, At. Data Nucl. Data Tables 62, 149 (1996), Eq. (15), with
!> alpha* from Eq. (17), E_th from Eqs. (18)-(19) and the target parameters
!> U_s, Q, W and s of Table I, p. 168. The paper applies it to every
!> ion-target pair at any energy; the dataset declares 1 eV to 1 MeV.
!>
!> shull_van_steenberg: collisional ionization of X^z+ and recombination of
!> X^(z+1)+ to X^z+ of Shull and van Steenberg, Astrophys. J. Suppl. 48, 95
!> (1982), Eq. (1) with a_i = 0.1 and Eqs. (4)-(5), coefficients of Table 2
!> (p. 97; "rates refer to collisional ionization of and recombination to
!> the tabulated ion"). Their Table 3 covers 10^4 K to 10^7 K, the declared
!> range. Carbon only.
!>
!> bohdansky: the three-parameter normal-incidence yield Y = Q S_n(E/E_TF)
!> g(E_th/E) of Stangeby, The Plasma Boundary of Magnetic Fusion Devices
!> (IOP 2000), Eqs. 3.9-3.11, pp. 118-119, with E_TF, E_th and Q of
!> Table 3.2, p. 120. The rows of Be and W list all seven projectiles; of the
!> C row only H, D, T, He and C (self) are unambiguous in the print.
!>
!> reflection: R_N or R_E = A_1 ln(A_2 eps + e)/(1 + A_3 eps^A_4 + A_5
!> eps^A_6) of Krasheninnikov, Smolyakov and Kukushkin, On the Edge of
!> Magnetic Fusion Devices (Springer 2020), Eqs. 3.2-3.3, p. 53, with the
!> coefficients of Table 3.1, p. 54, for M_t/M_p > 20 and M_t/M_p = 3; the
!> book states the fit for 10 eV to 1 keV and that it fails below a few eV.
module milca_edge_atomic_fits
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_atomic_data, only: atomic_data_t, atomic_provenance_t, &
        atomic_log_poly, ATOMIC_RATE, ATOMIC_YIELD, ATOMIC_OK, ATOMIC_INVALID, &
        ATOMIC_NOT_FOUND, ATOMIC_FORM_YAMAMURA_TAWARA, ATOMIC_FORM_SV82_IONIZATION, &
        ATOMIC_FORM_SV82_RECOMBINATION, ATOMIC_FORM_BOHDANSKY, &
        ATOMIC_FORM_REFLECTION_FIT, ATOMIC_REFLECTION_N, ATOMIC_REFLECTION_E
    use milca_edge_atomic_leaves, only: yamamura_tawara_light, yamamura_tawara_heavy
    implicit none
    private
    public :: janev_h_ionization, yamamura_tawara, yamamura_tawara_target, shull_van_steenberg, &
        bohdansky, bohdansky_parameters, reflection_kra20

    ! Janev et al. (1987), p. 258, reaction 2.1.5
    real(dp), parameter :: janev_215(0:8) = [-3.271396786375e+01_dp, 1.353655609057e+01_dp, &
        -5.739328757388e+00_dp, 1.563154982022e+00_dp, -2.877056004391e-01_dp, &
        3.482559773737e-02_dp, -2.631976175590e-03_dp, 1.119543953861e-04_dp, &
        -2.039149852002e-06_dp]

    ! Yamamura and Tawara (1996), Table I: Z_2, U_s (eV), Q, W, s
    character(2), parameter :: yt_targets(5) = ['Be', 'C ', 'Fe', 'Mo', 'W ']
    real(dp), parameter :: yt_table(5, 5) = reshape([ &
        4.0_dp, 3.32_dp, 1.66_dp, 2.32_dp, 2.5_dp, &
        6.0_dp, 7.37_dp, 1.70_dp, 1.84_dp, 2.5_dp, &
        26.0_dp, 4.28_dp, 0.75_dp, 1.20_dp, 2.5_dp, &
        42.0_dp, 6.82_dp, 0.85_dp, 2.39_dp, 2.8_dp, &
        74.0_dp, 8.9_dp, 0.72_dp, 2.14_dp, 2.8_dp], [5, 5])

    ! Shull and van Steenberg (1982), Table 2, rows C1 to C6: A_col, T_col,
    ! A_rad, X_rad, A_di, B_di, T_0, T_1 (cm^3/s, K)
    real(dp), parameter :: sv82_carbon(8, 6) = reshape([ &
        1.44e-10_dp, 1.31e5_dp, 4.70e-13_dp, 6.24e-1_dp, 2.54e-3_dp, 4.42e-2_dp, 1.57e5_dp, 3.74e5_dp, &
        4.20e-11_dp, 2.83e5_dp, 2.30e-12_dp, 6.45e-1_dp, 6.15e-3_dp, 5.88e-2_dp, 1.41e5_dp, 1.41e5_dp, &
        1.92e-11_dp, 5.56e5_dp, 3.20e-12_dp, 7.70e-1_dp, 1.62e-3_dp, 3.43e-1_dp, 8.19e4_dp, 1.59e5_dp, &
        5.32e-12_dp, 7.48e5_dp, 7.50e-12_dp, 8.17e-1_dp, 4.78e-2_dp, 3.62e-1_dp, 3.44e6_dp, 5.87e5_dp, &
        2.87e-13_dp, 4.55e6_dp, 1.70e-11_dp, 7.21e-1_dp, 3.22e-2_dp, 3.15e-1_dp, 4.06e6_dp, 8.31e5_dp, &
        9.16e-14_dp, 5.68e6_dp, 1.47e-11_dp, 7.26e-1_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp], [8, 6])
    ! 10^4 K and 10^7 K in eV (k_B/e = 1380649/16021766340 eV/K)
    real(dp), parameter :: sv82_range(2) = [1.0e4_dp, 1.0e7_dp]*1380649.0_dp/16021766340.0_dp

    ! Stangeby (2000), Table 3.2: target, projectile, E_TF (eV), E_th (eV), Q
    integer, parameter :: nb = 19
    character(2), parameter :: b_target(nb) = [character(2) :: 'Be', 'Be', 'Be', 'Be', 'Be', &
        'Be', 'Be', 'C ', 'C ', 'C ', 'C ', 'C ', 'W ', 'W ', 'W ', 'W ', 'W ', 'W ', 'W ']
    character(2), parameter :: b_projectile(nb) = [character(2) :: 'H ', 'D ', 'T ', 'He', &
        'C ', 'O ', 'Be', 'H ', 'D ', 'T ', 'He', 'C ', 'H ', 'D ', 'T ', 'He', 'C ', 'O ', 'W ']
    real(dp), parameter :: b_param(3, nb) = reshape([ &
        256.0_dp, 20.0_dp, 0.1_dp, 282.0_dp, 9.0_dp, 0.3_dp, 308.0_dp, 21.0_dp, 0.24_dp, &
        780.0_dp, 30.0_dp, 0.59_dp, 4152.0_dp, 40.0_dp, 1.6_dp, 6970.0_dp, 70.0_dp, 1.3_dp, &
        2208.0_dp, 25.0_dp, 1.4_dp, &
        415.0_dp, 35.0_dp, 0.035_dp, 447.0_dp, 30.0_dp, 0.10_dp, 479.0_dp, 30.0_dp, 0.20_dp, &
        1087.0_dp, 29.0_dp, 0.32_dp, 5687.0_dp, 42.0_dp, 1.5_dp, &
        9870.0_dp, 443.0_dp, 0.007_dp, 9923.0_dp, 220.0_dp, 0.019_dp, 9977.0_dp, 140.0_dp, 0.038_dp, &
        20373.0_dp, 110.0_dp, 0.106_dp, 66507.0_dp, 80.0_dp, 0.93_dp, 91979.0_dp, 40.0_dp, 2.2_dp, &
        1998599.0_dp, 65.0_dp, 20.0_dp], [3, nb])

    ! Krasheninnikov et al. (2020), Table 3.1: A_1..A_6 for R_N and R_E at
    ! M_t/M_p > 20 (columns 1, 2) and M_t/M_p = 3 (columns 3, 4)
    real(dp), parameter :: kra_table(6, 4) = reshape([ &
        0.8250_dp, 21.41_dp, 8.606_dp, 0.6425_dp, 1.907_dp, 1.927_dp, &
        0.6831_dp, 27.16_dp, 15.66_dp, 0.6598_dp, 7.967_dp, 1.822_dp, &
        0.3680_dp, 2.985_dp, 7.122_dp, 0.5802_dp, 4.211_dp, 1.597_dp, &
        0.2058_dp, 3.848_dp, 19.07_dp, 0.4872_dp, 15.13_dp, 1.638_dp], [6, 4])
contains
    !> E_th, E_TF and Q of Table 3.2 for a projectile on a target symbol.
    subroutine bohdansky_parameters(projectile, target, eth, etf, q, status)
        character(*), intent(in) :: projectile, target
        real(dp), intent(out) :: eth, etf, q
        integer, intent(out) :: status
        integer :: i
        eth = 0; etf = 0; q = 0
        status = ATOMIC_NOT_FOUND
        do i = 1, nb
            if (b_target(i) == target .and. b_projectile(i) == projectile) then
                etf = b_param(1, i); eth = b_param(2, i); q = b_param(3, i)
                status = ATOMIC_OK
                return
            end if
        end do
    end subroutine

    !> Three-parameter yield of a Table 3.2 pair, or of given parameters
    !> when eth, etf and q are present.
    subroutine bohdansky(data, projectile, target, status, eth, etf, q)
        type(atomic_data_t), intent(out) :: data
        character(*), intent(in) :: projectile, target
        integer, intent(out) :: status
        real(dp), intent(in), optional :: eth, etf, q
        if (present(eth) .and. present(etf) .and. present(q)) then
            data%bohdansky%eth = eth; data%bohdansky%etf = etf; data%bohdansky%q = q
            status = ATOMIC_OK
        else
            call bohdansky_parameters(projectile, target, data%bohdansky%eth, &
                data%bohdansky%etf, data%bohdansky%q, status)
            if (status /= ATOMIC_OK) return
        end if
        status = ATOMIC_INVALID
        if (.not. (data%bohdansky%eth > 0 .and. data%bohdansky%etf > 0 .and. &
            data%bohdansky%q > 0)) return
        data%quantity = ATOMIC_YIELD
        data%form = ATOMIC_FORM_BOHDANSKY
        associate (p => data%provenance)
            p%dataset = 'MILCA owned fit bohdansky'
            p%version = 'Stangeby 2000, Eqs. 3.9-3.11, Table 3.2'
            p%source = 'P.C. Stangeby, The Plasma Boundary of Magnetic Fusion Devices, IOP 2000, '// &
                'doi:10.1201/9780367801489'
            p%licence = 'MIT (MILCA); parameters cited from the publication'
            p%process = trim(projectile)//' -> '//trim(target)//' physical sputtering, normal incidence'
            p%isotope = trim(projectile)
            p%fit = 'Y(E) = Q S_n(E/E_TF) (1 - (E_th/E)^(2/3)) (1 - E_th/E)^2'
            p%uncertainty = 'factor of about 2 against experiment (Stangeby 2000, p. 119)'
            p%uncertainty_factor = 2
            p%y_unit = 'atoms/ion'
            p%x_range = [1.0_dp, 1.0e5_dp]
        end associate
        status = ATOMIC_OK
    end subroutine

    !> R_N (quantity ATOMIC_REFLECTION_N) or R_E (ATOMIC_REFLECTION_E) of a
    !> projectile (zp, mp in amu) on a target (zt, mt); the coefficient set
    !> follows the mass ratio: > 20, or 3 within 10 %; other ratios are
    !> not covered by Table 3.1.
    subroutine reflection_kra20(data, quantity, projectile, zp, mp, target, zt, mt, status)
        type(atomic_data_t), intent(out) :: data
        integer, intent(in) :: quantity
        character(*), intent(in) :: projectile, target
        real(dp), intent(in) :: zp, mp, zt, mt
        integer, intent(out) :: status
        integer :: column
        status = ATOMIC_INVALID
        if (quantity /= ATOMIC_REFLECTION_N .and. quantity /= ATOMIC_REFLECTION_E) return
        if (.not. (zp >= 1 .and. zt >= 1 .and. mp > 0 .and. mt > 0)) return
        if (mt/mp > 20) then
            column = 1
        else if (abs(mt/mp - 3) < 0.3_dp) then
            column = 3
        else
            status = ATOMIC_NOT_FOUND
            return
        end if
        if (quantity == ATOMIC_REFLECTION_E) column = column + 1
        data%reflection%mp = mp; data%reflection%mt = mt
        data%reflection%zp = zp; data%reflection%zt = zt
        data%reflection%a = kra_table(:, column)
        data%quantity = quantity
        data%form = ATOMIC_FORM_REFLECTION_FIT
        associate (p => data%provenance)
            p%dataset = 'MILCA owned fit reflection_kra20'
            p%version = 'Krasheninnikov, Smolyakov, Kukushkin 2020, Eqs. 3.2-3.3, Table 3.1'
            p%source = 'S. Krasheninnikov, A. Smolyakov, A. Kukushkin, On the Edge of Magnetic '// &
                'Fusion Devices, Springer 2020, doi:10.1007/978-3-030-49594-7'
            p%licence = 'MIT (MILCA); coefficients cited from the publication'
            p%process = trim(projectile)//' -> '//trim(target)//' reflection, normal incidence'
            p%isotope = trim(projectile)
            p%fit = 'R = A1 ln(A2 eps + e)/(1 + A3 eps^A4 + A5 eps^A6)'
            p%uncertainty = 'fit stated for about 10 eV to 1 keV; fails below a few eV (p. 53)'
            p%y_unit = '1'
            p%x_range = [1.0_dp, 1.0e4_dp]
        end associate
        status = ATOMIC_OK
    end subroutine

    subroutine janev_h_ionization(data, status)
        type(atomic_data_t), intent(out) :: data
        integer, intent(out) :: status
        type(atomic_provenance_t) :: p
        p%dataset = 'MILCA owned fit janev_h_ionization'
        p%version = 'Janev, Langer, Evans, Post 1987, p. 258'
        p%source = 'R.K. Janev et al., Elementary Processes in Hydrogen-Helium Plasmas, '// &
            'Springer 1987, doi:10.1007/978-3-642-71935-6'
        p%licence = 'MIT (MILCA); coefficients cited from the publication'
        p%process = 'e + H(1s) -> e + H+ + e (2.1.5)'
        p%isotope = 'H; electron-impact rate independent of the nuclear mass'
        p%fit = 'ln<sigma v>[cm3/s] = sum_{n=0}^{8} b_n (ln T[eV])^n'
        p%uncertainty = 'fit error 1.71e-5 relative to the book data (p. 258)'
        p%y_unit = 'm3/s'
        p%x_range = [2.0_dp, 2.0e4_dp]
        call atomic_log_poly(data, ATOMIC_RATE, reshape(janev_215, [9, 1]), 1.0e-6_dp, &
            1.0_dp, p, status)
    end subroutine

    !> U_s, Q, W and s of Table I for a tabulated target symbol.
    subroutine yamamura_tawara_target(symbol, z2, us, q, w, s, status)
        character(*), intent(in) :: symbol
        real(dp), intent(out) :: z2, us, q, w, s
        integer, intent(out) :: status
        integer :: i
        z2 = 0; us = 0; q = 0; w = 0; s = 0
        status = ATOMIC_NOT_FOUND
        do i = 1, size(yt_targets)
            if (yt_targets(i) == symbol) then
                z2 = yt_table(1, i); us = yt_table(2, i); q = yt_table(3, i)
                w = yt_table(4, i); s = yt_table(5, i)
                status = ATOMIC_OK
                return
            end if
        end do
    end subroutine

    !> Projectile (z1, m1 in amu) on a target of Table I (symbol, m2 in amu),
    !> or on any target whose Z_2, U_s, Q, W and s are given in target_parameters.
    subroutine yamamura_tawara(data, projectile, z1, m1, target, m2, status, target_parameters)
        type(atomic_data_t), intent(out) :: data
        character(*), intent(in) :: projectile, target
        real(dp), intent(in) :: z1, m1, m2
        integer, intent(out) :: status
        real(dp), intent(in), optional :: target_parameters(5)
        real(dp) :: z2, eth_over_us
        if (present(target_parameters)) then
            z2 = target_parameters(1); data%yt%us = target_parameters(2)
            data%yt%q = target_parameters(3); data%yt%w = target_parameters(4)
            data%yt%s = target_parameters(5)
            status = ATOMIC_INVALID
            if (.not. (z2 >= 1 .and. data%yt%us > 0 .and. data%yt%q > 0)) return
            status = ATOMIC_OK
        else
            call yamamura_tawara_target(target, z2, data%yt%us, data%yt%q, data%yt%w, &
                data%yt%s, status)
        end if
        if (status /= ATOMIC_OK) return
        status = ATOMIC_INVALID
        if (.not. (z1 >= 1 .and. m1 > 0 .and. m2 > 0)) return
        data%yt%z1 = z1; data%yt%z2 = z2; data%yt%m1 = m1; data%yt%m2 = m2
        if (m1 <= m2) then
            call yamamura_tawara_light(m1, m2, data%yt%alpha_star, eth_over_us)
        else
            call yamamura_tawara_heavy(m1, m2, data%yt%alpha_star, eth_over_us)
        end if
        data%yt%eth = eth_over_us*data%yt%us
        data%quantity = ATOMIC_YIELD
        data%form = ATOMIC_FORM_YAMAMURA_TAWARA
        associate (p => data%provenance)
            p%dataset = 'MILCA owned fit yamamura_tawara'
            p%version = 'Yamamura and Tawara 1996, Eqs. (15)-(22), Table I'
            p%source = 'Y. Yamamura, H. Tawara, At. Data Nucl. Data Tables 62, 149 (1996), '// &
                'doi:10.1006/adnd.1996.0005'
            p%licence = 'MIT (MILCA); parameters cited from the publication'
            p%process = trim(projectile)//' -> '//trim(target)//' physical sputtering, normal incidence'
            p%isotope = trim(projectile)
            p%fit = 'Y(E) = 0.042 Q alpha* S_n(E)/(U_s (1 + Gamma k_e eps^0.3)) (1 - sqrt(E_th/E))^s'
            p%uncertainty = 'empirical fit to scattered data, no stated uncertainty'
            p%y_unit = 'atoms/ion'
            p%x_range = [1.0_dp, 1.0e6_dp]
        end associate
        status = ATOMIC_OK
    end subroutine

    !> Ionization of X^z+ (ionization true) or recombination of X^(z+1)+ to
    !> X^z+ (false), element symbol 'C', 0 <= z < 6.
    subroutine shull_van_steenberg(data, element, z, ionization, status)
        type(atomic_data_t), intent(out) :: data
        character(*), intent(in) :: element
        integer, intent(in) :: z
        logical, intent(in) :: ionization
        integer, intent(out) :: status
        character(8) :: from, to
        status = ATOMIC_NOT_FOUND
        if (trim(element) /= 'C' .or. z < 0 .or. z > 5) return
        data%sv = sv82_carbon(:, z + 1)
        data%quantity = ATOMIC_RATE
        data%form = merge(ATOMIC_FORM_SV82_IONIZATION, ATOMIC_FORM_SV82_RECOMBINATION, ionization)
        write (from, '(a,i0,a)') 'C', z, '+'
        write (to, '(a,i0,a)') 'C', z + 1, '+'
        associate (p => data%provenance)
            p%dataset = 'MILCA owned fit shull_van_steenberg'
            p%version = 'Shull and van Steenberg 1982, Eqs. (1), (4), (5), Table 2'
            p%source = 'J.M. Shull, M. van Steenberg, Astrophys. J. Suppl. 48, 95 (1982), '// &
                'ADS 1982ApJS...48...95S'
            p%licence = 'MIT (MILCA); coefficients cited from the publication'
            if (ionization) then
                p%process = 'e + '//trim(from)//' -> '//trim(to)//' + 2e'
                p%fit = 'S = A_col T^(1/2) (1 + 0.1 T/T_col)^(-1) exp(-T_col/T), T in K'
            else
                p%process = 'e + '//trim(to)//' -> '//trim(from)//' (radiative + dielectronic)'
                p%fit = 'alpha = A_rad (T/1e4 K)^(-X_rad) + A_di T^(-3/2) exp(-T_0/T) '// &
                    '(1 + B_di exp(-T_1/T)), T in K'
            end if
            p%isotope = 'C; electron-impact rate independent of the nuclear mass'
            p%uncertainty = 'not stated; fits to Lotz (1967), experiment and Jacobs et al.'
            p%y_unit = 'm3/s'
            p%x_range = sv82_range
        end associate
        status = ATOMIC_OK
    end subroutine
end module milca_edge_atomic_fits
