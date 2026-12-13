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
module milca_edge_atomic_fits
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_atomic_data, only: atomic_data_t, atomic_provenance_t, &
        atomic_log_poly, ATOMIC_RATE, ATOMIC_YIELD, ATOMIC_OK, ATOMIC_INVALID, &
        ATOMIC_NOT_FOUND, ATOMIC_FORM_YAMAMURA_TAWARA
    use milca_edge_atomic_leaves, only: yamamura_tawara_light, yamamura_tawara_heavy
    implicit none
    private
    public :: janev_h_ionization, yamamura_tawara, yamamura_tawara_target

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
contains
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

    !> Projectile (z1, m1 in amu) on a target of Table I (symbol, m2 in amu).
    subroutine yamamura_tawara(data, projectile, z1, m1, target, m2, status)
        type(atomic_data_t), intent(out) :: data
        character(*), intent(in) :: projectile, target
        real(dp), intent(in) :: z1, m1, m2
        integer, intent(out) :: status
        real(dp) :: z2, eth_over_us
        call yamamura_tawara_target(target, z2, data%yt%us, data%yt%q, data%yt%w, &
            data%yt%s, status)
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
end module milca_edge_atomic_fits
