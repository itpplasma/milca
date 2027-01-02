program yields
    !! Reactions of fast ions while they slow down for compare.py. Energies in keV
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_beam_fusion
    use milca_coulomb_logarithm, only: coulomb_electron, coulomb_fast
    use milca_fusion_channels
    implicit none
    real(dp), parameter :: amu = 1.66053906660e-27_dp, me = 9.1093837015e-31_dp, pi = acos(-1.0_dp)
    real(dp), parameter :: energy(10) = [50.0_dp, 75.0_dp, 100.0_dp, 125.0_dp, 150.0_dp, 200.0_dp, &
        250.0_dp, 300.0_dp, 400.0_dp, 500.0_dp]
    real(dp), parameter :: te(8) = [2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp, 7.0_dp, 10.0_dp, 20.0_dp, 50.0_dp]
    type(fast_rule_t) :: rule
    real(dp) :: pure_t(isotopes), equal(isotopes)
    integer :: i, j
    rule = fast_rule()
    pure_t = [0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp]; equal = [0.0_dp, 0.5_dp, 0.5_dp, 0.0_dp]
    print '(a)', 'case,fast,E,Te,Ti,n,tau_s,critical,ln_e,ln_i,rate_DT,rest,Q_DT,rate_DD_n'
    do j = 1, size(te)
        do i = 1, size(energy)
            call one('cold tritium', DEUTERIUM, energy(i), te(j), 1.0e-3_dp, 3.0e19_dp, pure_t)
        end do
    end do
    do j = 4, size(te) - 1
        do i = 1, size(energy)
            call one('cold half', DEUTERIUM, energy(i), te(j), 1.0e-3_dp, 1.0e20_dp, equal)
            call one('cold half', TRITIUM, energy(i), te(j), 1.0e-3_dp, 1.0e20_dp, equal)
            if (energy(i) < 2*te(j)) cycle
            call one('warm half', DEUTERIUM, energy(i), te(j), te(j), 1.0e20_dp, equal)
            call one('warm half', TRITIUM, energy(i), te(j), te(j), 1.0e20_dp, equal)
        end do
    end do
contains
    subroutine one(name, fast, e, te, ti, n, share)
        ! Q: fusion energy of D-T over the energy of the fast ion at birth
        character(*), intent(in) :: name
        integer, intent(in) :: fast
        real(dp), intent(in) :: e, te, ti, n, share(isotopes)
        type(fast_yield_t) :: y
        type(fuel_mixture_t) :: mix
        logical :: active(channels)
        real(dp) :: lne, lni, critical, tau
        mix = fuel_mixture(share)
        call coulomb_electron(n, 1000*te, lne)
        call coulomb_fast(n, 1000*te, 1000*e, isotope_mass(fast), 1.0_dp, mix%mass, lni)
        critical = te*isotope_mass(fast)*amu/me*(0.75_dp*sqrt(pi)*me/amu*mix%slowing*lni/lne)**(2.0_dp/3)
        tau = slowing_time(isotope_mass(fast), 1.0_dp, te, n, lne)
        ! Tritium reacts with no tritium in these channels
        active = .false.; active(CHANNEL_DT) = .true.; active(CHANNEL_DDN) = fast == DEUTERIUM
        call fast_yield(rule, fast, active, e, ti, critical, y)
        print '(4a, 12(",", es13.6))', name, ',', trim(isotope_name(fast)), '', e, te, ti, n, tau, &
            critical, lne, lni, y%rate(1), y%rest, &
            n*share(fast_target(CHANNEL_DT, fast))*tau*y%rate(1)*channel_energy(1)/e, y%rate(CHANNEL_DDN)
    end subroutine one
end program yields
