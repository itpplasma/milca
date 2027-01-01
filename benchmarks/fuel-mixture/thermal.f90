program benchmark_fuel_mixture
    !! Reaction rates and powers of one plasma with D, T and He-3 for compare.py
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_fusion_channels
    use milca_fusion_reactivity_leaves, only: channel_rates
    implicit none
    real(dp), parameter :: density = 1.0e20_dp, kev = 1.602176634e-22_dp !! [MJ]
    real(dp), parameter :: t(7) = [3.0_dp, 5.0_dp, 10.0_dp, 20.0_dp, 30.0_dp, 50.0_dp, 80.0_dp]
    type(fuel_mixture_t) :: mix
    real(dp) :: r(channels)
    integer :: i
    mix = fuel_mixture([0.0_dp, 0.6_dp, 0.2_dp, 0.2_dp])
    print '(a)', 'T_keV,DT_m3_s,DDn_m3_s,DDp_m3_s,DHe3_m3_s,DT_MW_m3,DDn_MW_m3,DDp_MW_m3,'// &
        'DHe3_MW_m3,neutrons_MW_m3'
    do i = 1, size(t)
        call channel_rates(t(i), r(1), r(2), r(3), r(4))
        associate (born => density**2*mix%pairs*r)
            print '(f5.1, 9(",", es14.7))', t(i), r, born*channel_energy*kev, &
                sum(born*channel_neutron)*kev
        end associate
    end do
end program benchmark_fuel_mixture
