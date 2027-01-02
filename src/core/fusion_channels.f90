module milca_fusion_channels
    !! The four fusion reactions of hydrogen isotopes and helium-3 with their energies, and plasmas
    !! with any mixture of this fuel (docs/fuel-mixture.md). Energies in keV.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_fusion_reactivity_leaves, only: bosch_hale_product, fuel_mean, fuel_pairs
    use milca_power_ledger, only: channels, CHANNEL_DT, CHANNEL_DDN, CHANNEL_DDP, CHANNEL_DHE3, &
        reaction_energy, neutron_energy
    implicit none
    private
    public :: fuel_mixture_t, charged_product_t, fuel_mixture, channel_cross_section, channel_product

    public :: channels, CHANNEL_DT, CHANNEL_DDN, CHANNEL_DDP, CHANNEL_DHE3

    integer, parameter, public :: isotopes = 4, HYDROGEN = 1, DEUTERIUM = 2, TRITIUM = 3, &
        HELIUM3 = 4
    character(8), parameter, public :: channel_name(channels) = [character(8) :: 'D-T', 'D-D n', &
        'D-D p', 'D-He3']
    character(8), parameter, public :: isotope_name(isotopes) = [character(8) :: 'H', 'D', 'T', &
        'He-3']
    !> Atomic masses [u]
    real(dp), parameter, public :: isotope_mass(isotopes) = [1.0078_dp, 2.0141_dp, 3.0160_dp, &
        3.0160_dp]
    integer, parameter, public :: isotope_charge(isotopes) = [1, 1, 1, 2]
    !> Energy of a reaction, of its neutron and of its charged particles, as in the ledger
    real(dp), parameter, public :: channel_energy(channels) = 1000*reaction_energy
    real(dp), parameter, public :: channel_neutron(channels) = 1000*neutron_energy
    real(dp), parameter, public :: channel_charged(channels) = channel_energy - channel_neutron
    !> Helium-4 nuclei born per reaction
    real(dp), parameter, public :: channel_helium(channels) = [1, 0, 0, 1]
    integer, parameter, public :: channel_first(channels) = DEUTERIUM
    integer, parameter, public :: channel_second(channels) = [TRITIUM, DEUTERIUM, DEUTERIUM, &
        HELIUM3]
    !> Pairs of equal nuclei count once
    real(dp), parameter, public :: channel_once(channels) = [1.0_dp, 0.5_dp, 0.5_dp, 1.0_dp]

    type :: charged_product_t
        integer :: channel = 0
        real(dp) :: energy = 0, mass = 0, charge = 0 !! [keV], [u], [e]
    end type charged_product_t
    type(charged_product_t), parameter, public :: charged_product(6) = [ &
        charged_product_t(CHANNEL_DT, 3520.0_dp, 4.0015_dp, 2.0_dp), &
        charged_product_t(CHANNEL_DDN, 820.0_dp, 3.0149_dp, 2.0_dp), &
        charged_product_t(CHANNEL_DDP, 1011.0_dp, 3.0155_dp, 1.0_dp), &
        charged_product_t(CHANNEL_DDP, 3022.0_dp, 1.00728_dp, 1.0_dp), &
        charged_product_t(CHANNEL_DHE3, 3712.0_dp, 4.0015_dp, 2.0_dp), &
        charged_product_t(CHANNEL_DHE3, 14641.0_dp, 1.00728_dp, 1.0_dp)]

    type :: fuel_mixture_t
        real(dp) :: share(isotopes) = 0 !! of the fuel ions, sum 1
        !> Means over the fuel ions: charge, its square, mass [u], square of the charge over the mass
        real(dp) :: charge = 0, square = 0, mass = 0, slowing = 0
        !> Pairs per square of the fuel density, by channel
        real(dp) :: pairs(channels) = 0
        !> Derivatives in the logarithm of the amount of each isotope. They add up to zero, because
        !! only the ratios count
        real(dp), dimension(isotopes) :: dcharge = 0, dsquare = 0, dmass = 0, dslowing = 0
        real(dp) :: dshare(isotopes, isotopes) = 0 !! (share, amount)
        real(dp) :: dpairs(channels, isotopes) = 0
    end type fuel_mixture_t

contains

    pure type(fuel_mixture_t) function fuel_mixture(amount) result(mix)
        !! amount: of H, D, T and He-3 in any unit, not all zero
        real(dp), intent(in) :: amount(isotopes)
        real(dp), parameter :: z(isotopes) = isotope_charge
        real(dp) :: one(isotopes), pairs(isotopes)
        integer :: i, k
        do i = 1, isotopes
            one = 0; one(i) = 1
            call mean(one, mix%share(i), mix%dshare(i, :))
        end do
        call mean(z, mix%charge, mix%dcharge)
        call mean(z**2, mix%square, mix%dsquare)
        call mean(isotope_mass, mix%mass, mix%dmass)
        call mean(z**2/isotope_mass, mix%slowing, mix%dslowing)
        do k = 1, channels
            associate (a => channel_first(k), b => channel_second(k))
                call fuel_pairs(channel_once(k), mix%share(a), mix%share(b), mix%dshare(a, :), &
                    mix%dshare(b, :), pairs, mix%dpairs(k, :))
                mix%pairs(k) = pairs(1)
            end associate
        end do
    contains
        pure subroutine mean(g, value, change)
            real(dp), intent(in) :: g(isotopes)
            real(dp), intent(out) :: value, change(isotopes)
            call fuel_mean(amount(1), amount(2), amount(3), amount(4), g(1), g(2), g(3), g(4), value, &
                change(1), change(2), change(3), change(4))
        end subroutine mean
    end function fuel_mixture

    elemental real(dp) function channel_cross_section(channel, energy) result(sigma)
        !! [m^2] at the energy [keV] in the centre of mass
        integer, intent(in) :: channel
        real(dp), intent(in) :: energy
        real(dp), parameter :: millibarn = 1.0e-31_dp
        real(dp) :: product, slope
        sigma = 0
        if (.not. energy > 0) return
        call channel_product(channel, energy, product, slope)
        sigma = product/energy*millibarn
    end function channel_cross_section

    elemental subroutine channel_product(channel, energy, product, slope)
        !! Energy [keV] times cross section [mb] and its slope: Bosch and Hale, Nucl. Fusion 32, 611
        !! (1992), Tables IV and VI, within 2.5 % of their data from 0.5 keV to 4.7 MeV. The two
        !! fits of a resonant reaction meet at 530 and 900 keV as the paper advises.
        integer, intent(in) :: channel
        real(dp), intent(in) :: energy
        real(dp), intent(out) :: product, slope
        real(dp), parameter :: gamow(channels) = [34.3827_dp, 31.3970_dp, 31.3970_dp, 68.7508_dp]
        real(dp), parameter :: join(channels) = [530.0_dp, huge(1.0_dp), huge(1.0_dp), 900.0_dp]
        real(dp), parameter :: low(9, channels) = reshape([ &
            6.927e4_dp, 7.454e8_dp, 2.050e6_dp, 5.2002e4_dp, 0.0_dp, &
            6.38e1_dp, -9.95e-1_dp, 6.981e-5_dp, 1.728e-4_dp, &
            5.3701e4_dp, 3.3027e2_dp, -1.2706e-1_dp, 2.9327e-5_dp, -2.5151e-9_dp, &
            0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
            5.5576e4_dp, 2.1054e2_dp, -3.2638e-2_dp, 1.4987e-6_dp, 1.8181e-10_dp, &
            0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
            5.7501e6_dp, 2.5226e3_dp, 4.5566e1_dp, 0.0_dp, 0.0_dp, &
            -3.1995e-3_dp, -8.5530e-6_dp, 5.9014e-8_dp, 0.0_dp], [9, channels])
        real(dp), parameter :: high(5, channels) = reshape([ &
            -1.4714e6_dp, -8.4127e-3_dp, 4.7983e-6_dp, -1.0748e-9_dp, 8.5184e-14_dp, &
            0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
            0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
            -8.3993e5_dp, -2.6830e-3_dp, 1.1633e-6_dp, -2.1332e-10_dp, 1.4250e-14_dp], &
            [5, channels])
        if (energy <= join(channel)) then
            associate (c => low(:, channel))
                call bosch_hale_product(energy, gamow(channel), c(1), c(2), c(3), c(4), c(5), c(6), &
                    c(7), c(8), c(9), product, slope)
            end associate
        else
            associate (c => high(:, channel))
                call bosch_hale_product(energy, gamow(channel), c(1), 0.0_dp, 0.0_dp, 0.0_dp, &
                    0.0_dp, c(2), c(3), c(4), c(5), product, slope)
            end associate
        end if
    end subroutine channel_product
end module milca_fusion_channels
