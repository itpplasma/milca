!> Radiated power of one impurity ion per electron and mean charge of an impurity that stays
!> for a finite time tau in the plasma: fits log10 y = cubic polynomial of log10(T/eV) and
!> log10(n_e tau/(1e19 m^-3 s)) in six ranges of temperature (docs/divertor-detachment.md).
!>
!> Coefficients: A. A. Mavrin, J. Fusion Energy 36, 161 (2017), doi:10.1007/s10894-017-0136-z,
!> as listed in TORAX (Copyright DeepMind Technologies Limited, Apache-2.0,
!> github.com/google-deepmind/torax, commit fcd40a62, noncoronal_cooling_rate.py and
!> noncoronal_charge_states.py), compared with the list of radas (MIT) by
!> benchmarks/divertor-detachment. Tungsten: coronal equilibrium only, Mavrin (2018),
!> doi:10.1080/10420150.2018.1462361, converted by benchmarks/impurity-transport.
module milca_edge_cooling_rate
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_divertor_detachment_leaves, only: cooling_fit
    implicit none
    private
    public :: cooling_t, cooling_species, cooling_power_law, cooling_rate, cooling_charge, &
        cooling_rate_smooth

    integer, parameter, public :: COOLING_OK = 0, COOLING_UNKNOWN = 1
    !> n_e tau [m^-3 s] from which on the ions are in coronal equilibrium.
    real(dp), parameter, public :: COOLING_CORONAL = 1e19_dp

    !> Cooling rate [W m^3] of one species: range k holds from edge(k) to edge(k+1) [eV]. The
    !> charge belongs to charge_edge.
    type :: cooling_t
        character(2) :: name = ''
        real(dp) :: edge(7) = 0, fit(10, 6) = 0, charge_edge(7) = 0, charge_fit(10, 6) = 0
    end type cooling_t

    character(2), parameter :: names(6) = [character(2) :: 'C', 'N', 'O', 'Ne', 'Ar', 'W']
    real(dp), parameter :: rate_edges(7, 6) = reshape([ &
        1.0_dp, 7.0_dp, 20.0_dp, 70.0_dp, 200.0_dp, 700.0_dp, 15000.0_dp, &
        1.0_dp, 10.0_dp, 30.0_dp, 100.0_dp, 300.0_dp, 1000.0_dp, 15000.0_dp, &
        1.0_dp, 10.0_dp, 30.0_dp, 100.0_dp, 300.0_dp, 1000.0_dp, 15000.0_dp, &
        1.0_dp, 10.0_dp, 70.0_dp, 300.0_dp, 1000.0_dp, 3000.0_dp, 15000.0_dp, &
        1.0_dp, 10.0_dp, 50.0_dp, 150.0_dp, 500.0_dp, 1500.0_dp, 10000.0_dp, &
        100.0_dp, 387.298_dp, 1500.0_dp, 2449.49_dp, 4000.0_dp, 20000.0_dp, 100000.0_dp], [7, 6])
    real(dp), parameter :: rate_fit(10, 6, 6) = reshape([ &
        ! C
        -34.509_dp, 6.7599_dp, -0.01714_dp, -4.0337_dp, 0.15517_dp, &
        0.02111_dp, 0.65977_dp, -0.17392_dp, -0.02927_dp, 0.00176_dp, &
        -49.228_dp, 53.922_dp, 0.84584_dp, -51.128_dp, -0.89366_dp, &
        -0.02271_dp, 14.758_dp, 0.16371_dp, 0.29362_dp, 0.05588_dp, &
        -19.1_dp, -15.476_dp, 4.2962_dp, 2.1893_dp, -6.1658_dp, &
        0.16098_dp, 1.1021_dp, 2.1568_dp, 0.11101_dp, 0.0427_dp, &
        -67.743_dp, 41.606_dp, -5.3665_dp, -15.734_dp, 6.176_dp, &
        0.7801_dp, 1.7905_dp, -1.732_dp, -0.27897_dp, 0.02345_dp, &
        -24.016_dp, -7.3974_dp, 2.9707_dp, 1.6859_dp, -2.1965_dp, &
        0.30521_dp, -0.11147_dp, 0.38653_dp, 0.03897_dp, 0.07869_dp, &
        -28.126_dp, -4.1679_dp, 0.49937_dp, 0.90578_dp, -0.53687_dp, &
        0.25962_dp, -0.05831_dp, 0.1042_dp, 0.04661_dp, 0.07395_dp, &
        ! N
        -35.312_dp, 7.1926_dp, 0.00782_dp, -3.5696_dp, -0.0128_dp, &
        0.01118_dp, 0.35812_dp, -0.00251_dp, -0.02202_dp, -0.001_dp, &
        -58.692_dp, 68.148_dp, 0.36209_dp, -54.257_dp, 0.14835_dp, &
        -0.00147_dp, 13.476_dp, -0.29646_dp, 0.22706_dp, 0.05422_dp, &
        -20.301_dp, -8.8594_dp, 6.05_dp, -2.7129_dp, -7.67_dp, &
        0.10705_dp, 1.9691_dp, 2.3943_dp, 0.14088_dp, 0.04745_dp, &
        -77.571_dp, 50.488_dp, -6.5889_dp, -18.187_dp, 6.8691_dp, &
        0.83119_dp, 2.0259_dp, -1.7572_dp, -0.29376_dp, 0.0172_dp, &
        -29.401_dp, -0.38191_dp, 3.527_dp, -1.0347_dp, -2.4192_dp, &
        0.32269_dp, 0.22501_dp, 0.39511_dp, 0.02651_dp, 0.07893_dp, &
        -27.201_dp, -4.464_dp, 0.7696_dp, 0.9245_dp, -0.6772_dp, &
        0.26185_dp, -0.05628_dp, 0.12014_dp, 0.04687_dp, 0.07925_dp, &
        ! O
        -36.208_dp, 7.5487_dp, 0.02334_dp, -2.1983_dp, -0.10131_dp, &
        0.00806_dp, -0.65108_dp, 0.08457_dp, -0.02171_dp, -0.00212_dp, &
        -29.057_dp, -15.228_dp, -3.146_dp, 20.826_dp, 5.9427_dp, &
        0.1061_dp, -8.0843_dp, -2.6827_dp, 0.01035_dp, 0.02648_dp, &
        -29.37_dp, 8.7451_dp, 6.3827_dp, -12.357_dp, -7.6451_dp, &
        -0.02223_dp, 3.4958_dp, 2.2661_dp, 0.25727_dp, 0.0778_dp, &
        -0.04412_dp, -54.918_dp, -9.5003_dp, 28.883_dp, 8.5536_dp, &
        0.55336_dp, -4.8731_dp, -1.9172_dp, -0.15709_dp, 0.01637_dp, &
        -37.073_dp, 7.8826_dp, 3.7999_dp, -3.8006_dp, -2.2619_dp, &
        0.5027_dp, 0.52144_dp, 0.30219_dp, -0.06633_dp, 0.06114_dp, &
        -25.037_dp, -5.7568_dp, 1.2973_dp, 1.204_dp, -0.91955_dp, &
        0.28988_dp, -0.07678_dp, 0.14568_dp, 0.03925_dp, 0.08301_dp, &
        ! Ne
        -38.61_dp, 12.606_dp, 0.17866_dp, -10.213_dp, -0.77051_dp, &
        0.02751_dp, 4.339_dp, 0.64207_dp, -0.03356_dp, -0.00013333_dp, &
        -36.822_dp, 4.9706_dp, -1.5334_dp, 1.1973_dp, 2.7279_dp, &
        0.09009_dp, -1.3992_dp, -1.1084_dp, 0.01362_dp, 0.0243_dp, &
        -6.6901_dp, -24.212_dp, 7.3589_dp, 5.7352_dp, -7.4602_dp, &
        -0.07903_dp, -0.08502_dp, 1.8679_dp, 0.22507_dp, 0.07142_dp, &
        -112.61_dp, 85.765_dp, -2.1093_dp, -30.372_dp, 2.2928_dp, &
        0.77055_dp, 3.5346_dp, -0.56062_dp, -0.18569_dp, 0.03755_dp, &
        -263.3_dp, 216.73_dp, 1.2973_dp, -67.799_dp, -0.7331_dp, &
        0.44883_dp, 7.0398_dp, 0.09319_dp, -0.01539_dp, 0.07766_dp, &
        -111.74_dp, 61.907_dp, 4.7967_dp, -16.289_dp, -2.5731_dp, &
        0.4262_dp, 1.4263_dp, 0.33443_dp, -0.00093734_dp, 0.08422_dp, &
        ! Ar
        -36.586_dp, 12.841_dp, 0.02308_dp, -12.087_dp, -0.0098_dp, &
        -0.00246_dp, 4.8823_dp, -0.03747_dp, 0.00111_dp, 0.00111_dp, &
        -48.732_dp, 38.185_dp, -0.70622_dp, -25.859_dp, 1.285_dp, &
        -0.06871_dp, 5.4372_dp, -0.52157_dp, 0.14016_dp, 0.01912_dp, &
        -23.157_dp, -8.5132_dp, 1.5617_dp, 1.5478_dp, -1.888_dp, &
        0.2283_dp, 0.28279_dp, 0.55767_dp, -0.0996_dp, -0.01528_dp, &
        -68.134_dp, 36.408_dp, -7.3868_dp, -10.735_dp, 6.88_dp, &
        0.31142_dp, 0.8044_dp, -1.574_dp, -0.09918_dp, 0.00945_dp, &
        55.851_dp, -78.618_dp, 10.52_dp, 22.871_dp, -7.7061_dp, &
        -0.1853_dp, -2.1616_dp, 1.4123_dp, 0.18409_dp, 0.06747_dp, &
        -62.758_dp, 25.163_dp, -0.74717_dp, -6.817_dp, 0.69486_dp, &
        0.46946_dp, 0.59969_dp, -0.13487_dp, -0.08138_dp, 0.02584_dp, &
        ! W
        -17.683729_dp, -15.66980302_dp, 0.0_dp, 6.052877258_dp, &
        0.0_dp, 0.0_dp, -0.7458004999_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
        -13.54214512_dp, -20.45350711_dp, 0.0_dp, 7.89795451_dp, &
        0.0_dp, 0.0_dp, -0.9834414997_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
        80.1842428_dp, -117.4378215_dp, 0.0_dp, 40.93500343_dp, &
        0.0_dp, 0.0_dp, -4.696324437_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
        -1639.982364_dp, 1404.831266_dp, 0.0_dp, -408.1728158_dp, &
        0.0_dp, 0.0_dp, 39.47578116_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
        -117.2279151_dp, 64.17600879_dp, 0.0_dp, -15.70167753_dp, &
        0.0_dp, 0.0_dp, 1.263586303_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
        -35.23189663_dp, 7.087790257_dp, 0.0_dp, -2.440687625_dp, &
        0.0_dp, 0.0_dp, 0.2358487678_dp, 0.0_dp, 0.0_dp, 0.0_dp], &
        [10, 6, 6])
    real(dp), parameter :: charge_edges(7, 6) = reshape([ &
        1.0_dp, 3.0_dp, 10.0_dp, 30.0_dp, 100.0_dp, 300.0_dp, 15000.0_dp, &
        1.0_dp, 3.0_dp, 10.0_dp, 30.0_dp, 100.0_dp, 300.0_dp, 15000.0_dp, &
        1.0_dp, 3.0_dp, 10.0_dp, 30.0_dp, 100.0_dp, 1000.0_dp, 15000.0_dp, &
        1.0_dp, 3.0_dp, 30.0_dp, 150.0_dp, 700.0_dp, 3000.0_dp, 10000.0_dp, &
        1.0_dp, 3.0_dp, 30.0_dp, 150.0_dp, 800.0_dp, 3000.0_dp, 15000.0_dp, &
        100.0_dp, 272.367_dp, 1500.0_dp, 2597.97_dp, 4000.0_dp, 15459.5_dp, 100000.0_dp], [7, 6])
    real(dp), parameter :: charge_fit(10, 6, 6) = reshape([ &
        ! C
        -0.17799_dp, 2.4465_dp, 0.01837_dp, -12.305_dp, -1.2788_dp, &
        -0.07443_dp, 19.589_dp, 3.3268_dp, 0.32173_dp, 0.01702_dp, &
        0.68333_dp, -2.0893_dp, 0.14225_dp, 3.0963_dp, -0.48037_dp, &
        -0.03024_dp, -1.1135_dp, 0.3517_dp, 0.02164_dp, 0.00222_dp, &
        -1.3092_dp, 4.1883_dp, 0.11598_dp, -3.0465_dp, -0.18574_dp, &
        -0.03543_dp, 0.73542_dp, 0.07547_dp, 0.0325_dp, 0.00474_dp, &
        1.7808_dp, -1.326_dp, 0.5115_dp, 0.23885_dp, -0.68025_dp, &
        -0.02304_dp, 0.08005_dp, 0.21915_dp, 0.00658_dp, -0.00165_dp, &
        -4.7139_dp, 6.0788_dp, -0.57445_dp, -2.1878_dp, 0.62149_dp, &
        0.05354_dp, 0.25342_dp, -0.16397_dp, -0.03455_dp, -0.00189_dp, &
        0.41877_dp, 0.34803_dp, 0.13581_dp, -0.11064_dp, -0.08023_dp, &
        0.00302_dp, 0.01153_dp, 0.01245_dp, 0.00384_dp, 0.00695_dp, &
        ! N
        -0.6073_dp, 6.7436_dp, 0.05088_dp, -24.611_dp, -1.4903_dp, &
        -0.14348_dp, 28.891_dp, 3.3994_dp, 0.4064_dp, 0.01009_dp, &
        -0.1236_dp, -0.15013_dp, -0.02827_dp, 1.9528_dp, 0.17398_dp, &
        0.00833_dp, -1.1502_dp, -0.17399_dp, -0.02593_dp, 0.00297_dp, &
        -3.0201_dp, 6.8387_dp, -0.43181_dp, -4.0233_dp, 0.73774_dp, &
        -0.01312_dp, 0.74141_dp, -0.30713_dp, 0.01037_dp, 0.00511_dp, &
        -1.1575_dp, 3.5522_dp, 0.34654_dp, -2.2595_dp, -0.45913_dp, &
        -0.04094_dp, 0.47727_dp, 0.15_dp, 0.02851_dp, 0.00398_dp, &
        5.3055_dp, -7.4489_dp, -0.88428_dp, 3.8373_dp, 0.81585_dp, &
        0.04067_dp, -0.62886_dp, -0.18832_dp, -0.02974_dp, -0.00404_dp, &
        0.24555_dp, 0.54906_dp, 0.15955_dp, -0.16552_dp, -0.08832_dp, &
        0.00475_dp, 0.01641_dp, 0.01245_dp, 0.00183_dp, 0.00616_dp, &
        ! O
        -0.95815_dp, 8.606_dp, 0.01881_dp, -23.986_dp, -0.40039_dp, &
        -0.13987_dp, 21.422_dp, 0.78251_dp, 0.37189_dp, 0.01682_dp, &
        -1.0843_dp, 3.4193_dp, -0.18379_dp, -2.4888_dp, 0.62117_dp, &
        0.00086902_dp, 0.64064_dp, -0.47287_dp, -0.0234_dp, 0.00234_dp, &
        1.5515_dp, -4.0874_dp, -0.14906_dp, 4.3356_dp, 0.21524_dp, &
        -0.01711_dp, -1.3034_dp, -0.07507_dp, 0.0094_dp, 0.00472_dp, &
        -0.87537_dp, 2.8142_dp, 0.31564_dp, -1.5982_dp, -0.38355_dp, &
        -0.04941_dp, 0.3026_dp, 0.11692_dp, 0.03389_dp, 0.00602_dp, &
        2.041_dp, -2.0842_dp, -0.3097_dp, 1.0431_dp, 0.2736_dp, &
        0.02941_dp, -0.15838_dp, -0.05889_dp, -0.01517_dp, 0.00068667_dp, &
        0.51222_dp, 0.33703_dp, 0.13422_dp, -0.09627_dp, -0.06643_dp, &
        0.01525_dp, 0.0091_dp, 0.00872_dp, -7.5344e-05_dp, 0.00754_dp, &
        ! Ne
        -3.3816_dp, 21.546_dp, 0.05279_dp, -38.551_dp, 1.1151_dp, &
        -0.25719_dp, 17.595_dp, -3.7001_dp, 0.15688_dp, -0.01548_dp, &
        -0.60381_dp, 2.1443_dp, 0.15187_dp, -1.6424_dp, -0.37364_dp, &
        -0.03711_dp, 0.55371_dp, 0.21255_dp, 0.04639_dp, 0.01036_dp, &
        -5.2745_dp, 8.5325_dp, -0.42933_dp, -3.8758_dp, 0.50111_dp, &
        -0.00944_dp, 0.57791_dp, -0.14192_dp, 0.00709_dp, 0.00622_dp, &
        5.7405_dp, -5.8032_dp, 0.19982_dp, 2.2647_dp, -0.20411_dp, &
        -0.01761_dp, -0.28482_dp, 0.0498_dp, 0.00665_dp, 0.00296_dp, &
        4.2006_dp, -3.1864_dp, 0.0527_dp, 1.0504_dp, -0.0027_dp, &
        0.01571_dp, -0.11477_dp, -0.00458_dp, -0.00612_dp, 0.00335_dp, &
        14.412_dp, -10.957_dp, -1.0029_dp, 2.9793_dp, 0.57614_dp, &
        0.0919_dp, -0.26962_dp, -0.08125_dp, -0.01945_dp, 0.01025_dp, &
        ! Ar
        -1.6479_dp, 17.269_dp, 0.63469_dp, -54.795_dp, -2.5512_dp, &
        -0.11689_dp, 56.009_dp, 1.6808_dp, 0.00572_dp, -0.00239_dp, &
        -0.037_dp, 0.84654_dp, 0.19686_dp, -0.44897_dp, -0.42059_dp, &
        -0.02702_dp, 0.2057_dp, 0.2005_dp, 0.01466_dp, 0.00325_dp, &
        -2.1815_dp, 5.6525_dp, 0.58842_dp, -3.4723_dp, -0.66826_dp, &
        -0.01905_dp, 0.71256_dp, 0.18688_dp, 0.01205_dp, 0.0047_dp, &
        0.3444_dp, -0.88102_dp, -0.82562_dp, 0.96778_dp, 0.68899_dp, &
        0.04156_dp, -0.19402_dp, -0.14218_dp, -0.01905_dp, 0.00445_dp, &
        -0.62298_dp, 1.9143_dp, 0.60335_dp, -0.677_dp, -0.39229_dp, &
        -0.00555_dp, 0.08061_dp, 0.06478_dp, 0.0071_dp, 0.01042_dp, &
        -0.05598_dp, 0.84358_dp, 0.04921_dp, -0.17924_dp, -0.00885_dp, &
        0.03924_dp, 0.01252_dp, -0.0003101_dp, -0.00808_dp, 0.0086_dp, &
        ! W
        4.86437867_dp, -5.924635076_dp, 0.0_dp, 2.938419498_dp, &
        0.0_dp, 0.0_dp, -0.454995921_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
        -6.271346674_dp, 7.892392914_dp, 0.0_dp, -2.785783153_dp, &
        0.0_dp, 0.0_dp, 0.3367765471_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
        202.7543306_dp, -180.6219132_dp, 0.0_dp, 53.8660226_dp, &
        0.0_dp, 0.0_dp, -5.336463663_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
        156.7952366_dp, -139.6348897_dp, 0.0_dp, 41.68381536_dp, &
        0.0_dp, 0.0_dp, -4.129728117_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
        17.13962832_dp, -12.25892081_dp, 0.0_dp, 3.1854976_dp, &
        0.0_dp, 0.0_dp, -0.2708747537_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
        -9.313329671_dp, 6.773070238_dp, 0.0_dp, -1.38306675_dp, &
        0.0_dp, 0.0_dp, 0.09501813987_dp, 0.0_dp, 0.0_dp, 0.0_dp], &
        [10, 6, 6])
contains
    subroutine cooling_species(name, species, status)
        character(*), intent(in) :: name
        type(cooling_t), intent(out) :: species
        integer, intent(out) :: status
        integer :: i
        status = COOLING_UNKNOWN
        do i = 1, size(names)
            if (names(i) /= name) cycle
            species = cooling_t(names(i), rate_edges(:, i), rate_fit(:, :, i), &
                charge_edges(:, i), charge_fit(:, :, i))
            status = COOLING_OK
        end do
    end subroutine cooling_species

    !> L = l0 (T/eV)^m of an ion with charge 1.
    pure function cooling_power_law(l0, m) result(species)
        real(dp), intent(in) :: l0, m
        type(cooling_t) :: species
        species%name = 'pl'
        species%edge = [1e-3_dp, 1e1_dp, 1e2_dp, 1e3_dp, 1e4_dp, 1e5_dp, 1e6_dp]
        species%charge_edge = species%edge
        species%fit(1, :) = log10(l0)
        species%fit(2, :) = m
    end function cooling_power_law

    !> Rate and its derivatives in T and in ln(n_e tau). The range is chosen by the temperature
    !> pick, so that both sides of an edge are reached. Outside the fits the end value holds.
    elemental subroutine cooling_rate(species, t, pick, ne_tau, rate, drate_dt, drate_dlt)
        type(cooling_t), intent(in) :: species
        real(dp), intent(in) :: t, pick, ne_tau
        real(dp), intent(out) :: rate, drate_dt, drate_dlt
        call evaluate(species%edge, species%fit, t, pick, ne_tau, rate, drate_dt, drate_dlt)
    end subroutine cooling_rate

    !> Cooling rate without the jumps of the fits at the edges, which would leave the balance of
    !> a volume without a solution. Within a twentieth of an edge it turns from one fit to the
    !> other.
    elemental subroutine cooling_rate_smooth(species, t, ne_tau, rate, drate_dt, drate_dlt)
        type(cooling_t), intent(in) :: species
        real(dp), intent(in) :: t, ne_tau
        real(dp), intent(out) :: rate, drate_dt
        real(dp), intent(out), optional :: drate_dlt !! in ln(n_e tau)
        real(dp), parameter :: width = 0.05_dp
        real(dp) :: upper, slope, dwell, other, x, w
        integer :: k
        k = minloc(abs(log(species%edge(2:6)/t)), 1) + 1
        x = (1 + log(t/species%edge(k))/width)/2
        if (x <= 0 .or. x >= 1) then
            call cooling_rate(species, t, t, ne_tau, rate, drate_dt, dwell)
            if (present(drate_dlt)) drate_dlt = dwell
            return
        end if
        call cooling_rate(species, t, species%edge(k)*(1 - width), ne_tau, rate, drate_dt, dwell)
        call cooling_rate(species, t, species%edge(k), ne_tau, upper, slope, other)
        w = x**2*(3 - 2*x)
        drate_dt = (1 - w)*drate_dt + w*slope + 3*x*(1 - x)/(width*t)*(upper - rate)
        rate = (1 - w)*rate + w*upper
        if (present(drate_dlt)) drate_dlt = (1 - w)*dwell + w*other
    end subroutine cooling_rate_smooth

    !> Mean charge and its derivatives in ln(n_e tau) and T, pick as in cooling_rate.
    elemental subroutine cooling_charge(species, t, ne_tau, z, dz_dlt, pick, dz_dt)
        type(cooling_t), intent(in) :: species
        real(dp), intent(in) :: t, ne_tau
        real(dp), intent(out) :: z, dz_dlt
        real(dp), intent(in), optional :: pick
        real(dp), intent(out), optional :: dz_dt
        real(dp) :: range, slope
        range = t
        if (present(pick)) range = pick
        call evaluate(species%charge_edge, species%charge_fit, t, range, ne_tau, z, slope, dz_dlt)
        if (present(dz_dt)) dz_dt = slope
    end subroutine cooling_charge

    pure subroutine evaluate(edge, a, t, pick, ne_tau, y, dy_dt, dy_dlt)
        real(dp), intent(in) :: edge(7), a(10, 6), t, pick, ne_tau
        real(dp), intent(out) :: y, dy_dt, dy_dlt
        real(dp) :: x
        integer :: k
        k = max(1, min(6, count(edge <= pick)))
        x = min(max(t, edge(1)), edge(7))
        call cooling_fit(x, log10(min(ne_tau, COOLING_CORONAL)/COOLING_CORONAL), a(1, k), &
            a(2, k), a(3, k), a(4, k), a(5, k), a(6, k), a(7, k), a(8, k), a(9, k), a(10, k), &
            y, dy_dt, dy_dlt)
        if (x /= t) dy_dt = 0
        if (ne_tau > COOLING_CORONAL) dy_dlt = 0
    end subroutine evaluate
end module milca_edge_cooling_rate
