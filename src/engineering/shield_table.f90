! Written by benchmarks/engineering/shield_fit.py; do not edit.
module milca_shield_table
    !! Fits to OpenMC (docs/shield.md). Blankets lead_lithium, ceramic, flibe; shields steel_water, carbide_water,
    !! titanium_hydride; thicknesses b, s in cm; every value per neutron at the wall.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    !> Largest value, length [cm], exponent of the closed blanket and of the first flight, error
    real(dp), parameter :: breeding_fit(7, 3) = reshape([ &
        1.4774_dp, 32.379_dp, 1.1591_dp, 0.56981_dp, 42.836_dp, 0.95861_dp, 0.038247_dp, &
        1.4405_dp, 21.953_dp, 1.252_dp, 0.75335_dp, 28.121_dp, 1.4699_dp, 0.029734_dp, &
        1.0985_dp, 13.251_dp, 1.0333_dp, 0.58468_dp, 17.52_dp, 1.1633_dp, 0.02669_dp], [7, 3])
    !> a + d exp(-b/length), error
    real(dp), parameter :: multiplication_fit(4, 3) = reshape([ &
        1.1382_dp, 0.29233_dp, 30.539_dp, 0.041218_dp, &
        1.3028_dp, 0.15762_dp, 19.187_dp, 0.031077_dp, &
        1.1218_dp, 0.24704_dp, 12.654_dp, 0.018839_dp], [4, 3])
    !> 1, b, s, b^2, s^2, b s in the logarithm, error. Heat of the front of the coil [MeV/cm], of the coil
    !! [MeV], fast flux over that at the wall; shields; blankets
    real(dp), parameter :: decay_fit(7, 3, 3, 3) = reshape([ &
        1.3149_dp, -0.044486_dp, -0.13473_dp, 5.0582e-05_dp, 0.00013019_dp, -0.00036286_dp, 0.16968_dp, &
        3.5428_dp, -0.050123_dp, -0.13789_dp, 6.0719e-05_dp, 0.00015487_dp, -0.00040052_dp, 0.15729_dp, &
        2.2137_dp, -0.052074_dp, -0.15772_dp, 3.2609e-05_dp, 0.00049798_dp, -0.00078573_dp, 0.41987_dp, &
        0.93729_dp, -0.038179_dp, -0.18469_dp, 5.0916e-05_dp, 0.00030328_dp, -0.00094515_dp, 0.18181_dp, &
        3.6346_dp, -0.046407_dp, -0.1956_dp, 6.624e-05_dp, 0.00040989_dp, -0.00090698_dp, 0.18237_dp, &
        2.4632_dp, -0.047844_dp, -0.1928_dp, 3.8084e-05_dp, 0.00040582_dp, -0.0009979_dp, 0.35768_dp, &
        0.86274_dp, -0.046969_dp, -0.1423_dp, 2.7137e-05_dp, 0.00019099_dp, -8.0391e-05_dp, 0.20329_dp, &
        2.986_dp, -0.055778_dp, -0.14335_dp, 5.3113e-05_dp, 0.00016269_dp, -5.2858e-05_dp, 0.19009_dp, &
        1.3765_dp, -0.090246_dp, -0.14951_dp, 0.00010216_dp, 0.0002991_dp, -0.00043172_dp, 0.39815_dp, &
        0.85253_dp, -0.057821_dp, -0.1113_dp, -4.4675e-05_dp, -1.1081e-05_dp, -0.00013786_dp, 0.1046_dp, &
        3.2391_dp, -0.063579_dp, -0.11688_dp, -3.7684e-05_dp, -1.38e-06_dp, -0.00011332_dp, 0.09985_dp, &
        1.7819_dp, -0.065329_dp, -0.12263_dp, -4.6003e-05_dp, 3.254e-05_dp, -9.1092e-05_dp, 0.093976_dp, &
        0.56387_dp, -0.060871_dp, -0.1538_dp, -4.766e-05_dp, -9.9571e-05_dp, -0.00014893_dp, 0.028184_dp, &
        3.2295_dp, -0.065843_dp, -0.16067_dp, -4.0545e-05_dp, -6.9376e-05_dp, -0.00013172_dp, 0.024817_dp, &
        2.2415_dp, -0.06644_dp, -0.16702_dp, -4.0012e-05_dp, -9.8092e-06_dp, -0.00011605_dp, 0.04614_dp, &
        0.84121_dp, -0.060182_dp, -0.12224_dp, -2.4555e-05_dp, 2.4293e-05_dp, -6.6284e-05_dp, 0.055446_dp, &
        3.1002_dp, -0.066135_dp, -0.12841_dp, -1.5758e-05_dp, 3.3701e-05_dp, -4.4759e-05_dp, 0.076223_dp, &
        1.2678_dp, -0.068685_dp, -0.13968_dp, -3.9635e-05_dp, 2.7695e-05_dp, -0.00011331_dp, 0.090396_dp, &
        0.67769_dp, -0.081633_dp, -0.10034_dp, 4.6095e-05_dp, -7.6029e-05_dp, -0.00021269_dp, 0.18485_dp, &
        3.1949_dp, -0.088704_dp, -0.1097_dp, 5.1217e-05_dp, -4.5116e-05_dp, -0.00015363_dp, 0.16983_dp, &
        1.7249_dp, -0.082979_dp, -0.11789_dp, -5.1722e-05_dp, -9.7912e-06_dp, -0.00010538_dp, 0.060873_dp, &
        0.37597_dp, -0.079192_dp, -0.14306_dp, -4.9917e-05_dp, -0.00021193_dp, -0.00014935_dp, 0.063631_dp, &
        3.0832_dp, -0.083879_dp, -0.1519_dp, -4.439e-05_dp, -0.00016075_dp, -0.00013488_dp, 0.072254_dp, &
        2.1859_dp, -0.084571_dp, -0.16263_dp, -4.1181e-05_dp, -4.8027e-05_dp, -0.00012044_dp, 0.067724_dp, &
        0.83796_dp, -0.089638_dp, -0.11603_dp, 0.00012011_dp, -4.1933e-05_dp, -5.236e-05_dp, 0.35197_dp, &
        3.1649_dp, -0.095824_dp, -0.12403_dp, 0.00012665_dp, -1.8642e-05_dp, -2.7729e-05_dp, 0.1252_dp, &
        1.2918_dp, -0.086267_dp, -0.13823_dp, -4.2224e-05_dp, 1.5487e-05_dp, -0.00013374_dp, 0.11783_dp], [7, 3, 3, 3])
end module milca_shield_table
