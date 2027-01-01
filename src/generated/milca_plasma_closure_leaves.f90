! GENERATED FILE - DO NOT EDIT. Source: gen/gen_plasma_closures.f90
! FortSym cd4f7bb47e69a794da926ac9f03930efa9e49581
! Closures of energy balances, temperatures in eV
! FortSym revision: cd4f7bb47e69a794da926ac9f03930efa9e49581
module milca_plasma_closure_leaves
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains

pure elemental subroutine spitzer_conductivity(t, z, lnl, sigma)
    real(dp), intent(in) :: t, z, lnl
    real(dp), intent(out) :: sigma

    sigma = sqrt(t)**3*19012/(lnl*z*(0.74_dp/(z + 0.76_dp) + 0.58_dp))

end subroutine spitzer_conductivity


pure elemental subroutine spitzer_conductivity_jvp(t, z, lnl, dt, dz, dlnl, dsigma)
    real(dp), intent(in) :: t, z, lnl, dt, dz, dlnl
    real(dp), intent(out) :: dsigma
    real(dp) :: inv_z_p_c, c_inv_z_p_c_p_c, c_inv_z_p_c_p_c_lnl, dsigma_recip

    inv_z_p_c = 1.0_dp/(z + 0.76_dp)
    c_inv_z_p_c_p_c = inv_z_p_c*0.74_dp + 0.58_dp
    c_inv_z_p_c_p_c_lnl = c_inv_z_p_c_p_c*lnl
    dsigma_recip = 1.0_dp/(c_inv_z_p_c_p_c_lnl*z)
    dsigma = dsigma_recip*sqrt(t)*(dt*28518 - dsigma_recip*t*(c_inv_z_p_c_p_c_lnl*dz + z* &
        (c_inv_z_p_c_p_c*dlnl - dz*lnl*inv_z_p_c**2*0.74_dp))*19012)

end subroutine spitzer_conductivity_jvp


pure elemental subroutine spitzer_conductivity_vjp(t, z, lnl, bsigma, gt, gz, glnl)
    real(dp), intent(in) :: t, z, lnl, bsigma
    real(dp), intent(out) :: gt, gz, glnl
    real(dp) :: inv_z, inv_z_p_c, inv_c_inv_z_p_c_p_c, sqrt_t, sqrt_t_inv_lnl, prod, sqrt_t_prod

    inv_z = 1.0_dp/z
    inv_z_p_c = 1.0_dp/(z + 0.76_dp)
    inv_c_inv_z_p_c_p_c = 1.0_dp/(inv_z_p_c*0.74_dp + 0.58_dp)
    sqrt_t = sqrt(t)
    sqrt_t_inv_lnl = sqrt_t/lnl
    prod = inv_z*inv_c_inv_z_p_c_p_c*sqrt_t_inv_lnl*bsigma
    sqrt_t_prod = sqrt_t*prod
    gt = prod*28518
    gz = -sqrt_t*sqrt_t_prod*(inv_z*19012 - inv_c_inv_z_p_c_p_c*inv_z_p_c**2*14068.88_dp)
    glnl = -sqrt_t_inv_lnl*sqrt_t_prod*19012

end subroutine spitzer_conductivity_vjp


pure elemental subroutine bremsstrahlung_rate(t, z, rate)
    real(dp), intent(in) :: t, z
    real(dp), intent(out) :: rate
    real(dp) :: c_t, c

    c_t = t*1.9569511835591833e-6_dp
    c = 5.35e-37_dp
    rate = c*sqrt(t*0.001_dp)*(t*(t*2.152646301915102e-6_dp + t**2*3.829657934833689e-12_dp - &
        sqrt(c_t)**5*1.25_dp + 1)*4.1487365091454686e-6_dp + z*(c_t**1.34_dp*1.78_dp + 1))

end subroutine bremsstrahlung_rate


pure elemental subroutine bremsstrahlung_rate_jvp(t, z, dt, dz, drate)
    real(dp), intent(in) :: t, z, dt, dz
    real(dp), intent(out) :: drate
    real(dp) :: c_t, sqrt_c_t, sqrt_c_t_sq, sqrt_c_t_cube, drate_total, c_c_t_pow_c_p_one, c, &
        sqrt_c_t_2, c_2

    c_t = t*1.9569511835591833e-6_dp
    sqrt_c_t = sqrt(c_t)
    sqrt_c_t_sq = sqrt_c_t**2
    sqrt_c_t_cube = sqrt_c_t*sqrt_c_t_sq
    drate_total = t*2.152646301915102e-6_dp - sqrt_c_t_sq*sqrt_c_t_cube*1.25_dp + t**2* &
        3.829657934833689e-12_dp + 1
    c_c_t_pow_c_p_one = c_t**1.34_dp*1.78_dp + 1
    c = 2.675e-40_dp
    sqrt_c_t_2 = sqrt(t*0.001_dp)
    c_2 = 5.35e-37_dp
    drate = c*dt*(drate_total*t*4.1487365091454686e-6_dp + c_c_t_pow_c_p_one*z)/sqrt_c_t_2 + &
        sqrt_c_t_2*c_2*(c_c_t_pow_c_p_one*dz + dt*(drate_total + t*(t*7.659315869667378e-12_dp - &
        sqrt_c_t_cube*6.115472448622448e-6_dp + 2.152646301915102e-6_dp) + z*c_t**0.34_dp* &
        1.1250943396226416_dp)*4.1487365091454686e-6_dp)

end subroutine bremsstrahlung_rate_jvp


pure elemental subroutine bremsstrahlung_rate_vjp(t, z, brate, gt, gz)
    real(dp), intent(in) :: t, z, brate
    real(dp), intent(out) :: gt, gz
    real(dp) :: c_t, sqrt_c_t, sqrt_c_t_sq, sqrt_c_t_cube, gt_total, c_c_t_pow_c_p_one, c, &
        sqrt_c_t_2, c_2, neg_c, c_3, c_4, c_5, c_6

    c_t = t*1.9569511835591833e-6_dp
    sqrt_c_t = sqrt(c_t)
    sqrt_c_t_sq = sqrt_c_t**2
    sqrt_c_t_cube = sqrt_c_t*sqrt_c_t_sq
    gt_total = t*2.152646301915102e-6_dp - sqrt_c_t_sq*sqrt_c_t_cube*1.25_dp + t**2* &
        3.829657934833689e-12_dp + 1
    c_c_t_pow_c_p_one = c_t**1.34_dp*1.78_dp + 1
    c = 2.675e-40_dp
    sqrt_c_t_2 = sqrt(t*0.001_dp)
    c_2 = 1.276082e-36_dp
    neg_c = 6.936168851227581e-42_dp
    c_3 = 8.68719605937674e-48_dp
    c_4 = 4.777957832657207e-48_dp
    c_5 = 2.219574032392826e-42_dp
    c_6 = 5.35e-37_dp
    gt = brate*(c*(gt_total*t*4.1487365091454686e-6_dp + c_c_t_pow_c_p_one*z)/sqrt_c_t_2 + &
        sqrt_c_t_2*(c_4*t + c_5*gt_total + (c_2*z*c_t**0.34_dp - t*(neg_c*sqrt_c_t_cube - c_3*t))* &
        1.9569511835591833e-6_dp))
    gz = c_6*c_c_t_pow_c_p_one*sqrt_c_t_2*brate

end subroutine bremsstrahlung_rate_vjp


pure elemental subroutine two_power_rate(t, peak, tpeak, low, high, rate)
    real(dp), intent(in) :: t, peak, tpeak, low, high
    real(dp), intent(out) :: rate
    real(dp) :: t_inv_tpeak, high_p_low

    t_inv_tpeak = t/tpeak
    high_p_low = high + low
    rate = high_p_low*peak*t_inv_tpeak**low/(high + low*t_inv_tpeak**high_p_low)

end subroutine two_power_rate


pure elemental subroutine two_power_rate_jvp(t, peak, tpeak, low, high, dt, dpeak, dtpeak, dlow, &
        dhigh, drate)
    real(dp), intent(in) :: t, peak, tpeak, low, high, dt, dpeak, dtpeak, dlow, dhigh
    real(dp), intent(out) :: drate
    real(dp) :: t_inv_tpeak, high_p_low, drate_power, drate_recip, dhigh_p_dlow, log_t_inv_tpeak, &
        drate_prod

    t_inv_tpeak = t/tpeak
    high_p_low = high + low
    drate_power = t_inv_tpeak**high_p_low
    drate_recip = 1.0_dp/(high + drate_power*low)
    dhigh_p_dlow = dhigh + dlow
    log_t_inv_tpeak = log(t_inv_tpeak)
    drate_prod = (dt - t_inv_tpeak*dtpeak)/t
    drate = drate_recip*t_inv_tpeak**low*(high_p_low*(dpeak + peak*(log_t_inv_tpeak*dlow - &
        drate_recip*(dhigh + drate_power*(dlow + low*(high_p_low*drate_prod + dhigh_p_dlow*log_t_inv_tpeak)) &
        ) + drate_prod*low)) + dhigh_p_dlow*peak)

end subroutine two_power_rate_jvp


pure elemental subroutine two_power_rate_vjp(t, peak, tpeak, low, high, brate, gt, gpeak, gtpeak, &
        glow, ghigh)
    real(dp), intent(in) :: t, peak, tpeak, low, high, brate
    real(dp), intent(out) :: gt, gpeak, gtpeak, glow, ghigh
    real(dp) :: inv_tpeak, inv_tpeak_t, one_m_low, high_p_low, power, power_low, &
        inv_power_low_p_high, prod, inv_tpeak_t_pow_low, prod_brate, prod_2, log_inv_tpeak_t, one_m_prod, &
        prod_3

    inv_tpeak = 1.0_dp/tpeak
    inv_tpeak_t = inv_tpeak*t
    one_m_low = 1 - low
    high_p_low = high + low
    power = inv_tpeak_t**high_p_low
    power_low = power*low
    inv_power_low_p_high = 1.0_dp/(power_low + high)
    prod = high_p_low*inv_power_low_p_high
    inv_tpeak_t_pow_low = inv_tpeak_t**low
    prod_brate = prod*brate
    prod_2 = inv_tpeak*prod_brate*low*peak*(inv_tpeak_t**(-one_m_low) - prod*inv_tpeak_t_pow_low* &
        inv_tpeak_t**(high - one_m_low))
    log_inv_tpeak_t = log(inv_tpeak_t)
    one_m_prod = 1 - log_inv_tpeak_t*power_low*prod
    prod_3 = inv_power_low_p_high*inv_tpeak_t_pow_low*brate*peak
    gt = prod_2
    gpeak = prod_brate*inv_tpeak_t_pow_low
    gtpeak = -prod_2*inv_tpeak_t
    glow = prod_3*(one_m_prod + log_inv_tpeak_t*high_p_low - power*prod)
    ghigh = -prod_3*(prod - one_m_prod)

end subroutine two_power_rate_vjp

end module milca_plasma_closure_leaves
