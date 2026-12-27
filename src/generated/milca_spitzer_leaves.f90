! GENERATED FILE - DO NOT EDIT. Source: gen/gen_spitzer.f90
! FortSym cd4f7bb47e69a794da926ac9f03930efa9e49581
! Conductivity of Spitzer [S/m], temperature [eV]
! FortSym revision: cd4f7bb47e69a794da926ac9f03930efa9e49581
module milca_spitzer_leaves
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

end module milca_spitzer_leaves
