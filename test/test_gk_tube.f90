!> GK1 flux tube in its slab limit: with uniform B, no drifts and a periodic
!! tube the initial-value frequency equals the root of the GK0 slab
!! dispersion relation (milca_gk_slab) for the same k_par, b and gradients.
!! The drive of (1) has the opposite sign of GK0's omega_star.
program test_gk_tube
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_slab, only: gk_slab_t, gk_slab_root
    use milca_gk_flux_tube, only: gk_tube_t, gk_tube_frequency
    implicit none
    real(dp), parameter :: pi = 4*atan(1.0_dp)
    type(gk_slab_t) :: s
    type(gk_tube_t) :: p
    complex(dp) :: root, w
    real(dp) :: dev
    integer :: nz, k, st
    s = gk_slab_t(k_par=0.01_dp, b=0.1_dp, omega_star=0.1_dp, eta=5.0_dp, tau=1.0_dp)
    root = (0.008_dp, 0.018_dp)
    call gk_slab_root(s, root, st)
    if (st /= 0) error stop 'root'
    nz = 32
    p%z = [(2*pi*(k - 1)/nz, k=1, nz)]
    p%gradpar = s%k_par
    p%bmag = [(1.0_dp, k=1, nz)]; p%dbdz = 0*p%bmag; p%cv = 0*p%bmag; p%gb = 0*p%bmag
    p%kperp2 = s%b + 0*p%bmag
    p%omega_n = -s%omega_star; p%omega_t = -s%omega_star*s%eta; p%tau_ie = 1/s%tau
    p%periodic = .true.
    call gk_tube_frequency(p, 48, 8, 0.2_dp, 800.0_dp, w, st)
    if (st /= 0) error stop 'tube'
    dev = abs(w - root)/abs(root)
    print '(a, 2es16.8)', 'dispersion root ', root
    print '(a, 2es16.8)', 'flux tube       ', w
    print '(a, es10.2)', 'relative deviation', dev
    if (dev > 1e-3_dp) error stop 'FAIL: flux tube off the slab root'
    print '(a)', 'All tests passed!'
end program test_gk_tube
