!> Eigenvalues of the GK1 flux tube (gk_tube_eigen) against two independent
!! results on the same discretisation and one analytic root:
!! (a) slab limit: the leading eigenvalue against the GK0 dispersion root
!!     (milca_gk_slab) and against the initial-value frequency;
!! (b) Cyclone geometry, k_y rho = 0.3: the leading eigenvalue and its phi
!!     against the initial-value frequency and its final phi, and the next
!!     eigenvalue below it, found from two shifts.
!! usage: test_gk_tube_eigen CBC32_EIK
program test_gk_tube_eigen
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_slab, only: gk_slab_t, gk_slab_root
    use milca_gk_eik, only: gk_eik_t, gk_eik_read, gk_eik_derivative
    use milca_gk_flux_tube, only: gk_tube_t, gk_tube_frequency, gk_tube_eigen
    implicit none
    real(dp), parameter :: pi = 4*atan(1.0_dp), ky = 0.3_dp
    type(gk_slab_t) :: sl
    type(gk_tube_t) :: p
    type(gk_eik_t) :: e
    character(512) :: path
    complex(dp) :: root, w, om(2), om2(2)
    complex(dp), allocatable :: phi(:, :), phi2(:, :), phi_iv(:)
    real(dp) :: res(2), dev
    integer :: nz, k, st, n
    logical :: ok = .true.

    ! (a) The slab of test_gk_tube, coarser in z and v.
    sl = gk_slab_t(k_par=0.01_dp, b=0.1_dp, omega_star=0.1_dp, eta=5.0_dp, tau=1.0_dp)
    root = (0.008_dp, 0.018_dp)
    call gk_slab_root(sl, root, st)
    if (st /= 0) error stop 'root'
    nz = 16
    p%z = [(2*pi*(k - 1)/nz, k=1, nz)]
    p%gradpar = sl%k_par
    p%bmag = [(1.0_dp, k=1, nz)]; p%dbdz = 0*p%bmag; p%cv = 0*p%bmag; p%gb = 0*p%bmag
    p%kperp2 = sl%b + 0*p%bmag
    p%omega_n = -sl%omega_star; p%omega_t = -sl%omega_star*sl%eta; p%tau_ie = 1/sl%tau
    p%periodic = .true.
    allocate (phi(nz, 1))
    call gk_tube_eigen(p, 32, 8, root, om(:1), phi, st, res(:1))
    if (st /= 0) error stop 'slab eigen'
    call gk_tube_frequency(p, 32, 8, 0.1_dp, 1600.0_dp, w, st)
    if (st /= 0) error stop 'slab initial value'
    print '(a, 2es16.8)', 'slab dispersion root   ', root
    print '(a, 2es16.8, a, es9.2)', 'slab eigenvalue        ', om(1), '  residual', res(1)
    print '(a, 2es16.8)', 'slab initial value     ', w
    ! The third-order upwind z derivative: 2.3e-3 here, 2.7e-4 at nz = 32.
    call check('slab eigenvalue - root', abs(om(1) - root)/abs(root), 3e-3_dp)
    ! The initial value moves by 5e-6 from t = 800 to 1600 and is then 1.6e-9 off.
    call check('slab eigenvalue - initial value', abs(om(1) - w)/abs(w), 1e-7_dp)

    ! (b) Cyclone, the 96 points of test_gk_tube_linked (B).
    call get_command_argument(1, path)
    call gk_eik_read(trim(path), e, st)
    if (st /= 0) error stop 'eik'
    n = 96
    p = gk_tube_t()
    p%dbdz = gk_eik_derivative(e%theta, e%bmag)
    p%dbdz = p%dbdz(1:n); p%z = e%theta(1:n); p%bmag = e%bmag(1:n)
    p%kperp2 = ky**2*e%gds2(1:n)/e%bmag(1:n)**2
    p%cv = ky*e%cvdrift(1:n)/2; p%gb = ky*e%gbdrift(1:n)/2
    p%gradpar = e%gradpar(1); p%omega_n = -ky*0.8_dp; p%omega_t = -ky*2.49_dp; p%tau_ie = 1
    deallocate (phi)
    allocate (phi(n, 2), phi2(n, 2), phi_iv(n))
    call gk_tube_eigen(p, 12, 6, (0.2_dp, 0.3_dp), om, phi, st, res)
    if (st /= 0) error stop 'Cyclone eigen'
    call gk_tube_frequency(p, 12, 6, 0.02_dp, 200.0_dp, w, st, phi_iv)
    if (st /= 0) error stop 'Cyclone initial value'
    phi_iv = phi_iv/phi_iv(maxloc(abs(phi_iv), 1))
    print '(a, 2es16.8, a, es9.2)', 'Cyclone eigenvalue 1   ', om(1), '  residual', res(1)
    print '(a, 2es16.8, a, es9.2)', 'Cyclone eigenvalue 2   ', om(2), '  residual', res(2)
    print '(a, 2es16.8)', 'Cyclone initial value  ', w
    ! Measured 1.6e-11 and 3.8e-12: the subdominant mode has decayed by exp(-21).
    call check('Cyclone eigenvalue - initial value', abs(om(1) - w)/abs(w), 1e-9_dp)
    call check('Cyclone phi - initial value', maxval(abs(phi(:, 1) - phi_iv)), 1e-9_dp)
    ! The second mode again, as the nearest one to a shift below the first.
    call gk_tube_eigen(p, 12, 6, om(2) + (0.0_dp, -0.01_dp), om2, phi2, st)
    if (st /= 0) error stop 'Cyclone eigen, second shift'
    print '(a, 2es16.8)', 'Cyclone eigenvalue 2, own shift', om2(1)
    call check('Cyclone second eigenvalue from two shifts', abs(om2(1) - om(2))/abs(om(2)), 1e-9_dp)
    if (.not. ok) error stop 'FAIL'
    print '(a)', 'All tests passed!'
contains
    subroutine check(name, value, tol)
        character(*), intent(in) :: name
        real(dp), intent(in) :: value, tol
        print '(a, a, es10.2, a, es9.2)', name, ': ', value, '  tolerance', tol
        if (.not. value <= tol) ok = .false.
    end subroutine check
end program test_gk_tube_eigen
