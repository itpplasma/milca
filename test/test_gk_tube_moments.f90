!> The flux tube in Laguerre moments of mu B (gk_tube_moment_eigen) against
!! independent results:
!! (a) the Dougherty operator on moments conserves density, momentum and
!!     energy of a random h to rounding at any B (without FLR);
!! (b) slab limit: the leading eigenvalue against the GK0 dispersion root
!!     (milca_gk_slab) and against gk_tube_eigen on mu nodes;
!! (c) Cyclone geometry, k_y rho = 0.3, nu = 0.01: the leading eigenvalue
!!     against the initial-value frequency of the nodal form on mu B_min
!!     nodes. The two forms take d/dz at fixed mu B and at fixed mu; their
!!     difference falls with the third power of the spacing (4.6e-5, 5.9e-6
!!     and 7.3e-7 at 97, 193 and 385 points). Without collisions both
!!     converge in mu too slowly for a short test (docs/gyrokinetics.md).
!! usage: test_gk_tube_moments CBC32_EIK
program test_gk_tube_moments
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_hermite
    use milca_gk_slab, only: gk_slab_t, gk_slab_root
    use milca_gk_eik, only: gk_eik_t, gk_eik_read, gk_eik_derivative
    use milca_gk_flux_tube, only: gk_tube_t, gk_tube_frequency, gk_tube_eigen, hermite_functions
    use milca_gk_dougherty, only: dougherty_v_matrix, dougherty_moment_apply
    use milca_gk_tube_moments, only: gk_tube_moment_eigen
    implicit none
    real(dp), parameter :: pi = 4*atan(1.0_dp), ky = 0.3_dp
    type(gk_slab_t) :: sl
    type(gk_tube_t) :: p
    type(gk_eik_t) :: e
    character(512) :: path
    complex(dp) :: root, w, om(1), om2(1)
    complex(dp), allocatable :: phi(:, :)
    real(dp) :: res(1)
    integer :: nz, k, st, n
    logical :: ok = .true.

    call conservation()

    ! (b) The slab of test_gk_tube_eigen.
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
    call gk_tube_moment_eigen(p, 24, 4, root, om, phi, st, res)
    if (st /= 0) error stop 'slab moments'
    call gk_tube_eigen(p, 24, 8, root, om2, phi, st)
    if (st /= 0) error stop 'slab nodes'
    print '(a, 2es16.8)', 'slab dispersion root   ', root
    print '(a, 2es16.8, a, es9.2)', 'slab moments           ', om(1), '  residual', res(1)
    print '(a, 2es16.8)', 'slab mu nodes          ', om2(1)
    ! The third-order upwind z derivative, as in test_gk_tube_eigen.
    call check('slab moments - root', abs(om(1) - root)/abs(root), 3e-3_dp)
    ! Uniform B: the two forms differ only in the quadrature of J0.
    call check('slab moments - mu nodes', abs(om(1) - om2(1))/abs(om2(1)), 1e-9_dp)

    ! (c) Cyclone, the 96 points of test_gk_tube_eigen.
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
    allocate (phi(n, 1))
    p%nu = 0.01_dp
    call gk_tube_moment_eigen(p, 12, 24, (0.22_dp, 0.13_dp), om, phi, st, res)
    if (st /= 0) error stop 'Cyclone moments, collisional'
    call gk_tube_frequency(p, 12, 24, 0.02_dp, 200.0_dp, w, st)
    if (st /= 0) error stop 'Cyclone initial value'
    print '(a, 2es16.8, a, es9.2)', 'Cyclone moments    ', om(1), '  residual', res(1)
    print '(a, 2es16.8)', 'Cyclone initial value', w
    ! Measured 2.2e-5.
    call check('Cyclone moments - initial value', abs(om(1) - w)/abs(w), 1e-4_dp)
    if (.not. ok) error stop 'FAIL'
    print '(a)', 'All tests passed!'
contains
    !> (a): sum_a wq X(v_a) c(a, l) with int y L_l exp(-y) dy = delta_l0 - delta_l1.
    subroutine conservation()
        integer, parameter :: nv = 16, nl = 10
        real(dp) :: x(nv), wx(nv), v(nv), wq(nv), ef(nv), lv(nv, nv), jl(0:nl), kl(0:nl - 1)
        real(dp) :: re(nv, 0:nl - 1), im(nv, 0:nl - 1), d(3)
        complex(dp) :: hq(nv, 0:nl - 1), c(nv, 0:nl - 1)
        call gauss_hermite(nv, x, wx)
        v = sqrt(2.0_dp)*x
        wq = wx*exp(x**2/2)/sqrt(pi)
        ef = exp(-x**2/2)
        lv = dougherty_v_matrix(x, wx, hermite_functions(x))
        jl = 0; jl(0) = 1; kl = 0
        call random_number(re); call random_number(im)
        hq = cmplx(re - 0.5_dp, im - 0.5_dp, dp)
        call dougherty_moment_apply(0.3_dp, 0.0_dp, v, wq, ef, lv, jl, kl, hq, c)
        d(1) = abs(sum(wq*c(:, 0)))/sum(abs(wq*c(:, 0)))
        d(2) = abs(sum(wq*v*c(:, 0)))/sum(abs(wq*v*c(:, 0)))
        d(3) = abs(sum(wq*((v**2/2 + 1)*c(:, 0) - c(:, 1))))/sum(abs(wq*((v**2/2 + 1)*c(:, 0) - c(:, 1))))
        print '(a, 3es10.2)', 'density, momentum, energy of C on moments', d
        call check('conservation on moments', maxval(d), 1e-13_dp)
    end subroutine conservation

    subroutine check(name, value, tol)
        character(*), intent(in) :: name
        real(dp), intent(in) :: value, tol
        print '(a, a, es10.2, a, es9.2)', name, ': ', value, '  tolerance', tol
        if (.not. value <= tol) ok = .false.
    end subroutine check
end program test_gk_tube_moments
