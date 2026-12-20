!> The E x B term of GK2 alone conserves both quadratic invariants of the
!! flux tube, W_g = <sum |G|^2 F_M>/2 and W_phi = <conj(phi) D phi>/2:
!! sum_k conj(G_k) {G, chi}_k and sum_k conj(chi_k) {G, chi}_k vanish for the
!! dealiased pseudo-spectral bracket at every (v, mu, z). On a random state
!! of the Cyclone segment their rates are checked against roundoff, and RK4
!! steps with the E x B term alone change W_g at the order of the integrator.
!! usage: test_gk_tube_exb CBC32_EIK
program test_gk_tube_exb
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_eik, only: gk_eik_t, gk_eik_read
    use milca_gk_tube_nonlinear, only: gk_nl_geometry_t, gk_nl_t, gk_nl_init, gk_nl_segment, gk_nl_rhs, &
        gk_nl_step, gk_nl_energy, gk_nl_dt
    implicit none
    integer, parameter :: nz = 32
    type(gk_eik_t) :: e
    type(gk_nl_geometry_t) :: g
    type(gk_nl_t) :: s
    character(512) :: path
    complex(dp), allocatable :: q0(:, :, :, :, :), dq(:, :, :, :, :)
    real(dp), allocatable :: re(:, :, :, :, :), im(:, :, :, :, :)
    real(dp) :: rg, rphi, sg, sphi, wg0, wphi0, wg, wphi, dt, t_end, dw(2)
    complex(dp) :: dn
    integer :: st, i, j, k, b, n, r, nsd
    integer, allocatable :: seed(:)
    call get_command_argument(1, path)
    call gk_eik_read(trim(path), e, st)
    if (st /= 0) error stop 'eik'
    call gk_nl_segment(e, nz + 1, nz, g)
    s%nx = 16; s%ny = 16; s%nv = 4; s%nmu = 3; s%y0 = 10
    s%fprim = 0.8_dp; s%tprim = 2.49_dp; s%linear = .false.; s%dt_max = 1
    call gk_nl_init(s, g, st)
    if (st /= 0) error stop 'init'
    call random_seed(size=nsd)
    seed = [(17 + 3*i, i=1, nsd)]
    call random_seed(put=seed)
    allocate (re, im, mold=real(s%q, dp))
    call random_number(re); call random_number(im)
    s%q = cmplx(re - 0.5_dp, im - 0.5_dp, dp)
    s%q(:, :, :, 1, 1) = 0
    do i = 1, s%nkx
        if (s%ikx(i) < 0) s%q(:, :, :, i, 1) = conjg(s%q(:, :, :, s%conj_kx(i), 1))
    end do
    allocate (dq, mold=s%q)
    call gk_nl_rhs(s, s%q, dq)
    rg = 0; rphi = 0; sg = 0; sphi = 0
    do j = 1, s%nky
        do i = 1, s%nkx
            do k = 1, nz
                rg = rg + merge(1, 2, j == 1)*s%wz(k)*sum(s%w(:, :, k)/s%sf(:, :, k) &
                    *real(conjg(s%q(:, :, k, i, j))*dq(:, :, k, i, j), dp))
                sg = sg + merge(1, 2, j == 1)*s%wz(k)*sum(s%w(:, :, k)/s%sf(:, :, k) &
                    *abs(s%q(:, :, k, i, j))*abs(dq(:, :, k, i, j)))
                dn = 0
                do b = 1, s%nmu
                    dn = dn + s%j0(b, k, i, j)*sum(s%w(:, b, k)*dq(:, b, k, i, j))
                end do
                rphi = rphi + merge(1, 2, j == 1)*s%wz(k)*real(conjg(s%phi(k, i, j))*dn, dp)
                sphi = sphi + merge(1, 2, j == 1)*s%wz(k)*abs(s%phi(k, i, j))*abs(dn)
            end do
        end do
    end do
    print '(a, es10.2, a, es10.2)', 'dW_g/dt relative', abs(rg)/sg, '   dW_phi/dt relative', abs(rphi)/sphi
    if (abs(rg)/sg > 1e-12_dp .or. abs(rphi)/sphi > 1e-12_dp) error stop 'FAIL: E x B rate of W off zero'
    ! RK4 with the E x B term alone over t_end at steps dt and dt/2.
    q0 = s%q
    call gk_nl_energy(s, q0, wg0, wphi0)
    dt = 0.5_dp*gk_nl_dt(s)
    t_end = 40*dt
    do r = 1, 2
        s%q = q0
        n = nint(t_end/dt)
        do k = 1, n
            call gk_nl_step(s, dt)
        end do
        call gk_nl_energy(s, s%q, wg, wphi)
        dw(r) = abs(wg - wg0)/wg0
        print '(a, es10.3, a, es10.3, a, es10.3)', 'dt', dt, '  |dW_g|/W_g', dw(r), &
            '  |dW_phi|/W_phi', abs(wphi - wphi0)/wphi0
        dt = dt/2
    end do
    print '(a, f6.2)', 'observed order', log(dw(1)/dw(2))/log(2.0_dp)
    if (dw(1) > 1e-5_dp .or. dw(1)/dw(2) < 12) error stop 'FAIL: RK4 energy defect of the E x B term'
    print '(a)', 'All tests passed!'
end program test_gk_tube_exb
