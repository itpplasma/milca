!> Finite-volume Dougherty operator (dougherty_fv_apply) and the flux tube on
!! finite volumes against independent results:
!! (a) density, momentum and energy of C(h) vanish for a random h to
!!     rounding, at B = 1.3 (no FLR);
!! (b) a bi-Maxwellian perturbation h = (a (v^2 - 1) + c (v_perp^2 - 2)) F_M
!!     keeps a + 2 c and relaxes as a - c = (a0 - c0) exp(-2 nu t), the closed
!!     form of the continuous operator; the error falls as the square of the
!!     cell width;
!! (c) the GK0 slab with nu = 0 (the eigenvalue, 4 to 16 cells in sqrt(mu))
!!     and nu = 0.05 (the initial value, cells in v_par and sqrt(mu) halved
!!     together): the leading frequency on finite volumes converges with the
!!     square of the cell width to the one on Gauss-Hermite and
!!     Gauss-Laguerre nodes.
program test_gk_dougherty_fv
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_dougherty, only: dougherty_fv_apply
    use milca_gk_flux_tube, only: gk_tube_t, gk_tube_eigen, gk_tube_frequency
    implicit none
    real(dp), parameter :: pi = 4*atan(1.0_dp), vmax = 6
    type(gk_tube_t) :: p
    complex(dp) :: om(1), ref, w(3)
    complex(dp), allocatable :: phi(:, :)
    real(dp) :: e(3)
    integer :: k, st, lev, nz
    logical :: ok = .true.

    call conservation(24, 12)
    do lev = 1, 3
        e(lev) = relaxation(12*2**lev, 6*2**lev)
    end do
    print '(a, 3es10.2)', 'relaxation error at 24, 48, 96 cells in v_par', e
    call check('relaxation error at 96 cells', e(3), 1e-4_dp)
    call check_order('relaxation', e, .true.)

    ! (c) The slab of test_gk_tube.
    nz = 16
    p%z = [(2*pi*(k - 1)/nz, k=1, nz)]
    p%gradpar = 0.01_dp
    p%bmag = [(1.0_dp, k=1, nz)]; p%dbdz = 0*p%bmag; p%cv = 0*p%bmag; p%gb = 0*p%bmag
    p%kperp2 = 0.1_dp + 0*p%bmag
    p%omega_n = -0.1_dp; p%omega_t = -0.5_dp; p%tau_ie = 1
    p%periodic = .true.
    allocate (phi(nz, 1))
    call gk_tube_eigen(p, 32, 8, (0.008_dp, 0.018_dp), om, phi, st)
    if (st /= 0) error stop 'slab nodes'
    ref = om(1)
    p%finite_volume = .true.; p%v_max = vmax
    do lev = 1, 3
        call gk_tube_eigen(p, 32, 2*2**lev, ref, om, phi, st)
        if (st /= 0) error stop 'slab finite volumes'
        w(lev) = om(1)
        e(lev) = abs(w(lev) - ref)/abs(ref)
    end do
    print '(a, 2es16.8)', 'slab nodes          ', ref
    print '(a, 2es16.8)', 'slab finite volumes ', w(3)
    print '(a, 3es10.2)', 'slab, nu = 0: error at 4, 8, 16 cells in sqrt(mu)', e
    call check_order('slab, nu = 0', e, .false.)
    p%nu = 0.05_dp
    p%finite_volume = .false.
    nz = 8
    p%z = [(2*pi*(k - 1)/nz, k=1, nz)]
    p%bmag = [(1.0_dp, k=1, nz)]; p%dbdz = 0*p%bmag; p%cv = 0*p%bmag; p%gb = 0*p%bmag
    p%kperp2 = 0.1_dp + 0*p%bmag
    call gk_tube_frequency(p, 32, 8, 0.1_dp, 600.0_dp, ref, st)
    if (st /= 0) error stop 'slab nodes, collisional'
    p%finite_volume = .true.
    do lev = 1, 3
        call gk_tube_frequency(p, 16*2**lev, 4*2**lev, 0.06_dp, 600.0_dp, w(lev), st)
        if (st /= 0) error stop 'slab finite volumes, collisional'
        e(lev) = abs(w(lev) - ref)/abs(ref)
    end do
    print '(a, 2es16.8)', 'slab nodes, nu = 0.05          ', ref
    print '(a, 2es16.8)', 'slab finite volumes, nu = 0.05 ', w(3)
    print '(a, 3es10.2)', 'slab, nu = 0.05: error at 32, 64, 128 cells in v_par', e
    call check_order('slab, nu = 0.05', e, .false.)
    if (.not. ok) error stop 'FAIL'
    print '(a)', 'All tests passed!'
contains
    !> Cells of the finite-volume grid at B: v, vp, widths, F_M and volumes.
    subroutine grid(nv, nw, b, v, vp, dv, dw, fm, w)
        integer, intent(in) :: nv, nw
        real(dp), intent(in) :: b
        real(dp), intent(out) :: v(nv), vp(nw), dv, dw, fm(nv, nw), w(nv, nw)
        integer :: i, j
        dv = 2*vmax/nv
        dw = vmax/nw
        v = [(-vmax + (i - 0.5_dp)*dv, i=1, nv)]
        vp = [((j - 0.5_dp)*dw, j=1, nw)]
        do j = 1, nw
            fm(:, j) = exp(-v**2/2 - vp(j)**2/2)/(2*pi)**1.5_dp
            w(:, j) = 2*pi*vp(j)*dw*dv
        end do
        if (b < 0) error stop 'grid'
    end subroutine grid

    subroutine conservation(nv, nw)
        integer, intent(in) :: nv, nw
        real(dp) :: v(nv), vp(nw), dv, dw, fm(nv, nw), w(nv, nw), re(nv, nw), im(nv, nw), d(3)
        real(dp) :: en(nv, nw), one(nv, nw), zero(nv, nw)
        complex(dp) :: h(nv, nw), c(nv, nw)
        integer :: j
        call grid(nv, nw, 1.3_dp, v, vp, dv, dw, fm, w)
        call random_number(re); call random_number(im)
        h = cmplx(re - 0.5_dp, im - 0.5_dp, dp)*fm
        one = 1; zero = 0
        call dougherty_fv_apply(0.3_dp, 0.0_dp, v, vp, dv, dw, fm, w, one, zero, h, c)
        do j = 1, nw
            en(:, j) = v**2 + vp(j)**2
        end do
        d(1) = abs(sum(w*c))/sum(abs(w*c))
        d(2) = abs(sum(w*spread(v, 2, nw)*c))/sum(abs(w*spread(v, 2, nw)*c))
        d(3) = abs(sum(w*en*c))/sum(abs(w*en*c))
        print '(a, 3es10.2)', 'density, momentum, energy of C on finite volumes', d
        call check('conservation on finite volumes', maxval(d), 1e-13_dp)
    end subroutine conservation

    !> |(a - c)(t)/(a - c)(0) - exp(-2 nu t)| at nu t = 0.5, RK4; checks
    !> that a + 2 c (the energy) stays.
    real(dp) function relaxation(nv, nw) result(err)
        integer, intent(in) :: nv, nw
        real(dp), parameter :: nu = 1, t_end = 0.5_dp
        real(dp) :: v(nv), vp(nw), dv, dw, fm(nv, nw), w(nv, nw), one(nv, nw), zero(nv, nw)
        real(dp) :: epar(nv, nw), eperp(nv, nw), d0, s0, dt
        complex(dp) :: h(nv, nw), k1(nv, nw), k2(nv, nw), k3(nv, nw), k4(nv, nw)
        integer :: j, n, nstep
        call grid(nv, nw, 1.0_dp, v, vp, dv, dw, fm, w)
        one = 1; zero = 0
        do j = 1, nw
            epar(:, j) = v**2 - 1
            eperp(:, j) = vp(j)**2 - 2
        end do
        h = (0.3_dp*epar - 0.2_dp*eperp)*fm
        d0 = anisotropy(w, epar, eperp, h); s0 = sum(w*(epar + eperp)*real(h))
        nstep = nint(t_end/(0.2_dp*dv**2))
        dt = t_end/nstep
        do n = 1, nstep
            call dougherty_fv_apply(nu, 0.0_dp, v, vp, dv, dw, fm, w, one, zero, h, k1)
            call dougherty_fv_apply(nu, 0.0_dp, v, vp, dv, dw, fm, w, one, zero, h + dt/2*k1, k2)
            call dougherty_fv_apply(nu, 0.0_dp, v, vp, dv, dw, fm, w, one, zero, h + dt/2*k2, k3)
            call dougherty_fv_apply(nu, 0.0_dp, v, vp, dv, dw, fm, w, one, zero, h + dt*k3, k4)
            h = h + dt/6*(k1 + 2*k2 + 2*k3 + k4)
        end do
        err = abs(anisotropy(w, epar, eperp, h)/d0 - exp(-2*nu*t_end))
        if (abs(sum(w*(epar + eperp)*real(h)) - s0) > 1e-12_dp*abs(s0)) then
            print '(a)', 'FAIL: energy of the relaxing bi-Maxwellian'
            ok = .false.
        end if
    end function relaxation

    !> a - c from <(v^2 - 1) h> = 2 a and <(v_perp^2 - 2) h> = 4 c.
    real(dp) function anisotropy(w, epar, eperp, h)
        real(dp), intent(in) :: w(:, :), epar(:, :), eperp(:, :)
        complex(dp), intent(in) :: h(:, :)
        anisotropy = sum(w*epar*real(h))/2 - sum(w*eperp*real(h))/4
    end function anisotropy

    !> Observed orders log2(e1/e2), log2(e2/e3) at least 1.8, the finer one
    !> at most 2.2 unless at_least.
    subroutine check_order(name, err, at_least)
        character(*), intent(in) :: name
        real(dp), intent(in) :: err(3)
        logical, intent(in) :: at_least
        real(dp) :: q(2)
        q = log(err(:2)/err(2:))/log(2.0_dp)
        print '(a, a, 2f7.3)', name, ': observed orders', q
        if (.not. all(q >= 1.8_dp)) ok = .false.
        if (.not. at_least .and. .not. q(2) <= 2.2_dp) ok = .false.
    end subroutine check_order

    subroutine check(name, value, tol)
        character(*), intent(in) :: name
        real(dp), intent(in) :: value, tol
        print '(a, a, es10.2, a, es9.2)', name, ': ', value, '  tolerance', tol
        if (.not. value <= tol) ok = .false.
    end subroutine check
end program test_gk_dougherty_fv
