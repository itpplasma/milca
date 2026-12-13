!> Prescribed partner perturbation in the surface solver (surface_transport
!! with prescribed) on an axisymmetric surface, deuterium and trace W4+:
!!   consistency  the response of W to the deuterium solution of a coupled
!!            full-operator run, applied as a prescribed source with
!!            test-particle rows, equals the W response of the coupled run
!!            (the trace W self-field and back-reaction are the only
!!            difference, of order n_W/n_D);
!!   consistency_fine  the same on 8 speed elements of order 6, x_max = 6
!!            (issue 599);
!!   coupled_fine  the coupled full-operator run of deuterium and trace W4+
!!            converges on 8 speed elements of order 6, x_max = 6, with the
!!            density and temperature drives (issue 599); the inductive
!!            drive of the deuterium stalls there at a residual of 2e-10;
!!   ps_flow  continuity fixes the Pfirsch-Schlueter part of the parallel
!!            flow, u - b <b u>/<b^2>, for any collisionality; for the
!!            deuterium response to f1 and f2 it equals u_par of
!!            dk_surface_ps_point (Homma et al. 2016, Eq. 16 in Boozer form);
!!   charge_states  trace C1+ to C6+ with the coronal fractions of the Shull
!!            and van Steenberg (1982) rates at 100 eV (C4+ to C6+ hold 99.99 %,
!!            C1+ to C3+ are left out) in one prescribed solve:
!!            each state's flux equals its separate solve, so the fluxes of
!!            the charge states sum to the flux of the element.
program test_dk_surface_prescribed
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_dk_surface, only: surface_transport, surface_prescribed_fluxes, SURFACE_OK
    use milca_dk_collop, only: collop_species_t, collop_grid_t, collop_make_grid, &
        collop_vth, COLLOP_OK, COLLOP_TEST_PARTICLE, COLLOP_FULL
    use milca_dk_mono_leaves, only: dk_surface_ps_point
    use milca_edge_atomic_data, only: atomic_data_t
    use milca_edge_atomic_fits, only: shull_van_steenberg
    use milca_edge_charge_state, only: charge_state_balance, CHARGE_OK
    implicit none
    real(dp), parameter :: pi = 4*atan(1.0_dp), elementary = 1.602176634e-19_dp
    real(dp), parameter :: amu = 1.66053906660e-27_dp, m_d = 3.3435837768e-27_dp
    ! Circular surface near r = 0.8 m of R0 = 3 m, B0 = 3 T (b = B/B0).
    real(dp), parameter :: q = 2.77_dp, ig = 0.0104_dp, kappa = 0.13_dp, b0 = 1
    real(dp), parameter :: lnlambda = 15
    integer, parameter :: na = 33, nper = 1, n_leg = 24
    character(64) :: check
    logical :: ok

    call get_command_argument(1, check)
    select case (trim(check))
    case ('consistency'); ok = consistency(5.0_dp, 4, 4)
    case ('consistency_fine'); ok = consistency(6.0_dp, 8, 6)
    case ('coupled_fine'); ok = coupled_fine()
    case ('ps_flow'); ok = ps_flow()
    case ('charge_states'); ok = charge_states()
    case default
        print '(a)', 'unknown check '//trim(check)
        ok = .false.
    end select
    if (.not. ok) error stop 1

contains

    !> Speed grid: nelem elements of the given order on [0, x_max]; the
    !> Pfirsch-Schlueter flow needs 8 elements of order 6 on [0, 6], the lumped
    !> moments of 4 elements of order 4 on [0, 5] are accurate to 2e-3 there.
    subroutine surface(x_max, nelem, order, b, grid)
        real(dp), intent(in) :: x_max
        integer, intent(in) :: nelem, order
        real(dp), intent(out) :: b(na, 1)
        type(collop_grid_t), intent(out) :: grid
        integer :: i, st
        do i = 1, na
            b(i, 1) = 1 - 0.2_dp*cos(2*pi*(i - 1)/na) + 0.01_dp*cos(4*pi*(i - 1)/na)
        end do
        call collop_make_grid(x_max, nelem, order, grid, st)
        if (st /= COLLOP_OK) error stop 'grid'
    end subroutine surface

    logical function consistency(x_max, nelem, order) result(pass)
        real(dp), intent(in) :: x_max
        integer, intent(in) :: nelem, order
        type(collop_species_t) :: sp(2)
        type(collop_grid_t) :: grid
        real(dp) :: b(na, 1), lnl(2, 2), d(2, 2, 3, 3), dt(2, 2, 3, 3), dp_(3, 2), err
        real(dp), allocatable :: sol(:, :, :, :, :), h(:, :, :, :)
        integer :: its, st, jf, nx
        call surface(x_max, nelem, order, b, grid)
        nx = grid%n - 1
        sp(1) = collop_species_t(m_d, 1.0_dp, 3e19_dp, 100*elementary)
        sp(2) = collop_species_t(183.84_dp*amu, 4.0_dp, 1e10_dp, 100*elementary)
        lnl = lnlambda
        allocate (sol(na, n_leg, 2*nx, 2, 3), h(na, 0:n_leg - 1, nx, 2))
        call surface_transport(b, nper, q, ig, kappa, sp, lnl, grid, COLLOP_FULL, n_leg, d, &
            its, st, condense_isotropic=.false., solution=sol, drives=[.true., .true., .false.])
        pass = st == SURFACE_OK
        if (.not. pass) return
        err = 0
        do jf = 1, 2
            h = 0
            h(:, :, :, 1) = sol(:, :, 1:nx, 1, jf)
            call surface_transport(b, nper, q, ig, kappa, sp, lnl, grid, COLLOP_TEST_PARTICLE, &
                n_leg, dt, its, st, condense_isotropic=.false., prescribed=h, d_prescribed=dp_, &
                drives=[.true., .true., .false.])
            pass = st == SURFACE_OK
            if (.not. pass) return
            err = max(err, maxval(abs(dp_(:, 2) - d(2, 1, :, jf)))/maxval(abs(d(2, 1, :, jf))))
        end do
        print '(a,es10.2)', 'prescribed against coupled W response, relative error ', err
        pass = err < 1e-6_dp
    end function consistency

    logical function coupled_fine() result(pass)
        type(collop_species_t) :: sp(2)
        type(collop_grid_t) :: grid
        real(dp) :: b(na, 1), lnl(2, 2), d(2, 2, 3, 3)
        integer :: its, st
        call surface(6.0_dp, 8, 6, b, grid)
        sp(1) = collop_species_t(m_d, 1.0_dp, 3e19_dp, 100*elementary)
        sp(2) = collop_species_t(183.84_dp*amu, 4.0_dp, 1e10_dp, 100*elementary)
        lnl = lnlambda
        call surface_transport(b, nper, q, ig, kappa, sp, lnl, grid, COLLOP_FULL, n_leg, d, &
            its, st, drives=[.true., .true., .false.])
        print '(a,i0,a,i0,a,2es12.4)', 'coupled run on 8 x 6, x_max 6: status ', st, ', iterations ', its, &
            ', W response to the D density and temperature drives ', d(2, 1, 1, 1:2)
        pass = st == SURFACE_OK .and. all(d(:, :, :, 3) == 0) .and. all(d(2, 1, 1, 1:2) /= 0)
    end function coupled_fine

    logical function ps_flow() result(pass)
        type(collop_species_t) :: sp(1), sp2(2)
        type(collop_grid_t) :: grid
        real(dp), parameter :: f1 = 0.3_dp, f2 = -0.7_dp
        real(dp) :: b(na, 1), lnl(1, 1), lnl2(2, 2), d(1, 1, 3, 3), d2(2, 2, 3, 3), &
            u(na, 1, 1, 3), bv(na), up(na), uh(na), mean_b2, scale, g_cov, err, qp, &
            m(3, 2), particle(2), energy(2), flow(2)
        real(dp), allocatable :: h(:, :, :, :)
        integer :: its, st, i, k, nx
        call surface(6.0_dp, 8, 6, b, grid)
        nx = grid%n - 1
        sp(1) = collop_species_t(m_d, 1.0_dp, 3e19_dp, 100*elementary)
        lnl = lnlambda
        call surface_transport(b, nper, q, ig, kappa, sp, lnl, grid, COLLOP_FULL, n_leg, d, &
            its, st, flow_local=u)
        pass = st == SURFACE_OK
        if (.not. pass) return
        bv = b(:, 1)
        scale = q/(1 + ig/q)
        up = 2*scale*(u(:, 1, 1, 1)*f1 + u(:, 1, 1, 2)*f2)
        mean_b2 = na/sum(1/bv**2)
        up = up - bv*sum(up/bv)/sum(1/bv**2)/mean_b2
        ! kappa = iota b0/(G + iota I)
        g_cov = b0/(q*kappa*(1 + ig/q))
        do i = 1, na
            call dk_surface_ps_point(g_cov, q, sp(1)%n, sp(1)%t, sp(1)%z, elementary, b0, &
                bv(i), mean_b2, f1, f2, 1.0_dp, 1.0_dp, uh(i), qp, err)
        end do
        err = maxval(abs(up - uh))/maxval(abs(uh))
        print '(a,es10.2)', 'Pfirsch-Schlueter flow against continuity, relative error ', err
        pass = err < 1e-6_dp
        ! The h1 of the same leaf as prescribed partner of trace W: no source
        ! in the deuterium rows, a finite W flux.
        sp2(1) = sp(1)
        sp2(2) = collop_species_t(183.84_dp*amu, 4.0_dp, 1e10_dp, 100*elementary)
        lnl2 = lnlambda
        allocate (h(na, 0:n_leg - 1, nx, 2))
        h = 0
        do k = 1, nx
            do i = 1, na
                call dk_surface_ps_point(g_cov, q, sp(1)%n, sp(1)%t, sp(1)%z, elementary, b0, &
                    bv(i), mean_b2, f1, f2, grid%x(k + 1), collop_vth(sp(1)), uh(i), qp, &
                    h(i, 1, k, 1))
            end do
        end do
        call surface_transport(b, nper, q, ig, kappa, sp2, lnl2, grid, COLLOP_TEST_PARTICLE, &
            n_leg, d2, its, st, prescribed=h, d_prescribed=m)
        pass = pass .and. st == SURFACE_OK
        if (.not. pass) return
        call surface_prescribed_fluxes(m, q, ig, sp2, particle, energy, flow, st)
        pass = pass .and. st == SURFACE_OK .and. all(m(:, 1) == 0) .and. particle(2) /= 0
    end function ps_flow

    logical function charge_states() result(pass)
        ! n_c small enough that the carbon-carbon collisions, of relative size
        ! Z^2 n_c/n_D, lie below the FGMRES tolerance
        real(dp), parameter :: f1 = 0.3_dp, f2 = -0.7_dp, te = 100.0_dp, n_c = 1e6_dp
        type(atomic_data_t) :: ion(6), rec(6)
        type(collop_species_t) :: sp(4), pair(2)
        type(collop_grid_t) :: grid
        real(dp) :: b(na, 1), bv(na), f(0:6), df(0:6), lnl(4, 4), lnl2(2, 2), d(4, 4, 3, 3), &
            d2(2, 2, 3, 3), m(3, 4), m2(3, 2), particle(4), energy(4), flow(4), p2(2), e2(2), &
            w2(2), single(3), mean_b2, g_cov, u, qp, err, total
        real(dp), allocatable :: h(:, :, :, :), h2(:, :, :, :)
        integer :: k, i, its, st, nx
        do k = 0, 5
            call shull_van_steenberg(ion(k + 1), 'C', k, .true., st)
            call shull_van_steenberg(rec(k + 1), 'C', k, .false., st)
        end do
        call charge_state_balance(ion, rec, te, 3e19_dp, f, df, st)
        pass = st == CHARGE_OK
        if (.not. pass) return
        call surface(5.0_dp, 4, 4, b, grid)
        nx = grid%n - 1
        bv = b(:, 1)
        mean_b2 = na/sum(1/bv**2)
        g_cov = b0/(q*kappa*(1 + ig/q))
        sp(1) = collop_species_t(m_d, 1.0_dp, 3e19_dp, te*elementary)
        do k = 4, 6
            sp(k - 2) = collop_species_t(12.011_dp*amu, real(k, dp), n_c*f(k), te*elementary)
        end do
        lnl = lnlambda
        lnl2 = lnlambda
        allocate (h(na, 0:n_leg - 1, nx, 4), h2(na, 0:n_leg - 1, nx, 2))
        h = 0
        do k = 1, nx
            do i = 1, na
                call dk_surface_ps_point(g_cov, q, sp(1)%n, sp(1)%t, sp(1)%z, elementary, b0, &
                    bv(i), mean_b2, f1, f2, grid%x(k + 1), collop_vth(sp(1)), u, qp, &
                    h(i, 1, k, 1))
            end do
        end do
        call surface_transport(b, nper, q, ig, kappa, sp, lnl, grid, COLLOP_TEST_PARTICLE, &
            n_leg, d, its, st, prescribed=h, d_prescribed=m)
        pass = st == SURFACE_OK
        if (.not. pass) return
        call surface_prescribed_fluxes(m, q, ig, sp, particle, energy, flow, st)
        h2 = h(:, :, :, 1:2)
        err = 0
        do k = 1, 3
            pair = [sp(1), sp(k + 1)]
            call surface_transport(b, nper, q, ig, kappa, pair, lnl2, grid, &
                COLLOP_TEST_PARTICLE, n_leg, d2, its, st, prescribed=h2, d_prescribed=m2)
            pass = st == SURFACE_OK
            if (.not. pass) return
            call surface_prescribed_fluxes(m2, q, ig, pair, p2, e2, w2, st)
            single(k) = p2(2)
            err = max(err, abs(particle(k + 1) - p2(2))/maxval(abs(particle(2:))))
        end do
        total = sum(particle(2:))
        print '(a,6f8.4)', 'coronal carbon fractions C1+..C6+ at 100 eV:', f(1:6)
        pass = pass .and. sum(f(4:6)) > 0.9999_dp
        print '(a,es12.4,a,es10.2)', 'element flux (sum of the charge states) ', total, &
            ', joint against separate solves, relative difference ', err
        ! FGMRES stops at a residual of 1e-10 of the joint right side, in which
        ! C4+ carries 9 %; the forward error adds the conditioning.
        pass = pass .and. err < 1e-6_dp .and. abs(total - sum(single))/abs(total) < 1e-6_dp
    end function charge_states
end program test_dk_surface_prescribed
