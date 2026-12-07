!> Prescribed partner perturbation in the surface solver (surface_transport
!! with prescribed) on an axisymmetric surface, deuterium and trace W4+:
!!   consistency  the response of W to the deuterium solution of a coupled
!!            full-operator run, applied as a prescribed source with
!!            test-particle rows, equals the W response of the coupled run
!!            (the trace W self-field and back-reaction are the only
!!            difference, of order n_W/n_D);
!!   ps_flow  continuity fixes the Pfirsch-Schlueter part of the parallel
!!            flow, u - b <b u>/<b^2>, for any collisionality; for the
!!            deuterium response to f1 and f2 it equals u_par of
!!            dk_surface_ps_point (Homma et al. 2016, Eq. 16 in Boozer form).
program test_dk_surface_prescribed
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_dk_surface, only: surface_transport, surface_prescribed_fluxes, SURFACE_OK
    use milca_dk_collop, only: collop_species_t, collop_grid_t, collop_make_grid, &
        collop_vth, COLLOP_OK, COLLOP_TEST_PARTICLE, COLLOP_FULL
    use milca_dk_mono_leaves, only: dk_surface_ps_point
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
    case ('consistency'); ok = consistency()
    case ('ps_flow'); ok = ps_flow()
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

    logical function consistency() result(pass)
        type(collop_species_t) :: sp(2)
        type(collop_grid_t) :: grid
        real(dp) :: b(na, 1), lnl(2, 2), d(2, 2, 3, 3), dt(2, 2, 3, 3), dp_(3, 2), err
        real(dp), allocatable :: sol(:, :, :, :, :), h(:, :, :, :)
        integer :: its, st, jf, nx
        call surface(5.0_dp, 4, 4, b, grid)
        nx = grid%n - 1
        sp(1) = collop_species_t(m_d, 1.0_dp, 3e19_dp, 100*elementary)
        sp(2) = collop_species_t(183.84_dp*amu, 4.0_dp, 1e10_dp, 100*elementary)
        lnl = lnlambda
        allocate (sol(na, n_leg, 2*nx, 2, 3), h(na, 0:n_leg - 1, nx, 2))
        call surface_transport(b, nper, q, ig, kappa, sp, lnl, grid, COLLOP_FULL, n_leg, d, &
            its, st, condense_isotropic=.false., solution=sol)
        pass = st == SURFACE_OK
        if (.not. pass) return
        err = 0
        do jf = 1, 2
            h = 0
            h(:, :, :, 1) = sol(:, :, 1:nx, 1, jf)
            call surface_transport(b, nper, q, ig, kappa, sp, lnl, grid, COLLOP_TEST_PARTICLE, &
                n_leg, dt, its, st, condense_isotropic=.false., prescribed=h, d_prescribed=dp_)
            pass = st == SURFACE_OK
            if (.not. pass) return
            err = max(err, maxval(abs(dp_(:, 2) - d(2, 1, :, jf)))/maxval(abs(d(2, 1, :, jf))))
        end do
        print '(a,es10.2)', 'prescribed against coupled W response, relative error ', err
        pass = err < 1e-6_dp
    end function consistency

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
end program test_dk_surface_prescribed
