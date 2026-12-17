!> Finite-orbit-width resonant power of Maxwellian fast ions in a
!! shear-Alfven mode (docs/alfven.md, stage A2 at omega_A). Orbits are the
!! guiding-centre orbits of the White-Chance equations at fixed (H, mu,
!! P_zeta) on an axisymmetric Boozer field, labelled by where they cross the
!! minimum of B, (s0, theta0), with lambda0 = mu B0/E, speed v and the sign
!! sigma of v_par there. The orbit harmonics are those of the exact
!!   delta H = Z e sum_a f_a(s) (1 - v_par B (iota m_a + N)/((G + iota I) omega))
!!             e^{i(m_a theta + N zeta)},
!! H_l = (1/tau) int_0^tau delta H e^{-i (l omega_theta + N omega_zeta) t} dt,
!! the resonance R_l = l omega_theta + N omega_zeta - omega, and the power
!! to the species per ds0
!!   dP/ds0 = -pi^3 omega sum_{sigma, l} int dlambda0/B0 sum_roots v^3 tau |H_l|^2
!!            (sgn(P_zeta') dF/ds0 (N/(Z e) - omega dP_zeta/dE) - |P_zeta'| omega F/T)/|dR/dv|,
!! F = F_M(E; n(s0), T(s0)) a function of the invariants through s0(E, mu,
!! P_zeta), P_zeta' = dP_zeta/ds0 at fixed (E, mu) and dP_zeta/dE =
!! sigma G/(Z e B0 |v_par|) at fixed (s0, mu). Without the dP_zeta/dE term
!! (local) it is the thin-orbit power of milca_orbit_spectrum for
!! P_zeta' -> -iota psi'. Trapped orbits are counted once (sigma = +1).
module milca_fow_drive
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_legendre_ab
    use fortnum_ode_vode, only: vode_state_t, vode_init, vode_integrate_to
    use fortnum_status, only: fortnum_status_t, status_ok
    use milca_boozer_file, only: boozer_file_t
    use milca_boozer_orbit, only: orbit_state, orbit_flux_p, ORBIT_OK
    use milca_orbit_spectrum_leaves, only: orbit_spectrum_fow_rates
    implicit none
    private
    public :: fow_mode_t, fow_orbit_t, fow_species_t, fow_orbit, fow_power_surface
    integer, parameter, public :: FOW_OK = 0, FOW_BAD_INPUT = 1, FOW_LOST = 2
    integer, parameter, public :: FOW_CO = 1, FOW_CTR = 2, FOW_TRAPPED = 3

    real(dp), parameter :: pi = 4*atan(1.0_dp), twopi = 2*pi
    complex(dp), parameter :: iu = (0.0_dp, 1.0_dp)

    !> Electrostatic mode phi = Re sum_a f_a(s) e^{i(m_a theta + N zeta) - i omega t}
    !> [V] on [s_lo, s_hi] (zero outside) in the right-handed chart of the field.
    type, abstract :: fow_mode_t
        integer, allocatable :: m(:)
        integer :: n_tor = 0
        real(dp) :: omega = 0, s_lo = 0, s_hi = 1
    contains
        procedure(mode_eval_i), deferred :: eval
    end type

    abstract interface
        subroutine mode_eval_i(self, s, f)
            import :: fow_mode_t, dp
            class(fow_mode_t), intent(in) :: self
            real(dp), intent(in) :: s
            complex(dp), intent(out) :: f(:)
        end subroutine mode_eval_i
    end interface

    !> One orbit: period [s], poloidal (bounce or signed transit) and mean
    !> toroidal frequency [rad/s], class FOW_CO, FOW_CTR or FOW_TRAPPED.
    type :: fow_orbit_t
        real(dp) :: tau = 0, omega_theta = 0, omega_zeta = 0
        integer :: orbit_class = 0
    end type

    !> Mass [kg], charge Z e [C] and the radial profile (density [m^-3],
    !> temperature [J] and their s derivatives) of a Maxwellian species.
    type, abstract :: fow_species_t
        real(dp) :: mass = 0, charge = 0
    contains
        procedure(profile_i), deferred :: profile
    end type

    abstract interface
        subroutine profile_i(self, s, n, n_s, t, t_s)
            import :: fow_species_t, dp
            class(fow_species_t), intent(in) :: self
            real(dp), intent(in) :: s
            real(dp), intent(out) :: n, n_s, t, t_s
        end subroutine profile_i
    end interface

    type :: orbit_context_t
        type(boozer_file_t), pointer :: bf => null()
        class(fow_mode_t), pointer :: mode => null()
        real(dp) :: mass = 0, charge = 0, mu = 0, rho_g0 = 0, s0 = 0, theta0 = 0, d0 = 1
        real(dp) :: omega_theta = 0, omega_zeta = 0
        integer, allocatable :: l(:)
        logical :: harmonics = .false.
    end type

contains

    !> The orbit through (s0, theta0) with kinetic energy [J], magnetic moment
    !> mu [J/T] and the sign sigma of v_par there; h(k) = H_l(k) [J] for the
    !> harmonics l(:) (none for size(l) = 0). status FOW_LOST when the orbit
    !> leaves the field file or does not close within its time limit.
    subroutine fow_orbit(bf, mode, mass, charge, energy, mu, s0, theta0, sigma, l, orbit, h, &
            status)
        type(boozer_file_t), target, intent(in) :: bf
        class(fow_mode_t), target, intent(in) :: mode
        real(dp), intent(in) :: mass, charge, energy, mu, s0, theta0, sigma
        integer, intent(in) :: l(:)
        type(fow_orbit_t), intent(out) :: orbit
        complex(dp), intent(out) :: h(:)
        integer, intent(out) :: status
        type(orbit_context_t) :: c
        type(vode_state_t) :: ode
        type(fortnum_status_t) :: ost
        real(dp), allocatable :: y(:), atol(:)
        real(dp) :: b, b_s, g, i, g_s, i_s, iota, psi_prime, b_t, v_par0, t_max, t_root, &
            s_dot, theta_dot, zeta_dot, v_par, fscale
        complex(dp) :: f(size(mode%m))
        integer :: st, k, which
        logical :: found
        status = FOW_BAD_INPUT
        h = 0
        if (mass <= 0 .or. charge == 0 .or. energy <= 0 .or. mode%omega == 0) return
        call orbit_state(bf, s0, theta0, b, b_s, g, i, g_s, i_s, iota, psi_prime, st, b_t=b_t)
        if (st /= ORBIT_OK .or. energy - mu*b < 0) return
        v_par0 = sigma*sqrt(2*(energy - mu*b)/mass)
        c%bf => bf
        c%mode => mode
        c%mass = mass
        c%charge = charge
        c%mu = mu
        c%s0 = s0
        c%theta0 = theta0
        c%rho_g0 = mass*v_par0/(charge*b)*g
        call orbit_spectrum_fow_rates(c%rho_g0/g, mass, charge, mu, b, b_s, b_t, g, i, g_s, &
            i_s, iota, psi_prime, s_dot, theta_dot, zeta_dot, v_par)
        status = FOW_LOST
        if (theta_dot == 0) return
        c%d0 = sign(1.0_dp, theta_dot)
        ! Far beyond any transit or bounce time of the field's major radius.
        t_max = 1e3_dp*twopi*abs(g/b)/sqrt(2*energy/mass)
        ! Pass 1: one period, passing (theta advances by 2 pi) or trapped
        ! (theta returns to theta0 in the starting direction).
        call vode_init(ode, 3, 0.0_dp, [s0, theta0, 0.0_dp])
        ode%hmax = abs(twopi/theta_dot)/16
        call vode_integrate_to(orbit_rhs, ode, t_max, 1e-11_dp, [1e-13_dp, 1e-11_dp, &
            1e-11_dp], y, ost, event=passing_end, event_dir=nint(c%d0), t_root=t_root, &
            root_found=found, event_index=which, event2=trapped_end, event_dir2=1, ctx=c)
        if (.not. status_ok(ost) .or. .not. found) return
        if (abs(y(1) - s0) > 1e-6_dp) return
        orbit%tau = t_root
        if (which == 1) then
            orbit%orbit_class = merge(FOW_CO, FOW_CTR, sigma > 0)
            orbit%omega_theta = c%d0*twopi/t_root
        else
            orbit%orbit_class = FOW_TRAPPED
            orbit%omega_theta = twopi/t_root
        end if
        orbit%omega_zeta = y(3)/t_root
        status = FOW_OK
        if (size(l) == 0) return
        ! Pass 2: the harmonics over one period at the known frequencies.
        c%omega_theta = orbit%omega_theta
        c%omega_zeta = orbit%omega_zeta
        c%l = l
        c%harmonics = .true.
        call mode%eval(s0, f)
        fscale = abs(charge)*max(maxval(abs(f)), tiny(1.0_dp))*orbit%tau
        allocate (atol(3 + 2*size(l)))
        atol(1:3) = [1e-13_dp, 1e-11_dp, 1e-11_dp]
        atol(4:) = 1e-12_dp*fscale
        call vode_init(ode, size(atol), 0.0_dp, [s0, theta0, 0.0_dp, (0.0_dp, k=1, 2*size(l))])
        ode%hmax = orbit%tau/(16*(maxval(abs(mode%m)) + maxval(abs(l)) + 4) + &
            16*abs(mode%n_tor*orbit%omega_zeta*orbit%tau/twopi))
        call vode_integrate_to(orbit_rhs, ode, orbit%tau, 1e-10_dp, atol, y, ost, ctx=c)
        status = FOW_LOST
        if (.not. status_ok(ost)) return
        do k = 1, size(l)
            h(k) = cmplx(y(2 + 2*k), y(3 + 2*k), dp)/orbit%tau
        end do
        status = FOW_OK
    end subroutine fow_orbit

    subroutine orbit_rhs(t, y, dydt, ctx)
        real(dp), intent(in) :: t, y(:)
        real(dp), intent(out) :: dydt(:)
        class(*), intent(in), optional :: ctx
        real(dp) :: b, b_s, g, i, g_s, i_s, iota, psi_prime, b_t, rho, s_dot, theta_dot, &
            zeta_dot, v_par
        complex(dp) :: amp, phase
        complex(dp), allocatable :: f(:)
        integer :: st, a, k
        dydt = 0
        select type (ctx)
        type is (orbit_context_t)
            call orbit_state(ctx%bf, y(1), y(2), b, b_s, g, i, g_s, i_s, iota, psi_prime, st, &
                b_t=b_t)
            if (st /= ORBIT_OK) return
            rho = (ctx%rho_g0 + orbit_flux_p(ctx%bf, ctx%s0, y(1)))/g
            call orbit_spectrum_fow_rates(rho, ctx%mass, ctx%charge, ctx%mu, b, b_s, b_t, g, &
                i, g_s, i_s, iota, psi_prime, s_dot, theta_dot, zeta_dot, v_par)
            dydt(1:3) = [s_dot, theta_dot, zeta_dot]
            if (.not. ctx%harmonics) return
            amp = 0
            if (y(1) >= ctx%mode%s_lo .and. y(1) <= ctx%mode%s_hi) then
                allocate (f(size(ctx%mode%m)))
                call ctx%mode%eval(y(1), f)
                do a = 1, size(ctx%mode%m)
                    amp = amp + f(a)*(1 - v_par*b*(iota*ctx%mode%m(a) + ctx%mode%n_tor) &
                        /((g + iota*i)*ctx%mode%omega))*exp(iu*ctx%mode%m(a)*y(2))
                end do
                amp = ctx%charge*amp*exp(iu*ctx%mode%n_tor*y(3))
            end if
            do k = 1, size(ctx%l)
                phase = exp(-iu*(ctx%l(k)*ctx%omega_theta + ctx%mode%n_tor*ctx%omega_zeta)*t)
                dydt(2 + 2*k) = real(amp*phase, dp)
                dydt(3 + 2*k) = aimag(amp*phase)
            end do
        end select
    end subroutine orbit_rhs

    !> theta0 + 2 pi d0 reached: one transit.
    real(dp) function passing_end(t, y, ctx) result(gv)
        real(dp), intent(in) :: t, y(:)
        class(*), intent(in), optional :: ctx
        associate (unused => t)
        end associate
        gv = 1
        select type (ctx)
        type is (orbit_context_t)
            gv = y(2) - ctx%theta0 - twopi*ctx%d0
        end select
    end function passing_end

    !> theta0 crossed again in the starting direction: one bounce. The offset
    !> keeps the start itself off the root.
    real(dp) function trapped_end(t, y, ctx) result(gv)
        real(dp), intent(in) :: t, y(:)
        class(*), intent(in), optional :: ctx
        associate (unused => t)
        end associate
        gv = 1
        select type (ctx)
        type is (orbit_context_t)
            gv = (y(2) - ctx%theta0)*ctx%d0 + 1e-12_dp
        end select
    end function trapped_end

    !> dP/ds0 [W] per orbit class (co, ctr, trapped) of the mode on species sp
    !> at s0: lambda0 on n_lambda Gauss-Legendre points of (0, 1), the
    !> resonances of the harmonics l(:) bracketed on n_u speeds up to u_max v_th
    !> and refined to a relative 1e-10 in v.
    subroutine fow_power_surface(bf, mode, sp, s0, n_lambda, l, n_u, u_max, dpds, status, local)
        type(boozer_file_t), target, intent(in) :: bf
        class(fow_mode_t), target, intent(in) :: mode
        class(fow_species_t), intent(in) :: sp
        real(dp), intent(in) :: s0, u_max
        integer, intent(in) :: n_lambda, l(:), n_u
        real(dp), intent(out) :: dpds(3)
        integer, intent(out) :: status
        logical, intent(in), optional :: local
        real(dp) :: xl(n_lambda), wl(n_lambda), theta0, b0, dens, dens_s, temp, temp_s, vth, &
            sigma, lam, v(n_u), r_a, r_b, vr, dr_dv, e_kin, mu, f0, df_ds, p_s, bb, bs, g, ii, &
            gs, is, io, pp, scan_b, best, pz_e, g0
        type(fow_orbit_t) :: orb(n_u), o
        logical :: ok(n_u)
        complex(dp) :: hh(1)
        integer :: il, is_, j, k, st, cls
        status = FOW_BAD_INPUT
        dpds = 0
        ! theta0: the minimum of B on s0 (1024-point scan).
        best = huge(1.0_dp)
        theta0 = 0
        do j = 0, 1023
            call orbit_state(bf, s0, twopi*j/1024, scan_b, bs, g, ii, gs, is, io, pp, st)
            if (st /= ORBIT_OK) return
            if (scan_b < best) then
                best = scan_b
                theta0 = twopi*j/1024
            end if
        end do
        b0 = best
        call orbit_state(bf, s0, theta0, scan_b, bs, g0, ii, gs, is, io, pp, st)
        call sp%profile(s0, dens, dens_s, temp, temp_s)
        if (dens <= 0 .or. temp <= 0) return
        vth = sqrt(2*temp/sp%mass)
        v = [(u_max*vth*j/n_u, j=1, n_u)]
        call gauss_legendre_ab(n_lambda, 0.0_dp, 1.0_dp, xl, wl)
        status = FOW_OK
        do is_ = 1, 2
            sigma = merge(1.0_dp, -1.0_dp, is_ == 1)
            do il = 1, n_lambda
                lam = xl(il)
                do j = 1, n_u
                    call orbit_at(v(j), orb(j), ok(j))
                    ! A trapped orbit is counted on its sigma = +1 crossing only.
                    if (ok(j) .and. sigma < 0) ok(j) = orb(j)%orbit_class /= FOW_TRAPPED
                end do
                do j = 1, n_u - 1
                    if (.not. (ok(j) .and. ok(j + 1))) cycle
                    if (orb(j)%orbit_class /= orb(j + 1)%orbit_class) cycle
                    cls = orb(j)%orbit_class
                    do k = 1, size(l)
                        r_a = resonance(orb(j), l(k))
                        r_b = resonance(orb(j + 1), l(k))
                        if (r_a*r_b > 0) cycle
                        call refine(v(j), v(j + 1), r_a, r_b, l(k), vr, o, st)
                        if (st /= FOW_OK) cycle
                        if (o%orbit_class /= cls) cycle
                        call slope(vr, l(k), dr_dv, st)
                        if (st /= FOW_OK .or. dr_dv == 0) cycle
                        e_kin = sp%mass*vr*vr/2
                        mu = lam*e_kin/b0
                        call fow_orbit(bf, mode, sp%mass, sp%charge, e_kin, mu, s0, theta0, &
                            sigma, [l(k)], o, hh, st)
                        if (st /= FOW_OK) cycle
                        f0 = dens*(sp%mass/(twopi*temp))**1.5_dp*exp(-e_kin/temp)
                        df_ds = f0*(dens_s/dens + (e_kin/temp - 1.5_dp)*temp_s/temp)
                        p_s = p_zeta_slope(e_kin, mu, sigma)
                        ! dP_zeta/dE at fixed (s0, mu): F depends on E also through s0.
                        pz_e = 0
                        if (.not. present(local)) then
                            pz_e = sigma*g0/(sp%charge*b0*sqrt(2*(e_kin - mu*b0)/sp%mass))
                        else if (.not. local) then
                            pz_e = sigma*g0/(sp%charge*b0*sqrt(2*(e_kin - mu*b0)/sp%mass))
                        end if
                        dpds(cls) = dpds(cls) - pi**3*mode%omega*wl(il)/b0*vr**3*o%tau &
                            *abs(hh(1))**2*(sign(1.0_dp, p_s)*df_ds*(mode%n_tor/sp%charge &
                            - mode%omega*pz_e) - abs(p_s)*mode%omega*f0/temp)/abs(dr_dv)
                    end do
                end do
            end do
        end do
    contains
        subroutine orbit_at(vv, oo, good)
            real(dp), intent(in) :: vv
            type(fow_orbit_t), intent(out) :: oo
            logical, intent(out) :: good
            complex(dp) :: none(0)
            integer :: st_
            call fow_orbit(bf, mode, sp%mass, sp%charge, sp%mass*vv*vv/2, &
                lam*sp%mass*vv*vv/(2*b0), s0, theta0, sigma, [integer ::], oo, none, st_)
            good = st_ == FOW_OK
        end subroutine orbit_at

        real(dp) function resonance(oo, ll)
            type(fow_orbit_t), intent(in) :: oo
            integer, intent(in) :: ll
            resonance = ll*oo%omega_theta + mode%n_tor*oo%omega_zeta - mode%omega
        end function resonance

        !> Illinois regula falsi on R_l(v) inside [va, vb].
        subroutine refine(va_in, vb_in, ra_in, rb_in, ll, vr_, oo, st_)
            real(dp), intent(in) :: va_in, vb_in, ra_in, rb_in
            integer, intent(in) :: ll
            real(dp), intent(out) :: vr_
            type(fow_orbit_t), intent(out) :: oo
            integer, intent(out) :: st_
            real(dp) :: va, vb, ra, rb, rr
            integer :: it, side
            logical :: good
            va = va_in; vb = vb_in; ra = ra_in; rb = rb_in
            side = 0
            st_ = FOW_LOST
            do it = 1, 100
                vr_ = (va*rb - vb*ra)/(rb - ra)
                call orbit_at(vr_, oo, good)
                if (.not. good) return
                rr = resonance(oo, ll)
                if (abs(vb - va) <= 1e-10_dp*vr_ .or. rr == 0) exit
                if (rr*rb > 0) then
                    vb = vr_; rb = rr
                    if (side == -1) ra = ra/2
                    side = -1
                else
                    va = vr_; ra = rr
                    if (side == 1) rb = rb/2
                    side = 1
                end if
            end do
            st_ = FOW_OK
        end subroutine refine

        subroutine slope(vv, ll, d, st_)
            real(dp), intent(in) :: vv
            integer, intent(in) :: ll
            real(dp), intent(out) :: d
            integer, intent(out) :: st_
            type(fow_orbit_t) :: op, om
            logical :: gp, gm
            real(dp) :: dv
            dv = 1e-5_dp*vv
            call orbit_at(vv + dv, op, gp)
            call orbit_at(vv - dv, om, gm)
            st_ = FOW_LOST
            d = 0
            if (.not. (gp .and. gm)) return
            if (op%orbit_class /= om%orbit_class) return
            d = (resonance(op, ll) - resonance(om, ll))/(2*dv)
            st_ = FOW_OK
        end subroutine slope

        !> dP_zeta/ds0 [T m^2] at fixed (E, mu) and theta0, P_zeta = rho G - psi_p.
        real(dp) function p_zeta_slope(ee, mm, sg) result(ps)
            real(dp), intent(in) :: ee, mm, sg
            real(dp), parameter :: hs = 1e-5_dp
            real(dp) :: pz(2), s
            integer :: q, st_
            do q = 1, 2
                s = s0 + merge(-hs, hs, q == 1)
                call orbit_state(bf, s, theta0, bb, bs, g, ii, gs, is, io, pp, st_)
                pz(q) = sg*sqrt(2*max(ee - mm*bb, 0.0_dp)/sp%mass)*sp%mass/(sp%charge*bb)*g
            end do
            ps = (pz(2) - pz(1) - orbit_flux_p(bf, s0 - hs, s0 + hs))/(2*hs)
        end function p_zeta_slope
    end subroutine fow_power_surface

end module milca_fow_drive
