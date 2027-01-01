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
!! P_zeta' -> -iota psi'. Trapped orbits are counted once, by the direction of
!! their crossing in theta.
!! Finite Larmor radius rho_L = sqrt(2 m mu/B)/|Z e| replaces delta H by its
!! gyro-average: FOW_FLR_J0 multiplies harmonic a by J0(k_perp,a rho_L) with
!! k_perp,a the part of m_a grad theta + N grad zeta normal to b, FOW_FLR_RING
!! averages delta H over n_gyro points of the ring about the guiding centre,
!! so that the radial structure of f_a enters as well. Both reduce to the same
!! J0 for f_a independent of s.
module milca_fow_drive
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_legendre_ab
    use fortnum_ode_vode, only: vode_state_t, vode_init, vode_integrate_to
    use fortnum_status, only: fortnum_status_t, status_ok
    use milca_boozer_file, only: boozer_file_t, boozer_surface_t, boozer_frame_t, &
        boozer_surface, boozer_frame, BOOZER_OK
    use milca_boozer_orbit, only: orbit_state, orbit_flux_p, ORBIT_OK
    use milca_orbit_spectrum_leaves, only: orbit_spectrum_fow_rates, orbit_spectrum_gyro_ring
    implicit none
    private
    public :: fow_mode_t, fow_orbit_t, fow_species_t, fow_orbit, fow_power_surface, &
        fow_power_points
    integer, parameter, public :: FOW_OK = 0, FOW_BAD_INPUT = 1, FOW_LOST = 2
    integer, parameter, public :: FOW_CO = 1, FOW_CTR = 2, FOW_TRAPPED = 3
    integer, parameter, public :: FOW_FLR_NONE = 0, FOW_FLR_J0 = 1, FOW_FLR_RING = 2
    integer, parameter, public :: FOW_LABEL_CROSSING = 0, FOW_LABEL_ORBIT = 1, &
        FOW_LABEL_POSITION = 2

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
    !> toroidal frequency [rad/s], time average of s, class FOW_CO, FOW_CTR or
    !> FOW_TRAPPED.
    type :: fow_orbit_t
        real(dp) :: tau = 0, omega_theta = 0, omega_zeta = 0, s_mean = 0
        integer :: orbit_class = 0
        !> Sign of dtheta/dt at the start.
        real(dp) :: theta_sign = 0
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
        integer :: flr = FOW_FLR_NONE, n_gyro = 16
        logical :: harmonics = .false.
        ! F0 at the guiding-centre position (FOW_LABEL_POSITION).
        class(fow_species_t), pointer :: sp => null()
        real(dp) :: energy = 0
    end type

contains

    !> The orbit through (s0, theta0) with kinetic energy [J], magnetic moment
    !> mu [J/T] and the sign sigma of v_par there; h(k) = H_l(k) [J] for the
    !> harmonics l(:) (none for size(l) = 0), gyro-averaged by flr (default
    !> FOW_FLR_NONE) on n_gyro ring points (default 16). status FOW_LOST when
    !> the orbit leaves the field file or does not close within its time limit.
    !> With sp and src, src(k) = S_l(k) [s^2 m^-6] is the harmonic of the
    !> source of the Maxwellian F0(s, E) of sp at the guiding-centre position.
    subroutine fow_orbit(bf, mode, mass, charge, energy, mu, s0, theta0, sigma, l, orbit, h, &
            status, flr, n_gyro, sp, src)
        type(boozer_file_t), target, intent(in) :: bf
        class(fow_mode_t), target, intent(in) :: mode
        real(dp), intent(in) :: mass, charge, energy, mu, s0, theta0, sigma
        integer, intent(in) :: l(:)
        type(fow_orbit_t), intent(out) :: orbit
        complex(dp), intent(out) :: h(:)
        integer, intent(out) :: status
        integer, intent(in), optional :: flr, n_gyro
        class(fow_species_t), target, intent(in), optional :: sp
        complex(dp), intent(out), optional :: src(:)
        type(orbit_context_t) :: c
        real(dp) :: dn, dn_s, tt, tt_s, sscale
        integer :: nl
        type(vode_state_t) :: ode
        type(fortnum_status_t) :: ost
        real(dp), allocatable :: y(:), atol(:)
        real(dp) :: b, b_s, g, i, g_s, i_s, iota, psi_prime, b_t, v_par0, t_max, t_root, &
            s_dot, theta_dot, zeta_dot, v_par, fscale
        complex(dp) :: f(size(mode%m))
        ! More than the turns of any orbit with one well per transit.
        integer, parameter :: max_turns = 15
        real(dp) :: h_max, y_turn(4), t_turn
        integer :: st, k, which, turn
        logical :: found
        status = FOW_BAD_INPUT
        h = 0
        if (mass <= 0 .or. charge == 0 .or. energy <= 0 .or. mode%omega == 0) return
        if (present(flr)) c%flr = flr
        if (present(n_gyro)) c%n_gyro = n_gyro
        if (c%flr < FOW_FLR_NONE .or. c%flr > FOW_FLR_RING .or. c%n_gyro < 1) return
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
        orbit%theta_sign = c%d0
        ! Far beyond any transit or bounce time of the field's major radius.
        t_max = 1e3_dp*twopi*abs(g/b)/sqrt(2*energy/mass)
        ! Pass 1: one period, passing (theta advances by 2 pi) or trapped (from a
        ! turn into the starting direction to the next one at the same point).
        ! The return to theta0 is no measure: next to a turning point the orbit
        ! crosses theta0 twice within a step, which hides both crossings.
        h_max = min(abs(twopi/theta_dot), twopi*abs(g/(iota*b))/sqrt(2*energy/mass))/8
        y = [s0, theta0, 0.0_dp, 0.0_dp]
        t_root = 0
        do turn = 1, max_turns
            call vode_init(ode, 4, t_root, y)
            ode%hmax = h_max
            call vode_integrate_to(orbit_rhs, ode, t_max, 1e-11_dp, [1e-13_dp, 1e-11_dp, &
                1e-11_dp, 1e-13_dp*abs(twopi/theta_dot)], y, ost, event=passing_end, &
                event_dir=nint(c%d0), t_root=t_root, root_found=found, event_index=which, &
                event2=turning, event_dir2=merge(1, -1, mod(turn, 2) == 1), ctx=c)
            if (.not. status_ok(ost) .or. .not. found) return
            if (which == 1) exit
            if (turn == 1) then
                y_turn = y
                t_turn = t_root
            else if (mod(turn, 2) == 1) then
                if (all(abs(y(1:2) - y_turn(1:2)) < 1e-6_dp)) exit
            end if
        end do
        if (turn > max_turns) return
        if (which == 1) then
            if (abs(y(1) - s0) > 1e-6_dp) return
        else
            y(3:4) = y(3:4) - y_turn(3:4)
            t_root = t_root - t_turn
        end if
        orbit%tau = t_root
        if (which == 1) then
            ! By the direction of circulation: on a wide orbit near the axis v_par
            ! can have the other sign at the start.
            orbit%orbit_class = merge(FOW_CO, FOW_CTR, c%d0*iota*(g + iota*i) > 0)
            orbit%omega_theta = c%d0*twopi/t_root
        else
            orbit%orbit_class = FOW_TRAPPED
            orbit%omega_theta = twopi/t_root
        end if
        orbit%omega_zeta = y(3)/t_root
        orbit%s_mean = y(4)/t_root
        status = FOW_OK
        if (size(l) == 0) return
        ! Pass 2: the harmonics over one period at the known frequencies.
        c%omega_theta = orbit%omega_theta
        c%omega_zeta = orbit%omega_zeta
        c%l = l
        c%harmonics = .true.
        call mode%eval(s0, f)
        fscale = abs(charge)*max(maxval(abs(f)), tiny(1.0_dp))*orbit%tau
        nl = size(l)
        if (present(sp)) then
            c%sp => sp
            c%energy = energy
            call sp%profile(s0, dn, dn_s, tt, tt_s)
            sscale = fscale*abs(mode%omega)*dn*(mass/(twopi*tt))**1.5_dp*exp(-energy/tt)/tt
            allocate (atol(3 + 4*nl))
            atol(4 + 2*nl:) = 1e-12_dp*sscale
        else
            allocate (atol(3 + 2*nl))
        end if
        atol(1:3) = [1e-13_dp, 1e-11_dp, 1e-11_dp]
        atol(4:3 + 2*nl) = 1e-12_dp*fscale
        call vode_init(ode, size(atol), 0.0_dp, [s0, theta0, 0.0_dp, (0.0_dp, k=4, size(atol))])
        ode%hmax = orbit%tau/(16*(maxval(abs(mode%m)) + maxval(abs(l)) + 4) + &
            16*abs(mode%n_tor*orbit%omega_zeta*orbit%tau/twopi))
        call vode_integrate_to(orbit_rhs, ode, orbit%tau, 1e-10_dp, atol, y, ost, ctx=c)
        status = FOW_LOST
        if (.not. status_ok(ost)) return
        do k = 1, nl
            h(k) = cmplx(y(2 + 2*k), y(3 + 2*k), dp)/orbit%tau
            if (present(sp) .and. present(src)) &
                src(k) = cmplx(y(2 + 2*nl + 2*k), y(3 + 2*nl + 2*k), dp)/orbit%tau
        end do
        status = FOW_OK
    end subroutine fow_orbit

    subroutine orbit_rhs(t, y, dydt, ctx)
        real(dp), intent(in) :: t, y(:)
        real(dp), intent(out) :: dydt(:)
        class(*), intent(in), optional :: ctx
        real(dp) :: b, b_s, g, i, g_s, i_s, iota, psi_prime, b_t, rho, s_dot, theta_dot, &
            zeta_dot, v_par
        complex(dp) :: amp, phase, ds_pert, srcv
        complex(dp), allocatable :: coef(:), u(:)
        real(dp) :: rho_l, s1, theta1, phi1, theta2, phi2, alpha, k1, k2, dn, dn_s, tt, tt_s, &
            f0, f0_s, f0_es, d_orbit
        integer :: st, a, k, nl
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
            if (.not. ctx%harmonics) then
                if (size(dydt) > 3) dydt(4) = y(1)
                return
            end if
            ! delta H/(Z e phi_a) at the guiding centre, phi - v_par A_par from E_par = 0.
            coef = 1 - v_par*b*(iota*ctx%mode%m + ctx%mode%n_tor)/((g + iota*i)*ctx%mode%omega)
            allocate (u(size(coef)))
            rho_l = 0
            if (ctx%flr /= FOW_FLR_NONE .and. ctx%mu > 0) then
                rho_l = sqrt(2*ctx%mass*ctx%mu/b)/abs(ctx%charge)
                if (.not. ring_geometry(ctx%bf, y(1), y(2), y(3), iota, s1, theta1, phi1, &
                    theta2, phi2)) return
            end if
            if (rho_l == 0) then
                u = phase_terms(ctx%mode, y(1), y(2), y(3))
            else if (ctx%flr == FOW_FLR_J0) then
                u = phase_terms(ctx%mode, y(1), y(2), y(3))
                do a = 1, size(coef)
                    k1 = ctx%mode%m(a)*theta1 + ctx%mode%n_tor*phi1
                    k2 = ctx%mode%m(a)*theta2 + ctx%mode%n_tor*phi2
                    u(a) = u(a)*bessel_j0(rho_l*sqrt(k1*k1 + k2*k2))
                end do
            else
                u = 0
                do k = 1, ctx%n_gyro
                    alpha = twopi*(k - 1)/ctx%n_gyro
                    u = u + phase_terms(ctx%mode, y(1) + rho_l*cos(alpha)*s1, &
                        y(2) + rho_l*(cos(alpha)*theta1 + sin(alpha)*theta2), &
                        y(3) + rho_l*(cos(alpha)*phi1 + sin(alpha)*phi2))
                end do
                u = u/ctx%n_gyro
            end if
            amp = ctx%charge*sum(coef*u)
            nl = size(ctx%l)
            if (associated(ctx%sp)) then
                ! Source of F0(s, E) at the position, without the relaxation
                ! term s_dot dF0/ds: -delta s_dot F0_s - delta E_dot F0_E with
                ! delta E_dot = -i omega delta H - Z e dphi/dt. The dphi/dt term
                ! goes onto F0_E by parts; the remainder vanishes on R_l = 0.
                ! d/dtheta acts on the phases only (docs/alfven.md, (24)).
                call ctx%sp%profile(y(1), dn, dn_s, tt, tt_s)
                f0 = dn*(ctx%mass/(twopi*tt))**1.5_dp*exp(-ctx%energy/tt)
                f0_s = f0*(dn_s/dn + (ctx%energy/tt - 1.5_dp)*tt_s/tt)
                f0_es = -f0_s/tt + f0*tt_s/tt**2
                d_orbit = g + iota*i + rho*(g*i_s - i*g_s)/psi_prime
                ds_pert = -(g*iu*sum(ctx%mode%m*coef*u) - i*iu*ctx%mode%n_tor*sum(coef*u)) &
                    /(d_orbit*psi_prime)
                srcv = -ds_pert*f0_s - iu*ctx%mode%omega*amp*f0/tt &
                    - ctx%charge*sum(u)*s_dot*f0_es
            end if
            do k = 1, nl
                phase = exp(-iu*(ctx%l(k)*ctx%omega_theta + ctx%mode%n_tor*ctx%omega_zeta)*t)
                dydt(2 + 2*k) = real(amp*phase, dp)
                dydt(3 + 2*k) = aimag(amp*phase)
                if (associated(ctx%sp)) then
                    dydt(2 + 2*nl + 2*k) = real(srcv*phase, dp)
                    dydt(3 + 2*nl + 2*k) = aimag(srcv*phase)
                end if
            end do
        end select
    end subroutine orbit_rhs

    !> f_a(s) e^{i(m_a theta + N zeta)} per harmonic, zero outside the mode.
    function phase_terms(mode, s, theta, zeta) result(u)
        class(fow_mode_t), intent(in) :: mode
        real(dp), intent(in) :: s, theta, zeta
        complex(dp) :: u(size(mode%m))
        u = 0
        if (s < mode%s_lo .or. s > mode%s_hi) return
        call mode%eval(s, u)
        u = u*exp(iu*(mode%m*theta + mode%n_tor*zeta))
    end function phase_terms

    !> The ring displacement per unit rho_L at (s, theta, zeta) (see
    !> orbit_spectrum_gyro_ring). Inside the innermost file surface, where the
    !> mode vanishes, the geometry is that of this surface.
    logical function ring_geometry(bf, s, theta, zeta, iota, s1, theta1, phi1, theta2, &
            phi2) result(ok)
        type(boozer_file_t), intent(in) :: bf
        real(dp), intent(in) :: s, theta, zeta, iota
        real(dp), intent(out) :: s1, theta1, phi1, theta2, phi2
        type(boozer_surface_t) :: surf
        type(boozer_frame_t) :: fr
        integer :: st
        call boozer_surface(bf, max(s, bf%d%s(1)), surf, st)
        ok = st == BOOZER_OK
        if (.not. ok) return
        fr = boozer_frame(surf, theta, zeta)
        call orbit_spectrum_gyro_ring(fr%r, fr%r_s, fr%r_t, fr%r_p, fr%z_s, fr%z_t, fr%z_p, &
            fr%phi_s, fr%phi_t, fr%phi_p, iota, s1, theta1, phi1, theta2, phi2)
    end function ring_geometry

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

    !> dtheta/dt in the starting direction, zero where the orbit turns.
    real(dp) function turning(t, y, ctx) result(gv)
        real(dp), intent(in) :: t, y(:)
        class(*), intent(in), optional :: ctx
        real(dp) :: dydt(size(y))
        gv = 1
        call orbit_rhs(t, y, dydt, ctx)
        select type (ctx)
        type is (orbit_context_t)
            gv = dydt(2)*ctx%d0
        end select
    end function turning

    !> dP/ds0 [W] per orbit class (co, ctr, trapped) of the mode on species sp
    !> at s0: the pitch sqrt(1 - lambda0) on n_lambda Gauss-Legendre points, the
    !> resonances of the harmonics l(:) bracketed on n_u speeds up to u_max v_th
    !> and refined to a relative 1e-10 in v, gyro-averaged as in fow_orbit.
    subroutine fow_power_surface(bf, mode, sp, s0, n_lambda, l, n_u, u_max, dpds, status, local, &
            flr, n_gyro, label)
        type(boozer_file_t), target, intent(in) :: bf
        class(fow_mode_t), target, intent(in) :: mode
        class(fow_species_t), target, intent(in) :: sp
        real(dp), intent(in) :: s0, u_max
        integer, intent(in) :: n_lambda, l(:), n_u
        real(dp), intent(out) :: dpds(3)
        integer, intent(out) :: status
        logical, intent(in), optional :: local
        integer, intent(in), optional :: flr, n_gyro, label
        real(dp) :: xl(n_lambda), wl(n_lambda), theta0, b0, dens, dens_s, temp, temp_s, vth, &
            sigma, lam, v(n_u), r_a, r_b, vr, dr_dv, e_kin, mu, f0, df_ds, p_s, bb, bs, g, ii, &
            gs, is, io, pp, scan_b, b_ext(2), theta_ext(2), stream, &
            pz_e, g0, s_bar, sb_s, sb_e, df_dpz, df_de
        integer :: lab
        type(fow_orbit_t) :: orb(n_u), o
        real(dp) :: dn, dn_s, tt, tt_s
        logical :: ok(n_u)
        complex(dp) :: hh(1), ss(1)
        integer :: il, is_, j, k, st, cls, sec
        status = FOW_BAD_INPUT
        dpds = 0
        lab = FOW_LABEL_CROSSING
        if (present(label)) lab = label
        if (lab < FOW_LABEL_CROSSING .or. lab > FOW_LABEL_POSITION) return
        ! theta0: the minimum of B on s0 (1024-point scan). Passing orbits and
        ! bananas cross it. Orbits about a stagnation point on the inboard side
        ! cross only the maximum.
        b_ext = [huge(1.0_dp), 0.0_dp]
        do j = 0, 1023
            call orbit_state(bf, s0, twopi*j/1024, scan_b, bs, g, ii, gs, is, io, pp, st)
            if (st /= ORBIT_OK) return
            if (scan_b < b_ext(1)) then
                b_ext(1) = scan_b
                theta_ext(1) = twopi*j/1024
            end if
            if (scan_b > b_ext(2)) then
                b_ext(2) = scan_b
                theta_ext(2) = twopi*j/1024
            end if
        end do
        call sp%profile(s0, dens, dens_s, temp, temp_s)
        if (dens <= 0 .or. temp <= 0) return
        ! The speed grid is that of the crossing surface for either label.
        vth = sqrt(2*temp/sp%mass)
        v = [(u_max*vth*j/n_u, j=1, n_u)]
        ! Nodes in the pitch |v_par|/v at the crossing, lambda0 = 1 - pitch^2:
        ! trapped orbits fill a narrow range of lambda0 but not of the pitch.
        call gauss_legendre_ab(n_lambda, 0.0_dp, 1.0_dp, xl, wl)
        wl = 2*xl*wl
        xl = 1 - xl**2
        status = FOW_OK
        do sec = 1, 2
            theta0 = theta_ext(sec)
            b0 = b_ext(sec)
            call orbit_state(bf, s0, theta0, scan_b, bs, g0, ii, gs, is, io, pp, st)
            ! Sign of dtheta/dt for streaming along B (G < 0 in a left-handed file).
            stream = sign(1.0_dp, io*(g0 + io*ii))
            do is_ = 1, 2
                sigma = merge(1.0_dp, -1.0_dp, is_ == 1)
                do il = 1, n_lambda
                    lam = xl(il)
                    do j = 1, n_u
                        ! Against the streaming: one of the two crossings of an
                        ! inboard stagnation orbit, and no passing orbit.
                        ok(j) = .false.
                        if (sec == 2) then
                            if (theta_rate(v(j))*sigma*stream >= 0) cycle
                        end if
                        call orbit_at(v(j), orb(j), ok(j))
                        if (sec == 2) then
                            ok(j) = ok(j) .and. orb(j)%orbit_class == FOW_TRAPPED
                            cycle
                        end if
                        ! A trapped orbit crosses theta0 once in each direction and is
                        ! counted where theta moves as for streaming along Z e B. The
                        ! sign of v_par does not tell the two apart: on a wide orbit
                        ! about a stagnation point it is the same at both.
                        if (ok(j) .and. orb(j)%orbit_class == FOW_TRAPPED) &
                            ok(j) = orb(j)%theta_sign*stream*sp%charge > 0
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
                            if (lab == FOW_LABEL_POSITION) then
                                call fow_orbit(bf, mode, sp%mass, sp%charge, e_kin, mu, s0, &
                                    theta0, sigma, [l(k)], o, hh, st, flr, n_gyro, sp, ss)
                                if (st /= FOW_OK) cycle
                                p_s = p_zeta_slope(e_kin, mu, sigma)
                                ! delta E_dot harmonic -i omega H_l on the resonance.
                                dpds(cls) = dpds(cls) + pi**3*wl(il)/b0*vr**3*o%tau*abs(p_s) &
                                    *real(iu*mode%omega*conjg(hh(1))*ss(1), dp)/abs(dr_dv)
                                cycle
                            end if
                            call fow_orbit(bf, mode, sp%mass, sp%charge, e_kin, mu, s0, theta0, &
                                sigma, [l(k)], o, hh, st, flr, n_gyro)
                            if (st /= FOW_OK) cycle
                            p_s = p_zeta_slope(e_kin, mu, sigma)
                            ! dP_zeta/dE at fixed (s0, mu): F depends on E also through s0.
                            pz_e = sigma*g0/(sp%charge*b0*sqrt(2*(e_kin - mu*b0)/sp%mass))
                            if (present(local) .and. lab == FOW_LABEL_CROSSING) then
                                if (local) pz_e = 0
                            end if
                            s_bar = s0
                            sb_s = 1
                            sb_e = 0
                            if (lab == FOW_LABEL_ORBIT) then
                                call label_slopes(e_kin, mu, sigma, cls, sb_s, sb_e, st)
                                if (st /= FOW_OK) cycle
                                s_bar = o%s_mean
                            end if
                            call sp%profile(s_bar, dn, dn_s, tt, tt_s)
                            if (dn <= 0 .or. tt <= 0) cycle
                            f0 = dn*(sp%mass/(twopi*tt))**1.5_dp*exp(-e_kin/tt)
                            df_ds = f0*(dn_s/dn + (e_kin/tt - 1.5_dp)*tt_s/tt)
                            ! dF/dP_zeta at fixed (E, mu) and dF/dE at fixed (mu, P_zeta).
                            df_dpz = df_ds*sb_s/p_s
                            df_de = -f0/tt + df_ds*(sb_e - sb_s*pz_e/p_s)
                            dpds(cls) = dpds(cls) - pi**3*mode%omega*wl(il)/b0*vr**3*o%tau &
                                *abs(hh(1))**2*abs(p_s)*(mode%n_tor/sp%charge*df_dpz &
                                + mode%omega*df_de)/abs(dr_dv)
                        end do
                    end do
                end do
            end do
        end do
    contains
        !> dtheta/dt at (s0, theta0) for speed vv and the present sigma, lambda0.
        real(dp) function theta_rate(vv) result(rate)
            real(dp), intent(in) :: vv
            real(dp) :: bt, rho, s_dot, zeta_dot, v_par
            call orbit_state(bf, s0, theta0, bb, bs, g, ii, gs, is, io, pp, st, b_t=bt)
            rho = sigma*vv*sqrt(1 - lam)*sp%mass/(sp%charge*b0)
            call orbit_spectrum_fow_rates(rho, sp%mass, sp%charge, lam*sp%mass*vv*vv/(2*b0), bb, &
                bs, bt, g, ii, gs, is, io, pp, s_dot, rate, zeta_dot, v_par)
        end function theta_rate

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

        !> d s_mean/ds0 at fixed (E, mu) and d s_mean/dE [1/J] at fixed (s0, mu),
        !> central differences on orbits of the same class.
        subroutine label_slopes(ee, mm, sg, cl, d_s, d_e, st_)
            real(dp), intent(in) :: ee, mm, sg
            integer, intent(in) :: cl
            real(dp), intent(out) :: d_s, d_e
            integer, intent(out) :: st_
            real(dp), parameter :: hs = 1e-5_dp, he = 1e-5_dp
            type(fow_orbit_t) :: oo(4)
            complex(dp) :: none(0)
            integer :: q
            d_s = 0
            d_e = 0
            do q = 1, 4
                call fow_orbit(bf, mode, sp%mass, sp%charge, ee*merge(1 + he*merge(-1, 1, &
                    q == 3), 1.0_dp, q > 2), mm, s0 + merge(hs*merge(-1, 1, q == 1), 0.0_dp, &
                    q <= 2), theta0, sg, [integer ::], oo(q), none, st_)
                if (st_ /= FOW_OK) return
                st_ = FOW_LOST
                if (oo(q)%orbit_class /= cl) return
                st_ = FOW_OK
            end do
            d_s = (oo(2)%s_mean - oo(1)%s_mean)/(2*hs)
            d_e = (oo(4)%s_mean - oo(3)%s_mean)/(2*he*ee)
        end subroutine label_slopes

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

    !> Power [W] per orbit class of the mode on sp with F0 at the guiding-centre
    !> position, the sum of fow_power_surface over s0 without a crossing surface:
    !> every orbit starts at a point (s, theta, xi) of phase space and counts with
    !> the volume |psi' D|/B^2 there,
    !!   P = (pi/2) int ds dtheta dxi (2 pi)^2 v^2 |psi' D|/B^2
    !!       sum_l sum_roots Re(i omega H_l^* S_l)/|dR_l/dv| at fixed (s, theta, xi).
    !> Orbit kinds and losses end at sharp edges in phase space. A product grid
    !> there converges with its first power and from one side, the scattered
    !> points have no such bias. In v the edges are bisected, so that no
    !> resonance next to one is missed. n_shifts sets of n_points of a Kronecker
    !> sequence with independent shifts give the standard error of the sum.
    !> confined: share of sp with s_range and v < u_max v_th on closed orbits.
    subroutine fow_power_points(bf, mode, sp, s_range, n_points, n_shifts, l, n_u, u_max, power, &
            error, status, confined, flr, n_gyro)
        type(boozer_file_t), target, intent(in) :: bf
        class(fow_mode_t), target, intent(in) :: mode
        class(fow_species_t), target, intent(in) :: sp
        real(dp), intent(in) :: s_range(2), u_max
        integer, intent(in) :: n_points, n_shifts, l(:), n_u
        real(dp), intent(out) :: power(3), error
        integer, intent(out) :: status
        real(dp), intent(out), optional :: confined
        integer, intent(in), optional :: flr, n_gyro
        ! Inverse powers of the root of x^4 = x + 1: a badly approximable
        ! triple for the points, square roots for the shifts.
        real(dp), parameter :: root = 1.2207440846057595_dp, &
            step(3) = [1/root, 1/root**2, 1/root**3], &
            jump(3) = [sqrt(2.0_dp), sqrt(3.0_dp), sqrt(5.0_dp)]
        real(dp) :: x(3), part(3), ions(2), total(3, n_shifts), all(2), scale
        integer :: i, k, st, failed
        power = 0
        error = 0
        status = FOW_BAD_INPUT
        if (n_points < 1 .or. n_shifts < 2 .or. n_u < 2 .or. u_max <= 0) return
        if (s_range(1) < 0 .or. s_range(2) <= s_range(1)) return
        total = 0
        all = 0
        failed = 0
        !$omp parallel do collapse(2) schedule(dynamic, 4) private(x, part, ions, st) &
        !$omp reduction(+:total, all, failed)
        do k = 1, n_shifts
            do i = 1, n_points
                x = modulo(i*step + k*jump, 1.0_dp)
                call point_power(bf, mode, sp, s_range(1) + x(1)*(s_range(2) - s_range(1)), &
                    twopi*x(2), 2*x(3) - 1, l, n_u, u_max, part, ions, st, flr, n_gyro)
                if (st /= FOW_OK) failed = failed + 1
                total(:, k) = total(:, k) + part
                all = all + ions
            end do
        end do
        !$omp end parallel do
        if (failed > 0) return
        scale = (s_range(2) - s_range(1))*2*twopi/n_points
        total = total*scale
        power = sum(total, 2)/n_shifts
        error = sqrt(sum((sum(total, 1) - sum(power))**2)/(n_shifts*(n_shifts - 1.0_dp)))
        if (present(confined)) confined = all(1)/all(2)
        status = FOW_OK
    end subroutine fow_power_points

    !> Integrand of fow_power_points at (s, theta, xi). ions: on closed orbits,
    !> and all.
    subroutine point_power(bf, mode, sp, s, theta, xi, l, n_u, u_max, part, ions, status, flr, &
            n_gyro)
        type(boozer_file_t), target, intent(in) :: bf
        class(fow_mode_t), target, intent(in) :: mode
        class(fow_species_t), target, intent(in) :: sp
        real(dp), intent(in) :: s, theta, xi, u_max
        integer, intent(in) :: l(:), n_u
        real(dp), intent(out) :: part(3), ions(2)
        integer, intent(out) :: status
        integer, intent(in), optional :: flr, n_gyro
        type :: sample_t
            real(dp) :: v = 0
            type(fow_orbit_t) :: orbit
            logical :: closed = .false.
        end type
        ! Every interval in v adds at most two sides of an edge.
        type(sample_t) :: a(3*n_u), new, low, high, mid
        complex(dp) :: h(1), src(1)
        real(dp) :: b, b_s, g, i, g_s, i_s, iota, psi_prime, n, n_s, tt, tt_s, vth, f0, rate(2)
        integer :: j, k, it, na, st
        part = 0
        ions = 0
        status = FOW_BAD_INPUT
        call orbit_state(bf, s, theta, b, b_s, g, i, g_s, i_s, iota, psi_prime, st)
        if (st /= ORBIT_OK) return
        call sp%profile(s, n, n_s, tt, tt_s)
        status = FOW_OK
        if (n <= 0 .or. tt <= 0) return
        vth = sqrt(2*tt/sp%mass)
        na = 0
        do j = 1, n_u
            new = at(u_max*vth*j/n_u)
            f0 = n*exp(-(new%v/vth)**2)/vth**3
            ions = ions + volume(new%v)*f0*[merge(1, 0, new%closed), 1]
            if (na > 0) then
                if (.not. alike(new, a(na))) then
                    low = a(na)
                    high = new
                    do it = 1, 24
                        mid = at((low%v + high%v)/2)
                        if (alike(mid, low)) then
                            low = mid
                        else
                            high = mid
                        end if
                    end do
                    a(na + 1) = low
                    a(na + 2) = high
                    na = na + 2
                end if
            end if
            na = na + 1
            a(na) = new
        end do
        do j = 1, na - 1
            if (.not. (a(j)%closed .and. alike(a(j), a(j + 1)))) cycle
            do k = 1, size(l)
                if (resonance(a(j), l(k))*resonance(a(j + 1), l(k)) > 0) cycle
                call refine(a(j), a(j + 1), l(k), mid)
                if (.not. (mid%closed .and. alike(mid, a(j)))) cycle
                low = at(mid%v*(1 - 1e-5_dp))
                high = at(mid%v*(1 + 1e-5_dp))
                if (.not. (alike(low, mid) .and. alike(high, mid))) cycle
                rate = [resonance(low, l(k)), resonance(high, l(k))]
                if (rate(1) == rate(2)) cycle
                call fow_orbit(bf, mode, sp%mass, sp%charge, sp%mass*mid%v**2/2, &
                    (1 - xi**2)*sp%mass*mid%v**2/(2*b), s, theta, sign(1.0_dp, xi), [l(k)], &
                    mid%orbit, h, st, flr, n_gyro, sp, src)
                if (st /= FOW_OK) cycle
                associate (p => part(mid%orbit%orbit_class))
                    p = p + pi/2*volume(mid%v)*real(iu*mode%omega*conjg(h(1))*src(1), dp) &
                        *(high%v - low%v)/abs(rate(2) - rate(1))
                end associate
            end do
        end do
    contains
        type(sample_t) function at(v)
            real(dp), intent(in) :: v
            complex(dp) :: none(0)
            integer :: st_
            at%v = v
            call fow_orbit(bf, mode, sp%mass, sp%charge, sp%mass*v**2/2, &
                (1 - xi**2)*sp%mass*v**2/(2*b), s, theta, sign(1.0_dp, xi), [integer ::], &
                at%orbit, none, st_)
            at%closed = st_ == FOW_OK
        end function at

        logical function alike(p, q)
            type(sample_t), intent(in) :: p, q
            alike = p%closed .eqv. q%closed
            if (alike .and. p%closed) alike = p%orbit%orbit_class == q%orbit%orbit_class
        end function alike

        real(dp) function resonance(p, ll)
            type(sample_t), intent(in) :: p
            integer, intent(in) :: ll
            resonance = ll*p%orbit%omega_theta + mode%n_tor*p%orbit%omega_zeta - mode%omega
        end function resonance

        !> (2 pi)^2 v^2 |psi' D|/B^2 [m^5 s^-2], D = G + iota I + rho_par (G I_psi - I G_psi).
        real(dp) function volume(v)
            real(dp), intent(in) :: v
            volume = (twopi*v)**2*abs(psi_prime*(g + iota*i) + sp%mass*v*xi/(sp%charge*b) &
                *(g*i_s - i*g_s))/b**2
        end function volume

        !> Illinois regula falsi on R_l(v) between two alike orbits.
        subroutine refine(p, q, ll, c)
            type(sample_t), intent(in) :: p, q
            integer, intent(in) :: ll
            type(sample_t), intent(out) :: c
            real(dp) :: va, vb, ra, rb, r
            integer :: it_, side
            va = p%v
            vb = q%v
            ra = resonance(p, ll)
            rb = resonance(q, ll)
            side = 0
            do it_ = 1, 100
                c = at((va*rb - vb*ra)/(rb - ra))
                if (.not. alike(c, p)) return
                r = resonance(c, ll)
                if (abs(vb - va) <= 1e-9_dp*c%v .or. abs(r) < 1e-9_dp*abs(mode%omega)) return
                if (r*rb > 0) then
                    vb = c%v
                    rb = r
                    if (side == -1) ra = ra/2
                    side = -1
                else
                    va = c%v
                    ra = r
                    if (side == 1) rb = rb/2
                    side = 1
                end if
            end do
        end subroutine refine
    end subroutine point_power

end module milca_fow_drive
