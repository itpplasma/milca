!> Unperturbed guiding-centre orbits at finite width on the axisymmetric
!! equilibrium of a Boozer file, from the canonical Lagrangian of White and
!! Chance (Phys. Fluids 27, 2455 (1984)) per unit charge,
!!   L = P_theta theta_dot + P_zeta zeta_dot - H,
!!   P_theta = psi + rho I,  P_zeta = rho G - psi_p,
!!   H = (Z e/m) rho^2 B^2/2 + (mu/(Z e)) B + Phi(psi_p),
!! with psi = psi_tor/(2 pi) = psi' s, psi_p the poloidal flux per radian,
!! dpsi_p/dpsi = iota, rho = m v_par/(Z e B), G and I the covariant Boozer
!! components [T m] and H in volts. For fixed (P_zeta, H, mu) the orbit is a
!! curve psi(theta); its turning points (rho = 0) lie on psi_p = -P_zeta,
!! the surface s* of psi* = p_phi/(Z e). With D = G + iota I + rho (G I' - I G'),
!! ' = d/dpsi, Hamilton's equations give
!!   theta_dot = (H_psi G - H_rho (rho G' - iota))/D,
!!   zeta_dot = (H_rho (1 + rho I') - H_psi I)/D,
!! exact at any orbit width within the model of the file (axisymmetric,
!! no radial covariant component). The electrostatic potential is linear,
!! dPhi/dpsi_p = -omega_e, so that omega_e is the E x B rotation frequency,
!! unless the particle carries a potential profile Phi(s) [V] (orbit_set_potential),
!! which then enters the energy and the radial derivative of H exactly
!! (E_r shear and orbit squeezing).
!! Lengths in m, fluxes in T m^2, energies in J (mu in J/T), times in s.
module milca_boozer_orbit
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_legendre
    use fortnum_ode_vode, only: vode_state_t, vode_init, vode_integrate_to
    use fortnum_status, only: fortnum_status_t, status_ok
    use fortnum_cubic_spline, only: cubic_spline_t, cubic_spline_init
    use milca_boozer_file, only: boozer_file_t, boozer_field_eval, boozer_iota, &
        boozer_iota_integral, boozer_harmonics, spline_value, BOOZER_OK
    use milca_boozer_orbit_leaves, only: orbit_pitch_residual, orbit_pitch_residual_jvp, &
        orbit_moment, orbit_moment_jvp, orbit_energy_residual, orbit_energy_residual_jvp
    implicit none
    private
    public :: orbit_particle_t, orbit_point_t, orbit_state, orbit_point, orbit_frequencies, &
        orbit_flux_p, orbit_pitch_point, orbit_set_potential, orbit_potential
    integer, parameter, public :: ORBIT_OK = 0, ORBIT_BAD_INPUT = 1, ORBIT_NO_ROOT = 2

    real(dp), parameter :: pi = 4*atan(1.0_dp)

    !> One particle class: mass [kg], charge Z e [C], magnetic moment [J/T],
    !> total energy [J] including Z e Phi, dPhi/dpsi_p = -omega_e [rad/s], and
    !> the reference surface s_ref where Phi = 0. The orbit itself is fixed by
    !> its surface s* (P_zeta = -psi_p(s*)).
    type :: orbit_particle_t
        real(dp) :: mass = 0, charge = 0, mu = 0, energy = 0
        real(dp) :: omega_e = 0, s_ref = 0
        logical :: has_potential = .false.
        type(cubic_spline_t) :: potential
    end type

    !> The orbit at one theta: s, rho [m], v_par [m/s], B [T], theta_dot and
    !> zeta_dot [rad/s], and the magnetic moment mu [J/T] of the orbit through
    !> the point (set by orbit_pitch_point).
    type :: orbit_point_t
        real(dp) :: s = 0, rho = 0, v_par = 0, b = 0, theta_dot = 0, zeta_dot = 0, mu = 0
        real(dp) :: symplectic_factor = 0
        ! dmu/dxi along the ray and ds/ds* at fixed (theta, xi, H).
        real(dp) :: mu_xi = 0, s_star_s = 0
    end type

    ! Scale the return coordinates by the width and speed at the section.
    type :: bounce_context_t
        type(boozer_file_t), pointer :: bf
        type(orbit_particle_t), pointer :: p
        real(dp) :: s_star, theta_mid, radial_scale, time_scale
    end type

contains

    !> Potential profile Phi(s) [V] on increasing s for particle p (cubic
    !> spline); Phi then replaces the linear potential of omega_e.
    subroutine orbit_set_potential(p, s, phi, status)
        type(orbit_particle_t), intent(inout) :: p
        real(dp), intent(in) :: s(:), phi(:)
        integer, intent(out) :: status
        call cubic_spline_init(s, reshape(phi, [size(phi), 1]), p%potential, status)
        p%has_potential = status == 0
    end subroutine orbit_set_potential

    !> Phi(s) - Phi(s_ref) [V] and dPhi/ds of the particle's potential.
    subroutine orbit_potential(bf, p, s, phi, phi_s)
        type(boozer_file_t), intent(in) :: bf
        type(orbit_particle_t), intent(in) :: p
        real(dp), intent(in) :: s
        real(dp), intent(out) :: phi, phi_s
        real(dp) :: v, ref, ref_s
        if (p%has_potential) then
            call spline_value(p%potential, s, v, phi_s)
            call spline_value(p%potential, p%s_ref, ref, ref_s)
            phi = v - ref
        else
            phi = -p%omega_e*orbit_flux_p(bf, p%s_ref, s)
            phi_s = -p%omega_e*boozer_iota(bf%axi, s)*inside(bf, s)
        end if
    end subroutine orbit_potential

    !> psi_p(s) - psi_p(s0) = psi' int_s0^s iota ds of the iota spline, zero
    !> when either end lies outside the file.
    function orbit_flux_p(bf, s0, s) result(dpsi_p)
        type(boozer_file_t), intent(in) :: bf
        real(dp), intent(in) :: s0, s
        real(dp) :: dpsi_p, s1
        dpsi_p = 0
        if (inside(bf, s) == 0 .or. inside(bf, s0) == 0) return
        s1 = bf%axi%iota%x(1)
        dpsi_p = bf%axi%psi_prime*(boozer_iota_integral(bf%axi, max(s0, s1), max(s, s1)) &
            + bf%axi%iota%y(1, 1)*(min(s - s1, 0.0_dp) - min(s0 - s1, 0.0_dp)))
    end function orbit_flux_p

    !> psi' of the file at s, zero beyond its outermost surface.
    pure real(dp) function inside(bf, s) result(psi_prime)
        type(boozer_file_t), intent(in) :: bf
        real(dp), intent(in) :: s
        psi_prime = 0
        if (.not. allocated(bf%axi%iota%x)) return
        if (s < 0 .or. s > bf%axi%iota%x(size(bf%axi%iota%x))) return
        psi_prime = bf%axi%psi_prime
    end function inside

    !> orbit_state with cm = cos(m theta), sm = sin(m theta) of the n = 0 modes
    !> given, for repeated evaluation at one theta.
    subroutine orbit_state_trig(bf, s, cm, sm, b, b_s, g, i, g_s, i_s, iota, psi_prime, &
            status)
        type(boozer_file_t), intent(in) :: bf
        real(dp), intent(in) :: s, cm(:), sm(:)
        real(dp), intent(out) :: b, b_s, g, i, g_s, i_s, iota, psi_prime
        integer, intent(out) :: status
        real(dp), dimension(size(bf%axi%m)) :: bmn, bma, bmn_s, bma_s
        integer :: k
        call boozer_field_eval(bf%axi, s, iota, g, i, g_s, i_s, bmn, bma, bmn_s, bma_s, status)
        if (status /= BOOZER_OK) then
            status = ORBIT_BAD_INPUT
            return
        end if
        b = 0
        b_s = 0
        do k = 1, size(bf%axi%m)
            b = b + bmn(k)*cm(k) + bma(k)*sm(k)
            b_s = b_s + bmn_s(k)*cm(k) + bma_s(k)*sm(k)
        end do
        psi_prime = bf%axi%psi_prime
        status = ORBIT_OK
    end subroutine orbit_state_trig

    !> Field quantities at (s, theta): B, dB/ds, G, I, dG/ds, dI/ds, iota, psi'.
    !> Inside the innermost surface of the file the field is its regular
    !> continuation to the axis: b_mn ~ s^(|m|/2), I ~ s, constant G and iota.
    subroutine orbit_state(bf, s, theta, b, b_s, g, i, g_s, i_s, iota, psi_prime, status, &
            b_t, b_tt)
        type(boozer_file_t), intent(in) :: bf
        real(dp), intent(in) :: s, theta
        real(dp), intent(out) :: b, b_s, g, i, g_s, i_s, iota, psi_prime
        integer, intent(out) :: status
        ! dB/dtheta and d2B/dtheta2 of the Fourier series.
        real(dp), intent(out), optional :: b_t, b_tt
        real(dp), dimension(size(bf%axi%m)) :: bmn, bma, bmn_s, bma_s, cm, sm
        real(dp) :: s1, f, f_s
        integer :: k, m
        status = ORBIT_BAD_INPUT
        if (.not. allocated(bf%axi%iota%x) .or. s < 0) return
        s1 = bf%axi%iota%x(1)
        call boozer_field_eval(bf%axi, max(s, s1), iota, g, i, g_s, i_s, bmn, bma, bmn_s, bma_s, &
            status)
        if (status /= BOOZER_OK) then
            status = ORBIT_BAD_INPUT
            return
        end if
        if (s < s1) then
            i_s = i/s1
            i = i_s*s
            g_s = 0
            do k = 1, size(bf%axi%m)
                m = abs(bf%axi%m(k))
                f = (s/s1)**(0.5_dp*m)
                f_s = 0
                if (m > 0) f_s = 0.5_dp*m*f/max(s, tiny(1.0_dp))
                bmn_s(k) = bmn(k)*f_s
                bma_s(k) = bma(k)*f_s
                bmn(k) = bmn(k)*f
                bma(k) = bma(k)*f
            end do
        end if
        b = 0
        b_s = 0
        if (present(b_t)) b_t = 0
        if (present(b_tt)) b_tt = 0
        call boozer_harmonics(bf%axi%m, theta, cm, sm)
        do k = 1, size(bf%axi%m)
            m = bf%axi%m(k)
            b = b + bmn(k)*cm(k) + bma(k)*sm(k)
            b_s = b_s + bmn_s(k)*cm(k) + bma_s(k)*sm(k)
            if (present(b_t)) b_t = b_t + m*(bma(k)*cm(k) - bmn(k)*sm(k))
            if (present(b_tt)) b_tt = b_tt - m**2*(bmn(k)*cm(k) + bma(k)*sm(k))
        end do
        psi_prime = bf%axi%psi_prime
        status = ORBIT_OK
    end subroutine orbit_state

    !> The orbit point at theta on the leg sigma (sign of v_par). rho follows
    !> from P_zeta, and s is the root of H(s) on the side of s* that sigma
    !> selects, bracketed outwards from s* and refined by Newton's method on
    !> the generated energy residual.
    subroutine orbit_point(bf, p, s_star, theta, sigma, pt, status)
        type(boozer_file_t), intent(in) :: bf
        type(orbit_particle_t), intent(in) :: p
        real(dp), intent(in) :: s_star, theta, sigma
        type(orbit_point_t), intent(out) :: pt
        integer, intent(out) :: status
        real(dp) :: lo, hi, mid, f_lo, f_hi, f_mid, step, dir, df, edge
        real(dp), dimension(size(bf%axi%m)) :: cm, sm
        integer :: it
        logical :: last
        status = ORBIT_BAD_INPUT
        if (p%mass <= 0 .or. p%charge == 0) return
        call boozer_harmonics(bf%axi%m, theta, cm, sm)
        ! rho = m v_par/(Z e B): for negative charge the leg of v_par > 0 lies
        ! on the other side of s*.
        dir = sigma*sign(1.0_dp, leg_sign()*p%charge)
        lo = s_star
        f_lo = residual(lo)
        ! At a turning point f_lo vanishes; rounding must not make it a miss.
        if (f_lo > 0 .and. f_lo <= 1e-12_dp*abs(p%energy)) then
            call evaluate(s_star, pt, status)
            return
        end if
        if (f_lo > 0) then
            ! The orbit does not reach this theta.
            status = ORBIT_NO_ROOT
            return
        end if
        step = 1e-3_dp
        ! As in orbit_pitch_point: the last step is clamped to the file's end.
        edge = merge(bf%d%s(size(bf%d%s)), bf%d%s(1), dir > 0) - dir*1e-9_dp
        do it = 1, 60
            hi = s_star + dir*step
            last = (hi - edge)*dir >= 0
            if (last) hi = edge
            f_hi = residual(hi)
            if (f_hi > 0) exit
            if (last) then
                status = ORBIT_NO_ROOT
                return
            end if
            lo = hi
            f_lo = f_hi
            step = 2*step
        end do
        if (f_hi <= 0) then
            status = ORBIT_NO_ROOT
            return
        end if
        ! Newton on the generated energy residual, bisecting a step that
        ! leaves the bracket [lo, hi] (residual <= 0 at lo, > 0 at hi).
        mid = 0.5_dp*(lo + hi)
        do it = 1, 100
            call residual_ds(mid, f_mid, df)
            if (f_mid == 0) exit
            if (f_mid > 0) then
                hi = mid
            else
                lo = mid
            end if
            step = f_mid/df
            if (df == 0 .or. (mid - step - lo)*(mid - step - hi) > 0) step = mid - 0.5_dp*(lo + hi)
            mid = mid - step
            if (abs(step) <= 4*epsilon(1.0_dp)*max(1.0_dp, abs(mid))) exit
        end do
        call evaluate(mid, pt, status)
    contains
        !> sign of rho on the side s > s*: rho G = P_zeta + psi_p(s) grows like
        !> iota psi' (s - s*).
        real(dp) function leg_sign()
            real(dp) :: b, b_s, g, i, g_s, i_s, iota, psi_prime
            integer :: st
            call orbit_state(bf, s_star, theta, b, b_s, g, i, g_s, i_s, iota, psi_prime, st)
            leg_sign = iota*psi_prime*g
        end function leg_sign

        real(dp) function residual(s) result(r)
            real(dp), intent(in) :: s
            real(dp) :: r_s
            call residual_ds(s, r, r_s)
        end function residual

        !> The energy residual and its s derivative from the generated leaf.
        subroutine residual_ds(s, r, r_s)
            real(dp), intent(in) :: s
            real(dp), intent(out) :: r, r_s
            real(dp) :: bb, bs, gg, ii, gs, is, io, pp, ph, ph_s, dpsi_p
            integer :: st
            call orbit_state_trig(bf, s, cm, sm, bb, bs, gg, ii, gs, is, io, pp, st)
            ! Outside the file counts as beyond the orbit.
            r = huge(1.0_dp)
            r_s = 0
            if (st /= ORBIT_OK) return
            call orbit_potential(bf, p, s, ph, ph_s)
            dpsi_p = orbit_flux_p(bf, s_star, s)
            call orbit_energy_residual(dpsi_p, gg, bb, p%mass, p%charge, p%mu, ph, p%energy, r)
            call orbit_energy_residual_jvp(dpsi_p, gg, bb, p%mass, p%charge, p%mu, ph, &
                p%energy, io*pp, gs, bs, 0.0_dp, 0.0_dp, 0.0_dp, ph_s, 0.0_dp, r_s)
        end subroutine residual_ds

        subroutine evaluate(s, q, st)
            real(dp), intent(in) :: s
            type(orbit_point_t), intent(out) :: q
            integer, intent(out) :: st
            call orbit_evaluate(bf, p, s_star, s, theta, q, st)
        end subroutine evaluate
    end subroutine orbit_point

    !> The orbit of surface s_star at (s, theta): rho from P_zeta, v_par, B and
    !> Hamilton's theta_dot, zeta_dot (module header) with the moment of p.
    subroutine orbit_evaluate(bf, p, s_star, s, theta, q, st)
        type(boozer_file_t), intent(in) :: bf
        type(orbit_particle_t), intent(in) :: p
        real(dp), intent(in) :: s_star, s, theta
        type(orbit_point_t), intent(out) :: q
        integer, intent(out) :: st
        real(dp) :: b, b_s, g, i, g_s, i_s, iota, psi_prime, phi, phi_s
        call orbit_state(bf, s, theta, b, b_s, g, i, g_s, i_s, iota, psi_prime, st)
        if (st /= ORBIT_OK) return
        call orbit_potential(bf, p, s, phi, phi_s)
        call evaluate_at(p, p%mu, s, b, b_s, g, i, g_s, i_s, iota, psi_prime, &
            orbit_flux_p(bf, s_star, s), phi_s, q)
    end subroutine orbit_evaluate

    !> orbit_evaluate from the field state at s and psi_p(s) - psi_p(s*), with
    !> the magnetic moment mu in place of p%mu.
    pure subroutine evaluate_at(p, mu, s, b, b_s, g, i, g_s, i_s, iota, psi_prime, dpsi_p, &
            phi_s, q, dp_theta_ds)
        type(orbit_particle_t), intent(in) :: p
        real(dp), intent(in) :: mu, s, b, b_s, g, i, g_s, i_s, iota, psi_prime, dpsi_p, phi_s
        type(orbit_point_t), intent(out) :: q
        real(dp), intent(out), optional :: dp_theta_ds
        real(dp) :: h_psi, h_rho, d, rho
        rho = dpsi_p/g
        q%s = s
        q%rho = rho
        q%b = b
        q%v_par = p%charge*rho*b/p%mass
        q%mu = mu
        ! Derivatives per unit psi (toroidal flux per radian) and per volt.
        h_psi = (p%charge*rho**2*b/p%mass + mu/p%charge)*b_s/psi_prime + phi_s/psi_prime
        h_rho = p%charge*rho*b**2/p%mass
        d = g + iota*i + rho*(g*i_s - i*g_s)/psi_prime
        q%symplectic_factor = d
        q%theta_dot = (h_psi*g - h_rho*(rho*g_s/psi_prime - iota))/d
        q%zeta_dot = (h_rho*(1 + rho*i_s/psi_prime) - h_psi*i)/d
        if (present(dp_theta_ds)) dp_theta_ds = psi_prime*d/g
    end subroutine evaluate_at

    !> The point at theta with local pitch xi = v_par/v of the orbit family
    !> with surface s_star and total energy p%energy (p%mu is ignored): s is
    !> the root of the generated residual R = rho G - (psi_p(s) - psi_p(s*)),
    !> rho = m xi v/(Z e B), v the speed from the energy at s, by Newton's
    !> method on its exact tangent in s, kept inside a bracket that grows
    !> outwards from s* on the side of the sign of rho G/iota. pt%mu is the
    !> magnetic moment of the orbit through the point, so that mu over
    !> (theta, xi) is the stream function of the orbits at fixed (s*, H);
    !> pt%mu_xi = dmu/dxi and pt%s_star_s = ds/ds* at fixed (theta, H) follow
    !> from the tangents by the implicit function theorem.
    subroutine orbit_pitch_point(bf, p, s_star, theta, xi, pt, status)
        type(boozer_file_t), intent(in) :: bf
        type(orbit_particle_t), intent(in) :: p
        real(dp), intent(in) :: s_star, theta, xi
        type(orbit_point_t), intent(out) :: pt
        integer, intent(out) :: status
        real(dp) :: lo, hi, f_lo, f_hi, s, f, f_s, step, dir, iota_star, psi_prime_star, &
            r_xi, mu, mu_s, mu_xi, edge
        real(dp), dimension(size(bf%axi%m)) :: cm, sm
        ! Field state of the last residual.
        real(dp) :: b, b_s, g, i, g_s, i_s, iota, psi_prime, phi, phi_s, dpsi_p
        logical :: last
        integer :: it
        status = ORBIT_BAD_INPUT
        if (p%mass <= 0 .or. p%charge == 0 .or. abs(xi) > 1) return
        call boozer_harmonics(bf%axi%m, theta, cm, sm)
        ! Bracket outwards from s*, where R = rho G has the sign of the root's
        ! displacement times iota psi'.
        call residual(s_star, f_lo, f_s)
        if (status /= ORBIT_OK) return
        iota_star = iota
        psi_prime_star = psi_prime
        s = s_star
        if (f_lo /= 0) then
            dir = sign(1.0_dp, f_lo*iota_star*psi_prime_star)
            lo = s_star
            ! Twice the first-order displacement usually brackets the root at
            ! once; the step doubles from there.
            step = 2*abs(f_lo/(iota_star*psi_prime_star))
            if (.not. step > 1e-12_dp .or. step > 1e-1_dp) step = 1e-4_dp
            ! A doubled step beyond the file is clamped to its end, so that roots
            ! between the last step and the end are found.
            edge = merge(bf%d%s(size(bf%d%s)), bf%d%s(1), dir > 0)
            edge = edge - dir*1e-9_dp
            do it = 1, 60
                hi = s_star + dir*step
                last = (hi - edge)*dir >= 0
                if (last) hi = edge
                call residual(hi, f_hi, f_s)
                if (status /= ORBIT_OK) return
                if (f_hi*f_lo <= 0) exit
                if (last) then
                    status = ORBIT_NO_ROOT
                    return
                end if
                lo = hi
                f_lo = f_hi
                step = 2*step
            end do
            if (f_hi*f_lo > 0) then
                status = ORBIT_NO_ROOT
                return
            end if
            ! Newton from the first-order root, bisecting a step that leaves
            ! the bracket.
            s = s_star + f_lo/(iota_star*psi_prime_star)
            if ((s - lo)*(s - hi) > 0) s = 0.5_dp*(lo + hi)
            do it = 1, 100
                call residual(s, f, f_s)
                if (status /= ORBIT_OK) return
                if (f == 0) exit
                if (f*f_lo > 0) then
                    lo = s
                    f_lo = f
                else
                    hi = s
                end if
                step = f/f_s
                if (f_s == 0 .or. (s - step - lo)*(s - step - hi) > 0) then
                    step = s - 0.5_dp*(lo + hi)
                end if
                s = s - step
                if (abs(step) <= 4*epsilon(1.0_dp)*max(1.0_dp, abs(s))) exit
            end do
        end if
        call residual(s, f, f_s)
        if (status /= ORBIT_OK) return
        call orbit_pitch_residual_jvp(xi, p%mass, p%charge, p%energy, phi, b, g, 0.0_dp, &
            1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, r_xi)
        call orbit_moment(xi, p%mass, p%charge, p%energy, phi, b, mu)
        call orbit_moment_jvp(xi, p%mass, p%charge, p%energy, phi, b, 0.0_dp, 0.0_dp, 0.0_dp, &
            0.0_dp, phi_s, b_s, mu_s)
        call orbit_moment_jvp(xi, p%mass, p%charge, p%energy, phi, b, 1.0_dp, 0.0_dp, 0.0_dp, &
            0.0_dp, 0.0_dp, 0.0_dp, mu_xi)
        ! Evaluated at the root itself: near a turning point the leg may pass
        ! theta at s /= s* where s* itself is out of reach.
        call evaluate_at(p, mu, s, b, b_s, g, i, g_s, i_s, iota, psi_prime, dpsi_p, phi_s, pt)
        ! ds/dxi = -R_xi/R_s; R depends on s* through -psi_p(s*) alone.
        pt%mu_xi = mu_xi - mu_s*r_xi/f_s
        pt%s_star_s = -iota_star*psi_prime_star/f_s
    contains
        !> R(s) and dR/ds from the generated leaf and its tangent along s.
        subroutine residual(s, r, r_s)
            real(dp), intent(in) :: s
            real(dp), intent(out) :: r, r_s
            call orbit_state_trig(bf, s, cm, sm, b, b_s, g, i, g_s, i_s, iota, psi_prime, &
                status)
            if (status /= ORBIT_OK) return
            call orbit_potential(bf, p, s, phi, phi_s)
            dpsi_p = orbit_flux_p(bf, s_star, s)
            call orbit_pitch_residual(xi, p%mass, p%charge, p%energy, phi, b, g, dpsi_p, r)
            call orbit_pitch_residual_jvp(xi, p%mass, p%charge, p%energy, phi, b, g, 0.0_dp, &
                0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, phi_s, b_s, g_s, iota*psi_prime, r_s)
        end subroutine residual
    end subroutine orbit_pitch_point

    !> Poloidal and toroidal frequencies at fixed energy, mu and P_zeta.
    !> Mirror points on s* identify the trapped well. The trapped period
    !> follows the complete Hamiltonian return, including the portion beyond
    !> the mirror angles where the poloidal magnetic drift still acts.
    !> The passing period is a quadrature over one poloidal transit.
    subroutine orbit_frequencies(bf, p, s_star, sigma, n_quad, omega_b, omega_zeta, trapped, &
            status)
        type(boozer_file_t), intent(in) :: bf
        type(orbit_particle_t), intent(in) :: p
        real(dp), intent(in) :: s_star, sigma
        integer, intent(in) :: n_quad
        real(dp), intent(out) :: omega_b, omega_zeta
        logical, intent(out) :: trapped
        integer, intent(out) :: status
        real(dp) :: x(n_quad), w(n_quad), t1, t2, tau, dzeta, theta
        type(orbit_point_t) :: pt
        integer :: k
        call turning_points(t1, t2, trapped, status)
        if (status /= ORBIT_OK) return
        if (trapped) then
            call trapped_return(bf, p, s_star, t1, t2, n_quad, tau, dzeta, status)
            if (status /= ORBIT_OK) return
        else
            call gauss_legendre(n_quad, x, w)
            tau = 0
            dzeta = 0
            do k = 1, n_quad
                theta = pi*(x(k) + 1)
                call orbit_point(bf, p, s_star, theta, sigma, pt, status)
                if (status /= ORBIT_OK) return
                tau = tau + w(k)*pi/abs(pt%theta_dot)
                dzeta = dzeta + w(k)*pi*pt%zeta_dot/abs(pt%theta_dot)
            end do
        end if
        omega_b = 2*pi/tau
        omega_zeta = dzeta/tau
        status = ORBIT_OK
    contains
        !> Roots of mu B(s*, theta) = H - Z e Phi(s*) around the minimum of B
        !> bracketed on a 512-point scan and refined by Newton on mu dB/dtheta;
        !> none means passing.
        subroutine turning_points(a, b, trap, st)
            real(dp), intent(out) :: a, b
            logical, intent(out) :: trap
            integer, intent(out) :: st
            integer, parameter :: m = 512
            real(dp) :: th(0:m), f(0:m)
            integer :: j, jmin
            do j = 0, m
                th(j) = 2*pi*j/m
                f(j) = level(th(j), st)
                if (st /= ORBIT_OK) return
            end do
            trap = any(f > 0)
            a = 0
            b = 0
            if (.not. trap) return
            jmin = minloc(f, 1) - 1
            ! Walk from the minimum of B to both sides until the level is crossed.
            a = root(th(jmin), th(jmin) - 2*pi, st)
            if (st /= ORBIT_OK) return
            b = root(th(jmin), th(jmin) + 2*pi, st)
            if (a > b) a = a - 2*pi
        end subroutine turning_points

        real(dp) function level(th, st, level_t)
            real(dp), intent(in) :: th
            integer, intent(out) :: st
            real(dp), intent(out), optional :: level_t
            real(dp) :: bb, b_s, g, i, g_s, i_s, iota, psi_prime, phi, phi_s, b_t
            call orbit_state(bf, s_star, th, bb, b_s, g, i, g_s, i_s, iota, psi_prime, st, &
                b_t=b_t)
            call orbit_potential(bf, p, s_star, phi, phi_s)
            level = p%mu*bb + p%charge*phi - p%energy
            if (present(level_t)) level_t = p%mu*b_t
        end function level

        !> First crossing of level = 0 going from inside (level < 0) at th_in
        !> towards th_out.
        real(dp) function root(th_in, th_out, st)
            real(dp), intent(in) :: th_in, th_out
            integer, intent(out) :: st
            real(dp) :: lo, hi, mid, step, f, f_t
            integer :: j
            lo = th_in
            step = (th_out - th_in)/512
            hi = lo
            do j = 1, 512
                hi = th_in + j*step
                if (level(hi, st) > 0) exit
                lo = hi
            end do
            ! Newton on level' = mu dB/dtheta inside the bracket [lo, hi].
            mid = 0.5_dp*(lo + hi)
            do j = 1, 100
                f = level(mid, st, f_t)
                if (f == 0) exit
                if (f > 0) then
                    hi = mid
                else
                    lo = mid
                end if
                step = f/f_t
                if (f_t == 0 .or. (mid - step - lo)*(mid - step - hi) > 0) &
                    step = mid - 0.5_dp*(lo + hi)
                mid = mid - step
                if (abs(step) <= 4*epsilon(1.0_dp)*max(1.0_dp, abs(mid))) exit
            end do
            root = mid
        end function root
    end subroutine orbit_frequencies

    subroutine trapped_return(bf, p, s_star, t1, t2, n_quad, tau, dzeta, status)
        type(boozer_file_t), intent(in), target :: bf
        type(orbit_particle_t), intent(in), target :: p
        real(dp), intent(in) :: s_star, t1, t2
        integer, intent(in) :: n_quad
        real(dp), intent(out) :: tau, dzeta
        integer, intent(out) :: status
        type(bounce_context_t) :: bounce
        type(orbit_point_t) :: leg(2)
        type(vode_state_t) :: integrator(2)
        type(fortnum_status_t) :: ode_status
        real(dp), allocatable :: y(:)
        real(dp) :: width, t_event, y_start(2), sigma
        integer :: k, direction
        logical :: found

        bounce%bf => bf
        bounce%p => p
        bounce%s_star = s_star
        bounce%theta_mid = 0.5_dp*(t1 + t2)
        width = 0.5_dp*(t2 - t1)
        do k = 1, 2
            sigma = merge(1.0_dp, -1.0_dp, k == 1)
            call orbit_point(bf, p, s_star, bounce%theta_mid, sigma, leg(k), status)
            if (status /= ORBIT_OK) return
        end do
        status = ORBIT_NO_ROOT
        if (width <= 0 .or. leg(1)%theta_dot*leg(2)%theta_dot >= 0) return
        bounce%radial_scale = abs(leg(1)%s - leg(2)%s)
        if (bounce%radial_scale <= epsilon(1.0_dp)) return
        bounce%time_scale = 2/sum(abs(leg%theta_dot))
        y_start = (leg%s - s_star)/bounce%radial_scale
        tau = 0
        dzeta = 0
        ! Check each return against the independently located opposite branch.
        do k = 1, 2
            direction = -nint(sign(1.0_dp, leg(k)%theta_dot))
            call vode_init(integrator(k), 3, 0.0_dp, [y_start(k), 0.0_dp, 0.0_dp])
            integrator(k)%hmax = width/max(n_quad/4, 8)
            call vode_integrate_to(bounce_rhs, integrator(k), 512*width, 1e-11_dp, [1e-13_dp], &
                y, ode_status, event=bounce_section, event_dir=direction, &
                t_root=t_event, root_found=found, ctx=bounce)
            if (.not. status_ok(ode_status) .or. .not. found) return
            if (t_event <= 0 .or. abs(y(1) - y_start(3 - k)) > 1e-7_dp) return
            tau = tau + t_event*bounce%time_scale
            dzeta = dzeta + y(3)
        end do
        status = ORBIT_OK
    end subroutine trapped_return

    subroutine bounce_rhs(t, y, dydt, ctx)
        real(dp), intent(in) :: t, y(:)
        real(dp), intent(out) :: dydt(:)
        class(*), intent(in), optional :: ctx
        type(orbit_point_t) :: pt
        real(dp) :: s, b, b_s, b_t, g, i, g_s, i_s, iota, psi_prime, phi, phi_s, &
            dpsi_p, dh_theta, dp_theta_ds
        integer :: status

        associate (unused_time => t)
        end associate
        dydt = 0
        select type (ctx)
        type is (bounce_context_t)
            s = ctx%s_star + ctx%radial_scale*y(1)
            call orbit_state(ctx%bf, s, ctx%theta_mid + y(2), b, b_s, g, i, g_s, i_s, &
                iota, psi_prime, status, b_t=b_t)
            if (status /= ORBIT_OK) return
            call orbit_potential(ctx%bf, ctx%p, s, phi, phi_s)
            dpsi_p = orbit_flux_p(ctx%bf, ctx%s_star, s)
            call evaluate_at(ctx%p, ctx%p%mu, s, b, b_s, g, i, g_s, i_s, iota, psi_prime, &
                dpsi_p, phi_s, pt, dp_theta_ds)
            call orbit_energy_residual_jvp(dpsi_p, g, b, ctx%p%mass, ctx%p%charge, &
                ctx%p%mu, phi, ctx%p%energy, 0.0_dp, 0.0_dp, b_t, 0.0_dp, 0.0_dp, &
                0.0_dp, 0.0_dp, 0.0_dp, dh_theta)
            ! Hamilton's equation for P_theta at fixed P_zeta.
            dydt(1) = -ctx%time_scale*dh_theta/(ctx%p%charge*dp_theta_ds*ctx%radial_scale)
            dydt(2) = ctx%time_scale*pt%theta_dot
            dydt(3) = ctx%time_scale*pt%zeta_dot
        end select
    end subroutine bounce_rhs

    real(dp) function bounce_section(t, y, ctx) result(distance)
        real(dp), intent(in) :: t, y(:)
        class(*), intent(in), optional :: ctx
        associate (unused_time => t, has_context => present(ctx))
        end associate
        distance = y(2)
    end function bounce_section

end module milca_boozer_orbit
