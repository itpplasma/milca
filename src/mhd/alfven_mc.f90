!> Prescribed-mode Monte Carlo energy exchange and loss harness (P1h stage A3,
!! docs/alfven.md). Pushes guiding-centre markers in the canonical White-Chance
!! variables (s, theta, zeta, rho_par) with an axisymmetric Boozer equilibrium
!! and a prescribed shear-Alfven eigenmode
!!   phi(s, theta, zeta, t) = Re sum_a f_a(s) exp(i (m_a theta + N zeta - omega t)),
!!   alpha = A_par/B = Re sum_a ((iota m_a + N)/((G + iota I) omega)) f_a(s)
!!                     exp(i (m_a theta + N zeta - omega t)),
!! so E_par = -b.grad(phi) - dA_par/dt = 0 identically.
!! With canonical parallel gyroradius rho_par = m v_par/(Z e B) + alpha, the
!! symplectic 2-form is unperturbed and the Hamiltonian per unit charge is
!!   H(s, theta, zeta, rho_par, t) = (Z e/(2 m)) (rho_par - alpha)^2 B^2
!!                                   + (mu/(Z e)) B + phi.
!! For a single-frequency, single-N mode, H - (omega/N) P_zeta is an exact
!! invariant of the collisionless motion (P_zeta = rho_par G - psi_p).
!! Markers step in (sqrt(s) cos(theta), sqrt(s) sin(theta), zeta, rho_par),
!! which is regular on the axis. A marker is lost where it leaves the outermost
!! surface.
module milca_alfven_mc
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use fortnum_rng, only: rng_t, rng_seed, rng_split, rng_uniform
    use fortnum_status, only: fortnum_status_t
    use milca_boozer_file, only: boozer_file_t, boozer_iota
    use milca_boozer_orbit, only: orbit_state, orbit_flux_p, ORBIT_OK
    use milca_boozer_orbit_leaves, only: boozer_motion
    use milca_fow_drive, only: fow_mode_t, fow_species_t
    implicit none
    private
    public :: alfven_mc_mode_t, alfven_mc_options_t, alfven_mc_result_t, &
        alfven_mc_invariant, alfven_mc_push, alfven_mc_power, alfven_mc_pitch_kick, &
        alfven_mc_marker
    integer, parameter, public :: ALFVEN_MC_OK = 0, ALFVEN_MC_BAD_INPUT = 1, &
        ALFVEN_MC_LOST = 2

    real(dp), parameter :: pi = 4*atan(1.0_dp), twopi = 2*pi
    complex(dp), parameter :: iu = (0.0_dp, 1.0_dp)

    !> Shear-Alfven mode extending fow_mode_t with the radial derivative df_a/ds.
    !> Several modes at once: n_each and omega_each hold N and omega per
    !> harmonic a, n_tor and omega those of one of them. There is no invariant
    !> then, and only the nonlinear push is defined.
    type, abstract, extends(fow_mode_t) :: alfven_mc_mode_t
        integer, allocatable :: n_each(:)
        real(dp), allocatable :: omega_each(:)
    contains
        procedure(mode_eval_deriv_i), deferred :: eval_deriv
    end type

    abstract interface
        subroutine mode_eval_deriv_i(self, s, f, f_s)
            import :: alfven_mc_mode_t, dp
            class(alfven_mc_mode_t), intent(in) :: self
            real(dp), intent(in) :: s
            complex(dp), intent(out) :: f(:), f_s(:)
        end subroutine mode_eval_deriv_i
    end interface

    !> Times in s, 0 for the defaults of ten wave periods and averaging over the
    !> second half. Steps follow the fastest phase a marker sees.
    type :: alfven_mc_options_t
        integer :: n_particles = 4096
        !> Independent random shifts of the point set, for the standard error.
        integer :: n_batches = 16
        integer :: steps_per_cycle = 32
        real(dp) :: t_end = 0
        real(dp) :: t_avg_start = 0
        real(dp) :: amplitude = 1
        real(dp) :: nu_pitch = 0
        real(dp) :: s_min = 0, s_max = 1
        real(dp) :: u_max = 4.0_dp
        logical :: nonlinear = .true.
        integer(int64) :: seed = 123456789_int64
    end type

    !> Power to the species [W] with its standard error, the share of the ions
    !> that reached the outermost surface before t_end with its standard error,
    !> and the largest change of the invariant over the temperature at the start.
    type :: alfven_mc_result_t
        real(dp) :: power = 0, power_se = 0
        real(dp) :: lost_fraction = 0, lost_se = 0
        real(dp) :: max_invariant_drift = 0
    end type

    !> Equilibrium at one point, and phi and alpha with their derivatives
    !> (value, d/ds, d/dtheta, d/dzeta, d/dt) as complex amplitudes.
    type :: local_t
        real(dp) :: b = 0, b_s = 0, b_t = 0, g = 0, i = 0, g_s = 0, i_s = 0, iota = 0, psi_prime = 0
        complex(dp) :: phi(5) = 0, alp(5) = 0
    end type

    !> What a marker carries through a run.
    type :: push_t
        type(boozer_file_t), pointer :: bf => null()
        class(alfven_mc_mode_t), pointer :: mode => null()
        class(fow_species_t), pointer :: sp => null()
        real(dp) :: amplitude = 0, mass = 0, charge = 0
        logical :: nonlinear = .true.
        !> ln F0 at the start, to which the weight is normalised.
        real(dp) :: ln_f0 = 0
    end type

contains

    !> Equilibrium and mode at (s, theta, zeta, t). Not ok beyond the
    !> outermost surface.
    subroutine fields_at(p, s, theta, zeta, t, f, ok)
        type(push_t), intent(in) :: p
        real(dp), intent(in) :: s, theta, zeta, t
        type(local_t), intent(out) :: f
        logical, intent(out) :: ok
        real(dp), parameter :: ds = 1.0e-6_dp
        complex(dp), dimension(size(p%mode%m)) :: x, x_s
        complex(dp) :: val(5)
        real(dp) :: s_lo, s_hi, iota_s, denom, denom_s, k, coef, coef_s
        integer :: j, m, n, st
        real(dp) :: omega
        call orbit_state(p%bf, s, theta, f%b, f%b_s, f%g, f%i, f%g_s, f%i_s, f%iota, f%psi_prime, &
            st, b_t=f%b_t)
        ok = st == ORBIT_OK
        if (.not. ok) return
        if (p%amplitude == 0 .or. s < p%mode%s_lo .or. s > p%mode%s_hi) return
        s_lo = max(s, p%bf%axi%iota%x(1))
        s_hi = min(s_lo + ds, p%bf%axi%iota%x(size(p%bf%axi%iota%x)))
        s_lo = max(s_hi - 2*ds, p%bf%axi%iota%x(1))
        iota_s = 0
        if (s >= s_lo) iota_s = (boozer_iota(p%bf%axi, s_hi) - boozer_iota(p%bf%axi, s_lo)) &
            /(s_hi - s_lo)
        call p%mode%eval_deriv(s, x, x_s)
        denom = f%g + f%iota*f%i
        denom_s = f%g_s + iota_s*f%i + f%iota*f%i_s
        do j = 1, size(x)
            m = p%mode%m(j)
            n = p%mode%n_tor
            omega = p%mode%omega
            if (allocated(p%mode%n_each)) n = p%mode%n_each(j)
            if (allocated(p%mode%omega_each)) omega = p%mode%omega_each(j)
            val = p%amplitude*exp(iu*(m*theta + n*zeta - omega*t)) &
                *[x(j), x_s(j), iu*m*x(j), iu*n*x(j), -iu*omega*x(j)]
            k = f%iota*m + n
            coef = k/(denom*omega)
            coef_s = (iota_s*m - k*denom_s/denom)/(denom*omega)
            f%phi = f%phi + val
            f%alp = f%alp + coef*val
            f%alp(2) = f%alp(2) + coef_s*val(1)
        end do
    end subroutine fields_at

    !> White-Chance equations for z = (sqrt(s) cos(theta), sqrt(s) sin(theta),
    !> zeta, rho_par), the rate dw of the weight delta f/F0(start) and the
    !> power h_t = Z e dH/dt of the wave on the marker [W]. Nonlinear: the real
    !> perturbed orbit. Linear: the unperturbed orbit, dw and h_t complex
    !> amplitudes whose product 1/2 Re(conjg(w) h_t) is the mean over zeta.
    subroutine orbit_rhs(p, mu, t, z, dz, dw, h_t, ok)
        type(push_t), intent(in) :: p
        real(dp), intent(in) :: mu, t, z(4)
        real(dp), intent(out) :: dz(4)
        complex(dp), intent(out) :: dw, h_t
        logical, intent(out) :: ok
        type(local_t) :: f
        complex(dp) :: ds_pert, de
        real(dp) :: s, theta, rho, v_par, vb, fac, h_psi, h_th, h_z, s_dot, &
            theta_dot, zeta_dot, ek, n, n_s, tt, tt_s, lf_s, lf
        real(dp), dimension(2) :: wave, other1, other2, other3
        dz = 0; dw = 0; h_t = 0
        s = z(1)**2 + z(2)**2
        theta = atan2(z(2), z(1))
        call fields_at(p, s, theta, z(3), t, f, ok)
        if (.not. ok) return
        if (p%nonlinear) then
            f%phi = real(f%phi, dp)
            f%alp = real(f%alp, dp)
        end if
        rho = z(4)
        if (p%nonlinear) rho = rho - real(f%alp(1), dp)
        v_par = p%charge/p%mass*rho*f%b
        vb = v_par*f%b
        fac = p%charge/p%mass*rho**2*f%b + mu/p%charge
        h_psi = fac*f%b_s/f%psi_prime
        h_th = fac*f%b_t
        h_z = 0
        if (p%nonlinear) then
            h_psi = h_psi + real(f%phi(2) - vb*f%alp(2), dp)/f%psi_prime
            h_th = h_th + real(f%phi(3) - vb*f%alp(3), dp)
            h_z = real(f%phi(4) - vb*f%alp(4), dp)
        end if
        call boozer_motion(z(4), vb, h_psi, h_th, h_z, f%iota, f%g, f%i, f%g_s, f%i_s, &
            f%psi_prime, s_dot, theta_dot, zeta_dot, dz(4))
        s_dot = s_dot/f%psi_prime
        dz(:3) = [s_dot*z(1)/(2*s + tiny(1.0_dp)) - z(2)*theta_dot, &
            s_dot*z(2)/(2*s + tiny(1.0_dp)) + z(1)*theta_dot, zeta_dot]
        h_t = p%charge*(f%phi(5) - vb*f%alp(5))
        if (.not. associated(p%sp)) return
        call p%sp%profile(s, n, n_s, tt, tt_s)
        ek = 0.5_dp*p%mass*v_par**2 + mu*f%b
        lf = log(n) - 1.5_dp*log(tt) - ek/tt
        lf_s = n_s/n + (ek/tt - 1.5_dp)*tt_s/tt
        ! F0 is a function of position and kinetic energy. Its relaxation by the
        ! unperturbed drift is left out, as in (24) of docs/alfven.md.
        ds_pert = f%phi(3) - vb*f%alp(3)
        de = f%phi(4) - vb*f%alp(4)
        ! the motion is linear in H, real and imaginary part of the wave
        call boozer_motion(z(4), 0.0_dp, 0.0_dp, [real(ds_pert, dp), aimag(ds_pert)], &
            [real(de, dp), aimag(de)], f%iota, f%g, f%i, f%g_s, f%i_s, f%psi_prime, &
            wave, other1, other2, other3)
        ds_pert = cmplx(wave(1), wave(2), dp)/f%psi_prime
        if (p%nonlinear) then
            de = h_t - p%charge*(f%phi(5) + s_dot*f%phi(2) + theta_dot*f%phi(3) &
                + zeta_dot*f%phi(4))
            dw = -ds_pert*lf_s + de/tt
        else
            ! -Z e dphi/dt by parts: the part Z e phi dF0/dE of delta f is in
            ! quadrature with h_t and exchanges no energy.
            dw = -ds_pert*lf_s + h_t/tt + p%charge*f%phi(1)*s_dot*(lf_s/tt - tt_s/tt**2)
        end if
        dw = dw*exp(lf - p%ln_f0)
    end subroutine orbit_rhs

    !> One RK4 step of size dt, ended where the marker leaves the outermost
    !> surface: the step is bisected down to 1e-6 dt.
    subroutine step(p, mu, t, dt, z, w, lost)
        type(push_t), intent(in) :: p
        real(dp), intent(in) :: mu, dt
        real(dp), intent(inout) :: t, z(4)
        complex(dp), intent(inout) :: w
        logical, intent(out) :: lost
        real(dp) :: h, left, k(4, 4), zn(4)
        complex(dp) :: q(4), e
        logical :: ok
        h = dt
        left = dt
        lost = .false.
        do while (left > 1.0e-7_dp*dt)
            h = min(h, left)
            call orbit_rhs(p, mu, t, z, k(:, 1), q(1), e, ok)
            if (ok) call orbit_rhs(p, mu, t + h/2, z + h/2*k(:, 1), k(:, 2), q(2), e, ok)
            if (ok) call orbit_rhs(p, mu, t + h/2, z + h/2*k(:, 2), k(:, 3), q(3), e, ok)
            if (ok) call orbit_rhs(p, mu, t + h, z + h*k(:, 3), k(:, 4), q(4), e, ok)
            if (ok) then
                zn = z + h/6*(k(:, 1) + 2*k(:, 2) + 2*k(:, 3) + k(:, 4))
                ok = zn(1)**2 + zn(2)**2 <= p%bf%axi%iota%x(size(p%bf%axi%iota%x))
            end if
            if (ok) then
                z = zn
                w = w + h/6*(q(1) + 2*q(2) + 2*q(3) + q(4))
                t = t + h
                left = left - h
            else
                h = h/2
                if (h < 1.0e-6_dp*dt) then
                    lost = .true.
                    return
                end if
            end if
        end do
    end subroutine step

    !> Energy E = Z e H and the invariant E - (omega/N) Z e P_zeta [J] of a
    !> marker y = (s, theta, zeta, rho_par) in a mode of one frequency and one N.
    subroutine alfven_mc_invariant(bf, mode, amplitude, mass, charge, mu, t, y, &
            energy, inv, status)
        type(boozer_file_t), target, intent(in) :: bf
        class(alfven_mc_mode_t), target, intent(in) :: mode
        real(dp), intent(in) :: amplitude, mass, charge, mu, t, y(4)
        real(dp), intent(out) :: energy, inv
        integer, intent(out) :: status
        type(push_t) :: p
        type(local_t) :: f
        logical :: ok
        energy = 0; inv = 0
        status = ALFVEN_MC_LOST
        p%bf => bf; p%mode => mode; p%amplitude = amplitude
        call fields_at(p, y(1), y(2), y(3), t, f, ok)
        if (.not. ok) return
        energy = 0.5_dp*charge**2/mass*(y(4) - real(f%alp(1), dp))**2*f%b**2 + mu*f%b &
            + charge*real(f%phi(1), dp)
        inv = energy
        if (mode%n_tor /= 0) inv = energy - charge*mode%omega/mode%n_tor*(y(4)*f%g &
            - orbit_flux_p(bf, 0.0_dp, y(1)))
        status = ALFVEN_MC_OK
    end subroutine alfven_mc_invariant

    !> Push one marker y = (s, theta, zeta, rho_par) over n_steps of size dt,
    !> with pitch-angle scattering for nu_pitch > 0. max_drift is the largest
    !> change of the invariant relative to the initial energy (collisionless).
    subroutine alfven_mc_push(bf, mode, amplitude, mass, charge, mu, y, t0, dt, n_steps, &
            nu_pitch, rng, max_drift, lost, status)
        type(boozer_file_t), target, intent(in) :: bf
        class(alfven_mc_mode_t), target, intent(in) :: mode
        real(dp), intent(in) :: amplitude, mass, charge, t0, dt, nu_pitch
        real(dp), intent(inout) :: mu, y(4)
        integer, intent(in) :: n_steps
        type(rng_t), intent(inout) :: rng
        real(dp), intent(out) :: max_drift
        logical, intent(out) :: lost
        integer, intent(out) :: status
        type(push_t) :: p
        real(dp) :: z(4), t, e0, c0, e1, c1
        complex(dp) :: w
        integer :: k
        max_drift = 0
        call alfven_mc_invariant(bf, mode, amplitude, mass, charge, mu, t0, y, e0, c0, status)
        lost = status /= ALFVEN_MC_OK
        if (lost) return
        p%bf => bf; p%mode => mode
        p%amplitude = amplitude; p%mass = mass; p%charge = charge
        z = [sqrt(y(1))*cos(y(2)), sqrt(y(1))*sin(y(2)), y(3), y(4)]
        t = t0
        w = 0
        do k = 1, n_steps
            call step(p, mu, t, dt, z, w, lost)
            if (nu_pitch > 0 .and. .not. lost) call kick(p, nu_pitch*dt, t, mu, z, rng)
            ! theta stays continuous over full turns.
            y(2) = y(2) + modulo(atan2(z(2), z(1)) - y(2) + pi, twopi) - pi
            y([1, 3, 4]) = [z(1)**2 + z(2)**2, z(3), z(4)]
            if (lost) return
            if (nu_pitch > 0) cycle
            call alfven_mc_invariant(bf, mode, amplitude, mass, charge, mu, t, y, e1, c1, status)
            max_drift = max(max_drift, abs(c1 - c0)/abs(e0))
        end do
    end subroutine alfven_mc_push

    !> Follow y = (s, theta, zeta, rho_par) of species sp from t = 0 to t_end.
    !> w is delta f/F0(start) and work [J] the energy the wave gives to it,
    !> int w Z e dH/dt dt: the complex amplitude w and the mean over zeta
    !> (linear, one mode), or the real ones on the perturbed orbit (nonlinear).
    subroutine alfven_mc_marker(bf, mode, sp, amplitude, nonlinear, mu, y, t_end, n_steps, w, &
            work, lost)
        type(boozer_file_t), target, intent(in) :: bf
        class(alfven_mc_mode_t), target, intent(in) :: mode
        class(fow_species_t), target, intent(in) :: sp
        real(dp), intent(in) :: amplitude, mu, y(4), t_end
        logical, intent(in) :: nonlinear
        integer, intent(in) :: n_steps
        complex(dp), intent(out) :: w
        real(dp), intent(out) :: work
        logical, intent(out) :: lost
        type(push_t) :: p
        type(local_t) :: f
        complex(dp) :: dw, h_t
        real(dp) :: z(4), dz(4), t, dt, alp
        integer :: k
        logical :: ok
        w = 0; work = 0
        p%bf => bf; p%mode => mode; p%sp => sp
        p%amplitude = amplitude; p%mass = sp%mass; p%charge = sp%charge
        p%nonlinear = nonlinear
        call fields_at(p, y(1), y(2), y(3), 0.0_dp, f, ok)
        lost = .not. ok
        if (lost) return
        alp = 0
        if (nonlinear) alp = real(f%alp(1), dp)
        p%ln_f0 = ln_maxwellian(sp, y(1), &
            0.5_dp*sp%charge**2/sp%mass*(y(4) - alp)**2*f%b**2 + mu*f%b)
        z = [sqrt(y(1))*cos(y(2)), sqrt(y(1))*sin(y(2)), y(3), y(4)]
        t = 0
        dt = t_end/n_steps
        do k = 1, n_steps
            call step(p, mu, t, dt, z, w, lost)
            if (lost) return
            call orbit_rhs(p, mu, t, z, dz, dw, h_t, ok)
            ! Trapezoidal rule, w = 0 at the start.
            work = work + dt*merge(1.0_dp, 0.5_dp, nonlinear)*real(conjg(w)*h_t, dp) &
                *merge(0.5_dp, 1.0_dp, k == n_steps)
        end do
    end subroutine alfven_mc_marker

    !> ln(n T^(-3/2) exp(-E/T)) at s: ln F0 up to a constant.
    real(dp) function ln_maxwellian(sp, s, energy) result(ln_f)
        class(fow_species_t), intent(in) :: sp
        real(dp), intent(in) :: s, energy
        real(dp) :: n, n_s, tt, tt_s
        call sp%profile(s, n, n_s, tt, tt_s)
        ln_f = log(n) - 1.5_dp*log(tt) - energy/tt
    end function ln_maxwellian

    !> Pitch-angle scattering of one marker at its place and kinetic energy.
    subroutine kick(p, nu_dt, t, mu, z, rng)
        type(push_t), intent(in) :: p
        real(dp), intent(in) :: nu_dt, t
        real(dp), intent(inout) :: mu, z(4)
        type(rng_t), intent(inout) :: rng
        type(local_t) :: f
        real(dp) :: alp, v_par, v, xi
        logical :: ok
        call fields_at(p, z(1)**2 + z(2)**2, atan2(z(2), z(1)), z(3), t, f, ok)
        if (.not. ok) return
        alp = 0
        if (p%nonlinear) alp = real(f%alp(1), dp)
        v_par = p%charge/p%mass*(z(4) - alp)*f%b
        v = sqrt(v_par**2 + 2*mu*f%b/p%mass)
        if (v == 0) return
        xi = v_par/v
        call alfven_mc_pitch_kick(xi, nu_dt, rng)
        mu = 0.5_dp*p%mass*v**2*(1 - xi**2)/f%b
        z(4) = p%mass*v*xi/(p%charge*f%b) + alp
    end subroutine kick

    !> One step nu dt of the Lorentz operator (nu/2) d/dxi (1 - xi^2) d/dxi:
    !> Boozer and Kuo-Petravic's binary step (Phys. Fluids 24, 851 (1981)).
    subroutine alfven_mc_pitch_kick(xi, nu_dt, rng)
        real(dp), intent(inout) :: xi
        real(dp), intent(in) :: nu_dt
        type(rng_t), intent(inout) :: rng
        real(dp) :: x
        call rng_uniform(rng, x)
        xi = xi*(1 - nu_dt) + sign(sqrt(max(0.0_dp, 1 - xi**2)*nu_dt), x - 0.5_dp)
        xi = max(-1.0_dp, min(1.0_dp, xi))
    end subroutine alfven_mc_pitch_kick

    !> Power of the mode on a Maxwellian species and its losses, from markers in
    !> (s, theta, u = v/v_th, pitch, zeta) on a randomly shifted Kronecker
    !> sequence. The power is the mean over [t_avg_start, t_end] with the weight
    !> sin^2, over the ions that stay inside the outermost surface.
    subroutine alfven_mc_power(bf, mode, sp, opt, res, status)
        type(boozer_file_t), target, intent(in) :: bf
        class(alfven_mc_mode_t), target, intent(in) :: mode
        class(fow_species_t), target, intent(in) :: sp
        type(alfven_mc_options_t), intent(in) :: opt
        type(alfven_mc_result_t), intent(out) :: res
        integer, intent(out) :: status
        real(dp) :: t_end, t_avg, max_drift, shift(5, opt%n_batches), step5(5), root, rate_wave, &
            omega_max
        real(dp), dimension(opt%n_batches) :: power, lost, ions, share
        type(rng_t) :: rng
        type(fortnum_status_t) :: st_rng
        integer :: j, k, per, n_max
        status = ALFVEN_MC_BAD_INPUT
        if (opt%n_batches < 2 .or. opt%n_particles < opt%n_batches .or. opt%steps_per_cycle < 4 &
            .or. mode%omega == 0 .or. opt%s_max <= opt%s_min .or. opt%s_min < 0) return
        if (.not. opt%nonlinear .and. (allocated(mode%n_each) .or. &
            allocated(mode%omega_each))) return
        if (sp%mass <= 0 .or. sp%charge == 0) return
        if (opt%s_max > bf%axi%iota%x(size(bf%axi%iota%x))) return
        t_end = opt%t_end
        if (t_end <= 0) t_end = 10*twopi/abs(mode%omega)
        t_avg = opt%t_avg_start
        if (t_avg <= 0 .or. t_avg >= t_end) t_avg = 0.5_dp*t_end
        ! Steps root^-k with root^6 = root + 1 (generalised golden ratio).
        root = 1.1_dp
        do k = 1, 60
            root = (1 + root)**(1/6.0_dp)
        end do
        step5 = [(root**(-k), k=1, 5)]
        call rng_seed(rng, opt%seed, st_rng)
        do j = 1, opt%n_batches
            do k = 1, 5
                call rng_uniform(rng, shift(k, j))
            end do
        end do
        per = opt%n_particles/opt%n_batches
        rate_wave = 0
        n_max = abs(mode%n_tor)
        omega_max = abs(mode%omega)
        if (allocated(mode%n_each)) n_max = max(n_max, maxval(abs(mode%n_each)))
        if (allocated(mode%omega_each)) omega_max = max(omega_max, maxval(abs(mode%omega_each)))
        if (opt%nonlinear) rate_wave = drift_rate()
        power = 0; lost = 0; ions = 0; max_drift = 0
        !$omp parallel do collapse(2) schedule(dynamic, 8) default(shared) &
        !$omp reduction(+:power, lost, ions) reduction(max:max_drift)
        do j = 1, opt%n_batches
            do k = 1, per
                call run_marker(modulo(shift(:, j) + k*step5, 1.0_dp), &
                    (j - 1)*int(per, int64) + k, &
                    power(j), lost(j), ions(j), max_drift)
            end do
        end do
        !$omp end parallel do
        power = power/per
        share = lost/ions
        res%power = sum(power)/opt%n_batches
        res%power_se = std_error(power)
        res%lost_fraction = sum(share)/opt%n_batches
        res%lost_se = std_error(share)
        res%max_invariant_drift = max_drift
        status = ALFVEN_MC_OK
    contains
        subroutine run_marker(x, stream, power_sum, lost_sum, ion_sum, drift)
            real(dp), intent(in) :: x(5)
            integer(int64), intent(in) :: stream
            real(dp), intent(inout) :: power_sum, lost_sum, ion_sum, drift
            type(push_t) :: p
            type(local_t) :: f
            real(dp) :: s, theta, u, xi, v, z(4), y(4), mu, n, n_s, tt, tt_s, vth, weight, rate, &
                t, dt, win, win_sum, acc, e0, c0, e1, c1, dz(4)
            complex(dp) :: w, dw, h_t
            type(rng_t) :: rng_m
            type(fortnum_status_t) :: st_m
            integer :: n_steps, i, st
            logical :: ok, gone
            p%bf => bf; p%mode => mode; p%sp => sp
            p%amplitude = opt%amplitude; p%mass = sp%mass; p%charge = sp%charge
            p%nonlinear = opt%nonlinear
            call rng_split(rng, stream, rng_m, st_m)
            s = opt%s_min + (opt%s_max - opt%s_min)*x(1)
            theta = twopi*x(2)
            u = opt%u_max*x(3)
            xi = 2*x(4) - 1
            call fields_at(p, s, theta, twopi*x(5), 0.0_dp, f, ok)
            if (.not. ok) return
            call sp%profile(s, n, n_s, tt, tt_s)
            if (n <= 0 .or. tt <= 0) return
            vth = sqrt(2*tt/sp%mass)
            v = u*vth
            mu = 0.5_dp*sp%mass*v**2*(1 - xi**2)/f%b
            z = [sqrt(s)*cos(theta), sqrt(s)*sin(theta), twopi*x(5), sp%mass*v*xi/(sp%charge*f%b)]
            p%ln_f0 = ln_maxwellian(sp, s, u**2*tt)
            ! d^3x d^3v of the guiding centre: |psi'| D/B^2 per ds dtheta dzeta.
            weight = (opt%s_max - opt%s_min)*twopi**2*abs(f%psi_prime*(f%g + f%iota*f%i &
                + z(4)*(f%g*f%i_s - f%i*f%g_s)/f%psi_prime))/f%b**2 &
                *n*opt%u_max*4/sqrt(pi)*u**2*exp(-u**2)
            if (opt%nonlinear) z(4) = z(4) + real(f%alp(1), dp)
            ion_sum = ion_sum + weight
            rate = max(omega_max, v*abs(f%b/f%g)*(abs(f%iota)*(maxval(abs(mode%m)) + 1) &
                + n_max) + rate_wave)
            n_steps = max(16, ceiling(t_end*rate/twopi*opt%steps_per_cycle))
            dt = t_end/n_steps
            if (opt%nonlinear .and. opt%nu_pitch == 0) then
                y = [s, theta, z(3), z(4)]
                call alfven_mc_invariant(bf, mode, opt%amplitude, sp%mass, sp%charge, mu, 0.0_dp, &
                    y, e0, c0, st)
            end if
            t = 0; w = 0; acc = 0; win_sum = 0
            do i = 1, n_steps
                call step(p, mu, t, dt, z, w, gone)
                if (gone) then
                    lost_sum = lost_sum + weight
                    return
                end if
                if (opt%nu_pitch > 0) call kick(p, opt%nu_pitch*dt, t, mu, z, rng_m)
                if (t <= t_avg) cycle
                call orbit_rhs(p, mu, t, z, dz, dw, h_t, ok)
                win = sin(pi*(t - t_avg)/(t_end - t_avg))**2
                win_sum = win_sum + win
                acc = acc + win*real(conjg(w)*h_t, dp)*merge(1.0_dp, 0.5_dp, opt%nonlinear)
            end do
            power_sum = power_sum + weight*acc/win_sum
            if (opt%nonlinear .and. opt%nu_pitch == 0) then
                y = [z(1)**2 + z(2)**2, atan2(z(2), z(1)), z(3), z(4)]
                call alfven_mc_invariant(bf, mode, opt%amplitude, sp%mass, sp%charge, mu, t, y, &
                    e1, c1, st)
                drift = max(drift, abs(c1 - c0)/tt)
            end if
        end subroutine run_marker

        !> Largest rate of the phase of the mode by its own E x B drift [rad/s].
        real(dp) function drift_rate() result(rate)
            complex(dp), dimension(size(mode%m)) :: f, f_s
            integer :: i
            rate = 0
            do i = 1, 99
                if (0.01_dp*i < mode%s_lo .or. 0.01_dp*i > mode%s_hi) cycle
                call mode%eval_deriv(0.01_dp*i, f, f_s)
                rate = max(rate, sum(abs(f_s) + abs(mode%m*f)))
            end do
            rate = rate*opt%amplitude/abs(bf%axi%psi_prime)*(maxval(abs(mode%m)) + 1)
        end function drift_rate

        pure real(dp) function std_error(a) result(se)
            real(dp), intent(in) :: a(:)
            se = sqrt(sum((a - sum(a)/size(a))**2)/(size(a)*(size(a) - 1.0_dp)))
        end function std_error
    end subroutine alfven_mc_power
end module milca_alfven_mc
