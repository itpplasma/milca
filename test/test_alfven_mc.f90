!> Prescribed-mode Monte Carlo (P1h stage A3, milca_alfven_mc) on a circular
!! tokamak field B = B0 (1 - eps0 sqrt(s) cos theta) with one shear-Alfven mode:
!! 1. Pitch kicks: <xi> and <P2(xi)> decay as exp(-nu t) and exp(-3 nu t), the
!!    eigenvalues of the Lorentz operator, and the kinetic energy stays.
!! 2. The invariant E - (omega/N) Z e P_zeta of the perturbed motion, and orbits
!!    through the axis: a file from s = 0.2 outwards against one from s = 0.001.
!! 3. Prompt losses against the closed orbits of milca_fow_drive.
!! 4. A resonant marker: delta f and work against the orbit harmonics H_l, S_l.
!! 5. Wave trapping: width and period of the island against the pendulum
!!    solution from H_l and dR_l/dP_zeta.
!! 6. Two waves: markers pass from one island to the other only on overlap.
!! 7. Linear power against the action-angle integral of milca_fow_drive, and
!!    its invariance under (Z e, B) -> (-Z e, -B), which leaves every path as
!!    it is but exchanges the signs of v_par. Trapped orbits counted by that
!!    sign miss those about a stagnation point and fail it.
!! 8. Losses in a large wave do not depend on the time step.
!! With arguments the table of docs/alfven.md instead: test_alfven_mc T_KEV MARKERS PERIODS SEED,
!! or T_KEV points POINTS SPEEDS HARMONICS, or T_KEV surfaces SURFACES PITCHES SPEEDS HARMONICS.
module test_alfven_mc_types
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_fow_drive, only: fow_species_t
    use milca_alfven_mc, only: alfven_mc_mode_t
    implicit none

    type, extends(alfven_mc_mode_t) :: smooth_mode_t
        real(dp) :: phi0 = 1.0_dp
    contains
        procedure :: eval => smooth_eval
        procedure :: eval_deriv => smooth_eval_deriv
    end type

    type, extends(fow_species_t) :: exp_species_t
        real(dp) :: n0 = 1.0e18_dp, kappa = 2.0_dp, temperature = 0
    contains
        procedure :: profile => exp_profile
    end type
contains
    subroutine smooth_eval(self, s, f)
        class(smooth_mode_t), intent(in) :: self
        real(dp), intent(in) :: s
        complex(dp), intent(out) :: f(:)
        f = self%phi0*s*(1 - s)
    end subroutine smooth_eval

    subroutine smooth_eval_deriv(self, s, f, f_s)
        class(smooth_mode_t), intent(in) :: self
        real(dp), intent(in) :: s
        complex(dp), intent(out) :: f(:), f_s(:)
        f = self%phi0*s*(1 - s)
        f_s = self%phi0*(1 - 2*s)
    end subroutine smooth_eval_deriv

    subroutine exp_profile(self, s, n, n_s, t, t_s)
        class(exp_species_t), intent(in) :: self
        real(dp), intent(in) :: s
        real(dp), intent(out) :: n, n_s, t, t_s
        n = self%n0*exp(-self%kappa*s)
        n_s = -self%kappa*n
        t = self%temperature
        t_s = 0
    end subroutine exp_profile
end module test_alfven_mc_types

program test_alfven_mc
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use test_alfven_mc_types, only: smooth_mode_t, exp_species_t
    use fortnum_quadrature, only: gauss_legendre_ab
    use fortnum_rng, only: rng_t, rng_seed, rng_uniform
    use fortnum_status, only: fortnum_status_t
    use milca_boozer_file, only: boozer_file_t, load_boozer_file, BOOZER_OK
    use milca_boozer_orbit, only: orbit_state, orbit_flux_p, ORBIT_OK
    use milca_fow_drive, only: fow_orbit, fow_orbit_t, fow_power_surface, fow_power_points, FOW_OK, FOW_LOST, FOW_TRAPPED, &
        FOW_LABEL_POSITION
    use milca_alfven_mc, only: alfven_mc_options_t, alfven_mc_result_t, alfven_mc_push, &
        alfven_mc_power, alfven_mc_pitch_kick, alfven_mc_marker, ALFVEN_MC_OK
    implicit none
    real(dp), parameter :: pi = 4*atan(1.0_dp), twopi = 2*pi
    real(dp), parameter :: r0 = 3.0_dp, a = 0.5_dp, b0 = 2.0_dp, iota0 = 0.4_dp, eps0 = 0.15_dp
    real(dp), parameter :: mp = 1.67262192e-27_dp, qe = 1.602176634e-19_dp, s_in = 0.001_dp
    type(boozer_file_t) :: bf, bf_hollow, bf_flipped
    type(smooth_mode_t) :: mode
    type(exp_species_t) :: sp
    integer :: failures = 0

    call build_field(bf, s_in, 1.0_dp)
    call build_field(bf_hollow, 0.2_dp, 1.0_dp)
    call build_field(bf_flipped, s_in, -1.0_dp)
    mode%m = [3]
    mode%n_tor = -1
    mode%omega = 1.5e5_dp
    sp%mass = 2*mp
    sp%charge = qe
    sp%kappa = 2.5_dp
    sp%temperature = 20.0e3_dp*qe

    if (command_argument_count() > 0) then
        call table()
        stop
    end if
    call test_collisions()
    call test_invariant()
    call test_axis()
    call test_prompt_losses()
    call test_start()
    call test_resonance(0.2_dp, -1.0_dp, 2, 'passing')
    call test_resonance(0.95_dp, -1.0_dp, 1, 'trapped')
    call test_overlap()
    call test_power()
    call test_wave_losses()
    if (failures > 0) error stop 'FAIL'
    print '(a)', 'PASS alfven_mc'
contains

    subroutine check(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (ok) return
        print '(2a)', 'FAIL: ', what
        failures = failures + 1
    end subroutine check

    !> Surfaces s_first, 0.05 k up to s = 1. direction = -1 reverses the field.
    subroutine build_field(field, s_first, direction)
        type(boozer_file_t), intent(out) :: field
        real(dp), intent(in) :: s_first, direction
        character(*), parameter :: name = 'test_alfven_mc_boozer.bc'
        real(dp), parameter :: mu0 = 4.0e-7_dp*pi
        real(dp) :: s
        integer :: u, j, first, st
        first = floor(s_first/0.05_dp + 1e-6_dp)
        open (newunit=u, file=name, status='replace', action='write')
        write (u, '(a)') 'CC circular test field'
        write (u, '(a)') ' m0b n0b nsurf nper flux/[Tm^2] a/[m] R/[m]'
        write (u, '(4i6,3es24.16)') 1, 0, 21 - first, 1, direction*b0*pi*a**2, a, r0
        do j = first, 20
            s = max(s_first, 0.05_dp*j)
            write (u, '(a)') ' s iota curr_pol/nper curr_tor pprime sqrt g(0,0)'
            write (u, '(a)') ' [A] [A] dp/ds,[Pa] (dV/ds)/nper'
            write (u, '(6es24.16)') s, iota0, direction*twopi*b0*r0/mu0, 0.0_dp, 0.0_dp, 0.0_dp
            write (u, '(a)') ' m n r/[m] z/[m] (phib-phi)*nper/twopi bmn/[T]'
            write (u, '(2i5,4es24.16)') 0, 0, r0, 0.0_dp, 0.0_dp, b0
            write (u, '(2i5,4es24.16)') 1, 0, a*sqrt(s), a*sqrt(s), 0.0_dp, -b0*eps0*sqrt(s)
        end do
        close (u)
        call load_boozer_file(name, field, st)
        open (newunit=u, file=name, status='old')
        close (u, status='delete')
        if (st /= BOOZER_OK) error stop 'field file does not load'
    end subroutine build_field

    real(dp) function b_mid(s) result(b)
        real(dp), intent(in) :: s
        b = b0*(1 - eps0*sqrt(s))
    end function b_mid

    !> G of the loaded field (its sign follows the chart of the file).
    real(dp) function g_cov() result(g)
        real(dp) :: b, b_s, i, g_s, i_s, iota, psi_prime
        integer :: st
        call orbit_state(bf, 0.5_dp, 0.0_dp, b, b_s, g, i, g_s, i_s, iota, psi_prime, st)
        if (st /= ORBIT_OK) error stop 'orbit_state'
    end function g_cov

    !> y = (s, theta, zeta, rho_par) of energy [J], lambda0 and sign of v_par at
    !> theta = 0, and its magnetic moment.
    subroutine start(s, zeta, energy, lambda0, sigma, y, mu)
        real(dp), intent(in) :: s, zeta, energy, lambda0, sigma
        real(dp), intent(out) :: y(4), mu
        mu = lambda0*energy/b_mid(s)
        y = [s, 0.0_dp, zeta, sigma*sqrt(2*sp%mass*energy*(1 - lambda0))/(sp%charge*b_mid(s))]
    end subroutine start

    subroutine test_collisions()
        integer, parameter :: n = 20000, steps = 100
        real(dp), parameter :: nu_dt = 2.0e-3_dp, xi0 = 0.8_dp
        real(dp) :: xi, m1, m2, m1_ex, m2_ex, y(4), mu, e1, drift
        type(rng_t) :: rng
        type(fortnum_status_t) :: st_rng
        logical :: lost
        integer :: j, k, st
        call rng_seed(rng, 42_int64, st_rng)
        m1 = 0; m2 = 0
        do j = 1, n
            xi = xi0
            do k = 1, steps
                call alfven_mc_pitch_kick(xi, nu_dt, rng)
            end do
            m1 = m1 + xi/n
            m2 = m2 + (1.5_dp*xi**2 - 0.5_dp)/n
        end do
        m1_ex = xi0*exp(-nu_dt*steps)
        m2_ex = (1.5_dp*xi0**2 - 0.5_dp)*exp(-3*nu_dt*steps)
        print '(a,4f9.5)', 'pitch moments, exact: ', m1, m2, m1_ex, m2_ex
        ! The spreads of xi and P2 are at most 0.35 and 0.4: 4 standard errors.
        call check(abs(m1 - m1_ex) < 1.0e-2_dp, 'first pitch moment')
        call check(abs(m2 - m2_ex) < 1.2e-2_dp, 'second pitch moment')
        call start(0.45_dp, 0.0_dp, 20.0e3_dp*qe, 0.64_dp, 1.0_dp, y, mu)
        call alfven_mc_push(bf, mode, 0.0_dp, sp%mass, sp%charge, mu, y, 0.0_dp, 2.0e-8_dp, 200, &
            1.0e3_dp, rng, drift, lost, st)
        e1 = 0.5_dp*sp%charge**2/sp%mass*(y(4)*b0*(1 - eps0*sqrt(y(1))*cos(y(2))))**2 &
            + mu*b0*(1 - eps0*sqrt(y(1))*cos(y(2)))
        call check(st == ALFVEN_MC_OK .and. .not. lost, 'collisional marker stays')
        call check(abs(e1/(20.0e3_dp*qe) - 1) < 1.0e-8_dp, 'collisions keep the energy')
    end subroutine test_collisions

    subroutine test_invariant()
        real(dp) :: y(4), mu, drift(2)
        type(rng_t) :: rng
        logical :: lost
        integer :: j, st
        do j = 1, 2
            call start(0.45_dp, 0.3_dp, 20.0e3_dp*qe, merge(0.28_dp, 0.96_dp, j == 1), 1.0_dp, &
                y, mu)
            call alfven_mc_push(bf, mode, 2.0e3_dp, sp%mass, sp%charge, mu, y, 0.0_dp, &
                twopi/mode%omega/2000, 1000, 0.0_dp, rng, drift(j), lost, st)
            call check(st == ALFVEN_MC_OK .and. .not. lost, 'marker in the wave stays')
        end do
        print '(a,2es11.3)', 'invariant, passing and trapped: ', drift
        call check(maxval(drift) < 1.0e-9_dp, 'invariant of the perturbed motion')
    end subroutine test_invariant

    !> The field is exactly b_1 ~ sqrt(s), so the continuation inside s = 0.2
    !> gives the same orbit as the file that resolves the axis.
    subroutine test_axis()
        real(dp) :: y(4, 2), mu, drift, s_low
        type(rng_t) :: rng
        logical :: lost
        integer :: j, k, st
        s_low = 1
        do j = 1, 2
            call start(0.2_dp, 0.0_dp, 20.0e3_dp*qe, 0.5_dp, -1.0_dp, y(:, j), mu)
        end do
        do k = 1, 200
            call alfven_mc_push(bf, mode, 5.0e2_dp, sp%mass, sp%charge, mu, y(:, 1), &
                (k - 1)*1.0e-6_dp, 1.0e-7_dp, 10, 0.0_dp, rng, drift, lost, st)
            call check(.not. lost, 'marker near the axis stays')
            s_low = min(s_low, y(1, 1))
            call alfven_mc_push(bf_hollow, mode, 5.0e2_dp, sp%mass, sp%charge, mu, y(:, 2), &
                (k - 1)*1.0e-6_dp, 1.0e-7_dp, 10, 0.0_dp, rng, drift, lost, st)
            call check(.not. lost, 'marker inside the innermost surface stays')
        end do
        print '(a,f8.4,es11.3)', 'smallest s, difference of the two files: ', s_low, &
            maxval(abs(y(:, 1) - y(:, 2)))
        call check(s_low < 0.1_dp, 'the orbit enters the continued region')
        call check(maxval(abs(y(:, 1) - y(:, 2))) < 1.0e-7_dp, 'field inside the innermost surface')
    end subroutine test_axis

    !> Each orbit of a scan in (s, energy, pitch) is lost or closed in both codes.
    subroutine test_prompt_losses()
        integer, parameter :: n = 600
        type(fow_orbit_t) :: orbit
        type(rng_t) :: rng
        type(fortnum_status_t) :: st_rng
        complex(dp) :: none(0)
        real(dp) :: x(3), y(4), mu, energy, sigma, drift, t_end, dt
        logical :: lost
        integer :: j, k, st, n_lost, n_closed, n_differ
        call rng_seed(rng, 7_int64, st_rng)
        n_lost = 0; n_closed = 0; n_differ = 0
        do j = 1, n
            do k = 1, 3
                call rng_uniform(rng, x(k))
            end do
            sigma = merge(1.0_dp, -1.0_dp, modulo(j, 2) == 0)
            x(1) = 0.05_dp + 0.9_dp*x(1)
            energy = (5 + 195*x(2))*1.0e3_dp*qe
            call fow_orbit(bf, mode, sp%mass, sp%charge, energy, x(3)*energy/b_mid(x(1)), x(1), &
                0.0_dp, sigma, [integer ::], orbit, none, st)
            call start(x(1), 0.0_dp, energy, x(3), sigma, y, mu)
            dt = twopi*r0/sqrt(2*energy/sp%mass)/40
            t_end = 400*dt
            if (st == FOW_OK) t_end = 1.2_dp*orbit%tau
            call alfven_mc_push(bf, mode, 0.0_dp, sp%mass, sp%charge, mu, y, 0.0_dp, dt, &
                ceiling(t_end/dt), 0.0_dp, rng, drift, lost, k)
            if (lost) n_lost = n_lost + 1
            if (.not. lost) n_closed = n_closed + 1
            if (lost .neqv. st == FOW_LOST) n_differ = n_differ + 1
        end do
        print '(a,3i5)', 'orbits lost, closed, judged differently: ', n_lost, n_closed, n_differ
        call check(min(n_lost, n_closed) > 50, 'the scan has lost and closed orbits')
        ! An orbit within a step error of the wall may differ.
        call check(n_differ <= 1, 'prompt losses agree with the closed orbits')
    end subroutine test_prompt_losses

    !> The period does not depend on where on a banana the orbit starts, also next
    !> to a turning point, where it crosses the starting angle twice in short time.
    subroutine test_start()
        integer, parameter :: n = 400
        type(fow_orbit_t) :: first, orbit
        type(rng_t) :: rng
        type(fortnum_status_t) :: st_rng
        complex(dp) :: none(0)
        real(dp) :: y(4), mu, energy, drift, b, x(7), worst
        logical :: lost
        integer :: k, st, failed
        call rng_seed(rng, 7_int64, st_rng)
        energy = 20.0e3_dp*qe
        call start(0.3_dp, 0.0_dp, energy, 0.95_dp, 1.0_dp, y, mu)
        call fow_orbit(bf, mode, sp%mass, sp%charge, energy, mu, y(1), y(2), 1.0_dp, [integer ::], &
            first, none, st)
        call check(st == FOW_OK .and. first%orbit_class == FOW_TRAPPED, 'banana')
        worst = 0; failed = 0
        do k = 1, n
            call alfven_mc_push(bf, mode, 0.0_dp, sp%mass, sp%charge, mu, y, 0.0_dp, &
                first%tau/(50*n), 50, 0.0_dp, rng, drift, lost, st)
            call orbit_state(bf, y(1), y(2), b, x(1), x(2), x(3), x(4), x(5), x(6), x(7), st)
            energy = mu*b + (sp%charge*b*y(4))**2/(2*sp%mass)
            call fow_orbit(bf, mode, sp%mass, sp%charge, energy, mu, y(1), y(2), &
                sign(1.0_dp, y(4)), [integer ::], orbit, none, st)
            if (st /= FOW_OK) failed = failed + 1
            if (st == FOW_OK) worst = max(worst, abs(orbit%tau/first%tau - 1))
        end do
        print '(a,i4,es11.3)', 'starts along a banana, not closed and worst period: ', failed, worst
        call check(failed == 0 .and. worst < 1.0e-6_dp, 'period from any start')
    end subroutine test_start

    !> Resonance R_l = 0 at s = 0.5: response of a resonant marker in the linear
    !> wave and motion in the island of the finite wave.
    subroutine test_resonance(lambda0, sigma, l, what)
        real(dp), parameter :: s0 = 0.5_dp
        real(dp), intent(in) :: lambda0, sigma
        integer, intent(in) :: l
        character(*), intent(in) :: what
        type(fow_orbit_t) :: orbit
        complex(dp) :: h(1), src(1), w, w_ex
        real(dp) :: v, energy, mu, y(4), work(2), t, f0, power, slope, rate, &
            period, width, got(2), err(2, 2)
        logical :: lost
        integer :: j, st
        v = resonant_speed(s0, lambda0, sigma, l)
        call check(v > 0, what//' resonance exists')
        if (v <= 0) return
        energy = 0.5_dp*sp%mass*v**2
        call start(s0, 0.0_dp, energy, lambda0, sigma, y, mu)
        call fow_orbit(bf, mode, sp%mass, sp%charge, energy, mu, s0, 0.0_dp, sigma, [l], orbit, h, &
            st, sp=sp, src=src)
        call check(st == FOW_OK, what//' resonant orbit closes')

        ! On the resonance w grows by S_l tau/F0 in each period, and the work is a
        ! quadratic polynomial in the number of periods with the coefficient
        ! Re(i omega conjg(H_l) S_l)/(4 F0).
        f0 = sp%n0*exp(-sp%kappa*s0)*(sp%mass/(twopi*sp%temperature))**1.5_dp &
            *exp(-energy/sp%temperature)
        do j = 1, 2
            t = 20*j*orbit%tau
            call alfven_mc_marker(bf, mode, sp, 1.0_dp, .false., mu, y, t, 20*j*400, w, work(j), &
                lost)
        end do
        w_ex = src(1)/f0*t
        power = real((0.0_dp, 1.0_dp)*mode%omega*conjg(h(1))*src(1), dp)/(4*f0)
        t = 20*orbit%tau
        err(:, 1) = [abs(w/w_ex - 1), abs((work(2) - 2*work(1))/(2*power*t**2) - 1)]
        print '(2a,2es11.3)', what, ' resonant delta f and work, relative errors: ', err(:, 1)
        call check(err(1, 1) < 1.0e-5_dp, what//' resonant delta f')
        call check(err(2, 1) < 1.0e-4_dp, what//' resonant work')

        ! Pendulum: R_l'' = (dR_l/dP_zeta) N |H_l|/(Z e) sin(psi). A marker on the
        ! resonance a quarter turn from the centre of the island swings by
        ! sqrt(2) omega_b/|dR_l/dP_zeta| with the period 4 K(sin(pi/4))/omega_b.
        slope = detuning_slope(s0, v, mu, sigma, l)
        do j = 1, 2
            rate = sqrt(abs(slope*mode%n_tor*abs(h(1))*10.0_dp**(j - 1)/sp%charge))
            width = sqrt(2.0_dp)*rate/abs(slope)
            period = 4*1.8540746773013719_dp/rate
            y(3) = (merge(pi, 0.0_dp, slope*mode%n_tor > 0) + 0.5_dp*pi &
                - atan2(aimag(h(1)), real(h(1))))/mode%n_tor
            call swing(10.0_dp**(j - 1), mu, y, orbit%tau, period, got)
            err(:, j) = abs(got/[width, period] - 1)
            print '(2a,es9.1,a,2es11.3)', what, ' island at amplitude', 10.0_dp**(j - 1), &
                ', errors of width and period: ', err(:, j)
        end do
        ! The pendulum is the limit of small amplitude.
        call check(maxval(err(:, 1)) < 1.0e-2_dp, what//' island width and period')
        call check(maxval(err(:, 2)) < 2.0e-2_dp, what//' island at ten times the amplitude')
    end subroutine test_resonance

    !> Lowest speed above 1e5 m/s with R_l = 0, zero if there is none.
    real(dp) function resonant_speed(s0, lambda0, sigma, l) result(v)
        real(dp), intent(in) :: s0, lambda0, sigma
        integer, intent(in) :: l
        real(dp) :: v_a, v_b, r_a, r
        integer :: j, st
        v_a = 0; r_a = 0
        do j = 10, 400
            v_b = 1.0e4_dp*j
            r = detuning(s0, v_b, lambda0, sigma, l, st)
            if (st /= FOW_OK) cycle
            if (v_a > 0 .and. r*r_a < 0) exit
            v_a = v_b
            r_a = r
        end do
        v = 0
        if (j > 400) return
        do j = 1, 60
            v = 0.5_dp*(v_a + v_b)
            r = detuning(s0, v, lambda0, sigma, l, st)
            if (r*r_a > 0) then
                v_a = v
            else
                v_b = v
            end if
        end do
    end function resonant_speed

    !> Two waves of 1.02 omega and omega drive two islands for the same l. Share
    !> of 16 markers from the first resonance whose orbit-averaged P_zeta
    !> reaches the second one within n_orbits, for islands that fill the part
    !> overlap of their distance.
    real(dp) function crossed(overlap, n_orbits) result(share)
        real(dp), intent(in) :: overlap
        integer, intent(in) :: n_orbits
        real(dp), parameter :: s0 = 0.5_dp, lambda0 = 0.95_dp, sigma = -1.0_dp
        integer, parameter :: l = 1, n = 8
        type(smooth_mode_t) :: two
        type(fow_orbit_t) :: orbit
        complex(dp) :: h(1)
        type(rng_t) :: rng
        real(dp) :: v, energy, mu, mu_q, y0(4), y(4), slope, distance, amplitude, drift, g, p0, p
        logical :: lost
        integer :: q, i, j, st, count
        v = resonant_speed(s0, lambda0, sigma, l)
        energy = 0.5_dp*sp%mass*v**2
        call start(s0, 0.0_dp, energy, lambda0, sigma, y0, mu)
        call fow_orbit(bf, mode, sp%mass, sp%charge, energy, mu, s0, 0.0_dp, sigma, [l], orbit, h, &
            st)
        slope = detuning_slope(s0, v, mu, sigma, l)
        two = mode
        two%m = [3, 3]
        two%omega_each = mode%omega*[1.0_dp, 1.02_dp]
        distance = 0.02_dp*mode%omega/slope
        ! Half width 2 omega_b/|dR_l/dP_zeta| of each island, omega_b of (30).
        amplitude = (0.25_dp*overlap*distance)**2*sp%charge*abs(slope/(mode%n_tor*abs(h(1))))
        g = g_cov()
        p0 = y0(4)*g
        count = 0
        !$omp parallel do private(y, mu_q, i, j, p, drift, lost, rng, st) reduction(+:count)
        do q = 1, 16
            y = y0
            y(3) = twopi*q/16
            mu_q = mu
            do i = 0, n_orbits - 1
                p = 0
                do j = 0, n - 1
                    call alfven_mc_push(bf, two, amplitude, sp%mass, sp%charge, mu_q, y, &
                        (i*n + j)*orbit%tau/n, orbit%tau/n/6, 6, 0.0_dp, rng, drift, lost, st)
                    if (lost) exit
                    p = p + (y(4)*g - orbit_flux_p(bf, s0, y(1)))/n
                end do
                if (lost) exit
                if ((p - p0)/distance > 1) then
                    count = count + 1
                    exit
                end if
            end do
        end do
        !$omp end parallel do
        share = count/16.0_dp
    end function crossed

    !> Half the range and the period of the running mean of P_zeta over an orbit.
    subroutine swing(amplitude, mu_in, y_in, tau, period, got)
        real(dp), intent(in) :: amplitude, mu_in, y_in(4), tau, period
        real(dp), intent(out) :: got(2)
        integer, parameter :: n = 32
        real(dp), allocatable :: p(:), q(:)
        real(dp) :: y(4), mu, drift, mid, cross(3), g
        type(rng_t) :: rng
        logical :: lost
        integer :: j, k, nt, st
        nt = n*(int(1.7_dp*period/tau) + 2)
        allocate (p(nt), q(nt - n))
        y = y_in
        mu = mu_in
        g = g_cov()
        got = 0
        do j = 1, nt
            call alfven_mc_push(bf, mode, amplitude, sp%mass, sp%charge, mu, y, (j - 1)*tau/n, &
                tau/n/4, 4, 0.0_dp, rng, drift, lost, st)
            if (lost) return
            p(j) = y(4)*g - orbit_flux_p(bf, y_in(1), y(1))
        end do
        q = [(sum(p(j:j + n - 1))/n, j=1, nt - n)]
        got(1) = (maxval(q) - minval(q))/2
        mid = (maxval(q) + minval(q))/2
        k = 0
        do j = 2, nt - n
            if ((q(j) - mid)*(q(j - 1) - mid) >= 0) cycle
            k = k + 1
            cross(k) = (j - (q(j) - mid)/(q(j) - q(j - 1)))*tau/n
            if (k == 3) exit
        end do
        if (k == 3) got(2) = cross(3) - cross(1)
    end subroutine swing

    !> Chirikov's overlap. The last barrier between the islands of two equal
    !> waves breaks where their half widths fill about 0.7 of their distance
    !> (Escande and Doveil, J. Stat. Phys. 26, 257 (1981)).
    subroutine test_overlap()
        real(dp) :: apart, over
        apart = crossed(0.5_dp, 3000)
        over = crossed(1.2_dp, 3000)
        print '(a,2f7.3)', 'share crossing to the second island, overlap 0.5 and 1.2: ', apart, over
        call check(apart <= 0, 'separate islands hold their markers')
        call check(over >= 0.4_dp, 'overlapping islands exchange markers')
    end subroutine test_overlap

    !> R_l = l omega_theta + N omega_zeta - omega.
    real(dp) function detuning(s, v, lambda0, sigma, l, st) result(r)
        real(dp), intent(in) :: s, v, lambda0, sigma
        integer, intent(in) :: l
        integer, intent(out) :: st
        type(fow_orbit_t) :: orbit
        complex(dp) :: none(0)
        real(dp) :: energy
        energy = 0.5_dp*sp%mass*v**2
        call fow_orbit(bf, mode, sp%mass, sp%charge, energy, lambda0*energy/b_mid(s), s, 0.0_dp, &
            sigma, [integer ::], orbit, none, st)
        r = l*orbit%omega_theta + mode%n_tor*orbit%omega_zeta - mode%omega
    end function detuning

    !> dR_l/dP_zeta at fixed mu and E - (omega/N) Z e P_zeta.
    real(dp) function detuning_slope(s0, v0, mu, sigma, l) result(slope)
        real(dp), intent(in) :: s0, v0, mu, sigma
        integer, intent(in) :: l
        real(dp) :: p(2), r(2), s, v, c0, c, dv, pz
        integer :: j, k, st
        c0 = invariant(s0, mu, sigma, s0, v0, pz)
        do j = 1, 2
            s = s0 + merge(-1, 1, j == 1)*1.0e-4_dp
            v = v0
            do k = 1, 30
                c = invariant(s0, mu, sigma, s, v, pz) - c0
                dv = 1.0e-6_dp*v
                v = v - c*dv/(invariant(s0, mu, sigma, s, v + dv, pz) - c0 - c)
            end do
            c = invariant(s0, mu, sigma, s, v, p(j))
            r(j) = detuning(s, v, 2*mu*b_mid(s)/(sp%mass*v**2), sigma, l, st)
        end do
        slope = (r(2) - r(1))/(p(2) - p(1))
    end function detuning_slope

    !> E - (omega/N) Z e P_zeta [J] on theta = 0, and P_zeta = rho_par G - psi_p.
    real(dp) function invariant(s0, mu, sigma, s, v, p_zeta) result(c)
        real(dp), intent(in) :: s0, mu, sigma, s, v
        real(dp), intent(out) :: p_zeta
        p_zeta = sigma*sp%mass*sqrt(v**2 - 2*mu*b_mid(s)/sp%mass)/(sp%charge*b_mid(s))*g_cov() &
            - orbit_flux_p(bf, s0, s)
        c = 0.5_dp*sp%mass*v**2 - mode%omega/mode%n_tor*sp%charge*p_zeta
    end function invariant

    subroutine test_power()
        integer, parameter :: ns = 8
        type(alfven_mc_options_t) :: opt
        type(alfven_mc_result_t) :: res
        type(exp_species_t) :: mirrored
        real(dp) :: sx(ns), sw(ns), dp_ds(3), flip(3), p_a2, p_points(3), e_points, &
            confined
        integer :: j, k, st, st2
        integer :: l(13)
        l = [(k, k=-6, 6)]
        call gauss_legendre_ab(ns, s_in, 1.0_dp, sx, sw)
        p_a2 = 0
        !$omp parallel do private(dp_ds, st) reduction(+:p_a2) schedule(dynamic)
        do j = 1, ns
            call fow_power_surface(bf, mode, sp, sx(j), 12, l, 40, 4.0_dp, dp_ds, st, &
                label=FOW_LABEL_POSITION)
            if (st /= FOW_OK) error stop 'fow_power_surface'
            p_a2 = p_a2 + sw(j)*sum(dp_ds)
        end do
        !$omp end parallel do
        opt%n_particles = 16384
        opt%steps_per_cycle = 20
        opt%nonlinear = .false.
        opt%t_end = 5*twopi/mode%omega
        call alfven_mc_power(bf, mode, sp, opt, res, st)
        print '(a,3es12.4)', 'power [W], action-angle, Monte Carlo and its error: ', p_a2, &
            res%power, res%power_se
        call check(st == ALFVEN_MC_OK .and. res%power_se < 0.2_dp*p_a2, &
            'Monte Carlo power resolved')
        call check(abs(res%power - p_a2) < 3.5_dp*res%power_se, 'linear power of the two methods')
        call fow_power_points(bf, mode, sp, [0.0_dp, 1.0_dp], 512, 8, l, 24, 4.0_dp, p_points, &
            e_points, st, confined)
        print '(a,2es12.4,2f9.5)', 'power from scattered orbits and its error, confined share of both: ', &
            sum(p_points), e_points, confined, 1 - res%lost_fraction
        call check(st == FOW_OK .and. e_points < 0.1_dp*p_a2, 'power from scattered orbits resolved')
        call check(abs(sum(p_points) - p_a2) < 3.5_dp*e_points, 'scattered orbits and surfaces')
        call check(abs(sum(p_points) - res%power) < 3.5_dp*norm2([e_points, res%power_se]), &
            'scattered orbits and Monte Carlo')
        call check(abs(confined - 1 + res%lost_fraction) < 0.02_dp, 'confined share of both')

        mirrored = sp
        mirrored%temperature = 80.0e3_dp*qe
        call fow_power_surface(bf, mode, mirrored, 0.3_dp, 12, l, 40, 4.0_dp, dp_ds, st, &
            label=FOW_LABEL_POSITION)
        mirrored%charge = -mirrored%charge
        call fow_power_surface(bf_flipped, mode, mirrored, 0.3_dp, 12, l, 40, 4.0_dp, flip, st2, &
            label=FOW_LABEL_POSITION)
        print '(a,2es20.12)', 'trapped power of (Z e, B) and (-Z e, -B): ', dp_ds(3), flip(3)
        call check(st == FOW_OK .and. st2 == FOW_OK .and. abs(dp_ds(3)) > 0, 'trapped power exists')
        call check(abs(flip(3)/dp_ds(3) - 1) < 1.0e-6_dp, 'trapped power under (-Z e, -B)')
        call check(abs(sum(flip)/sum(dp_ds) - 1) < 1.0e-6_dp, 'power under (-Z e, -B)')
    end subroutine test_power

    subroutine table()
        type(alfven_mc_options_t) :: opt
        type(alfven_mc_result_t) :: res
        character(20) :: a(6)
        real(dp) :: p(3), error, confined, total
        real(dp), allocatable :: s(:), w(:)
        integer :: j, k, n, m, st, last, speeds
        a = ''
        do j = 1, min(6, command_argument_count())
            call get_command_argument(j, a(j))
        end do
        read (a(1), *) total
        sp%temperature = total*1.0e3_dp*qe
        select case (a(2))
        case ('points')
            read (a(3:5), *) n, m, last
            call fow_power_points(bf, mode, sp, [0.0_dp, 1.0_dp], n, 4, [(k, k=-last, last)], m, 4.0_dp, p, &
                error, st, confined)
            if (st /= FOW_OK) error stop 'fow_power_points'
            print '(a, 2es12.4, f9.5)', 'points: power, its error, confined share ', sum(p), error, confined
        case ('surfaces')
            read (a(3:6), *) n, m, speeds, last
            allocate (s(n), w(n))
            call gauss_legendre_ab(n, s_in, 1.0_dp, s, w)
            total = 0
            !$omp parallel do private(p, st) reduction(+:total) schedule(dynamic)
            do j = 1, n
                call fow_power_surface(bf, mode, sp, s(j), m, [(k, k=-last, last)], speeds, 4.0_dp, p, st, &
                    label=FOW_LABEL_POSITION)
                if (st /= FOW_OK) error stop 'fow_power_surface'
                total = total + w(j)*sum(p)
            end do
            !$omp end parallel do
            print '(a, es12.4)', 'surfaces: power ', total
        case default
            read (a(2:4), *) opt%n_particles, n, opt%seed
            opt%steps_per_cycle = 20
            opt%nonlinear = .false.
            opt%t_end = n*twopi/mode%omega
            call alfven_mc_power(bf, mode, sp, opt, res, st)
            if (st /= ALFVEN_MC_OK) error stop 'alfven_mc_power'
            print '(a, 2es12.4, 2f9.5)', 'markers: power, its error, confined share, its error ', res%power, &
                res%power_se, 1 - res%lost_fraction, res%lost_se
        end select
    end subroutine table

    subroutine test_wave_losses()
        type(alfven_mc_options_t) :: opt
        type(alfven_mc_result_t) :: still, fine, coarse
        integer :: st
        opt%n_particles = 4096
        opt%t_end = 10*twopi/mode%omega
        opt%steps_per_cycle = 16
        opt%amplitude = 1.0_dp
        call alfven_mc_power(bf, mode, sp, opt, still, st)
        opt%amplitude = 2.0e4_dp
        call alfven_mc_power(bf, mode, sp, opt, coarse, st)
        opt%steps_per_cycle = 32
        call alfven_mc_power(bf, mode, sp, opt, fine, st)
        print '(a,3f9.5,a,f9.5)', 'lost share: no wave, wave, wave at half the step: ', &
            still%lost_fraction, coarse%lost_fraction, fine%lost_fraction, ' +-', fine%lost_se
        call check(coarse%lost_fraction > still%lost_fraction + 3*fine%lost_se, &
            'the wave adds losses')
        ! All three runs push the same markers. A further halving changes 1e-4.
        call check(abs(coarse%lost_fraction - fine%lost_fraction) < 1.0e-3_dp, &
            'losses do not depend on the time step')
        ! Here the E x B drift in the wave, not the streaming, limits the step
        ! of the slow ions. A step that ignores it loses 0.006 more.
        opt%amplitude = 4.0e4_dp
        opt%n_particles = 1024
        call alfven_mc_power(bf, mode, sp, opt, coarse, st)
        opt%steps_per_cycle = 64
        call alfven_mc_power(bf, mode, sp, opt, fine, st)
        print '(a,2f9.5)', 'lost share at twice the amplitude and half the step: ', &
            coarse%lost_fraction, fine%lost_fraction
        call check(abs(coarse%lost_fraction - fine%lost_fraction) < 1.0e-3_dp, &
            'the step follows the drift in the wave')
    end subroutine test_wave_losses
end program test_alfven_mc
