!> Finite-orbit-width harmonics of milca_fow_drive in the limit of vanishing
!! orbit width: at the resonance omega = l omega_theta + N omega_zeta the
!! harmonic of Z e (phi - v_par A_par) along the exact orbit equals that of
!! Z e v_d.grad(phi)/(i omega) (docs/alfven.md, (13)), which
!! milca_orbit_spectrum evaluates on thin orbits. Both orbit classes, on
!! B = B0 (1 - eps0 s cos theta) with phi = s (1 - s) e^{i(3 theta - zeta)}:
!! the difference falls linearly with the orbit width (the mass at fixed
!! speed), and the frequencies agree likewise. The gyro-averages of a
!! radially flat mode m = 40, N = -16 (k_par = 0): the ring geometry against
!! the circular surfaces, the ring average against the J0 factor, and the
!! harmonic against J0 of the orbit-averaged Larmor radius. The time average
!! of s over a passing orbit against the quadrature over theta of the orbit
!! found from its invariants (milca_boozer_orbit). The source of F0 at the
!! guiding-centre position: -i omega F0 H_l/T for flat profiles, and the power
!! against that of F0(s0) as the orbit width falls.
module test_fow_drive_mode
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_fow_drive, only: fow_mode_t, fow_species_t
    implicit none
    type, extends(fow_mode_t) :: parabola_t
    contains
        procedure :: eval => parabola_eval
    end type
    type, extends(fow_mode_t) :: flat_t
    contains
        procedure :: eval => flat_eval
    end type
    !> Maxwellian with n = n0 exp(-kappa s), flat T.
    type, extends(fow_species_t) :: linear_t
        real(dp) :: n0 = 1e17_dp, kappa = 0, temperature = 0
    contains
        procedure :: profile => linear_profile
    end type
contains
    subroutine parabola_eval(self, s, f)
        class(parabola_t), intent(in) :: self
        real(dp), intent(in) :: s
        complex(dp), intent(out) :: f(:)
        associate (unused => self%omega)
        end associate
        f = s*(1 - s)
    end subroutine parabola_eval

    subroutine linear_profile(self, s, n, n_s, t, t_s)
        class(linear_t), intent(in) :: self
        real(dp), intent(in) :: s
        real(dp), intent(out) :: n, n_s, t, t_s
        n = self%n0*exp(-self%kappa*s)
        n_s = -self%kappa*n
        t = self%temperature
        t_s = 0
    end subroutine linear_profile

    subroutine flat_eval(self, s, f)
        class(flat_t), intent(in) :: self
        real(dp), intent(in) :: s
        complex(dp), intent(out) :: f(:)
        associate (unused => self%omega)
        end associate
        f = 1
        if (s < 0) f = 0
    end subroutine flat_eval
end module test_fow_drive_mode

program test_fow_drive
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use test_fow_drive_mode, only: parabola_t, flat_t, linear_t
    use milca_boozer_file, only: boozer_file_t, boozer_surface_t, load_boozer_file, &
        boozer_surface, boozer_frame_t, boozer_frame, BOOZER_OK
    use milca_orbit_spectrum_leaves, only: orbit_spectrum_gyro_ring
    use milca_boozer_orbit, only: orbit_particle_t, orbit_point_t, orbit_point, orbit_state, &
        orbit_flux_p, ORBIT_OK
    use fortnum_quadrature, only: gauss_legendre
    use milca_orbit_spectrum
    use milca_fow_drive
    implicit none
    real(dp), parameter :: pi = 4*atan(1.0_dp), mu0 = 4e-7_dp*pi, twopi = 2*pi
    complex(dp), parameter :: iu = (0.0_dp, 1.0_dp)
    real(dp), parameter :: r0 = 3.0_dp, a = 0.5_dp, b0 = 2.0_dp, iota0 = 0.4_dp, eps0 = 0.2_dp
    real(dp), parameter :: mp = 1.67262192e-27_dp, e = 1.602176634e-19_dp
    integer :: failures = 0

    type(boozer_file_t), target :: bf
    integer :: st
    call write_field('fow_slope.bc')
    call load_boozer_file('fow_slope.bc', bf, st)
    call check(st == BOOZER_OK, 'field file loads')
    if (st == BOOZER_OK) then
        call thin_limit(0.2_dp, SPECTRUM_CO, 1.0_dp, 4, 'passing')
        call thin_limit(0.95_dp, SPECTRUM_TRAPPED, 1.0_dp, 1, 'trapped')
        call ring_geometry()
        call gyro_average()
        call orbit_mean()
        call position_source()
        call position_power()
    end if
    if (failures > 0) error stop 'FAIL'
    print '(a)', 'All tests passed!'
contains

    !> |H_l| and omega_theta of the orbit at (s0 = 0.5, B minimum) with
    !> lambda0 = mu B0/E, against the thin orbit, at proton mass and a tenth.
    subroutine thin_limit(lambda0, thin_class, sigma, l, what)
        real(dp), intent(in) :: lambda0, sigma
        integer, intent(in) :: thin_class, l
        character(*), intent(in) :: what
        real(dp), parameter :: s0 = 0.5_dp, v = 1e6_dp
        type(parabola_t), target :: mode
        type(spectrum_surface_t) :: surf
        type(fow_orbit_t) :: orb
        real(dp) :: err_h(2), err_w(2), mass, e_kin, b_min, tau_hat, omega_hat, drift_hat
        complex(dp) :: h(1), ht(1)
        integer :: k, st
        mode%m = [3]
        mode%n_tor = -1
        mode%s_lo = 0
        mode%s_hi = 1
        b_min = b0*(1 - eps0*s0)
        do k = 1, 2
            mass = mp*10.0_dp**(1 - k)
            e_kin = mass*v*v/2
            mode%omega = 1
            call fow_orbit(bf, mode, mass, e, e_kin, lambda0*e_kin/b_min, s0, 0.0_dp, sigma, &
                [integer ::], orb, h(1:0), st)
            call check(st == FOW_OK, what//' orbit closes')
            if (st /= FOW_OK) return
            call check(orb%orbit_class == merge(FOW_TRAPPED, FOW_CO, &
                thin_class == SPECTRUM_TRAPPED), what//' orbit class')
            mode%omega = l*orb%omega_theta + mode%n_tor*orb%omega_zeta
            call fow_orbit(bf, mode, mass, e, e_kin, lambda0*e_kin/b_min, s0, 0.0_dp, sigma, &
                [l], orb, h, st)
            call check(st == FOW_OK, what//' harmonics')
            call spectrum_surface_mode(bf, [3], -1, [cmplx(s0*(1 - s0), 0, dp)], &
                [cmplx(1 - 2*s0, 0, dp)], mode%omega, s0, 16, surf, st)
            call check(st == SPECTRUM_OK, what//' thin surface')
            if (st /= SPECTRUM_OK) return
            call spectrum_orbit(surf, lambda0/b_min, thin_class, [l], tau_hat, omega_hat, &
                drift_hat, ht, st)
            call check(st == SPECTRUM_OK, what//' thin orbit')
            err_h(k) = abs(abs(h(1))/(abs(ht(1))*e_kin) - 1)
            err_w(k) = abs(orb%omega_theta/(omega_hat*v) - 1)
            print '(2a, i2, 2es12.4)', what, ' width step', k, err_h(k), err_w(k)
        end do
        call check(err_h(2) < 3e-2_dp, what//' harmonic at the small width')
        call check(err_h(2) < 0.3_dp*err_h(1), what//' harmonic converges with the width')
        call check(err_w(2) < 0.3_dp*err_w(1) .or. err_w(2) < 1e-6_dp, &
            what//' frequency converges with the width')
    end subroutine thin_limit

    !> On r = a sqrt(s), R = R0 + r cos theta: e1 is radial with
    !> |grad s| = 2 sqrt(s)/a, and k = m grad theta + N grad phi with
    !> N = -iota m is normal to b, |k| = m sqrt(R^2 + iota^2 r^2)/(r R).
    subroutine ring_geometry()
        real(dp), parameter :: s = 0.5_dp
        type(boozer_surface_t) :: surf
        type(boozer_frame_t) :: fr
        real(dp) :: theta, r, s1, theta1, phi1, theta2, phi2, k_ring, k_exact, err
        integer :: j, st
        call boozer_surface(bf, s, surf, st)
        call check(st == BOOZER_OK, 'surface for the ring')
        if (st /= BOOZER_OK) return
        err = 0
        r = a*sqrt(s)
        do j = 0, 7
            theta = 0.25_dp*pi*j + 0.1_dp
            fr = boozer_frame(surf, theta, 0.3_dp)
            call orbit_spectrum_gyro_ring(fr%r, fr%r_s, fr%r_t, fr%r_p, fr%z_s, fr%z_t, &
                fr%z_p, fr%phi_s, fr%phi_t, fr%phi_p, iota0, s1, theta1, phi1, theta2, phi2)
            k_ring = hypot(40*theta1 - 16*phi1, 40*theta2 - 16*phi2)
            k_exact = 40*sqrt(fr%r**2 + (iota0*r)**2)/(r*fr%r)
            err = max(err, abs(abs(s1)*a/(2*sqrt(s)) - 1), abs(theta1)*r, abs(phi1)*r, &
                abs(k_ring/k_exact - 1))
        end do
        print '(a, es12.4)', 'ring geometry ', err
        call check(err < 1e-10_dp, 'ring geometry on circular surfaces')
    end subroutine ring_geometry

    !> A passing proton at (s0 = 0.5, B minimum), lambda0 = 0.5: harmonic l = m
    !> without FLR, with J0 and on the ring. rho_L k_perp is about 0.45. The
    !> reference is J0 at the orbit average 1/B0 of 1/B, which leaves the
    !> correlation of B and r with the orbit phase, of order eps0 s0 in 1 - J0.
    subroutine gyro_average()
        real(dp), parameter :: s0 = 0.5_dp, v = 1e6_dp, lambda0 = 0.5_dp
        type(flat_t), target :: mode
        type(fow_orbit_t) :: orb
        integer, parameter :: flr(3) = [FOW_FLR_NONE, FOW_FLR_J0, FOW_FLR_RING]
        complex(dp) :: h(1, 3)
        real(dp) :: e_kin, b_min, rho_l, j0
        integer :: k, st
        mode%m = [40]
        mode%n_tor = -16
        mode%s_lo = 0
        mode%s_hi = 1
        mode%omega = 1e5_dp
        b_min = b0*(1 - eps0*s0)
        e_kin = mp*v*v/2
        do k = 1, 3
            call fow_orbit(bf, mode, mp, e, e_kin, lambda0*e_kin/b_min, s0, 0.0_dp, 1.0_dp, &
                [40], orb, h(:, k), st, flr=flr(k))
            call check(st == FOW_OK, 'gyro-averaged harmonic')
            if (st /= FOW_OK) return
        end do
        rho_l = mp*v*sqrt(lambda0/(b_min*b0))/e
        j0 = bessel_j0(40*rho_l/(a*sqrt(s0)))
        print '(a, 4es12.4)', 'J0, |H_J0/H|, ring - J0 ', j0, abs(h(1, 2)/h(1, 1)), &
            abs(h(1, 3)/h(1, 2) - 1)
        call check(abs(h(1, 3)/h(1, 2) - 1) < 1e-6_dp, 'ring average equals J0 on a flat mode')
        call check(abs(abs(h(1, 2)/h(1, 1)) - j0) < 0.15_dp*(1 - j0), &
            'J0 factor of the harmonic')
    end subroutine gyro_average

    !> Passing proton at (s0 = 0.5, B minimum), lambda0 = 0.2: <s> from the time
    !> integration against int s dtheta/|theta_dot| / int dtheta/|theta_dot| on
    !> the orbit of P_zeta = -psi_p(s*), psi_p(s*) - psi_p(s0) = -rho0 G0.
    subroutine orbit_mean()
        real(dp), parameter :: s0 = 0.5_dp, v = 1e6_dp, lambda0 = 0.2_dp
        integer, parameter :: nq = 64
        type(parabola_t), target :: mode
        type(fow_orbit_t) :: orb
        type(orbit_particle_t) :: p
        type(orbit_point_t) :: pt
        complex(dp) :: none(0)
        real(dp) :: e_kin, b_min, x(nq), w(nq), num, den, s_star, target, ds, bb, bs, g, ii, &
            gs, is, io, pp
        integer :: k, st
        mode%m = [3]
        mode%n_tor = -1
        mode%omega = 1
        b_min = b0*(1 - eps0*s0)
        e_kin = mp*v*v/2
        call fow_orbit(bf, mode, mp, e, e_kin, lambda0*e_kin/b_min, s0, 0.0_dp, 1.0_dp, &
            [integer ::], orb, none, st)
        call check(st == FOW_OK, 'orbit for <s>')
        if (st /= FOW_OK) return
        p%mass = mp
        p%charge = e
        p%mu = lambda0*e_kin/b_min
        p%energy = e_kin
        call orbit_state(bf, s0, 0.0_dp, bb, bs, g, ii, gs, is, io, pp, st)
        target = -mp*v*sqrt(1 - lambda0)/(e*b_min)*g
        s_star = s0
        do k = 1, 50
            call orbit_state(bf, s_star, 0.0_dp, bb, bs, g, ii, gs, is, io, pp, st)
            ds = (target - orbit_flux_p(bf, s0, s_star))/(io*pp)
            s_star = s_star + ds
            if (abs(ds) < 1e-14_dp) exit
        end do
        call gauss_legendre(nq, x, w)
        num = 0
        den = 0
        do k = 1, nq
            call orbit_point(bf, p, s_star, pi*(x(k) + 1), 1.0_dp, pt, st)
            call check(st == ORBIT_OK, 'orbit point for <s>')
            if (st /= ORBIT_OK) return
            num = num + w(k)*pt%s/abs(pt%theta_dot)
            den = den + w(k)/abs(pt%theta_dot)
        end do
        print '(a, 3es12.4)', '<s> - s0, quadrature - <s>', orb%s_mean - s0, num/den - orb%s_mean
        call check(abs(num/den - orb%s_mean) < 1e-8_dp, 'orbit average of s')
        call check(abs(orb%s_mean - s0) > 1e-3_dp, 'orbit average of s differs from s0')
    end subroutine orbit_mean

    !> Flat profiles: the source of F0 at the position is -i omega F0 H_l/T.
    subroutine position_source()
        real(dp), parameter :: s0 = 0.5_dp, v = 1e6_dp, lambda0 = 0.2_dp
        type(parabola_t), target :: mode
        type(linear_t), target :: sp
        type(fow_orbit_t) :: orb
        complex(dp) :: h(1), src(1)
        real(dp) :: e_kin, b_min, f0
        integer :: st
        mode%m = [3]
        mode%n_tor = -1
        mode%omega = 3e5_dp
        mode%s_lo = 0
        mode%s_hi = 1
        sp%mass = mp
        sp%charge = e
        sp%temperature = mp*v*v/2
        b_min = b0*(1 - eps0*s0)
        e_kin = mp*v*v/2
        call fow_orbit(bf, mode, mp, e, e_kin, lambda0*e_kin/b_min, s0, 0.0_dp, 1.0_dp, [4], &
            orb, h, st, sp=sp, src=src)
        call check(st == FOW_OK, 'orbit with the position source')
        if (st /= FOW_OK) return
        f0 = sp%n0*(mp/(twopi*sp%temperature))**1.5_dp*exp(-e_kin/sp%temperature)
        print '(a, es12.4)', 'flat source ', abs(src(1)/(-iu*mode%omega*f0*h(1)/sp%temperature) - 1)
        call check(abs(src(1)/(-iu*mode%omega*f0*h(1)/sp%temperature) - 1) < 1e-8_dp, &
            'position source on flat profiles')
    end subroutine position_source

    !> dP/ds0 of F0 at the position against that of F0(s0), on the density
    !> gradient n0 exp(-10 s), at proton mass and a tenth (same thermal speed).
    !> Both are equal on a flat profile, so the difference is compared with the
    !> gradient drive P(kappa = 10) - P(kappa = 0) of F0(s0).
    subroutine position_power()
        real(dp), parameter :: s0 = 0.5_dp, v = 1e6_dp
        type(parabola_t), target :: mode
        type(linear_t), target :: sp
        real(dp) :: p_flat, p_cross, p_pos, err(2)
        integer :: k
        mode%m = [3]
        mode%n_tor = -1
        mode%s_lo = 0
        mode%s_hi = 1
        mode%omega = 2.2e5_dp
        sp%charge = e
        do k = 1, 2
            sp%mass = mp*10.0_dp**(1 - k)
            sp%temperature = sp%mass*v*v/2
            sp%kappa = 0
            p_flat = power(mode, sp, FOW_LABEL_CROSSING)
            sp%kappa = 10
            p_cross = power(mode, sp, FOW_LABEL_CROSSING)
            p_pos = power(mode, sp, FOW_LABEL_POSITION)
            err(k) = abs(p_pos - p_cross)/abs(p_cross - p_flat)
            print '(a, i2, 4es12.4)', 'position power, width step', k, p_flat, p_cross, &
                p_pos, err(k)
        end do
        call check(err(2) < 0.3_dp*err(1), 'position power converges to F0(s0) with the width')
    end subroutine position_power

    real(dp) function power(mode, sp, label)
        type(parabola_t), target, intent(in) :: mode
        type(linear_t), target, intent(in) :: sp
        integer, intent(in) :: label
        real(dp) :: dpds(3)
        integer :: st
        call fow_power_surface(bf, mode, sp, 0.5_dp, 4, [3, 4, 5], 24, 2.5_dp, dpds, st, &
            label=label)
        call check(st == FOW_OK, 'power on the test field')
        power = sum(dpds)
    end function power

    !> Circular large-aspect surfaces r = a sqrt(s), flat iota, no toroidal
    !> current, G = B0 R0 and B = B0 (1 - eps0 s cos theta).
    subroutine write_field(name)
        character(*), intent(in) :: name
        real(dp) :: s
        integer :: unit, k
        open (newunit=unit, file=name, status='replace', action='write')
        write (unit, '(a)') 'CC circular test field'
        write (unit, '(a)') ' m0b n0b nsurf nper flux/[Tm^2] a/[m] R/[m]'
        write (unit, '(a,es24.16,2es12.4)') ' 1 0 19 1 ', b0*pi*a**2, a, r0
        do k = 1, 19
            s = 0.05_dp*k
            write (unit, '(a)') ' s iota curr_pol/nper curr_tor pprime sqrt g(0,0)'
            write (unit, '(a)') ' [A] [A] dp/ds,[Pa] (dV/ds)/nper'
            write (unit, '(6es24.16)') s, iota0, 2*pi*b0*r0/mu0, 0.0_dp, 0.0_dp, 0.0_dp
            write (unit, '(a)') ' m n r/[m] z/[m] (phib-phi)*nper/twopi bmn/[T]'
            write (unit, '(2i5,4es24.16)') 0, 0, r0, 0.0_dp, 0.0_dp, b0
            write (unit, '(2i5,4es24.16)') 1, 0, a*sqrt(s), a*sqrt(s), 0.0_dp, -eps0*s*b0
        end do
        close (unit)
    end subroutine write_field

    subroutine check(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (.not. ok) then
            failures = failures + 1
            print '(2a)', 'FAIL: ', what
        end if
    end subroutine check
end program test_fow_drive
