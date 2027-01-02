program test_edge_wall_torus
    ! Thermal test ions in the torus with a poloidal limiter
    ! (docs/edge-wall-loads.md):
    !   invariants  energy and toroidal canonical momentum along a drifting
    !               trapped orbit of the generated guiding-centre leaf;
    !   balance     births per shell against the source S0 n(r)/n_sep and
    !               the outflow of all surfaces against the source rate;
    !   logarithm   without a given Coulomb logarithm that of the plasma at the place of the ion;
    !   slab_limit  at r/r0 = 1e-5 the limiter receives S0 pi r0 per face
    !               and the slab continuum loss time and energy;
    !   trapped     collisionless, drift-free confined fraction against the
    !               mirror-trapped fraction from field-line quadrature;
    !   b1_spline   the interpolated B1 background against B1 at random points;
    !   b1_energy   without collisions, kinetic plus Z e Phi at the boundaries
    !               equals its birth value (E x B, parallel E and sheath drop);
    !   flow_kick   collisions with a flowing Maxwellian relax to its mean flow
    !               and temperature;
    !   core_resolution (slow)  the W05 core loss at time steps 0.08 and 0.02,
    !               each extrapolated with its half.
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use milca_dk_collop, only: collop_species_t, collop_qe, collop_nuhat, collop_vth
    use milca_edge_wall_slab, only: wall_slab_t, wall_slab_solve, WALL_SLAB_OK
    use milca_edge_wall_torus
    use milca_edge_torus_orbit_leaves, only: torus_gc
    use milca_edge_background, only: b1_t, b1_state_t, b1_chart_point, B1_OK
    use fortnum_rng, only: rng_t, rng_uniform
    use milca_edge_wall_mc, only: wall_mc_marker_rng
    implicit none
    real(dp), parameter :: pi = 4*atan(1.0_dp), edges(0:8) = [0.0_dp, 0.5_dp, 1.0_dp, &
        1.5_dp, 2.0_dp, 2.5_dp, 3.0_dp, 4.0_dp, 5.0_dp]
    real(dp), parameter :: md = 3.3435837768e-27_dp, km = md/collop_qe
    character(len=32) :: check

    call get_command_argument(1, check)
    select case (trim(check))
    case ('invariants')
        call invariants()
    case ('balance')
        call balance()
    case ('logarithm')
        call logarithm()
    case ('slab_limit')
        call slab_limit()
    case ('trapped')
        call trapped()
    case ('b1_spline')
        call b1_spline()
    case ('b1_energy')
        call b1_energy()
    case ('flow_kick')
        call flow_kick()
    case ('core_resolution')
        call core_resolution()
    case default
        error stop 'usage: test_edge_wall_torus invariants|balance|logarithm|slab_limit|trapped|'// &
            'b1_spline|b1_energy|flow_kick|core_resolution'
    end select
    print '(a)', 'edge wall torus: '//trim(check)

contains

    ! Deuteron at 20 eV in 1 T, r0 = 1 m, q = 3, r = 0.25 m, born at the
    ! outboard midplane with v_par/v = 0.2 (trapped); 2e5 RK4 steps.
    subroutine invariants()
        real(dp) :: y(4), v, mw, e0, p0, d(5), dt, lo, hi, k1(4), k2(4), k3(4), k4(4)
        integer :: k
        v = sqrt(2*20*collop_qe/md)
        y = [0.25_dp, 0.0_dp, 0.0_dp, 0.2_dp*v]
        call torus_gc(y(1), y(2), y(4), 0.0_dp, km, 1.0_dp, 1.0_dp, 3.0_dp, d(1), d(2), d(3), &
            d(4), d(5))
        mw = km*v**2*(1 - 0.2_dp**2)/(2*d(5))
        e0 = energy(y, mw)
        p0 = pphi(y)
        dt = 0.01_dp*3/v
        lo = y(2)
        hi = y(2)
        do k = 1, 200000
            k1 = rate(y, mw)
            k2 = rate(y + dt/2*k1, mw)
            k3 = rate(y + dt/2*k2, mw)
            k4 = rate(y + dt*k3, mw)
            y = y + dt/6*(k1 + 2*k2 + 2*k3 + k4)
            lo = min(lo, y(2))
            hi = max(hi, y(2))
        end do
        print '(a,2es10.2)', 'relative drift of energy and p_phi', abs(energy(y, mw)/e0 - 1), &
            abs(pphi(y)/p0 - 1)
        call require(hi - lo < pi, 'the orbit is trapped')
        call require(abs(energy(y, mw)/e0 - 1) < 1e-10_dp, 'energy conserved')
        call require(abs(pphi(y)/p0 - 1) < 1e-10_dp, 'toroidal canonical momentum conserved')
    end subroutine invariants

    ! u^2/2 + (mu/m) B for r0 = 1 m, b0 = 1 T, q = 3
    real(dp) function energy(z, mw)
        real(dp), intent(in) :: z(4), mw
        real(dp) :: d(5)
        call torus_gc(z(1), z(2), z(4), mw, km, 1.0_dp, 1.0_dp, 3.0_dp, d(1), d(2), d(3), &
            d(4), d(5))
        energy = z(4)**2/2 + mw*d(5)/km
    end function energy

    ! m R b_phi v_par/(Ze) + b0 r^2/(2 q): Helander and Sigmar (2002), Eq. (7.19)
    real(dp) function pphi(z)
        real(dp), intent(in) :: z(4)
        pphi = km*(1 + z(1)*cos(z(2)))*z(4)/sqrt(1 + (z(1)/3)**2) + z(1)**2/6
    end function pphi

    ! (r, theta, phi, v_par) rates
    function rate(z, mw) result(f)
        real(dp), intent(in) :: z(4), mw
        real(dp) :: f(4), bmod
        call torus_gc(z(1), z(2), z(4), mw, km, 1.0_dp, 1.0_dp, 3.0_dp, f(1), f(3), f(2), &
            f(4), bmod)
    end function rate

    ! W05-like torus at nu* = 1: births per shell against S0 <n/n_sep>, and
    ! the surface outflow against the source rate.
    subroutine balance()
        type(wall_torus_t) :: c
        type(wall_torus_result_t) :: res
        real(dp) :: g, g_se, q, q_se, s_avg, out
        integer :: b, status
        c = wall_torus_t(n_sep=3e18_dp)
        call wall_torus_run(c, 20000, 0.04_dp, 5_int64, res, status)
        call require(status == TORUS_OK .and. res%stuck == 0, 'torus run')
        call require(count(res%s(1, :) > 0 .and. res%surface == TORUS_WALL) > 0, &
            'drifts carry ions to the wall')
        call require(count(res%s(1, :) > 0 .and. res%surface == TORUS_CORE) > 0, &
            'drifts carry ions into the core')
        out = 0
        do b = 1, size(res%surface)
            call wall_torus_flux(res, b, g, g_se, q, q_se)
            if (res%surface(b) <= TORUS_CORE) out = out + g*res%measure(b)
            if (res%surface(b) /= TORUS_BORN) cycle
            ! exact shell average of S0 exp(-(r - a)/lambda) with weight r
            s_avg = c%source*shell_average(res%lo(b), res%hi(b), c%r_lcfs, c%lambda_n)
            call require(abs(g - s_avg) < 4*g_se, 'births per shell follow the source')
        end do
        call require(abs(out/res%source_rate - 1) < 1e-12_dp, 'outflow equals the source')
    end subroutine balance

    ! Formulary of the NRL (2018), page 34, for one kind of ions: 23 - ln(Z^3 sqrt(2 n)/T^1.5) with n in
    ! cm^-3, T in eV. Its constant is 0.44 below that of the code. Equal markers with the logarithm given
    ! and taken from a uniform plasma have equal fates, with another one they have not
    subroutine logarithm()
        type(collop_species_t) :: ions
        type(wall_torus_t) :: c
        type(wall_torus_result_t) :: own, given, fixed
        type(b1_t) :: b
        real(dp) :: value, kappa
        integer :: status
        ions = collop_species_t(m=md, z=1.0_dp, n=1e19_dp, t=20*collop_qe)
        value = wall_logarithm(ions, 0.0_dp)
        print '(a, 2f9.4)', 'Coulomb logarithm, formulary', value, 23 - log(sqrt(2e13_dp)/20**1.5_dp)
        call require(abs(value - (23 - log(sqrt(2e13_dp)/20**1.5_dp)) - 0.4388_dp) < 1e-3_dp, 'formulary')
        call require(abs(wall_logarithm(ions, 15.0_dp) - 15) <= 0, 'given logarithm')
        c = wall_torus_t(n_sep=1e19_dp, lambda_n=1e30_dp, lambda_t=1e30_dp)
        call wall_torus_run(c, 2000, 0.04_dp, 5_int64, own, status)
        call require(status == TORUS_OK .and. own%stuck == 0, 'torus run')
        c%coulomb_log = value
        call wall_torus_run(c, 2000, 0.04_dp, 5_int64, given, status)
        c%coulomb_log = 15
        call wall_torus_run(c, 2000, 0.04_dp, 5_int64, fixed, status)
        call require(maxval(abs(own%s - given%s)) < 1e-6_dp*maxval(abs(given%s)), 'logarithm of the plasma')
        call require(maxval(abs(fixed%s - given%s)) > 1e-3_dp*maxval(abs(given%s)), 'logarithm without effect')
        ! Electrons: conduction alone gives T_u^(7/2) = 7 q l/(2 kappa0), the target is cold. The usual
        ! coefficient 2400 W/m/eV^3.5 at 13 and the electron formula of docs/bootstrap-current.md
        b = b1_t(n_sep=1e20_dp, q_sep=1e8_dp)
        call wall_b1_logarithm(b, 50.0_dp, value, status)
        kappa = 2400*13/value
        print '(a, 2f9.4)', 'logarithm of the electrons, from conduction', value, &
            31.3_dp - log(sqrt(1e20_dp)/(3.5_dp*1e8_dp*50/kappa)**(2.0_dp/7))
        call require(status == B1_OK .and. abs(value - (31.3_dp - log(sqrt(1e20_dp)/ &
            (3.5_dp*1e8_dp*50/kappa)**(2.0_dp/7)))) < 0.1_dp, 'electrons of the tube')
    end subroutine logarithm

    pure real(dp) function shell_average(lo, hi, a, lam)
        real(dp), intent(in) :: lo, hi, a, lam
        ! int r exp(-(r - a)/lam) dr = -lam (r + lam) exp(-(r - a)/lam)
        shell_average = lam*((lo + lam)*exp(-(lo - a)/lam) - (hi + lam)*exp(-(hi - a)/lam))/ &
            ((hi**2 - lo**2)/2)
    end function shell_average

    ! r/r0 = 1e-5 with flat profiles: no drift, no mirror. Monte Carlo at
    ! dt and dt/2 extrapolated against the slab of half length pi r0 sqrt(1 +
    ! (r/(q r0))^2) at nu* = 1 (r varies by 1e-5 across the shell).
    subroutine slab_limit()
        type(wall_torus_t) :: c
        type(wall_torus_result_t) :: m1, m2
        type(collop_species_t) :: sp
        type(wall_slab_t) :: ref
        real(dp) :: l, nu1, est(2, 2), se(2, 2), tau, tau_se, en, en_se, g, g_se, q, q_se, a(2)
        integer :: status, b, j
        c = wall_torus_t(r0=1e4_dp, b0=1e6_dp, r_lcfs=0.1_dp, r_wall=0.1001_dp, lambda_n=1e6_dp, &
            lambda_t=1e6_dp, radial_bins=2, coulomb_log=15.0_dp)
        l = pi*c%r0*sqrt(1 + (0.10005_dp/(c%qs*c%r0))**2)
        sp = collop_species_t(m=c%mass, z=c%charge_number, n=1e19_dp, t=c%t_sep)
        nu1 = 2*l*collop_nuhat(sp, sp, c%coulomb_log)/collop_vth(sp)
        c%n_sep = 1e19_dp/nu1
        sp%n = c%n_sep
        call wall_slab_solve(sp, c%coulomb_log, l, edges, 5, 32, ref, status)
        call require(status == WALL_SLAB_OK, 'continuum solve')
        call wall_torus_run(c, 40000, 0.04_dp, 11_int64, m1, status)
        call require(status == TORUS_OK .and. m1%stuck == 0, 'torus run')
        call wall_torus_run(c, 40000, 0.02_dp, 12_int64, m2, status)
        call require(status == TORUS_OK .and. m2%stuck == 0, 'torus run')
        ! only ions born within a gyroradius-sized orbit width (1e-9 m) of the
        ! shell edges leave radially
        call require(sum(m1%s(1, :), mask=m1%surface == TORUS_WALL .or. &
            m1%surface == TORUS_CORE) < 1e-3_dp*m1%markers, 'no drift losses')
        ! loss time and energy per lost ion over both limiter faces
        call means(m1, c%t_sep, est(:, 1), se(:, 1))
        call means(m2, c%t_sep, est(:, 2), se(:, 2))
        tau = 2*est(1, 2) - est(1, 1)
        tau_se = hypot(2*se(1, 2), se(1, 1))
        en = 2*est(2, 2) - est(2, 1)
        en_se = hypot(2*se(2, 2), se(2, 1))
        print '(a,4es12.4)', 'tau [s] MC, se, continuum; energy [T] MC', tau, tau_se, ref%tau, en
        print '(a,2es12.4)', 'energy se, continuum', en_se, ref%energy
        call require(abs(tau - ref%tau) < 4*tau_se + 2e-3_dp*ref%tau, &
            'loss time against the slab continuum')
        call require(abs(en - ref%energy) < 4*en_se + 2e-3_dp*ref%energy, &
            'energy per lost ion against the slab continuum')
        do b = 1, size(m2%surface)
            if (m2%surface(b) > TORUS_LIMITER_PLUS) cycle
            call wall_torus_flux(m2, b, g, g_se, q, q_se)
            call require(abs(g - c%source*pi*c%r0) < 4*g_se, 'flux S0 pi r0 per face')
        end do
        a = 0
        do j = 1, 2
            a(j) = sum(m2%s(1, :), mask=m2%surface == j)
        end do
        call require(abs(a(1) - a(2)) < 4*sqrt(a(1) + a(2)), 'faces receive equal shares')
    end subroutine slab_limit

    ! Mean exit time [s] and energy [T] over the limiter faces.
    subroutine means(res, t, est, se)
        type(wall_torus_result_t), intent(in) :: res
        real(dp), intent(in) :: t
        real(dp), intent(out) :: est(2), se(2)
        real(dp) :: n, s(5)
        integer :: b
        s = 0
        do b = 1, size(res%surface)
            if (res%surface(b) > TORUS_LIMITER_PLUS) cycle
            s = s + res%s(:, b)
        end do
        n = s(1)
        est = [s(4), s(2)/t]/n
        se = sqrt(max([s(5), s(3)/t**2]/n - est**2, 0.0_dp)/(n - 1))
    end subroutine means

    ! Collisionless, drift-free (B0 = 1e6 T) ions born in r0 = 1, q = 3,
    ! 0.1 < r < 0.5 in four shells, followed for 100 transit times
    ! 2 pi r0/v_t: the confined fraction per shell against the trapped
    ! fraction of field-line quadrature.
    subroutine trapped()
        type(wall_torus_t) :: c
        type(wall_torus_result_t) :: res
        real(dp) :: f, f_se, ft, xg(4), wg(4), r
        integer :: status, j, k, born, conf
        c = wall_torus_t(b0=1e6_dp, r_lcfs=0.1_dp, r_wall=0.5_dp, n_sep=0.0_dp, &
            lambda_n=1e6_dp, lambda_t=1e6_dp, radial_bins=4)
        c%t_max = 100*2*pi*c%r0/sqrt(2*c%t_sep/c%mass)
        call wall_torus_run(c, 40000, 0.04_dp, 21_int64, res, status)
        call require(status == TORUS_OK .and. res%stuck == 0, 'torus run')
        born = findloc(res%surface, TORUS_BORN, dim=1) - 1
        conf = findloc(res%surface, TORUS_CONFINED, dim=1) - 1
        xg = [-0.8611363115940526_dp, -0.3399810435848563_dp, 0.3399810435848563_dp, &
            0.8611363115940526_dp]
        wg = [0.3478548451374538_dp, 0.6521451548625461_dp, 0.6521451548625461_dp, &
            0.3478548451374538_dp]
        do j = 1, 4
            ft = 0
            do k = 1, 4
                r = res%lo(born + j) + (res%hi(born + j) - res%lo(born + j))*(xg(k) + 1)/2
                ft = ft + wg(k)*(res%hi(born + j) - res%lo(born + j))/2*r*trapped_fraction(r, &
                    c%r0, c%qs)
            end do
            ft = ft/((res%hi(born + j)**2 - res%lo(born + j)**2)/2)
            f = res%s(1, conf + j)/res%s(1, born + j)
            f_se = sqrt(f*(1 - f)/res%s(1, born + j))
            print '(a,f6.3,a,f8.5,a,f8.5,a,f8.5)', 'r/r0 ', (res%lo(born + j) + &
                res%hi(born + j))/2, ' trapped ', ft, ' Monte Carlo ', f, ' +- ', f_se
            call require(abs(f - ft) < 4*f_se + 2e-3_dp, 'confined fraction = trapped fraction')
        end do
    end subroutine trapped

    ! Volume average over a flux surface of sqrt(1 - B/B_c): B_c is the lower
    ! of the largest fields between the point and either limiter face along
    ! its field line (Helander and Sigmar 2002, p. 129, for one well). Lines
    ! are labelled by theta at phi = 0 and integrated in phi by RK4;
    ! dV ~ R(theta)^2/R(theta_0) dtheta_0 dphi because the field-line map
    ! has Jacobian dtheta/dtheta_0 = R(theta)/R(theta_0).
    real(dp) function trapped_fraction(r, r0, qs)
        real(dp), intent(in) :: r, r0, qs
        integer, parameter :: nl = 256, nphi = 4000
        real(dp) :: th(0:nphi), bb(0:nphi), left(0:nphi), right(0:nphi), h, t, k1, k2, k3, &
            k4, w, num, den, th0
        integer :: i, j
        h = 2*pi/nphi
        num = 0
        den = 0
        do i = 1, nl
            th0 = 2*pi*(i - 0.5_dp)/nl
            th(0) = th0
            do j = 1, nphi
                t = th(j - 1)
                k1 = (r0 + r*cos(t))/(qs*r0)
                k2 = (r0 + r*cos(t + h/2*k1))/(qs*r0)
                k3 = (r0 + r*cos(t + h/2*k2))/(qs*r0)
                k4 = (r0 + r*cos(t + h*k3))/(qs*r0)
                th(j) = t + h/6*(k1 + 2*k2 + 2*k3 + k4)
            end do
            ! B ~ 1/R on the surface
            bb = 1/(r0 + r*cos(th))
            left(0) = bb(0)
            do j = 1, nphi
                left(j) = max(left(j - 1), bb(j))
            end do
            right(nphi) = bb(nphi)
            do j = nphi - 1, 0, -1
                right(j) = max(right(j + 1), bb(j))
            end do
            do j = 0, nphi
                w = merge(0.5_dp, 1.0_dp, j == 0 .or. j == nphi)*(r0 + r*cos(th(j)))**2/ &
                    (r0 + r*cos(th0))
                num = num + w*sqrt(max(1 - bb(j)/min(left(j), right(j)), 0.0_dp))
                den = den + w
            end do
        end do
        trapped_fraction = num/den
    end function trapped_fraction

    ! W02 torus background of the benchmark: r0 = 1 m, q = 3, B0 = 2 T,
    ! r_lcfs = 0.5 m, r_wall = 0.55 m, n_sep = 1e19 m^-3, q_sep = 1e8 W/m^2.
    subroutine w02_background(c, bg, nodes)
        type(wall_torus_t), intent(out) :: c
        type(wall_torus_background_t), intent(out) :: bg
        integer, intent(in) :: nodes(3)
        integer :: status
        c = wall_torus_t(b0=2.0_dp, r_lcfs=0.5_dp, r_wall=0.55_dp, coulomb_log=12.0_dp)
        call wall_torus_b1_build(c, b1_t(n_sep=1e19_dp, q_sep=1e8_dp, lnlambda=12.0_dp), &
            nodes(1), nodes(2), nodes(3), bg, status)
        call require(status == TORUS_OK, 'B1 background')
    end subroutine w02_background

    ! Points at least 0.05 rad in phi from the faces and 0.05 L from the
    ! stagnation point, where B1 has a kink: relative error of Phi, n, T and
    ! of the flow over the sound speed.
    subroutine b1_spline()
        type(wall_torus_t) :: c
        type(wall_torus_background_t) :: bg
        type(b1_state_t) :: st
        type(rng_t) :: g
        real(dp) :: x(3), f(4), err(4), u
        integer :: k, status, j
        call w02_background(c, bg, [21, 64, 129])
        err = 0
        k = 0
        do j = 1, 4000
            call wall_mc_marker_rng(7_int64, j, g)
            call rng_uniform(g, u)
            x(1) = c%r_lcfs + (c%r_wall - c%r_lcfs)*u
            call rng_uniform(g, u)
            x(2) = 2*pi*u
            call rng_uniform(g, u)
            x(3) = 0.05_dp + (2*pi - 0.1_dp)*u
            call b1_chart_point(bg%b1, x, st, status)
            call require(status == B1_OK, 'B1 point')
            if (abs(st%s_target - st%half_length) < 0.05_dp*st%half_length) cycle
            k = k + 1
            call wall_torus_b1_eval(bg, x(1), x(2), x(3), f)
            err = max(err, abs(f - [st%phi, st%n, st%t, st%u_par])/ &
                [abs(st%phi), st%n, st%t, sqrt(2*st%t/c%mass)])
        end do
        print '(a,i0,a,4es10.2)', 'max relative error at ', k, ' points (Phi, n, T, u/c_s)', err
        call require(all(err < 2e-3_dp), 'spline reproduces B1')
    end subroutine b1_spline

    ! Collisions off (Coulomb logarithm 1e-12), markers followed for 20
    ! transits: the summed energy against the wall at all boundaries and of
    ! the confined markers equals the summed birth energy.
    subroutine b1_energy()
        type(wall_torus_t) :: c
        type(wall_torus_background_t) :: bg
        type(wall_torus_result_t) :: res
        real(dp) :: born, out
        integer :: status
        call w02_background(c, bg, [21, 64, 129])
        c%coulomb_log = 1e-12_dp
        c%t_max = 20*2*pi*c%r0/sqrt(2*150*collop_qe/c%mass)
        call wall_torus_run(c, 4000, 0.02_dp, 3_int64, res, status, bg)
        call require(status == TORUS_OK .and. res%stuck == 0, 'torus run')
        born = sum(res%s(2, :), mask=res%surface == TORUS_BORN)
        out = sum(res%s(2, :), mask=res%surface <= TORUS_CONFINED)
        print '(a,es10.2)', 'relative energy change', out/born - 1
        call require(abs(out/born - 1) < 1e-6_dp, 'energy against the wall conserved')
        call require(sum(res%s(2, :), mask=res%surface == TORUS_LIMITER_MINUS)/ &
            sum(res%s(1, :), mask=res%surface == TORUS_LIMITER_MINUS) > &
            (1.5_dp + bg%b1%phi_sheath)*100*collop_qe, 'ions gain the sheath drop')
    end subroutine b1_energy

    ! 20000 ions at rest in a background of v_t = 1e5 m/s and flow 0.7 v_t,
    ! 40 collision times in steps of 0.02/nuhat: mean parallel velocity,
    ! parallel and perpendicular temperature of the shifted Maxwellian.
    subroutine flow_kick()
        type(rng_t) :: g
        real(dp), parameter :: vt = 1e5_dp, flow = 0.7_dp*vt, nuhat = 1e4_dp
        real(dp) :: u, vp2, s(5), mu, var, perp, n
        integer :: m, k
        s = 0
        do m = 1, 20000
            call wall_mc_marker_rng(9_int64, m, g)
            u = 0
            vp2 = 0.5_dp*vt**2
            do k = 1, 2000
                call wall_torus_collide(flow, vt, nuhat, 0.02_dp/nuhat, 0.02_dp, g, u, vp2)
            end do
            s = s + [u, u**2, vp2, vp2**2, 1.0_dp]
        end do
        n = s(5)
        mu = s(1)/n
        var = s(2)/n - mu**2
        perp = s(3)/n
        print '(a,3f9.5)', 'flow/v_t, <(u-U)^2>/v_t^2, <v_perp^2>/v_t^2', mu/vt, var/vt**2, &
            perp/vt**2
        call require(abs(mu - flow) < 4*sqrt(var/n) + 2e-3_dp*vt, 'mean flow')
        call require(abs(var/vt**2 - 0.5_dp) < 4*sqrt(2.0_dp/n)*0.5_dp + 0.01_dp, &
            'parallel temperature')
        call require(abs(perp/vt**2 - 1) < 4*sqrt(1.0_dp/n) + 0.01_dp, &
            'perpendicular temperature')
    end subroutine flow_kick

    ! W05 at nu* = 1: core loss with dt_factor 0.08 and 0.02, each
    ! extrapolated with its half, within four standard errors.
    subroutine core_resolution()
        type(wall_torus_t) :: c
        real(dp) :: f(2), se(2)
        integer :: j
        c = wall_torus_t(n_sep=3e18_dp)
        do j = 1, 2
            call core_share(c, merge(0.08_dp, 0.02_dp, j == 1), f(j), se(j))
        end do
        print '(a,4f9.5)', 'core loss at dt_factor 0.08, 0.02 and standard errors', f, se
        call require(abs(f(1) - f(2)) < 4*hypot(se(1), se(2)), 'core loss converged in dt')
    end subroutine core_resolution

    subroutine core_share(c, dtf, f, se)
        type(wall_torus_t), intent(in) :: c
        real(dp), intent(in) :: dtf
        real(dp), intent(out) :: f, se
        type(wall_torus_result_t) :: r1, r2
        real(dp) :: a(2)
        integer :: status
        call wall_torus_run(c, 100000, dtf, 31_int64, r1, status)
        call require(status == TORUS_OK .and. r1%stuck == 0, 'torus run')
        call wall_torus_run(c, 100000, dtf/2, 32_int64, r2, status)
        call require(status == TORUS_OK .and. r2%stuck == 0, 'torus run')
        a = [sum(r1%s(1, :), mask=r1%surface == TORUS_CORE)/r1%markers, &
            sum(r2%s(1, :), mask=r2%surface == TORUS_CORE)/r2%markers]
        f = 2*a(2) - a(1)
        se = hypot(2*sqrt(a(2)*(1 - a(2))/r2%markers), sqrt(a(1)*(1 - a(1))/r1%markers))
    end subroutine core_share

    subroutine require(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (.not. ok) then
            print '(a)', 'FAILED: '//what
            error stop 1
        end if
    end subroutine require
end program test_edge_wall_torus
