program test_edge_wall_torus
    ! Thermal test ions in the torus with a poloidal limiter
    ! (docs/edge-wall-loads.md):
    !   invariants  energy and toroidal canonical momentum along a drifting
    !               trapped orbit of the generated guiding-centre leaf;
    !   balance     births per shell against the source S0 n(r)/n_sep and
    !               the outflow of all surfaces against the source rate;
    !   slab_limit  at r/r0 = 1e-5 the limiter receives S0 pi r0 per face
    !               and the slab continuum loss time and energy;
    !   trapped     collisionless, drift-free confined fraction against the
    !               mirror-trapped fraction from field-line quadrature.
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use milca_dk_collop, only: collop_species_t, collop_qe, collop_nuhat, collop_vth
    use milca_edge_wall_slab, only: wall_slab_t, wall_slab_solve, WALL_SLAB_OK
    use milca_edge_wall_torus
    use milca_edge_torus_orbit_leaves, only: torus_gc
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
    case ('slab_limit')
        call slab_limit()
    case ('trapped')
        call trapped()
    case default
        error stop 'usage: test_edge_wall_torus invariants|balance|slab_limit|trapped'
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
            lambda_t=1e6_dp, radial_bins=2)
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

    subroutine require(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (.not. ok) then
            print '(a)', 'FAILED: '//what
            error stop 1
        end if
    end subroutine require
end program test_edge_wall_torus
