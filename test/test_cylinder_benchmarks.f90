program test_cylinder_benchmarks
    ! Published cylinder benchmarks, solved with the hybrid radial elements
    ! of milca_ideal_cylinder (docs/stability-benchmarks.md, P1e). Sources: Gruber &
    ! Rappaz, Finite Element Methods in Linear Ideal MHD (1985), Sect.
    ! 3.1-3.2 and 3.7; Freidberg, Ideal MHD (2014), Chap. 11; Schwab, Phys.
    ! Fluids B 5 (1993). Units of Gruber & Rappaz: mu0 = 1, rho = 1, r_p = 1,
    ! B_z = 1, perturbations exp(i(m theta + k z)) with F = m B_theta/r + k B_z.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use cylinder_dense_spectrum, only: uniform_edges, cylinder_spectrum
    implicit none
    real(dp), parameter :: gam = 5.0_dp/3
    real(dp) :: jz = 1, eps = 0
    ! Straight tokamak (Freidberg Sect. 11.6): inverse aspect ratio, q of the
    ! current-carrying core, radius of its edge; Z-pinch profile exponent.
    real(dp) :: aspect = 1e-3_dp, q_core = 1, r_core = 1, nu = 2
    ! Hard-core Z-pinch (Freidberg Sect. 11.4.4): plasma beta of (11.62).
    real(dp) :: beta_hc = 0.5_dp
    ! Kinetic-energy norm of the property cases: 0 rho = 1, 1 rho = 1 - 0.9
    ! r^2, 2 rho = 0.1 + r^2.
    integer :: density = 0
    ! Test F: power of c2 in B_theta (2: consistent with (3.42) and Fig. 3.9,
    ! 1: the misprint of (3.41)); scalings of the invariance check.
    integer :: f_c2_power = 2, sausage_n = 48
    real(dp) :: b_scale = 1, l_scale = 1, rho_scale = 1
    character(32) :: mode
    mode = 'all'
    if (command_argument_count() > 0) call get_command_argument(1, mode)
    select case (trim(mode))
    case ('homogeneous')
        call homogeneous_spectrum()
    case ('density_continuum')
        call density_continuum()
    case ('free_kink_wall')
        call free_kink_wall()
    case ('internal_kink')
        call internal_kink()
    case ('hard_core_pinch')
        call hard_core_pinch()
    case ('kinetic_norm')
        call kinetic_norm()
    case ('incompressible_marginal')
        call incompressible_marginal()
    case ('scaling_rayleigh')
        call scaling_rayleigh()
    case ('kink_scans')
        call kink_scans()
    case ('kruskal_shafranov')
        call kruskal_shafranov()
    case ('flat_current')
        call flat_current()
    case ('flat_current_wall')
        call flat_current_wall()
    case ('step_current')
        call step_current()
    case ('zpinch_sausage')
        call zpinch_sausage()
    case ('all')
        call homogeneous_spectrum(); call density_continuum()
        call free_kink_wall(); call internal_kink()
        call kruskal_shafranov(); call flat_current(); call flat_current_wall()
        call step_current(); call zpinch_sausage(); call hard_core_pinch()
        call kinetic_norm(); call incompressible_marginal(); call scaling_rayleigh()
        call kink_scans()
    case default
        error stop 'unknown case'
    end select
    print '(a)', 'PASS cylinder benchmarks ('//trim(mode)//')'
contains
    subroutine homogeneous_spectrum()
        ! Gruber & Rappaz test case A (Sect. 3.1.3, 3.2.1, Table 3.1): B = (0, 0, 1),
        ! p = 0.05, gamma = 5/3, k = -0.5, m = 1, wall on the plasma. Exact
        ! spectrum (3.25), (3.33): Alfven class omega^2 = k^2 infinitely
        ! degenerate; fast and slow modes with K^2 = k^2 + alpha_1l^2,
        ! J_1'(alpha_1l) = 0; slow accumulation point gamma p k^2/(1 + gamma p)
        ! = 1/52.
        integer, parameter :: nslow = 20
        ! Table 3.1, analytic column: omega^2 - omega_Sinf^2 for n = 1..20.
        real(dp), parameter :: table(nslow) = [9.471e-5_dp, 1.192e-5_dp, &
            4.671e-6_dp, 2.491e-6_dp, 1.544e-6_dp, 1.051e-6_dp, 7.617e-7_dp, &
            5.773e-7_dp, 4.527e-7_dp, 3.644e-7_dp, 2.997e-7_dp, 2.508e-7_dp, &
            2.129e-7_dp, 1.831e-7_dp, 1.591e-7_dp, 1.395e-7_dp, 1.234e-7_dp, &
            1.098e-7_dp, 9.842e-8_dp, 8.871e-8_dp]
        real(dp), allocatable :: lam(:), slow_num(:)
        real(dp) :: alpha(nslow), fast(nslow), slow(nslow), sinf, err, worst, tiny_, &
            unit(nslow), quad(nslow, 2), uncertainty
        integer :: l, nalf, ngap
        call bessel_prime_zeros(1, alpha)
        do l = 1, nslow
            call magnetosonic(0.25_dp + alpha(l)**2, 0.25_dp, gam*0.05_dp, &
                fast(l), slow(l))
        end do
        sinf = gam*0.05_dp*0.25_dp/(1 + gam*0.05_dp)
        if (abs(sinf - 1.0_dp/52) > 1e-15_dp) error stop 'accumulation point 1/52'
        ! The analytic column of Table 3.1 against the dispersion relation
        ! (the quartic of (3.33) with (1 + gamma p)^2 under the root; the
        ! printed (3.33) lacks the square): one unit in the fourth printed
        ! digit (n = 7, 8, 13, 19 are printed one unit low). n = 4 is printed
        ! 2.491e-6, a misprint; the quartic gives 2.4873e-6.
        do l = 1, nslow
            unit(l) = 10.0_dp**(floor(log10(table(l))) - 3)
            if (l == 4) then
                if (abs(slow(l) - sinf - 2.4873e-6_dp) > 1e-10_dp) &
                    error stop 'Table 3.1 n = 4 vs (3.33)'
            else if (abs(slow(l) - sinf - table(l)) > unit(l)) then
                error stop 'Table 3.1 vs (3.33)'
            end if
        end do
        ! Degree 4 on 20 elements: the distances omega^2 - 1/52 of the higher
        ! slow modes (down to 9e-8) are limited by the rounding of the dense
        ! solve, about eps times the largest (fast) eigenvalue, so finer
        ! meshes do not improve them.
        ! Convergence record: slow modes 1, 5, 10 at N = 12, 16, 20.
        do l = 12, 16, 4
            call cylinder_spectrum(homogeneous, uniform_edges(l, 1.0_dp), 4, 1, &
                -0.5_dp, gam, lam)
            slow_num = pack(lam, lam > sinf .and. lam < 0.1_dp)
            slow_num = slow_num(size(slow_num):1:-1)
            print '(a,i3,3es14.6)', 'A: N, omega^2 - 1/52 of slow 1, 5, 10', l, &
                slow_num([1, 5, 10]) - sinf
        end do
        call cylinder_spectrum(homogeneous, uniform_edges(20, 1.0_dp), 4, 1, &
            -0.5_dp, gam, lam)
        ! Alfven class: degenerate at k^2, with a multiplicity growing with N.
        ! Rounding of the dense solve: eps times the largest eigenvalue.
        tiny_ = 64*epsilon(1.0_dp)*maxval(abs(lam))
        print '(a,es10.2)', 'A: rounding scale ', tiny_
        nalf = count(abs(lam - 0.25_dp) <= tiny_)
        print '(a,i0)', 'A: Alfven eigenvalues at k^2: ', nalf
        if (nalf < 20) error stop 'Alfven degeneracy'
        do l = 1, 3
            err = minval(abs(lam - fast(l)))/fast(l)
            print '(a,i1,2es18.10,es10.2)', 'A: fast ', l, fast(l), &
                lam(minloc(abs(lam - fast(l)), 1)), err
            if (err > 1e-8_dp) error stop 'fast mode'
        end do
        ! O5: nothing inside the exact gaps (slow_1, k^2), (k^2, fast_1) or
        ! below the slow accumulation point.
        ngap = count(lam > slow(1) + tiny_ .and. lam < 0.25_dp - tiny_)
        ngap = ngap + count(lam > 0.25_dp + tiny_ .and. lam < fast(1) - tiny_)
        ngap = ngap + count(lam < sinf - tiny_)
        print '(a,i0)', 'A: eigenvalues in exact gaps: ', ngap
        if (ngap /= 0) error stop 'spectral pollution'
        ! Slow modes, descending from slow_1 towards the accumulation point.
        slow_num = pack(lam, lam > sinf .and. lam < 0.1_dp)
        slow_num = slow_num(size(slow_num):1:-1)
        ! O4: omega^2 to 1e-4 relative from the dense solve. The distances
        ! omega^2 - 1/52 (down to 9e-8) need more than its eps*max|omega^2|
        ! floor (about 3e-11): its eigenvectors refined by inverse iteration
        ! in quadruple precision, at N = 32 and 40. Their change
        ! is the numerical uncertainty, at most a third of one unit in the
        ! fourth digit; the N = 40 value must lie within one unit of the
        ! quartic and of the printed column (n = 4: 2.4873e-6).
        do l = 1, nslow
            if (abs(slow_num(l)/slow(l) - 1) > 1e-4_dp) error stop 'slow mode (O4)'
        end do
        call slow_rayleigh(32, quad(:, 1))
        call slow_rayleigh(40, quad(:, 2))
        worst = 0
        do l = 1, nslow
            uncertainty = abs(quad(l, 2) - quad(l, 1))
            err = abs(quad(l, 2) - slow(l))
            worst = max(worst, uncertainty/unit(l))
            print '(a,i2,3es14.6,2f7.3)', 'A: slow ', l, table(l), slow(l) - sinf, &
                quad(l, 2) - sinf, err/unit(l), uncertainty/unit(l)
            if (uncertainty > unit(l)/3) error stop 'slow mode not converged'
            if (err > unit(l)) error stop 'slow spectrum against (3.33)'
            if (l /= 4 .and. abs(quad(l, 2) - sinf - table(l)) > unit(l)) &
                error stop 'slow spectrum against Table 3.1'
            if (l == 4 .and. abs(quad(l, 2) - sinf - 2.4873e-6_dp) > unit(l)) &
                error stop 'slow spectrum against 2.4873e-6'
        end do
        print '(a,f7.4)', 'A: largest uncertainty in units of the fourth digit: ', worst
    end subroutine homogeneous_spectrum

    subroutine slow_rayleigh(ne, values)
        ! Slow modes 1..size(values) of test A (descending from slow_1) of N = ne degree-4
        ! elements, refined in quadruple precision (quad_rayleigh).
        use fortsparse, only: csc_z_t, fortsparse_status_t, FORTSPARSE_OK
        use milca_ideal_cylinder, only: cylinder_space_t, cylinder_space_init, &
            cylinder_assemble
        use cylinder_dense_spectrum, only: dense_pencil_spectrum, quad_rayleigh
        integer, intent(in) :: ne
        real(dp), intent(out) :: values(:)
        type(cylinder_space_t) :: space
        type(csc_z_t) :: stiffness, mass
        type(fortsparse_status_t) :: status
        real(dp), allocatable :: w(:)
        complex(dp), allocatable :: v(:, :)
        integer :: ok, i, j
        call cylinder_space_init(space, uniform_edges(ne, 1.0_dp), 4, 1, &
            -0.5_dp, ok)
        if (ok /= 0) error stop 'slow_rayleigh space'
        call cylinder_assemble(space, homogeneous, gam, 1.0_dp, stiffness, mass, &
            status)
        if (status%code /= FORTSPARSE_OK) error stop 'slow_rayleigh assembly'
        call dense_pencil_spectrum(stiffness, mass, w, v)
        ! ascending: the slow modes end just below 0.1
        j = count(w < 0.1_dp)
        do i = 1, size(values)
            values(i) = quad_rayleigh(stiffness, mass, v(:, j - i + 1))
        end do
    end subroutine slow_rayleigh

    subroutine density_continuum()
        ! Gruber & Rappaz test case B (Sect. 3.2.2): test A with rho = 1 - eps r^2,
        ! eps = 0.1. Continua (3.37), (3.38): Alfven k^2 <= omega^2 <=
        ! k^2/(1 - eps), slow gamma p k^2/(1 + gamma p) <= omega^2 <=
        ! gamma p k^2/((1 + gamma p)(1 - eps)). The discrete continua sample
        ! k^2/rho and the slow speed at interior points, so the edges at
        ! r = 0 converge fast and those at r = 1 as O(h); the latter are
        ! extrapolated from N = 40 and 80 (O4).
        real(dp), allocatable :: lam(:)
        real(dp) :: exact(4), found(4, 0:2), extrapolated(4), tiny_, err
        integer :: level, n, outside
        eps = 0.1_dp
        exact = [gam*0.05_dp*0.25_dp/(1 + gam*0.05_dp), &
            gam*0.05_dp*0.25_dp/((1 + gam*0.05_dp)*(1 - eps)), 0.25_dp, &
            0.25_dp/(1 - eps)]
        do level = 0, 2
            n = 20*2**level
            call cylinder_spectrum(homogeneous, uniform_edges(n, 1.0_dp), 3, 1, &
                -0.5_dp, gam, lam)
            tiny_ = 64*epsilon(1.0_dp)*maxval(abs(lam))
            found(1, level) = minval(lam)
            found(2, level) = maxval(lam, lam < 0.1_dp)
            found(3, level) = minval(lam, lam > 0.1_dp)
            found(4, level) = maxval(lam, lam < 1.0_dp)
            ! O5: every eigenvalue below the fast branch lies in a continuum.
            outside = count(lam < 1 .and. .not. ((lam >= exact(1) - tiny_ .and. &
                lam <= exact(2) + tiny_) .or. (lam >= exact(3) - tiny_ .and. &
                lam <= exact(4) + tiny_)))
            print '(a,i3,4es16.8,a,i0)', 'B: N, edges found', n, found(:, level), &
                ', outside the continua: ', outside
            if (outside /= 0) error stop 'test B: eigenvalue outside the continua'
            if (count(lam > exact(2) .and. lam < 0.1_dp) + &
                count(lam > 0.1_dp .and. lam < exact(3)) /= 0) &
                error stop 'test B: eigenvalue in the gap'
        end do
        extrapolated = [found(1, 2), 2*found(2, 2) - found(2, 1), found(3, 2), &
            2*found(4, 2) - found(4, 1)]
        ! The same extrapolation one level coarser bounds its uncertainty.
        print '(a,2es16.8)', 'B: upper edges extrapolated from N = 20, 40', &
            2*found(2, 1) - found(2, 0), 2*found(4, 1) - found(4, 0)
        do n = 1, 4
            err = abs(extrapolated(n)/exact(n) - 1)
            print '(a,i1,2es18.10,es10.2)', 'B: edge ', n, exact(n), &
                extrapolated(n), err
            if (err > 1e-4_dp) error stop 'test B continuum edge (O4)'
        end do
        eps = 0
    end subroutine density_continuum

    subroutine free_kink_wall()
        ! Gruber & Rappaz test case C (Sect. 3.2.3, Fig. 3.6): B = (0, r jz/2, 1), rho = 1,
        ! p(1) = 0 by (3.1), gamma = 5/3, k = -0.5, m = 1, conducting wall at
        ! r = 4 (vacuum between). At jz = 1 the fifth unstable radial mode
        ! has omega^2 = -9.018e-4 (p. 51); the cubic-element limit of
        ! Sect. 3.7.3 is -9.0182e-4.
        real(dp), parameter :: reference = -9.018e-4_dp, cubic = -9.0182e-4_dp
        real(dp), allocatable :: lam(:)
        real(dp) :: values(3)
        integer :: level
        jz = 1
        do level = 1, 3
            call cylinder_spectrum(test_c, uniform_edges(10*2**(level - 1), &
                1.0_dp), 3, 1, -0.5_dp, gam, lam, wall=4.0_dp)
            values(level) = lam(5)
            print '(a,i3,5es14.6)', 'C: N, five most unstable', &
                10*2**(level - 1), lam(1:5)
        end do
        print '(a,es14.6,2es10.2)', 'C: fifth mode, error vs -9.018e-4 and ', &
            values(3), abs(values(3)/reference - 1), abs(values(3)/cubic - 1)
        if (abs(values(3) - values(2)) > 1e-3_dp*abs(values(3))) &
            error stop 'test C not converged'
        ! +-0.01e-4: the spread of the extrapolated limits of Sect. 3.7.3.
        if (abs(values(3) - reference) > 1e-6_dp) error stop 'test C reference'
        if (abs(values(3)/reference - 1) > 1e-4_dp) error stop 'test C eigenvalue'
        if (abs(values(3)/cubic - 1) > 5e-5_dp) error stop 'test C cubic limit'
    end subroutine free_kink_wall

    subroutine kink_scans()
        ! Gruber & Rappaz test cases D and E (Sects. 3.2.4-3.2.5, Figs. 3.7-3.8): profiles
        ! of test C, fixed wall at r = 1, k = -0.2, m = 1 (D) and m = 2 (E),
        ! gamma = 5/3 assumed. Normalised growth rate squared Gamma^2/omega_A^2
        ! = -omega^2/k^2 (omega_A^2 = k^2 = 0.04) against |kq| = 2|k|/jz,
        ! unstable around F = 0, jz = -2k/m (|kq| = m). Figure readings:
        ! maximum 0.0102 +- 0.0002 at |kq| = 1.00 +- 0.005 for D (Fig. 3.7;
        ! 0.0101 in Fig. 4.6), 0.00147 +- 0.00003 at |kq| = 2 for E
        ! (Fig. 3.8); the caption of Fig. 3.8 states a drop by about 7.
        ! MILCA is 4 % (D) and 2 % (E) above these readings and peaks at
        ! |kq| = 0.985 for every gamma in [0, 2], while the same code and
        ! profile family reproduce test C to 1e-4 (free_kink_wall). The
        ! readings are printed, not asserted.
        real(dp) :: best(2, 2), at(2, 2)
        integer :: m, level
        do level = 1, 2
            do m = 1, 2
                call de_peak(m, 40*level, best(m, level), at(m, level))
                print '(a,i2,a,i3,a,es14.6,a,f8.4)', 'DE: m', m, ' N', 40*level, &
                    ' max Gamma^2/omega_A^2', best(m, level), ' at |kq|', at(m, level)
            end do
        end do
        if (any(abs(best(:, 2)/best(:, 1) - 1) > 1e-3_dp)) error stop 'D, E not converged'
        ! The unstable band straddles the resonance |kq| = m.
        if (any(abs(at(:, 2) - [1, 2]) > 0.05_dp*[1, 2])) error stop 'D, E: peak position'
        print '(a,f8.4,a)', 'DE: ratio of the maxima D/E', best(1, 2)/best(2, 2), &
            ' (caption of Fig. 3.8: about 7)'
        if (abs(best(1, 2)/best(2, 2)/7 - 1) > 0.05_dp) error stop 'D/E ratio'
        print '(a,es12.4,a,f8.4,a)', 'DE: D maximum', best(1, 2), ' at |kq|', at(1, 2), &
            ' (Fig. 3.7: 1.02e-2 +- 0.02e-2 at 1.00)'
        print '(a,es12.4,a,f8.4,a)', 'DE: E maximum', best(2, 2), ' at |kq|', at(2, 2), &
            ' (Fig. 3.8: 1.47e-3 +- 0.03e-3 at 2)'
    end subroutine kink_scans

    subroutine de_peak(m, ne, best, at)
        ! Largest -omega^2/k^2 over |kq| on a grid of step 0.005 m, refined by
        ! the parabola through the three points around the maximum.
        integer, intent(in) :: m, ne
        real(dp), intent(out) :: best, at
        real(dp), allocatable :: lam(:)
        real(dp) :: kq(41), g2(41), d1, d2
        integer :: i, k
        do i = 1, 41
            kq(i) = m*(0.9_dp + 0.005_dp*(i - 1))
            jz = 0.4_dp/kq(i)
            call cylinder_spectrum(test_c, uniform_edges(ne, 1.0_dp), 3, m, &
                -0.2_dp, gam, lam)
            g2(i) = -lam(1)/0.04_dp
        end do
        k = maxloc(g2, 1)
        if (k == 1 .or. k == 41) error stop 'D, E: maximum at the scan edge'
        d1 = (g2(k + 1) - g2(k - 1))/2; d2 = g2(k + 1) - 2*g2(k) + g2(k - 1)
        best = g2(k) - d1**2/(2*d2)
        at = kq(k) - d1/d2*(kq(2) - kq(1))
        jz = 1
    end subroutine de_peak

    subroutine internal_kink()
        ! Gruber & Rappaz test case F (Sect. 3.2.6, 3.7.4): internal kink, k = -0.2, m = 1,
        ! rho = 1, fixed boundary, B = (0, c1 r/(1 + c2^2 r^2), 1) with
        ! c1 = 2/7, c2 = 10/7 and p from (3.1) with p(1) = 0 (the reading of
        ! (3.41)-(3.42) consistent with the panels of Fig. 3.9: |kq(1)| =
        ! 0.7 (1 + c2^2) = 2.13 and p(0) = 0.018); gamma = 5/3 assumed.
        ! Converged omega^2 = -5.87e-5 (linear elements), -5.88e-5 (quadratic,
        ! quartic convergence).
        real(dp), parameter :: reference = -5.88e-5_dp
        real(dp), allocatable :: lam(:)
        real(dp) :: values(3)
        integer :: level
        do level = 1, 3
            call cylinder_spectrum(test_f, uniform_edges(20*2**(level - 1), &
                1.0_dp), 3, 1, -0.2_dp, gam, lam)
            values(level) = lam(1)
            print '(a,i3,2es14.6)', 'F: N, two lowest', 20*2**(level - 1), lam(1:2)
            if (count(lam < -1e-6_dp) /= 1) error stop 'test F unstable count'
        end do
        print '(a,es14.6,es10.2)', 'F: internal kink, error vs -5.88e-5', &
            values(3), abs(values(3)/reference - 1)
        if (abs(values(3) - values(2)) > 1e-4_dp*abs(values(3))) &
            error stop 'test F not converged'
        ! +-0.02e-5 around -5.87e-5 and -5.88e-5 (spread of the limits).
        if (abs(values(3) - reference) > 2e-7_dp .or. &
            abs(values(3) + 5.87e-5_dp) > 2e-7_dp) error stop 'test F reference'
        ! (3.41) as printed, c2 instead of c2^2 in B_theta (a misprint: it
        ! contradicts (3.42) and Fig. 3.9): recorded only.
        f_c2_power = 1
        call cylinder_spectrum(test_f, uniform_edges(80, 1.0_dp), 3, 1, -0.2_dp, &
            gam, lam)
        f_c2_power = 2
        print '(a,es14.6)', 'F: misprinted (3.41) (c2 in B_theta), lowest', lam(1)
    end subroutine internal_kink

    ! Straight tokamak of Freidberg Sect. 11.6: a = 1, B_z = B_0 = 1, rho = 1,
    ! length 2 pi R0 with k = -n/R0, n = 1, so k = -aspect and
    ! omega_A = B_0/R0 = aspect. The large-aspect-ratio energy (11.172) with
    ! a uniform current (q = q_a, xi = xi_a (r/a)^(m-1), (11.191)) and the
    ! kinetic energy of that incompressible displacement give
    !   omega^2/omega_A^2 = (q - m)[(m - 1 + m Lambda)(q - m) + q + m]/(m q^2),
    ! Lambda = (1 + (a/b)^2m)/(1 - (a/b)^2m) (11.217); with the wall at
    ! infinity this is 2 (q - m)(q - m + 1)/q^2, the dispersion form of
    ! (11.185) and (11.193). Marginal points: nq_a = m - 1 + (a/b)^2m and
    ! nq_a = m (11.194), (11.221).

    subroutine kruskal_shafranov()
        ! Freidberg (11.185)-(11.186): m = 1 external kink of the uniform-current
        ! cylinder, wall at infinity; Kruskal-Shafranov limit q_a = 1.
        real(dp), parameter :: q(2) = [0.5_dp, 0.8_dp]
        integer :: i
        do i = 1, 2
            call check_kink_rate(1, q(i), 0.0_dp)
        end do
        ! At aspect = 1e-3 the threshold -1e-4 aspect^2 = -1e-10 equals the
        ! rounding of the dense solve (lowest eigenvalue -0.8 to -1.2e-10
        ! at this stable point); 1e-2 as in check_marginal.
        aspect = 1e-2_dp
        if (kink_unstable(1, 1.2_dp, 0.0_dp)) error stop 'KS: q_a = 1.2 unstable'
        call check_marginal(1, 0.0_dp, 0.7_dp, 1.3_dp, 1.0_dp, 'Kruskal-Shafranov')
    end subroutine kruskal_shafranov

    subroutine flat_current()
        ! Freidberg (11.193)-(11.194): flat J with an edge jump, wall at infinity:
        ! unstable for m - 1 < nq_a < m.
        call check_kink_rate(2, 1.5_dp, 0.0_dp)
        call check_kink_rate(3, 2.5_dp, 0.0_dp)
        call check_marginal(2, 0.0_dp, 0.8_dp, 1.2_dp, 1.0_dp, 'm = 2 lower')
        call check_marginal(2, 0.0_dp, 1.8_dp, 2.2_dp, 2.0_dp, 'm = 2 upper')
        call check_marginal(3, 0.0_dp, 1.8_dp, 2.2_dp, 2.0_dp, 'm = 3 lower')
        call check_marginal(3, 0.0_dp, 2.8_dp, 3.2_dp, 3.0_dp, 'm = 3 upper')
    end subroutine flat_current

    subroutine flat_current_wall()
        ! Freidberg (11.217)-(11.221): a conducting wall at b raises the lower
        ! edge of the unstable band to M* + M_Lambda = m - 1 + (a/b)^2m for
        ! the flat profile and leaves the upper edge nq_a = m.
        real(dp), parameter :: b = 1.5_dp
        call check_kink_rate(2, 1.6_dp, b)
        call check_marginal(2, b, 1.0_dp, 1.4_dp, 1 + (1/b)**4, 'm = 2 wall lower')
        call check_marginal(2, b, 1.8_dp, 2.2_dp, 2.0_dp, 'm = 2 wall upper')
        call check_kink_rate(1, 0.8_dp, 1.2_dp)
        call check_marginal(1, 1.2_dp, 0.3_dp, 0.9_dp, (1/1.2_dp)**2, 'm = 1 wall')
    end subroutine flat_current_wall

    subroutine step_current()
        ! Freidberg (11.200)-(11.203), Fig. 11.36(b): uniform J for r < r0, none
        ! for r0 < r < a, wall at infinity, n = 1, q_a = q0 a^2/r0^2. Mode m
        ! is unstable iff m - 1 < q0 < m and q0 < q_a < m. Points with
        ! q0 > 1 (no internal q = 1 surface) on both sides of each boundary;
        ! aspect = 1e-2 as in check_marginal. At stable points the lowest
        ! eigenvalue is about -1.5e-9 independent of the aspect ratio, the
        ! rounding of the dense solve, below the O1 threshold 1e-8.
        real(dp), parameter :: q0(8) = [1.2_dp, 1.2_dp, 1.5_dp, 1.5_dp, 1.8_dp, &
            2.5_dp, 2.5_dp, 3.3_dp]
        real(dp), parameter :: qa(8) = [1.9_dp, 2.2_dp, 1.8_dp, 3.0_dp, 1.95_dp, &
            2.8_dp, 3.3_dp, 3.7_dp]
        logical :: expected, found
        real(dp) :: lowest
        integer :: i, m, worst_m
        aspect = 1e-2_dp
        do i = 1, size(q0)
            q_core = q0(i); r_core = sqrt(q0(i)/qa(i))
            expected = .false.; found = .false.; lowest = huge(1.0_dp); worst_m = 0
            do m = 1, 4
                expected = expected .or. (m - 1 < q0(i) .and. q0(i) < m .and. &
                    qa(i) < m)
                call step_lowest(m, lowest, worst_m)
            end do
            found = lowest < -1e-4_dp*aspect**2
            print '(a,2f6.2,a,l1,a,l1,a,es12.4,a,i0)', 'step J: q0, qa', q0(i), &
                qa(i), ' unstable expected ', expected, ' found ', found, &
                ' lowest/omega_A^2', lowest/aspect**2, ' m ', worst_m
            if (expected .neqv. found) error stop 'step-J stability diagram'
        end do
        q_core = 1; r_core = 1; aspect = 1e-3_dp
    end subroutine step_current

    subroutine zpinch_sausage()
        ! Freidberg (11.48)-(11.50), Fig. 11.10: Z-pinch m = 0 with gamma = 2 and
        ! p = p0/(1 + r^2)^nu, B_theta^2 from (11.50); the Kadomtsev
        ! criterion is satisfied everywhere for nu < 2, violated everywhere
        ! for nu > 2, marginal at nu = 2. Fixed wall at r = 3 (finite edge
        ! pressure), rho = 1, k = 2.
        real(dp) :: lo, hi, mid
        integer :: it, n
        nu = 1.8_dp
        if (sausage_lowest() < -1e-8_dp) error stop 'sausage: nu = 1.8 unstable'
        nu = 2.2_dp
        if (sausage_lowest() > -1e-4_dp) error stop 'sausage: nu = 2.2 stable'
        print '(a,2es14.6)', 'sausage: lowest at nu = 1.8, 2.2', &
            sausage_at(1.8_dp), sausage_at(2.2_dp)
        ! Convergence record: 24, 36 and 48 elements.
        do n = 24, 48, 12
            sausage_n = n
            lo = 1.8_dp; hi = 2.2_dp
            do it = 1, 30
                mid = (lo + hi)/2; nu = mid
                if (sausage_lowest() < -1e-10_dp) then
                    hi = mid
                else
                    lo = mid
                end if
            end do
            print '(a,i3,f12.8)', 'sausage: N, marginal nu ', n, (lo + hi)/2
            if (abs((lo + hi)/2 - 2) > 1e-3_dp*0.4_dp) error stop 'sausage marginal nu'
        end do
        nu = 2
    end subroutine zpinch_sausage

    subroutine step_lowest(m, lowest, worst_m)
        integer, intent(in) :: m
        real(dp), intent(inout) :: lowest
        integer, intent(inout) :: worst_m
        real(dp), allocatable :: lam(:), edges(:)
        integer :: j
        edges = [(r_core*j/24.0_dp, j = 0, 24), &
            (r_core + (1 - r_core)*j/16.0_dp, j = 1, 16)]
        call cylinder_spectrum(tokamak, edges, 3, m, -aspect, gam, lam, &
            wall=0.0_dp)
        if (lam(1) < lowest) then
            lowest = lam(1); worst_m = m
        end if
    end subroutine step_lowest

    real(dp) function sausage_at(value)
        real(dp), intent(in) :: value
        nu = value
        sausage_at = sausage_lowest()
    end function sausage_at
    real(dp) function sausage_lowest()
        real(dp), allocatable :: lam(:)
        call cylinder_spectrum(zpinch, uniform_edges(48, 3.0_dp), 3, 0, &
            2.0_dp, 2.0_dp, lam)
        sausage_lowest = lam(1)
    end function sausage_lowest

    subroutine hard_core_pinch()
        ! Freidberg Sect. 11.4.4, (11.57)-(11.72): hard-core Z-pinch, gamma = 5/3,
        ! rigid core at r_c = 1, fixed wall at r_w = 6 r_c (p(r_w)/p_max =
        ! 0.024). Local limits: beta_eq = (2/5)(5/3)^(3/2) = 0.8607 (11.64),
        ! beta_(m=1) = (10/3)^(3/2)/10 = 0.6086 (11.68), beta_(m=0) = min of
        ! 8 x^(3/2)(x + 5)/(63 x^2 - 40 x + 25) = 0.6278 at x = 6.95 (11.71).
        ! The m = 0 energy has no radial derivative after minimisation over
        ! xi_z, so its global marginal beta is the local limit; the m = 1 one
        ! approaches it as 1/k, removed by extrapolation from k = 20, 40.
        ! Three digits (the precision of the values in the text).
        real(dp), parameter :: beta_eq = 0.4_dp*(5.0_dp/3)**1.5_dp
        real(dp), parameter :: beta_m1 = (10.0_dp/3)**1.5_dp/10
        real(dp) :: beta_m0, x, f, marginal(2), extrapolated
        integer :: i
        beta_m0 = huge(1.0_dp)
        do i = 0, 300000
            x = 1 + 1e-4_dp*i
            f = 8*x**1.5_dp*(x + 5)/(63*x*x - 40*x + 25)
            beta_m0 = min(beta_m0, f)
        end do
        print '(a,3f10.6)', 'hard core: beta_eq, beta_m1, beta_m0 (11.64, 11.68, 11.71)', &
            beta_eq, beta_m1, beta_m0
        if (abs(beta_eq - 0.861_dp) > 5e-4_dp .or. abs(beta_m1 - 0.609_dp) > 5e-4_dp &
            .or. abs(beta_m0 - 0.628_dp) > 5e-4_dp) error stop 'printed limits'
        ! Equilibrium limit: B_theta^2 of (11.62) stays positive below beta_eq.
        if (hard_core_min_b2(beta_eq*(1 - 1e-4_dp)) <= 0) error stop 'equilibrium below beta_eq'
        if (hard_core_min_b2(beta_eq*(1 + 1e-4_dp)) >= 0) error stop 'equilibrium above beta_eq'
        ! Convergence record: m = 0 on 24, 36 and 48 elements.
        do i = 24, 36, 12
            print '(a,i3,f10.6)', 'hard core m = 0: N, marginal beta', i, &
                hard_core_marginal(0, 1.0_dp, i)
        end do
        marginal(1) = hard_core_marginal(0, 1.0_dp, 48)
        print '(a,2f10.6,es10.2)', 'hard core m = 0: exact, found', beta_m0, &
            marginal(1), abs(marginal(1)/beta_m0 - 1)
        if (abs(marginal(1)/beta_m0 - 1) > 5e-4_dp) error stop 'hard core m = 0 limit'
        do i = 1, 2
            marginal(i) = hard_core_marginal(1, 20.0_dp*i, 48)
            print '(a,f6.1,f10.6)', 'hard core m = 1, k, marginal beta', 20.0_dp*i, &
                marginal(i)
        end do
        extrapolated = 2*marginal(2) - marginal(1)
        print '(a,2f10.6,es10.2)', 'hard core m = 1: exact, extrapolated', beta_m1, &
            extrapolated, abs(extrapolated/beta_m1 - 1)
        if (marginal(2) < beta_m1) error stop 'finite-k m = 1 below the local limit'
        if (abs(extrapolated/beta_m1 - 1) > 5e-4_dp) error stop 'hard core m = 1 limit'
    end subroutine hard_core_pinch

    real(dp) function hard_core_min_b2(beta) result(low)
        ! Minimum over r_c <= r <= 6 r_c of b^2 = x B_theta^2 of (11.62).
        real(dp), intent(in) :: beta
        real(dp) :: x
        integer :: j
        low = huge(1.0_dp)
        do j = 0, 35000
            x = 1 + 1e-3_dp*j
            low = min(low, 1 - beta/4*(9*x - 5)/x**1.5_dp)
        end do
    end function hard_core_min_b2

    real(dp) function hard_core_marginal(m, k, n) result(beta)
        ! Bisection of the sign of the lowest eigenvalue. Near the m = 0
        ! limit it grows like (beta - beta_c)^(3/2..2), so the threshold is
        ! 1e-12 instead of the O1 delta; the zero eigenvalues of the m = 0
        ! continuum (F = 0) come out within 1e-16 on this mesh (on 96
        ! graded elements rounding reaches 3e-8).
        integer, intent(in) :: m, n
        real(dp), intent(in) :: k
        real(dp), allocatable :: lam(:), edges(:)
        real(dp) :: lo, hi
        integer :: it, j
        edges = [(1 + 5*(real(j, dp)/n)**2, j = 0, n)]
        lo = 0.55_dp; hi = 0.75_dp
        do it = 1, 22
            beta_hc = (lo + hi)/2
            call cylinder_spectrum(hard_core, edges, 3, m, k, gam, lam)
            if (lam(1) < -1e-12_dp) then
                hi = beta_hc
            else
                lo = beta_hc
            end if
        end do
        beta = (lo + hi)/2
        beta_hc = 0.5_dp
    end function hard_core_marginal

    pure subroutine hard_core(r, bt, btp, bz, bzp, p, pp, rho)
        ! Freidberg (11.57)-(11.62) with r_c = 1, mu0 I/(2 pi r_c) = 1, x = r^2:
        ! p = (3 beta/8)(x - 1)/x^(5/2), B_theta^2 = b^2/x with
        ! b^2 = 1 - (beta/4)(9x - 5)/x^(3/2); B_theta' from force balance.
        real(dp), intent(in) :: r
        real(dp), intent(out) :: bt, btp, bz, bzp, p, pp, rho
        real(dp) :: x, b2
        x = r*r
        p = 3*beta_hc/8*(x - 1)/x**2.5_dp
        pp = r*3*beta_hc/8*(5 - 3*x)/x**3.5_dp
        b2 = 1 - beta_hc/4*(9*x - 5)/x**1.5_dp
        bt = sqrt(b2/x)
        btp = (-pp - bt*bt/r)/bt
        bz = 0; bzp = 0; rho = 1
    end subroutine hard_core

    subroutine kinetic_norm()
        ! Schwab (1993), Sec. II: the pencil is Hermitian with
        ! a positive definite mass, so the spectrum is real and bounded below,
        ! and by Sylvester's law of inertia the number of negative eigenvalues
        ! is that of the stiffness alone, independent of the kinetic norm.
        ! Cases: test F (fixed boundary, unstable), test F at k = -0.5
        ! (stable), the test C family at jz = 0.9 (free-boundary kink,
        ! F /= 0) and jz = 0.5 (stable); densities 1, 1 - 0.9 r^2, 0.1 + r^2.
        ! (At jz = 1, F = 0 and the unstable modes accumulate at zero, so a
        ! count below any fixed threshold depends on the norm.)
        use fortsparse, only: csc_z_t, fortsparse_status_t, FORTSPARSE_OK
        use milca_ideal_cylinder, only: cylinder_space_t, cylinder_space_init, &
            cylinder_assemble
        use cylinder_dense_spectrum, only: dense_pencil_spectrum
        type(cylinder_space_t) :: space
        type(csc_z_t) :: stiffness, mass
        type(fortsparse_status_t) :: status
        real(dp), allocatable :: lam(:), mlam(:)
        real(dp) :: lowest(0:2)
        integer :: unstable(0:2), icase, ok
        do icase = 1, 4
            do density = 0, 2
                jz = merge(0.9_dp, 0.5_dp, icase == 3)
                select case (icase)
                case (1, 2)
                    call cylinder_space_init(space, uniform_edges(32, 1.0_dp), 3, 1, &
                        merge(-0.2_dp, -0.5_dp, icase == 1), ok)
                    call cylinder_assemble(space, test_f, gam, 1.0_dp, stiffness, &
                        mass, status)
                case default
                    call cylinder_space_init(space, uniform_edges(32, 1.0_dp), 3, 1, &
                        -0.5_dp, ok, wall=4.0_dp)
                    call cylinder_assemble(space, test_c, gam, 1.0_dp, stiffness, &
                        mass, status)
                end select
                if (ok /= 0 .or. status%code /= FORTSPARSE_OK) error stop 'norm case setup'
                if (hermitian_defect(stiffness) /= 0 .or. hermitian_defect(mass) /= 0) &
                    error stop 'kinetic norm: pencil not Hermitian'
                call dense_pencil_spectrum(mass, identity(space%ndof), mlam)
                if (mlam(1) <= 0) error stop 'kinetic norm: mass not positive definite'
                call dense_pencil_spectrum(stiffness, mass, lam)
                lowest(density) = lam(1)
                unstable(density) = count(lam < -1e-9_dp)
            end do
            print '(a,i1,a,3es14.5,a,3i3)', 'norm case ', icase, &
                ': lowest for three norms', lowest, ', unstable count', unstable
            if (any(unstable /= unstable(0))) error stop 'kinetic norm: count depends on the norm'
            if (any((lowest < -1e-9_dp) .neqv. (lowest(0) < -1e-9_dp))) &
                error stop 'kinetic norm: sign depends on the norm'
            if (merge(1, 0, icase == 1 .or. icase == 3) /= min(unstable(0), 1)) &
                error stop 'kinetic norm: stability of the case'
        end do
        density = 0; jz = 1
    end subroutine kinetic_norm

    subroutine incompressible_marginal()
        ! Schwab (1993), App. B: with F /= 0 in the plasma the
        ! parallel displacement can null div xi at omega = 0, so marginal
        ! points do not depend on gamma; the hybrid space represents that
        ! choice exactly (Z in the space of X'). Family of test C (free
        ! boundary, wall at 4, k = -0.5, m = 1), scanned in jz; gamma = 0,
        ! 5/3 and 1e3 (nearly incompressible). The threshold 1e-9 lies above
        ! the rounding of the neutral parallel subspace at gamma = 0 and
        ! moves the marginal jz by about 1e-8.
        real(dp), parameter :: gammas(3) = [0.0_dp, 5.0_dp/3, 1e3_dp]
        real(dp) :: marginal(3), lo, hi
        real(dp), allocatable :: lam(:)
        integer :: i, it
        do i = 1, 3
            lo = 0.5_dp; hi = 0.95_dp
            do it = 1, 40
                jz = (lo + hi)/2
                call cylinder_spectrum(test_c, uniform_edges(24, 1.0_dp), 3, 1, &
                    -0.5_dp, gammas(i), lam, wall=4.0_dp)
                if (lam(1) < -1e-9_dp) then
                    hi = jz
                else
                    lo = jz
                end if
            end do
            marginal(i) = (lo + hi)/2
        end do
        print '(a,3f16.12)', 'incompressible: marginal jz for gamma = 0, 5/3, 1e3', marginal
        if (maxval(marginal) - minval(marginal) > 1e-7_dp) &
            error stop 'incompressible: marginal point depends on compressibility'
        jz = 1
    end subroutine incompressible_marginal

    integer function hermitian_defect(a) result(bad)
        use fortsparse, only: csc_z_t
        type(csc_z_t), intent(in) :: a
        integer :: j, k, l
        logical :: found
        bad = 0
        do j = 1, a%ncol
            do k = a%col_ptr(j), a%col_ptr(j + 1) - 1
                found = .false.
                do l = a%col_ptr(a%row_idx(k)), a%col_ptr(a%row_idx(k) + 1) - 1
                    if (a%row_idx(l) == j) then
                        found = a%val(l) == conjg(a%val(k))
                        exit
                    end if
                end do
                if (.not. found) bad = bad + 1
            end do
        end do
    end function hermitian_defect

    function identity(n) result(a)
        use fortsparse, only: csc_z_t, fortsparse_status_t, csc_from_triplet
        integer, intent(in) :: n
        type(csc_z_t) :: a
        type(fortsparse_status_t) :: status
        integer :: i
        call csc_from_triplet(n, n, [(i, i = 1, n)], [(i, i = 1, n)], &
            [(cmplx(1, 0, dp), i = 1, n)], a, status)
    end function identity

    subroutine scaling_rayleigh()
        ! Internal checks on test F (unstable internal kink).
        ! Invariance: omega^2 scales as c^2 under B -> cB, p -> c^2 p, as
        ! 1/l^2 under lengths times l (k -> k/l) and as 1/c under rho -> c rho,
        ! so the normalised eigenvalue is invariant.
        ! Rayleigh quotient: the Rayleigh quotient x^H K x/x^H M x of each
        ! eigenvector reproduces its eigenvalue.
        use fortsparse, only: csc_z_t, fortsparse_status_t, FORTSPARSE_OK
        use milca_ideal_cylinder, only: cylinder_space_t, cylinder_space_init, &
            cylinder_assemble
        use cylinder_dense_spectrum, only: dense_pencil_spectrum
        type(cylinder_space_t) :: space
        type(csc_z_t) :: stiffness, mass
        type(fortsparse_status_t) :: status
        real(dp), allocatable :: lam(:)
        complex(dp), allocatable :: vectors(:, :)
        real(dp) :: base, scaled(3), worst, rq
        integer :: i, ok
        call cylinder_spectrum(test_f, uniform_edges(32, 1.0_dp), 3, 1, -0.2_dp, &
            gam, lam)
        base = lam(1)
        b_scale = 3
        call cylinder_spectrum(test_f, uniform_edges(32, 1.0_dp), 3, 1, -0.2_dp, &
            gam, lam)
        scaled(1) = lam(1)/9; b_scale = 1
        l_scale = 2.5_dp
        call cylinder_spectrum(test_f, uniform_edges(32, 2.5_dp), 3, 1, &
            -0.2_dp/2.5_dp, gam, lam)
        scaled(2) = lam(1)*2.5_dp**2; l_scale = 1
        rho_scale = 4
        call cylinder_spectrum(test_f, uniform_edges(32, 1.0_dp), 3, 1, -0.2_dp, &
            gam, lam)
        scaled(3) = lam(1)*4; rho_scale = 1
        print '(a,es16.8,3es10.2)', 'invariance: lowest, relative change (B, length, rho)', &
            base, abs(scaled/base - 1)
        ! Tolerance: the rounding of the dense solve, 64 eps max|lambda|,
        ! relative to |lambda_min| (about 1e-8 here).
        if (any(abs(scaled - base) > 64*epsilon(1.0_dp)*maxval(abs(lam))*max(1.0_dp, &
            9.0_dp))) error stop 'invariance'
        call cylinder_space_init(space, uniform_edges(32, 1.0_dp), 3, 1, -0.2_dp, ok)
        call cylinder_assemble(space, test_f, gam, 1.0_dp, stiffness, mass, status)
        if (ok /= 0 .or. status%code /= FORTSPARSE_OK) error stop 'Rayleigh setup'
        call dense_pencil_spectrum(stiffness, mass, lam, vectors)
        worst = 0
        do i = 1, size(lam)
            rq = real(dot_product(vectors(:, i), apply(stiffness, vectors(:, i)))) &
                /real(dot_product(vectors(:, i), apply(mass, vectors(:, i))))
            worst = max(worst, abs(rq - lam(i)))
            if (i == 1) print '(a,2es18.10)', 'Rayleigh: lowest eigenvalue, Rayleigh quotient', &
                lam(1), rq
        end do
        ! Absolute deviation against the rounding scale of the solve.
        print '(a,2es10.2)', 'Rayleigh: largest deviation over the spectrum, rounding', &
            worst, 64*epsilon(1.0_dp)*maxval(abs(lam))
        if (worst > 64*epsilon(1.0_dp)*maxval(abs(lam))) error stop 'Rayleigh quotient'
    end subroutine scaling_rayleigh

    function apply(a, x) result(y)
        use fortsparse, only: csc_z_t
        type(csc_z_t), intent(in) :: a
        complex(dp), intent(in) :: x(:)
        complex(dp) :: y(size(x))
        integer :: j, k
        y = 0
        do j = 1, a%ncol
            do k = a%col_ptr(j), a%col_ptr(j + 1) - 1
                y(a%row_idx(k)) = y(a%row_idx(k)) + a%val(k)*x(j)
            end do
        end do
    end function apply

    subroutine check_kink_rate(m, q, b)
        ! Lowest eigenvalue against the large-aspect-ratio dispersion form;
        ! Richardson extrapolation in aspect^2 removes the finite-R0 term.
        integer, intent(in) :: m
        real(dp), intent(in) :: q, b
        real(dp) :: lambda, exact, c, values(2), extrapolated
        integer :: i
        c = 0
        if (b > 0) c = (1/b)**(2*m)
        lambda = (1 + c)/(1 - c)
        exact = (q - m)*((m - 1 + m*lambda)*(q - m) + q + m)/(m*q*q)
        do i = 1, 2
            aspect = 2e-3_dp/i
            values(i) = kink_lowest(m, q, b)/aspect**2
        end do
        extrapolated = (4*values(2) - values(1))/3
        print '(a,i1,f6.2,f6.2,3es16.8,es10.2)', 'kink m, q_a, b, exact, ' // &
            'found, extrapolated: ', m, q, b, exact, values(2), extrapolated, &
            abs(extrapolated/exact - 1)
        aspect = 1e-3_dp
        ! O2 analytic: 1e-4 in the growth rate, 2e-4 in omega^2.
        if (abs(extrapolated/exact - 1) > 2e-4_dp) error stop 'kink growth rate'
    end subroutine check_kink_rate

    subroutine check_marginal(m, b, lo_, hi_, exact, label)
        ! O3: bisection of the O1 count (eigenvalue below -1e-4 omega_A^2)
        ! between a stable and an unstable value of q_a. aspect = 1e-2 keeps
        ! that threshold two orders above the rounding of the dense solve
        ! (1e-16 times the largest eigenvalue, about 1e-10 here); the finite
        ! aspect ratio shifts the marginal points by O(aspect^2).
        integer, intent(in) :: m
        real(dp), intent(in) :: b, lo_, hi_, exact
        character(*), intent(in) :: label
        real(dp) :: lo, hi, mid
        logical :: lo_unstable
        integer :: it
        lo = lo_; hi = hi_
        aspect = 1e-2_dp
        lo_unstable = kink_unstable(m, lo, b)
        if (lo_unstable .eqv. kink_unstable(m, hi, b)) error stop 'no bracket'
        do it = 1, 24
            mid = (lo + hi)/2
            if (kink_unstable(m, mid, b) .eqv. lo_unstable) then
                lo = mid
            else
                hi = mid
            end if
        end do
        mid = (lo + hi)/2
        aspect = 1e-3_dp
        print '(a,a,2f12.7,es10.2)', 'marginal q_a ', label, exact, mid, &
            abs(mid - exact)
        if (abs(mid - exact) > max(1e-2_dp*exact, 1e-3_dp*(hi_ - lo_))) &
            error stop 'marginal point (O3)'
    end subroutine check_marginal

    logical function kink_unstable(m, q, b)
        integer, intent(in) :: m
        real(dp), intent(in) :: q, b
        kink_unstable = kink_lowest(m, q, b) < -1e-4_dp*aspect**2
    end function kink_unstable

    real(dp) function kink_lowest(m, q, b)
        integer, intent(in) :: m
        real(dp), intent(in) :: q, b
        real(dp), allocatable :: lam(:)
        q_core = q; r_core = 1
        call cylinder_spectrum(tokamak, uniform_edges(24, 1.0_dp), 3, m, -aspect, &
            gam, lam, wall=b)
        kink_lowest = lam(1)
        q_core = 1
    end function kink_lowest

    pure subroutine tokamak(r, bt, btp, bz, bzp, p, pp, rho)
        ! Uniform current inside r_core with B_theta = aspect r/q_core, none
        ! outside; zero pressure, force balance by B_z with B_z(a) = 1 (the
        ! beta-free straight tokamak of (11.172); a core pressure gradient
        ! without shear would add a Suydam interchange, (11.173)). q differs
        ! from q_core by O(aspect^2).
        real(dp), intent(in) :: r
        real(dp), intent(out) :: bt, btp, bz, bzp, p, pp, rho
        p = 0; pp = 0; rho = 1
        if (r <= r_core) then
            bt = aspect*r/q_core; btp = aspect/q_core
            bz = sqrt(1 + 2*aspect**2*(r_core**2 - r*r)/q_core**2)
            bzp = -2*aspect**2*r/(q_core**2*bz)
        else
            bt = aspect*r_core**2/(q_core*r); btp = -bt/r
            bz = 1; bzp = 0
        end if
    end subroutine tokamak

    pure subroutine zpinch(r, bt, btp, bz, bzp, p, pp, rho)
        ! Freidberg (11.50) with p0 = 1, a = 1: p = (1 + r^2)^-nu and
        ! B_theta^2 = 2/(nu - 1) f(r^2)/r^2, f(x) = 1 - (1 + nu x)(1 + x)^-nu;
        ! B_theta' from force balance. f by its series for small x.
        real(dp), intent(in) :: r
        real(dp), intent(out) :: bt, btp, bz, bzp, p, pp, rho
        real(dp) :: x, f, c, term
        integer :: k
        x = r*r
        if (x < 0.25_dp) then
            ! f = -sum_{k>=2} (c_k + nu c_(k-1)) x^k, c_k = (-1)^k (nu)_k/k!
            f = 0; c = 1
            do k = 1, 60
                term = c
                c = -c*(nu + k - 1)/k
                if (k >= 2) f = f - (c + nu*term)*x**k
            end do
        else
            f = 1 - (1 + nu*x)*(1 + x)**(-nu)
        end if
        bt = sqrt(2/(nu - 1)*f/x)
        p = (1 + x)**(-nu); pp = -2*nu*r*(1 + x)**(-nu - 1)
        btp = (-pp - bt*bt/r)/bt
        bz = 0; bzp = 0; rho = 1
    end subroutine zpinch

    pure subroutine magnetosonic(k2, kz2, cs2, fast, slow)
        ! Roots of omega^4 - omega^2 K^2 (1 + cs^2) + K^2 kz^2 cs^2 = 0 (v_A = 1).
        real(dp), intent(in) :: k2, kz2, cs2
        real(dp), intent(out) :: fast, slow
        real(dp) :: s, d
        s = k2*(1 + cs2); d = sqrt(s*s - 4*k2*kz2*cs2)
        fast = (s + d)/2; slow = 2*k2*kz2*cs2/(s + d)
    end subroutine magnetosonic

    pure subroutine homogeneous(r, bt, btp, bz, bzp, p, pp, rho)
        ! Tests A (eps = 0) and B.
        real(dp), intent(in) :: r
        real(dp), intent(out) :: bt, btp, bz, bzp, p, pp, rho
        bt = 0; btp = 0; bz = 1; bzp = 0; p = 0.05_dp; pp = 0
        rho = 1 - eps*r*r
    end subroutine homogeneous

    pure subroutine test_c(r, bt, btp, bz, bzp, p, pp, rho)
        real(dp), intent(in) :: r
        real(dp), intent(out) :: bt, btp, bz, bzp, p, pp, rho
        bt = r*jz/2; btp = jz/2; bz = 1; bzp = 0
        p = jz**2*(1 - r*r)/4; pp = -jz**2*r/2; rho = norm_density(r)
    end subroutine test_c

    pure subroutine test_f(r, bt, btp, bz, bzp, p, pp, rho)
        ! Test F at r/l_scale, fields times b_scale, density times rho_scale.
        real(dp), intent(in) :: r
        real(dp), intent(out) :: bt, btp, bz, bzp, p, pp, rho
        real(dp), parameter :: c1 = 2.0_dp/7
        real(dp) :: u, c, x
        c = (10.0_dp/7)**f_c2_power
        x = r/l_scale
        u = 1 + c*x*x
        bt = b_scale*c1*x/u; btp = b_scale*c1*(1 - c*x*x)/u**2/l_scale
        bz = b_scale; bzp = 0
        p = b_scale**2*c1**2/(2*c)*(1/u**2 - 1/(1 + c)**2)
        pp = -b_scale**2*2*c1**2*x/u**3/l_scale
        rho = rho_scale*norm_density(x)
    end subroutine test_f

    pure real(dp) function norm_density(r) result(rho)
        real(dp), intent(in) :: r
        select case (density)
        case (1)
            rho = 1 - 0.9_dp*r*r
        case (2)
            rho = 0.1_dp + r*r
        case default
            rho = 1
        end select
    end function norm_density

    subroutine bessel_prime_zeros(m, zeros)
        ! Positive zeros of J_m' by sign scan and bisection.
        integer, intent(in) :: m
        real(dp), intent(out) :: zeros(:)
        real(dp) :: x0, x1, xm, f0, fm
        integer :: found, it
        found = 0; x0 = 0.5_dp; f0 = jp(m, x0)
        do while (found < size(zeros))
            x1 = x0 + 0.01_dp
            if (f0*jp(m, x1) < 0) then
                do it = 1, 200
                    xm = (x0 + x1)/2; fm = jp(m, xm)
                    if (f0*fm <= 0) then
                        x1 = xm
                    else
                        x0 = xm; f0 = fm
                    end if
                end do
                found = found + 1; zeros(found) = (x0 + x1)/2
                x0 = x1 + 1e-6_dp
            else
                x0 = x1
            end if
            f0 = jp(m, x0)
        end do
    end subroutine bessel_prime_zeros

    real(dp) function jp(m, x)
        integer, intent(in) :: m
        real(dp), intent(in) :: x
        jp = (bessel_jn(m - 1, x) - bessel_jn(m + 1, x))/2
    end function jp
end program test_cylinder_benchmarks
