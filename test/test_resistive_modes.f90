program test_resistive_modes
    ! Resistive modes of cylinders (docs/stability-flux-coordinates.md, resistive modes), B, rho
    ! and the radius of order one, mu0 = 1:
    !   waves    damped torsional Alfven waves of a uniform field, exact
    !   diffusion axial current in a plasma of nonuniform conductivity, exact
    !   viscous  damped sound waves across the field and shear flow, exact
    !   motion   sheared flow, ion drift and viscosities, independent solver
    !   rotation rigid rotation, exact shift of the frequency
    !   drift    ion drift against its dispersion relation
    !   ideal    internal kink of a screw pinch for eta -> 0, ideal eigenvalue
    !   tearing  m = 1 tearing mode of a force-free field with analytic Delta'
    !   chart    the tearing mode in a helically twisted angle
    !   free     free edge: current diffusion with a vacuum outside, exact, and the
    !            external kink for eta -> 0, ideal eigenvalue
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_ideal_flux, only: flux_space_t, flux_space_init, flux_equilibrium_t
    use milca_resistive_families, only: resistive_modes
    use milca_response_strip, only: ri_dispersion_gamma
    use ideal_flux_charts, only: cylinder_t, twisted_t
    use fortnum_roots, only: root_brent
    use fortnum_special_bessel, only: bessel_kn
    use fortnum_status, only: fortnum_status_t
    implicit none
    ! Force-free cylinder: a = 1, m = n = 1, k_z = 1/R0.
    real(dp), parameter :: alpha = 3.8_dp, kz = 2.4_dp
    character(32) :: mode
    mode = 'all'
    if (command_argument_count() > 0) call get_command_argument(1, mode)
    if (mode == 'all' .or. mode == 'waves') call waves()
    if (mode == 'all' .or. mode == 'diffusion') call diffusion()
    if (mode == 'all' .or. mode == 'viscous') call viscous()
    if (mode == 'all' .or. mode == 'motion') call motion()
    if (mode == 'all' .or. mode == 'rotation') call rotation()
    if (mode == 'all' .or. mode == 'drift') call drift()
    if (mode == 'all' .or. mode == 'ideal') call ideal()
    if (mode == 'all' .or. mode == 'tearing') call tearing()
    if (mode == 'all' .or. mode == 'chart') call chart()
    if (mode == 'all' .or. mode == 'free') call free_edge()
    print '(a)', 'PASS resistive modes ('//trim(mode)//')'
contains
    !> Torsional waves v_theta, b_theta ~ J1(k r) exp(i kz z) with b_z = b_r = 0:
    !> gamma^2 + gamma eta (k^2 + kz^2) + kz^2 B^2/rho = 0. E_z = eta j_z ~ J0(k r)
    !> vanishes at the wall for k a = j_01.
    subroutine waves()
        real(dp), parameter :: j01 = 2.404825557695773_dp
        real(dp), parameter :: etas(2) = [0.1_dp, 0.4_dp]
        type(cylinder_t) :: cyl
        complex(dp) :: got, want
        real(dp) :: damping
        integer :: j
        cyl = cylinder_t(a=1.0_dp, r0=1.0_dp, profile=2)
        do j = 1, 2
            damping = etas(j)*(j01**2 + 1)/2
            want = -damping + sqrt(cmplx(damping**2 - 1, 0, dp))
            got = growth(cyl, uniform(12), [0], [1], 1, 4, 1, 0.0_dp, etas(j), &
                want + (0.05_dp, 0.05_dp))
            print '(a,f5.2,2(2f13.9,2x))', 'waves: eta, gamma, exact', etas(j), got, want
            if (abs(got - want) > 1e-7_dp) error stop 'damped torsional wave'
        end do
    end subroutine waves

    !> Axial current along a uniform field exerts no force. With the resistivity
    !> eta/r^2 its potential obeys gamma r^2 a_z = eta (r a_z')'/r, so
    !> a_z = J0(j01 r^2) and gamma = -4 j01^2 eta.
    subroutine diffusion()
        real(dp), parameter :: j01 = 2.404825557695773_dp, eta = 0.02_dp
        type(cylinder_t) :: cyl
        complex(dp) :: got
        real(dp) :: want, err(2)
        integer :: j
        cyl = cylinder_t(a=1.0_dp, r0=1.0_dp, profile=2, conductivity=[0, 1])
        want = -4*j01**2*eta
        do j = 1, 2
            got = growth(cyl, uniform(6*j), [0], [0], 1, 4, 1, 0.0_dp, eta, &
                cmplx(want + 0.02_dp, 0, dp))
            err(j) = abs(got - want)
            print '(a,2f13.9,f14.9,es10.2)', 'diffusion: gamma, exact, error', got, want, err(j)
        end do
        ! The eigenvalue converges with twice the order 3 of the potential.
        if (err(1) > 1e-5_dp .or. err(2) > err(1)/20) error stop 'nonuniform conductivity'
    end subroutine diffusion

    !> m = n = 0 modes of the uniform field with no slip at the wall. Fast waves
    !> v_r ~ J1(k r), b_z ~ J0(k r) with J1(k a) = 0 and p = 0:
    !> (gamma + 2 nu k^2)(gamma + eta k^2) + k^2 B^2/rho = 0. Axial flow
    !> v_z ~ J0(k r) with J0(k a) = 0 moves no field: gamma = -nu k^2.
    subroutine viscous()
        real(dp), parameter :: j01 = 2.404825557695773_dp, j11 = 3.831705970207512_dp
        real(dp), parameter :: eta = 0.05_dp, nu = 0.1_dp
        type(cylinder_t) :: cyl
        complex(dp) :: got, want
        real(dp) :: s, d, err(2)
        integer :: j
        cyl = cylinder_t(a=1.0_dp, r0=1.0_dp, profile=2)
        s = (2*nu + eta)*j11**2/2; d = (2*nu - eta)*j11**2/2
        want = -s + sqrt(cmplx(d**2 - j11**2, 0, dp))
        got = growth(cyl, uniform(12), [0], [0], 1, 4, 1, 0.0_dp, eta, &
            want + (0.05_dp, 0.05_dp), nu)
        print '(a,2(2f13.9,2x))', 'viscous: fast wave, exact', got, want
        if (abs(got - want) > 1e-6_dp) error stop 'viscous fast wave'
        want = -nu*j01**2
        do j = 1, 2
            got = growth(cyl, uniform(12*j), [0], [0], 1, 4, 1, 0.0_dp, eta, &
                want + 0.02_dp, nu)
            print '(a,2(2f13.9,2x))', 'viscous: axial flow, exact', got, want
            err(j) = abs(got - want)
        end do
        ! Quadratic densities: fourth order in the cell size.
        if (err(1) > 2e-5_dp .or. err(2) > err(1)/12) error stop 'viscous axial flow'
    end subroutine viscous

    !> The kink of docs/s0-spectrum.md, (S2.1)-(S2.3): the resistive growth rate
    !> approaches the ideal one in proportion to eta.
    subroutine ideal()
        real(dp), parameter :: want = sqrt(0.1949752661_dp)
        type(cylinder_t) :: cyl
        real(dp) :: dev(2)
        integer :: j
        cyl = cylinder_t(a=2.0_dp, r0=2.5_dp, profile=1)
        do j = 1, 2
            dev(j) = abs(growth(cyl, uniform(48), [1], [-1], 1, 8, 1, 0.0_dp, &
                1e-4_dp/10**j, cmplx(0.45_dp, 0, dp)) - want)
        end do
        print '(a,2es11.3)', 'ideal: |gamma - ideal| at eta 1e-5, 1e-6', dev
        if (dev(2) > 1e-4_dp .or. dev(2) > 0.3_dp*dev(1)) &
            error stop 'the ideal limit is not reached'
    end subroutine ideal

    !> Sheared axial flow, ion drift and viscosities in a pinch between two conductors.
    !> Reference: rotating_pinch.py of benchmarks/stellarator-stability, primitive
    !> variables v, A and p1 on 48 Chebyshev points, converged to 2e-6, and to 4e-5 on 80
    !> points with nu > 0.
    subroutine motion()
        integer, parameter :: cases = 6
        !> Shear of the flow, drift, parallel and isotropic viscosity
        real(dp), parameter :: input(4, cases) = reshape([ &
            0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.1_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
            0.0_dp, 0.3_dp, 0.0_dp, 0.0_dp, 0.1_dp, 0.0_dp, 0.02_dp, 0.0_dp, &
            0.1_dp, 0.0_dp, 0.0_dp, 2e-3_dp, 0.1_dp, 0.3_dp, 0.02_dp, 1e-3_dp], [4, cases])
        complex(dp), parameter :: want(cases) = [(0.0942454_dp, 0.0_dp), &
            (0.0871033_dp, 0.1060581_dp), (0.0577064_dp, 0.0762767_dp), &
            (0.0870902_dp, 0.1060602_dp), (0.0408655_dp, 0.0952710_dp), &
            (0.0285131_dp, 0.1410254_dp)]
        type(cylinder_t) :: cyl
        complex(dp) :: got
        integer :: j
        cyl = cylinder_t(a=1.0_dp, r0=2.0_dp, profile=5, twist=0.5_dp)
        do j = 1, cases
            cyl%rotation = input(1, j)*[0.5_dp, 1.0_dp]
            if (input(4, j) > 0) then
                got = growth(cyl, 0.3_dp + 0.7_dp*uniform(24), [1], [-1], 1, 4, 1, &
                    5.0_dp/3, 1e-3_dp, 1.02_dp*want(j), input(4, j), drift=input(2, j), &
                    parallel=input(3, j))
            else
                got = growth(cyl, 0.3_dp + 0.7_dp*uniform(24), [1], [-1], 1, 4, 1, &
                    5.0_dp/3, 1e-3_dp, 1.02_dp*want(j), drift=input(2, j), &
                    parallel=input(3, j))
            end if
            print '(a,2(2f12.7,2x))', 'motion: growth rate, reference', got, want(j)
            if (abs(got - want(j)) > merge(5e-5_dp, 1e-5_dp, input(4, j) > 0)) &
                error stop 'motion: primitive variables'
        end do
    end subroutine motion

    !> A rigid rotation of the whole plasma only shifts the frequency by n times its
    !> angular velocity, with every other term switched on.
    subroutine rotation()
        type(cylinder_t) :: cyl
        complex(dp) :: rest, got
        real(dp), parameter :: omega = 0.15_dp
        cyl = cylinder_t(a=1.0_dp, r0=2.0_dp, profile=5, twist=0.5_dp)
        rest = growth(cyl, uniform(12), [2], [-2], 1, 4, 1, 5.0_dp/3, 1e-3_dp, &
            (0.05_dp, 0.05_dp), 1e-3_dp, drift=0.1_dp, parallel=0.02_dp)
        cyl%rotation = [omega, 0.0_dp]
        got = growth(cyl, uniform(12), [2], [-2], 1, 4, 1, 5.0_dp/3, 1e-3_dp, &
            rest + cmplx(0.01_dp, 2*omega, dp), 1e-3_dp, drift=0.1_dp, parallel=0.02_dp)
        print '(a,2(2f13.9,2x))', 'rotation: at rest, rotating', rest, got
        if (abs(got - rest - cmplx(0, 2*omega, dp)) > 1e-9_dp) error stop 'rotation: rigid'
    end subroutine rotation

    !> gamma = sqrt(gamma_I^2 - omega^2/4) + i omega/2 for the uniform drift frequency
    !> omega of a parabolic pressure, with an error of order 1/m^2.
    subroutine drift()
        type(cylinder_t) :: cyl
        complex(dp) :: ideal, got
        real(dp) :: omega, err(2)
        integer :: j, m
        cyl = cylinder_t(a=1.0_dp, r0=2.0_dp, profile=5, twist=0.5_dp)
        do j = 1, 2
            m = 4*j - 2
            ideal = growth(cyl, 0.3_dp + 0.7_dp*uniform(12), [m], [-m], 1, 4, 1, 5.0_dp/3, &
                1e-7_dp, (0.3_dp, 0.0_dp))
            ! k.v = drift m p'/r for the drift velocity v, p' = -r/2
            omega = 1.6_dp*real(ideal)
            got = growth(cyl, 0.3_dp + 0.7_dp*uniform(12), [m], [-m], 1, 4, 1, 5.0_dp/3, &
                1e-7_dp, real(ideal)*(0.63_dp, 0.84_dp), drift=2*omega/m)
            err(j) = abs(got/real(ideal) - (0.6_dp, 0.8_dp))
            print '(a,i3,2f11.7,es10.2)', 'drift: m, gamma over the ideal rate, error', m, &
                got/real(ideal), err(j)
        end do
        if (err(2) > 1e-3_dp .or. err(2) > err(1)/4) error stop 'drift: dispersion relation'
    end subroutine drift

    !> Constant-psi and resistive-inertial layer with the analytic Delta' of the
    !> force-free field. The next order of the layer theory is eta^(2/5) smaller, a
    !> factor 2.5 per decade of eta.
    subroutine tearing()
        real(dp), parameter :: etas(3) = [1e-5_dp, 1e-6_dp, 1e-7_dp]
        type(cylinder_t) :: cyl
        real(dp) :: rs, fp, dprime, want, dev(3)
        complex(dp) :: got, again
        integer :: j, ok
        call resonance(rs, fp, dprime)
        cyl = cylinder_t(a=1.0_dp, r0=1/kz, profile=4, alpha=alpha)
        do j = 1, 3
            call ri_dispersion_gamma(etas(j), fp, dprime, want, ok)
            if (ok /= 0) error stop 'dispersion relation'
            got = growth(cyl, packed(60, rs, 0.01_dp), [1], [1], 1, 4, 1, 0.0_dp, &
                etas(j), cmplx(want, 0, dp))
            dev(j) = abs(got/want - 1)
            print '(a,es9.1,2es14.5,es10.2,a,2f8.4)', 'tearing: eta, gamma, layer theory', &
                etas(j), real(got), want, dev(j), ', rs, Delta''', rs, dprime
        end do
        if (dev(3) > 0.01_dp .or. any(dev(2:) > dev(:2)/2)) error stop 'tearing growth rate'
        ! A start value on the eigenvalue makes the shifted matrix singular
        again = growth(cyl, packed(60, rs, 0.01_dp), [1], [1], 1, 4, 1, 0.0_dp, etas(3), got)
        print '(a,es10.2)', 'tearing: start on the eigenvalue, change', abs(again/got - 1)
        if (abs(again/got - 1) > 1e-5_dp) error stop 'start on the eigenvalue'
    end subroutine tearing

    !> The same mode in the angle theta with geometric angle theta + k rho^2
    !> sin(theta - 2 zeta), a chart with two field periods.
    subroutine chart()
        type(cylinder_t) :: cyl
        type(twisted_t) :: tw
        real(dp) :: rs, fp, dprime, dev(2)
        complex(dp) :: got, want
        integer :: w, j, k
        integer, allocatable :: m(:), n(:)
        call resonance(rs, fp, dprime)
        cyl = cylinder_t(a=1.0_dp, r0=1/kz, profile=4, alpha=alpha)
        want = growth(cyl, packed(16, rs, 0.05_dp), [1], [1], 1, 4, 1, 0.0_dp, 1e-3_dp, &
            cmplx(0.05_dp, 0, dp))
        tw%a = 1; tw%r0 = 1/kz; tw%profile = 4; tw%alpha = alpha; tw%k = 0.2_dp; tw%nper = 2
        do w = 1, 2
            m = [((j, j=1 - 2*w, 1 + 2*w), k=-w, w)]
            n = [((1 + 2*k, j=1 - 2*w, 1 + 2*w), k=-w, w)]
            got = growth(tw, packed(16, rs, 0.05_dp), m, n, 2, 24, 16, 0.0_dp, 1e-3_dp, want)
            dev(w) = abs(got/want - 1)
        end do
        print '(a,2es14.6,a,2es10.2)', 'chart: gamma', want, ', deviation of windows 1, 2', dev
        if (dev(2) > 1e-3_dp .or. dev(2) > dev(1)) error stop 'dependence on the chart'
    end subroutine chart

    !> Diffusion along a uniform field, a_z ~ J_m(k r) inside and r^-m outside,
    !> without force: continuity gives J_(m-1)(k a) = 0 and gamma = -eta k^2.
    !> Then the external kink of the uniform current, whose ideal eigenvalue
    !> test_ideal_flux compares with the cylinder solver.
    subroutine free_edge()
        real(dp), parameter :: zero(2) = [2.404825557695773_dp, 3.831705970207512_dp]
        real(dp), parameter :: eta = 0.05_dp, r0 = 3.0_dp, pi = acos(-1.0_dp)
        real(dp), parameter :: kink = sqrt(0.20748624028_dp)
        type(cylinder_t) :: cyl
        complex(dp) :: v(2, 2), got
        real(dp) :: want, x, field, ratio, dev(3)
        integer :: m, j
        cyl = cylinder_t(a=1.0_dp, r0=1.0_dp, profile=2)
        do m = 1, 2
            ! Without axial variation the displacement moves no flux.
            v = 0; v(2, 2) = (2*pi)**2/m
            want = -eta*zero(m)**2
            got = growth(cyl, uniform(12), [m], [0], 1, 8, 1, 0.0_dp, eta, &
                cmplx(want + 0.01_dp, 0, dp), vacuum=v)
            print '(a,i2,2f14.9,f14.9)', 'free edge: m, diffusion, exact', m, got, want
            if (abs(got - want) > 1e-7_dp) error stop 'diffusion with a vacuum outside'
        end do
        cyl = cylinder_t(a=1.0_dp, r0=r0, profile=3)
        ! The kink of test_ideal_flux: B_theta = 1, B_z = sqrt(7) at the edge.
        x = 1/r0; field = 1 - sqrt(7.0_dp)/r0
        ratio = bessel_kn(1, x)/(x*(bessel_kn(0, x) + bessel_kn(2, x))/2)/r0*(2*pi)**2
        v(1, :) = [cmplx(field**2, 0, dp), cmplx(0, -field, dp)]*ratio
        v(2, :) = [cmplx(0, field, dp), cmplx(1, 0, dp)]*ratio
        do j = 1, 3
            got = growth(cyl, 0.2_dp + 0.8_dp*uniform(48), [1], [-1], 1, 8, 1, &
                5.0_dp/3, 1e-3_dp/10**j, cmplx(1.02_dp*kink, 0, dp), vacuum=v)
            dev(j) = real(got)/kink - 1
            print '(a,es9.1,2f12.8,2es11.3)', 'free edge: eta, kink, ideal, deviation', &
                1e-3_dp/10**j, real(got), kink, dev(j), aimag(got)
        end do
        ! Skin layers at the edge and the core make the approach as sqrt(eta).
        if (abs(dev(3)) > 4e-3_dp .or. any(abs(dev(2:)) > 0.4_dp*abs(dev(:2)))) &
            error stop 'the free edge does not approach the ideal kink'
    end subroutine free_edge

    !> Growth rate nearest to sigma, with no slip at the wall for a viscosity nu.
    function growth(equilibrium, edges, m, n, nfp, ntheta, nzeta, gam, eta, sigma, nu, &
            vacuum, drift, parallel) result(rate)
        class(flux_equilibrium_t), intent(in) :: equilibrium
        real(dp), intent(in) :: edges(:), gam, eta
        integer, intent(in) :: m(:), n(:), nfp, ntheta, nzeta
        complex(dp), intent(in) :: sigma
        real(dp), intent(in), optional :: nu, drift, parallel
        complex(dp), intent(in), optional :: vacuum(:, :)
        complex(dp) :: rate, rates(1)
        complex(dp), allocatable :: x(:, :)
        type(flux_space_t) :: space
        real(dp) :: residual(1)
        integer :: ok
        call flux_space_init(space, edges, 3, m, n, nfp, ntheta, nzeta, ok, &
            resistive=.true., viscous=present(nu), vacuum=vacuum)
        if (ok /= 0) error stop 'space'
        allocate(x(space%ndof, 1))
        call resistive_modes(space, equilibrium, gam, 1.0_dp, eta, sigma, rates, x, &
            residual, ok, nu, drift, parallel)
        if (ok /= 0) error stop 'eigenvalue search'
        if (residual(1) > 1e-6_dp) error stop 'residual of the quadratic problem'
        rate = rates(1)
    end function growth

    pure function uniform(ne) result(edges)
        integer, intent(in) :: ne
        real(dp) :: edges(0:ne)
        integer :: j
        edges = [(real(j, dp)/ne, j=0, ne)]
    end function uniform

    !> Cells packed around rs with a density 1 + (1/2w)/(1 + ((rho - rs)/w)^2).
    function packed(ne, rs, w) result(edges)
        integer, intent(in) :: ne
        real(dp), intent(in) :: rs, w
        real(dp) :: edges(0:ne), lo, hi, mid, goal
        integer :: j, k
        do j = 0, ne
            goal = share(0.0_dp, rs, w) &
                + (share(1.0_dp, rs, w) - share(0.0_dp, rs, w))*j/ne
            lo = 0; hi = 1
            do k = 1, 60
                mid = (lo + hi)/2
                if (share(mid, rs, w) < goal) then
                    lo = mid
                else
                    hi = mid
                end if
            end do
            edges(j) = (lo + hi)/2
        end do
        edges(0) = 0; edges(ne) = 1
    end function packed

    pure real(dp) function share(r, rs, w)
        real(dp), intent(in) :: r, rs, w
        share = r + atan((r - rs)/w)/2
    end function share

    !> Resonance F = Btheta/r + kz Bz = 0 of m = 1, F'(rs) and Delta' of the
    !> radial flux from the Chandrasekhar-Kendall solutions alpha Z1(kappa r)
    !> + kz r kappa Z1'(kappa r), Z = J, Y (docs/linear-mhd-oracles.md).
    subroutine resonance(rs, fp, dprime)
        real(dp), intent(out) :: rs, fp, dprime
        type(fortnum_status_t) :: stat
        real(dp), parameter :: h = 1e-5_dp
        real(dp) :: inner(-1:1), outer(-1:1), cj, cy
        integer :: i
        call root_brent(field, 0.65_dp, 0.99_dp, rs, stat, xtol=1e-14_dp)
        if (stat%code /= 0) error stop 'resonance'
        fp = (field(rs + h) - field(rs - h))/(2*h)
        cj = branch(1.0_dp, .true.); cy = branch(1.0_dp, .false.)
        do i = -1, 1
            inner(i) = branch(rs + i*h, .true.)
            outer(i) = branch(rs + i*h, .true.)*cy - branch(rs + i*h, .false.)*cj
        end do
        dprime = (outer(1) - outer(-1))/(2*h*outer(0)) - (inner(1) - inner(-1))/(2*h*inner(0))
    end subroutine resonance

    pure real(dp) function field(r)
        real(dp), intent(in) :: r
        field = bessel_j1(alpha*r)/r + kz*bessel_j0(alpha*r)
    end function field

    pure real(dp) function branch(r, regular)
        real(dp), intent(in) :: r
        logical, intent(in) :: regular
        real(dp) :: kappa, x
        kappa = sqrt(alpha**2 - kz**2); x = kappa*r
        if (regular) then
            branch = alpha*bessel_j1(x) + kz*x*(bessel_j0(x) - bessel_jn(2, x))/2
        else
            branch = alpha*bessel_y1(x) + kz*x*(bessel_y0(x) - bessel_yn(2, x))/2
        end if
    end function branch
end program test_resistive_modes
