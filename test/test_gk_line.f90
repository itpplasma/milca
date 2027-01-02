!> Integral equation of gyrokinetics on a field line (docs/gyrokinetics.md, "Integral equation on
!! the line").
!! (a) the line continued by the shift theta_0 = -2 pi m reproduces the turns of the file, and the
!!     pitch operator is symmetric and conserves particles;
!! (b) trapped particles in uniform phi without drift follow H = (omega + omega_T) phi/omega, and
!!     infinitely frequent collisions leave none of H;
!! (c) M'(omega) against differences, with collisions and sheared flow. Response to sheared flow in a
!!     uniform field against the integral over the straight orbits;
!! (d) Cyclone case with Boltzmann electrons against gk_tube_eigen, another discretisation in
!!     (v_par, mu) and z;
!! (e) kinetic electrons against GX,
!!     benchmarks/linear/ITG_cyclone/itg_miller_kinetic_electrons_correct.out.nc of
!!     https://bitbucket.org/gyrokinetics/gx (MIT licence), growth of |phi|^2 from t = 34 to 40,
!!     and equal particle fluxes of ions and electrons;
!! (f) all roots in a region: the leading one and those that further columns and nodes give,
!!     the leading two with start values of a coarse velocity grid.
!! (g) kinetic ballooning mode with magnetic fluctuations at beta = 0.015 against GX,
!!     benchmarks/linear/KBM/kbm_miller_correct.out.nc, mean over the second half of the run;
!! (h) leading mode of a sheared flow with magnetic fluctuations on two pitch grids;
!! (i) maxima of B on three turns that differ by rounding give the same matrix as equal ones.
!! (j) slowing-down ions: response on straight orbits against the integral over the velocity along
!!     the field, for which int -(dF/dv) dv over the speeds above |v_par| is F(|v_par|), the jump of
!!     F at birth included. Slope of their pressure against differences;
!! (k) ions of ever higher energy only dilute the others: the growth rate without them within their
!!     density over their temperature, for both distributions.
!! (l) fast Maxwellian ions in resonance with their drift, in a uniform field and potential, against the
!!     integral over both velocities. Limit: error of the rule in ln E, 5e-4, and of the pitch cells;
!! (m) the same with the responses to A and dB_par, their field equations included;
!! (n) collisions on a line with many wells, magnetic fluctuations and three parts: moments of a given
!!     field against the matrix times this field, which share the orbits but not their sums, the
!!     heat at a single energy E against E times the density, M'(omega) against differences, and the current
!!     that phi drives against the density that A drives
!! (o) W7-X at r/a = 0.7 on three turns with Boltzmann electrons against a linear run of GX on the same
!!     192 points. LINE_W7X holds the line that GX computed from the fixed-boundary standard
!!     configuration of https://github.com/landreman/vmec_equilibria. GX: 32 x 12 moments, means over the
!!     last quarter of 450 outputs, which scatter by 3e-5. Limit: pitch cells and energies, 1e-3.
!!     The two fastest modes of a search with contour integrals on every second point and those on all points
!! usage: test_gk_line CBC32_EIK LINE_W7X
program test_gk_line
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_eik, only: gk_eik_t, gk_eik_read, gk_eik_extend, gk_eik_derivative
    use milca_gk_flux_tube, only: gk_tube_t, gk_tube_eigen
    use milca_gk_line
    implicit none
    real(dp), parameter :: ky(3) = [0.3_dp, 0.4_dp, 0.5_dp], gamma(3) = [0.231_dp, 0.264_dp, 0.254_dp]
    complex(dp), parameter :: ballooning(3) = [(1.0759_dp, 0.3137_dp), (1.3378_dp, 0.2433_dp), (1.5989_dp, 0.1693_dp)]
    type(gk_eik_t) :: e, x
    type(gk_line_t) :: t, short
    type(gk_species_t) :: s(2), one(1)
    character(512) :: path
    complex(dp) :: w, om(1), few(8), many(14)
    complex(dp), allocatable :: phi(:), psi(:, :), m(:, :), plus(:, :), minus(:, :), along(:), slope(:)
    real(dp), allocatable :: scaled(:, :)
    real(dp) :: ions(2, 3), electrons(2, 3), drive(3)
    integer :: k, st, n, count, all
    logical :: ok = .true.

    call get_command_argument(1, path)
    call gk_eik_read(trim(path), e, st)
    if (st /= 0) error stop 'eik'
    x = gk_eik_extend(e, 1, 1)
    call check('continued line', maxval(abs(x%gds2 - e%gds2)) + maxval(abs(x%gds21 - e%gds21)) &
        + maxval(abs(x%cvdrift - e%cvdrift)) + maxval(abs(x%theta - e%theta)), 1e-6_dp)
    t%dl = (e%theta(2) - e%theta(1))/e%gradpar(1)
    t%bmag = e%bmag
    t%wave2 = 0*e%bmag; t%curvature = t%wave2; t%gradb = t%wave2

    ! (a), (b): trapped particles alone
    call gk_line_setup(t, 16, 0, 12)
    n = t%nz
    allocate (m(n, n), plus(n, n), minus(n, n), phi(n), slope(n), psi(n, 14), &
        scaled(t%trapped, t%trapped))
    scaled = spread(t%mass, 2, t%trapped)*t%pitch
    call check('symmetric pitch operator', maxval(abs(scaled - transpose(scaled)))/maxval(abs(scaled)), 1e-14_dp)
    call check('conservation', maxval(abs(sum(scaled(:, 6:), 1)))/maxval(abs(scaled)), 1e-14_dp)
    one(1) = gk_species_t(charge=2.0_dp, temperature=0.7_dp, density=0.3_dp, mass=3.0_dp, &
        fprim=0.8_dp, tprim=2.5_dp)
    w = (0.2_dp, 0.1_dp)
    call gk_line_matrix(t, one, 0.4_dp, w, m)
    ! 1 - share (1 + omega_T T/(omega Z)), <omega_T> = -k_y f
    call check('uniform phi', maxval(abs(sum(m, 2) - 0.3_dp*2*(2/0.7_dp - sum(t%share, 2) &
        *(2/0.7_dp - 0.4_dp*0.8_dp/w)))), 1e-12_dp)
    one%nu = 1e9_dp
    call gk_line_matrix(t, one, 0.4_dp, w, m)
    call check('collisions without end', maxval(abs(sum(m, 2)/(0.3_dp*4/0.7_dp) - 1)), 1e-6_dp)

    ! (c)
    t%wave2 = e%gds2/e%bmag**2; t%curvature = e%cvdrift/2; t%gradb = e%gbdrift/2
    call gk_line_setup(t, 12, 6, 6)
    one%nu = 0.05_dp; one%sheared = 1.7_dp
    along = [(cmplx(cos(0.3_dp*k), sin(0.7_dp*k), dp), k=1, n)]
    call gk_line_matrix(t, one, 0.4_dp, w, m, along, slope)
    call gk_line_matrix(t, one, 0.4_dp, w + 1e-4_dp, plus)
    call gk_line_matrix(t, one, 0.4_dp, w - 1e-4_dp, minus)
    call check('derivative in omega', maxval(abs(matmul(plus - minus, along)/2e-4_dp - slope)) &
        /maxval(abs(slope)), 1e-5_dp)

    call straight_orbits()
    call born_on_straight_orbits()
    call hot_in_resonance()
    call rounded_maxima()
    call many_wells()
    call stellarator()

    ! (d)
    call gk_line_setup(t, 24, 12, 16)
    s%fprim = 0.8_dp; s%tprim = 2.49_dp
    s(2)%charge = -1; s(2)%boltzmann = .true.
    phi = 0
    w = (0.2_dp, 0.1_dp)
    call gk_line_root(t, s, 0.3_dp, 1e-8_dp, w, phi, st)
    if (st /= 0) error stop 'Boltzmann root'
    om = reference(0.3_dp)
    print '(a, 4f9.5)', 'Boltzmann electrons, line and (v_par, mu)', w, om
    call check('growth rate', abs(aimag(w - om(1)))/aimag(om(1)), 0.01_dp)
    call check('frequency', abs(real(w - om(1)))/real(om(1)), 0.005_dp)

    ! (e)
    call gk_line_setup(t, 16, 8, 12)
    s(2)%boltzmann = .false.; s(2)%mass = 2.7e-4_dp
    do k = 1, 3
        call gk_line_root(t, s, ky(k), 1e-8_dp, w, phi, st)
        if (st /= 0) error stop 'root'
        print '(f5.2, a, 2f9.5, a, f7.3)', ky(k), '  omega, gamma', w, '  gamma of GX', gamma(k)
        call check('growth rate against GX', abs(aimag(w)/gamma(k) - 1), 0.025_dp)
        call gk_line_flux(t, s(1), ky(k), w, phi, ions)
        call gk_line_flux(t, s(2), ky(k), w, phi, electrons)
        drive = [1.0_dp, 0.8_dp, 2.49_dp]
        call check('ambipolar', abs(sum((ions(1, :) - electrons(1, :))*drive)) &
            /sum(abs(ions(1, :)*drive)), 1e-7_dp)
        if (sum(ions(2, :)*drive) <= 0 .or. sum(electrons(2, :)*drive) <= 0) error stop 'heat flows inwards'
    end do

    ! (f)
    call gk_line_modes(t, s, ky(3), (0.0_dp, 0.3_dp), [0.8_dp, 0.25_dp], 24, 1e-8_dp, few, &
        psi(:, :8), count, st)
    if (st /= 0) error stop 'modes'
    call gk_line_modes(t, s, ky(3), (0.0_dp, 0.3_dp), [0.8_dp, 0.25_dp], 96, 1e-8_dp, many, &
        psi, all, st)
    print '(a, 2i3, 12f8.4)', 'modes', count, all, many(:min(all, 6))
    call check('leading root of the region', abs(few(1) - w)/abs(w), 1e-7_dp)
    call check('the same by more nodes', abs(many(1) - w)/abs(w), 1e-7_dp)
    if (count < 2) error stop 'only one root'
    ! Start values of a coarse velocity grid, and the second root when the first is known
    short = t
    call gk_line_setup(short, 7, 3, 6)
    call gk_line_modes(t, s, ky(3), (0.0_dp, 0.3_dp), [0.8_dp, 0.25_dp], 40, 1e-8_dp, many, &
        psi, all, st, wanted=1, coarse=short)
    if (st /= 0 .or. all < 1) error stop 'search that stops'
    call check('leading root from a coarse grid', abs(many(1) - w)/abs(w), 1e-7_dp)
    if (all >= count) error stop 'the search did not stop'
    call gk_line_modes(t, s, ky(3), (0.0_dp, 0.3_dp), [0.8_dp, 0.25_dp], 40, 1e-8_dp, many, &
        psi, all, st, wanted=2, coarse=short, known=few(:1))
    if (st /= 0 .or. all < 1) error stop 'search with a known root'
    call check('root after the known one', abs(many(1) - few(2))/abs(few(2)), 1e-7_dp)

    ! (g)
    t%beta = 0.015_dp
    call gk_line_setup(t, 16, 8, 12)
    deallocate (phi)
    deallocate (psi)
    allocate (phi(2*n), psi(2*n, 14))
    do k = 1, 3
        phi = 0
        w = ballooning(k)*1.1_dp
        call gk_line_root(t, s, ky(k), 1e-8_dp, w, phi, st)
        if (st /= 0) error stop 'ballooning mode'
        print '(f5.2, 2(a, 2f9.5))', ky(k), '  omega, gamma', w, '  GX', ballooning(k)
        call check('ballooning mode of GX', abs(w - ballooning(k))/abs(ballooning(k)), 0.012_dp)
        call gk_line_flux(t, s(1), ky(k), w, phi, ions)
        call gk_line_flux(t, s(2), ky(k), w, phi, electrons)
        call check('ambipolar', abs(sum((ions(1, :) - electrons(1, :))*drive)) &
            /sum(abs(ions(1, :)*drive)), 1e-7_dp)
    end do

    ! (h)
    t%beta = 0.002_dp
    s%sheared = 1
    do k = 1, 2
        call gk_line_setup(t, 14*k, 6, 10)
        call gk_line_modes(t, s, 0.1_dp, (0.0_dp, 0.51_dp), [0.5_dp, 0.5_dp], 24, 1e-6_dp, many, psi, count, st)
        if (st /= 0 .or. count == 0) error stop 'modes with flow'
        om(1) = merge(many(1), om(1), k == 1)
    end do
    print '(a, 4f9.5)', 'sheared flow, 14 and 28 pitch cells', om, many(1)
    call check('pitch cells with sheared flow', abs(many(1) - om(1))/abs(many(1)), 0.05_dp)
    t%beta = 0
    call gk_line_setup(t, 12, 6, 12)
    call dilution()
    if (.not. ok) error stop 'FAIL'
contains
    subroutine born_on_straight_orbits()
        type(gk_line_t) :: line
        type(gk_species_t) :: fast(1)
        integer, parameter :: points = 121, speeds = 4000
        real(dp), parameter :: step = 0.1_dp, birth = 30, critical = 9, mass = 4, charge = 2, &
            slope = 1.3_dp, ky = 0.4_dp, h = 1e-4_dp
        complex(dp) :: m(points, points), field(points), exact(points), kernel(speeds), near(speeds)
        real(dp) :: v(speeds), f(speeds), above(speeds), dv, born, slow, p(3), change
        integer :: i, j
        line%dl = step
        allocate (line%bmag(points), source=1 + 1e-9_dp)
        line%bmag(points/2 + 1) = 1
        allocate (line%wave2(points), line%curvature(points), line%gradb(points), source=0.0_dp)
        call gk_line_setup(line, 0, 48, 24)
        fast(1) = gk_slowing_down(charge, mass, 0.1_dp, birth, critical, slope, 2.0_dp)
        call gk_pressure(fast(1), p(1), change)
        fast(1)%tprim = 0
        call gk_line_matrix(line, fast, ky, w, m)
        field = [(exp(-((i - 50)*step/1.2_dp)**2), i=1, points)]
        ! Density of v_par per direction: 2 pi int F v dv
        born = sqrt(2*birth/mass); slow = sqrt(2*critical/mass)
        dv = born/speeds
        v = [((j - 0.5_dp)*dv, j=1, speeds)]
        f = 1/(v**3 + slow**3)
        f = f/(2*sum(v**2*f)*dv)
        above(speeds) = f(speeds)*v(speeds)*dv/2
        do j = speeds - 1, 1, -1
            above(j) = above(j + 1) + (f(j)*v(j) + f(j + 1)*v(j + 1))*dv/2
        end do
        do i = 1, points
            exact(i) = charge*field(i)*2*sum(f)*dv/mass
            do j = 1, points
                kernel = exp((0, 1)*w*(abs(i - j) + 0.5_dp)*step/v)
                near = 1
                if (i /= j) near = exp((0, 1)*w*(abs(i - j) - 0.5_dp)*step/v)
                kernel = (kernel - near)/((0, 1)*w)*merge(2, 1, i == j)
                exact(i) = exact(i) + field(j)*(0, 1)*sum((w*charge/mass*f - ky*slope*above)*kernel)*dv
            end do
        end do
        exact = 0.1_dp*charge*exact
        call check('slowing-down ions on straight orbits', &
            maxval(abs(matmul(m, field) - exact))/maxval(abs(exact)), 1e-3_dp)
        do i = -1, 1, 2
            fast(1) = gk_slowing_down(charge, mass, 0.1_dp*(1 - i*h*slope), birth, &
                critical*(1 - i*h*2), 0.0_dp, 0.0_dp)
            call gk_pressure(fast(1), p(2 + i), p(2))
        end do
        call check('slope of their pressure', abs((p(1) - p(3))/(2*h)/change - 1), 1e-6_dp)
    end subroutine born_on_straight_orbits

    !> (l)
    subroutine hot_in_resonance()
        type(gk_line_t) :: line
        type(gk_species_t) :: hot(1)
        integer, parameter :: points = 121, energies = 24, speeds = 2000
        real(dp), parameter :: ky = 0.5_dp, temperature = 20, mass = 1.5_dp, charge = 2, c = 0.3_dp, g = 0.25_dp, &
            k2 = 0.8_dp, fprim = 0.5_dp, tprim = 2, width = 7
        complex(dp) :: m(points, points), local, all(3*points, 3*points), block(3, 3)
        real(dp) :: couple(3), x
        integer :: a, b
        real(dp) :: along, across, e, drift, d, error
        integer :: i, j
        ! Steps long enough that no particle feels the ends
        line%dl = 10
        allocate (line%bmag(points), source=1 + 1e-9_dp)
        line%bmag(points/2 + 1) = 1
        allocate (line%wave2(points), source=k2)
        allocate (line%curvature(points), source=c)
        allocate (line%gradb(points), source=g)
        call gk_line_setup(line, 0, 48, energies)
        hot(1) = gk_species_t(charge=charge, temperature=temperature, mass=mass, fprim=fprim, tprim=tprim, fast=.true.)
        call gk_line_matrix(line, hot, ky, w, m)
        ! Uniform phi, in velocities over (2 T/m)^(1/2)
        d = width/speeds; local = 0
        do j = 1, speeds
            across = (j - 0.5_dp)*d
            do i = 1, speeds
                along = (i - 0.5_dp)*d; e = along**2 + across**2
                drift = ky*temperature/charge*(2*c*along**2 + g*across**2)
                local = local + exp(-e)*across*bessel_j0(ky/charge*across*sqrt(2*temperature*mass*k2))**2 &
                    *(w*charge/temperature - ky*(fprim + tprim*(e - 1.5_dp)))/(w - drift)
            end do
        end do
        local = charge*(charge/temperature - local*4/sqrt(acos(-1.0_dp))*d**2)
        ! Pole of the trapezoidal rule in ln E
        error = exp(-2*acos(-1.0_dp)*atan2(aimag(w), real(w))*(energies - 1)/8.9_dp)
        print '(a, 4f9.5, es9.1)', 'hot ions in resonance, line and local integral, error', sum(m(points/2 + 1, :)), &
            local, error
        call check('hot ions in resonance', abs(sum(m(points/2 + 1, :))/local - 1), 3e-3_dp)
        line%beta = 0.03_dp; line%compression = .true.
        call gk_line_setup(line, 0, 48, energies)
        call gk_line_matrix(line, hot, ky, w, all)
        block = 0
        do j = 1, speeds
            across = (j - 0.5_dp)*d
            x = ky/charge*across*sqrt(2*temperature*mass*k2)
            do i = 1, speeds
                along = (i - 0.5_dp)*d; e = along**2 + across**2
                drift = ky*temperature/charge*(2*c*along**2 + g*across**2)
                ! Potential, v_par A and mu dB_par over the charge, averaged over the gyration
                couple = [bessel_j0(x), along*sqrt(2*temperature/mass)*bessel_j0(x), &
                    temperature/charge*across**2*2*bessel_j1(x)/x]
                do b = 1, 3
                    do a = 1, 3
                        ! Both directions: terms odd in the velocity along the field cancel
                        if (mod(merge(1, 0, a == 2) + merge(1, 0, b == 2), 2) == 1) cycle
                        block(a, b) = block(a, b) + couple(a)*couple(b)*exp(-e)*across &
                            *(w*charge/temperature - ky*(fprim + tprim*(e - 1.5_dp)))/(w - drift)
                    end do
                end do
            end do
        end do
        block = -charge*block*4/sqrt(acos(-1.0_dp))*d**2
        block(2, 2) = 2/line%beta*ky**2*k2 - block(2, 2)
        block(1, 1) = block(1, 1) + charge**2/temperature
        block(3, 3) = block(3, 3) - 2/line%beta
        do b = 1, 3
            do a = 1, 3
                local = sum(all((a - 1)*points + points/2 + 1, (b - 1)*points + 1:b*points))
                print '(a, 2i2, 4f11.6)', 'fields', a, b, local, block(a, b)
                call check('hot ions, three fields', abs(local - block(a, b)) &
                    /sqrt(abs(block(a, a)*block(b, b))), 3e-3_dp)
            end do
        end do
    end subroutine hot_in_resonance

    subroutine dilution()
        type(gk_species_t) :: three(3)
        complex(dp) :: none, with(2), shape(n)
        integer :: i, kind
        three(1:2) = s
        three%sheared = 0
        three(1)%density = 0.9_dp; three(1)%fprim = (0.8_dp - 0.1_dp*3)/0.9_dp
        none = (0.2_dp, 0.2_dp); shape = 0
        call gk_line_root(t, three(:2), 0.3_dp, 1e-10_dp, none, shape, st)
        if (st /= 0) error stop 'diluted root'
        do kind = 1, 2
            do i = 1, 2
                associate (energy => 1e3_dp*10**(i - 1))
                    three(3) = gk_species_t(density=0.1_dp, temperature=energy, fprim=3.0_dp, tprim=2.0_dp)
                    if (kind == 2) three(3) = gk_slowing_down(1.0_dp, 1.0_dp, 0.1_dp, 3*energy, &
                        energy, 3.0_dp, 2.0_dp)
                end associate
                with(i) = none
                call gk_line_root(t, three, 0.3_dp, 1e-10_dp, with(i), shape, st)
                if (st /= 0) error stop 'root with fast ions'
            end do
            print '(a, 6f10.6)', 'dilution, omega without and with fast ions', none, with
            ! Density over temperature is the size of the response that remains
            call check('dilution', maxval(abs(with - none)*[1e3_dp, 1e4_dp])/abs(none), 0.3_dp)
        end do
    end subroutine dilution

    subroutine straight_orbits()
        !! H = i k_y m v g_p/T int phi(l') exp(i omega |l - l'|/|v|) dl'/v from the side the particle
        !! comes from, over a Maxwellian of v by the midpoint rule
        type(gk_line_t) :: line
        type(gk_species_t) :: flow(1)
        integer, parameter :: points = 121, speeds = 4000
        real(dp), parameter :: thermal = sqrt(0.7_dp/3), dv = 6*thermal/speeds, step = 0.1_dp
        complex(dp) :: with(points, points), without(points, points), field(points), exact, kernel
        real(dp) :: v(speeds), maxwellian(speeds), worst
        integer :: i, j
        line%dl = step
        allocate (line%bmag(points), source=1 + 1e-9_dp)
        line%bmag(points/2 + 1) = 1
        allocate (line%wave2(points), line%curvature(points), line%gradb(points), source=0.0_dp)
        call gk_line_setup(line, 0, 24, 16)
        flow(1) = gk_species_t(charge=2.0_dp, temperature=0.7_dp, density=0.3_dp, mass=3.0_dp)
        call gk_line_matrix(line, flow, 0.4_dp, w, without)
        flow%sheared = 1.7_dp
        call gk_line_matrix(line, flow, 0.4_dp, w, with)
        field = [(exp(-((i - 50)*step/1.2_dp)**2), i=1, points)]
        v = [((j - 0.5_dp)*dv, j=1, speeds)]
        maxwellian = exp(-v**2/(2*thermal**2))/(sqrt(2*acos(-1.0_dp))*thermal)*dv
        with(:, 1) = matmul(with - without, field)
        worst = 0
        do i = 1, points
            exact = 0
            do j = 1, points
                kernel = sum(maxwellian*exp((0, 1)*w*abs(i - j)*step/v))
                exact = exact + sign(1.0_dp, real(i - j, dp))*merge(0, 1, i == j)*kernel*field(j)*step
            end do
            exact = -flow(1)%charge*flow(1)%density*(0, 1)*0.4_dp*3/0.7_dp*1.7_dp*exact
            without(i, 1) = exact
        end do
        worst = maxval(abs(with(:, 1) - without(:, 1)))/maxval(abs(without(:, 1)))
        call check('sheared flow on straight orbits', worst, 0.01_dp)
    end subroutine straight_orbits

    subroutine rounded_maxima()
        type(gk_line_t) :: line
        integer, parameter :: points = 75
        real(dp), parameter :: pi = acos(-1.0_dp)
        complex(dp) :: equal(points, points), rounded(points, points)
        integer :: i
        line%dl = 6*pi/points
        line%bmag = [(1 - 0.2_dp*cos(2*pi*(modulo(i - 1, 25) - 12)/25), i=1, points)]
        line%wave2 = 0*line%bmag; line%curvature = line%wave2 - 0.3_dp; line%gradb = line%curvature
        call gk_line_setup(line, 14, 6, 10, 3)
        call gk_line_matrix(line, one, 0.4_dp, w, equal)
        ! The maximum lies on both sides of the seam of two turns
        line%bmag(51) = line%bmag(51)*(1 + 4*epsilon(1.0_dp))
        call gk_line_setup(line, 14, 6, 10, 3)
        call gk_line_matrix(line, one, 0.4_dp, w, rounded)
        call check('maxima apart by rounding', maxval(abs(rounded - equal))/maxval(abs(equal)), 1e-7_dp)
    end subroutine rounded_maxima

    subroutine stellarator()
        real(dp), parameter :: ky(3) = [0.65_dp, 0.8_dp, 1.05_dp]
        complex(dp), parameter :: gx(3) = [(0.16032_dp, 0.22905_dp), (0.25367_dp, 0.28064_dp), &
            (0.44284_dp, 0.31458_dp)]
        type(gk_line_t) :: line, half
        type(gk_species_t) :: s(2)
        character(512) :: path
        real(dp), allocatable :: raw(:, :)
        complex(dp), allocatable :: phi(:), shapes(:, :)
        complex(dp) :: w, whole(28), sparse(28)
        integer :: unit, points, k, st, count, found
        call get_command_argument(2, path)
        open (newunit=unit, file=trim(path), status='old', action='read')
        read (unit, *) points, line%dl
        allocate (raw(4, points), phi(points))
        read (unit, *) raw
        close (unit)
        line%bmag = raw(1, :); line%wave2 = raw(2, :)/raw(1, :)**2
        line%curvature = raw(3, :); line%gradb = raw(4, :)
        call gk_line_setup(line, 28, 12, 20, 3)
        s%fprim = 1; s%tprim = 4
        s(2)%charge = -1; s(2)%boltzmann = .true.
        do k = 1, 3
            phi = 0
            w = gx(k)*1.05_dp
            call gk_line_root(line, s, ky(k), 1e-8_dp, w, phi, st)
            if (st /= 0) error stop 'W7-X'
            print '(f5.2, 2(a, 2f9.5))', ky(k), '  W7-X: omega, gamma', w, '  GX', gx(k)
            call check('W7-X against GX', abs(w - gx(k))/abs(gx(k)), 3e-3_dp)
        end do
        ! Contour integrals on all points and on every second one
        call gk_line_setup(line, 14, 6, 10, 3)
        half%dl = 2*line%dl; half%bmag = line%bmag(::2); half%wave2 = line%wave2(::2)
        half%curvature = line%curvature(::2); half%gradb = line%gradb(::2)
        call gk_line_setup(half, 7, 3, 6, 3)
        allocate (shapes(points, 28))
        call gk_line_modes(line, s, ky(2), (0.0_dp, 0.51_dp), [1.9_dp, 0.5_dp], 80, 1e-8_dp, whole, shapes, count, st)
        if (st /= 0 .or. count < 2) error stop 'modes of W7-X'
        call gk_line_modes(line, s, ky(2), (0.0_dp, 0.51_dp), [1.9_dp, 0.5_dp], 40, 1e-8_dp, sparse, shapes, found, st, &
            wanted=2, coarse=half)
        if (st /= 0 .or. found < 2) error stop 'modes of W7-X from half of the points'
        print '(a, 2i3, 8f9.5)', 'modes of W7-X', count, found, whole(:2), sparse(:2)
        call check('modes from half of the points', maxval(abs(sparse(:2) - whole(:2))/abs(whole(:2))), 1e-6_dp)
    end subroutine stellarator

    subroutine many_wells()
        type(gk_line_t) :: line
        type(gk_species_t) :: still
        integer, parameter :: points = 120
        real(dp), parameter :: pi = acos(-1.0_dp), step = 1e-4_dp
        complex(dp) :: field(points, 2), cells(2*points, 2*points), total(2*points), &
            parts(3, 2*points), heat(3, 2*points), ahead(2*points, 2*points), behind(2*points, 2*points), &
            change(2*points), upper(points, points), lower(points, points)
        integer :: i
        line%dl = 0.1_dp; line%beta = 0.01_dp
        line%bmag = [(1 - 0.05_dp*cos(2*pi*i/40.0_dp) - 0.1_dp*cos(2*pi*i/13.0_dp), i=1, points)]
        line%wave2 = [(1 + (i/60.0_dp - 1)**2, i=1, points)]
        line%curvature = [(0.3_dp*cos(0.2_dp*i), i=1, points)]; line%gradb = line%curvature
        call gk_line_setup(line, 8, 4, 4, 3)
        line%energy = line%energy(2:2); line%weight = line%weight(2:2)
        ! Every orbit runs both ways, and pitch scattering is symmetric. So the current at z per phi at z' is minus
        ! the density at z' per A at z, both times the volume 1/B. The rule along the orbit departs from it by 0.106, 0.069,
        ! 0.049, 0.033 on 60 to 480 points, without collisions by as much
        still = one(1); still%sheared = 0; still%nu = 1
        call response(line, still, 0.4_dp, w, cells)
        do i = 1, points
            lower(:, i) = cells(points + 1:, i)/line%bmag(i); upper(:, i) = cells(:points, points + i)/line%bmag(i)
        end do
        call check('current of phi, density of A', norm2(abs(upper + transpose(lower)))/norm2(abs(upper)), 0.1_dp)
        field = reshape([(cmplx(cos(0.3_dp*i), sin(0.7_dp*i), dp), i=1, 2*points)], [points, 2])
        call response(line, one(1), 0.4_dp, w, cells)
        call response(line, one(1), 0.4_dp, w, parts, heat=heat, phi=field)
        total = matmul(reshape(field, [2*points]), cells)
        call check('moments of a field', maxval(abs(parts(1, :) + one(1)%fprim*parts(2, :) &
            + one(1)%tprim*parts(3, :) - total))/maxval(abs(total)), 1e-12_dp)
        call check('heat at one energy', maxval(abs(heat - line%energy(1)*parts))/maxval(abs(heat)), 1e-14_dp)
        call gk_line_matrix(line, one, 0.4_dp, w, cells, reshape(field, [2*points]), change)
        call gk_line_matrix(line, one, 0.4_dp, w + step, ahead)
        call gk_line_matrix(line, one, 0.4_dp, w - step, behind)
        total = matmul(ahead - behind, reshape(field, [2*points]))/(2*step)
        call check('derivative in omega, many wells', maxval(abs(total - change))/maxval(abs(change)), 1e-5_dp)
    end subroutine many_wells

    function reference(k) result(om)
        !! Root of the flux tube on 32 points per turn, 32 v_par and 16 mu nodes
        real(dp), intent(in) :: k
        complex(dp) :: om(1)
        type(gk_tube_t) :: p
        p%dbdz = gk_eik_derivative(e%theta, e%bmag)
        p%z = e%theta; p%bmag = e%bmag; p%gradpar = e%gradpar(1)
        p%kperp2 = k**2*t%wave2; p%cv = k*t%curvature; p%gb = k*t%gradb
        p%omega_n = -k*s(1)%fprim; p%omega_t = -k*s(1)%tprim
        call gk_tube_eigen(p, 32, 16, (0.2_dp, 0.12_dp), om, psi(:, :1), st)
        if (st /= 0) error stop 'flux tube'
    end function reference

    subroutine check(name, value, limit)
        character(*), intent(in) :: name
        real(dp), intent(in) :: value, limit
        print '(a, t40, es10.2, a, es9.1)', name, value, '  limit', limit
        ok = ok .and. value <= limit
    end subroutine check
end program test_gk_line
