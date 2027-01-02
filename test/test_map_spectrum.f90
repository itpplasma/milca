program test_map_spectrum
    ! Hessian of the spline-Fourier map energy as second route to the ideal spectrum
    ! (docs/stability.md, M5), adiabatic index 0, fixed edge.
    ! torus: Solov'ev torus of Fu et al. (1992), n = 2, against the tokamak solver on the
    ! analytic equilibrium. torus and qa: the lowest map mode has the same quotient of
    ! energy and kinetic energy in the flux-coordinate energy density.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_toroidal_profile, only: toroidal_profile_t
    use milca_equilibrium_import, only: import_profile_t, spline_profile
    use milca_spline_fourier_map
    use milca_map_spectrum, only: map_lowest
    use milca_hot_pressure, only: hot_pressure_t
    use milca_ideal_flux, only: flux_point, flux_point_t
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_spline_fourier_wout, only: sf_write_wout
    use milca_stability_driver, only: given, family_study, found_growth, program_defaults, r0, rows, chart, &
        cells, gam, eta, growth, free, found_lambda, found_space, found_chart
    use milca_ideal_families, only: family_near, family_mode_t
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    ! pinch: T_par pressure at B = pinch_field and tangent of the field angle over r in the
    ! toroidal flux s.
    real(dp), parameter :: pinch_pressure(2) = [0.1_dp, -0.1_dp], pinch_field = 0.8_dp, &
        pinch_iota(2) = [0.6_dp, -0.3_dp]
    character(16) :: case
    call get_command_argument(1, case)
    select case (case)
    case ('torus')
        call torus()
    case ('qa')
        call qa()
    case ('pinch')
        call pinch()
    case ('limits')
        call limits()
    case default
        error stop 'usage: test_map_spectrum torus|qa|pinch|limits'
    end select
contains
    subroutine torus()
        ! R^2 = 1 + 2 r cos t, Z = E r sin t/R, q = q0 <R^-3>, R B_phi = 1.
        integer, parameter :: nt = 256, nk = 121, mpol = 12
        ! tokamak: test_toroidal_benchmarks solovev_1 at adiabatic index 0.
        real(dp), parameter :: a = 1.0_dp/3, elongation = 2, q0 = 0.3_dp, &
            psi = elongation*a**2/(2*q0), tokamak = 1.698230_dp**2
        type(sf_map_t) :: symmetric, map
        type(toroidal_profile_t) :: profile
        real(dp) :: t(nt), r(nk), s(nk), q(nk), major(nt), boundary(4, 0:0, 0:mpol)
        real(dp) :: h, edge, lowest, quotient, field
        integer :: i, m, status
        t = [(2*pi*i/nt, i = 1, nt)]
        r = [(a*real(i - 1, dp)/(nk - 1), i = 1, nk)]
        q = [(q0*sum((1 + 2*r(i)*cos(t))**(-1.5_dp))/nt, i = 1, nk)]
        ! Toroidal flux over 2 pi, d/dr = E r <R^-3>, by Simpson's rule between the knots.
        s(1) = 0; h = r(2)
        do i = 2, nk
            s(i) = s(i - 1) + elongation*h/6*(r(i - 1)*q(i - 1)/q0 + r(i)*q(i)/q0 &
                + 4*(r(i) - h/2)*sum((1 + 2*(r(i) - h/2)*cos(t))**(-1.5_dp))/nt)
        end do
        edge = s(nk); s = s/edge
        call set_profile(profile, s, 1/q, &
            2*psi**2/a**2*(1 + 1/elongation**2)*(1 - (r/a)**2))
        major = sqrt(1 + 2*a*cos(t))
        boundary = 0
        do m = 0, mpol
            boundary(1, 0, m) = 2*sum(major*cos(m*t))/nt
            boundary(4, 0, m) = 2*sum(elongation*a*sin(t)/major*sin(m*t))/nt
        end do
        boundary(1, 0, 0) = boundary(1, 0, 0)/2
        call solve(symmetric, profile, 2*pi*edge, 2, boundary, 0, 12)
        ! The axisymmetric state among the harmonics |n| <= 2.
        call create(map, profile, 2*pi*edge, 2, mpol, 1, 12)
        map%y = 0
        do i = 1, map%nmode
            do m = 1, symmetric%nmode
                if (map%m(i) == symmetric%m(m) .and. map%n(i) == 0) &
                    map%y(:, i, :) = symmetric%y(:, m, :)
            end do
        end do
        call compare(map, 1.0_dp, lowest, quotient, field)
        print '(a,3es16.8)', 'torus: map, flux energy, tokamak solver', lowest, quotient, -tokamak
        if (abs(lowest/tokamak + 1) > 1e-4_dp) error stop 'torus: eigenvalue'
        if (abs(quotient/lowest - 1) > 1e-5_dp) error stop 'torus: energy'
        print '(a,es10.2)', 'torus: error of R B_phi in the wout file', field - 1
        ! 3.3e-5 with 12 radial elements, 0.8e-5 with 20.
        if (abs(field - 1) > 1e-4_dp) error stop 'torus: R B_phi'
    end subroutine torus

    subroutine qa()
        ! Precise QA of Landreman and Paul (2022), boundary to 1e-3 m, volume-averaged
        ! beta 1 %, VMEC++ profiles, on two Fourier sets.
        real(dp), parameter :: b(4, 18) = reshape([ &
            0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.16357_dp, -0.12537_dp, &
            0.0_dp, 2.0_dp, 0.01153_dp, -0.01143_dp, 1.0_dp, -3.0_dp, 0.00118_dp, 0.00088_dp, &
            1.0_dp, -2.0_dp, 0.00612_dp, 0.00692_dp, 1.0_dp, -1.0_dp, 0.03696_dp, 0.03358_dp, &
            1.0_dp, 0.0_dp, 0.16588_dp, 0.21539_dp, 1.0_dp, 1.0_dp, -0.10888_dp, 0.08004_dp, &
            1.0_dp, 2.0_dp, -0.02129_dp, 0.01942_dp, 1.0_dp, 3.0_dp, -0.0023_dp, 0.00204_dp, &
            2.0_dp, -1.0_dp, 0.00003_dp, -0.00133_dp, 2.0_dp, 0.0_dp, 0.01583_dp, 0.01561_dp, &
            2.0_dp, 1.0_dp, 0.02547_dp, 0.00008_dp, 2.0_dp, 2.0_dp, 0.00359_dp, -0.00716_dp, &
            2.0_dp, 3.0_dp, 0.00202_dp, -0.00162_dp, 3.0_dp, 0.0_dp, 0.00068_dp, 0.00207_dp, &
            3.0_dp, 1.0_dp, 0.00013_dp, 0.00145_dp, 3.0_dp, 2.0_dp, 0.00012_dp, 0.00175_dp], &
            [4, 18])
        integer, parameter :: sets(2, 2) = reshape([8, 3, 10, 4], [2, 2])
        type(sf_map_t) :: map
        type(toroidal_profile_t) :: profile
        real(dp) :: boundary(4, -3:3, 0:3), s(5), lowest, quotient, gap(2)
        integer :: k
        s = [(0.25_dp*(k - 1), k = 1, 5)]
        call set_profile(profile, s, 0.413402_dp + 0.011717_dp*s + 0.000353_dp*s**2, &
            0.00994902_dp*(1 - s))
        boundary = 0
        do k = 1, size(b, 2)
            boundary(1, nint(b(2, k)), nint(b(1, k))) = b(3, k)
            boundary(4, nint(b(2, k)), nint(b(1, k))) = b(4, k)
        end do
        do k = 1, 2
            call solve(map, profile, 0.0838573_dp, 2, boundary, 3, 8, sets(:, k))
            call compare(map, 0.75_dp, lowest, quotient)
            print '(a,2i4,2es16.8)', 'qa: m, n, map, flux energy', sets(:, k), lowest, quotient
            gap(k) = abs(quotient - lowest)
        end do
        ! The field energy of the mode over its kinetic energy is of order 1.
        if (gap(2) > 1e-4_dp) error stop 'qa: energy'
        if (gap(2) > gap(1)/4) error stop 'qa: no convergence'
    end subroutine qa

    subroutine pinch()
        ! Internal m = 1 mode with anisotropic pressure: torus of radius 1 and minor radius
        ! e, n = 0.45/e, against the straight circular pinch, second order in e.
        integer, parameter :: periods(3) = [6, 12, 24], elements = 24
        real(dp), parameter :: k = 0.45_dp, t(2) = [1.0_dp, 3.0_dp]
        ! Growth rate over v_A/a at the resistivity mu0 a v_A/1000, v_A of the field on the axis, and with
        ! a free edge: benchmarks/stellarator-stability/anisotropic_pinch.py, 60 and 120 points equal.
        real(dp), parameter :: resistive(2) = [7.71912e-2_dp, 8.79016e-2_dp], &
            vacuum(2) = [3.647673e-1_dp, 3.844874e-1_dp], pinch_free(2) = [0.3_dp, 0.3_dp], &
            flux_free(2) = [0.47745812_dp, 0.49025025_dp]
        real(dp) :: rate(3, 3)
        type(sf_map_t) :: symmetric, map, kink
        type(toroidal_profile_t) :: profile
        type(hot_pressure_t) :: hot
        real(dp) :: s(5), boundary(4, 0:0, 0:1), e, flux, straight(2), lowest(1), gap(3, 2), limit, quotient, field
        integer :: i, j, c, m, status
        s = [(0.25_dp*(i - 1), i = 1, 5)]
        do c = 1, 2
            hot%profile = pinch_pressure; hot%anisotropy = t(c); hot%critical_field = pinch_field
            straight(c) = pinch_eigenvalue(k, t(c), flux)
            do j = 1, 3
                e = k/periods(j)
                call set_profile(profile, s, (pinch_iota(1) + pinch_iota(2)*s)/e, 0*s)
                boundary = 0
                boundary(1, 0, 0) = 1; boundary(1, 0, 1) = e; boundary(4, 0, 1) = e
                call solve(symmetric, profile, 2*pi*flux*e**2, periods(j), boundary, 0, elements, &
                    [6, 0], hot)
                call create(map, profile, 2*pi*flux*e**2, periods(j), 6, 1, elements, hot)
                map%y = 0
                do i = 1, map%nmode
                    do m = 1, symmetric%nmode
                        if (map%m(i) == symmetric%m(m) .and. map%n(i) == 0) &
                            map%y(:, i, :) = symmetric%y(:, m, :)
                    end do
                end do
                call map_lowest(map, 4*abs(straight(c))/e**2, lowest, status)
                if (status /= 0) error stop 'pinch: eigenvalue'
                gap(j, c) = lowest(1)*e**2 - straight(c)
                if (j > 1) then
                    call set_profile(profile, s, (pinch_free(1) + pinch_free(2)*s)/e, 0*s)
                    call solve(kink, profile, 2*pi*flux_free(c)*e**2, periods(j), boundary, 0, elements, &
                        [6, 0], hot)
                    rate(j, :) = flux_rates(symmetric, kink, e, periods(j), sqrt(-straight(c)))
                end if
                if (j > 1) cycle
                call compare(map, sqrt(4*abs(straight(c)))/e, lowest(1), quotient, field)
                print '(a,f4.1,2es14.6)', 'pinch: T_perp/T_par, map Hessian, flux-coordinate energy', t(c), &
                    lowest(1)*e**2, quotient*e**2
                if (abs(quotient/lowest(1) - 1) > 1e-3_dp) error stop 'pinch: flux-coordinate energy'
            end do
            limit = (4*gap(3, c) - gap(2, c))/3
            print '(a,f4.1,5es14.6)', 'pinch: T_perp/T_par, straight, torus - straight, limit', &
                t(c), straight(c), gap(:, c), limit
            ! The next order leaves 1.6e-5/16 between the last two aspect ratios.
            if (abs(limit) > 3e-6_dp) error stop 'pinch: limit of large aspect ratio'
            rate(1, :) = (4*rate(3, :) - rate(2, :))/3/[sqrt(-straight(c)), resistive(c), vacuum(c)] - 1
            print '(a,3es10.2)', 'pinch: ideal, resistive and free-edge rate in flux coordinates, error', rate(1, :)
            if (any(abs(rate(1, :)) > 2e-4_dp)) error stop 'pinch: growth rate in flux coordinates'
        end do
    end subroutine pinch

    subroutine limits()
        ! Uniform field B = 1 in a cylinder of radius 1 with a uniform pressure p_par(B) of a species
        ! with T_perp/T_par = t at 0.8 B, axial wave number k. With
        !     tau = 1 - (p_par - p_perp)/B^2, sigma = 1 + (dp_perp/dB)/B
        ! shear modes have omega^2 = tau k^2 and compressional ones tau k^2 + sigma j^2, j a zero of J_m'.
        ! The first grow for tau < 0 (firehose), the second for sigma < 0 (mirror). Torus with R_0 = periods/k.
        integer, parameter :: periods(3) = [48, 96, 192], cases = 6
        real(dp), parameter :: k = 0.45_dp, ratio = 0.8_dp, j1 = 1.8411837813406593_dp, &
            t(cases) = [0.5_dp, 0.5_dp, 0.5_dp, 3.0_dp, 3.0_dp, 3.0_dp], &
            wanted(cases) = [0.05_dp, -0.05_dp, -0.1_dp, 0.5_dp, 0.1_dp, -0.1_dp]
        type(sf_map_t) :: map
        type(toroidal_profile_t) :: profile
        type(family_mode_t) :: modes(1)
        real(dp) :: boundary(4, 0:0, 0:1), e, b, d, parallel, slope, curvature, p, tau, sigma, &
            found(3), exact, limit, unit, growing(3)
        integer :: c, i
        logical :: mirror
        b = 1/ratio
        do c = 1, cases
            mirror = t(c) > 1
            ! p_par = p b/(1 - t (1 - b)) and its derivatives in B at p = 1
            d = 1 - t(c)*(1 - b)
            parallel = b/d; slope = (1 - t(c))/d**2/ratio; curvature = -2*t(c)*(1 - t(c))/d**3/ratio**2
            p = (1 - wanted(c))/merge(curvature, slope, mirror)
            tau = 1 - p*slope; sigma = 1 - p*curvature
            exact = tau*k**2
            if (.not. tau < 0) exact = exact + sigma*j1**2
            do i = 1, 3
                e = k/periods(i)
                boundary = 0
                boundary(1, 0, 0) = 1; boundary(1, 0, 1) = e; boundary(4, 0, 1) = e
                profile%iota = [1e-4_dp/e]; profile%pressure = [0.0_dp]
                call solve(map, profile, pi*e**2, periods(i), boundary, 0, 8, [4, 0])
                if (.not. allocated(given)) allocate (given)
                call flux_state(map, given)
                ! A uniform species keeps the uniform field in equilibrium, also where the energy has no minimum
                if (allocated(given%hot)) deallocate (given%hot)
                allocate (given%hot)
                given%hot%profile = [p]; given%hot%anisotropy = t(c)
                given%hot%critical_field = ratio
                call program_defaults()
                r0 = 1; rows = 0; rows(:, 1) = [-periods(i), 0, 3]; chart = 'vmec'; cells = 24; gam = 0
                call family_study('')
                unit = (e*given%b0)**2
                growing(i) = -found_lambda*unit
                found(i) = -growing(i)
                if (tau < 0 .or. sigma < 0) cycle
                call family_near(found_space, found_chart, 0.0_dp, 1.0_dp, exact/unit, modes)
                if (modes(1)%status /= 0) error stop 'limits: compressional mode'
                found(i) = modes(1)%lambda*unit
            end do
            ! Orders e and e^2 left out: the field varies by e over the section
            limit = (8*found(3) - 6*found(2) + found(1))/3
            print '(a,f4.1,2f8.4,a,5es13.5,a,es10.2)', 'limits: t, tau, sigma', t(c), tau, sigma, ' omega^2', found, limit, &
                exact, ' growth^2', growing(3)
            ! Neighbours of the limit grow or not
            if (min(tau, sigma) > 0 .neqv. growing(3) < 1e-10_dp) error stop 'limits: stability'
            ! In the unstable range of the mirror mode the growth rises with the wave number across the field
            ! up to that of the mesh
            if (sigma < 0) then
                if (.not. growing(3) > 1e3_dp*abs(exact)) error stop 'limits: mirror'
            else if (abs(limit/exact - 1) > 1.5e-3_dp) then
                error stop 'limits: frequency'
            end if
        end do
    end subroutine limits

    function flux_rates(map, kink, e, period, expected) result(rate)
        ! Ideal and resistive growth rate of map and that of kink with a free edge, of the solver
        ! in flux coordinates over v_A/e.
        type(sf_map_t), intent(in) :: map, kink
        real(dp), intent(in) :: e, expected
        integer, intent(in) :: period
        real(dp) :: rate(3)
        if (.not. allocated(given)) allocate (given)
        call flux_state(map, given)
        call program_defaults()
        r0 = 1; rows = 0; rows(:, 1) = [-period, 0, 4]; chart = 'pest'; cells = 32; gam = 0; eta = 0
        call family_study('')
        rate(1) = found_growth*e*given%b0
        eta = 1e-3_dp*e/given%b0; growth = 1.1_dp*expected/(e*given%b0)
        call family_study('')
        rate(2) = found_growth*e*given%b0
        eta = 0; free = .true.
        call flux_state(kink, given)
        call family_study('')
        rate(3) = found_growth*e*given%b0; free = .false.
    end function flux_rates

    real(dp) function pinch_eigenvalue(k, t, flux) result(lambda)
        ! Lowest omega^2 mu0 rho a^2/B(0)^2 of m = 1 in the pinch of radius 1 with the axial
        ! wave number -k: linear elements, bisection with the number of negative pivots.
        ! flux: toroidal flux over 2 pi at B(0) = 1.
        real(dp), intent(in) :: k, t
        real(dp), intent(out) :: flux
        integer, parameter :: n = 2000
        real(dp), parameter :: h = 1.0_dp/n
        real(dp) :: form(3, 3, n), field(n), y(2), f1(2), f2(2), f3(2), f4(2), low, high
        integer :: i, it
        flux = 0.5_dp
        do it = 1, 40
            y = [1.0_dp, 0.0_dp]
            do i = 1, n
                call pinch_point((i - 1)*h, y, t, k, flux, f1)
                call pinch_point((i - 0.5_dp)*h, y + h/2*f1, t, k, flux, f2)
                call pinch_point((i - 0.5_dp)*h, y + h/2*f2, t, k, flux, f3, form(:, :, i))
                call pinch_point(i*h, y + h*f3, t, k, flux, f4)
                field(i) = y(1) + h/2*f2(1)
                y = y + h/6*(f1 + 2*f2 + 2*f3 + f4)
            end do
            if (abs(y(2) - flux) < 1e-13_dp) exit
            flux = y(2)
        end do
        low = -1; high = 0
        do it = 1, 50
            lambda = (low + high)/2
            if (pinch_below(form, field, h, lambda)) then
                high = lambda
            else
                low = lambda
            end if
        end do
    end function pinch_eigenvalue

    pure logical function pinch_below(form, field, h, lambda)
        ! Whether an eigenvalue lies below lambda.
        real(dp), intent(in) :: form(:, :, :), field(:), h, lambda
        real(dp) :: c(3, 3), a(2, 2), ends(2, 2), pivot, r
        integer :: i
        ! xi and xi' at the midpoint from the two end values.
        ends = reshape([0.5_dp, -1/h, 0.5_dp, 1/h], [2, 2])
        pivot = 0; pinch_below = .false.
        do i = 1, size(field)
            r = (i - 0.5_dp)*h
            c = form(:, :, i)
            c(1, 1) = c(1, 1) - lambda*r
            c(3, 3) = c(3, 3) - lambda*r/field(i)**2
            ! The tangential displacement has no radial derivative and is eliminated.
            a = c(1:2, 1:2) - spread(c(1:2, 3), 2, 2)*spread(c(3, 1:2), 1, 2)/c(3, 3)
            a = h*matmul(transpose(ends), matmul(a, ends))
            if (i == 1) then
                ! A regular m = 1 mode has xi' = 0 on the axis.
                pivot = sum(a); cycle
            end if
            pivot = pivot + a(1, 1)
            if (pivot <= 0) then
                pinch_below = .true.; return
            end if
            pivot = a(2, 2) - a(1, 2)**2/pivot
        end do
    end function pinch_below

    pure subroutine pinch_point(r, y, t, k, flux, slope, form)
        ! y = (|B|, toroidal flux c over 2 pi). slope: dy/dr from the radial force balance
        ! d/dr (p_perp + B^2/2) = -tau B_theta^2/r. form: second variation of
        ! w = B^2/2 - P(c) g(B) per r dr in (xi, xi', e) of the displacement
        ! xi_r = xi cos, xi x B|_r = e sin of the phase theta - k z:
        ! dH.Q + J_H.(xi x Q) + 2 w_cB dc Q_par + w_cc dc^2 + w_c xi.grad(xi c'),
        ! Q = curl(xi x B), dc = -xi c', H = tau B, J_H = curl H.
        real(dp), intent(in) :: r, y(2), t, k, flux
        real(dp), intent(out) :: slope(2)
        real(dp), intent(out), optional :: form(3, 3)
        real(dp) :: b, d, g, g1, g2, p, p1, turn, turn1, by, bz, tau, tau1, bz1, by1, c1, c2
        real(dp), dimension(3) :: qr, qy, qz, along, u, v, x, dx
        b = y(1); d = 1 - t + t*b/pinch_field
        g = b/pinch_field/d; g1 = (1 - t)/d**2/pinch_field
        g2 = -2*t*(1 - t)/d**3/pinch_field**2
        p = pinch_pressure(1) + pinch_pressure(2)*y(2)/flux; p1 = pinch_pressure(2)/flux
        turn = pinch_iota(1) + pinch_iota(2)*y(2)/flux
        bz = b/sqrt(1 + (r*turn)**2); by = r*turn*bz
        tau = 1 - p*g1/b
        c1 = r*bz
        slope = [(-tau*r*(turn*bz)**2 - p1*c1*(g - b*g1))/(b*(1 - p*g2)), c1]
        if (.not. present(form)) return
        turn1 = pinch_iota(2)/flux*c1
        bz1 = bz*(slope(1)/b - r*turn*(turn + r*turn1)/(1 + (r*turn)**2))
        by1 = (turn + r*turn1)*bz + r*turn*bz1
        tau1 = -p1*c1*g1/b - p*slope(1)*(g2/b - g1/b**2)
        c2 = bz + r*bz1
        ! Coefficients in (xi, xi', e): Q, displacement along theta and z.
        x = [1, 0, 0]; dx = [0, 1, 0]
        qr = -(by/r - k*bz)*x
        qy = [-by1, -by, -k]
        qz = [-(bz/r + bz1), -bz, -1/r]
        along = (by*qy + bz*qz)/b
        u = [0.0_dp, 0.0_dp, bz/b**2]; v = [0.0_dp, 0.0_dp, -by/b**2]
        form = tau*(outer(qr, qr) + outer(qy, qy) + outer(qz, qz) - outer(along, along)) &
            + (1 - p*g2)*outer(along, along) &
            - (tau1*bz + tau*bz1)*(outer(v, qr) - outer(x, qz)) &
            + (tau1*by + tau*(by1 + by/r))*(outer(x, qy) - outer(u, qr)) &
            + 2*p1*g1*c1*outer(x, along) &
            - p1*g*(outer(x, c2*x + c1*dx) - c1*outer(u/r - k*v, x))
        form = r*(form + transpose(form))/2
    end subroutine pinch_point

    pure function outer(a, b)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: outer(3, 3)
        outer = spread(a, 2, 3)*spread(b, 1, 3)
    end function outer

    subroutine set_profile(profile, s, iota, pressure)
        type(toroidal_profile_t), intent(out) :: profile
        real(dp), intent(in) :: s(:), iota(:), pressure(:)
        type(import_profile_t) :: p
        logical :: ok
        p = spline_profile(s, iota, ok)
        if (.not. ok) error stop 'profile'
        call profile%set_hermite_iota(p%knots, p%values, p%slopes)
        p = spline_profile(s, pressure, ok)
        if (.not. ok) error stop 'profile'
        call profile%set_hermite_pressure(p%knots, p%values, p%slopes)
    end subroutine set_profile

    subroutine create(map, profile, phiedge, nfp, mpol, ntor, elements, hot)
        type(sf_map_t), intent(out) :: map
        type(toroidal_profile_t), intent(in) :: profile
        real(dp), intent(in) :: phiedge
        integer, intent(in) :: nfp, mpol, ntor, elements
        type(hot_pressure_t), intent(in), optional :: hot
        integer :: status
        call sf_map_init(map, nfp, mpol, ntor, elements, 3, 0, 0, 0, status, harmonic=.true.)
        if (status /= SF_OK) error stop 'resolution'
        call sf_map_set_profiles(map, profile, phiedge, hot)
    end subroutine create

    subroutine solve(map, profile, phiedge, nfp, boundary, nb, elements, set, hot)
        type(sf_map_t), intent(out) :: map
        type(toroidal_profile_t), intent(in) :: profile
        integer, intent(in) :: nfp, nb, elements
        real(dp), intent(in) :: phiedge, boundary(:, -nb:, 0:)
        integer, intent(in), optional :: set(2)
        type(hot_pressure_t), intent(in), optional :: hot
        type(sf_map_report_t) :: report
        real(dp), allocatable :: r(:), z(:)
        integer :: status, mn(2)
        mn = [ubound(boundary, 3), nb]
        if (present(set)) mn = set
        call create(map, profile, phiedge, nfp, mn(1), mn(2), elements, hot)
        call sf_map_set_boundary(map, boundary, nb, status)
        if (status /= SF_OK) error stop 'boundary'
        allocate (r(0:mn(2)), z(0:mn(2)))
        call sf_map_centroid_axis(map, r, z)
        call sf_map_initial(map, r, z, status)
        if (status /= SF_OK) error stop 'initial map'
        call sf_map_solve(map, 1e-10_dp, 100, report, status)
        if (status /= SF_OK) error stop 'equilibrium'
    end subroutine solve

    subroutine compare(map, b0, lowest, quotient, edge)
        ! lowest: lowest eigenvalue omega^2 mu0 rho of the map Hessian. quotient: the
        ! same quotient of its mode from the energy density in flux coordinates.
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: b0
        real(dp), intent(out) :: lowest, quotient
        !> R B_phi on the edge.
        real(dp), intent(out), optional :: edge
        type(vmec_flux_t) :: state
        type(sf_map_t) :: mode
        type(flux_point_t) :: point
        real(dp), parameter :: step = 1e-3_dp, &
            stencil(-2:2) = [1.0_dp/12, -2.0_dp/3, 0.0_dp, 2.0_dp/3, -1.0_dp/12]
        real(dp) :: d(3, 0:3), jets(12), form(12, 12), mass(3, 3), along(3), at(3), x(3)
        real(dp) :: energy, kinetic, weight, jac, h(3), values(1)
        integer :: r, i, j, c, q, status
        mode = map
        call map_lowest(map, b0**2, values, status, mode%y)
        if (status /= 0) error stop 'eigenvalue'
        lowest = values(1)
        call flux_state(map, state)
        energy = 0; kinetic = 0
        !$omp parallel do schedule(dynamic) reduction(+: energy, kinetic) default(shared) &
        !$omp private(r, i, j, c, q, status, d, jets, form, mass, along, &
        !$omp at, x, weight, jac, h, point)
        do r = 1, map%nrad
            ! The stencil stays in the element.
            h = step
            h(1) = min(step, 0.4_dp*(map%rho(r) - map%breaks(map%elem(r) - 1)), &
                0.4_dp*(map%breaks(map%elem(r)) - map%rho(r)))
            weight = map%wrad(r)*(2*pi)**2/(map%ntheta*map%nphi)
            do j = 1, map%nphi
                do i = 1, map%ntheta
                    at = [map%rho(r), map%theta(i), map%phi(j)]
                    d = 0
                    d(:, 0) = densities(map, mode, at)
                    do c = 1, 3
                        do q = -2, 2
                            if (q == 0) cycle
                            x = at; x(c) = x(c) + q*h(c)
                            d(:, c) = d(:, c) + stencil(q)/h(c)*densities(map, mode, x)
                        end do
                    end do
                    jets = reshape(d, [12])
                    call flux_point(state, at(1), at(2), at(3), 0.0_dp, 1.0_dp, form, mass, &
                        jac, status)
                    if (status /= 0) error stop 'flux_point'
                    call state%evaluate(at(1), at(2), at(3), point)
                    along = [0.0_dp, point%iota - point%lam(2), 1 + point%lam(1)]
                    energy = energy + weight*abs(jac)*dot_product(jets, matmul(form, jets))
                    ! Motion along B does not count, it is free at adiabatic index 0.
                    kinetic = kinetic + weight*abs(jac)*(dot_product(d(:, 0), &
                        matmul(mass, d(:, 0))) - dot_product(along, matmul(mass, d(:, 0)))**2 &
                        /dot_product(along, matmul(mass, along)))
                end do
            end do
        end do
        !$omp end parallel do
        quotient = energy/kinetic*state%b0**2
        if (present(edge)) edge = state%b0
    end subroutine compare

    function densities(map, mode, at) result(d)
        ! sqrt(g) xi^i of the displacement of the label theta + lambda at fixed phi.
        type(sf_map_t), intent(in) :: map, mode
        real(dp), intent(in) :: at(3)
        real(dp) :: d(3), x(3), dx(3), b(3), jac, v(10), dv(10), jp
        integer :: status
        call sf_map_point(map, at(1), at(2), at(3), x, b, jac, status, v)
        call sf_map_point(mode, at(1), at(2), at(3), dx, b, jac, status, dv)
        jp = v(2)*v(7) - v(3)*v(6)
        d(1) = dv(1)*v(7) - dv(5)*v(3)
        d(2) = v(2)*dv(5) - v(6)*dv(1) - jp*dx(3)/(1 + v(9))
        d(3) = 0
        ! (rho, theta, phi) is left-handed.
        d = -v(1)*d
    end function densities

    subroutine flux_state(map, state)
        ! The map as equilibrium of the flux-coordinate solver, through its wout file.
        type(sf_map_t), intent(in) :: map
        type(vmec_flux_t), intent(out) :: state
        character(32) :: reason
        character(:), allocatable :: path
        integer :: status, unit
        ! The cases run at the same time in one directory
        path = 'wout_map_spectrum_'//trim(case)//'.nc'
        call sf_write_wout(map, path, 801, status)
        if (status /= 0) error stop 'wout: write'
        call vmec_flux_read(path, 1.0_dp, state, status, reason, anisotropic=.true.)
        if (status /= 0) error stop 'wout: read'
        open (newunit=unit, file=path); close (unit, status='delete')
    end subroutine flux_state
end program test_map_spectrum
