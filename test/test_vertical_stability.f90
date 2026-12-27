program test_vertical_stability
    !! Growth rate of the vertical instability, family n = 0, of an elongated force-free
    !! tokamak with uniform iota inside a confocal elliptic wall, ideal and resistive,
    !! from the equilibrium in memory. Limit of large major radius R against the straight
    !! ellipse with semiaxes a = 1, b along Z and uniform current, where the shift is
    !! rigid. In elliptic coordinates (mu, theta) the flux function outside has the edge
    !! value cos(theta), and with its slope S = -dpsi/dmu there
    !!   gamma^2 = iota^2 (1 - (a/b) S(gamma))     in units of v_A/R,
    !! S = 1 without a wall and coth(mu_w - mu_0) for an ideal one. A wall of conductance s
    !! has [dpsi/dmu] = gamma s h psi, h = |dx/dtheta| on it (mu0 = 1).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_toroidal_profile, only: toroidal_profile_t
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_profiles, &
        sf_map_set_boundary, sf_map_report_t, SF_OK
    use milca_spline_fourier_start, only: sf_map_start
    use milca_nested_solver, only: nested_options_t, nested_fixed_boundary
    use milca_spline_fourier_flux, only: sf_flux
    use milca_ideal_flux_vmec, only: vmec_flux_t
    use milca_ideal_flux, only: flux_space_t, flux_space_init
    use milca_ideal_families, only: family_mode_t, family_lowest
    use milca_vacuum_family, only: vacuum_matrix
    use milca_resistive_wall, only: wall_growth, feedback_growth
    use milca_coil_circuits, only: coil_circuits_t, feedback_loop_t
    use milca_coils_3d, only: coil_set_t, coil_set_from_polylines
    use fortnum_lapack_geev, only: fortnum_zgeev
    use milca_resistive_families, only: resistive_modes
    use milca_vertical_stability
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), b = 1.6_dp, iota = 0.5_dp
    !> Semiaxis of the wall along Z: stable with an ideal wall, unstable with it
    real(dp), parameter :: walls(2) = [2.4_dp, 3.5_dp]
    !> Conductance in units R/v_A over the length a, 0 without a wall, < 0 ideal
    real(dp), parameter :: conductances(4) = [0.0_dp, -1.0_dp, 10.0_dp, 100.0_dp]
    integer, parameter :: m(13) = [0, 1, -1, 2, -2, 3, -3, 4, -4, 5, -5, 6, -6], n(13) = 0
    integer, parameter :: nt = 40, np = 10
    type(vmec_flux_t) :: eq(2)
    real(dp) :: rate(2), change(3), want, got, error
    integer :: i, j, k
    character(16) :: case
    call get_command_argument(1, case)
    if (case == 'circuits') then
        call against_circuits()
        print '(a)', 'PASS circuits against ideal MHD'
        stop
    end if
    do k = 1, 2
        call equilibrium(20*k, eq(k))
    end do
    if (case /= '') then
        call feedback()
        print '(a)', 'PASS feedback of the vertical position'
        stop
    end if
    do j = 1, size(walls)
        do i = min(j, 2), size(conductances)
            do k = 1, 2
                rate(k) = growth(20*k, eq(k), walls(j), conductances(i))
            end do
            got = (4*rate(2) - rate(1))/3
            want = straight(walls(j), conductances(i))
            error = got - want
            print '(a,f4.1,f7.1,4f11.7,es10.2)', 'wall, conductance, gamma R/v_A at R = 20, 40, '// &
                'limit, straight, difference', walls(j), conductances(i), rate, got, want, error
            ! rigid core of radius 3e-3, map and vacuum grid
            if (abs(error) > 1e-3_dp*max(want, 0.1_dp)) error stop 'growth rate'
        end do
    end do
    ! a plasma of resistivity eta (in units of v_A over the length a) approaches the ideal one
    do k = 1, 2
        got = growth(20, eq(1), walls(k), conductances(3))
        do i = 1, 3
            rate(1) = growth(20, eq(1), walls(k), conductances(3), 10.0_dp**(-3 - i))
            print '(a,es8.1,2f11.7,es10.2)', 'eta, resistive, ideal, difference', 10.0_dp**(-3 - i), &
                rate(1), got, rate(1)/got - 1
            change(i) = abs(rate(1)/got - 1)
        end do
        if (change(3) > 0.01_dp .or. any(change(2:) > change(:2)/3)) error stop 'ideal limit'
    end do
    print '(a)', 'PASS vertical stability'
contains
    !> Rates of milca_vertical_stability on the same equilibrium and walls. The straight plasma moves
    !> rigidly with its flux. At small radius it also deforms and grows faster.
    subroutine against_circuits()
        integer, parameter :: radii(2) = [20, 4]
        !> Bound of the difference without a wall and with one. Rigid core and vacuum grid leave
        !> 2e-3 at R = 20
        real(dp), parameter :: bound(2, 2) = reshape([2e-3_dp, 2e-3_dp, 0.035_dp, 0.015_dp], [2, 2])
        type(vmec_flux_t) :: eq
        real(dp) :: ideal, circuit
        integer :: i, k
        do k = 1, 2
            call equilibrium(radii(k), eq)
            do i = 1, 4
                if (k == 2 .and. i == 2) cycle
                ideal = growth(radii(k), eq, walls(merge(2, 1, i == 2)), conductances(i))
                circuit = by_circuits(radii(k), eq, walls(merge(2, 1, i == 2)), conductances(i))
                print '(a, i4, 2f7.1, 2f11.7, es10.2)', &
                    'R, wall, conductance, ideal MHD, circuits, difference', radii(k), &
                    walls(merge(2, 1, i == 2)), conductances(i), ideal, circuit, circuit/ideal - 1
                if (abs(circuit/ideal - 1) > bound(min(i, 2), k)) error stop 'circuits: growth rate'
            end do
        end do
    end subroutine against_circuits

    real(dp) function by_circuits(major, eq, wall, conductance) result(rate)
        integer, intent(in) :: major
        type(vmec_flux_t), intent(in) :: eq
        real(dp), intent(in) :: wall, conductance
        real(dp), parameter :: mu0 = 4.0e-7_dp*pi
        type(vertical_plasma_t) :: plasma
        type(vertical_wall_t) :: shell
        type(vertical_circuits_t) :: none
        type(vertical_result_t) :: result
        real(dp) :: par(PARAMETERS)
        integer :: status
        allocate (none%r(0), none%z(0), none%radius(0), none%turns(0, 0), none%resistance(0))
        par = 0
        call vertical_plasma_chart(eq, 1.0_dp, 1.0_dp, 64, plasma, par, status)
        if (status /= VERTICAL_OK) error stop 'circuits: plasma'
        ! Mass density 1/mu0: Alfven speed 1 m/s at 1 T
        par(PAR_MASS) = 2*pi**2*major*b/mu0
        shell%present = abs(conductance) > 0
        shell%centre = major; shell%half_height = wall
        shell%half_width = sqrt(wall**2 - b**2 + 1)
        par(PAR_SHEET) = mu0*merge(1/(conductance*major), 1.0e-9_dp, conductance > 0)
        call vertical_stability_run(plasma, shell, none, 0, .true., par, 64, result)
        if (result%status /= VERTICAL_OK) error stop 'circuits: run'
        rate = result%output(OUT_GROWTH)*major
    end function by_circuits

    !> The section repeats with the angle 2 pi/major. n = 0 does not see the period, and the
    !> vacuum grid becomes short.
    subroutine equilibrium(major, eq)
        integer, intent(in) :: major
        type(vmec_flux_t), intent(out) :: eq
        type(sf_map_t) :: map
        type(sf_map_report_t) :: report
        type(toroidal_profile_t) :: profile
        type(nested_options_t) :: options
        real(dp) :: boundary(4, 0:0, 0:1)
        character(256) :: message
        integer :: status
        call sf_map_init(map, major, 6, 0, 6, 5, 0, 0, 0, status, harmonic=.true.)
        if (status /= SF_OK) error stop 'map'
        profile%iota = [iota]; profile%pressure = [0.0_dp]
        call sf_map_set_profiles(map, profile, pi*b)
        boundary(:, 0, 0) = [real(major, dp), 0.0_dp, 0.0_dp, 0.0_dp]
        boundary(:, 0, 1) = [1.0_dp, 0.0_dp, 0.0_dp, b]
        call sf_map_set_boundary(map, boundary, 0, status)
        if (status /= SF_OK) error stop 'boundary'
        call sf_map_start(map, status, message)
        if (status /= SF_OK) error stop 'start'
        call nested_fixed_boundary(map, options, report, status)
        if (status /= SF_OK) error stop 'equilibrium'
        call sf_flux(map, 65, 1.0_dp, eq)
    end subroutine equilibrium

    real(dp) function growth(major, eq, wall, conductance, eta)
        integer, intent(in) :: major
        type(vmec_flux_t), intent(in) :: eq
        real(dp), intent(in) :: wall, conductance
        real(dp), intent(in), optional :: eta
        complex(dp) :: rates(1)
        complex(dp), allocatable :: x(:, :)
        real(dp) :: residual(1)
        type(flux_space_t) :: space
        type(family_mode_t) :: mode
        complex(dp), allocatable :: vacuum(:, :), coupling(:, :)
        real(dp), allocatable :: decay(:), surface(:, :), s
        real(dp) :: skew, change, theta, phi, r
        integer :: i, j, ok, np
        np = max(10, 160/major)
        if (abs(conductance) > 0) then
            allocate (surface(3, nt*np))
            do j = 1, np
                do i = 1, nt
                    theta = 2*pi*(i - 1)/nt; phi = 2*pi*(j - 1)/(major*np)
                    r = major + sqrt(wall**2 - b**2 + 1)*cos(theta)
                    surface(:, i + (j - 1)*nt) = [r*cos(phi), r*sin(phi), wall*sin(theta)]
                end do
            end do
            if (conductance > 0) s = conductance*major
        end if
        call vacuum_matrix(eq, major, m, n, nt, np, 1.0_dp, .false., vacuum, skew, ok, &
            conductance=s, coupling=coupling, decay=decay, surface=surface, flux=present(eta))
        if (ok /= 0) error stop 'vacuum'
        call flux_space_init(space, [3e-3_dp, (j/8.0_dp, j=1, 8)], 3, m, n, major, 32, 1, ok, &
            vacuum=vacuum, wall_coupling=coupling, wall_decay=decay, resistive=present(eta))
        if (ok /= 0) error stop 'space'
        if (present(eta)) then
            allocate (x(space%ndof, 1))
            call resistive_modes(space, eq, 5.0_dp/3, 1.0_dp, eta, cmplx(1.1_dp*got/major, 0, dp), &
                rates, x, residual, ok)
            if (ok /= 0) error stop 'resistive plasma'
            growth = real(rates(1))*major
            return
        end if
        if (allocated(decay)) then
            call wall_growth(space, eq, 5.0_dp/3, 1.0_dp, 1e-8_dp, mode, growth, change)
            if (mode%status /= 0) error stop 'growth'
        else
            call family_lowest(space, eq, 5.0_dp/3, 1.0_dp, 1e-6_dp, mode)
            growth = 0
            if (mode%below == 0) return
            if (mode%below /= 1 .or. mode%status /= 0) error stop 'mode'
            growth = sqrt(-mode%lambda)
        end if
        growth = growth*major
    end function growth

    real(dp) function straight(wall, conductance) result(middle)
        real(dp), intent(in) :: wall, conductance
        real(dp) :: low, high
        integer :: step
        low = 0; high = 1; middle = 0
        if (iota**2*(1 - slope(wall, conductance, 0.0_dp)/b) <= 0) return
        do step = 1, 60
            middle = (low + high)/2
            if (middle**2 < iota**2*(1 - slope(wall, conductance, middle)/b)) then
                low = middle
            else
                high = middle
            end if
        end do
    end function straight

    !> Coils whose voltage is -K times the flux of a loop each, without a wall: closed-loop
    !> rate for real and complex K against filaments beside the straight ellipse. The coils
    !> carry the only currents, four with a loop and four shorted.
    subroutine feedback()
        integer, parameter :: m(21) = [0, 1, -1, 2, -2, 3, -3, 4, -4, 5, -5, 6, -6, 7, -7, 8, &
            -8, 9, -9, 10, -10], n(21) = 0
        real(dp), parameter :: coils(2, 8) = reshape([1.5_dp, 2.2_dp, 1.5_dp, -2.2_dp, &
            -1.5_dp, 2.2_dp, -1.5_dp, -2.2_dp, 0.8_dp, 1.9_dp, 0.8_dp, -1.9_dp, &
            -0.8_dp, 1.9_dp, -0.8_dp, -1.9_dp], [2, 8]), &
            loops(2, 4) = reshape([1.1_dp, 1.6_dp, 1.1_dp, -1.6_dp, -1.1_dp, 1.6_dp, &
            -1.1_dp, -1.6_dp], [2, 4]), wire = 0.1_dp, ohm = 0.02_dp
        complex(dp), parameter :: gain(5) = [(0.0_dp, 0.0_dp), (0.02_dp, 0.0_dp), &
            (0.1_dp, 0.0_dp), (0.3_dp, 0.0_dp), (0.1_dp, 0.1_dp)]
        complex(dp) :: rate(size(gain), 2), limit, want
        type(flux_space_t) :: space
        type(family_mode_t) :: mode
        type(coil_circuits_t) :: circuits
        type(feedback_loop_t) :: loop
        complex(dp), allocatable :: vacuum(:, :), coupling(:, :)
        real(dp), allocatable :: decay(:)
        real(dp) :: skew, change(size(gain)), shorted, last
        integer :: i, k, j, ok, below
        do k = 1, 2
            circuits%coils = rings(coils, 20*k)
            circuits%sensors = rings(loops, 20*k)
            circuits%radius = wire; circuits%resistance = ohm/(20*k)
            call vacuum_matrix(eq(k), 20*k, m, n, nt, np, 1.0_dp, .false., vacuum, skew, ok, &
                coupling=coupling, decay=decay, circuits=circuits, loop=loop)
            if (ok /= 0) error stop 'feedback: vacuum'
            call flux_space_init(space, [3e-3_dp, (j/8.0_dp, j=1, 8)], 3, m, n, 20*k, 32, 1, ok, &
                vacuum=vacuum, wall_coupling=coupling, wall_decay=decay)
            if (ok /= 0) error stop 'feedback: space'
            call feedback_growth(space, eq(k), 5.0_dp/3, 1.0_dp, 1e-8_dp, loop, gain/(20*k), &
                below, rate(:, k), change)
            print '(a,i4,es9.1,10f10.5)', 'feedback: below, change, rates', below, maxval(change), &
                20*k*rate(:, k)
            if (below /= 0 .or. any(change > 1e-6_dp)) error stop 'feedback: rate'
            call wall_growth(space, eq(k), 5.0_dp/3, 1.0_dp, 1e-8_dp, mode, shorted, last)
            if (mode%status /= 0) error stop 'feedback: shorted'
            print '(a,es10.2)', 'feedback: K = 0 against shorted coils', &
                abs(rate(1, k)/shorted - 1)
            if (abs(rate(1, k)/shorted - 1) > 1e-6_dp) error stop 'feedback: K = 0'
            rate(:, k) = rate(:, k)*20*k
        end do
        do i = 1, size(gain)
            if (aimag(rate(i, 1))*aimag(rate(i, 2)) < 0) rate(i, 1) = conjg(rate(i, 1))
            limit = (4*rate(i, 2) - rate(i, 1))/3
            want = loop_rate(coils, loops, wire, ohm, gain(i))
            if (.not. abs(aimag(gain(i))) > 0) limit = cmplx(real(limit), abs(aimag(limit)), dp)
            print '(a,8f10.5,es10.2)', 'feedback: K, rate at R = 20, 40 to infinity, straight', &
                gain(i), rate(i, 1), limit, want, abs(limit - want)
            ! The remaining 5e-5 fall by half at twice the radii.
            if (abs(limit - want) > 1e-4_dp) error stop 'feedback: straight ellipse'
        end do
    end subroutine feedback

    !> Rings around the axis of symmetry at (x, Z) from the centre of the section
    function rings(at, major) result(set)
        real(dp), intent(in) :: at(:, :)
        integer, intent(in) :: major
        type(coil_set_t) :: set
        real(dp) :: points(3, 24*major, size(at, 2)), phi
        integer :: i, j, ok
        do j = 1, size(at, 2)
            do i = 1, 24*major
                phi = 2*pi*i/(24*major)
                points(:, i, j) = [(major + at(1, j))*cos(phi), (major + at(1, j))*sin(phi), &
                    at(2, j)]
            end do
        end do
        call coil_set_from_polylines(set, [(24*major, j=1, size(at, 2))], &
            reshape(points, [3, 24*major*size(at, 2)]), status=ok)
        if (ok /= 0) error stop 'rings'
    end function rings

    !> Rate of the coils beside the straight ellipse, units R/v_A: the rightmost root of
    !> rate L(rate) I + ohm I = -K S(rate) I with the inductances L of the coils and S of loops
    !> and coils next to the plasma
    complex(dp) function loop_rate(coils, loops, wire, ohm, k) result(rate)
        real(dp), intent(in) :: coils(:, :), loops(:, :), wire, ohm
        complex(dp), intent(in) :: k
        integer, parameter :: steps = 200
        complex(dp) :: l(size(coils, 2), size(coils, 2)), a(size(coils, 2), size(coils, 2)), &
            w(size(coils, 2)), none(1, 1), work(4*size(coils, 2)), old
        real(dp) :: rwork(2*size(coils, 2))
        integer :: i, j, c, step, info
        c = size(coils, 2); rate = 0
        do step = 1, steps
            do j = 1, c
                do i = 1, c
                    l(i, j) = flux_of(coils(:, i), coils(:, j), wire*exp(-0.25_dp), rate)
                    a(i, j) = 0
                    if (i <= size(loops, 2)) &
                        a(i, j) = -k*flux_of(loops(:, i), coils(:, j), 0.0_dp, rate)
                end do
                a(j, j) = a(j, j) - ohm
            end do
            do j = 1, c
                do i = 1, c
                    if (i == j) cycle
                    a(i, :) = a(i, :) - l(i, j)/l(j, j)*a(j, :)
                    l(i, j + 1:) = l(i, j + 1:) - l(i, j)/l(j, j)*l(j, j + 1:)
                end do
            end do
            do j = 1, c
                a(j, :) = a(j, :)/l(j, j)
            end do
            call fortnum_zgeev('N', 'N', c, a, c, w, none, 1, none, 1, work, size(work), rwork, info)
            if (info /= 0) error stop 'loop_rate'
            old = rate
            ! of a conjugate pair the root with the positive imaginary part
            if (step == 1) rate = w(maxloc(real(w) + 1e-3_dp*aimag(w), 1))
            if (step > 1) rate = w(minloc(abs(w - old), 1))
            if (abs(rate - old) < 1e-12_dp) return
        end do
        error stop 'loop_rate: no convergence'
    end function loop_rate

    !> Flux per length through a filament at p for a unit current at q, points (x, Z), beside
    !> the ellipse with uniform current (mu0 = 1). Elliptic coordinates with the foci on the
    !> Z axis. An edge harmonic k of the flux function has the slope k T_k inside,
    !> T_k = tanh(k mu_0) for cos(k theta) and its inverse for sin(k theta), and the
    !> displaced edge current adds g = b + 1/b. The inertia of the rigid shift k = 1 along Z
    !> lowers g.
    complex(dp) function flux_of(p, q, near, rate) result(flux)
        real(dp), intent(in) :: p(2), q(2), near
        complex(dp), intent(in) :: rate
        complex(dp) :: at_p, at_q, g
        real(dp) :: focus, edge, slope_in, outer
        integer :: k
        focus = sqrt(b**2 - 1); edge = atanh(1/b)
        at_p = acosh(cmplx(p(2), p(1), dp)/focus); at_q = acosh(cmplx(q(2), q(1), dp)/focus)
        flux = -log(max(norm2(p - q), near))/(2*pi)
        do k = 1, 60
            outer = exp(-k*(real(at_p) + real(at_q) - 2*edge))/(pi*k)
            g = b + 1/b
            if (k == 1) g = g - b*rate**2/iota**2
            slope_in = k*tanh(k*edge)
            flux = flux + outer*exp(-k*edge)*cosh(k*edge)*g/(slope_in + k - g) &
                *cos(k*aimag(at_p))*cos(k*aimag(at_q))
            slope_in = k/tanh(k*edge); g = b + 1/b
            flux = flux + outer*exp(-k*edge)*sinh(k*edge)*g/(slope_in + k - g) &
                *sin(k*aimag(at_p))*sin(k*aimag(at_q))
        end do
    end function flux_of

    !> S for the amplitudes w_k of cos(k theta), k = 1, 3, ..., on the wall
    real(dp) function slope(wall, conductance, rate)
        real(dp), intent(in) :: wall, conductance, rate
        integer, parameter :: modes = 10, points = 256
        real(dp) :: a(modes, modes), w(modes), distance, h, theta, focus
        integer :: i, j, k
        slope = 1
        if (.not. abs(conductance) > 0) return
        focus = b**2 - 1
        distance = atanh(sqrt(wall**2 - focus)/wall) - atanh(1/b)
        slope = 1/tanh(distance)
        if (conductance < 0) return
        a = 0
        do i = 1, modes
            k = 2*i - 1
            a(i, i) = k/tanh(k*distance) + k
        end do
        do j = 1, points
            theta = 2*pi*j/points
            h = sqrt(wall**2 - focus*cos(theta)**2)
            do i = 1, modes
                a(:, i) = a(:, i) + 2*rate*conductance*h/points*cos((2*i - 1)*theta) &
                    *[(cos((2*k - 1)*theta), k=1, modes)]
            end do
        end do
        w = 0; w(1) = 1/sinh(distance)
        do i = modes, 2, -1
            do k = 1, i - 1
                w(k) = w(k) - a(k, i)/a(i, i)*w(i)
                a(k, :i) = a(k, :i) - a(k, i)/a(i, i)*a(i, :i)
            end do
        end do
        slope = slope - w(1)/a(1, 1)/sinh(distance)
    end function slope
end program test_vertical_stability
