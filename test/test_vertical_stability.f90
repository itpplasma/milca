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
    use milca_resistive_wall, only: wall_growth
    use milca_resistive_families, only: resistive_modes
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
    do k = 1, 2
        call equilibrium(20*k, eq(k))
    end do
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
        integer :: i, j, ok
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
