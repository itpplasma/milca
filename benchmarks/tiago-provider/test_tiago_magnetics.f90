program test_tiago_magnetics
    ! Signals of two flux loops, a probe and a Rogowski coil from a nested equilibrium with two
    ! field periods and finite pressure: the plasma current from the Rogowski coil, and the
    ! derivatives of all signals in edge, profiles and flux against re-solved equilibria.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_profiles, &
        sf_map_set_boundary, sf_map_centroid_axis, sf_map_initial, sf_map_solve, &
        sf_map_report_t, sf_map_enclosed_current
    use milca_spline_fourier_sensitivity, only: sf_data_t, sf_linear_t
    use milca_toroidal_profile, only: toroidal_profile_t
    use milca_tiago_magnetics, only: magnetic_sensors_t, nested_magnetics_t
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4e-7_dp*pi, h = 5e-4_dp, &
        weight(4) = [0.7_dp, -1.3_dp, 0.4_dp, 0.9_dp]
    integer, parameter :: points = 200, ntheta = 48, nphi = 96
    character(8), parameter :: groups(4) = [character(8) :: 'edge', 'iota', 'pressure', 'flux']
    type(sf_map_t) :: base, tangent
    type(sf_linear_t) :: linear
    type(sf_data_t) :: change, slope
    type(magnetic_sensors_t) :: sensors
    type(nested_magnetics_t) :: magnetics
    real(dp) :: exact(4), got(4), current, unused, product
    integer :: k, ok
    call place()
    call solve(base, 0.0_dp)
    call magnetics%init(base, sensors, ntheta, nphi)
    call sf_map_enclosed_current(base, 1.0_dp, current, unused, ok)
    if (ok /= 0) error stop 'current'
    print '(a,4es18.10)', 'signals', magnetics%signal
    print '(a,2es18.10)', 'mu0 I from the Rogowski coil and from the state', &
        magnetics%signal(4), mu0*current
    ! The rest is current that a finite resolution lets through the edge: 6e-4, 1e-4, 4e-5
    ! and 1e-5 with (3, 1), (5, 2), (8, 4) and (10, 6) harmonics.
    if (abs(magnetics%signal(4)/(mu0*current) - 1) > 3e-4_dp) error stop 'Rogowski coil'
    call linear%init(base, ok)
    if (ok /= 0) error stop 'factor'
    call magnetics%pullback(linear, weight, slope, ok)
    if (ok /= 0) error stop 'pullback'
    do k = 1, size(groups)
        change = direction(k)
        call linear%tangent(change, tangent, ok)
        if (ok /= 0) error stop 'tangent'
        got = magnetics%tangent(base, tangent)
        exact = (8*(signals(h) - signals(-h)) - (signals(2*h) - signals(-2*h)))/(12*h)
        product = sum(slope%edge*change%edge) + dot_product(slope%iota, change%iota) &
            + dot_product(slope%pressure, change%pressure) + slope%phiedge*change%phiedge
        print '(a,4es15.7,2es10.2)', groups(k), got, maxval(abs(got - exact))/maxval(abs(exact)), &
            abs(product/dot_product(weight, got) - 1)
        if (maxval(abs(got - exact)) > 1e-7_dp*maxval(abs(exact))) error stop 'difference'
        if (abs(product/dot_product(weight, got) - 1) > 1e-9_dp) error stop 'transpose'
    end do
    print '(a)', 'PASS magnetic signals of a nested equilibrium'
contains
    subroutine place()
        ! A ring around the axis of symmetry, a saddle loop outboard, a probe along a skew
        ! direction, and the circulation of B on a circle around the plasma.
        real(dp) :: t(points), x(3, points), next(3, points), ring(3, points)
        integer :: i
        t = [(2*pi*(i - 0.5_dp)/points, i=1, points)]
        ring(1, :) = 3.2_dp*cos(t); ring(2, :) = 3.2_dp*sin(t); ring(3, :) = 2.0_dp
        x(1, :) = 5 + 0.2_dp*cos(t); x(2, :) = 0.6_dp*cos(t); x(3, :) = 0.6_dp*sin(t)
        next(1, :) = -0.2_dp*sin(t); next(2, :) = -0.6_dp*sin(t); next(3, :) = 0.6_dp*cos(t)
        sensors%signals = 4
        sensors%loop_points = reshape([ring, x], [3, 2*points])
        sensors%loop_steps = 2*pi/points*reshape([[(-ring(2, i), ring(1, i), 0.0_dp, i=1, &
            points)], next], [3, 2*points])
        sensors%loop_owner = [(1, i=1, points), (2, i=1, points)]
        x(1, :) = 3 + 1.8_dp*cos(t); x(2, :) = 0; x(3, :) = 1.8_dp*sin(t)
        next(1, :) = -1.8_dp*sin(t); next(2, :) = 0; next(3, :) = 1.8_dp*cos(t)
        sensors%probe_points = reshape([0.0_dp, 4.7_dp, 0.8_dp, x], [3, points + 1])
        sensors%probe_axes = reshape([0.6_dp, 0.0_dp, 0.8_dp, 2*pi/points*next], [3, points + 1])
        sensors%probe_owner = [3, (4, i=1, points)]
    end subroutine place

    function signals(step) result(s)
        real(dp), intent(in) :: step
        real(dp) :: s(4)
        type(sf_map_t) :: map
        type(nested_magnetics_t) :: moved
        call solve(map, step)
        call moved%init(map, sensors, ntheta, nphi)
        s = moved%signal
    end function signals

    function direction(group) result(d)
        integer, intent(in) :: group
        type(sf_data_t) :: d
        integer :: i
        allocate (d%edge(base%nmode, 2), d%iota(2), d%pressure(3), source=0.0_dp)
        select case (group)
        case (1)
            do i = 1, base%nmode
                if (base%m(i) > 2) cycle
                d%edge(i, 1) = 0.1_dp - 0.02_dp*i
                if (i > 1) d%edge(i, 2) = 0.05_dp + 0.01_dp*i
            end do
        case (2)
            d%iota = [0.3_dp, -0.4_dp]
        case (3)
            d%pressure = [0.01_dp, 0.02_dp, -0.03_dp]
        case default
            d%phiedge = 0.5_dp
        end select
    end function direction

    subroutine solve(map, step)
        type(sf_map_t), intent(out) :: map
        real(dp), intent(in) :: step
        type(toroidal_profile_t) :: profile
        type(sf_map_report_t) :: report
        real(dp) :: boundary(4, -1:1, 0:1), raxis(0:1), zaxis(0:1)
        integer :: status
        call sf_map_init(map, 2, 5, 2, 5, 3, 31, 27, 0, status, harmonic=.true.)
        if (status /= 0) error stop 'init'
        profile%iota = [0.54_dp, 0.1_dp]; profile%pressure = [0.04_dp, -0.08_dp, 0.04_dp]
        boundary = 0
        boundary(1, 0, 0) = 3; boundary(1, 0, 1) = 1; boundary(4, 0, 1) = 1
        boundary(1, 1, 1) = 0.1_dp; boundary(4, 1, 1) = -0.1_dp
        call sf_map_set_boundary(map, boundary, 1, status)
        if (status /= 0) error stop 'boundary'
        if (abs(step) > 0) then
            profile%iota = profile%iota + step*change%iota
            profile%pressure = profile%pressure + step*change%pressure
            map%y(map%nbasis, :, 1:2) = map%y(map%nbasis, :, 1:2) + step*change%edge
            call sf_map_set_profiles(map, profile, 3.0_dp + step*change%phiedge)
        else
            call sf_map_set_profiles(map, profile, 3.0_dp)
        end if
        call sf_map_centroid_axis(map, raxis, zaxis)
        call sf_map_initial(map, raxis, zaxis, status)
        if (status /= 0) error stop 'start'
        call sf_map_solve(map, 1e-13_dp, 100, report, status)
        if (status /= 0) error stop 'equilibrium'
    end subroutine solve
end program test_tiago_magnetics
