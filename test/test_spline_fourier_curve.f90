program test_spline_fourier_curve
    ! Nested equilibrium with sections normal to a closed curve. The curve is the circle of
    ! radius 3 and its normals turn K times about it per turn. A rotating ellipse, which cylindrical
    ! coordinates describe with K harmonics, then has a fixed section. Both solves hold
    ! the same plasma, so that energy, volume and axis agree and the
    ! rotational transforms add up to K because the angles count from different lines.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_equilibrium_chart, only: curve_chart_t
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_curve, &
        sf_map_set_profiles, sf_map_set_boundary, sf_map_centroid_axis, sf_map_initial, &
        sf_map_solve, sf_map_report_t, sf_map_integrals, sf_map_point, sf_map_energy, &
        sf_map_fold_check, SF_OK, SF_R, SF_Z
    use milca_toroidal_profile, only: toroidal_profile_t
    implicit none
    integer, parameter :: turns = 2
    real(dp), parameter :: pi = acos(-1.0_dp), major = 3.0_dp, a = 1.2_dp, b = 0.8_dp, &
        iota(2) = [0.5_dp, 0.2_dp], pressure = 0.01_dp
    type(sf_map_t) :: cylinder, curved, other
    type(curve_chart_t) :: curve
    real(dp) :: axis_c(3, 0:turns + 1), axis_s(3, 0:turns + 1), guide_c(3, 0:turns + 1), &
        guide_s(3, 0:turns + 1)
    real(dp) :: boundary(4, -2:2, 0:1), first(6), second(6), jac, value(2), slope, difference, low
    real(dp), allocatable :: gradient(:, :, :), direction(:, :, :)
    real(dp), parameter :: step = 1.0e-6_dp
    integer :: status, k
    logical :: folded

    boundary = 0
    boundary(1, 0, 0) = major; boundary(1, 0, 1) = (a + b)/2; boundary(4, 0, 1) = (a + b)/2
    boundary(1, 2, 1) = (a - b)/2; boundary(4, 2, 1) = -(a - b)/2
    call solve(cylinder, iota, boundary, first)

    axis_c = 0; axis_s = 0; guide_c = 0; guide_s = 0
    axis_c(1, 1) = major; axis_s(2, 1) = major
    guide_c(1, turns + 1) = 0.5_dp; guide_c(1, turns - 1) = 0.5_dp
    guide_s(2, turns + 1) = 0.5_dp; guide_s(2, turns - 1) = -0.5_dp
    guide_s(3, turns) = 1
    call curve%init(axis_c, axis_s, turns, status, guide_c, guide_s)
    if (status /= 0) error stop 'curve'
    boundary = 0
    boundary(1, 0, 1) = a; boundary(4, 0, 1) = b
    call solve(curved, [turns - iota(1), -iota(2)], boundary, second, curve)
    print '(a, 6es20.12)', 'cylindrical  ', first
    print '(a, 6es20.12)', 'normal planes', second
    ! Pointwise values converge more slowly than integrals. The harmonics of the two charts
    ! are different ones, and the differences here are 2e-12, 4e-8 and 8e-6.
    if (any(abs(second/first - 1) > [1.0e-10_dp, 1.0e-10_dp, 1.0e-10_dp, 1.0e-8_dp, 1.0e-6_dp, &
        3.0e-5_dp])) error stop 'the two solutions differ'

    ! Derivative of the energy at a state off the equilibrium against its difference
    allocate (gradient, direction, mold=curved%y)
    call random_init(.true., .true.)
    call random_number(direction)
    where (curved%fixed) direction = 0
    curved%y = curved%y + 1.0e-3_dp*direction
    call sf_map_energy(curved, value(1), status, gradient)
    other = curved
    do k = 1, 2
        other%y = curved%y + (2*k - 3)*step*direction
        call sf_map_energy(other, value(k), status)
        if (status /= SF_OK) error stop 'energy'
    end do
    slope = sum(gradient*direction)
    difference = (value(2) - value(1))/(2*step)
    print '(a, 2es16.8)', 'derivative of the energy, difference', slope, difference
    if (abs(slope/difference - 1) > 1.0e-5_dp) error stop 'derivative of the energy'

    ! A section that reaches the centre of curvature folds
    call sf_map_fold_check(curved, folded, low)
    if (folded) error stop 'fold in the solution'
    k = findloc(curved%m == 0 .and. curved%n == 0, .true., 1)
    other = curved
    other%y(:, k, SF_R) = other%y(:, k, SF_R) - major
    call sf_map_fold_check(other, folded, low)
    if (.not. folded) error stop 'no fold beyond the centre of curvature'
contains
    subroutine solve(map, transform, boundary, found, curve)
        type(sf_map_t), intent(out) :: map
        real(dp), intent(in) :: transform(2), boundary(4, -2:2, 0:1)
        real(dp), intent(out) :: found(6)
        type(curve_chart_t), intent(in), optional :: curve
        type(toroidal_profile_t) :: profile
        type(sf_map_report_t) :: report
        integer, parameter :: ntor = 6
        real(dp) :: raxis(0:ntor), zaxis(0:ntor), x(3), b(3), current
        integer :: status
        call sf_map_init(map, turns, 7, ntor, 6, 4, 0, 0, 0, status, harmonic=.true.)
        if (status /= SF_OK) error stop 'init'
        if (present(curve)) then
            call sf_map_set_curve(map, curve, status)
            if (status /= SF_OK) error stop 'set curve'
        end if
        profile%iota = transform; profile%pressure = pressure*[1.0_dp, -1.0_dp]
        call sf_map_set_boundary(map, boundary, 2, status)
        if (status /= SF_OK) error stop 'boundary'
        call sf_map_set_profiles(map, profile, 3.0_dp)
        call sf_map_centroid_axis(map, raxis, zaxis)
        call sf_map_initial(map, raxis, zaxis, status)
        if (status /= SF_OK) error stop 'start'
        call sf_map_solve(map, 1.0e-10_dp, 40, report, status)
        print '(a, i0, 2es10.2)', 'iterations and gradient ', report%iterations, report%gradient, &
            report%initial_gradient
        if (status /= SF_OK) error stop 'solve'
        if (report%iterations > 15) error stop 'Newton does not converge quadratically'
        call sf_map_integrals(map, found(1), found(2), found(3), found(4), current, status)
        ! The axis in the plane phi = 0, where q1 is R - major
        call sf_map_point(map, 0.0_dp, 0.0_dp, 0.0_dp, x, b, jac, status)
        found(5) = x(1)
        if (present(curve)) found(5) = x(1) + major
        ! |B| on the edge at the outer end of the same section
        call sf_map_point(map, 1.0_dp, 0.0_dp, 0.0_dp, x, b, jac, status)
        found(6) = norm2(b)
    end subroutine
end program test_spline_fourier_curve
