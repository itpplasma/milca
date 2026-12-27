program test_spline_fourier_sensitivity
    ! Derivatives of a solved nested equilibrium with two field periods and of its
    ! growth rate, ballooning limit and field on the edge in the edge, the iota and pressure
    ! coefficients and the edge flux (docs/spline-fourier-map.md, "Derivatives in
    ! the data"). For each group of data: the response of the state against
    ! differences of re-solved equilibria, one gradient against that response, and
    ! both against differences of the re-solved equilibrium and mode. asymmetric: the
    ! origin of phi moved off the symmetry plane, solved without stellarator symmetry.
    ! The eigenvalue and, on the moved field line, the ballooning limit stay the same.
    ! anisotropic: with a further species of T_perp = 2 T_par, whose pressure changes with the other one,
    ! and the rate of a resistive mode with ion drift in place of the ballooning limit. In all cases the VMEC file of the
    ! state gives the same eigenvalue.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_profiles, &
        sf_map_set_boundary, sf_map_centroid_axis, sf_map_initial, sf_map_solve, &
        sf_map_report_t
    use milca_spline_fourier_sensitivity, only: sf_data_t, sf_linear_t
    use milca_spline_fourier_flux, only: sf_flux, sf_flux_pullback
    use milca_spline_fourier_edge, only: sf_edge_t, sf_edge, sf_edge_tangent, sf_edge_pullback
    use milca_toroidal_profile, only: toroidal_profile_t
    use milca_hot_pressure, only: hot_pressure_t
    use milca_resistive_families, only: resistive_modes
    use milca_resistive_gradient, only: resistive_growth_gradient
    use milca_ideal_flux, only: flux_space_t, flux_space_init, flux_point_t
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read, &
        vmec_flux_complete_lambda
    use milca_spline_fourier_wout, only: sf_write_wout
    use milca_ideal_families, only: family_mode_t, family_lowest
    use milca_ideal_flux_gradient, only: flux_gradient_t, flux_eigenvalue_gradient, &
        flux_eigenvalue_jvp
    use milca_local_ballooning, only: ballooning_t, local_ballooning, ballooning_gradient
    implicit none
    character(8), parameter :: groups(5) = [character(8) :: 'edge', 'iota', 'pressure', &
        'flux', 'all']
    integer, parameter :: ns = 41, m(6) = [1, 0, 2, 1, 2, 3], n(6) = [-1, -1, -1, 1, 1, 1]
    real(dp), parameter :: b0 = 0.9_dp, gam = 5.0_dp/3, half = 12
    type(sf_map_t) :: base, tangent, up, down, up2, down2
    type(sf_linear_t) :: linear
    type(sf_data_t) :: change, slope(3)
    type(vmec_flux_t) :: eq, deq
    type(flux_space_t) :: space
    type(family_mode_t) :: mode
    type(ballooning_t) :: line
    type(flux_gradient_t) :: points(2)
    real(dp), allocatable :: exact(:, :, :)
    ! An observable of the shape and field at some points of the edge
    real(dp), parameter :: theta(4) = [0.3_dp, 1.9_dp, 3.4_dp, 5.2_dp], &
        phi(4) = [0.1_dp, 0.8_dp, 1.7_dp, 2.9_dp]
    type(sf_edge_t) :: weights, dedge
    character(16) :: argument
    logical :: asymmetric, anisotropic
    ! Step of the differences. With the further species their error of fourth order is 1e-6 at 1e-3.
    real(dp) :: h = 1e-3_dp, worst = 0
    ! Resistive mode with the further species, the shift of its search next to the rate
    real(dp), parameter :: eta = 1e-3_dp, nu = 2e-3_dp, drift = 0.08_dp
    type(flux_space_t) :: layer
    complex(dp) :: rate
    complex(dp), parameter :: near = (-0.072_dp, 0.731_dp)
    complex(dp), allocatable :: field(:)
    real(dp) :: along, product, fine, error, rounding, origin = 0, reference(2)
    integer :: k, j, ok
    argument = ''
    if (command_argument_count() > 0) call get_command_argument(1, argument)
    asymmetric = argument == 'asymmetric'; anisotropic = argument == 'anisotropic'
    if (anisotropic) h = 5e-4_dp
    call flux_space_init(space, [(j/8.0_dp, j=0, 8)], 3, m, n, 2, 28, 18, ok)
    if (ok /= 0) error stop 'space'
    if (asymmetric) then
        call solve(base, 0.0_dp)
        reference = [value(base, 1), value(base, 2)]
        origin = 0.3_dp
    end if
    call solve(base, 0.0_dp)
    call linear%init(base, ok)
    if (ok /= 0) error stop 'factor'
    call sf_flux(base, ns, b0, eq, anisotropic=.true.)
    call family_lowest(space, eq, gam, 1.0_dp, 1e-6_dp, mode)
    if (mode%status /= 0) error stop 'mode'
    call through_file(eq)
    call flux_eigenvalue_gradient(space, eq, gam, 1.0_dp, mode%lambda, mode%x, points(1), ok)
    if (ok /= 0) error stop 'eigenvalue gradient'
    if (anisotropic) then
        call flux_space_init(layer, [(j/8.0_dp, j=0, 8)], 3, m, n, 2, 28, 18, ok, resistive=.true., viscous=.true.)
        if (ok /= 0) error stop 'resistive space'
        call resistive_mode(eq, rate, field)
        call resistive_growth_gradient(layer, eq, gam, 1.0_dp, eta, rate, field, points(2), ok, viscosity=nu, drift=drift)
        if (ok /= 0) error stop 'resistive gradient'
        print '(a,2es20.12,es10.2)', 'resistive mode, defect', rate, points(2)%defect
    else
        call local_ballooning(eq, 0.6_dp, 0.7_dp + 0.88_dp*origin, 0.4_dp - origin, half, 120, &
            1.0_dp, line, ok)
        if (ok /= 0) error stop 'field line'
        call ballooning_gradient(eq, 0.6_dp, line, half, 120, 1.0_dp, points(2), ok)
        if (ok /= 0) error stop 'ballooning gradient'
    end if
    do j = 1, 2
        call sf_flux_pullback(linear, ns, b0, points(j), slope(j), ok)
        if (ok /= 0) error stop 'pullback'
    end do
    weights%x = spread_out(0.3_dp); weights%x_theta = spread_out(0.7_dp)
    weights%x_phi = spread_out(1.1_dp); weights%b = spread_out(1.6_dp)
    call sf_edge_pullback(linear, theta, phi, weights, slope(3), ok)
    if (ok /= 0) error stop 'edge pullback'
    call edge_checks()
    print '(a,2es20.12)', 'eigenvalue, second rate', mode%lambda, value(base, 2)
    if (asymmetric) then
        print '(a,2es10.2)', 'change by the origin of phi', [mode%lambda, line%gamma2]/reference - 1
        if (any(abs([mode%lambda, line%gamma2]/reference - 1) > 1e-10_dp)) error stop 'origin of phi'
    end if
    do k = 1, size(groups)
        change = direction(k)
        call linear%tangent(change, tangent, ok)
        if (ok /= 0) error stop 'tangent'
        call solve(up, h); call solve(down, -h); call solve(up2, 2*h); call solve(down2, -2*h)
        ! Difference of fourth order in the step
        exact = (8*(up%y - down%y) - (up2%y - down2%y))/(12*h)
        error = maxval(abs(tangent%y - exact))/maxval(abs(exact))
        print '(2a,es10.2)', groups(k), ' response of the state', error
        if (error > 1e-8_dp) error stop 'state response'
        call sf_flux(tangent, ns, b0, deq, anisotropic=.true.)
        deq%density_s = 0
        call sf_edge_tangent(base, tangent, theta, phi, dedge)
        do j = 1, 3
            if (j < 3) then
                along = flux_eigenvalue_jvp(points(j), deq)
            else
                along = observable(dedge)
            end if
            product = sum(slope(j)%edge*change%edge) + dot_product(slope(j)%iota, change%iota) &
                + dot_product(slope(j)%pressure, change%pressure) + slope(j)%phiedge*change%phiedge
            if (anisotropic) product = product + dot_product(slope(j)%hot, change%hot)
            fine = (8*(value(up, j) - value(down, j)) - (value(up2, j) - value(down2, j)))/(12*h)
            print '(a,3es20.12)', groups(k), product, along, fine
            if (abs(product - along) > 1e-9_dp*abs(along)) error stop 'transpose'
            rounding = 0
            ! The resistive rate has a frequency 10 times its real part, whose rounding stays in the differences.
            ! Largest residual of the solves times the sum 18/12 of the weights of the difference.
            if (anisotropic .and. j == 2) rounding = 1.5_dp*worst*abs(rate)/h
            if (abs(product - fine) > 1e-7_dp*abs(fine) + rounding) error stop 'difference'
        end do
    end do
    print '(a)', 'PASS derivatives of a nested equilibrium and its stability'
contains
    function direction(group) result(d)
        integer, intent(in) :: group
        type(sf_data_t) :: d
        integer :: i, l
        allocate (d%edge(base%nmode, 2), d%iota(2), d%pressure(3), source=0.0_dp)
        if (any(group == [1, 5])) then
            do i = 1, base%nmode
                ! R of (0, 0) and (1, 0) with odd = 1 fixes the origin of theta
                if (base%m(i) > 2 .or. (base%n(i) == 0 .and. base%odd(i) == 1)) cycle
                l = i
                if (base%odd(i) == 1) l = i - base%nmode/2
                d%edge(i, 1) = 0.1_dp - 0.02_dp*l
                if (i > 1) d%edge(i, 2) = 0.05_dp + 0.01_dp*l
            end do
        end if
        if (any(group == [2, 5])) d%iota = [0.3_dp, -0.4_dp]
        if (any(group == [3, 5])) d%pressure = [0.01_dp, 0.02_dp, -0.03_dp]
        if (any(group == [4, 5])) d%phiedge = 0.5_dp
        if (anisotropic .and. any(group == [3, 5])) d%hot = [0.01_dp, 0.02_dp]
        if (anisotropic .and. .not. allocated(d%hot)) d%hot = [0.0_dp, 0.0_dp]
    end function direction

    function spread_out(start) result(w)
        real(dp), intent(in) :: start
        real(dp) :: w(3, size(theta))
        integer :: i
        w = reshape([(sin(start + 2.3_dp*i), i=1, size(w))], shape(w))
    end function spread_out

    real(dp) function observable(edge)
        type(sf_edge_t), intent(in) :: edge
        observable = sum(weights%x*edge%x) + sum(weights%x_theta*edge%x_theta) &
            + sum(weights%x_phi*edge%x_phi) + sum(weights%b*edge%b)
    end function observable

    subroutine edge_checks()
        ! The tangents are derivatives of the position, the field is that of the flux
        ! coordinates and tangent to the edge.
        type(sf_edge_t) :: edge, near(2)
        type(flux_point_t) :: pt
        real(dp) :: field(3), jac, error(4)
        real(dp), parameter :: d = 1e-5_dp
        integer :: i
        call sf_edge(base, theta, phi, edge)
        call sf_edge(base, theta + d, phi, near(1)); call sf_edge(base, theta - d, phi, near(2))
        error(1) = maxval(abs((near(1)%x - near(2)%x)/(2*d) - edge%x_theta))
        call sf_edge(base, theta, phi + d, near(1)); call sf_edge(base, theta, phi - d, near(2))
        error(2) = maxval(abs((near(1)%x - near(2)%x)/(2*d) - edge%x_phi))
        error(3:) = 0
        do i = 1, size(theta)
            call eq%evaluate(1.0_dp, theta(i), phi(i), pt)
            associate (a => pt%xu)
                jac = dot_product(a(:, 1), cross(a(:, 2), a(:, 3)))
                field = b0*pt%psi1/jac*((pt%iota - pt%lam(2))*a(:, 2) + (1 + pt%lam(1))*a(:, 3))
            end associate
            error(3) = max(error(3), maxval(abs(field - edge%b(:, i))))
            field = cross(edge%x_theta(:, i), edge%x_phi(:, i))
            error(4) = max(error(4), abs(dot_product(field, edge%b(:, i)))/norm2(field))
        end do
        print '(a,4es10.2)', 'edge: tangents, field against flux coordinates, normal field', error
        ! The surfaces of eq are interpolated in the radius.
        if (any(error([1, 2]) > 1e-8_dp) .or. error(3) > 1e-5_dp .or. error(4) > 1e-13_dp) &
            error stop 'edge'
    end subroutine edge_checks

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function cross

    subroutine through_file(eq)
        ! The same equilibrium from its VMEC file, in units of its own field on the axis. The file
        ! holds lambda with the modes that J^s = 0 needs.
        type(vmec_flux_t), intent(in) :: eq
        type(vmec_flux_t) :: file, full
        type(family_mode_t) :: direct, again
        character(200) :: path, reason
        real(dp) :: change, drift(2), force(2)
        integer :: ok
        full = eq
        call vmec_flux_complete_lambda(full, drift, force)
        call family_lowest(space, full, gam, 1.0_dp, 1e-6_dp, direct)
        if (direct%status /= 0) error stop 'mode with the complete lambda'
        path = 'wout_spline_fourier_sensitivity_'//trim(argument)//'.nc'
        call sf_write_wout(base, trim(path), ns, ok)
        if (ok /= 0) error stop 'write the file'
        call vmec_flux_read(path, 1.0_dp, file, ok, reason, anisotropic=.true.)
        if (ok /= 0) error stop 'read the file'
        call family_lowest(space, file, gam, 1.0_dp, 1e-6_dp, again)
        if (again%status /= 0) error stop 'mode of the file'
        change = again%lambda*(file%b0/b0)**2/direct%lambda - 1
        print '(a,es10.2)', 'change by the VMEC file', change
        if (abs(change) > 1e-10_dp) error stop 'VMEC file'
    end subroutine through_file

    subroutine solve(map, step)
        type(sf_map_t), intent(out) :: map
        real(dp), intent(in) :: step
        type(toroidal_profile_t) :: profile
        type(sf_map_report_t) :: report
        type(hot_pressure_t), allocatable :: hot
        real(dp) :: boundary(4, -1:1, 0:1), raxis(0:1), zaxis(0:1)
        integer :: status
        call sf_map_init(map, 2, 3, 1, 5, 3, 31, 19, 0, status, harmonic=.true., asymmetric=origin > 0)
        if (status /= 0) error stop 'init'
        profile%iota = [0.7_dp, 0.5_dp]; profile%pressure = [0.04_dp, -0.08_dp, 0.04_dp]
        if (anisotropic) then
            ! T_perp = 2 T_par, B above the critical field everywhere
            allocate (hot)
            hot%profile = [0.03_dp, -0.03_dp]; hot%anisotropy = 2; hot%critical_field = 0.5_dp
        end if
        boundary = 0
        boundary(1, 0, 0) = 3; boundary(1, 0, 1) = 1; boundary(4, 0, 1) = 1
        boundary(1, 1, 1) = 0.1_dp*cos(2*origin); boundary(4, 1, 1) = -boundary(1, 1, 1)
        boundary(2:3, 1, 1) = 0.1_dp*sin(2*origin)
        call sf_map_set_boundary(map, boundary, 1, status)
        if (status /= 0) error stop 'boundary'
        if (abs(step) > 0) then
            profile%iota = profile%iota + step*change%iota
            profile%pressure = profile%pressure + step*change%pressure
            if (anisotropic) hot%profile = hot%profile + step*change%hot
            map%y(map%nbasis, :, 1:2) = map%y(map%nbasis, :, 1:2) + step*change%edge
            call sf_map_set_profiles(map, profile, 3.0_dp + step*change%phiedge, hot)
        else
            call sf_map_set_profiles(map, profile, 3.0_dp, hot)
        end if
        call sf_map_centroid_axis(map, raxis, zaxis)
        call sf_map_initial(map, raxis, zaxis, status)
        if (status /= 0) error stop 'start'
        call sf_map_solve(map, 1e-13_dp, 100, report, status)
        if (status /= 0) then
            print *, 'solve', status, report%iterations, report%gradient, report%initial_gradient
            error stop 'equilibrium'
        end if
    end subroutine solve

    subroutine resistive_mode(state, growth, x)
        type(vmec_flux_t), intent(in) :: state
        complex(dp), intent(out) :: growth
        complex(dp), allocatable, intent(out) :: x(:)
        complex(dp) :: rates(1), modes(layer%ndof, 1)
        real(dp) :: residual(1)
        integer :: status, search
        ! The search ends at an error of the square of the distance to its shift.
        growth = near
        do search = 1, 3
            call resistive_modes(layer, state, gam, 1.0_dp, eta, growth, rates, modes, residual, status, nu, drift)
            if (status /= 0) error stop 'resistive mode'
            growth = rates(1)*(1 + 1e-5_dp)
        end do
        growth = rates(1); x = modes(:, 1); worst = max(worst, residual(1))
    end subroutine resistive_mode

    real(dp) function value(map, which)
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: which
        type(vmec_flux_t) :: moved
        type(family_mode_t) :: other
        type(ballooning_t) :: bent
        type(sf_edge_t) :: edge
        complex(dp) :: shifted
        complex(dp), allocatable :: again(:)
        integer :: status
        if (which == 3) then
            call sf_edge(map, theta, phi, edge)
            value = observable(edge)
            return
        end if
        call sf_flux(map, ns, b0, moved, anisotropic=.true.)
        if (which == 1) then
            call family_lowest(space, moved, gam, 1.0_dp, 1e-6_dp, other)
            if (other%status /= 0) error stop 're-solved mode'
            value = other%lambda
        else if (anisotropic) then
            call resistive_mode(moved, shifted, again)
            value = real(shifted, dp)
        else
            call local_ballooning(moved, 0.6_dp, 0.7_dp + 0.88_dp*origin, &
                0.4_dp - origin, half, 120, 1.0_dp, bent, status)
            if (status /= 0) error stop 're-solved line'
            value = bent%gamma2
        end if
    end function value
end program test_spline_fourier_sensitivity
