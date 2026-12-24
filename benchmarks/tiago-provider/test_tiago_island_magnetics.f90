program test_tiago_island_magnetics
    ! Magnetic sensors outside a state with islands. The field on a torus around the islands is
    ! the only input of TIAGO. The torus encloses a helical coil and, with a heat source, the
    ! currents of the island plasma. Without the plasma the signals are those of the coil from
    ! Biot-Savart. The flux through a loop is that of the probe signals on its disk. The derivatives in source, resonant field and conduction agree with re-solved
    ! states.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use island_a_fixture, only: island_a_setup, shell_source
    use nn_vacuum_fixture, only: field, coils, current, r0, ftor
    use milca_coils_3d, only: coil_set_b_cart
    use milca_nonnested_coupled, only: nc_problem_t
    use milca_island_provider, only: island_provider_t, island_provider_init, &
        island_provider_solve, island_provider_sample, island_provider_jvp, &
        island_provider_vjp, island_provider_free, IP_OK, IP_NTHETA
    use milca_spline_fourier_edge, only: sf_edge_t
    use milca_tiago_magnetics, only: magnetic_sensors_t, nested_magnetics_t
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), radius = 1.1_dp, h = 1e-3_dp, &
        weight(5) = [0.7_dp, -1.3_dp, 0.4_dp, 0.5_dp, -0.2_dp]
    integer, parameter :: points = 200, ntheta = 64, nphi = 256
    type(island_provider_t) :: state
    type(magnetic_sensors_t) :: sensors
    type(nested_magnetics_t) :: magnetics
    type(sf_edge_t) :: edge
    real(dp) :: theta(IP_NTHETA), step(IP_NTHETA), exact(5), change(5), b(3), slope(IP_NTHETA)
    real(dp), allocatable :: values(:, :), pull(:, :), potential(:, :), pull_potential(:, :)
    integer :: i, j, k, ok
    call place()
    call torus()
    call solve([0.0_dp, 1.0_dp, 0.0_dp, 100.0_dp])
    call measure(magnetics)
    exact = 0
    do i = 1, size(sensors%probe_points, 2)
        call coil_set_b_cart(coils, [current], sensors%probe_points(:, i), b)
        j = sensors%probe_owner(i)
        if (j == 5) exact(4) = exact(4) + dot_product(b, sensors%probe_axes(:, i))
        exact(j) = exact(j) + dot_product(b, sensors%probe_axes(:, i))
    end do
    print '(a,5es14.6)', 'vacuum, signals    ', magnetics%signal, 'vacuum, Biot-Savart', exact
    if (maxval(abs(magnetics%signal - exact)/abs(exact)) > 5e-3_dp) error stop 'coil'
    if (abs(magnetics%signal(4)/magnetics%signal(5) - 1) > 1e-6_dp) error stop 'loop'
    theta = [1.0_dp, 0.5_dp, 0.0_dp, 100.0_dp]
    call solve(theta)
    call measure(magnetics)
    print '(a,5es14.6)', 'pressure, signals  ', magnetics%signal
    allocate (pull(4, ntheta*nphi), pull_potential(3, ntheta*nphi), source=0.0_dp)
    do j = 1, 5
        pull(1:3, :) = pull(1:3, :) + weight(j)*magnetics%weights(j)%b
        pull_potential = pull_potential + weight(j)*magnetics%potential(:, :, j)
    end do
    call island_provider_vjp(state, edge%x, pull, slope, ok, pull_potential)
    if (ok /= IP_OK) error stop 'vjp'
    do k = 1, IP_NTHETA
        if (k == 3) cycle ! the loop voltage drives no current around the annulus
        step = 0; step(k) = max(1.0_dp, theta(k))
        call island_provider_jvp(state, edge%x, step, values, ok, dpotential=potential)
        if (ok /= IP_OK) error stop 'jvp'
        change = [(sum(magnetics%weights(j)%b*values(1:3, :)) &
            + sum(magnetics%potential(:, :, j)*potential), j=1, 5)]
        if (abs(dot_product(weight, change)/(slope(k)*step(k)) - 1) > 1e-8_dp) &
            error stop 'transpose'
        exact = (signals(theta + h*step) - signals(theta - h*step))/(2*h)
        call solve(theta)
        print '(a,i0,10es13.5)', 'derivative ', k, change, exact
        if (maxval(abs(change - exact)) > 1e-5_dp*maxval(abs(exact))) error stop 'difference'
    end do
    call island_provider_free(state)
    print '(a)', 'PASS magnetic signals of a state with islands'
contains
    subroutine place()
        ! Probes along two skew directions, the circulation of B on a circle around the torus, a
        ! loop next to it and B on the disk of the loop (Gauss points in the squared radius)
        real(dp), parameter :: centre(3) = [r0 + 1.7_dp, 0.0_dp, 0.3_dp], size_loop = 0.3_dp, &
            u(3) = [0.0_dp, 1.0_dp, 0.0_dp], v(3) = [0.6_dp, 0.0_dp, 0.8_dp], &
            node(4) = 0.5_dp + 0.5_dp*[-0.861136311594053_dp, -0.339981043584856_dp, &
            0.339981043584856_dp, 0.861136311594053_dp], &
            share(4) = 0.5_dp*[0.347854845137454_dp, 0.652145154862546_dp, &
            0.652145154862546_dp, 0.347854845137454_dp], normal(3) = [0.8_dp, 0.0_dp, -0.6_dp]
        integer, parameter :: rays = 24
        real(dp) :: t(points), x(3, points), next(3, points), disk(3, 4*rays), axis(3, 4*rays), a
        integer :: i, l
        t = [(2*pi*(i - 0.5_dp)/points, i=1, points)]
        x(1, :) = r0 + 1.8_dp*cos(t); x(2, :) = 0; x(3, :) = 1.8_dp*sin(t)
        next(1, :) = -1.8_dp*sin(t); next(2, :) = 0; next(3, :) = 1.8_dp*cos(t)
        do i = 1, rays
            a = 2*pi*i/rays
            do l = 1, 4
                disk(:, 4*i - 4 + l) = centre + size_loop*sqrt(node(l))*(cos(a)*u + sin(a)*v)
                axis(:, 4*i - 4 + l) = pi*size_loop**2*share(l)/rays*normal
            end do
        end do
        sensors%signals = 5
        allocate (sensors%loop_points(3, points), sensors%loop_steps(3, points))
        do i = 1, points
            sensors%loop_points(:, i) = centre + size_loop*(cos(t(i))*u + sin(t(i))*v)
            sensors%loop_steps(:, i) = 2*pi/points*size_loop*(-sin(t(i))*u + cos(t(i))*v)
        end do
        sensors%loop_owner = [(4, i=1, points)]
        sensors%probe_points = reshape([0.0_dp, r0 + 1.6_dp, 0.8_dp, r0 - 1.7_dp, 0.3_dp, &
            0.2_dp, x, disk], [3, points + 2 + 4*rays])
        sensors%probe_axes = reshape([0.0_dp, 0.6_dp, 0.8_dp, 0.8_dp, 0.0_dp, 0.6_dp, &
            2*pi/points*next, axis], [3, points + 2 + 4*rays])
        sensors%probe_owner = [1, 2, (3, i=1, points), (5, i=1, 4*rays)]
    end subroutine place

    subroutine torus()
        real(dp) :: a, p, big
        integer :: i, j, k
        allocate (edge%x(3, ntheta*nphi), values(4, ntheta*nphi), potential(3, ntheta*nphi))
        edge%x_theta = edge%x; edge%x_phi = edge%x; edge%b = edge%x
        do j = 1, nphi
            do i = 1, ntheta
                k = i + (j - 1)*ntheta
                a = 2*pi*(i - 1)/ntheta; p = 2*pi*(j - 1)/nphi
                big = r0 + radius*cos(a)
                edge%x(:, k) = [big*cos(p), big*sin(p), radius*sin(a)]
                edge%x_theta(:, k) = radius*[-sin(a)*cos(p), -sin(a)*sin(p), cos(a)]
                edge%x_phi(:, k) = big*[-sin(p), cos(p), 0.0_dp]
            end do
        end do
    end subroutine torus

    subroutine solve(parameters)
        real(dp), intent(in) :: parameters(IP_NTHETA)
        type(nc_problem_t) :: problem
        real(dp), allocatable :: base(:), perturbation(:)
        call island_a_setup(4, 2, 1, base, perturbation, problem)
        call island_provider_init(state, field, problem, base, perturbation, shell_source, &
            parameters, 0.9_dp, 1.0e5_dp, 'synthetic-helical-coil-magnetics', ok)
        if (ok /= IP_OK) error stop 'init'
        call island_provider_solve(state, state%theta, ok, tol=1.0e-13_dp)
        if (ok /= IP_OK) error stop 'solve'
    end subroutine solve

    subroutine measure(m)
        type(nested_magnetics_t), intent(out) :: m
        type(sf_edge_t) :: at
        integer :: k
        call island_provider_sample(state, edge%x, values, ok, potential)
        if (ok /= IP_OK) error stop 'sample'
        at = edge
        ! The potential is that of the field without F/R e_phi, whose currents are outside
        do k = 1, ntheta*nphi
            associate (x => edge%x(:, k))
                at%b(:, k) = values(1:3, k) - ftor*[-x(2), x(1), 0.0_dp]/(x(1)**2 + x(2)**2)
            end associate
        end do
        call m%from_edge(at, sensors, ntheta, nphi, potential)
    end subroutine measure

    function signals(parameters) result(s)
        real(dp), intent(in) :: parameters(IP_NTHETA)
        real(dp) :: s(5)
        type(nested_magnetics_t) :: m
        call solve(parameters)
        call measure(m)
        s = m%signal
    end function signals
end program test_tiago_island_magnetics
