program test_spline_fourier_relaxed
    !! A relaxed region of the spline-Fourier map
    !! (docs/current-sheet-equilibrium.md#relaxed-region): the derivatives of its energy, and the torus with R0 = N a and N field periods, straight
    !! up to 1/N, against the pinch with a Taylor layer.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_boundary, &
        sf_map_set_profiles, sf_map_initial, sf_map_dof, sf_map_point, sf_map_report_t
    use milca_spline_fourier_sensitivity, only: sf_linear_t, sf_data_t
    use milca_spline_fourier_trust, only: sf_trust_problem_t, sf_trust_init
    use milca_nested_solver, only: nested_fixed_boundary, nested_options_t
    use pinch_with_shell, only: shell_t
    use milca_toroidal_profile, only: toroidal_profile_t
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    integer :: failures = 0
    call derivatives()
    call reconnection(5, -5.0_dp, 0)
    call reconnection(2, -20.0_dp, 1)
    if (failures > 0) error stop 1
contains
    subroutine check(name, value, limit)
        character(*), intent(in) :: name
        real(dp), intent(in) :: value, limit
        print '(a,2(a,es10.3))', merge('ok   ', 'FAIL ', value <= limit), name//' ', value, &
            ' <= ', limit
        if (.not. value <= limit) failures = failures + 1
    end subroutine check

    subroutine derivatives()
        !! Gradient and Hessian of the energy with a relaxed region against central
        !! differences, away from the equilibrium.
        type(sf_map_t) :: map
        type(toroidal_profile_t) :: profile
        type(sf_trust_problem_t) :: problem, higher
        real(dp) :: boundary(4, -1:1, 0:2), up, down
        real(dp), allocatable :: x(:), g(:), gp(:), gm(:), d(:), hd(:)
        integer :: status, k, i, f
        real(dp), parameter :: h = 1.0e-6_dp
        call sf_map_init(map, 2, 2, 1, 6, 3, 0, 0, 0, status, harmonic=.true., &
            interfaces=sqrt([0.4_dp, 0.6_dp]), relaxed=[.false., .true., .false.])
        call check('relaxed region accepted', real(status, dp), 0.0_dp)
        profile%iota = [0.4_dp, 0.3_dp]; profile%pressure = [0.05_dp, -0.04_dp]
        call sf_map_set_profiles(map, profile, pi)
        boundary = 0
        boundary(1, 0, 0) = 3; boundary(1, 0, 1) = 1; boundary(4, 0, 1) = 1
        boundary(1, 1, 1) = 0.1_dp; boundary(4, 1, 1) = -0.1_dp
        call sf_map_set_boundary(map, boundary, 1, status)
        call sf_map_initial(map, [3.0_dp, 0.0_dp], [0.0_dp, 0.0_dp], status)
        call sf_trust_init(problem, map, x=x, status=status)
        call check('problem', real(status, dp), 0.0_dp)
        allocate (d, g, gp, gm, hd, mold=x); d = 0
        do f = 1, 2
            do k = 1, map%nmode
                do i = 1, map%nbasis
                    if (.not. map%fixed(i, k, f)) d(sf_map_dof(map, i, k, f)) = &
                        sin(1.3_dp*i + 2.1_dp*k + 0.7_dp*f)
                end do
            end do
        end do
        x = x + 0.004_dp*d
        d = cshift(d, 2*map%nmode)*merge(1, 0, abs(d) > 0)
        call problem%evaluate(x + h*d, up, status, gp)
        call check('evaluation', real(status, dp), 0.0_dp)
        call problem%evaluate(x - h*d, down, status, gm)
        call problem%evaluate(x, up, status, g)
        call problem%evaluate(x + h*d, up, status)
        call check('gradient', abs((up - down)/(2*h) - dot_product(g, d))/abs(dot_product(g, d)), &
            1.0e-7_dp)
        ! a constant pressure p adds -p V, with the volume 2 pi 3 of the axis times that of the
        ! ellipse with the semi-axes 1.1 and 0.9
        call problem%evaluate(x, up, status)
        profile%pressure(1) = profile%pressure(1) + 1
        call sf_map_set_profiles(map, profile, pi)
        call sf_trust_init(higher, map, x=hd, status=status)
        call higher%evaluate(x, down, status)
        call check('pressure over the volume', abs((up - down)/(6*pi**2*0.99_dp) - 1), 1.0e-12_dp)
        call problem%hessian(x, status)
        call check('Hessian', real(status, dp), 0.0_dp)
        call problem%apply(d, hd)
        gp = (gp - gm)/(2*h)
        where (abs(d) <= 0) hd = gp
        call check('Hessian against differences', norm2(hd - gp)/norm2(gp), 1.0e-6_dp)
    end subroutine derivatives

    subroutine reconnection(m, shear, unstable)
        !! The normal displacement by a boundary displaced by cos(m theta - N phi), resonant in
        !! the middle of the relaxed region, and the number of unstable displacements at fixed
        !! boundary. iota = N/m at s = 1/2.
        integer, intent(in) :: m, unstable
        real(dp), intent(in) :: shear
        integer, parameter :: periods = 100, nt = 32, np = 8
        real(dp), parameter :: s(6) = [0.1_dp, 0.3_dp, 0.43_dp, 0.57_dp, 0.7_dp, 0.9_dp]
        type(shell_t) :: exact
        type(sf_map_t) :: symmetric, base, response
        type(sf_linear_t) :: linear
        type(sf_data_t) :: change
        real(dp) :: xi(6), found(6), flux, x(3), dx(3), b(3), jac, v(10), theta, phi, iota(2)
        integer :: i, j, k, status
        iota = [real(periods, dp)/m - shear/2, shear]
        call exact%solve(real(periods, dp), iota, [0.0_dp, 0.0_dp], [0.45_dp, 0.55_dp])
        call exact%response(m, periods, s, xi, flux)
        ! the waves enter after the solution, which would leave an unstable symmetric state
        call solve(periods, m + 2, 0, iota, symmetric)
        call torus(periods, m + 2, 1, iota, base)
        do k = 1, base%nmode
            do j = 1, symmetric%nmode
                if (base%m(k) == symmetric%m(j) .and. base%n(k) == 0) &
                    base%y(:, k, :) = symmetric%y(:, j, :)
            end do
        end do
        call linear%init(base, status)
        call check('second derivative', real(status, dp), 0.0_dp)
        print '(a,3i6)', 'negative, zero, positive', linear%factor%inertia
        call check('number of tearing modes', &
            real(abs(linear%factor%inertia(1) - unstable), dp), 0.0_dp)
        allocate (change%edge(base%nmode, 2), source=0.0_dp)
        change%iota = 0*base%profile%iota; change%pressure = 0*base%profile%pressure
        ! along the normal (cos theta, sin theta)
        do k = 1, base%nmode
            if (base%n(k) /= 1) cycle
            if (base%m(k) == m - 1) change%edge(k, :) = [0.5_dp, -0.5_dp]
            if (base%m(k) == m + 1) change%edge(k, :) = [0.5_dp, 0.5_dp]
        end do
        call linear%tangent(change, response, status)
        call check('response', real(status, dp), 0.0_dp)
        found = 0
        do i = 1, size(s)
            do j = 1, np
                do k = 1, nt
                    theta = 2*pi*k/nt; phi = 2*pi*j/(np*periods)
                    call sf_map_point(base, sqrt(s(i)), theta, phi, x, b, jac, status, v)
                    call sf_map_point(response, sqrt(s(i)), theta, phi, dx, b, jac, status)
                    found(i) = found(i) + (dx(1)*v(7) - dx(2)*v(3))/norm2([v(3), v(7)]) &
                        *2*cos(m*theta - periods*phi)/(nt*np)
                end do
            end do
        end do
        print '(a,6f10.6)', 'pinch', xi, 'torus', found
        ! of order 1/N, amplified inside where the response is the largest
        call check('displacement', maxval(abs(found - xi))/maxval(abs(xi)), 5.0e-3_dp)
    end subroutine reconnection

    subroutine solve(periods, mpol, ntor, iota, map)
        integer, intent(in) :: periods, mpol, ntor
        real(dp), intent(in) :: iota(2)
        type(sf_map_t), intent(out) :: map
        type(sf_map_report_t) :: report
        type(nested_options_t) :: options
        integer :: status
        call torus(periods, mpol, ntor, iota, map)
        options%tolerance = 1.0e-9_dp
        call nested_fixed_boundary(map, options, report, status)
        print '(a,i0,a,i0,a,es9.2)', 'solve: status ', status, ', Newton steps ', &
            report%iterations, ', gradient ', report%gradient/report%initial_gradient
        call check('solve', real(status, dp), 0.0_dp)
    end subroutine solve

    subroutine torus(periods, mpol, ntor, iota, map)
        integer, intent(in) :: periods, mpol, ntor
        real(dp), intent(in) :: iota(2)
        type(sf_map_t), intent(out) :: map
        type(toroidal_profile_t) :: profile
        real(dp) :: boundary(4, 0:0, 0:1), major
        integer :: status
        call sf_map_init(map, periods, mpol, ntor, 8, 7, 0, 0, 0, status, harmonic=.true., &
            interfaces=sqrt([0.45_dp, 0.55_dp]), halvings=3, relaxed=[.false., .true., .false.])
        profile%iota = iota; profile%pressure = [0.0_dp]
        call sf_map_set_profiles(map, profile, pi)
        boundary = 0; major = periods
        boundary(1, 0, 0) = major; boundary(1, 0, 1) = 1; boundary(4, 0, 1) = 1
        call sf_map_set_boundary(map, boundary, 0, status)
        call sf_map_initial(map, [major], [0.0_dp], status)
    end subroutine torus
end program test_spline_fourier_relaxed
