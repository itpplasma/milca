program test_spline_fourier_shielding
    !! Resonant (2, 1) perturbation of the boundary of a pinch whose iota jumps over 1/2 per
    !! field period (docs/current-sheet-equilibrium.md, case A3): the displacement of the torus
    !! with R0 = N a and N field periods against the linear equations of the pinch.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_boundary, &
        sf_map_set_profiles, sf_map_initial, sf_map_report_t, sf_map_point, &
        sf_map_enclosed_current, sf_map_eliminate_lambda, SF_LAMBDA
    use milca_spline_fourier_sensitivity, only: sf_linear_t, sf_data_t
    use milca_nested_solver, only: nested_fixed_boundary, nested_options_t
    use milca_toroidal_profile, only: toroidal_profile_t
    use pinch_with_jump, only: pinch_t
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), star = 0.5_dp
    real(dp), parameter :: s(7) = [0.1_dp, 0.3_dp, 0.45_dp, 0.501_dp, 0.55_dp, 0.7_dp, 0.9_dp]
    integer :: failures = 0
    real(dp) :: exact(7), sheet, xi(7), error(3)
    type(pinch_t) :: pinch
    integer :: i
    pinch = pinch_t(100.0_dp, star, 100*[0.605_dp, -0.2_dp], [0.0_dp, 0.0_dp], [-1.0_dp, 0.0_dp])
    call pinch%solve()
    call pinch%response(2, 100, s, exact, sheet)
    ! the same equations by an eighth-order method (SciPy DOP853, tolerance 1e-12)
    call check('reference against DOP853', maxval(abs(exact - [0.08504451_dp, 0.17522687_dp, &
        0.30461935_dp, 0.54794861_dp, 0.74764455_dp, 0.86315195_dp, 0.95726209_dp])), 1.0e-7_dp)
    call check('its sheet against DOP853', abs(sheet - 0.535881459_dp), 1.0e-7_dp)
    print '(a,7f10.6)', 'pinch               ', exact
    ! m iota - n continued across the sheet vanishes 0.018 a behind it, a fifth of an element
    do i = 1, 3
        call displacement(8, 2*(i - 1), xi)
        error(i) = maxval(abs(xi - exact))
        print '(a,i0,a,7f10.6,es10.2)', 'torus, halvings ', 2*(i - 1), '  ', xi, error(i)
    end do
    call check('displacement of the torus', error(3), 2.0e-3_dp)
    call check('gain by the elements at the sheet', error(3)/error(1), 0.1_dp)
    ! the current of the solution prescribed instead of iota: the wave changes neither in first
    ! order, so the displacement is the same
    call displacement(8, 4, xi, prescribe=.true.)
    print '(a,7f10.6)', 'prescribed current  ', xi
    call check('displacement at prescribed current', maxval(abs(xi - exact)), 1.1_dp*error(3))
    ! a jump seven times smaller: the resonant harmonic is so soft that at a relative gradient
    ! of 1e-9 its amplitude in the unperturbed torus still spoiled the response, by up to 0.09
    pinch = pinch_t(100.0_dp, star, 100*[0.6007_dp, -0.2_dp], [0.0_dp, 0.0_dp], [-0.14_dp, 0.0_dp])
    call pinch%solve()
    call pinch%response(2, 100, s, exact, sheet)
    call displacement(6, 5, xi)
    print '(a,2(/7f10.6))', 'jump 0.0014: pinch, torus', exact, xi
    call check('displacement at the smaller jump', maxval(abs(xi - exact)), 3.0e-3_dp)
    if (failures > 0) error stop 1
contains
    subroutine check(name, value, limit)
        character(*), intent(in) :: name
        real(dp), intent(in) :: value, limit
        print '(a,2(a,es10.3))', merge('ok   ', 'FAIL ', value <= limit), name//' ', value, ' <= ', limit
        if (.not. value <= limit) failures = failures + 1
    end subroutine check

    subroutine displacement(elements, halvings, xi, prescribe)
        !! Normal displacement of the linear response, (2, 1) amplitude relative to the boundary's.
        integer, intent(in) :: elements, halvings
        real(dp), intent(out) :: xi(:)
        logical, intent(in), optional :: prescribe
        type(sf_map_t) :: base, response
        type(sf_linear_t) :: linear
        type(sf_data_t) :: change
        real(dp) :: x(3), dx(3), b(3), jac, v(10), theta, phi
        integer :: i, j, k, status
        integer, parameter :: nt = 16, np = 8
        call solve(elements, halvings, base)
        if (present(prescribe)) call prescribe_current(base)
        call linear%init(base, status)
        call check('Hessian factor', real(status, dp), 0.0_dp)
        allocate (change%edge(base%nmode, 2), source=0.0_dp)
        if (present(prescribe)) allocate (change%current(base%nrad), source=0.0_dp)
        change%iota = 0*base%profile%iota; change%pressure = 0*base%profile%pressure
        ! cos(2 theta - N phi) along the normal (cos theta, sin theta)
        do k = 1, base%nmode
            if (base%n(k) /= 1) cycle
            if (base%m(k) == 1) change%edge(k, :) = [0.5_dp, -0.5_dp]
            if (base%m(k) == 3) change%edge(k, :) = [0.5_dp, 0.5_dp]
        end do
        call linear%tangent(change, response, status)
        call check('response', real(status, dp), 0.0_dp)
        xi = 0
        do i = 1, size(s)
            do j = 1, np
                do k = 1, nt
                    theta = 2*pi*k/nt; phi = 2*pi*j/(np*base%nfp)
                    call sf_map_point(base, sqrt(s(i)), theta, phi, x, b, jac, status, v)
                    call sf_map_point(response, sqrt(s(i)), theta, phi, dx, b, jac, status)
                    xi(i) = xi(i) + (dx(1)*v(7) - dx(2)*v(3))/norm2([v(3), v(7)]) &
                        *2*cos(2*theta - base%nfp*phi)/(nt*np)
                end do
            end do
        end do
    end subroutine displacement

    subroutine prescribe_current(map)
        !! From a wrong chip and lambda the current alone has to give iota back, with its jump.
        type(sf_map_t), intent(inout) :: map
        real(dp), parameter :: at(4) = [0.2_dp, 0.499_dp, 0.501_dp, 0.8_dp]
        real(dp) :: iota(4), again(4), pressure, integral, slope
        integer :: i, status
        do i = 1, 4
            call map%profile%evaluate(at(i), iota(i), pressure, integral)
        end do
        allocate (map%current_target(map%nrad))
        do i = 1, map%nrad
            call sf_map_enclosed_current(map, map%rho(i), map%current_target(i), slope, status)
        end do
        map%chip = 0.7_dp*map%chip; map%y(:, :, SF_LAMBDA) = 0
        call sf_map_eliminate_lambda(map, status)
        call check('elimination at prescribed current', real(status, dp), 0.0_dp)
        do i = 1, 4
            call map%profile%evaluate(at(i), again(i), pressure, integral)
        end do
        print '(a,2(/4f14.8))', 'iota prescribed, recovered', iota, again
        call check('iota of the current', maxval(abs(again/iota - 1)), 1.0e-6_dp)
    end subroutine prescribe_current

    subroutine solve(elements, halvings, map)
        !! The unperturbed torus.
        integer, intent(in) :: elements, halvings
        type(sf_map_t), intent(out) :: map
        type(toroidal_profile_t) :: profile
        type(sf_map_report_t) :: report
        type(nested_options_t) :: options
        real(dp) :: boundary(4, -1:1, 0:3)
        integer :: status
        call sf_map_init(map, 100, 4, 1, elements, 7, 0, 0, 0, status, harmonic=.true., &
            interfaces=[sqrt(star)], halvings=halvings)
        profile%iota = pinch%iota; profile%pressure = pinch%pressure
        call profile%set_steps([star], pinch%jump(1:1), pinch%jump(2:2))
        call sf_map_set_profiles(map, profile, pi)
        boundary = 0
        boundary(1, 0, 0) = pinch%major; boundary(1, 0, 1) = 1; boundary(4, 0, 1) = 1
        call sf_map_set_boundary(map, boundary, 1, status)
        call sf_map_initial(map, [pinch%major, 0.0_dp], [0.0_dp, 0.0_dp], status)
        options%tolerance = 1.0e-9_dp
        call nested_fixed_boundary(map, options, report, status)
        print '(a,i0,a,i0,a,es9.2)', 'solve: status ', status, ', Newton steps ', report%iterations, &
            ', gradient ', report%gradient/report%initial_gradient
        call check('solve', real(status, dp), 0.0_dp)
    end subroutine solve
end program test_spline_fourier_shielding
