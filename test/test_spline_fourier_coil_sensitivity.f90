module frozen_vacuum
    ! The vacuum of a free boundary with the auxiliary surface and the grid of its
    ! discretisation held, so that all solves are one discrete problem.
    use milca_spline_fourier_map, only: sf_map_t
    use milca_spline_fourier_free_boundary, only: sf_vacuum_t
    implicit none
    type, extends(sf_vacuum_t) :: frozen_vacuum_t
        logical :: hold = .false.
    contains
        procedure :: rebase => held_rebase
        procedure :: rebase_due => never_due
    end type frozen_vacuum_t
contains
    subroutine held_rebase(self, map)
        class(frozen_vacuum_t), intent(inout) :: self
        type(sf_map_t), intent(in) :: map
        if (.not. self%hold) call self%sf_vacuum_t%rebase(map)
    end subroutine held_rebase

    logical function never_due(self, map) result(due)
        class(frozen_vacuum_t), intent(inout) :: self
        type(sf_map_t), intent(in) :: map
        due = .false.
        if (.not. self%hold) due = self%sf_vacuum_t%rebase_due(map)
    end function never_due
end module frozen_vacuum

program test_spline_fourier_coil_sensitivity
    ! Derivatives of a nested equilibrium with prescribed plasma current and of its
    ! growth rate, ballooning limit and field on the edge (docs/spline-fourier-map.md, "Derivatives in
    ! the data"), in fixed boundary and in free boundary between coils: a wire for
    ! the toroidal field, two loops for the vertical field and one window coil per
    ! field period, which makes the plasma three-dimensional. Each group of data
    ! is compared with differences of re-solved equilibria and modes.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_profiles, &
        sf_map_set_boundary, sf_map_centroid_axis, sf_map_initial, sf_map_point, SF_OK
    use milca_spline_fourier_trust, only: sf_trust_solve
    use milca_spline_fourier_free_boundary, only: sf_vacuum_t, sf_vacuum_init, sf_direct_field_t, &
        sf_external_load, sf_external_pullback
    use frozen_vacuum, only: frozen_vacuum_t
    use milca_spline_fourier_sensitivity, only: sf_data_t, sf_linear_t
    use milca_nested_solver, only: nested_unfold
    use milca_spline_fourier_flux, only: sf_flux, sf_flux_pullback
    use milca_spline_fourier_edge, only: sf_edge_t, sf_edge, sf_edge_tangent, sf_edge_pullback
    use milca_toroidal_profile, only: toroidal_profile_t
    use milca_ideal_flux, only: flux_space_t, flux_space_init
    use milca_ideal_flux_vmec, only: vmec_flux_t
    use milca_ideal_families, only: family_mode_t, family_lowest
    use milca_ideal_flux_gradient, only: flux_gradient_t, flux_eigenvalue_gradient, &
        flux_eigenvalue_jvp
    use milca_local_ballooning, only: ballooning_t, local_ballooning, ballooning_gradient
    use milca_coils_3d, only: coil_set_from_polylines, coil_set_b_pullback
    use milca_coil_growth, only: coil_slope_t, coil_growth_t, coil_growth, coil_symmetry
    use milca_state_stability, only: state_mode_t, state_margin_t, state_stability, state_margin, MARGIN_CURRENT
    use milca_flux_symmetry, only: flux_symmetry_error
    use milca_flux_sfl, only: sfl_flux_t, sfl_flux_init, SFL_BOOZER
    use milca_stability_driver, only: given, family_study, found_growth, r0, mass_density
    use fortopt_trust_region, only: trust_region_options_t, trust_region_result_t
    implicit none
    character(8), parameter :: groups(6) = [character(8) :: 'edge', 'current', 'pressure', &
        'flux', 'all', 'shape']
    ! The re-solved states stall at a gradient near 2e-12 and repeat to a few 1e-14
    ! (steps of 0.25 to 4e-3: the error falls as 1/h, then grows as h**4). Differences
    ! over h carry that over h whatever the size of the response, and 1e-7 of the slopes.
    real(dp), parameter :: state_tol = 1e-9_dp, state_noise = 1e-13_dp, &
        slope_tol = 1e-6_dp, transpose_tol = 1e-9_dp
    integer, parameter :: ns = 41, m(6) = [1, 0, 2, 1, 2, 3], n(6) = [-1, -1, -1, 1, 1, 1], &
        nloop = 24
    real(dp) :: circulation_slope(3)
    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4e-7_dp*pi, gam = 5.0_dp/3, half = 12
    ! Currents: vertical-field loops (two), window coils (two), and their change.
    real(dp), parameter :: amps(4) = [7.0e5_dp, 7.0e5_dp, 2.0e5_dp, 2.0e5_dp], &
        damps(4) = [1.0e5_dp, 1.0e5_dp, 0.5e5_dp, 0.5e5_dp]
    type(sf_map_t) :: base, tangent, up, down, up2, down2
    type(frozen_vacuum_t) :: vac, other
    type(sf_linear_t) :: linear
    type(sf_data_t) :: change, slope(3)
    type(vmec_flux_t) :: eq, deq
    type(flux_space_t) :: space
    type(family_mode_t) :: mode
    type(ballooning_t) :: line
    type(flux_gradient_t) :: points(2)
    real(dp), allocatable :: exact(:, :, :)
    real(dp), allocatable :: x(:, :), weight(:, :), gradient_weight(:, :, :)
    type(sf_direct_field_t) :: field
    real(dp) :: rounding, along, product, fine, error, h, coil, shift, &
        coil_slope(4, 3), shape_slope(3, 2*nloop + 8, 3)
    ! An observable of the shape and field at some points of the edge
    real(dp), parameter :: theta(4) = [0.3_dp, 1.9_dp, 3.4_dp, 5.2_dp], &
        phi(4) = [0.1_dp, 0.8_dp, 1.7_dp, 2.9_dp]
    type(sf_edge_t) :: weights, dedge
    integer :: k, j, ok, io
    real(dp) :: stronger = 1 ! plasma current relative to that of the derivatives
    logical :: free, kink ! kink: uniform current, for an external mode (2, -1)
    type(coil_growth_t) :: growth
    type(state_mode_t) :: studied
    type(coil_slope_t) :: symmetry
    type(sfl_flux_t) :: boozer
    real(dp) :: deviation, same
    ! The deviation from quasi-helical symmetry on two surfaces
    real(dp), parameter :: surfaces(2) = [0.3_dp, 0.9_dp]
    character(:), allocatable :: reason
    character(8) :: arg
    call get_command_argument(1, arg)
    kink = arg == 'kink' .or. arg == 'margin'
    free = arg == 'free' .or. kink
    h = 1e-3_dp; coil = 0; shift = 0
    call solve(base, vac, 0.0_dp)
    if (free) then
        vac%hold = .true.
        call solve(up, vac, 0.0_dp)
        base%y = up%y; base%chip = up%chip; base%profile = up%profile
    end if
    if (free) then
        call linear%init(base, ok, vac)
    else
        call linear%init(base, ok)
    end if
    if (ok /= 0) error stop 'factor'
    if (kink) call growth_input()
    if (arg == 'margin') then
        call margins()
        print '(a)', 'PASS margin between coils'
        stop
    end if
    call sf_flux(base, ns, 1.0_dp, eq)
    call flux_space_init(space, [(j/8.0_dp, j=0, 8)], 3, m, n, 2, 16, 10, ok)
    if (ok /= 0) error stop 'space'
    call family_lowest(space, eq, gam, 1.0_dp, 1e-6_dp, mode)
    if (mode%status /= 0) error stop 'mode'
    call flux_eigenvalue_gradient(space, eq, gam, 1.0_dp, mode%lambda, mode%x, points(1), ok)
    if (ok /= 0) error stop 'eigenvalue gradient'
    call local_ballooning(eq, 0.6_dp, 0.7_dp, 0.4_dp, half, 120, 1.0_dp, line, ok)
    if (ok /= 0) error stop 'field line'
    call ballooning_gradient(eq, 0.6_dp, line, half, 120, 1.0_dp, points(2), ok)
    if (ok /= 0) error stop 'ballooning gradient'
    weights%x = spread_out(0.3_dp); weights%x_theta = spread_out(0.7_dp)
    weights%x_phi = spread_out(1.1_dp); weights%b = spread_out(1.6_dp)
    do j = 1, 3
        if (j < 3) then
            call sf_flux_pullback(linear, ns, 1.0_dp, points(j), slope(j), ok)
        else
            call sf_edge_pullback(linear, theta, phi, weights, slope(3), ok)
        end if
        if (ok /= 0) error stop 'pullback'
        if (.not. free) cycle
        call sf_external_pullback(vac%sf_vacuum_t, base, slope(j)%edge, x, weight, &
            gradient_weight, circulation_slope(j), ok)
        if (ok /= 0) error stop 'pullback to the exterior field'
        field = coils(amps, 0.0_dp)
        call coil_set_b_pullback(field%coils, amps, x, weight, gradient_weight, &
            coil_slope(:, j), shape_slope(:, :, j))
        ! The two window coils are images of each other
        error = abs(coil_slope(3, j) - coil_slope(4, j))/abs(coil_slope(3, j))
        do k = 1, 4
            error = max(error, maxval(abs(shape_slope(:, 2*nloop + 4 + k, j) &
                - turned(shape_slope(:, 2*nloop + k, j))))/maxval(abs(shape_slope(:, :, j))))
        end do
        if (.not. error < 1e-10_dp) error stop 'derivatives of equivalent coils'
    end do
    print '(a,2es20.12)', 'eigenvalue, ballooning gamma^2', mode%lambda, line%gamma2
    if (kink) then
        ! The growth rate of a mode with a free edge as nested_equilibrium returns it
        field = coils(amps, 0.0_dp)
        call coil_growth(linear, base, vac%sf_vacuum_t, field, 'coil_growth_test.nml', growth, reason)
        if (len(reason) > 0) then
            print '(a)', reason
            error stop 'coil_growth'
        end if
        if (.not. growth%rate > 0) error stop 'coil_growth needs an unstable mode'
        ! The same mode with its derivatives in the profiles and the current of the vacuum field
        call state_stability(base, 'coil_growth_test.nml', studied, reason, vac%sf_vacuum_t)
        if (len(reason) > 0) error stop 'state_stability'
        if (.not. abs(studied%rate - growth%rate) < 1e-10_dp*growth%rate) error stop 'rate of state_stability'
        call coil_symmetry(linear, base, vac%sf_vacuum_t, field, surfaces, 1, deviation, symmetry, ok)
        if (ok /= 0) error stop 'coil_symmetry'
        same = asymmetry(base, .true.)
        print '(a,2es20.12)', 'deviation from quasi-symmetry, in Boozer angles', deviation, same
        ! 2.5e-5 for every resolution of the Boozer angles: the averages of B_theta and B_zeta depend on
        ! the angles by the current through the surface, which only the exact equilibrium has not.
        if (.not. abs(deviation - same) < 1e-4_dp*deviation) error stop 'deviation in Boozer angles'
    end if
    do k = 1, size(groups)
        ! The free boundary takes the coil currents, one mixed direction and the coil shape.
        if (free .and. k > 1 .and. k < 5) cycle
        if (.not. free .and. k == 6) cycle
        call direction(k)
        ! Moving the coils by h changes the state 150 times less than their currents do, so
        ! rounding reaches 5e-7 of the slopes in the re-solved states.
        rounding = merge(10, 1, k == 6)
        call linear%tangent(change, tangent, ok)
        if (ok /= 0) error stop 'tangent'
        call solve(up, other, h); call solve(down, other, -h)
        call solve(up2, other, 2*h); call solve(down2, other, -2*h)
        exact = (8*(up%y - down%y) - (up2%y - down2%y))/(12*h)
        error = maxval(abs(tangent%y - exact))/maxval(abs(exact))
        print '(2a,es10.2)', groups(k), ' response of the state', error
        if (.not. error < state_tol + state_noise/(h*maxval(abs(exact)))) &
            error stop 'response of the state'
        call sf_flux(tangent, ns, 1.0_dp, deq)
        deq%density_s = 0
        call sf_edge_tangent(base, tangent, theta, phi, dedge)
        do j = 1, 3
            if (j < 3) then
                along = flux_eigenvalue_jvp(points(j), deq)
            else
                along = observable(dedge)
            end if
            product = sum(slope(j)%edge*change%edge) &
                + dot_product(slope(j)%current, change%current) &
                + dot_product(slope(j)%pressure, change%pressure) + slope(j)%phiedge*change%phiedge
            if (free) then
                ! The same product from the derivatives in the currents and points of the coils
                product = product - sum(slope(j)%edge*change%edge) &
                    + coil*dot_product(coil_slope(:, j), damps) &
                    + shift*sum(shape_slope(:, :, j)*motion())
                if (k == 5) product = product + circulation_slope(j)*mu0*2e5_dp
            end if
            fine = (8*(value(up, j) - value(down, j)) - (value(up2, j) - value(down2, j)))/(12*h)
            print '(a,3es20.12)', groups(k), product, along, fine
            if (.not. abs(product - along) < transpose_tol*abs(along)) &
                error stop 'transpose'
            if (.not. abs(product - fine) < rounding*slope_tol*abs(fine)) error stop 'slope'
        end do
        if (.not. kink) cycle
        product = coil*dot_product(growth%current/amps, damps) + shift*sum(growth%points*motion())
        if (k == 5) product = product + studied%slope%edge_current*2e5_dp &
            + dot_product(studied%slope%current_profile, change%current) &
            + dot_product(studied%slope%pressure_profile, change%pressure) &
            + studied%slope%flux/base%phiedge*change%phiedge
        fine = (8*(rate(up) - rate(down)) - (rate(up2) - rate(down2)))/(12*h)
        print '(2a,2es20.12)', groups(k), ' growth rate', product, fine
        ! The derivative is that of the exact vacuum energy: 3.1e-4, 1.0e-4 and 3.8e-5 on
        ! 24 x 12, 32 x 16 and 48 x 24 points.
        if (.not. abs(product - fine) < 1e-4_dp*abs(fine)) error stop 'slope of the rate'
        if (k == 5) cycle
        product = coil*dot_product(symmetry%current/amps, damps) + shift*sum(symmetry%points*motion())
        fine = (8*(asymmetry(up) - asymmetry(down)) - (asymmetry(up2) - asymmetry(down2)))/(12*h)
        print '(2a,2es20.12)', groups(k), ' deviation from quasi-symmetry', product, fine
        if (.not. abs(product - fine) < rounding*slope_tol*abs(fine)) error stop 'slope of the deviation'
    end do
    if (free) call follow()
    print '(a)', 'PASS derivatives with prescribed current, '//trim(arg)
contains
    subroutine margins()
        !! The plasma current at which the kink vanishes between fixed coils: states next to it are stable on
        !! one side and unstable on the other, and its derivative in the pressure is that of margins
        !! from states with other pressure. Less pressure than the base state keeps the transform at the
        !! edge away from 2/3, where another harmonic takes over.
        type(state_margin_t) :: margin(3)
        type(state_mode_t) :: near
        integer :: status
        type(sf_vacuum_t), allocatable :: outside
        type(sf_map_t) :: map
        real(dp), parameter :: pressure(3) = [0.935_dp, 0.95_dp, 0.965_dp], accuracy = 1e-4_dp
        real(dp) :: rates(2), slope
        integer :: i
        change = sf_data_t()
        allocate (change%edge(base%nmode, 2), change%current(base%nrad), source=0.0_dp)
        allocate (change%pressure, source=base%profile%pressure)
        coil = 0; shift = 0
        do i = 1, 3
            call solve(map, other, pressure(i) - 1)
            outside = other%sf_vacuum_t
            ! The grid of the other cases moves the growth rate threefold
            outside%nystrom_grid = [40, 24]
            call near_state(map, status, outside)
            if (status /= 0) error stop 'state on the finer grid'
            call state_margin(map, 'coil_growth_test.nml', MARGIN_CURRENT, near_state, margin(i), reason, &
                accuracy=accuracy, vac=outside)
            if (len(reason) > 0) print '(a)', reason
            if (len(reason) > 0 .or. margin(i)%open) error stop 'margin of a free boundary'
        end do
        do i = 1, 2
            stronger = margin(2)%factor*(1 + (2*i - 3)*0.01_dp)
            call solve(map, other, pressure(2) - 1)
            outside = other%sf_vacuum_t
            outside%nystrom_grid = [40, 24]
            call near_state(map, status, outside)
            if (status /= 0) error stop 'state on the finer grid'
            call state_stability(map, 'coil_growth_test.nml', near, reason, slopes=.false.)
            if (len(reason) > 0) error stop 'state next to the margin'
            rates(i) = near%rate
        end do
        stronger = 1
        slope = log(margin(3)%factor/margin(1)%factor)/log(pressure(3)/pressure(1))
        print '(a,f9.6,a,es9.2,a,2es11.3)', 'current at the margin times', margin(2)%factor, ' +-', margin(2)%change, &
            ', rates 1 % below and above', rates
        print '(a,2es14.5)', 'derivative in the pressure, of margins at other pressure', margin(2)%slope%pressure, slope
        if (.not. (rates(1) <= 0 .and. rates(2) > 0)) error stop 'no margin between the states'
        ! Two limits, each known to accuracy
        if (.not. abs(margin(2)%slope%pressure - slope) < sqrt(2.0_dp)*accuracy/log(pressure(3)/pressure(1))) &
            error stop 'derivative of the margin'
    end subroutine margins

    subroutine growth_input()
        open (newunit=io, file='coil_growth_test.nml', status='replace')
        write (io, '(a)') "&stability mass_density = 1e-7, free = T, chart = 'vmec', rows = -1,1,4, "// &
            "conjugates = F, cells = 8, core = 0, nvt = 48, nvz = 24, ntheta = 24, nzeta = 10 /"
        close (io)
    end subroutine growth_input

    subroutine near_state(map, status, vac)
        type(sf_map_t), intent(inout) :: map
        integer, intent(out) :: status
        type(sf_vacuum_t), intent(inout), optional :: vac
        type(trust_region_options_t) :: options
        type(trust_region_result_t) :: result
        options%max_iterations = 200
        options%gradient_tolerance = 0; options%relative_tolerance = 1e-10_dp
        call sf_trust_solve(map, vac, options, result, status, slice=.true.)
        ! The solves stall at a gradient near 2e-12, above the tolerance
        if (status == 0 .and. .not. result%gradient_norm < 1e-11_dp) status = 1
    end subroutine near_state

    subroutine follow()
        !! States of displaced coils by Newton steps from the base state: against the
        !! minimisation, and on both field periods without stellarator symmetry.
        type(sf_linear_t) :: near
        type(sf_vacuum_t) :: outside
        type(sf_map_t) :: far, whole
        type(trust_region_options_t) :: options
        type(trust_region_result_t) :: result
        real(dp) :: largest
        integer :: status
        call direction(6)
        ! motion() is 4 cm at the step 1, so 1 cm
        call solve(far, other, 0.25_dp)
        near = linear
        call near%follow(1e-9_dp, status, other)
        if (status /= SF_OK) error stop 'follow'
        largest = maxval(abs(far%y - base%y))
        error = maxval(abs(near%map%y - far%y))/largest
        print '(a,2es10.2)', 'change of the state, Newton steps against minimisation', largest, error
        if (.not. error < 1e-6_dp) error stop 'Newton steps against minimisation'
        if (kink) return
        ! One coil only, which leaves no symmetry
        call nested_unfold(base, 2, .true., whole, status)
        call exterior(outside, whole, 0.0_dp, .false.)
        call near%init(whole, status, outside)
        if (status /= SF_OK) error stop 'factor of both periods'
        call exterior(outside, whole, 0.25_dp, .true.)
        call near%follow(1e-9_dp, status, outside)
        if (status /= SF_OK) error stop 'follow one coil'
        call exterior(outside, whole, 0.25_dp, .true.)
        far = whole
        options%max_iterations = 200
        options%gradient_tolerance = 1e-9_dp; options%relative_tolerance = 0
        call sf_trust_solve(far, outside, options, result, status, slice=.true.)
        if (status /= 0) error stop 'minimum with one coil moved'
        largest = maxval(abs(far%y - whole%y))
        error = maxval(abs(near%map%y - far%y))/largest
        print '(a,2es10.2)', 'one coil moved, against minimisation', largest, error
        if (.not. error < 1e-6_dp) error stop 'one coil moved'
        ! Transform above 1 at the edge: a plasma with a kink of odd n,
        ! which only both periods hold. A minimisation runs away from it.
        stronger = 1.35_dp
        vac = frozen_vacuum_t()
        call solve(base, vac, 0.0_dp)
        print '(a,2f8.4)', 'transform on the axis and at the edge', base%profile%iota_values(1), &
            base%profile%iota_values(size(base%profile%iota_values))
        call followed(1, far, status)
        if (status /= 0) error stop 'one period should be stable'
        call followed(2, whole, status)
        if (status == 0) error stop 'the state should be a saddle point of the energy'
        call nested_unfold(far, 2, .true., near%map, status)
        error = maxval(abs(whole%y - near%map%y))/maxval(abs(far%y))
        print '(a,es10.2)', 'unstable state of both periods against one', error
        if (.not. error < 1e-9_dp) error stop 'unstable state'
    end subroutine follow

    subroutine followed(turns, state, down)
        !! The state of moved coils on turns field periods without stellarator symmetry, and the
        !! number of directions that lower the energy of the first one
        integer, intent(in) :: turns
        type(sf_map_t), intent(out) :: state
        integer, intent(out) :: down
        type(sf_linear_t) :: near
        type(sf_vacuum_t) :: outside
        integer :: status
        call nested_unfold(base, turns, .true., state, status)
        if (status /= SF_OK) error stop 'unfold'
        call exterior(outside, state, 0.0_dp, .false.)
        call near%init(state, status, outside)
        if (status /= SF_OK) error stop 'factor of the unfolded state'
        ! One negative pivot for each row that fixes the angle
        down = near%factor%inertia(1) - count(state%m /= 0 .or. state%n /= 0)
        call exterior(outside, state, 0.025_dp, .false.)
        call near%follow(1e-9_dp, status, outside)
        if (status /= SF_OK) error stop 'follow the unfolded state'
        state = near%map
        print '(2(a,i0))', 'field periods ', turns, ', unstable directions ', down
    end subroutine followed

    subroutine exterior(outside, map, step, one)
        !! The vacuum of map with the coils moved by step*motion(), or only the first window coil
        type(sf_vacuum_t), intent(out) :: outside
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: step
        logical, intent(in) :: one
        type(sf_direct_field_t) :: field, still
        real(dp) :: axis(3, 64), angle, x(3), b(3), jac
        integer :: i, status
        field = coils(amps, step)
        if (one) then
            still = coils(amps, 0.0_dp)
            field%coils%a(:, :2*nloop) = still%coils%a(:, :2*nloop)
            field%coils%a(:, 2*nloop + 5:) = still%coils%a(:, 2*nloop + 5:)
            field%coils%l(:, :2*nloop) = still%coils%l(:, :2*nloop)
            field%coils%l(:, 2*nloop + 5:) = still%coils%l(:, 2*nloop + 5:)
        end if
        field%wire = 3
        do i = 1, size(axis, 2)
            angle = 2*pi*(i - 1)/size(axis, 2)
            call sf_map_point(map, 0.0_dp, 0.0_dp, angle, x, b, jac, status)
            axis(:, i) = [x(1)*cos(angle), x(1)*sin(angle), x(2)]
        end do
        call sf_vacuum_init(outside, map, field, axis, status)
        if (status /= SF_OK) error stop 'vacuum of moved coils'
        outside%nystrom = .true.
        outside%nystrom_grid = [20, 24/map%nfp]
        outside%hold_circulation = .true.; outside%circulation = mu0*current(1.0_dp)
        call outside%rebase(map)
        ! The same current on the axis for every number of field periods, which sets its polyline
        call coil_set_from_polylines(outside%filament, [size(axis, 2)], axis, status=status)
        if (status /= 0) error stop 'current on the axis'
    end subroutine exterior

    real(dp) function asymmetry(map, straight) result(error)
        type(sf_map_t), intent(in) :: map
        logical, intent(in), optional :: straight ! in Boozer angles
        type(vmec_flux_t) :: chart
        call sf_flux(map, 401, 1.0_dp, chart)
        if (present(straight)) then
            call sfl_flux_init(boozer, chart, SFL_BOOZER, map%nfp, 65, 12, 8, 48, 32, ok)
            if (ok /= 0) error stop 'Boozer angles'
            call flux_symmetry_error(boozer, sqrt(surfaces), 1, map%nfp, [32, 16], error)
        else
            call flux_symmetry_error(chart, sqrt(surfaces), 1, map%nfp, [32, 16], error)
        end if
    end function asymmetry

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

    real(dp) elemental function current(s)
        real(dp), intent(in) :: s
        current = stronger*merge(0.98e6_dp*s, 1.1e6_dp*s*(2 - s), kink)
    end function current

    subroutine direction(group)
        integer, intent(in) :: group
        type(sf_direct_field_t) :: field
        integer :: i
        change = sf_data_t()
        allocate (change%edge(base%nmode, 2), change%pressure(3), change%current(base%nrad), &
            source=0.0_dp)
        coil = 0; shift = 0
        if (any(group == [2, 5])) change%current = 2e5_dp*base%rho**2
        if (any(group == [3, 5])) change%pressure = [0.01_dp, 0.02_dp, -0.03_dp]
        if (any(group == [4, 5])) change%phiedge = 0.5_dp
        if (free) then
            field = coils(damps, 0.0_dp)
            if (any(group == [1, 5])) coil = 1
            field%weight = coil*damps
            call sf_external_load(vac%sf_vacuum_t, base, field, &
                merge(mu0*2e5_dp, 0.0_dp, any(group == [2, 5])), change%edge, ok)
            if (ok /= 0) error stop 'load'
            if (group == 6) then
                ! The derivative of the field, of fourth order in the displacement, from
                ! displaced coils of both signs in one field: their loads would cancel.
                shift = 1
                field = displaced([-10*h, -5*h, 5*h, 10*h], [1, -8, 8, -1]/(60*h))
                change%edge = load(field)
            end if
        else if (any(group == [1, 5])) then
            do i = 1, base%nmode
                if (base%m(i) > 2) cycle
                change%edge(i, 1) = 0.1_dp - 0.02_dp*i
                if (i > 1) change%edge(i, 2) = 0.05_dp + 0.01_dp*i
            end do
        end if
    end subroutine direction

    function load(field) result(edge)
        type(sf_direct_field_t), intent(in) :: field
        real(dp) :: edge(base%nmode, 2)
        integer :: status
        call sf_external_load(vac%sf_vacuum_t, base, field, 0.0_dp, edge, status)
        if (status /= 0) error stop 'load of moved coils'
    end function load

    function motion() result(dx)
        ! Loops warped and window coils displaced with the two field periods
        real(dp) :: dx(3, 2*nloop + 8)
        integer :: i, half
        half = nloop/2
        do i = 1, half
            dx(:, i) = warp(i); dx(:, half + i) = turned(warp(i))
            dx(:, nloop + i) = warp(half + i); dx(:, nloop + half + i) = turned(warp(half + i))
        end do
        do i = 1, 4
            dx(:, 2*nloop + i) = warp(nloop + i); dx(:, 2*nloop + 4 + i) = turned(warp(nloop + i))
        end do
    end function motion

    pure function warp(i) result(d)
        integer, intent(in) :: i
        real(dp) :: d(3)
        ! 0.04 mm at the step 1e-3. The differences of the state are off by 4e-4 at 1 mm
        ! and by the fourth power of the step below, the growth rate by 5e-6.
        d = 0.04_dp*[sin(1.0_dp*i), cos(2.0_dp*i), sin(3.0_dp*i)]
    end function warp

    pure function turned(d) result(t)
        ! Half a turn about the z axis
        real(dp), intent(in) :: d(3)
        real(dp) :: t(3)
        t = [-d(1), -d(2), d(3)]
    end function turned

    function coils(currents, step) result(field)
        real(dp), intent(in) :: currents(4), step
        type(sf_direct_field_t) :: field
        field = displaced([step], [1.0_dp])
        field%weight = currents
    end function coils

    function displaced(steps, weights) result(field)
        !! Sum over the steps of the coils moved by step*motion() with currents weight*amps
        real(dp), intent(in) :: steps(:), weights(:)
        type(sf_direct_field_t) :: field
        real(dp) :: x(3, 2*nloop + 8), a
        integer :: i, j, status
        do i = 1, nloop
            a = 2*pi*(i - 1)/nloop
            x(:, i) = [6*cos(a), 6*sin(a), 4.0_dp]
            x(:, nloop + i) = [6*cos(a), 6*sin(a), -4.0_dp]
        end do
        x(:, 2*nloop + 1:2*nloop + 4) = reshape([4.5_dp, -1.0_dp, 0.0_dp, 6.5_dp, -1.0_dp, &
            0.0_dp, 6.5_dp, 1.0_dp, 0.0_dp, 4.5_dp, 1.0_dp, 0.0_dp], [3, 4])
        x(:, 2*nloop + 5:) = x(:, 2*nloop + 1:2*nloop + 4)
        x(1:2, 2*nloop + 5:) = -x(1:2, 2*nloop + 5:)
        call coil_set_from_polylines(field%coils, [([nloop, nloop, 4, 4], j=1, size(steps))], &
            reshape([(x + steps(j)*motion(), j=1, size(steps))], [3, size(x, 2)*size(steps)]), &
            status=status)
        if (status /= 0) error stop 'coils'
        field%weight = [(weights(j)*amps, j=1, size(steps))]
        allocate (field%y(3, 0), field%q(0))
    end function displaced

    subroutine solve(map, vacuum, step)
        type(sf_map_t), intent(out) :: map
        type(frozen_vacuum_t), intent(inout) :: vacuum
        real(dp), intent(in) :: step
        type(toroidal_profile_t) :: profile
        type(trust_region_options_t) :: options
        type(trust_region_result_t) :: result
        type(sf_direct_field_t) :: field
        real(dp) :: boundary(4, -1:1, 0:1), raxis(0:1), zaxis(0:1), axis(3, 64), flux, edge
        integer :: status, i
        call sf_map_init(map, 2, 3, 1, 5, 3, 0, 0, 0, status, harmonic=.true.)
        if (status /= 0) error stop 'init'
        profile%iota = [0.7_dp, -0.2_dp]; profile%pressure = [0.04_dp, -0.08_dp, 0.04_dp]
        boundary = 0
        boundary(1, 0, 0) = 3; boundary(1, 0, 1) = 1; boundary(4, 0, 1) = 1
        if (.not. free) then
            boundary(1, 1, 1) = 0.1_dp; boundary(4, 1, 1) = -0.1_dp
        end if
        call sf_map_set_boundary(map, boundary, 1, status)
        if (status /= 0) error stop 'boundary'
        flux = 3; edge = current(1.0_dp)
        allocate (map%current_target(map%nrad))
        map%current_target = current(map%rho**2)
        if (abs(step) > 0) then
            profile%pressure = profile%pressure + step*change%pressure
            if (.not. free) map%y(map%nbasis, :, 1:2) = map%y(map%nbasis, :, 1:2) + step*change%edge
            map%current_target = map%current_target + step*change%current
            edge = edge + step*change%current(map%nrad)/map%rho(map%nrad)**2
            flux = flux + step*change%phiedge
        end if
        call sf_map_set_profiles(map, profile, flux)
        if (vac%hold) then
            map%y = base%y; map%chip = base%chip
        else
            call sf_map_centroid_axis(map, raxis, zaxis)
            call sf_map_initial(map, raxis, zaxis, status)
            if (status /= 0) error stop 'start'
        end if
        options%max_iterations = 200
        options%gradient_tolerance = 0; options%relative_tolerance = 1e-11_dp
        if (free) then
            map%fixed(map%nbasis, :, 1:2) = .false.
            map%fixed(map%nbasis, 1, 2) = .true.
            field = coils(amps + step*coil*damps, step*shift)
            field%wire = 3
            if (vac%hold) then
                vacuum = vac
                deallocate (vacuum%external)
                allocate (vacuum%external, source=field)
            else
                do i = 1, size(axis, 2)
                    axis(:, i) = 3*[cos(2*pi*(i - 1)/64), sin(2*pi*(i - 1)/64), 0.0_dp]
                end do
                call sf_vacuum_init(vacuum%sf_vacuum_t, map, field, axis, status)
                if (status /= SF_OK) error stop 'vacuum'
                vacuum%nystrom_grid = [20, 12]
            end if
            vacuum%circulation = mu0*edge
            call sf_trust_solve(map, vacuum, options, result, status, slice=.true.)
        else
            call sf_trust_solve(map, options=options, result=result, status=status)
        end if
        if (status /= 0 .or. result%status /= 0) then
            print *, 'solve', status, result%status, result%iterations, result%gradient_norm
            if (status /= 0) error stop 'equilibrium'
        end if
    end subroutine solve

    real(dp) function rate(map)
        type(sf_map_t), intent(in) :: map
        type(vmec_flux_t) :: moved
        call sf_flux(map, 401, 1.0_dp, moved)
        given = moved
        call family_study('')
        rate = found_growth/(r0*sqrt(mu0*mass_density))
    end function rate

    real(dp) function value(map, which)
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: which
        type(vmec_flux_t) :: moved
        type(family_mode_t) :: next
        type(ballooning_t) :: bent
        type(sf_edge_t) :: edge
        integer :: status
        if (which == 3) then
            call sf_edge(map, theta, phi, edge)
            value = observable(edge)
            return
        end if
        call sf_flux(map, ns, 1.0_dp, moved)
        if (which == 1) then
            call family_lowest(space, moved, gam, 1.0_dp, 1e-6_dp, next)
            if (next%status /= 0) error stop 're-solved mode'
            value = next%lambda
        else
            call local_ballooning(moved, 0.6_dp, 0.7_dp, 0.4_dp, half, 120, 1.0_dp, bent, status)
            if (status /= 0) error stop 're-solved line'
            value = bent%gamma2
        end if
    end function value
end program test_spline_fourier_coil_sensitivity
