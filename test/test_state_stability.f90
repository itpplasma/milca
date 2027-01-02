program test_state_stability
    ! Stability of a solved equilibrium (docs/steady-plasma.md, "Stability of the state"): a circular
    ! tokamak with R_0/a = 3 and prescribed current.
    ! kink, hot, wall, tearing, ballooning: derivatives of the growth rate in the logarithms of
    !   the pressures, the current, the flux, the density, the resistivity and the conductance of the
    !   wall against differences of re-solved states and of searches with other inputs.
    ! margin: factors of the pressure and the current at the ballooning limit, and of the pressure at
    !   which the external kink vanishes. States next to the factor are stable on one side and unstable on the other,
    !   and its derivatives are those of the factors found from other states and obey the scaling of
    !   ideal MHD with the field.
    ! passive: with a resistive wall the limit is that without a wall. Next to it the mode of the independent
    !   search with the wall grows on one side alone, and there on the time of the wall.
    ! vertical: n = 0 mode of an ellipse with uniform current without a wall. gamma = iota sqrt(1 - 1/b) v_A/R_0
    !   in the limit of a straight plasma, and gamma scales with the current at fixed density alone.
    ! vacuum: the field of a rotating ellipse without current and pressure has the least energy, so no ideal or
    !   resistive mode of a free edge grows. With a uniform current kinks of both families do.
    ! surfaces: derivatives of the position of rational surfaces against re-solved states, and positions
    !   and derivatives at R_0/a = 100 against those of a straight cylinder.
    ! islands: derivatives of the width of the saturated (2,1) island against re-solved states.
    ! sequence: surfaces of iota = f (a + b s - c s^2) for growing f, where each one enters in a pair at
    !   the maximum and leaves through the axis or the edge, against the roots of the quadratic.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_free_boundary, only: sf_vacuum_t
    use milca_hot_pressure, only: hot_pressure_t
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_profiles, &
        sf_map_set_boundary, sf_map_centroid_axis, sf_map_initial, sf_map_solve, sf_map_report_t
    use milca_state_stability, only: state_mode_t, state_margin_t, state_stability, state_margin, &
        MARGIN_PRESSURE, MARGIN_CURRENT
    use milca_rational_surfaces, only: rational_state_t, island_input_t, rational_surfaces, &
        rational_islands, follow_surfaces
    use milca_spline_fourier_sensitivity, only: sf_linear_t
    use milca_toroidal_profile, only: toroidal_profile_t
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4.0e-7_dp*pi
    character(*), parameter :: family = "chart = 'vmec', rows = -1,0,6, conjugates = F, " &
        //"cells = 24, core = 0, ntheta = 32, nzeta = 1, nvt = 48, nvz = 12, "
    character(16) :: mode
    character(400) :: settings
    real(dp) :: amperes = 1.0e6_dp, pascal = 0.01_dp, share = 0, peaking = 1, gradient = -1, &
        radius = 3, height = 1, helix = 0
    integer :: periods = 1
    call get_command_argument(1, mode)
    select case (mode)
    case ('kink')
        settings = family//"free = T"; peaking = 0.25_dp
        call slopes([character(11) :: 'pressure', 'current', 'flux', 'density'], 1.0e-4_dp)
        call packing()
    case ('hot')
        share = 0.5_dp
        settings = family//"free = T"; peaking = 0.25_dp
        call slopes([character(11) :: 'pressure', 'hot', 'current', 'flux'], 1.0e-4_dp)
    case ('wall')
        settings = family//"free = T, wall = 1.25"; peaking = 0.25_dp
        call slopes([character(11) :: 'pressure', 'current', 'flux', 'density', 'conductance'], &
            1.0e-4_dp)
    case ('tearing')
        amperes = 5.3e5_dp; pascal = 1e-4_dp; peaking = 2
        settings = family//"problem = 'resistive', growth = 300"
        call slopes([character(11) :: 'pressure', 'current', 'flux', 'density', 'resistivity'], &
            1.0e-4_dp, noise=1.2e-7_dp)
        call start_values()
    case ('ballooning')
        pascal = 0.06_dp
        settings = "problem = 'ballooning', chart = 'vmec', surfaces = 0.3, 0.6, nalpha = 1, " &
            //"nzeta0 = 1, points = 400, turns = 6"
        call slopes([character(11) :: 'pressure', 'current', 'flux', 'density'], 1.0e-4_dp)
    case ('margin')
        call margins()
    case ('passive')
        call passive()
    case ('vertical')
        call vertical()
    case ('vacuum')
        call vacuum_field()
    case ('surfaces')
        call positions()
    case ('islands')
        call island()
    case ('sequence')
        call sequence()
    case default
        error stop 'usage: test_state_stability kink|hot|wall|tearing|ballooning|margin|' &
            //'passive|vertical|vacuum|surfaces|islands|sequence'
    end select
    print '(2a)', 'PASS stability of the state, ', trim(mode)
contains
    subroutine slopes(parameters, tolerance, noise)
        character(*), intent(in) :: parameters(:)
        real(dp), intent(in) :: tolerance
        ! Scatter of a rate over itself. Searches for the tearing mode from growth = 200 and 600 1/s differ by it.
        real(dp), intent(in), optional :: noise
        real(dp), parameter :: h = 2e-3_dp
        type(state_mode_t) :: base
        type(sf_map_t) :: map
        real(dp) :: found, fine, values(4), scatter
        integer, parameter :: shift(4) = [-2, -1, 1, 2]
        logical :: failed
        integer :: i, k
        failed = .false.; scatter = 0
        map = state('', 0.0_dp)
        base = studied(map, '', 0.0_dp)
        print '(a,es14.6,a,2i3,a,f7.4,a,f8.5)', 'rate [1/s]', base%rate, ', mode', base%m, base%n, &
            ', resonance or surface s', base%surface, ', force error', base%force_error
        ! Sum of the weights 18/12 of the difference
        if (present(noise)) scatter = 1.5_dp*noise*abs(base%rate)/h
        do i = 1, size(parameters)
            select case (parameters(i))
            case ('pressure'); found = base%slope%pressure
            case ('hot'); found = base%slope%hot
            case ('current'); found = base%slope%current
            case ('flux'); found = base%slope%flux
            case ('density'); found = base%slope%density
            case ('resistivity'); found = base%slope%resistivity
            case ('conductance'); found = base%slope%conductance
            end select
            do k = 1, 4
                values(k) = rate(parameters(i), shift(k)*h)
            end do
            fine = (8*(values(3) - values(2)) - (values(4) - values(1)))/(12*h)
            print '(a,2es20.12,es10.2)', parameters(i), found, fine, found/fine - 1
            failed = failed .or. .not. abs(found - fine) < tolerance*max(abs(fine), 1e-2_dp*abs(base%rate)) &
                + scatter
        end do
        if (failed) error stop 'derivative of the growth rate'
    end subroutine slopes

    subroutine margins()
        type(state_margin_t) :: margin, other(2)
        type(state_mode_t) :: near(2)
        character(:), allocatable :: reason
        type(sf_map_t) :: map, moved
        real(dp), parameter :: h = 2e-2_dp, step = 1e-2_dp
        real(dp) :: fine
        integer :: run, kind, k
        do run = 1, 3
            kind = merge(MARGIN_CURRENT, MARGIN_PRESSURE, run == 2)
            pascal = 0.02_dp; amperes = 5.5e5_dp; gradient = -1
            settings = "problem = 'ballooning', chart = 'vmec', surfaces = 0.5, nalpha = 1, " &
                //"nzeta0 = 1, points = 400, turns = 6"
            if (run == 3) then
                peaking = 1.5_dp; pascal = 0.03_dp
                settings = family//"free = T"
            end if
            map = state('', 0.0_dp)
            call write_input('', 0.0_dp)
            call state_margin(map, 'state.nml', kind, again, margin, reason)
            if (len(reason) > 0) print '(a)', reason
            if (len(reason) > 0 .or. margin%open) error stop 'margin'
            print '(a,i2,a,f10.6,a,es9.1)', 'margin', run, ': factor', margin%factor, ' +-', margin%change
            do k = 1, 2
                moved = state(merge('pressure', 'current ', kind == MARGIN_PRESSURE), &
                    margin%factor*(1 + (2*k - 3)*step) - 1)
                near(k) = studied(moved, '', 0.0_dp)
            end do
            print '(a,2es12.4)', '  rates below and above', near%rate
            if (.not. minval(near%rate) <= 0 .or. .not. maxval(near%rate) > 0) &
                error stop 'the margin does not separate stable and unstable states'
            do k = 1, 2
                moved = state(merge('current ', 'pressure', kind == MARGIN_PRESSURE), (2*k - 3)*h)
                call state_margin(moved, 'state.nml', kind, again, other(k), reason, accuracy=1e-4_dp)
                if (len(reason) > 0 .or. other(k)%open) error stop 'margin of another state'
            end do
            fine = log(other(2)%factor/other(1)%factor)/(log(1 + h) - log(1 - h))
            associate (slope => merge(margin%slope%current, margin%slope%pressure, &
                kind == MARGIN_PRESSURE))
                print '(a,2es14.6)', '  derivative in the other', slope, fine
                if (.not. abs(slope - fine) < 2e-2_dp*abs(fine)) error stop 'derivative of the margin'
            end associate
            ! Fields times x and pressures times x^2 leave gamma R_0/v_A. With p_c the limit and I_c,
            ! d ln p_c/d ln I + d ln p_c/d ln flux = 2, 2 d ln I_c/d ln p + d ln I_c/d ln flux = 1
            associate (slope => margin%slope)
                fine = merge(slope%current + slope%flux - 2, 2*slope%pressure + slope%flux - 1, &
                    kind == MARGIN_PRESSURE)
            end associate
            print '(a,es10.2)', '  error of the scaling of the limit', fine
            if (.not. abs(fine) < 1e-3_dp) error stop 'scaling of the margin'
            ! gamma^2 and delta (v_A/R_0)^2 both go as 1/density, the limit does not depend on it
            print '(a,es10.2)', '  derivative in the density', margin%slope%density
            if (.not. abs(margin%slope%density) < 1e-3_dp) error stop 'margin and density'
        end do
    end subroutine margins

    subroutine passive()
        type(state_margin_t) :: margin
        type(state_mode_t) :: near
        character(:), allocatable :: reason
        type(sf_map_t) :: map
        character(*), parameter :: conductance(2) = ['1e3', '1e4']
        real(dp) :: rates(2, 2), factor(2)
        integer :: i, k
        peaking = 1.5_dp; pascal = 0.03_dp; amperes = 5.5e5_dp
        do i = 1, 2
            settings = family//"free = T, wall = 1.25, wall_conductance = "//conductance(i)
            pascal = 0.03_dp
            map = state('', 0.0_dp)
            call write_input('', 0.0_dp)
            call state_margin(map, 'state.nml', MARGIN_PRESSURE, again, margin, reason)
            if (len(reason) > 0) print '(a)', reason
            if (len(reason) > 0 .or. margin%open) error stop 'margin with a wall'
            factor(i) = margin%factor
            do k = 1, 2
                near = studied(state('pressure', margin%factor*(1 + (2*k - 3)*0.03_dp) - 1), '', 0.0_dp)
                rates(k, i) = near%rate
            end do
            print '(3a,f10.6,a,2es12.4)', 'conductance ', conductance(i), ' S: factor', factor(i), &
                ', rates below and above [1/s]', rates(:, i)
        end do
        if (.not. maxval(rates(1, :)) <= 0) error stop 'unstable below the limit'
        if (.not. minval(rates(2, :)) > 0) error stop 'stable above the limit'
        if (.not. abs(rates(2, 1)/rates(2, 2)/10 - 1) < 0.05_dp) error stop 'not on the time of the wall'
    end subroutine passive

    subroutine vertical()
        type(state_mode_t) :: found
        type(sf_map_t) :: map
        real(dp) :: rate(2), slope(4, 2), limit(5), want, iota, unused(2)
        integer :: k
        height = 1.6_dp; peaking = 0; pascal = 0
        settings = "chart = 'vmec', rows = 0,-6,6, conjugates = F, cells = 12, core = 0, ntheta = 32, " &
            //"nzeta = 1, nvt = 40, nvz = 10, free = T"
        do k = 1, 2
            radius = 20*k; periods = 20*k; amperes = 1e6_dp/radius; gradient = -1
            map = state('', 0.0_dp)
            call map%profile%evaluate(1.0_dp, iota, unused(1), unused(2))
            found = studied(map, '', 0.0_dp)
            ! v_A/R_0 at 1 T and 1e-7 kg/m^3
            want = iota*sqrt(1 - 1/height)/sqrt(mu0*1e-7_dp)/radius
            rate(k) = found%rate/want
            slope(:, k) = [found%slope%current, found%slope%flux, found%slope%density, found%slope%pressure]/found%rate
            print '(a,f6.1,a,f9.6,a,f9.6,a,4f9.5)', 'R_0/a', radius, ', iota', iota, ', rate over straight ellipse', &
                rate(k), ', d ln rate / d ln I, flux, density, p', slope(:, k)
        end do
        limit = (4*[rate(2), slope(:, 2)] - [rate(1), slope(:, 1)])/3
        print '(a,5f10.6)', 'limit', limit
        if (any(abs(limit - [1.0_dp, 1.0_dp, 0.0_dp, -0.5_dp, 0.0_dp]) > 2e-3_dp)) error stop 'straight ellipse'
    end subroutine vertical

    subroutine positions()
        character(8), parameter :: names(3) = [character(8) :: 'pressure', 'current', 'flux']
        integer, parameter :: shift(4) = [-2, -1, 1, 2]
        real(dp), parameter :: h = 2e-3_dp, iota = mu0*1e6_dp*3/(2*pi)
        type(rational_state_t) :: base, other
        type(sf_linear_t) :: linear
        type(sf_map_t) :: map
        real(dp), allocatable :: values(:, :)
        real(dp) :: fine, exact
        integer :: i, j, k, ok
        map = state('', 0.0_dp)
        call linear%init(map, ok)
        call rational_surfaces(map, [1, 2], 4, base, ok, linear)
        if (ok /= 0 .or. size(base%surface) < 2) error stop 'rational surfaces'
        allocate (values(size(base%surface), 4))
        do i = 1, 3
            do k = 1, 4
                call rational_surfaces(state(names(i), shift(k)*h), [1, 2], 4, other, ok)
                values(:, k) = other%surface%s
            end do
            do j = 1, size(base%surface)
                associate (o => base%surface(j))
                    fine = (8*(values(j, 3) - values(j, 2)) - (values(j, 4) - values(j, 1)))/(12*h)
                    exact = merge(o%slope%pressure, merge(o%slope%current, o%slope%flux, i == 2), i == 1)
                    print '(a,2i3,f9.5,2es18.10,es10.2)', names(i), o%m, o%n, o%s, exact, fine, exact/fine - 1
                    if (.not. abs(exact - fine) < 1e-5_dp*max(abs(fine), 1e-2_dp)) &
                        error stop 'derivative of the position'
                end associate
            end do
        end do
        ! iota = mu0 I(s) R_0/(2 pi s B a^2), I = I_0 s (2 - s), up to the square of a/R_0
        radius = 100; amperes = 1e6_dp*3/radius; pascal = 1e-7_dp; gradient = -1
        map = state('', 0.0_dp)
        call linear%init(map, ok)
        call rational_surfaces(map, [1, 2], 4, base, ok, linear)
        if (ok /= 0 .or. size(base%surface) /= 2) error stop 'rational surfaces of the cylinder'
        do j = 1, 2
            associate (o => base%surface(j))
                exact = 2 + o%n/(o%m*iota)
                print '(a,2i3,4es16.8)', 'cylinder', o%m, o%n, o%s - exact, o%slope%current - (2 - exact), &
                    o%slope%flux + (2 - exact), o%slope%pressure
                if (.not. abs(o%s - exact) < 2/radius**2 .or. &
                    .not. abs(o%slope%current - (2 - exact)) < 4/radius**2 .or. &
                    .not. abs(o%slope%flux + (2 - exact)) < 4/radius**2) error stop 'straight cylinder'
            end associate
        end do
    end subroutine positions

    subroutine island()
        character(8), parameter :: names(3) = [character(8) :: 'pressure', 'current', 'flux']
        integer, parameter :: shift(4) = [-2, -1, 1, 2]
        real(dp), parameter :: h = 2e-3_dp
        type(rational_state_t) :: base, other
        type(island_input_t) :: input
        type(sf_linear_t) :: linear
        type(sf_map_t) :: map
        character(:), allocatable :: reason
        real(dp) :: values(4), fine
        integer :: i, k, at, ok
        amperes = 5.3e5_dp; pascal = 1e-4_dp; peaking = 2
        map = state('', 0.0_dp)
        call linear%init(map, ok)
        call rational_surfaces(map, [1], 4, base, ok, linear)
        if (ok /= 0) error stop 'rational surfaces'
        call rational_islands(map, input, base, reason, linear)
        if (len(reason) > 0) print '(a)', reason
        do i = 1, size(base%surface)
            print '(a,2i3,f9.5,a,3f9.5)', 'island', base%surface(i)%m, base%surface(i)%n, base%surface(i)%s, &
                ', width and range', base%surface(i)%width, base%surface(i)%range
        end do
        at = findloc(base%surface%m, 2, 1)
        if (at == 0) error stop 'no (2,1) surface'
        if (.not. base%surface(at)%width > 0) error stop 'no island'
        do i = 1, 3
            do k = 1, 4
                map = state(names(i), shift(k)*h)
                call rational_surfaces(map, [1], 4, other, ok)
                call rational_islands(map, input, other, reason)
                values(k) = other%surface(at)%width
            end do
            fine = (8*(values(3) - values(2)) - (values(4) - values(1)))/(12*h)
            associate (o => base%surface(at))
                print '(a,2es18.10,2es10.2)', names(i), o%width_ln(i), fine, o%width_ln(i)/fine - 1, &
                    o%width_ln_error(i)
                if (.not. abs(o%width_ln(i) - fine) < 1e-3_dp*max(abs(fine), o%width)) &
                    error stop 'derivative of the width'
            end associate
        end do
    end subroutine island

    subroutine sequence()
        real(dp), parameter :: a = 0.3_dp, b = 0.8_dp, c = 1.0_dp
        integer, parameter :: steps = 60
        type(sf_map_t) :: map
        type(rational_state_t) :: before, now
        character(:), allocatable :: events(:)
        real(dp) :: f, root(2), tracked(2), discriminant
        integer :: k, i, ok, last, seen, at(3)
        last = 0; seen = 0; tracked = -1; at = 0
        allocate (before%surface(0))
        do k = 0, steps
            f = 1 + 1.2_dp*k/steps
            map%profile%iota = f*[a, b, -c]; map%profile%pressure = [0.0_dp]
            call rational_surfaces(map, [1], 2, now, ok)
            now%surface = pack(now%surface, now%surface%m == 2)
            if (k == 0) before%iota_axis = now%iota_axis
            if (k == 0) before%iota_edge = now%iota_edge
            call follow_surfaces(before, now, last, events)
            discriminant = b**2 + 4*c*(a - 0.5_dp/f)
            root = -1
            if (discriminant > 0) root = (b + [-1, 1]*sqrt(discriminant))/(2*c)
            if (size(now%surface) /= count(root > 0 .and. root < 1)) error stop 'number of surfaces'
            do i = 1, size(now%surface)
                ! The first of the pair moves inwards, the second outwards, each with its number
                if (abs(now%surface(i)%s - root(now%surface(i)%track)) > 1e-12_dp) error stop 'track'
            end do
            do i = 1, size(events)
                print '(f7.4,2a)', f, '  ', trim(events(i))
                seen = seen + 1
                if (index(events(i), 'new') > 0 .and. index(events(i), 'extremum') > 0) at(1) = at(1) + 1
                if (index(events(i), 'gone') > 0 .and. index(events(i), 'axis') > 0) at(2) = at(2) + 1
                if (index(events(i), 'gone') > 0 .and. index(events(i), 'edge') > 0) at(3) = at(3) + 1
            end do
            before = now
        end do
        ! The maximum 0.46 f passes 1/2 at f = 1.087, the axis at 1.667, the edge, 0.1 f, never
        if (any(at /= [2, 1, 0]) .or. seen /= 3) error stop 'events'
        ! The same backwards, and a fall of the edge value below 1/2
        map%profile%iota = [0.9_dp, -0.3_dp]
        call rational_surfaces(map, [1], 2, before, ok)
        map%profile%iota = [0.9_dp, -0.5_dp]
        call rational_surfaces(map, [1], 2, now, ok)
        call follow_surfaces(before, now, last, events)
        if (size(events) /= 1 .or. index(events(1), 'new') == 0 .or. index(events(1), 'edge') == 0) &
            error stop 'surface through the edge'
        ! In one step the inner of two surfaces leaves through the axis and the outer comes closer to
        ! its place than to its own. The sign of the shear tells them apart
        map%profile%iota = [0.44_dp, 0.7_dp, -1.0_dp] ! 1/2 + (s - 0.1)(0.6 - s)
        call rational_surfaces(map, [1], 2, before, ok)
        before%surface = pack(before%surface, before%surface%m == 2)
        if (size(before%surface) /= 2) error stop 'two surfaces'
        before%surface%track = [1, 2]; last = 2
        map%profile%iota = [0.575_dp, -0.05_dp, -1.0_dp] ! 1/2 + (s + 0.3)(0.25 - s)
        call rational_surfaces(map, [1], 2, now, ok)
        now%surface = pack(now%surface, now%surface%m == 2)
        call follow_surfaces(before, now, last, events)
        if (size(now%surface) /= 1 .or. size(events) /= 1) error stop 'surface through the axis'
        if (now%surface(1)%track /= 2 .or. index(events(1), 'axis') == 0) error stop 'track after a large step'
    end subroutine sequence

    real(dp) function rate(parameter, change)
        character(*), intent(in) :: parameter
        real(dp), intent(in) :: change
        type(state_mode_t) :: found
        found = studied(state(parameter, change), parameter, change)
        rate = found%rate
    end function rate

    subroutine vacuum_field()
        ! Rotating ellipse, free edge, both mode families of two field periods
        type(sf_map_t) :: map
        real(dp) :: vacuum_rate(3), current_rate(3)
        periods = 2; radius = 5; helix = 0.3_dp; peaking = 0; pascal = 0
        amperes = 0
        map = state('none', 0.0_dp)
        call both_families(map, vacuum_rate)
        amperes = 3e5_dp; gradient = -1
        map = state('none', 0.0_dp)
        call both_families(map, current_rate)
        print '(a,4es12.3)', 'growth rate [1/s], ideal n_0 = 0 and 1, resistive n_0 = 0, vacuum field: ', vacuum_rate
        print '(a,4es12.3)', 'with a current of 300 kA:', current_rate
        if (any(abs(vacuum_rate) > 0)) error stop 'a vacuum field is unstable'
        if (.not. all(current_rate > 1e4_dp)) error stop 'the kink with a current is missing'
    end subroutine vacuum_field

    subroutine both_families(map, rates)
        ! Ideal growth rate of the families n_0 = 0 and 1, resistive one of n_0 = 0
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: rates(3)
        character(*), parameter :: grid = "free = T, cells = 8, nvt = 32, " &
            //"nvz = 24, ntheta = 32, nzeta = 24, conjugates = T, rows = "
        character(*), parameter :: even = "0,0,6, 2,-6,7, -2,0,6, ", odd = "-1,-3,6, 1,-3,6, -3,-2,8, 3,-3,8, "
        type(state_mode_t) :: mode
        settings = grid//even
        mode = studied(map, 'none', 0.0_dp); rates(1) = mode%rate
        settings = grid//odd
        mode = studied(map, 'none', 0.0_dp); rates(2) = mode%rate
        settings = grid//even//"problem = 'resistive', resistivity = 1e-5, growth = 1e5"
        mode = studied(map, 'none', 0.0_dp); rates(3) = mode%rate
    end subroutine both_families

    subroutine start_values()
        ! From 15 times the rate the search does not converge, and from 45 times it finds no mode
        real(dp) :: near, far
        near = rate('none', 0.0_dp)
        settings = family//"problem = 'resistive', growth = 4000"
        far = rate('none', 0.0_dp)
        print '(a,2es14.6)', 'rate from start values of 300 and 4000 1/s', near, far
        if (.not. abs(far/near - 1) < 1e-5_dp) error stop 'an unstable state is taken for a stable one'
    end subroutine start_values

    subroutine packing()
        ! A rational surface outside of the plasma packs no cells at the edge
        real(dp) :: even, absent
        even = rate('none', 0.0_dp)
        settings = trim(settings)//", pack = 100, pack_w = 0.01, pack_iota = 5"
        absent = rate('none', 0.0_dp)
        print '(a,2es16.8)', 'rate with even cells, packed at an absent surface:', even, absent
        if (.not. abs(absent - even) <= 1e-9_dp*even) error stop 'cells packed at the edge'
    end subroutine packing

    function studied(map, parameter, change) result(found)
        type(sf_map_t), intent(in) :: map
        character(*), intent(in) :: parameter
        real(dp), intent(in) :: change
        type(state_mode_t) :: found
        character(:), allocatable :: reason
        call write_input(parameter, change)
        call state_stability(map, 'state.nml', found, reason)
        if (len(reason) > 0) then
            print '(a)', reason
            error stop 'stability of the state'
        end if
    end function studied

    subroutine write_input(parameter, change)
        character(*), intent(in) :: parameter
        real(dp), intent(in) :: change
        integer :: io
        open (newunit=io, file='state.nml', status='replace')
        write (io, '(2a)') '&stability ', trim(settings)
        write (io, '(a,es24.16)') ', mass_density = ', &
            1e-7_dp*(1 + merge(change, 0.0_dp, parameter == 'density'))
        if (mode == 'tearing') write (io, '(a,es24.16)') ', resistivity = ', &
            1e-5_dp*(1 + merge(change, 0.0_dp, parameter == 'resistivity'))
        if (mode == 'wall') write (io, '(a,es24.16)') ', wall_conductance = ', &
            1e3_dp*(1 + merge(change, 0.0_dp, parameter == 'conductance'))
        write (io, '(a)') '/'
        close (io)
    end subroutine write_input

    function state(parameter, change) result(map)
        ! p and h proportional to (1 - s)^2, j falls to zero as (1 - s)^peaking for
        ! peaking > 1 and to (1 - peaking)/(1 + peaking) of its centre below
        character(*), intent(in) :: parameter
        real(dp), intent(in) :: change
        type(sf_map_t) :: map
        type(toroidal_profile_t) :: profile
        type(hot_pressure_t) :: hot
        real(dp) :: boundary(4, -1:1, 0:1), r0c(0:3), z0c(0:3), flux, p, h, s
        integer :: ok, k, ntor
        ntor = merge(3, 0, helix > 0)
        flux = pi*height; p = 1; h = 1
        if (parameter == 'flux') flux = flux*(1 + change)
        if (parameter == 'pressure') p = 1 + change
        if (parameter == 'pressure' .or. parameter == 'hot') h = 1 + change
        boundary = 0; boundary(1, 0, 0) = radius; boundary(1, 0, 1) = 1; boundary(4, 0, 1) = height
        boundary(1, 1, 1) = helix; boundary(4, 1, 1) = -helix
        profile%iota = [0.5_dp]; profile%pressure = p*pascal*(1 - share)*[1, -2, 1]
        call sf_map_init(map, periods, merge(5, 7, helix > 0), ntor, merge(6, 10, helix > 0), 5, 0, 0, 0, ok, &
            harmonic=.true.)
        if (ok /= 0) error stop 'map'
        if (share > 0) then
            hot%profile = h*pascal*share*[1, -2, 1]; hot%anisotropy = 2; hot%critical_field = 1
            call sf_map_set_profiles(map, profile, flux, hot)
        else
            call sf_map_set_profiles(map, profile, flux)
        end if
        call sf_map_set_boundary(map, boundary(:, -min(1, ntor):min(1, ntor), :), min(1, ntor), ok)
        allocate (map%current_target(map%nrad))
        do k = 1, map%nrad
            s = map%rho(k)**2
            map%current_target(k) = amperes*(1 + merge(change, 0.0_dp, parameter == 'current')) &
                *merge(1 - (1 - s)**(1 + peaking), s*(1 + peaking*(1 - s)), peaking > 1)
        end do
        call sf_map_centroid_axis(map, r0c(:ntor), z0c(:ntor))
        call sf_map_initial(map, r0c(:ntor), z0c(:ntor), ok)
        call again(map, ok)
        if (ok /= 0) error stop 'equilibrium'
    end function state

    subroutine again(map, status, vac)
        type(sf_map_t), intent(inout) :: map
        integer, intent(out) :: status
        type(sf_vacuum_t), intent(inout), optional :: vac
        type(sf_map_report_t) :: report
        if (present(vac)) error stop 'the edge is fixed here'
        ! Every solve ends at the gradient of the first one
        if (gradient > 0) then
            call sf_map_solve(map, 1e-11_dp, 100, report, status, gradient_scale=gradient)
        else
            call sf_map_solve(map, 1e-11_dp, 100, report, status)
            gradient = report%initial_gradient
        end if
        if (status /= 0) print '(a,2i4,2es10.2)', 'solve', status, report%iterations, report%gradient, gradient
    end subroutine again
end program test_state_stability
