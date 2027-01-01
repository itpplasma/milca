program test_state_stability
    ! Stability of a solved equilibrium (docs/steady-plasma.md, "Stability of the state"): a circular
    ! tokamak with R_0/a = 3 and prescribed current.
    ! kink, hot, wall, tearing, ballooning: derivatives of the growth rate in the logarithms of
    !   the pressures, the current, the flux, the density, the resistivity and the conductance of the
    !   wall against differences of re-solved states and of searches with other inputs.
    ! margin: factor of the pressure at the ballooning limit and of the current at which the external
    !   kink vanishes. States next to the factor are stable on one side and unstable on the other,
    !   and its derivatives are those of the factors found from other states and obey the scaling of
    !   ideal MHD with the field.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_hot_pressure, only: hot_pressure_t
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_profiles, &
        sf_map_set_boundary, sf_map_centroid_axis, sf_map_initial, sf_map_solve, sf_map_report_t
    use milca_state_stability, only: state_mode_t, state_margin_t, state_stability, state_margin, &
        MARGIN_PRESSURE, MARGIN_CURRENT
    use milca_toroidal_profile, only: toroidal_profile_t
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4.0e-7_dp*pi, radius = 3
    character(*), parameter :: family = "chart = 'vmec', rows = -1,0,6, conjugates = F, " &
        //"cells = 24, core = 0, ntheta = 32, nzeta = 1, nvt = 48, nvz = 12, "
    character(16) :: mode
    character(400) :: settings
    real(dp) :: amperes = 1.0e6_dp, pascal = 0.01_dp, share = 0, peaking = 1, gradient = -1
    call get_command_argument(1, mode)
    select case (mode)
    case ('kink')
        settings = family//"free = T"; peaking = 0.25_dp
        call slopes([character(11) :: 'pressure', 'current', 'flux', 'density'], 1.0e-4_dp)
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
    case ('ballooning')
        pascal = 0.06_dp
        settings = "problem = 'ballooning', chart = 'vmec', surfaces = 0.3, 0.6, nalpha = 1, " &
            //"nzeta0 = 1, points = 400, turns = 6"
        call slopes([character(11) :: 'pressure', 'current', 'flux', 'density'], 1.0e-4_dp)
    case ('margin')
        call margins()
    case default
        error stop 'usage: test_state_stability kink|hot|wall|tearing|ballooning|margin'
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
        end do
    end subroutine margins

    real(dp) function rate(parameter, change)
        character(*), intent(in) :: parameter
        real(dp), intent(in) :: change
        type(state_mode_t) :: found
        found = studied(state(parameter, change), parameter, change)
        rate = found%rate
    end function rate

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
        real(dp) :: boundary(4, 0:0, 0:1), r0c(0:0), z0c(0:0), flux, p, h, s
        integer :: ok, k
        flux = pi; p = 1; h = 1
        if (parameter == 'flux') flux = flux*(1 + change)
        if (parameter == 'pressure') p = 1 + change
        if (parameter == 'pressure' .or. parameter == 'hot') h = 1 + change
        boundary = 0; boundary(1, 0, 0) = radius; boundary(1, 0, 1) = 1; boundary(4, 0, 1) = 1
        profile%iota = [0.5_dp]; profile%pressure = p*pascal*(1 - share)*[1, -2, 1]
        call sf_map_init(map, 1, 7, 0, 10, 5, 0, 0, 0, ok, harmonic=.true.)
        if (ok /= 0) error stop 'map'
        if (share > 0) then
            hot%profile = h*pascal*share*[1, -2, 1]; hot%anisotropy = 2; hot%critical_field = 1
            call sf_map_set_profiles(map, profile, flux, hot)
        else
            call sf_map_set_profiles(map, profile, flux)
        end if
        call sf_map_set_boundary(map, boundary, 0, ok)
        allocate (map%current_target(map%nrad))
        do k = 1, map%nrad
            s = map%rho(k)**2
            map%current_target(k) = amperes*(1 + merge(change, 0.0_dp, parameter == 'current')) &
                *merge(1 - (1 - s)**(1 + peaking), s*(1 + peaking*(1 - s)), peaking > 1)
        end do
        call sf_map_centroid_axis(map, r0c, z0c)
        call sf_map_initial(map, r0c, z0c, ok)
        call again(map, ok)
        if (ok /= 0) error stop 'equilibrium'
    end function state

    subroutine again(map, status)
        type(sf_map_t), intent(inout) :: map
        integer, intent(out) :: status
        type(sf_map_report_t) :: report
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
