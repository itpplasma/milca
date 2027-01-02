module milca_state_stability
    !! Growth rate of one family of ideal, wall or resistive modes, or the local ballooning limit, of
    !! a solved equilibrium, with its derivatives in the profiles, the edge and the flux, and
    !! the distance to the marginal point (docs/steady-plasma.md, "Stability of the state").
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_point, sf_map_set_profiles, SF_OK
    use milca_spline_fourier_free_boundary, only: sf_vacuum_t, sf_external_pullback
    use milca_spline_fourier_sensitivity, only: sf_linear_t, sf_data_t
    use milca_spline_fourier_flux, only: sf_flux, sf_flux_pullback
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_force_error
    use milca_ideal_flux_gradient, only: flux_gradient_t
    use milca_local_ballooning, only: ballooning_gradient
    use milca_flux_sfl, only: sfl_flux_t, sfl_flux_pullback
    use milca_stability_driver
    implicit none
    private
    public :: state_mode_t, state_margin_t, state_stability, state_margin, state_slope_t, state_slopes, &
        scaled_state, axis_means, MARGIN_PRESSURE, MARGIN_CURRENT

    integer, parameter :: MARGIN_PRESSURE = 1, MARGIN_CURRENT = 2

    !> Derivatives in the logarithm of a quantity with the others held: the pressure of both
    !! species, that of the anisotropic one, the enclosed current or, without a prescribed
    !! current, iota, the toroidal flux, the mass density, the resistivity and the conductance
    !! of the wall. Without bootstrap feedback: the current is that of the state.
    type :: state_slope_t
        real(dp) :: pressure = 0, hot = 0, current = 0, flux = 0, density = 0, &
            resistivity = 0, conductance = 0
        !> In the coefficients of mu0 p and iota (sf_data_t), the enclosed current [A] at the
        !! radial points of the map and, for a fixed boundary, R and Z of the edge (mode, 2)
        real(dp), allocatable :: pressure_profile(:), current_profile(:), edge(:, :)
        !> In the current [A] at a free edge, which the vacuum field takes besides current_profile
        real(dp) :: edge_current = 0
    end type state_slope_t

    type :: state_mode_t
        character(16) :: problem = ''
        !> Largest growth rate [1/s] and its frequency, 0 if stable. For ballooning modes
        !! sign(gamma^2) sqrt(|gamma^2|) of the most unstable surface, negative if stable.
        real(dp) :: rate = 0, frequency = 0
        !> Largest harmonic of the displacement and s of its resonance, -1 without one
        integer :: m = 0, n = 0
        real(dp) :: surface = -1
        !> Error of the force balance over the pressure gradient (vmec_force_error)
        real(dp) :: force_error = 0
        type(state_slope_t) :: slope
    end type state_mode_t

    type :: state_margin_t
        !> Factor of the pressure or the current at which the mode is marginal
        real(dp) :: factor = 1
        !> Change of the factor in the last step, an estimate of its error
        real(dp) :: change = huge(1.0_dp)
        !> Not marginal between 1 and factor
        logical :: open = .false.
        !> Derivatives of ln(factor)
        type(state_slope_t) :: slope
    end type state_margin_t

    abstract interface
        subroutine solve_state(map, status, vac)
            !! The equilibrium of map with its profiles and prescribed current, from its state. vac: exterior of a
            !! free boundary, on entry with the circulation mu0 I of the prescribed current
            import :: sf_map_t, sf_vacuum_t
            type(sf_map_t), intent(inout) :: map
            integer, intent(out) :: status
            type(sf_vacuum_t), intent(inout), optional :: vac
        end subroutine solve_state
    end interface

    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4e-7_dp*pi
    integer, parameter :: ns = 401 ! surfaces of the flux coordinates, as in the wout file
contains
    subroutine state_stability(map, input, mode, reason, vac, slopes, marginal)
        !! map: converged state. input: file with the namelist &stability of mhd_stability, without
        !! its entry equilibrium. The unknowns aligned with the field, whose basis depends on the
        !! equilibrium, are not used. vac: exterior of a free-boundary state at held current.
        !! slopes = F: the rate alone. marginal = T: without a resistive wall and passive coils, whose
        !! currents vanish with the growth rate. reason: empty on success. An input that mhd_stability rejects stops the program.
        type(sf_map_t), intent(in) :: map
        character(*), intent(in) :: input
        type(state_mode_t), intent(out) :: mode
        character(:), allocatable, intent(out) :: reason
        type(sf_vacuum_t), intent(inout), optional :: vac
        logical, intent(in), optional :: slopes, marginal
        type(flux_gradient_t) :: change
        type(sf_linear_t) :: linear
        real(dp) :: b0
        integer :: ok
        call prepare(map, input, b0, reason, marginal)
        if (len(reason) > 0) return
        call find_mode(map, b0, mode, reason)
        if (len(reason) > 0 .or. .not. abs(mode%rate) > 0) return
        if (present(slopes)) then
            if (.not. slopes) return
        end if
        if (map%gamma > 0) then
            reason = 'no derivatives for an adiabatic pressure (gamma > 0)'
            return
        end if
        call linear%init(map, ok, vac)
        if (ok /= 0) then
            reason = 'the equilibrium has no regular Hessian or no prescribed current'
            return
        end if
        call gradient_of(change, ok)
        if (ok == 0) call chain(linear, map, b0, change, mode%slope, ok, vac)
        if (ok /= 0) reason = 'derivative of the growth rate'
    end subroutine state_stability

    subroutine prepare(map, input, b0, reason, marginal)
        type(sf_map_t), intent(in) :: map
        character(*), intent(in) :: input
        real(dp), intent(out) :: b0
        character(:), allocatable, intent(out) :: reason
        logical, intent(in), optional :: marginal
        reason = ''
        call read_program_input(input)
        aligned = .false.
        if (present(marginal)) then
            if (marginal .and. max(wall_conductance, coil_resistance) > 0) then
                if (any(abs(feedback_gain) > 0)) reason = 'the currents of feedback coils do not vanish at the marginal point'
                wall = 0; wall_file = ''; wall_conductance = 0; wall_openings = 0
                coil_file = ''; coil_radius = 0; coil_resistance = 0
            end if
        end if
        if (.not. mass_density > 0) reason = 'mass_density [kg/m^3] is missing'
        if (problem == 'resistive' .and. .not. (resistivity > 0 .and. growth > 0)) &
            reason = 'resistivity [Ohm m] and growth [1/s], the rate to search next to, are missing'
        if (problem == 'ballooning' .and. .not. any(surfaces > 0)) reason = 'surfaces are missing'
        if (all(problem /= [character(16) :: 'ideal', 'resistive', 'ballooning'])) &
            reason = "problem must be 'ideal', 'resistive' or 'ballooning'"
        if (target < 0 .or. len_trim(sensor_file) > 0 .or. accuracy > 0) &
            reason = 'target, sensor_file and accuracy are entries of mhd_stability alone'
        if (problem == 'ballooning' .and. allocated(map%hot)) &
            reason = 'ballooning modes need an isotropic pressure'
        if (len(reason) > 0) return
        call axis_means(map, r0, b0)
        call device_units(b0)
    end subroutine prepare

    subroutine find_mode(map, b0, mode, reason)
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: b0
        type(state_mode_t), intent(out) :: mode
        character(:), allocatable, intent(out) :: reason
        type(vmec_flux_t) :: eq
        reason = ''; mode%problem = problem
        call sf_flux(map, ns, b0, eq, anisotropic=.true.)
        mode%force_error = vmec_force_error(eq)
        given = eq
        if (problem == 'ballooning') then
            call ballooning('')
            mode%surface = found_s
            mode%rate = sign(sqrt(abs(found_line%gamma2)), found_line%gamma2)*r0*unit_rate
        else
            if (problem == 'resistive') then
                call resistive_search()
                if (found_below < 0) reason = 'no resistive mode converged within 0.03 to 30' &
                    //' times growth, raise cells or change growth'
            else
                call family_study('')
            end if
            if (problem == 'ideal' .and. .not. wall_conductance > 0 .and. &
                .not. coil_resistance > 0) then
                if (found_mode%below > 0 .and. found_mode%status /= 0) &
                    reason = 'the fastest mode was not found'
                if (found_mode%below < 0) reason = 'the stability matrix was not factored'
            end if
            mode%rate = found_growth*unit_rate
            mode%frequency = aimag(found_rate)*unit_rate
            mode%m = found_mode%m_dom; mode%n = found_mode%n_dom
            if (found_mode%rho_res > 0) mode%surface = found_mode%rho_res**2
        end if
        deallocate (given)
    end subroutine find_mode

    subroutine resistive_search()
        ! The search converges next to a mode only, and one without a mode sees no rate above twice
        ! its start value. A state is stable if the search from ten times growth finds none either.
        real(dp), parameter :: factor(6) = [0.3_dp, 3.0_dp, 0.1_dp, 10.0_dp, 0.03_dp, 30.0_dp]
        real(dp) :: first
        integer :: k
        first = growth
        call family_study('')
        if (found_below == 0) then
            growth = 10*first
            call family_study('')
        end if
        if (found_below < 0) then
            do k = 1, size(factor)
                growth = factor(k)*first
                call family_study('')
                if (found_below > 0) exit
            end do
            if (found_below == 0) found_below = -1
        end if
        growth = first
    end subroutine resistive_search

    subroutine gradient_of(change, status)
        ! Derivatives of the rate [1/s] at points in the angles of the equilibrium
        type(flux_gradient_t), intent(out) :: change
        integer, intent(out) :: status
        if (problem == 'ballooning') then
            call ballooning_gradient(found_chart, sqrt(found_s), found_line, found_half, &
                points, 1.0_dp, change, status)
            if (status == 0) call scale_gradient(change, r0/(2*sqrt(abs(found_line%gamma2))))
        else
            call found_gradient(change, status)
        end if
        if (status /= 0) return
        call scale_gradient(change, unit_rate)
        select type (chart => found_chart)
        class is (sfl_flux_t)
            call sfl_flux_pullback(chart, change%at, change%point)
        end select
    end subroutine gradient_of

    subroutine chain(linear, map, b0, change, slope, status, vac)
        type(sf_linear_t), intent(inout) :: linear
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: b0
        type(flux_gradient_t), intent(in) :: change
        type(state_slope_t), intent(out) :: slope
        integer, intent(out) :: status
        type(sf_vacuum_t), intent(inout), optional :: vac
        type(sf_data_t) :: data
        integer :: k
        call sf_flux_pullback(linear, ns, b0, change, data, status)
        if (status /= 0) return
        call state_slopes(map, data, slope, status, vac)
        if (status /= 0) return
        slope%resistivity = change%resistivity; slope%conductance = change%conductance
        do k = 1, size(change%point)
            slope%density = slope%density + change%point(k)%density &
                *sum(density*change%at(1, k)**(2*[0, 1, 2, 3, 4, 5, 6, 7, 8]))
        end do
    end subroutine chain

    subroutine state_slopes(map, data, slope, status, vac)
        !! Derivatives in the logarithms and profiles from those in the data of map (sf_linear_t%adjoint)
        type(sf_map_t), intent(in) :: map
        type(sf_data_t), intent(in) :: data
        type(state_slope_t), intent(out) :: slope
        integer, intent(out) :: status
        type(sf_vacuum_t), intent(inout), optional :: vac
        real(dp), allocatable :: x(:, :), a(:, :), m(:, :, :)
        real(dp) :: circulation
        status = 0
        associate (p => map%profile)
            if (allocated(p%pressure_values)) then
                slope%pressure = dot_product(data%pressure, [p%pressure_values, p%pressure_slopes])
            else
                slope%pressure = dot_product(data%pressure, p%pressure)
            end if
            if (allocated(data%hot)) slope%hot = dot_product(data%hot, map%hot%profile)
            slope%pressure = slope%pressure + slope%hot
            if (allocated(map%current_target)) then
                slope%current = dot_product(data%current, map%current_target)
                slope%current_profile = data%current
            else if (allocated(p%iota_values)) then
                slope%current = dot_product(data%iota, [p%iota_values, p%iota_slopes])
                slope%current_profile = data%iota
            else
                slope%current = dot_product(data%iota, p%iota)
                slope%current_profile = data%iota
            end if
        end associate
        slope%pressure_profile = data%pressure
        slope%flux = data%phiedge*map%phiedge
        if (present(vac)) then
            ! The current of the plasma also fixes the circulation of the vacuum field.
            call sf_external_pullback(vac, map, data%edge, x, a, m, circulation, status)
            if (status /= 0) return
            slope%current = slope%current + circulation*vac%circulation
            slope%edge_current = circulation*mu0
        else
            slope%edge = data%edge
        end if
    end subroutine state_slopes

    subroutine state_margin(map, input, kind, solve, margin, reason, limit, accuracy, vac)
        !! Factor of the pressure or the prescribed current at fixed flux, edge or coils and shape of
        !! both profiles at which gamma^2 of the ideal mode is delta (v_A/r0)^2, the threshold of its
        !! input, or that of the ballooning modes vanishes. gamma^2 is followed by Newton steps with
        !! its derivative and bisection between a stable and an unstable state. The search ends at
        !! limit or within 2 % of a state without equilibrium, margin%open then. vac: exterior of a free boundary, that
        !! of the last state on return.
        type(sf_map_t), intent(in) :: map
        character(*), intent(in) :: input
        integer, intent(in) :: kind
        procedure(solve_state) :: solve
        type(state_margin_t), intent(out) :: margin
        character(:), allocatable, intent(out) :: reason
        real(dp), intent(in), optional :: limit, accuracy
        type(sf_vacuum_t), intent(inout), optional :: vac
        integer, parameter :: steps = 40
        type(sf_map_t) :: now, solved
        type(state_mode_t) :: mode
        type(state_slope_t) :: edge
        real(dp) :: barrier, edge_rate, x, last, next, stable, unstable, square, rise, root, before, tolerance, circulation
        logical :: has_stable, has_unstable, followed
        integer :: step, ok
        last = log(4.0_dp); tolerance = 3e-4_dp
        if (present(limit)) last = log(limit)
        if (present(accuracy)) tolerance = accuracy
        x = 0; before = huge(1.0_dp); has_stable = .false.; has_unstable = .false.
        stable = 0; unstable = 0; edge_rate = 0; barrier = huge(1.0_dp)
        now = map
        if (present(vac)) circulation = vac%circulation
        do step = 1, steps
            if (step > 1) then
                call scaled_state(map, merge(exp(x), 1.0_dp, kind == MARGIN_PRESSURE), &
                    merge(exp(x), 1.0_dp, kind == MARGIN_CURRENT), now)
                if (present(vac)) vac%circulation = merge(exp(x), 1.0_dp, kind == MARGIN_CURRENT)*circulation
                call solve(now, ok, vac)
                if (ok /= SF_OK) then
                    ! no equilibrium: the margin is not below the last stable state
                    if (.not. has_stable .or. has_unstable) then
                        reason = 'no equilibrium on the way to the marginal point'
                        return
                    end if
                    reason = ''
                    if (abs(x - stable) < 0.02_dp) then
                        margin%open = .true.; margin%factor = exp(stable)
                        return
                    end if
                    ! Too far for a start from the last state
                    barrier = x; x = (x + stable)/2; now = solved
                    cycle
                end if
            end if
            solved = now
            call state_stability(now, input, mode, reason, vac, marginal=.true.)
            if (len(reason) > 0) return
            if (problem == 'resistive') then
                reason = 'a margin needs an ideal mode or ballooning modes'
                return
            end if
            ! square = gamma^2 and its derivative in x, for ballooning on both sides of the margin.
            ! An ideal mode is counted as unstable above the threshold delta only.
            square = mode%rate*abs(mode%rate)
            if (problem == 'ideal') square = square - delta*unit_rate**2
            if (problem == 'ideal' .and. mode%rate > 0) then
                ! The threshold delta B_0^2/(mu0 rho R_0^2) moves with the field and the density
                mode%slope%flux = mode%slope%flux - delta*unit_rate**2/mode%rate
                mode%slope%density = mode%slope%density + delta*unit_rate**2/(2*mode%rate)
            end if
            rise = 2*abs(mode%rate)*merge(mode%slope%pressure, mode%slope%current, &
                kind == MARGIN_PRESSURE)
            followed = abs(mode%rate) > 0
            if (mode%rate > 0) then
                unstable = x; has_unstable = .true.
                edge = mode%slope; edge_rate = 0
                if (abs(rise) > 0) edge_rate = abs(mode%rate)/rise
            else
                stable = x; has_stable = .true.
            end if
            if (followed .and. abs(rise) > 0) then
                root = x - square/rise
                if (abs(root - before) < tolerance .and. abs(root - x) < 10*tolerance) then
                    margin%factor = exp(root); margin%change = abs(exp(root) - exp(before))
                    margin%slope = mode%slope
                    call scale_slope(margin%slope, -2*abs(mode%rate)/rise)
                    return
                end if
                before = root
            else
                root = merge(x, x + 0.2_dp, has_unstable)
            end if
            next = root
            if (has_stable .and. has_unstable) then
                if ((next - stable)*(next - unstable) >= 0) next = (stable + unstable)/2
                ! Just inside the unstable side, where the mode can be followed
                if (.not. followed .or. next == root) next = next + 0.1_dp*tolerance &
                    *sign(1.0_dp, unstable - stable)
                if ((next - stable)*(next - unstable) >= 0) next = (stable + unstable)/2
                if (abs(unstable - stable) < tolerance) then
                    margin%factor = exp((stable + unstable)/2)
                    margin%change = abs(exp(unstable) - exp(stable))
                    ! The unstable side is closer to the margin than the accuracy
                    margin%slope = edge
                    call scale_slope(margin%slope, -2*edge_rate)
                    if (.not. abs(edge_rate) > 0) reason = 'marginal point bracketed without derivatives'
                    return
                end if
            end if
            x = max(min(next, x + 0.4_dp), x - 0.4_dp)
            if (barrier < huge(1.0_dp) .and. .not. has_unstable) then
                if (abs(stable - barrier) < 0.02_dp) then
                    margin%open = .true.; margin%factor = exp(stable)
                    return
                end if
                if ((x - barrier)*(stable - barrier) <= 0) x = (stable + barrier)/2
            end if
            if (x > last .or. x < -last) then
                margin%open = .true.; margin%factor = exp(merge(stable, unstable, has_stable))
                return
            end if
        end do
        reason = 'the marginal point was not found'
    end subroutine state_margin

    subroutine scaled_state(map, pressure, current, now)
        !! Profiles of map with the pressures times pressure and the prescribed current, or iota without
        !! one, times current. now keeps its state as the start of the next solve
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: pressure, current
        type(sf_map_t), intent(inout) :: now
        associate (p => now%profile, from => map%profile)
            if (allocated(from%pressure_values)) then
                call p%set_hermite_pressure(from%pressure_knots, pressure*from%pressure_values, &
                    pressure*from%pressure_slopes)
            else
                p%pressure = pressure*from%pressure
            end if
            now%pres = pressure*map%pres
            if (allocated(map%hot)) then
                now%hot%profile = pressure*map%hot%profile
                now%hot_pres = pressure*map%hot_pres
            end if
            ! The solver finds the iota of a prescribed current
            if (allocated(map%current_target)) then
                now%current_target = current*map%current_target
                return
            end if
            if (allocated(from%iota_values)) then
                call p%set_hermite_iota(from%iota_knots, current*from%iota_values, &
                    current*from%iota_slopes)
            else
                p%iota = current*from%iota
            end if
        end associate
        now%chip = current*map%chip
    end subroutine scaled_state

    subroutine scale_slope(slope, factor)
        type(state_slope_t), intent(inout) :: slope
        real(dp), intent(in) :: factor
        slope%pressure = factor*slope%pressure; slope%hot = factor*slope%hot
        slope%current = factor*slope%current; slope%flux = factor*slope%flux
        slope%density = factor*slope%density
        slope%resistivity = factor*slope%resistivity; slope%conductance = factor*slope%conductance
        slope%pressure_profile = factor*slope%pressure_profile
        slope%current_profile = factor*slope%current_profile
        if (allocated(slope%edge)) slope%edge = factor*slope%edge
    end subroutine scale_slope

    subroutine axis_means(map, major, b0)
        !! Major radius [m] and field [T], means along the axis
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: major, b0
        integer, parameter :: planes = 64
        real(dp) :: b(3), at(3), jac
        integer :: k, ok
        major = 0; b0 = 0
        do k = 0, planes - 1
            call sf_map_point(map, 1e-3_dp, 0.0_dp, 2*pi*k/(planes*map%nfp), at, b, jac, ok)
            major = major + at(1)/planes; b0 = b0 + norm2(b)/planes
        end do
    end subroutine axis_means
end module milca_state_stability
