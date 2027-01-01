module milca_nested_solver
    !! Nested equilibrium on the spline-Fourier map in fixed or free boundary, from a
    !! start map to the solved state (docs/spline-fourier-map.md). The coil field, the
    !! profiles in the map and nested_options_t are the only inputs. A failure returns
    !! status /= SF_OK and, if no state is worth keeping, a message.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_smooth, only: sf_smooth_solve
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_profiles, &
        sf_map_set_adiabatic, sf_map_inertia, &
        sf_map_initial, sf_map_solve, sf_map_report_t, sf_map_point, &
        sf_map_energy, sf_map_eliminate_lambda, sf_map_centroid_axis, sf_map_fold_check, &
        sf_map_free_boundary, sf_map_wave, sf_relaxed_status, SF_OK, SF_FOLDED, SF_R, SF_Z, &
        SF_NOT_CONVERGED, SF_BAD_INPUT, SF_NO_MINIMUM
    use milca_spline_fourier_trust, only: sf_trust_solve, sf_slice_boundary, sf_trust_tangent, sf_trust_problem_t, &
        sf_trust_init
    use milca_spline_fourier_free_boundary, only: sf_external_field_t, sf_vacuum_t, &
        sf_vacuum_init, sf_vacuum_circulation
    use milca_spline_fourier_start, only: sf_map_resized, sf_map_prolong
    use milca_flux_surface_boundary, only: flux_surface_boundary, flux_surface_report_t, &
        flux_surface_toroidal_flux, flux_surface_resample, FS_OK
    use fortopt_trust_region, only: trust_region_options_t, trust_region_result_t, TR_CONVERGED
    implicit none
    private
    public :: nested_options_t, nested_fixed_boundary, nested_smooth
    public :: nested_free_boundary, nested_flux_surface, nested_slice_start, nested_vacuum, nested_resized
    public :: nested_newton_estimate, nested_unfold, nested_reference, nested_ladder

    real(dp), parameter :: pi = acos(-1.0_dp)

    type :: nested_options_t
        !> Gradient relative to that of the first fixed-boundary start.
        real(dp) :: tolerance = 1e-8_dp
        integer :: max_iterations = 200
        !> Print the solves, and every iteration of theirs.
        logical :: progress = .false., verbose = .false.
        !> Free boundary by one trust region on the energy, else by the Levenberg Newton
        !> with relaxation.
        logical :: trust = .false.
        !> Trust region with the boundary angle of least spectral width.
        logical :: slice = .false.
        !> Trust region at finite pressure: minimum at zero pressure first.
        logical :: continuation = .true.
        !> Plasma current of the free boundary as an unknown of the Newton.
        logical :: bordered = .true.
        !> Poloidal modes of the first of the free-boundary levels, 0: one level.
        integer :: mpol_start = 6
        !> Angular grid of the levels, 0: from their modes.
        integer :: angular_points(2) = 0
        !> Exterior field by the boundary integral equation on nystrom_grid (0: default),
        !> else by point sources on the boundary with its m > 0 modes scaled by alpha,
        !> sources (0: from their distance), refined until the relative Neumann misfit
        !> is within misfit (0: once).
        logical :: nystrom = .true.
        integer :: nystrom_grid(2) = 0, sources(2) = 0
        real(dp) :: alpha = 0.6_dp, misfit = 0
        !> Newton steps per exterior stiffness.
        integer :: stiffness_every = 1
        !> Displacement modes of the flux-surface closure, 0: from the map.
        integer :: surface_modes(2) = 0
    end type nested_options_t
contains

    subroutine nested_fixed_boundary(map, options, report, status, gradient_scale)
        !! gradient_scale: that of an earlier start, for a map near its solution. With
        !! interfaces by the trust region: across a resonance field-line bending almost
        !! vanishes, and the Newton stops where the energy no longer resolves its steps, at
        !! a gradient too large for that stiffness.
        type(sf_map_t), intent(inout) :: map
        type(nested_options_t), intent(in) :: options
        type(sf_map_report_t), intent(inout) :: report
        integer, intent(out) :: status
        real(dp), intent(in), optional :: gradient_scale
        real(dp) :: scale
        integer :: zero, local
        if (size(map%interfaces) > 0) then
            scale = -1
            if (present(gradient_scale)) scale = gradient_scale
            call nested_trust_solve(map, options, options%tolerance, scale, report, status)
            if (status /= SF_OK) return
            ! the Hessian of the map alone lacks the relaxed regions
            if (any(map%relaxed)) return
            call sf_map_inertia(map, report%negative, zero, report%inertia_reliable, local)
            if (local == SF_OK .and. report%negative > 0) status = SF_NO_MINIMUM
        else if (present(gradient_scale)) then
            call sf_map_solve(map, options%tolerance, options%max_iterations, report, status, &
                verbose=options%verbose, gradient_scale=gradient_scale)
        else
            call sf_map_solve(map, options%tolerance, options%max_iterations, report, status, &
                verbose=options%verbose)
        end if
    end subroutine

    subroutine nested_trust_solve(map, options, tolerance, gradient_scale, report, status, vac)
        !! One trust region on W - W_v at the held circulation or, without vac, on W at
        !! the fixed boundary, to |g| <= tolerance gradient_scale. A negative scale asks
        !! for the gradient of the start.
        type(sf_map_t), intent(inout) :: map
        type(nested_options_t), intent(in) :: options
        real(dp), intent(in) :: tolerance, gradient_scale
        type(sf_map_report_t), intent(inout) :: report
        integer, intent(out) :: status
        type(sf_vacuum_t), intent(inout), optional :: vac
        type(trust_region_options_t) :: opt
        type(trust_region_result_t) :: res
        real(dp), allocatable :: g(:, :, :)
        real(dp) :: energy
        opt%gradient_tolerance = tolerance*gradient_scale
        if (gradient_scale < 0) then
            call sf_map_eliminate_lambda(map, status)
            if (status /= SF_OK) return
            allocate (g(map%nbasis, map%nmode, 3))
            call sf_map_energy(map, energy, status, gradient=g)
            if (status /= SF_OK) return
            report%initial_gradient = norm2(g)
            opt%gradient_tolerance = tolerance*norm2(g)
        else
            report%initial_gradient = gradient_scale
        end if
        opt%relative_tolerance = 0
        ! m iota - n is small beside a sheet: a resonant harmonic is soft there, and its
        ! amplitude is far from zero when the gradient is small
        opt%step_tolerance = 1.0e-10_dp
        opt%max_iterations = options%max_iterations
        opt%verbose = options%verbose
        if (present(vac)) then
            call sf_trust_solve(map, vac, opt, res, status, slice=options%slice)
        else
            call sf_trust_solve(map, options=opt, result=res, status=status, near=gradient_scale > 0)
        end if
        if (status /= SF_OK) return
        status = merge(SF_OK, SF_NOT_CONVERGED, res%status == TR_CONVERGED)
        report%iterations = res%iterations
        report%gradient = res%gradient_norm
        report%factorizations = res%factorizations
        if (options%verbose) print '(5(a,i0))', 'trust region: status ', res%status, &
            ', iterations ', res%iterations, ', evaluations ', res%evaluations, ', gradients ', &
            res%gradients, ', rejected ', res%rejected
    end subroutine

    subroutine nested_ladder(map, options, gradient_scale)
        !! map, a cold start in fixed boundary, from the equilibria of poorer spaces, each
        !! started from the one before: far from the solution a step is as good on few
        !! elements and harmonics and far cheaper. gradient_scale: that of the cold start. If a
        !! level fails, map is unchanged and gradient_scale negative.
        type(sf_map_t), intent(inout) :: map
        type(nested_options_t), intent(in) :: options
        real(dp), intent(out) :: gradient_scale
        integer, parameter :: levels = 6, fewest = 8
        real(dp), parameter :: rough = 1e-4_dp
        type(sf_map_t) :: level(0:levels), state
        type(nested_options_t) :: local
        type(sf_map_report_t) :: report
        real(dp), allocatable :: g(:, :, :)
        real(dp) :: energy, scale, bound
        logical :: folded
        integer :: k, last, status
        gradient_scale = -1
        last = 0
        level(0) = map
        do k = 1, levels
            if (level(k - 1)%elements <= fewest) exit
            call sf_map_resized(level(k - 1), .false., level(k), status)
            if (status /= SF_OK) call sf_map_resized(level(k - 1), .false., level(k), status, &
                harmonics=.false.)
            if (status /= SF_OK) exit
            call sf_map_fold_check(level(k), folded, bound)
            if (folded) exit
            last = k
        end do
        if (last == 0) return
        state = map
        call sf_map_eliminate_lambda(state, status)
        if (status /= SF_OK) return
        allocate (g(map%nbasis, map%nmode, 3))
        call sf_map_energy(state, energy, status, gradient=g)
        if (status /= SF_OK) return
        local = options
        local%tolerance = max(options%tolerance, rough)
        scale = -1
        do k = last, 1, -1
            if (scale < 0) then
                call nested_fixed_boundary(level(k), local, report, status)
            else
                call nested_fixed_boundary(level(k), local, report, status, scale)
            end if
            if (options%progress) print '(4(a,i0))', 'spline_fourier ladder: elements ', &
                level(k)%elements, ', map_mpol ', level(k)%mpol, ', status ', status, &
                ', iterations ', report%iterations
            if (status /= SF_OK) return
            if (scale < 0) scale = report%initial_gradient
            call sf_map_prolong(level(k), level(k - 1), status)
            if (status /= SF_OK) return
            call sf_map_fold_check(level(k - 1), folded, bound)
            if (folded) return
        end do
        map = level(0)
        gradient_scale = norm2(g)
    end subroutine

    subroutine nested_reference(coarse, map, options, report, status)
        !! Solves coarse, a start with the spline lambda on few elements, and starts map there with
        !! that lambda as its reference. The free angle is stiff on few elements, and on map the
        !! harmonic lambda leaves no freedom in it (docs/spline-fourier-map.md#reference-angle).
        type(sf_map_t), intent(inout) :: coarse, map
        type(nested_options_t), intent(in) :: options
        type(sf_map_report_t), intent(inout) :: report
        integer, intent(out) :: status
        type(sf_map_t) :: start
        real(dp) :: bound
        logical :: folded
        call sf_map_solve(coarse, options%tolerance, options%max_iterations, report, &
            status, verbose=options%verbose)
        if (options%progress) print '(a,i0,a,i0,a,i0,a,es22.15)', 'spline_fourier angle: elements ', &
            coarse%elements, ', status ', status, ', iterations ', report%iterations, ', W ', report%energy
        if (status /= SF_OK) return
        start = map
        call sf_map_prolong(coarse, start, status)
        if (status /= SF_OK) return
        call sf_map_fold_check(start, folded, bound)
        status = merge(SF_FOLDED, SF_OK, folded)
        if (.not. folded) map = start
    end subroutine

    subroutine nested_smooth(map, start, options, report, status)
        !! The minimum with the harmonics start(1), start(2), then two more of each per level
        !! up to those of map with the soft modes held (sf_smooth_solve).
        type(sf_map_t), intent(inout) :: map
        integer, intent(in) :: start(2)
        type(nested_options_t), intent(in) :: options
        type(sf_map_report_t), intent(inout) :: report
        integer, intent(out) :: status
        type(sf_map_t) :: level, last
        integer, allocatable :: mode(:), old(:)
        integer :: k, modes(2), top(2)
        top = [map%mpol, map%ntor]
        modes = min(start, top)
        call with_modes(map, modes, options, level, mode, status)
        if (status /= SF_OK) return
        call nested_fixed_boundary(level, options, report, status)
        do while (status == SF_OK .and. any(modes < top))
            last = level; old = mode
            modes = min(modes + 2, top)
            call with_modes(map, modes, options, level, mode, status)
            if (status /= SF_OK) return
            level%y(:level%nbasis - 1, :, :) = 0
            do k = 1, level%nmode
                if (any(old == mode(k))) level%y(:, k, :) = last%y(:, findloc(old, mode(k), 1), :)
            end do
            if (allocated(last%current_target)) level%chip = last%chip
            call sf_smooth_solve(level, options%tolerance, options%max_iterations, report, status, &
                options%verbose)
            if (options%progress) print '(4(a,i0),a,es9.2,a,i0)', 'spline_fourier smooth: map_mpol ', &
                modes(1), ', map_ntor ', modes(2), ', status ', status, ', held modes ', &
                report%held, ', force on them ', report%held_force, ', negative directions ', &
                report%negative
        end do
        if (status == SF_OK) map = level
    end subroutine

    subroutine with_modes(map, modes, options, part, mode, status)
        !! part: map with the harmonics modes(1), modes(2) only, mode their numbers in map
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: modes(2)
        type(nested_options_t), intent(in) :: options
        type(sf_map_t), intent(out) :: part
        integer, allocatable, intent(out) :: mode(:)
        integer, intent(out) :: status
        integer :: k
        call sf_map_init(part, map%nfp, modes(1), modes(2), map%elements, map%degree, &
            options%angular_points(1), options%angular_points(2), 0, status, &
            harmonic=map%harmonic, asymmetric=map%asymmetric, interfaces=map%interfaces, &
            halvings=map%halvings, relaxed=map%relaxed, packing=map%packing)
        if (status /= SF_OK) return
        call sf_map_set_profiles(part, map%profile, map%phiedge, map%hot)
        if (map%gamma > 0) then
            if (allocated(map%mass_profile)) then
                call sf_map_set_adiabatic(part, map%gamma, map%mass_profile, status)
                if (status /= SF_OK) return
            else
                part%gamma = map%gamma; part%mass = map%mass
            end if
        end if
        if (allocated(map%current_target)) part%current_target = map%current_target
        mode = [(findloc(map%m == part%m(k) .and. map%n == part%n(k) .and. &
            map%odd == part%odd(k), .true., 1), k=1, part%nmode)]
        part%y = map%y(:, mode, :)
        if (allocated(map%reference)) part%reference = map%reference(:, mode)
    end subroutine

    subroutine nested_unfold(map, turns, asymmetric, whole, status)
        !! whole: the state of map in free boundary on turns of its field periods, without
        !! stellarator symmetry if asymmetric, on the same points. It solves the same discrete
        !! equations, now open to displacements with the lower symmetry.
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: turns
        logical, intent(in) :: asymmetric
        type(sf_map_t), intent(out) :: whole
        integer, intent(out) :: status
        integer :: k, at
        status = SF_BAD_INPUT
        if (turns < 1 .or. mod(map%nfp, turns) /= 0 .or. allocated(map%curve)) return
        call sf_map_init(whole, map%nfp/turns, map%mpol, turns*map%ntor, map%elements, map%degree, &
            map%ntheta, turns*map%nphi, map%ngauss, status, harmonic=map%harmonic, &
            asymmetric=asymmetric .or. map%asymmetric, interfaces=map%interfaces, &
                halvings=map%halvings, relaxed=map%relaxed, packing=map%packing)
        if (status /= SF_OK) return
        call sf_map_set_profiles(whole, map%profile, map%phiedge, map%hot)
        if (map%gamma > 0) then
            if (allocated(map%mass_profile)) then
                call sf_map_set_adiabatic(whole, map%gamma, map%mass_profile, status)
                if (status /= SF_OK) return
            else
                whole%gamma = map%gamma; whole%mass = map%mass
            end if
        end if
        whole%chip = map%chip
        if (allocated(map%current_target)) whole%current_target = map%current_target
        if (allocated(map%reference)) allocate (whole%reference(whole%nbasis, whole%nmode), source=0.0_dp)
        do k = 1, map%nmode
            at = findloc(whole%m == map%m(k) .and. whole%n == turns*map%n(k) .and. &
                whole%odd == map%odd(k), .true., 1)
            whole%y(:, at, :) = map%y(:, k, :)
            if (allocated(map%reference)) whole%reference(:, at) = map%reference(:, k)
        end do
        call sf_map_free_boundary(whole)
    end subroutine

    recursive subroutine nested_free_boundary(map, coils, options, report, status, message, vac, &
            circulation)
        !! From the solution at the boundary of map: the coil field coils, the plasma
        !! current on a filament along the start axis and the boundary slot free, closed by
        !! pressure balance. circulation = mu0 I of a prescribed current with iota
        !! eliminated (map%current_target), else that of the solution. vac returns the
        !! exterior.
        type(sf_map_t), intent(inout) :: map
        class(sf_external_field_t), intent(in) :: coils
        type(nested_options_t), intent(in) :: options
        type(sf_map_report_t), intent(inout) :: report
        integer, intent(out) :: status
        character(*), intent(out) :: message
        type(sf_vacuum_t), intent(out) :: vac
        real(dp), intent(in), optional :: circulation
        type(sf_map_report_t) :: inner
        integer :: pass, local
        logical :: warm
        message = ''
        warm = options%mpol_start > 0 .and. map%mpol > options%mpol_start
        if (warm) then
            call start_coarse(map, coils, options, report, message)
            status = SF_NOT_CONVERGED
            if (len_trim(message) > 0) return
            ! the interior at the coarse boundary, the higher modes included
            call nested_fixed_boundary(map, options, inner, local, &
                report%initial_gradient)
        end if
        ! with misfit, the sources are refined on the solved boundary and the solve
        ! repeated until its misfit is within it
        do pass = 1, 3
            call nested_vacuum(map, coils, options, vac, status, message)
            if (status /= SF_OK) return
            call sf_map_free_boundary(map)
            call match_circulation(map, options, warm, report, status, message, vac, circulation)
            if (len_trim(message) > 0) return
            if (options%progress) print '(a,es10.3,a,i0,a,es10.3)', &
                'spline_fourier free boundary: Neumann fit residual ', vac%fit_residual, &
                ', sources ', size(vac%ys, 2), ', stiffness asymmetry ', vac%asymmetry
            if (status == SF_FOLDED) then
                message = 'spline_fourier: the free-boundary map folds'
                return
            end if
            if (.not. options%misfit > 0 .or. vac%fit_residual <= options%misfit) exit
        end do
        if (status /= SF_OK) message = 'spline_fourier: the free boundary did not converge'
    end subroutine

    subroutine match_circulation(map, options, warm, report, status, message, vac, circulation)
        !! Solves at a held plasma current, then the next current by secant steps on that of
        !! the solution, until they agree to the tolerance.
        type(sf_map_t), intent(inout) :: map
        type(nested_options_t), intent(in) :: options
        logical, intent(in) :: warm
        type(sf_map_report_t), intent(inout) :: report
        integer, intent(out) :: status
        character(*), intent(out) :: message
        type(sf_vacuum_t), intent(inout) :: vac
        real(dp), intent(in), optional :: circulation
        real(dp) :: old, new, misfit, before, misfit_before, tol, scale, gscale
        logical :: has_pressure
        integer :: k, local
        message = ''; misfit = 0; misfit_before = 0; before = 0
        vac%hold_circulation = .true.
        call sf_vacuum_circulation(map, vac%circulation, local, scale)
        if (present(circulation)) vac%circulation = circulation
        ! the circulation as a Newton unknown (bordered system) instead of
        ! secant passes, each a Newton solve of its own
        vac%bordered = options%bordered .and. .not. options%trust
        vac%circulation_scale = max(tiny(1.0_dp), scale)
        gscale = report%initial_gradient
        tol = options%tolerance
        has_pressure = any(abs(map%pres) > 0)
        ! the mass profile exists only with an adiabatic exponent
        if (map%gamma > 0) has_pressure = has_pressure .or. any(abs(map%mass) > 0)
        do k = 1, 30
            ! the next secant step moves the state by about the current misfit,
            ! so a tighter gradient is wasted
            if (k > 1) tol = max(options%tolerance, 1e-2_dp*abs(misfit/scale))
            if (options%trust) then
                if (k == 1 .and. options%continuation .and. has_pressure) then
                    call follow_pressure(map, options, gscale, report, status, message, vac)
                    if (len_trim(message) > 0) return
                else
                    call nested_trust_solve(map, options, tol, gscale, report, status, vac)
                end if
            else if (k == 1) then
                status = SF_NOT_CONVERGED
                ! from the coarse free boundary plain Newton takes 7 steps at mpol 10
                ! instead of 16 relaxed ones, but stalls on some decks: 8 steps, else the
                ! relaxation
                if (warm) call sf_map_solve(map, options%tolerance, 8, report, status, &
                    verbose=options%verbose, boundary=vac, gradient_scale=gscale)
                if (status /= SF_OK) then
                    gscale = report%initial_gradient
                    call relaxed_solve(map, options, gscale, report, status, vac)
                end if
            else
                call sf_map_solve(map, tol, options%max_iterations, report, status, &
                    verbose=options%verbose, boundary=vac, gradient_scale=gscale)
            end if
            old = vac%circulation
            call sf_vacuum_circulation(map, new, local)
            misfit = new - old
            if (options%progress) call print_step(report, status, vac, new, misfit/scale)
            if (status /= SF_OK .and. status /= SF_NOT_CONVERGED) return
            if (allocated(map%current_target)) return
            if (abs(misfit) <= options%tolerance*scale .and. tol <= options%tolerance) return
            if (k == 1 .or. .not. abs(misfit - misfit_before) > 0) then
                vac%circulation = new
            else
                vac%circulation = old - misfit*(old - before)/(misfit - misfit_before)
            end if
            before = old; misfit_before = misfit
        end do
    end subroutine

    subroutine print_step(report, status, vac, circulation, change)
        type(sf_map_report_t), intent(in) :: report
        integer, intent(in) :: status
        type(sf_vacuum_t), intent(in) :: vac
        real(dp), intent(in) :: circulation, change
        print '(3(a,i0),a,f9.2,a,es20.12,es10.2)', 'spline_fourier free boundary: status ', &
            status, ', Newton ', report%iterations, ', vacuum fits ', vac%solves, &
            ', vacuum s ', vac%field_seconds, ', circulation T m ', circulation, change
        if (report%boundary_step > 0) print '(3(a,es10.3))', &
            'spline_fourier free boundary: last Newton correction of the boundary (m) ', &
            report%boundary_step, ', Levenberg shift ', report%boundary_step_damping, &
            ', h ', nested_newton_estimate(report)
    end subroutine

    pure real(dp) function nested_newton_estimate(report) result(h)
        !! Computed Kantorovich estimate 2 |dx_k|/|dx_(k-1)| of the last two boundary
        !! corrections, below 1/2 inside the region of quadratic convergence. -1: fewer
        !! than two full Newton steps in the last solve.
        type(sf_map_report_t), intent(in) :: report
        h = -1
        if (report%boundary_step_previous > 0 .and. .not. (report%boundary_step_damping > 0 &
            .or. report%boundary_step_previous_damping > 0)) &
            h = 2*report%boundary_step/report%boundary_step_previous
    end function

    recursive subroutine start_coarse(map, coils, options, report, message)
        !! A cold free-boundary start takes 12 Newton steps at mpol 6 and 44 at mpol 14 on
        !! the CTH-like deck, so the modes up to mpol - 4 are solved first and the remaining
        !! ones start from the fixed-boundary state.
        type(sf_map_t), intent(inout) :: map
        class(sf_external_field_t), intent(in) :: coils
        type(nested_options_t), intent(in) :: options
        type(sf_map_report_t), intent(inout) :: report
        character(*), intent(out) :: message
        type(sf_map_t) :: coarse
        type(sf_vacuum_t) :: vac
        integer :: status
        integer, allocatable :: mode(:)
        message = ''
        call with_modes(map, [max(options%mpol_start, map%mpol - 4), map%ntor], options, coarse, &
            mode, status)
        if (status /= SF_OK) return
        call nested_free_boundary(coarse, coils, options, report, status, message, vac)
        map%y(:, mode, :) = coarse%y
    end subroutine

    subroutine follow_pressure(map, options, gradient_scale, report, status, message, vac)
        !! The energy minimum at zero pressure from the start, then the pressure scale lambda
        !! from 0 to 1: the predictor y + dlambda dy/dlambda with the exact tangent
        !! (sf_trust_tangent), the trust region at the new pressure as corrector, to 1e-6 of
        !! the gradient scale before the last step. dlambda starts at 1/4, doubles after a
        !! corrector of at most 8 steps (up to 1/2) and halves after a failed one. A state
        !! whose Hessian is not positive definite on the slice ends the continuation: no
        !! minimum is left to follow, and the state keeps its pressure scale.
        type(sf_map_t), intent(inout) :: map
        type(nested_options_t), intent(in) :: options
        real(dp), intent(in) :: gradient_scale
        type(sf_map_report_t), intent(inout) :: report
        integer, intent(out) :: status
        character(*), intent(out) :: message
        type(sf_vacuum_t), intent(inout) :: vac
        type(sf_map_report_t) :: stage
        real(dp), allocatable :: p1(:), y0(:, :, :), dy(:, :, :)
        real(dp) :: lam, dlam, next, bound
        integer :: local, steps
        logical :: positive, folded
        message = ''
        if (map%gamma > 0) then
            p1 = map%mass
            map%mass = 0
        else
            p1 = map%pres
            map%pres = 0
        end if
        call nested_trust_solve(map, options, options%tolerance, gradient_scale, report, status, vac)
        steps = report%iterations
        if (options%progress) print '(a,i0,a,i0)', 'pressure continuation: lambda 0 status ', &
            status, ', trust steps ', report%iterations
        lam = 0; dlam = 0.25_dp
        do while (status == SF_OK .and. lam < 1)
            call sf_trust_tangent(map, p1, dy, positive, local, vac, slice=options%slice)
            if (local /= SF_OK) then
                status = local; message = 'pressure continuation: no tangent'
                return
            end if
            if (.not. positive) then
                if (options%progress) print '(a,f8.5,a)', 'pressure continuation: at lambda', lam, &
                    ' the Hessian is not positive definite on the slice: no minimum to follow,' &
                    //' the continuation stops'
                status = SF_NOT_CONVERGED
                exit
            end if
            y0 = map%y
            next = min(1.0_dp, lam + dlam)
            map%y(:, :, SF_R:SF_Z) = y0(:, :, SF_R:SF_Z) + (next - lam)*dy(:, :, SF_R:SF_Z)
            call sf_map_fold_check(map, folded, bound)
            if (folded) map%y = y0
            if (map%gamma > 0) then
                map%mass = next*p1
            else
                map%pres = next*p1
            end if
            call nested_trust_solve(map, options, merge(options%tolerance, &
                max(options%tolerance, 1e-6_dp), next >= 1), gradient_scale, stage, local, vac)
            steps = steps + stage%iterations
            if (options%progress) print '(a,f8.5,a,i0,a,i0,a,l2)', 'pressure continuation: lambda', &
                next, ' status ', local, ', trust steps ', stage%iterations, &
                ', predictor folded', folded
            if (local == SF_OK) then
                lam = next
                report%gradient = stage%gradient
                if (stage%iterations <= 8) dlam = min(0.5_dp, 2*dlam)
            else
                map%y = y0
                if (map%gamma > 0) then
                    map%mass = lam*p1
                else
                    map%pres = lam*p1
                end if
                dlam = dlam/2
                if (dlam < 1.0_dp/64) status = SF_NOT_CONVERGED
            end if
        end do
        report%iterations = steps
        if (lam < 1 .and. options%progress) print '(a,f8.5)', &
            'pressure continuation: ended at the pressure scale', lam
    end subroutine

    subroutine relaxed_solve(map, options, gradient_scale, report, status, vac)
        !! The first free-boundary solve from the fixed-boundary state: four free-boundary
        !! Newton steps, then the interior relaxed at the new boundary, until converged. The
        !! surfaces next to the boundary relabel with little curvature, and a free-boundary
        !! Newton step in these directions overshoots (95 damped steps on the CTH-like deck
        !! at L2, 32 with the relaxation). The gradient scale is that of the fixed-boundary
        !! start: relative to its own start, a free boundary that the fixed one nearly
        !! balances (Solov'ev, 1e-13) asks for 1e-23 and stalls.
        type(sf_map_t), intent(inout) :: map
        type(nested_options_t), intent(in) :: options
        real(dp), intent(in) :: gradient_scale
        type(sf_map_report_t), intent(inout) :: report
        integer, intent(out) :: status
        type(sf_vacuum_t), intent(inout) :: vac
        integer, parameter :: free_steps = 4
        logical, allocatable :: free(:, :, :)
        type(sf_map_report_t) :: inner
        integer :: cycle_, steps, local
        real(dp) :: last
        steps = 0; last = huge(1.0_dp); status = SF_NOT_CONVERGED
        do cycle_ = 1, max(1, options%max_iterations/free_steps)
            call sf_map_solve(map, options%tolerance, free_steps, report, status, &
                verbose=options%verbose, boundary=vac, gradient_scale=gradient_scale)
            steps = steps + report%iterations
            if (status /= SF_NOT_CONVERGED) exit
            if (report%gradient <= options%tolerance*gradient_scale) exit
            ! at the roundoff floor of the exterior force a cycle stops gaining
            if (report%at_floor .and. report%gradient <= sqrt(options%tolerance)*gradient_scale &
                .and. report%gradient > 0.5_dp*last) then
                status = SF_OK
                exit
            end if
            last = report%gradient
            free = map%fixed
            map%fixed(map%nbasis, :, SF_R:SF_Z) = .true.
            ! the free-boundary scale: an interior already relaxed to roundoff
            ! must not be driven 1e-10 below its own tiny gradient
            call nested_fixed_boundary(map, options, inner, local, gradient_scale)
            map%fixed = free
        end do
        ! only a solve that ran to its step limit carries a gradient; a failed
        ! one returns its status with an empty report
        status = sf_relaxed_status(status, report, options%tolerance, gradient_scale)
        report%iterations = steps
    end subroutine

    subroutine nested_vacuum(map, coils, options, vac, status, message)
        !! The exterior of the boundary of map in the coil field, with the plasma current on
        !! a filament along the axis.
        type(sf_map_t), intent(in) :: map
        class(sf_external_field_t), intent(in) :: coils
        type(nested_options_t), intent(in) :: options
        type(sf_vacuum_t), intent(out) :: vac
        integer, intent(out) :: status
        character(*), intent(out) :: message
        real(dp) :: axis(3, 64*map%nfp), x(3), b(3), jac, phi
        real(dp), allocatable :: g(:, :, :)
        integer :: k, ns(2), level
        message = ''
        do k = 1, size(axis, 2)
            phi = 2*pi*(k - 1)/size(axis, 2)
            call sf_map_point(map, 0.0_dp, 0.0_dp, phi, x, b, jac, status)
            axis(:, k) = [x(1)*cos(phi), x(1)*sin(phi), x(2)]
        end do
        ns = options%sources
        do level = 0, 8
            if (level > 0) then
                ns = [ceiling(1.5_dp*vac%nst), ceiling(1.5_dp*max(1, (vac%nb - 1)/2))]
                if (all(map%n == 0)) ns(2) = 0
            end if
            vac = sf_vacuum_t()
            if (ns(1) > 0) then
                call sf_vacuum_init(vac, map, coils, axis, status, alpha=options%alpha, nsource=ns)
            else
                call sf_vacuum_init(vac, map, coils, axis, status, alpha=options%alpha)
            end if
            if (status /= SF_OK) message = 'spline_fourier: free-boundary vacuum setup'
            if (status /= SF_OK) return
            vac%stiffness_every = max(1, options%stiffness_every)
            if (options%nystrom) then
                vac%nystrom = .true.; vac%nystrom_grid = options%nystrom_grid
                return
            end if
            if (.not. options%misfit > 0) return
            if (.not. allocated(g)) allocate (g(map%nbasis, map%nmode, map%nband))
            g = 0
            call vac%force(map, g, status)
            if (status /= SF_OK) message = 'spline_fourier: free-boundary vacuum fit'
            if (status /= SF_OK) return
            if (options%progress) print '(a,2i5,a,es10.3)', 'spline_fourier free boundary: sources ', &
                vac%nst, (vac%nb - 1)/2, ', Neumann misfit ', vac%fit_residual
            if (vac%fit_residual <= options%misfit) return
        end do
        status = SF_NOT_CONVERGED
        message = 'spline_fourier: the vacuum misfit is not reached with 8 refinements'
    end subroutine

    subroutine nested_flux_surface(map, coils, options, report, status, message, r, z, left)
        !! The boundary becomes the flux surface of the coil field that encloses the flux of
        !! map, in the slice angle of the trust region, then the interior is solved at it:
        !! the vacuum free boundary, or the start of the energy solve. The surface (r, z) and
        !! its distance from the boundary held by the map return for output.
        type(sf_map_t), intent(inout) :: map
        class(sf_external_field_t), intent(in) :: coils
        type(nested_options_t), intent(in) :: options
        type(sf_map_report_t), intent(inout) :: report
        integer, intent(out) :: status
        character(*), intent(out) :: message
        real(dp), allocatable, intent(out) :: r(:, :), z(:, :), left(:, :)
        type(flux_surface_report_t) :: closure
        real(dp) :: flux
        integer :: modes(2), nt, np, rung, mk, nk
        message = ''
        modes = surface_modes(map, options)
        ! the far start converges first on half the modes, where its many
        ! trust-region steps are cheap, and the full modes, whose dense QR
        ! costs ~ modes^3, take a few steps from there. A quarter first left
        ! the samples an angle that the slice transfer handled worse.
        do rung = 1, 0, -1
            mk = max(1, modes(1)/2**rung); nk = max(1, modes(2)/2**rung)
            nt = 4*mk; np = 4*nk
            if (rung == 1) then
                allocate (r(nt, np), z(nt, np))
                call sample_boundary(map, r, z)
                call flux_surface_toroidal_flux(coils, map%nfp, r, z, flux, status)
                if (status /= 0) then
                    message = 'flux_surface: the coil field fails inside the start boundary'
                    return
                end if
            else
                r = flux_surface_resample(r, nt, np); z = flux_surface_resample(z, nt, np)
            end if
            call flux_surface_boundary(coils, map%nfp, mk, nk, sign(map%phiedge, flux), r, z, closure)
            if (options%progress) print '(5(a,i0),a,es9.2,a,f7.2,a,f7.2,a)', &
                'flux-surface closure: modes ', mk, ', ', nk, ': status ', closure%status, &
                ', trust-region steps ', closure%iterations, ' (rejected ', closure%rejected, &
                '), last correction (m) ', closure%correction, ', ', closure%seconds, &
                ' s (Jacobians ', closure%jacobian_seconds, ' s)'
        end do
        if (options%progress) print '(a,es9.2,a,es9.2,a,es13.6)', &
            'flux-surface closure: rms B.n/|B| ', closure%normal_field_start, ' -> ', &
            closure%normal_field, ', toroidal flux (Wb) ', closure%flux
        status = SF_NOT_CONVERGED
        if (closure%status /= FS_OK) then
            message = 'flux_surface: the closure did not converge'
            return
        end if
        ! a truncated surface keeps 1e-4 to 2e-3, a local minimum away from any surface 5e-2
        if (closure%normal_field > 1.0e-2_dp) then
            message = 'flux_surface: the closure stops away from a flux surface, start nearer to it'
            return
        end if
        call nested_slice_start(map, options, report, status, message, r, z, left)
    end subroutine

    pure function surface_modes(map, options) result(modes)
        !! Displacement modes beyond the map's, on a grid that holds their products: with 16
        !! and 8 the HSX closure kept rms B.n/|B| = 1.7e-3 and missed the traced surface by
        !! 1.6 mm, with 24 and 16 1.4e-4 and 0.25 mm at the same cost. The slice transfer
        !! resolves the angle with about twice the map's poloidal modes, and with fewer it
        !! left several times the truncation of the map modes.
        type(sf_map_t), intent(in) :: map
        type(nested_options_t), intent(in) :: options
        integer :: modes(2)
        modes = [max(20, 2*map%mpol + 4), max(12, 2*map%ntor + 4)]
        if (all(options%surface_modes > 0)) modes = options%surface_modes
    end function

    subroutine nested_slice_start(map, options, report, status, message, r, z, left)
        !! The closed surface sampled as (r, z), or the boundary of map if they are not
        !! allocated, becomes the boundary in the slice angle of the trust region, and the
        !! interior is solved at it. The slice retraction alone relabels only the boundary,
        !! and the map folds where the angle is far from it.
        type(sf_map_t), intent(inout) :: map
        type(nested_options_t), intent(in) :: options
        type(sf_map_report_t), intent(inout) :: report
        integer, intent(out) :: status
        character(*), intent(out) :: message
        real(dp), allocatable, intent(inout) :: r(:, :), z(:, :)
        real(dp), allocatable, intent(out) :: left(:, :)
        message = ''
        if (.not. allocated(r)) call sample_boundary(map, r, z)
        call follow_slice(map, r, z, left, status, message)
        if (status /= SF_OK) return
        if (options%progress) print '(a,es9.2)', 'slice angle: largest normal distance of the' &
            //' start surface left out by the map modes (m) ', maxval(abs(left))
        ! same gradient scale as the solve at the first boundary
        call nested_fixed_boundary(map, options, report, status, &
            (report%initial_gradient))
        if (status /= SF_OK .and. options%progress) print '(a,i0)', &
            'spline_fourier: Newton status ', status
    end subroutine

    subroutine follow_slice(map, r, z, left, status, message)
        !! The boundary of map becomes the surface (r, z) in the slice angle, and the interior moves with it.
        type(sf_map_t), intent(inout) :: map
        real(dp), intent(in) :: r(:, :), z(:, :)
        real(dp), allocatable, intent(out) :: left(:, :)
        integer, intent(out) :: status
        character(*), intent(out) :: message
        real(dp), allocatable :: rc(:), zs(:)
        message = ''
        ! a sampled angle (the closure's ray angle) has a wide spectrum, the
        ! slice angle the narrowest the map can hold
        call sf_slice_boundary(map, r, z, rc, zs, left, status)
        if (status /= SF_OK) message = 'slice angle: none found on the start surface'
        if (status /= SF_OK) return
        call move_edge(map, rc, zs, status)
        if (status /= SF_OK) message = 'slice angle: initial map'
    end subroutine follow_slice

    subroutine move_edge(map, rc, zs, status)
        !! The boundary coefficients become rc, zs. The interior
        !! follows the boundary change with the rho^m map of
        !! sf_map_initial and starts again from the new boundary where that
        !! folds (CTH-like start 6 cm off).
        type(sf_map_t), intent(inout) :: map
        real(dp), intent(in) :: rc(:), zs(:)
        integer, intent(out) :: status
        type(sf_map_t) :: change
        real(dp) :: bound, axis_r(0:map%ntor), axis_z(0:map%ntor), other_r(0:map%ntor), &
            other_z(0:map%ntor)
        logical :: folded
        change = map
        change%y(map%nbasis, :, SF_R) = rc - map%y(map%nbasis, :, SF_R)
        change%y(map%nbasis, :, SF_Z) = zs - map%y(map%nbasis, :, SF_Z)
        axis_r = 0; axis_z = 0
        call sf_map_initial(change, axis_r, axis_z, status)
        if (status == SF_OK) then
            map%y(:, :, SF_R:SF_Z) = map%y(:, :, SF_R:SF_Z) + change%y(:, :, SF_R:SF_Z)
            call sf_map_fold_check(map, folded, bound)
            if (folded) then
                call sf_map_centroid_axis(map, axis_r, axis_z, other_r, other_z)
                call sf_map_initial(map, axis_r, axis_z, status, raxis_sin=other_r, &
                    zaxis_cos=other_z)
                if (status == SF_OK) call sf_map_fold_check(map, folded, bound)
                if (status == SF_OK .and. folded) call sf_map_initial(map, axis_r, axis_z, status, &
                    straight=.true., raxis_sin=other_r, zaxis_cos=other_z)
            end if
        end if
    end subroutine move_edge

    subroutine nested_resized(from, finer, options, map, status)
        !! The state from in a richer or a poorer space (sf_map_resized). Fewer harmonics move the slice angle of
        !! a free edge, and the interior has to follow it.
        type(sf_map_t), intent(in) :: from
        logical, intent(in) :: finer
        type(nested_options_t), intent(in) :: options
        type(sf_map_t), intent(out) :: map
        integer, intent(out) :: status
        real(dp), allocatable :: r(:, :), z(:, :), left(:, :)
        character(256) :: message
        ! the slice condition needs a free edge, not its field
        type(sf_vacuum_t), target :: unused
        type(sf_trust_problem_t) :: problem
        real(dp), allocatable :: x(:)
        call sf_map_resized(from, finer, map, status)
        if (status /= SF_OK .or. finer .or. .not. (options%trust .and. options%slice)) return
        if (all(map%fixed(map%nbasis, :, SF_R:SF_Z))) return
        ! the surface with all harmonics, of which the angle keeps as much as it can
        call sample_boundary(from, r, z)
        call follow_slice(map, r, z, left, status, message)
        if (status /= SF_OK) return
        ! the solver closes what the truncation leaves of the slice condition
        call sf_trust_init(problem, map, unused, x, status, slice=.true.)
        if (status /= SF_OK) return
        call problem%retract(x, status)
        associate (edge => problem%map%y(map%nbasis, :, :))
            if (status == SF_OK) call move_edge(map, edge(:, SF_R), edge(:, SF_Z), status)
        end associate
    end subroutine nested_resized

    subroutine sample_boundary(map, r, z)
        !! The boundary at theta_i = 2 pi (i - 1)/nt, phi_j = 2 pi (j - 1)/(nfp np).
        type(sf_map_t), intent(in) :: map
        real(dp), allocatable, intent(out) :: r(:, :), z(:, :)
        real(dp) :: theta, phi
        integer :: i, j, k
        allocate (r(4*max(20, 2*map%mpol + 4), 4*max(12, 2*map%ntor + 4)))
        allocate (z, mold=r)
        do j = 1, size(r, 2)
            phi = 2*pi*(j - 1)/(map%nfp*size(r, 2))
            do i = 1, size(r, 1)
                theta = 2*pi*(i - 1)/size(r, 1)
                r(i, j) = sum(map%y(map%nbasis, :, SF_R)*sf_map_wave(map, [(k, k=1, map%nmode)], &
                    SF_R, theta, phi))
                z(i, j) = sum(map%y(map%nbasis, :, SF_Z)*sf_map_wave(map, [(k, k=1, map%nmode)], &
                    SF_Z, theta, phi))
            end do
        end do
    end subroutine
end module milca_nested_solver
