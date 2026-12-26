module milca_nested_error
    !! Error band of a solved spline-Fourier equilibrium (docs/spline-fourier-map.md#error-bands).
    !! Of three equilibria u0, u1, u2 in successively richer spaces, one of them the given one, the
    !! last is the best. If a refinement reduces the error at least by a factor q < 1, then
    !!     ||u - u2|| <= q/(1 - q) ||u2 - u1||.
    !! q is the measured ratio of the last two distances, so the band is an estimate. Elements and
    !! harmonics change together: added harmonics need finer elements, and bands of separate
    !! refinements miss that. The two poorer spaces cost least and come first, richer ones follow
    !! where the distances do not shrink.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_report_t, sf_map_point, sf_map_integrals, SF_OK, &
        SF_NO_MINIMUM
    use milca_spline_fourier_start, only: sf_map_resized
    use milca_spline_fourier_sensitivity, only: sf_linear_t
    use milca_spline_fourier_free_boundary, only: sf_external_field_t, sf_vacuum_t
    use milca_nested_solver, only: nested_options_t, nested_vacuum, nested_trust_solve, &
        nested_fixed_boundary, nested_free_boundary, nested_flux_surface
    implicit none
    private
    public :: nested_band_t, nested_error_band, nested_distance, nested_quantities

    real(dp), parameter :: pi = acos(-1.0_dp)
    !> No smaller q is trusted, and a larger ratio than the last is no convergence. An
    !> unresolved resonance has 0.71 in the norm of the energy.
    real(dp), parameter :: least_ratio = 0.5_dp, largest_ratio = 0.8_dp
    !> Relative gradient at which the surfaces are settled with a free angle.
    real(dp), parameter :: loose = 1e-8_dp
    !> Distances below this part of the minor radius are rounding.
    real(dp), parameter :: rounding = 1e-9_dp
    character(20), parameter, public :: band_name(6) = [character(20) :: 'magnetic_energy', &
        'pressure_energy', 'volume', 'axis_radius', 'iota_axis', 'iota_edge']

    type :: nested_band_t
        !> The quantities band_name (T^2 m^3 twice, m^3, m, 1, 1) of the map and in the richest
        !> space, and the band of the latter
        real(dp) :: value(6) = 0, corrected(6) = 0, band(6) = huge(1.0_dp)
        !> Distance (m) of the flux surfaces of the map from the exact ones, root mean square
        real(dp) :: surfaces = huge(1.0_dp)
        !> Measured ratio of the distances, 0 where they are rounding
        real(dp) :: ratio = 1
        !> The distances shrink fast enough for a band
        logical :: converging = .false.
    end type nested_band_t
contains

    subroutine nested_error_band(map, options, gradient, band, status, coils, circulation, current, &
            tangent, saddle, neighbour, factor)
        !! options as in the solve of map, gradient that of its start (sf_map_report_t). In free
        !! boundary with the coil field and, for a prescribed current, its circulation mu0 I.
        !! current: the enclosed current at the radial points of a map whose iota was fitted to it,
        !! tangent: the edge is a flux surface of the coil field, saddle: map may be a saddle point.
        !! neighbour: the equilibrium at the next resolution, for other results f with the band
        !! factor |f(neighbour) - f(map)| around f(map). Without a band the factor is -1.
        type(sf_map_t), intent(in) :: map
        type(nested_options_t), intent(in) :: options
        real(dp), intent(in) :: gradient
        type(nested_band_t), intent(out) :: band
        integer, intent(out) :: status
        class(sf_external_field_t), intent(in), optional :: coils
        real(dp), intent(in), optional :: circulation, current(:)
        logical, intent(in), optional :: tangent, saddle
        type(sf_map_t), intent(out), optional :: neighbour
        real(dp), intent(out), optional :: factor
        type(sf_map_t) :: state(-2:2)
        logical :: solved(-2:2), measured
        real(dp) :: q(6, -2:2), distance(2), a, ratio
        integer :: first, last, k, local

        solved = .false.; solved(0) = .true.; measured = .false.
        state(0) = map
        call nested_quantities(map, q(:, 0), status, a)
        if (status /= SF_OK) return
        band%value = q(:, 0); band%corrected = q(:, 0)
        if (present(current)) then
            allocate (state(0)%current_target, source=current)
            call settle(0)
            status = local
            if (status /= SF_OK) return
        end if
        do first = -2, 0
            last = first + 2
            do k = -1, first, -1
                if (.not. solved(k + 1) .or. solved(k)) cycle
                call add(k, k + 1, .false.)
            end do
            do k = 1, last
                if (.not. solved(k)) call add(k, k - 1, .true.)
                ! distances that did not shrink before are the answer
                if (.not. solved(k) .and. .not. measured) status = local
                if (.not. solved(k)) exit
            end do
            if (status /= SF_OK) return
            if (.not. all(solved(first:last))) cycle
            do k = 1, 2
                call nested_distance(state(first + k - 1), state(first + k), distance(k), status)
                if (status /= SF_OK) return
            end do
            band%ratio = 0
            if (distance(1) > rounding*a) band%ratio = distance(2)/distance(1)
            band%converging = band%ratio <= largest_ratio; measured = .true.
            if (band%converging) exit
        end do
        if (present(factor)) factor = -1
        if (.not. band%converging) then
            if (present(neighbour)) neighbour = state(merge(-1, 1, solved(-1)))
            return
        end if
        ratio = max(band%ratio, least_ratio)
        band%corrected = q(:, last)
        ! the last change of one number can be small by chance
        band%band = ratio/(1 - ratio)*max(abs(q(:, last) - q(:, last - 1)), &
            ratio*abs(q(:, last - 1) - q(:, first)))
        band%surfaces = ratio/(1 - ratio)*distance(2)
        if (present(neighbour)) neighbour = state(merge(-1, 1, last == 0))
        ! ||u - u0|| <= q ||u - u(-1)|| or ||u - u1|| <= q ||u - u0||
        if (present(factor)) factor = merge(ratio, 1.0_dp, last == 0)/(1 - ratio)
        if (last == 0 .and. .not. present(current)) return
        call nested_distance(map, state(last), distance(1), status)
        band%surfaces = band%surfaces + distance(1)
    contains
        subroutine add(k, from, finer)
            integer, intent(in) :: k, from
            logical, intent(in) :: finer
            solved(k) = .false.
            call sf_map_resized(state(from), finer, state(k), local)
            if (local == SF_OK) call settle(k)
            solved(k) = local == SF_OK
        end subroutine add

        subroutine settle(k)
            integer, intent(in) :: k
            call solve(state(k), options, gradient, local, coils, circulation, tangent, saddle)
            if (local == SF_OK) call nested_quantities(state(k), q(:, k), local)
        end subroutine settle
    end subroutine nested_error_band

    subroutine solve(map, options, gradient, status, coils, circulation, tangent, saddle)
        !! The equilibrium from the near state map, by Newton steps. Where they fail or end at a saddle
        !! point, because added harmonics lower the energy, by the solver of a cold start.
        type(sf_map_t), intent(inout) :: map
        type(nested_options_t), intent(in) :: options
        real(dp), intent(in) :: gradient
        integer, intent(out) :: status
        class(sf_external_field_t), intent(in), optional :: coils
        real(dp), intent(in), optional :: circulation
        logical, intent(in), optional :: tangent, saddle
        type(nested_options_t) :: near
        type(sf_vacuum_t) :: exterior
        type(sf_map_report_t) :: report
        type(sf_map_t) :: start
        real(dp), allocatable :: r(:, :), z(:, :), left(:, :)
        character(256) :: message
        logical :: isolated

        message = ''
        near = options
        near%continuation = .false.; near%mpol_start = 0
        ! with the spline lambda the last steps mostly move the angle within the surfaces
        if (.not. map%harmonic) near%tolerance = max(near%tolerance, loose)
        if (present(tangent)) then
            if (tangent) then
                call nested_flux_surface(map, coils, near, report, status, message, r, z, left)
                return
            end if
        end if
        ! the Newton steps need an isolated state, hence the harmonic lambda, and with a free edge the
        ! angle of the trust region
        isolated = map%harmonic
        if (present(coils)) isolated = isolated .and. near%trust
        if (isolated) then
            start = map
            call newton(map, near, gradient, status, coils, circulation, saddle)
            if (status == SF_OK) return
            map = start
        end if
        if (present(coils)) then
            report%initial_gradient = gradient
            call nested_free_boundary(map, coils, near, report, status, message, exterior, circulation)
        else if (allocated(map%current_target)) then
            call nested_trust_solve(map, near, near%tolerance, gradient, report, status)
        else
            call nested_fixed_boundary(map, near, report, status, gradient)
        end if
    end subroutine solve

    subroutine newton(map, options, gradient, status, coils, circulation, saddle)
        type(sf_map_t), intent(inout) :: map
        type(nested_options_t), intent(in) :: options
        real(dp), intent(in) :: gradient
        integer, intent(out) :: status
        class(sf_external_field_t), intent(in), optional :: coils
        real(dp), intent(in), optional :: circulation
        logical, intent(in), optional :: saddle
        type(sf_linear_t) :: linear
        type(sf_vacuum_t), allocatable :: exterior
        character(256) :: message
        logical :: any_point

        if (present(coils)) then
            allocate (exterior)
            call nested_vacuum(map, coils, options, exterior, status, message)
            if (status /= SF_OK) return
            if (present(circulation)) then
                exterior%hold_circulation = .true.
                exterior%circulation = circulation
            end if
            call exterior%rebase(map)
        end if
        ! an unallocated exterior is an absent argument
        call linear%init(map, status, exterior)
        if (status /= SF_OK) return
        call linear%follow(options%tolerance*gradient, status, exterior)
        if (status /= SF_OK) return
        any_point = present(coils)
        if (present(saddle)) any_point = any_point .or. saddle
        if (any_point .or. linear%factor%inertia(1) == 0) then
            map = linear%map
        else
            status = SF_NO_MINIMUM
        end if
    end subroutine newton

    subroutine nested_quantities(map, q, status, minor_radius)
        !! The quantities band_name.
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: q(6)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: minor_radius
        real(dp) :: area, current, x(3), b(3), jac, unused(2)
        integer :: k
        q = 0
        call sf_map_integrals(map, q(3), area, q(1), q(2), current, status)
        if (status /= SF_OK) return
        if (present(minor_radius)) minor_radius = sqrt(area/pi)
        do k = 1, 64
            call sf_map_point(map, 0.0_dp, 0.0_dp, 2*pi*k/(64*map%nfp), x, b, jac, status)
            if (status /= SF_OK) return
            q(4) = q(4) + x(1)/64
        end do
        call map%profile%evaluate(0.0_dp, q(5), unused(1), unused(2))
        call map%profile%evaluate(1.0_dp, q(6), unused(1), unused(2))
    end subroutine nested_quantities

    subroutine nested_distance(first, second, distance, status)
        !! Root mean square of the normal distance (m) of the flux surfaces of the two maps,
        !! uniform in rho and the angles, linear in the difference of the maps.
        type(sf_map_t), intent(in) :: first, second
        real(dp), intent(out) :: distance
        integer, intent(out) :: status
        integer, parameter :: nr = 12
        real(dp) :: x(3), y(3), b(3), jac, v(10), total, weight
        integer :: i, j, k, nt, np, st, worst
        nt = 2*first%mpol + 4; np = 2*first%ntor + 1
        total = 0; weight = 0; worst = SF_OK
        !$omp parallel do collapse(3) default(none) shared(first, second, nt, np) &
        !$omp private(i, j, k, x, y, b, jac, v, st) reduction(+:total, weight) reduction(max:worst)
        do i = 1, nr
            do j = 1, np
                do k = 1, nt
                    associate (rho => real(i, dp)/nr, theta => 2*pi*(k - 0.5_dp)/nt, &
                        phi => 2*pi*(j - 0.5_dp)/(np*first%nfp))
                        call sf_map_point(second, rho, theta, phi, y, b, jac, st)
                        worst = max(worst, st)
                        call sf_map_point(first, rho, theta, phi, x, b, jac, st, v)
                        worst = max(worst, st)
                    end associate
                    ! v(3), v(7): derivatives of R and Z in theta
                    total = total + ((y(1) - x(1))*v(7) - (y(2) - x(2))*v(3))**2/(v(3)**2 + v(7)**2)
                    weight = weight + 1
                end do
            end do
        end do
        !$omp end parallel do
        distance = sqrt(total/weight); status = worst
    end subroutine nested_distance
end module milca_nested_error
