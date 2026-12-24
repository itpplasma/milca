module milca_tiago_nested_posterior
    ! Magnetic reconstruction of a nested free-boundary equilibrium. TIAGO fits and gives
    ! the covariance, MILCA solves the equilibrium and supplies the exact Jacobian.
    ! Unknowns: coil currents, coefficients of the plasma current, central pressure, flux, and
    ! small displacements of the coils that break the symmetry of the periods.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use fortnum_rng, only: rng_t, rng_normal
    use fortopt_trust_region, only: trust_region_options_t, trust_region_result_t
    use milca_coils_3d, only: coil_set_from_polylines
    use milca_spline_fourier_map, only: sf_map_t, sf_map_set_profiles, SF_OK
    use milca_spline_fourier_trust, only: sf_trust_solve
    use milca_spline_fourier_free_boundary, only: sf_vacuum_t, sf_vacuum_init, &
        sf_direct_field_t, sf_external_load
    use milca_spline_fourier_sensitivity, only: sf_data_t, sf_linear_t
    use milca_toroidal_profile, only: toroidal_profile_t
    use milca_error_field, only: error_field_response
    use milca_ideal_flux_vmec, only: vmec_flux_t
    use milca_spline_fourier_edge, only: sf_edge_t, sf_edge
    use milca_spline_fourier_flux, only: sf_flux
    use milca_tiago_magnetics, only: magnetic_sensors_t, nested_magnetics_t
    use tiago_coil_kernels, only: filament_t => coil_set_t, build_coil_set
    use tiago_local_posterior, only: local_posterior_t
    implicit none
    private
    public :: nested_posterior_t

    type, extends(local_posterior_t) :: nested_posterior_t
        !> theta*unit: current of each coil group (A), coefficients c_j of the enclosed
        !> plasma current sum_j c_j s**j (A), mu0 p on the axis (T**2), edge flux (Wb), and
        !> the amplitude of each pattern of displacements
        real(dp), allocatable :: unit(:), prior_mean(:), prior_sd(:)
        integer :: groups = 0
        !> Pressure over its axis value, coefficients of powers of s
        real(dp), allocatable :: pressure_shape(:)
        !> Coils (vertices, vertices of each, group of each) and a known current on the z
        !> axis, whose signals are left out
        real(dp), allocatable :: vertices(:, :)
        !> patterns(:, :, k): displacement of the vertices for amplitude 1. The plasma
        !> follows as an ideal one, to first order in the amplitude.
        real(dp), allocatable :: patterns(:, :, :)
        !> wire_moves(:, k): that of the current on the z axis
        real(dp), allocatable :: wire_moves(:, :)
        integer, allocatable :: sizes(:), group(:)
        real(dp) :: wire = 0
        type(magnetic_sensors_t) :: sensors
        integer :: ntheta = 48, nphi = 96
        !> Points of the exterior solve on a field period, 0: chosen from the distance of
        !> the coils
        integer :: vacuum_grid(2) = 0
        real(dp), allocatable :: observed(:), sigma(:)
        !> Last solution, the start of the next solve
        type(sf_map_t) :: state
        integer :: solves = 0
        type(sf_vacuum_t), private :: vacuum
        real(dp), allocatable, private :: response(:, :)
    contains
        procedure :: init => posterior_init
        procedure :: predict
        procedure :: residual
        procedure :: jacobian
        procedure :: n_residuals
        procedure :: log_normalization
        procedure :: proper_prior
        procedure :: draw_prior
    end type nested_posterior_t

    real(dp), parameter :: mu0 = 4e-7_dp*acos(-1.0_dp)
contains
    subroutine posterior_init(self, map, axis_radius, status)
        !! map: resolution and start state, with its edge free
        class(nested_posterior_t), intent(inout) :: self
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: axis_radius
        integer, intent(out) :: status
        real(dp) :: axis(3, 64), angle
        integer :: i
        self%state = map
        if (.not. allocated(self%patterns)) &
            allocate (self%patterns(3, size(self%vertices, 2), 0))
        if (.not. allocated(self%wire_moves)) &
            allocate (self%wire_moves(3, size(self%patterns, 3)), source=0.0_dp)
        self%response = coil_signals(self, self%vertices)
        do i = 1, size(axis, 2)
            angle = 2*acos(-1.0_dp)*(i - 1)/size(axis, 2)
            axis(:, i) = axis_radius*[cos(angle), sin(angle), 0.0_dp]
        end do
        call sf_vacuum_init(self%vacuum, map, coil_field(self, self%prior_mean, self%wire), axis, &
            status)
        self%vacuum%nystrom_grid = self%vacuum_grid
    end subroutine posterior_init

    function displaced(self, amplitudes) result(vertices)
        class(nested_posterior_t), intent(in) :: self
        real(dp), intent(in) :: amplitudes(:)
        real(dp) :: vertices(3, size(self%vertices, 2))
        integer :: k
        vertices = self%vertices
        do k = 1, size(amplitudes)
            vertices = vertices + amplitudes(k)*self%patterns(:, :, k)
        end do
    end function displaced

    function coil_signals(self, vertices) result(signals)
        !! Signals of 1 A in each group of the coils with these vertices
        class(nested_posterior_t), intent(in) :: self
        real(dp), intent(in) :: vertices(:, :)
        real(dp) :: signals(self%sensors%signals, self%groups)
        type(filament_t) :: filament
        real(dp), allocatable :: a(:, :), b(:, :), closed(:, :), one(:)
        integer :: c, i, j, first
        allocate (a, mold=self%sensors%loop_points); allocate (b, mold=self%sensors%probe_points)
        signals = 0; first = 1
        do c = 1, size(self%sizes)
            closed = vertices(:, [(i, i=first, first + self%sizes(c) - 1), first])
            one = [(1.0_dp, i=1, self%sizes(c))]
            filament = build_coil_set(closed(1, :), closed(2, :), closed(3, :), one)
            call filament%vector_potential(self%sensors%loop_points, a)
            call filament%field(self%sensors%probe_points, b)
            do j = 1, self%sensors%signals
                signals(j, self%group(c)) = signals(j, self%group(c)) &
                    + sum(sum(a*self%sensors%loop_steps, 1), self%sensors%loop_owner == j) &
                    + sum(sum(b*self%sensors%probe_axes, 1), self%sensors%probe_owner == j)
            end do
            first = first + self%sizes(c)
        end do
    end function coil_signals

    subroutine plasma_response(self, map, magnetics, theta, slope, status)
        !! Change of the plasma signals per amplitude of the displacements of the coils
        class(nested_posterior_t), intent(in) :: self
        type(sf_map_t), intent(in) :: map
        type(nested_magnetics_t), intent(in) :: magnetics
        real(dp), intent(in) :: theta(:)
        real(dp), allocatable, intent(out) :: slope(:, :)
        integer, intent(out) :: status
        ! Relative to an amplitude of 1, for which the patterns are small
        real(dp), parameter :: step = 0.1_dp
        type(sf_edge_t) :: edge
        type(sf_edge_t), allocatable :: change(:)
        type(vmec_flux_t) :: equilibrium
        real(dp), allocatable :: applied(:, :, :), b(:, :, :), jac(:, :, :)
        real(dp) :: skew, x(self%groups)
        integer :: k, side
        x = theta(:self%groups)*self%unit(:self%groups)
        allocate (slope(self%sensors%signals, size(self%patterns, 3)))
        call sf_edge(map, magnetics%theta, magnetics%phi, edge)
        allocate (applied(3, size(edge%x, 2), size(self%patterns, 3)))
        allocate (b(3, size(edge%x, 2), 2), jac(3, 3, size(edge%x, 2)))
        do k = 1, size(self%patterns, 3)
            do side = 1, 2
                call moved_field(merge(-step, step, side == 1), b(:, :, side))
                if (status /= SF_OK) return
            end do
            applied(:, :, k) = (b(:, :, 2) - b(:, :, 1))/(2*step)
        end do
        call sf_flux(map, 61, 1.0_dp, equilibrium)
        call error_field_response(equilibrium, map%nfp, 7, 2, 8, &
            [self%ntheta, self%nphi/map%nfp], 1.0_dp, applied, change, skew, status)
        if (status /= 0) return
        do k = 1, size(change)
            slope(:, k) = magnetics%change(change(k))
        end do
    contains
        subroutine moved_field(amplitude, field)
            real(dp), intent(in) :: amplitude
            real(dp), intent(out) :: field(:, :)
            type(sf_direct_field_t) :: coils
            real(dp) :: wire(3, size(field, 2))
            call coil_set_from_polylines(coils%coils, self%sizes, self%vertices &
                + amplitude*self%patterns(:, :, k), status=status)
            if (status /= 0) return
            allocate (coils%y(3, 0), coils%q(0))
            coils%weight = 0*x(self%group); coils%wire = self%wire
            call coils%field_jacobian(edge%x &
                - spread(amplitude*self%wire_moves(:, k), 2, size(field, 2)), wire, jac, status)
            if (status /= 0) return
            coils%weight = x(self%group); coils%wire = 0
            call coils%field_jacobian(edge%x, field, jac, status)
            field = field + wire
        end subroutine moved_field
    end subroutine plasma_response

    function coil_field(self, theta, wire) result(field)
        class(nested_posterior_t), intent(in) :: self
        real(dp), intent(in) :: theta(:), wire
        type(sf_direct_field_t) :: field
        integer :: status
        call coil_set_from_polylines(field%coils, self%sizes, self%vertices, status=status)
        if (status /= 0) error stop 'nested_posterior: coils'
        field%weight = theta(self%group)*self%unit(self%group)
        field%wire = wire
        allocate (field%y(3, 0), field%q(0))
    end function coil_field

    subroutine predict(self, theta, signal, ok, jac)
        class(nested_posterior_t), intent(inout) :: self
        real(dp), intent(in) :: theta(:)
        real(dp), allocatable, intent(out) :: signal(:)
        logical, intent(out) :: ok
        real(dp), allocatable, intent(out), optional :: jac(:, :)
        type(sf_map_t) :: map, change
        type(sf_data_t) :: data
        type(sf_linear_t) :: linear
        type(nested_magnetics_t) :: magnetics
        type(toroidal_profile_t) :: profile
        type(trust_region_options_t) :: options
        type(trust_region_result_t) :: result
        real(dp), allocatable :: slope(:, :), coils(:, :)
        ! Relative to an amplitude of 1, for which the displacements are small
        real(dp), parameter :: step = 1e-2_dp
        real(dp) :: x(size(theta)), unit(size(theta))
        integer :: status, k, j, n
        n = size(theta) - size(self%patterns, 3); x = theta*self%unit
        associate (g => self%groups)
            map = self%state
            profile%iota = map%profile%iota; profile%pressure = x(n - 1)*self%pressure_shape
            call sf_map_set_profiles(map, profile, x(n))
            map%y = self%state%y; map%chip = self%state%chip
            map%current_target = 0*map%rho
            do j = 1, n - g - 2
                map%current_target = map%current_target + x(g + j)*map%rho**(2*j)
            end do
            if (allocated(self%vacuum%external)) deallocate (self%vacuum%external)
            allocate (self%vacuum%external, source=coil_field(self, theta, self%wire))
            self%vacuum%circulation = mu0*sum(x(g + 1:n - 2))
            options%max_iterations = 200
            options%gradient_tolerance = 1e-10_dp; options%relative_tolerance = 0
            call sf_trust_solve(map, self%vacuum, options, result, status, slice=.true.)
            self%solves = self%solves + 1
            ! Status 2 stalls at rounding, or at a state that is none
            ok = status == SF_OK .and. (result%status == 0 .or. result%gradient_norm < 1e-9_dp)
            if (.not. ok) return
            self%state = map
            call magnetics%init(map, self%sensors, self%ntheta, self%nphi)
            coils = self%response
            if (size(theta) > n) coils = coil_signals(self, displaced(self, x(n + 1:)))
            signal = magnetics%signal + matmul(coils, x(:g))
            if (any(abs(x(n + 1:)) > 0) .or. (present(jac) .and. size(theta) > n)) then
                call plasma_response(self, map, magnetics, theta, slope, status)
                ok = status == SF_OK
                if (.not. ok) return
                signal = signal + matmul(slope, x(n + 1:))
            end if
            if (.not. present(jac)) return
            call linear%init(map, status, self%vacuum)
            ok = status == SF_OK
            if (.not. ok) return
            allocate (jac(size(signal), size(theta)))
            ! The change of the slope with the other unknowns is of second order
            do k = n + 1, size(theta)
                unit = x; unit(k) = x(k) + step
                jac(:, k) = self%unit(k)*(slope(:, k - n) + matmul( &
                    coil_signals(self, displaced(self, unit(n + 1:))) - coils, x(:g))/step)
            end do
            do k = 1, n
                unit = 0; unit(k) = 1
                data = sf_data_t()
                data%pressure = merge(self%unit(k), 0.0_dp, k == n - 1)*self%pressure_shape
                data%phiedge = merge(self%unit(k), 0.0_dp, k == n)
                data%current = 0*map%rho
                if (k > g .and. k < n - 1) data%current = self%unit(k)*map%rho**(2*(k - g))
                allocate (data%edge(map%nmode, 2), source=0.0_dp)
                if (k < n - 1) call sf_external_load(self%vacuum, map, &
                    coil_field(self, unit, 0.0_dp), merge(mu0*self%unit(k), 0.0_dp, k > g), &
                    data%edge, status)
                if (status == SF_OK) call linear%tangent(data, change, status)
                ok = status == SF_OK
                if (.not. ok) return
                jac(:, k) = magnetics%tangent(map, change)
                if (k <= g) jac(:, k) = jac(:, k) + coils(:, k)*self%unit(k)
            end do
        end associate
    end subroutine predict

    subroutine residual(self, theta, r, ok)
        class(nested_posterior_t), intent(inout) :: self
        real(dp), intent(in) :: theta(:)
        real(dp), intent(out) :: r(:)
        logical, intent(out) :: ok
        real(dp), allocatable :: signal(:)
        r = ieee_value(0.0_dp, ieee_quiet_nan)
        call self%predict(theta, signal, ok)
        if (ok) r = [(signal - self%observed)/self%sigma, (theta - self%prior_mean)/self%prior_sd]
    end subroutine residual

    subroutine jacobian(self, theta, jac)
        class(nested_posterior_t), intent(inout) :: self
        real(dp), intent(in) :: theta(:)
        real(dp), allocatable, intent(out) :: jac(:, :)
        real(dp), allocatable :: signal(:), slope(:, :)
        logical :: ok
        integer :: k, n
        n = size(self%observed)
        allocate (jac(self%n_residuals(), size(theta)), source=0.0_dp)
        call self%predict(theta, signal, ok, slope)
        if (.not. ok) then
            jac = ieee_value(0.0_dp, ieee_quiet_nan)
            return
        end if
        do k = 1, size(theta)
            jac(:n, k) = slope(:, k)/self%sigma
            jac(n + k, k) = 1/self%prior_sd(k)
        end do
    end subroutine jacobian

    integer function n_residuals(self)
        class(nested_posterior_t), intent(in) :: self
        n_residuals = size(self%observed) + size(self%unit)
    end function n_residuals

    real(dp) function log_normalization(self)
        class(nested_posterior_t), intent(in) :: self
        log_normalization = -0.5_dp*self%n_residuals()*log(2*acos(-1.0_dp)) &
            - sum(log(self%sigma)) - sum(log(self%prior_sd))
    end function log_normalization

    logical function proper_prior(self)
        class(nested_posterior_t), intent(in) :: self
        proper_prior = all(self%prior_sd > 0)
    end function proper_prior

    subroutine draw_prior(self, rng, theta, ok)
        class(nested_posterior_t), intent(in) :: self
        type(rng_t), intent(inout) :: rng
        real(dp), intent(out) :: theta(:)
        logical, intent(out) :: ok
        integer :: i
        ok = self%proper_prior()
        do i = 1, size(theta)
            call rng_normal(rng, theta(i))
        end do
        theta = self%prior_mean + self%prior_sd*theta
    end subroutine draw_prior
end module milca_tiago_nested_posterior
