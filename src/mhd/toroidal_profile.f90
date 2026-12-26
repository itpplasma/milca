module milca_toroidal_profile
    !! iota and pressure of a nested equilibrium as functions of the
    !! normalized toroidal flux s, by monomials or a piecewise cubic.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use milca_toroidal_profile_leaves, only: seed_horner, seed_horner_jvp, &
        seed_primitive_coefficient, seed_primitive_finish, seed_hermite_profile, &
        seed_hermite_profile_jvp, seed_hermite_profile_curvature
    implicit none
    private
    public :: toroidal_profile_t, hermite_profile_evaluate
    type :: toroidal_profile_t
        ! Ascending monomial coefficients in s, pressure in solver units.
        real(dp), allocatable :: iota(:), pressure(:)
        ! Piecewise cubic Hermite profiles on knots 0 = s_1 < ... < s_K = 1
        ! with values and s-slopes; each replaces the monomials when set by
        ! set_hermite_iota or set_hermite_pressure.
        real(dp), allocatable :: iota_knots(:), iota_values(:), iota_slopes(:)
        real(dp), allocatable :: iota_primitive(:)
        real(dp), allocatable :: pressure_knots(:), pressure_values(:), pressure_slopes(:)
        ! Jumps of iota and pressure at step_s, added to either representation. At a
        ! step the value is the outer one.
        real(dp), allocatable :: step_s(:), iota_step(:), pressure_step(:)
    contains
        procedure :: evaluate => profile_evaluate
        procedure :: set_steps
        procedure :: set_hermite_iota, set_hermite_pressure, shift_iota, valid => profile_valid
    end type
contains
    pure subroutine profile_evaluate(profile, s, iota, pressure, integral, iota_slope, pressure_slope)
        !! iota, pressure, int_0^s iota ds and the slopes beside the steps.
        class(toroidal_profile_t), intent(in) :: profile
        real(dp), intent(in) :: s
        real(dp), intent(out) :: iota, pressure, integral
        real(dp), optional, intent(out) :: iota_slope, pressure_slope
        integer :: k
        call smooth_part(profile, s, iota, pressure, integral, iota_slope, pressure_slope)
        if (.not. allocated(profile%step_s)) return
        do k = 1, size(profile%step_s)
            if (s < profile%step_s(k)) cycle
            iota = iota + profile%iota_step(k)
            pressure = pressure + profile%pressure_step(k)
            integral = integral + profile%iota_step(k)*(s - profile%step_s(k))
        end do
    end subroutine

    subroutine set_steps(profile, s, iota, pressure)
        class(toroidal_profile_t), intent(inout) :: profile
        real(dp), intent(in) :: s(:), iota(:), pressure(:)
        profile%step_s = s; profile%iota_step = iota; profile%pressure_step = pressure
    end subroutine

    pure subroutine smooth_part(profile, s, iota, pressure, integral, iota_slope, pressure_slope)
        class(toroidal_profile_t), intent(in) :: profile
        real(dp), intent(in) :: s
        real(dp), intent(out) :: iota, pressure, integral
        real(dp), optional, intent(out) :: iota_slope, pressure_slope
        real(dp) :: next, coefficient, slope
        integer :: k
        if (present(iota_slope)) iota_slope = 0
        if (present(pressure_slope)) pressure_slope = 0
        iota = 0; pressure = 0; integral = 0
        if (allocated(profile%pressure_values)) then
            call hermite_profile_evaluate(profile%pressure_knots, profile%pressure_values, &
                profile%pressure_slopes, s, pressure, next, slope=pressure_slope)
        else
            do k = size(profile%pressure), 1, -1
                if (present(pressure_slope)) then
                    call seed_horner_jvp(s, profile%pressure(k), pressure, 1.0_dp, 0.0_dp, pressure_slope, slope)
                    pressure_slope = slope
                end if
                call seed_horner(s, profile%pressure(k), pressure, next)
                pressure = next
            end do
        end if
        if (allocated(profile%iota_values)) then
            call hermite_profile_evaluate(profile%iota_knots, profile%iota_values, &
                profile%iota_slopes, s, iota, integral, profile%iota_primitive, slope=iota_slope)
            return
        end if
        do k = size(profile%iota), 1, -1
            if (present(iota_slope)) then
                call seed_horner_jvp(s, profile%iota(k), iota, 1.0_dp, 0.0_dp, iota_slope, slope)
                iota_slope = slope
            end if
            call seed_horner(s, profile%iota(k), iota, next)
            iota = next
            call seed_primitive_coefficient(profile%iota(k), real(k, dp), coefficient)
            call seed_horner(s, coefficient, integral, next)
            integral = next
        end do
        call seed_primitive_finish(s, integral, next)
        integral = next
    end subroutine

    pure subroutine hermite_profile_evaluate(knots, values, slopes, s, value, primitive, &
            cumulative, slope, curvature)
        !! Value, optional integral from 0, and s derivatives of the piecewise
        !! cubic. At an interior knot use the piece to its right. Outside the
        !! knot interval continue the end pieces. cumulative(k) is the known
        !! integral up to knots(k).
        real(dp), intent(in) :: knots(:), values(:), slopes(:), s
        real(dp), intent(out) :: value
        real(dp), intent(in), optional :: cumulative(:)
        real(dp), intent(out), optional :: primitive, slope, curvature
        real(dp) :: h, piece, unused
        integer :: low, high, mid, k
        low = 1; high = size(knots)
        do while (high - low > 1)
            mid = (low + high)/2
            if (s < knots(mid)) then
                high = mid
            else
                low = mid
            end if
        end do
        h = knots(low + 1) - knots(low)
        call seed_hermite_profile((s - knots(low))/h, h, values(low), slopes(low), &
            values(low + 1), slopes(low + 1), value, piece)
        if (present(slope)) then
            call seed_hermite_profile_jvp((s - knots(low))/h, h, values(low), slopes(low), &
                values(low + 1), slopes(low + 1), 1/h, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, slope, unused)
        end if
        if (present(curvature)) then
            call seed_hermite_profile_curvature((s - knots(low))/h, h, values(low), slopes(low), &
                values(low + 1), slopes(low + 1), curvature)
        end if
        if (.not. present(primitive)) return
        if (present(cumulative)) then
            primitive = cumulative(low) + piece
            return
        end if
        primitive = piece
        do k = 1, low - 1
            h = knots(k + 1) - knots(k)
            call seed_hermite_profile(1.0_dp, h, values(k), slopes(k), values(k + 1), &
                slopes(k + 1), unused, piece)
            primitive = primitive + piece
        end do
    end subroutine

    subroutine set_hermite_iota(profile, knots, values, slopes)
        class(toroidal_profile_t), intent(inout) :: profile
        real(dp), intent(in) :: knots(:), values(:), slopes(:)
        profile%iota_knots = knots
        profile%iota_values = values; profile%iota_slopes = slopes
        call hermite_iota_primitive(profile)
    end subroutine

    subroutine set_hermite_pressure(profile, knots, values, slopes)
        class(toroidal_profile_t), intent(inout) :: profile
        real(dp), intent(in) :: knots(:), values(:), slopes(:)
        profile%pressure_knots = knots
        profile%pressure_values = values; profile%pressure_slopes = slopes
    end subroutine

    subroutine hermite_iota_primitive(profile)
        class(toroidal_profile_t), intent(inout) :: profile
        real(dp) :: unused
        integer :: k
        if (allocated(profile%iota_primitive)) deallocate (profile%iota_primitive)
        allocate (profile%iota_primitive(size(profile%iota_knots)))
        profile%iota_primitive(1) = 0
        do k = 2, size(profile%iota_knots)
            call hermite_profile_evaluate(profile%iota_knots(:k), profile%iota_values(:k), &
                profile%iota_slopes(:k), profile%iota_knots(k), unused, &
                profile%iota_primitive(k), profile%iota_primitive(:k))
        end do
    end subroutine

    subroutine shift_iota(profile, delta)
        !! iota -> iota + delta in either representation
        class(toroidal_profile_t), intent(inout) :: profile
        real(dp), intent(in) :: delta
        if (allocated(profile%iota_values)) then
            profile%iota_values = profile%iota_values + delta
            call hermite_iota_primitive(profile)
        else
            profile%iota(1) = profile%iota(1) + delta
        end if
    end subroutine

    logical function profile_valid(profile)
        !! one representation per quantity, finite, and Hermite knots strictly
        !! increasing from 0 to 1
        class(toroidal_profile_t), intent(in) :: profile
        profile_valid = .false.
        if (.not. steps_ok()) return
        if (allocated(profile%iota_values)) then
            if (.not. hermite_ok(profile%iota_knots, profile%iota_values, &
                profile%iota_slopes)) return
        else
            if (.not. allocated(profile%iota)) return
            if (size(profile%iota) < 1 .or. .not. all(ieee_is_finite(profile%iota))) return
        end if
        if (allocated(profile%pressure_values)) then
            if (.not. hermite_ok(profile%pressure_knots, profile%pressure_values, &
                profile%pressure_slopes)) return
        else
            if (.not. allocated(profile%pressure)) return
            if (size(profile%pressure) < 1 .or. .not. all(ieee_is_finite(profile%pressure))) &
                return
        end if
        profile_valid = .true.
    contains
        logical function steps_ok()
            steps_ok = .true.
            if (.not. allocated(profile%step_s)) return
            steps_ok = size(profile%iota_step) == size(profile%step_s) .and. &
                size(profile%pressure_step) == size(profile%step_s)
            if (.not. steps_ok) return
            steps_ok = all(ieee_is_finite([profile%step_s, profile%iota_step, &
                profile%pressure_step])) .and. &
                all([profile%step_s, 1.0_dp] > [0.0_dp, profile%step_s])
        end function

        logical function hermite_ok(knots, values, slopes)
            real(dp), allocatable, intent(in) :: knots(:), values(:), slopes(:)
            integer :: n
            hermite_ok = .false.
            if (.not. allocated(knots) .or. .not. allocated(slopes)) return
            n = size(knots)
            if (n < 2 .or. size(values) /= n .or. size(slopes) /= n) return
            if (.not. all(ieee_is_finite(knots))) return
            if (abs(knots(1)) > 0 .or. abs(knots(n) - 1) > 0) return
            if (any(knots(2:) <= knots(:n - 1))) return
            hermite_ok = all(ieee_is_finite(values)) .and. all(ieee_is_finite(slopes))
        end function
    end function
end module
