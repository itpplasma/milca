module milca_vertical_transform
    !! Vertical instability of a plasma current with external rotational transform, a straight
    !! ellipse that shifts with its flux inside a thin confocal wall (docs/vertical-stability.md).
    !! With x = g/(iota v_A/R), k the elongation and f the share of the external transform
    !!     x^2 = 1 - c/k - f (1 + k^2)/k^2,
    !! c = 1 without a wall. For toroidally averaged stellarator surfaces and for tokamaks, f = 0.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t
    use milca_current_diffusion, only: current_diffusion_t, current_diffusion_build
    use milca_vertical_stability_leaves, only: ellipse_balance, ellipse_balance_vjp
    implicit none
    private
    public :: vertical_ellipse_growth, vertical_ellipse_threshold, vertical_confocal_wall, &
        vertical_surface

    !> Arguments: elongation, share f of the external transform, exp(-2 d) of the distance d between
    !> plasma and wall in the elliptic coordinate (0 without a wall), frequency iota v_A/R [1/s],
    !> wall time [s], for a circle permeability times conductance times radius over 2
    integer, parameter, public :: ELLIPSE_ELONGATION = 1, ELLIPSE_SHARE = 2, ELLIPSE_WALL = 3, &
        ELLIPSE_FREQUENCY = 4, ELLIPSE_TIME = 5, ELLIPSE_ARGUMENTS = 5
contains
    pure subroutine vertical_ellipse_growth(u, rate, gradient)
        !! Growth rate [1/s], 0 if stable, and its derivatives in u
        real(dp), intent(in) :: u(ELLIPSE_ARGUMENTS)
        real(dp), intent(out) :: rate, gradient(ELLIPSE_ARGUMENTS)
        real(dp) :: low, high, x, value, bar(5), step
        integer :: iteration
        rate = 0; gradient = 0
        if (balance(0.0_dp) <= 0) return
        ! The balance falls with x from a positive value to one below zero at x = 1
        low = 0; high = 1; x = 1
        do iteration = 1, 200
            call slopes(x, value, bar)
            if (value > 0) low = x
            if (value <= 0) high = x
            step = -value/(bar(5) + bar(4)*u(ELLIPSE_FREQUENCY)*u(ELLIPSE_TIME))
            if (abs(step) <= 4*epsilon(x)*x) exit
            x = x + step
            if (.not. (x > low .and. x < high)) &
                x = merge((low + high)/2, sqrt(low*high), .not. low > 0)
        end do
        call slopes(x, value, bar)
        rate = u(ELLIPSE_FREQUENCY)*x
        step = bar(5)/u(ELLIPSE_FREQUENCY) + bar(4)*u(ELLIPSE_TIME)
        gradient(:3) = -bar(:3)/step
        gradient(ELLIPSE_FREQUENCY) = bar(5)*x/u(ELLIPSE_FREQUENCY)/step
        gradient(ELLIPSE_TIME) = -bar(4)*rate/step
    contains
        pure real(dp) function balance(x)
            real(dp), intent(in) :: x
            call ellipse_balance(u(1), u(2), u(3), x*u(ELLIPSE_FREQUENCY)*u(ELLIPSE_TIME), x, &
                balance)
        end function balance

        pure subroutine slopes(x, value, bar)
            real(dp), intent(in) :: x
            real(dp), intent(out) :: value, bar(5)
            real(dp) :: g
            g = x*u(ELLIPSE_FREQUENCY)*u(ELLIPSE_TIME)
            call ellipse_balance(u(1), u(2), u(3), g, x, value)
            call ellipse_balance_vjp(u(1), u(2), u(3), g, x, 1.0_dp, bar(1), bar(2), bar(3), &
                bar(4), bar(5))
        end subroutine slopes
    end subroutine vertical_ellipse_growth

    pure real(dp) function vertical_ellipse_threshold(elongation, wall) result(share)
        !! Share of the external transform at marginal stability, wall: factor c >= 1.
        !! Fu, PPPL-3368 (1999), (16) for c = 1
        real(dp), intent(in) :: elongation, wall
        share = (elongation**2 - wall*elongation)/(elongation**2 + 1)
    end function vertical_ellipse_threshold

    pure subroutine vertical_confocal_wall(elongation, gap, factor, radius)
        !! Confocal wall whose half height exceeds that of the plasma by gap, in minor radii:
        !! exp(-2 d) and the radius of the circle with the same L/R time for a vertical shift. The
        !! time follows the length per elliptic angle averaged with the square of the flux change,
        !! to first order in the elongation of the wall.
        real(dp), intent(in) :: elongation, gap
        real(dp), intent(out) :: factor, radius
        real(dp) :: half, width
        half = elongation + gap
        width = sqrt(half**2 - elongation**2 + 1)
        factor = ((1 + elongation)/(width + half))**2
        radius = (3*width + half)/4
    end subroutine vertical_confocal_wall

    subroutine vertical_surface(eq, nfp, unit_field, elongation, share, iota, major, minor, status)
        !! Edge of any nested equilibrium: elongation, major and minor radius of the toroidally
        !! averaged section, share of the transform that remains without net current,
        !! I = S11 iota + S12 with f = -S12/(S11 iota), and transform
        class(flux_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: nfp
        real(dp), intent(in) :: unit_field
        real(dp), intent(out) :: elongation, share, iota, major, minor
        integer, intent(out) :: status
        integer, parameter :: cells = 40, nt = 64, nz = 32
        type(current_diffusion_t) :: state
        type(flux_point_t) :: point
        real(dp) :: section(2, nt), r
        integer :: i, j
        call current_diffusion_build(eq, nfp, unit_field, spread(1.0_dp, 1, cells + 1), &
            spread(0.0_dp, 1, cells + 1), 0.0_dp, .true., state, status)
        if (status /= 0) return
        iota = state%iota(cells)
        share = -state%offset(cells)/(state%slope(cells)*iota)
        section = 0
        do j = 1, nz
            do i = 1, nt
                call eq%evaluate(1.0_dp, 2*acos(-1.0_dp)*(i - 1)/nt, &
                    2*acos(-1.0_dp)*(j - 1)/(nz*nfp), point)
                r = norm2(point%x(:2))
                section(:, i) = section(:, i) + [r, point%x(3)]/nz
            end do
        end do
        major = (maxval(section(1, :)) + minval(section(1, :)))/2
        minor = (maxval(section(1, :)) - minval(section(1, :)))/2
        elongation = (maxval(section(2, :)) - minval(section(2, :)))/(2*minor)
    end subroutine vertical_surface
end module milca_vertical_transform
