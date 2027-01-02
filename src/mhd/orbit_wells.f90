!> Magnetic wells of thin trapped orbits along one field line of a 3D Boozer
!! surface (P1h stage A2, docs/alfven.md). The line phi_B = phi0 + q theta,
!! q = 1/iota, is followed over a range of theta. For lambda = eta B a well is a
!! connected interval with eta B < 1 bounded by two turning points. Per well,
!! with h_theta = iota B/(G + iota I) = b.grad theta,
!!   v tau        = 2 int dtheta/(h_theta sqrt(1 - eta B)),
!!   J/(m v)      = 2 int sqrt(1 - eta B)/h_theta dtheta,
!!   <s_dot> tau  = (m v^2/(2 Z e)) 2 int S/(v h_theta sqrt(1 - eta B)) dtheta,
!!   <alpha_dot> tau = (m v^2/(2 Z e)) 2 int (A - iota' S phi_B)/(v h_theta sqrt(1 - eta B)) dtheta,
!! with S the radial drift and A the binormal drift without its secular
!! shear part, both per m v^2/(2 Z e) (orbit_wells_rates, orbit_wells_binormal),
!! and alpha = theta - iota phi_B, so that phi_B = phi0 + q theta with
!! phi0 = -alpha/iota fixes the origin of the secular part. The
!! integrals use theta = c + h sin(t) between the turning points, which
!! removes the inverse square-root singularity and leaves a periodic function of
!! t, for which the midpoint rule converges faster than any power.
!! orbit_line_t holds B and its derivatives at equal steps along the line, so that
!! many values of eta sum the harmonics of the surface only once.
!! Lengths in m, B in T, angles in rad.
module milca_orbit_wells
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_boozer_file, only: boozer_surface_t, boozer_frame_t, boozer_frame
    use milca_orbit_spectrum_leaves, only: orbit_wells_rates, orbit_wells_binormal
    implicit none
    private
    public :: well_t, orbit_wells_find, orbit_well_integrals, orbit_wells_samples
    public :: orbit_line_t, orbit_line, orbit_line_field, orbit_line_turns

    real(dp), parameter :: pi = 4*atan(1.0_dp)

    !> Turning points theta_a < theta_b of one well and its integrals:
    !> tau_hat = v tau [m], action_hat = J/(m v) [m] and drift_hat =
    !> <s_dot> tau v/(m v^2/(2 Z e)) [m/(T m^2)] and binormal_hat =
    !> <alpha_dot> tau v/(m v^2/(2 Z e)) [m/(T m^2)].
    type :: well_t
        real(dp) :: theta_a = 0, theta_b = 0
        real(dp) :: tau_hat = 0, action_hat = 0, drift_hat = 0, binormal_hat = 0
    end type

    !> Points of the interpolation between the steps of a line
    integer, parameter :: stencil = 12

    !> B, dB/ds, dB/dtheta and dB/dphi at theta = lo + h k, and B at the points th between which
    !> it is monotone: the ends, the steps and the extrema
    type :: orbit_line_t
        real(dp) :: phi0 = 0, q = 0, lo = 0, h = 0
        real(dp), allocatable :: b(:, :), th(:), at(:)
    end type

    interface orbit_wells_find
        module procedure :: surface_wells, line_wells
    end interface orbit_wells_find

    interface orbit_well_integrals
        module procedure :: surface_integrals, line_integrals
    end interface orbit_well_integrals

contains

    !> Samples per poloidal turn that give eight to the shortest wave of B along the line, whose
    !> phase is m theta - n nper phi_B. A fixed number misses wells where a turn crosses many field
    !> periods.
    pure integer function orbit_wells_samples(surf) result(n)
        type(boozer_surface_t), intent(in) :: surf
        n = max(64, 8*ceiling(maxval(abs(surf%m - surf%n*surf%nper/surf%iota))))
    end function orbit_wells_samples

    !> Poloidal turns after which a line covers a surface. iota: poloidal turns per field period. If
    !> it is close to p/q, the line returns beside its start after q periods and p turns,
    !> |q iota - p| of a turn away, and has to fill the distance 1/q between its passes. Passes
    !> closer than 1/30 count as covering.
    pure real(dp) function orbit_line_turns(iota) result(turns)
        real(dp), intent(in) :: iota
        integer :: p, q
        turns = 0
        do q = 1, 30
            p = nint(q*abs(iota))
            if (p == 0) cycle
            turns = max(turns, p/max(q*abs(q*abs(iota) - p), tiny(1.0_dp)))
        end do
    end function orbit_line_turns

    !> The line phi_B = phi0 + q theta for theta in [theta_lo, theta_hi] with at least n_sample
    !> steps per 2 pi and sixteen per shortest wave, where the interpolation leaves 1e-9 of the
    !> amplitude of that wave. Golden-section search adds the extrema of B: between consecutive
    !> points th it is monotone, so every turning point is bracketed, also next to a barrier that
    !> barely reaches 1/eta.
    subroutine orbit_line(surf, phi0, theta_lo, theta_hi, n_sample, line)
        type(boozer_surface_t), intent(in) :: surf
        real(dp), intent(in) :: phi0, theta_lo, theta_hi
        integer, intent(in) :: n_sample
        type(orbit_line_t), intent(out) :: line
        type(boozer_frame_t) :: fr
        logical, allocatable :: turns(:)
        real(dp), allocatable :: peak(:), points(:)
        integer :: n, k, m

        n = max(8, ceiling(max(n_sample, 2*orbit_wells_samples(surf)) &
            *(theta_hi - theta_lo)/(2*pi)))
        line%phi0 = phi0; line%q = 1/surf%iota; line%lo = theta_lo
        line%h = (theta_hi - theta_lo)/n
        allocate (line%b(4, -stencil/2:n + stencil/2), turns(n - 1))
        allocate (peak(n - 1), source=theta_lo)
        !$omp parallel do private(fr)
        do k = lbound(line%b, 2), ubound(line%b, 2)
            fr = boozer_frame(surf, theta_lo + line%h*k, phi0 + line%q*(theta_lo + line%h*k))
            line%b(:, k) = [fr%bmod, fr%bmod_s, fr%bmod_t, fr%bmod_p]
        end do
        !$omp end parallel do
        associate (b => line%b(1, :), h => line%h, first => lbound(line%b, 2))
            ! b starts at 1, the step k is b(k - first + 1)
            !$omp parallel do
            do k = 1, n - 1
                turns(k) = (b(k - first + 1) - b(k - first))*(b(k - first + 2) - b(k - first + 1)) <= 0
                if (turns(k)) peak(k) = extremum(line, theta_lo + h*(k - 1), theta_lo + h*(k + 1), &
                    b(k - first + 1) >= b(k - first))
            end do
            !$omp end parallel do
        end associate
        allocate (line%th(0:n + count(turns)))
        m = 0
        line%th(0) = theta_lo
        do k = 1, n
            if (k < n) then
                ! Two steps with equal B on both sides of an extremum find it twice
                if (turns(k) .and. peak(k) > line%th(m)) then
                    m = m + 1; line%th(m) = peak(k)
                end if
            end if
            if (line%th(m) < theta_lo + line%h*k) then
                m = m + 1; line%th(m) = theta_lo + line%h*k
            end if
        end do
        allocate (line%at(0:m))
        do k = 0, m
            line%at(k) = line_b(line, line%th(k))
        end do
        ! An extremum on a step takes its place. An assignment would start the shorter array at 1
        allocate (points(0:m), source=line%th(0:m))
        call move_alloc(points, line%th)
    end subroutine orbit_line

    !> B, dB/ds, dB/dtheta and dB/dphi on the line by the polynomial through the next points
    pure function orbit_line_field(line, theta) result(b)
        type(orbit_line_t), intent(in) :: line
        real(dp), intent(in) :: theta
        real(dp) :: b(4), w(stencil)
        integer :: k
        call weights(line, theta, k, w)
        b = matmul(line%b(:, k + 1:k + stencil), w)
    end function orbit_line_field

    pure real(dp) function line_b(line, theta) result(b)
        type(orbit_line_t), intent(in) :: line
        real(dp), intent(in) :: theta
        real(dp) :: w(stencil)
        integer :: k
        call weights(line, theta, k, w)
        b = dot_product(line%b(1, k + 1:k + stencil), w)
    end function line_b

    !> Barycentric weights of the steps k + 1 to k + stencil around theta
    pure subroutine weights(line, theta, k, w)
        type(orbit_line_t), intent(in) :: line
        real(dp), intent(in) :: theta
        integer, intent(out) :: k
        real(dp), intent(out) :: w(stencil)
        real(dp), parameter :: c(stencil) = [1, -11, 55, -165, 330, -462, 462, -330, 165, -55, 11, -1]
        real(dp) :: x
        integer :: j
        x = (theta - line%lo)/line%h
        k = min(max(floor(x) - stencil/2, lbound(line%b, 2) - 1), ubound(line%b, 2) - stencil)
        x = x - k
        j = nint(x)
        if (j >= 1 .and. j <= stencil .and. abs(x - j) < 1.0e-13_dp) then
            w = 0; w(j) = 1
            return
        end if
        w = c/(x - [(j, j=1, stencil)])
        w = w/sum(w)
    end subroutine weights

    !> All wells of eta along phi_B = phi0 + q theta, theta in
    !> [theta_lo, theta_hi], that close inside the range
    subroutine surface_wells(surf, phi0, eta, theta_lo, theta_hi, n_sample, wells)
        type(boozer_surface_t), intent(in) :: surf
        real(dp), intent(in) :: phi0, eta, theta_lo, theta_hi
        integer, intent(in) :: n_sample
        type(well_t), allocatable, intent(out) :: wells(:)
        type(orbit_line_t) :: line
        call orbit_line(surf, phi0, theta_lo, theta_hi, n_sample, line)
        call line_wells(line, eta, wells)
    end subroutine surface_wells

    !> All wells of eta that close inside of the line
    subroutine line_wells(line, eta, wells)
        type(orbit_line_t), intent(in) :: line
        real(dp), intent(in) :: eta
        type(well_t), allocatable, intent(out) :: wells(:)
        integer :: k, nw, first
        logical :: inside
        ! Entries into wells and exits alternate. The first exit has no entry if the line starts
        ! in a well, the last entry no exit if it ends in one
        nw = 0; first = 0
        do k = 1, ubound(line%at, 1)
            inside = 1 - eta*line%at(k) > 0
            if (inside .eqv. 1 - eta*line%at(k - 1) > 0) cycle
            if (inside) first = k
            if (.not. inside .and. first > 0) nw = nw + 1
        end do
        allocate (wells(nw))
        nw = 0; first = 0
        do k = 1, ubound(line%at, 1)
            inside = 1 - eta*line%at(k) > 0
            if (inside .eqv. 1 - eta*line%at(k - 1) > 0) cycle
            if (inside) first = k
            if (inside .or. first == 0) cycle
            nw = nw + 1
            wells(nw)%theta_a = turning(line, eta, line%th(first - 1), line%th(first))
            wells(nw)%theta_b = turning(line, eta, line%th(k - 1), line%th(k))
        end do
    end subroutine line_wells

    !> The integrals of one well with n_points points per pi of its length and the field of the
    !> surface itself
    subroutine surface_integrals(surf, phi0, eta, n_points, well)
        type(boozer_surface_t), intent(in) :: surf
        real(dp), intent(in) :: phi0, eta
        integer, intent(in) :: n_points
        type(well_t), intent(inout) :: well
        type(boozer_frame_t) :: fr
        real(dp) :: th, dth
        integer :: n, j
        n = points_of(well, n_points)
        call clear(well)
        do j = 1, n
            call place(well, j, n, th, dth)
            fr = boozer_frame(surf, th, phi0 + th/surf%iota)
            call add(surf, phi0, eta, th, dth, [fr%bmod, fr%bmod_s, fr%bmod_t, fr%bmod_p], well)
        end do
    end subroutine surface_integrals

    !> The same with the field of a line of this surface
    subroutine line_integrals(surf, line, eta, n_points, well)
        type(boozer_surface_t), intent(in) :: surf
        type(orbit_line_t), intent(in) :: line
        real(dp), intent(in) :: eta
        integer, intent(in) :: n_points
        type(well_t), intent(inout) :: well
        real(dp) :: th, dth
        integer :: n, j
        n = points_of(well, n_points)
        call clear(well)
        do j = 1, n
            call place(well, j, n, th, dth)
            call add(surf, line%phi0, eta, th, dth, orbit_line_field(line, th), well)
        end do
    end subroutine line_integrals

    pure integer function points_of(well, n_points) result(n)
        type(well_t), intent(in) :: well
        integer, intent(in) :: n_points
        n = max(16, ceiling(n_points*(well%theta_b - well%theta_a)/pi))
    end function points_of

    pure subroutine clear(well)
        type(well_t), intent(inout) :: well
        well%tau_hat = 0; well%action_hat = 0; well%drift_hat = 0; well%binormal_hat = 0
    end subroutine clear

    !> Point j of n of a well and its weight
    pure subroutine place(well, j, n, th, dth)
        type(well_t), intent(in) :: well
        integer, intent(in) :: j, n
        real(dp), intent(out) :: th, dth
        real(dp) :: t
        t = pi*((j - 0.5_dp)/n - 0.5_dp)
        th = (well%theta_a + well%theta_b)/2 + (well%theta_b - well%theta_a)/2*sin(t)
        dth = (well%theta_b - well%theta_a)/2*cos(t)*pi/n
    end subroutine place

    !> Part of the point th with the field b = [B, dB/ds, dB/dtheta, dB/dphi]
    pure subroutine add(surf, phi0, eta, th, dth, b, well)
        type(boozer_surface_t), intent(in) :: surf
        real(dp), intent(in) :: phi0, eta, th, dth, b(4)
        type(well_t), intent(inout) :: well
        real(dp) :: theta_rate, s_rate, action, alpha_rate
        ! The outermost of n points lie 1/n^2 of the well from its ends, in
        ! a long well closer than rounding. Their weight is of this order too.
        if (1 - eta*b(1) <= 0) return
        call orbit_wells_rates(eta, b(1), b(3), b(4), surf%g_cov, surf%i_cov, surf%iota, &
            surf%psi_prime, theta_rate, s_rate, action)
        ! theta_rate = h_theta sqrt(1 - eta B) vanishes at the turning
        ! points like cos(t), so dth/theta_rate stays finite.
        well%tau_hat = well%tau_hat + 2*dth/theta_rate
        well%action_hat = well%action_hat + 2*action*dth
        well%drift_hat = well%drift_hat + 2*s_rate*dth/theta_rate
        call orbit_wells_binormal(eta, b(1), b(2), surf%g_cov, surf%i_cov, &
            surf%g_cov_s, surf%i_cov_s, surf%iota, surf%psi_prime, alpha_rate)
        well%binormal_hat = well%binormal_hat &
            + 2*(alpha_rate - surf%diota_ds*s_rate*(phi0 + th/surf%iota))*dth/theta_rate
    end subroutine add

    !> Maximum (maximum = .true.) or minimum of B on [lo, hi] along the line by
    !> golden-section search to rounding.
    real(dp) function extremum(line, lo, hi, maximum) result(th)
        type(orbit_line_t), intent(in) :: line
        real(dp), intent(in) :: lo, hi
        logical, intent(in) :: maximum
        real(dp), parameter :: r = (sqrt(5.0_dp) - 1)/2
        real(dp) :: a, b, c, d, fc, fd, sgn
        integer :: it
        sgn = merge(-1.0_dp, 1.0_dp, maximum)
        a = lo; b = hi
        c = b - r*(b - a); d = a + r*(b - a)
        fc = sgn*line_b(line, c); fd = sgn*line_b(line, d)
        do it = 1, 200
            if (b - a <= 8*epsilon(1.0_dp)*max(1.0_dp, abs(a))) exit
            if (fc < fd) then
                b = d; d = c; fd = fc
                c = b - r*(b - a); fc = sgn*line_b(line, c)
            else
                a = c; c = d; fc = fd
                d = a + r*(b - a); fd = sgn*line_b(line, d)
            end if
        end do
        th = (a + b)/2
    end function extremum

    !> Root of 1 - eta B between lo and hi by bisection to rounding.
    real(dp) function turning(line, eta, lo, hi) result(th)
        type(orbit_line_t), intent(in) :: line
        real(dp), intent(in) :: eta, lo, hi
        real(dp) :: a, b, fa, fm
        integer :: it
        a = lo; b = hi
        fa = 1 - eta*line_b(line, a)
        do it = 1, 200
            th = (a + b)/2
            fm = 1 - eta*line_b(line, th)
            if ((fm > 0) .eqv. (fa > 0)) then
                a = th; fa = fm
            else
                b = th
            end if
            if (b - a <= 4*epsilon(1.0_dp)*max(1.0_dp, abs(th))) exit
        end do
        th = (a + b)/2
    end function turning

end module milca_orbit_wells
