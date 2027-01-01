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
!! removes the inverse square-root singularity, and Gauss-Legendre points in t.
!! Lengths in m, B in T, angles in rad.
module milca_orbit_wells
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_legendre
    use milca_boozer_file, only: boozer_surface_t, boozer_frame_t, boozer_frame
    use milca_orbit_spectrum_leaves, only: orbit_wells_rates, orbit_wells_binormal
    implicit none
    private
    public :: well_t, orbit_wells_find, orbit_well_integrals, orbit_wells_samples

    real(dp), parameter :: pi = 4*atan(1.0_dp)

    !> Turning points theta_a < theta_b of one well and its integrals:
    !> tau_hat = v tau [m], action_hat = J/(m v) [m] and drift_hat =
    !> <s_dot> tau v/(m v^2/(2 Z e)) [m/(T m^2)] and binormal_hat =
    !> <alpha_dot> tau v/(m v^2/(2 Z e)) [m/(T m^2)].
    type :: well_t
        real(dp) :: theta_a = 0, theta_b = 0
        real(dp) :: tau_hat = 0, action_hat = 0, drift_hat = 0, binormal_hat = 0
    end type

contains

    !> Samples per poloidal turn that give eight to the shortest wave of B along the line, whose
    !> phase is m theta - n nper phi_B. A fixed number misses wells where a turn crosses many field
    !> periods.
    pure integer function orbit_wells_samples(surf) result(n)
        type(boozer_surface_t), intent(in) :: surf
        n = max(64, 8*ceiling(maxval(abs(surf%m - surf%n*surf%nper/surf%iota))))
    end function orbit_wells_samples

    !> All wells of eta along phi_B = phi0 + q theta, theta in
    !> [theta_lo, theta_hi], that close inside the range. n_sample samples
    !> per 2 pi locate the extrema of B, which golden-section search refines
    !> and adds to the samples: between consecutive extrema B is monotone, so
    !> every turning point is bracketed, also next to a barrier that barely
    !> reaches 1/eta. Bisection then refines the turning points.
    subroutine orbit_wells_find(surf, phi0, eta, theta_lo, theta_hi, n_sample, wells)
        type(boozer_surface_t), intent(in) :: surf
        real(dp), intent(in) :: phi0, eta, theta_lo, theta_hi
        integer, intent(in) :: n_sample
        type(well_t), allocatable, intent(out) :: wells(:)
        real(dp), allocatable :: th(:), f(:), u(:), bu(:)
        type(well_t), allocatable :: tmp(:)
        real(dp) :: a
        integer :: n, k, nw, m
        logical :: open_well

        n = max(8, ceiling(n_sample*(theta_hi - theta_lo)/(2*pi)))
        allocate (u(0:n), bu(0:n))
        do k = 0, n
            u(k) = theta_lo + (theta_hi - theta_lo)*k/n
            bu(k) = field_b(surf, phi0, u(k))
        end do
        allocate (th(0:2*n), f(0:2*n), tmp(2*n))
        m = 0
        th(0) = u(0)
        do k = 1, n
            if (k < n) then
                if ((bu(k) - bu(k - 1))*(bu(k + 1) - bu(k)) <= 0) then
                    m = m + 1
                    th(m) = extremum(surf, phi0, u(k - 1), u(k + 1), bu(k) >= bu(k - 1))
                end if
            end if
            if (th(m) < u(k)) then
                m = m + 1
                th(m) = u(k)
            end if
        end do
        do k = 0, m
            f(k) = 1 - eta*field_b(surf, phi0, th(k))
        end do
        nw = 0
        open_well = .false.
        a = 0
        do k = 1, m
            if (f(k - 1) <= 0 .and. f(k) > 0) then
                a = turning(surf, phi0, eta, th(k - 1), th(k))
                open_well = .true.
            else if (f(k - 1) > 0 .and. f(k) <= 0 .and. open_well) then
                nw = nw + 1
                tmp(nw)%theta_a = a
                tmp(nw)%theta_b = turning(surf, phi0, eta, th(k - 1), th(k))
                open_well = .false.
            end if
        end do
        wells = tmp(1:nw)
    end subroutine orbit_wells_find

    !> The integrals of one well with n_gauss points per pi of its length.
    subroutine orbit_well_integrals(surf, phi0, eta, n_gauss, well)
        type(boozer_surface_t), intent(in) :: surf
        real(dp), intent(in) :: phi0, eta
        integer, intent(in) :: n_gauss
        type(well_t), intent(inout) :: well
        real(dp), allocatable :: x(:), w(:)
        type(boozer_frame_t) :: fr
        real(dp) :: c, h, t, th, dth, root, theta_rate, s_rate, action, q, alpha_rate
        integer :: n, j

        q = 1/surf%iota
        c = (well%theta_a + well%theta_b)/2
        h = (well%theta_b - well%theta_a)/2
        n = max(16, ceiling(n_gauss*2*h/pi))
        allocate (x(n), w(n))
        call gauss_legendre(n, x, w)
        well%tau_hat = 0
        well%action_hat = 0
        well%drift_hat = 0
        well%binormal_hat = 0
        do j = 1, n
            t = x(j)*pi/2
            th = c + h*sin(t)
            dth = h*cos(t)*w(j)*pi/2
            fr = boozer_frame(surf, th, phi0 + q*th)
            ! The outermost of n points lie 1/n^2 of the well from its ends, in
            ! a long well closer than rounding. Their weight is of this order too.
            if (1 - eta*fr%bmod <= 0) cycle
            call orbit_wells_rates(eta, fr%bmod, fr%bmod_t, fr%bmod_p, surf%g_cov, &
                surf%i_cov, surf%iota, surf%psi_prime, theta_rate, s_rate, action)
            ! theta_rate = h_theta sqrt(1 - eta B) vanishes at the turning
            ! points like cos(t), so dth/theta_rate stays finite.
            root = theta_rate
            well%tau_hat = well%tau_hat + 2*dth/root
            well%action_hat = well%action_hat + 2*action*dth
            well%drift_hat = well%drift_hat + 2*s_rate*dth/root
            call orbit_wells_binormal(eta, fr%bmod, fr%bmod_s, surf%g_cov, surf%i_cov, &
                surf%g_cov_s, surf%i_cov_s, surf%iota, surf%psi_prime, alpha_rate)
            well%binormal_hat = well%binormal_hat &
                + 2*(alpha_rate - surf%diota_ds*s_rate*(phi0 + q*th))*dth/root
        end do
    end subroutine orbit_well_integrals

    !> Maximum (maximum = .true.) or minimum of B on [lo, hi] along the line by
    !> golden-section search to rounding.
    real(dp) function extremum(surf, phi0, lo, hi, maximum) result(th)
        type(boozer_surface_t), intent(in) :: surf
        real(dp), intent(in) :: phi0, lo, hi
        logical, intent(in) :: maximum
        real(dp), parameter :: r = (sqrt(5.0_dp) - 1)/2
        real(dp) :: a, b, c, d, fc, fd, sgn
        integer :: it
        sgn = merge(-1.0_dp, 1.0_dp, maximum)
        a = lo; b = hi
        c = b - r*(b - a); d = a + r*(b - a)
        fc = sgn*field_b(surf, phi0, c); fd = sgn*field_b(surf, phi0, d)
        do it = 1, 200
            if (b - a <= 8*epsilon(1.0_dp)*max(1.0_dp, abs(a))) exit
            if (fc < fd) then
                b = d; d = c; fd = fc
                c = b - r*(b - a); fc = sgn*field_b(surf, phi0, c)
            else
                a = c; c = d; fc = fd
                d = a + r*(b - a); fd = sgn*field_b(surf, phi0, d)
            end if
        end do
        th = (a + b)/2
    end function extremum

    real(dp) function field_b(surf, phi0, theta) result(b)
        type(boozer_surface_t), intent(in) :: surf
        real(dp), intent(in) :: phi0, theta
        type(boozer_frame_t) :: fr
        fr = boozer_frame(surf, theta, phi0 + theta/surf%iota)
        b = fr%bmod
    end function field_b

    !> Root of 1 - eta B between lo and hi by bisection to rounding.
    real(dp) function turning(surf, phi0, eta, lo, hi) result(th)
        type(boozer_surface_t), intent(in) :: surf
        real(dp), intent(in) :: phi0, eta, lo, hi
        real(dp) :: a, b, fa, fm
        integer :: it
        a = lo; b = hi
        fa = 1 - eta*field_b(surf, phi0, a)
        do it = 1, 200
            th = (a + b)/2
            fm = 1 - eta*field_b(surf, phi0, th)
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
