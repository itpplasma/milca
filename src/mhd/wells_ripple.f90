!> 1/nu transport of trapped particles in the wells of a 3D Boozer surface
!! (P1h stage A2, docs/alfven.md): the effective ripple of Nemov et al.,
!! Phys. Plasmas 6, 4622 (1999),
!!   eps^(3/2) = (pi R0^2/(8 sqrt 2)) (int dphi/B^2)/(int dphi |grad psi|/B^2)^2
!!               int db' sum_wells H^2/I,
!!   I = int dphi sqrt(1 - B/(B0 b'))/B^2,
!!   H = int dphi sqrt(1 - B/(B0 b'))/B^2 (4 B0/B - 1/b') k/sqrt(b'),
!! along the field line phi_B = phi0 + q theta, with b' in [B_min, B_max]/B0,
!! k = (G dB/dtheta - I dB/dphi_B)/(G + iota I) = |grad psi| k_G and
!! |grad psi| = psi' |grad s|. Each well is the region between two turning
!! points of one level, so merged wells need no matching: H is the bounce
!! drift <s_dot> tau integrated over the levels below b'.
module milca_wells_ripple
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_legendre
    use milca_boozer_file, only: boozer_surface_t, boozer_frame_t, boozer_frame, &
        boozer_point_t, boozer_point
    use milca_orbit_wells, only: well_t, orbit_wells_find, orbit_wells_samples
    implicit none
    private
    public :: wells_eps_eff
    real(dp), parameter :: pi = 4*atan(1.0_dp)
contains
    !> eps_eff^(3/2) for the reference radius r0 [m] and field b0 [T] over
    !> n_turns poloidal turns from phi_B = phi0 at theta = 0, with n_eta
    !> Gauss levels in b' on each of n_panel panels and n_gauss points per pi
    !> of well length. Wells cut by the ends of the line are left out. error is the sum of the
    !> changes with half the turns, half the levels and half the points, each a calculation more.
    recursive subroutine wells_eps_eff(surf, r0, b0, phi0, n_turns, n_panel, n_eta, n_gauss, &
            eps32, status, error)
        type(boozer_surface_t), intent(in) :: surf
        real(dp), intent(in) :: r0, b0, phi0
        integer, intent(in) :: n_turns, n_panel, n_eta, n_gauss
        real(dp), intent(out) :: eps32
        real(dp), intent(out), optional :: error
        real(dp) :: nearby(3)
        integer, intent(out) :: status
        real(dp), allocatable :: xe(:), we(:)
        type(well_t), allocatable :: wells(:)
        real(dp) :: q, theta_hi, bmin, bmax, y2, y3, total, lo, hi, bp, lam, h, ri
        integer :: p, k, j, n, samples
        status = 1
        eps32 = 0
        if (n_turns < 1 .or. n_eta < 1 .or. n_panel < 1 .or. surf%iota == 0) return
        q = 1/surf%iota
        theta_hi = 2*pi*n_turns
        ! Line averages and the extrema of B.
        samples = orbit_wells_samples(surf)
        n = samples*n_turns
        y2 = 0; y3 = 0; bmin = huge(1.0_dp); bmax = 0
        !$omp parallel do reduction(+:y2, y3) reduction(min:bmin) reduction(max:bmax)
        do j = 1, n
            call line_sample(theta_hi*(j - 0.5_dp)/n, theta_hi/n, y2, y3, bmin, bmax)
        end do
        !$omp end parallel do
        allocate (xe(n_eta), we(n_eta))
        call gauss_legendre(n_eta, xe, we)
        total = 0
        ! Panels in b' cluster towards B_max, where the wells grow long.
        do p = 1, n_panel
            lo = bmin + (bmax - bmin)*(1 - 0.5_dp**(p - 1))
            hi = bmin + (bmax - bmin)*(1 - 0.5_dp**p)
            if (p == n_panel) hi = bmax
            !$omp parallel do default(shared) private(k, j, bp, lam, wells, h, ri) &
            !$omp reduction(+:total) schedule(dynamic)
            do k = 1, n_eta
                bp = (lo + (hi - lo)*(xe(k) + 1)/2)/b0
                lam = 1/(bp*b0)
                call orbit_wells_find(surf, phi0, lam, 0.0_dp, theta_hi, samples, wells)
                do j = 1, size(wells)
                    call well_h_i(wells(j), lam, h, ri)
                    if (ri > 0) total = total + (hi - lo)/(2*b0)*we(k)*h*h/ri
                end do
            end do
            !$omp end parallel do
        end do
        eps32 = pi*r0**2/(8*sqrt(2.0_dp))*y2/y3**2*total
        status = 0
        if (.not. present(error)) return
        error = huge(1.0_dp); status = 1
        if (min(n_turns, n_eta, n_gauss) < 2) return
        call wells_eps_eff(surf, r0, b0, phi0, n_turns/2, n_panel, n_eta, n_gauss, nearby(1), &
            status)
        if (status == 0) call wells_eps_eff(surf, r0, b0, phi0, n_turns, n_panel, n_eta/2, &
            n_gauss, nearby(2), status)
        if (status == 0) call wells_eps_eff(surf, r0, b0, phi0, n_turns, n_panel, n_eta, &
            n_gauss/2, nearby(3), status)
        if (status == 0) error = sum(abs(eps32 - nearby))
    contains
        subroutine line_sample(theta, w, y2, y3, bmin, bmax)
            real(dp), intent(in) :: theta, w
            real(dp), intent(inout) :: y2, y3, bmin, bmax
            type(boozer_point_t) :: pt
            pt = boozer_point(surf, theta, phi0 + q*theta)
            ! |dphi| = |q| dtheta: iota is negative in a left-handed chart.
            y2 = y2 + abs(q)*w/pt%bmod**2
            y3 = y3 + abs(q)*w*abs(surf%psi_prime)*pt%grad_s/pt%bmod**2
            bmin = min(bmin, pt%bmod); bmax = max(bmax, pt%bmod)
        end subroutine line_sample

        subroutine well_h_i(well, lam, h, ri)
            ! theta = c + d sin t removes the square root at the turning points.
            type(well_t), intent(in) :: well
            real(dp), intent(in) :: lam
            real(dp), intent(out) :: h, ri
            real(dp), allocatable :: x(:), w(:)
            type(boozer_frame_t) :: fr
            real(dp) :: c, d, th, dphi, root, kg
            integer :: n, i
            c = (well%theta_a + well%theta_b)/2
            d = (well%theta_b - well%theta_a)/2
            n = max(16, ceiling(n_gauss*2*d/pi))
            allocate (x(n), w(n))
            call gauss_legendre(n, x, w)
            h = 0; ri = 0
            do i = 1, n
                th = c + d*sin(x(i)*pi/2)
                dphi = abs(q)*d*cos(x(i)*pi/2)*w(i)*pi/2
                fr = boozer_frame(surf, th, phi0 + q*th)
                root = sqrt(max(0.0_dp, 1 - lam*fr%bmod))
                kg = (surf%g_cov*fr%bmod_t - surf%i_cov*fr%bmod_p) &
                    /(surf%g_cov + surf%iota*surf%i_cov)
                ri = ri + dphi*root/fr%bmod**2
                h = h + dphi*root/fr%bmod**2*(4*b0/fr%bmod - lam*b0)*kg*sqrt(lam*b0)
            end do
        end subroutine well_h_i
    end subroutine wells_eps_eff
end module milca_wells_ripple
