!> The measure Gamma_c of the confinement of fast trapped particles on a 3D
!! Boozer surface (docs/wall-loads.md, "Fast measures of the losses"), Nemov et
!! al., Phys. Plasmas 15, 052501 (2008), in the form of Velasco et al., Nucl.
!! Fusion 61, 116059 (2021), equations (14) and (16),
!!   Gamma_c = pi/(4 sqrt 2) <int dlambda B/sqrt(1 - lambda B) gamma_c^2>
!!           = pi/(4 sqrt 2) int dlambda sum_wells v tau gamma_c^2/2/int dl/B,
!!   gamma_c = (2/pi) arctan(<s_dot>/<alpha_dot>),
!! with the bounce time tau and the bounce averages of the drifts across the
!! surface and across the field lines in it, alpha = theta - iota phi_B. The
!! shear part of <alpha_dot> counts from the middle of the well, so that equal
!! wells on different turns of the field line have equal drifts.
module milca_wells_gamma_c
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_legendre
    use milca_boozer_file, only: boozer_surface_t, boozer_frame_t, boozer_frame
    use milca_orbit_wells, only: well_t, orbit_line_t, orbit_line, orbit_wells_find, &
        orbit_well_integrals, orbit_wells_samples
    implicit none
    private
    public :: wells_gamma_c
    real(dp), parameter :: pi = 4*atan(1.0_dp)
contains
    !> Gamma_c over n_turns poloidal turns from phi_B = phi0 at theta = 0, with
    !> n_level Gauss levels in 1/lambda on each of n_panel panels and n_gauss points
    !> per pi of the length of a well. Wells cut by the ends of the line are left out.
    !> error is the sum of the changes with half the turns, half the levels and half the points.
    recursive subroutine wells_gamma_c(surf, phi0, n_turns, n_panel, n_level, n_gauss, gamma_c, &
            status, error)
        type(boozer_surface_t), intent(in) :: surf
        real(dp), intent(in) :: phi0
        integer, intent(in) :: n_turns, n_panel, n_level, n_gauss
        real(dp), intent(out) :: gamma_c
        real(dp), intent(out), optional :: error
        real(dp) :: nearby(3)
        integer, intent(out) :: status
        real(dp), allocatable :: x(:), w(:)
        type(well_t), allocatable :: wells(:)
        type(boozer_frame_t) :: fr
        type(orbit_line_t) :: track
        real(dp) :: q, theta_hi, lowest, highest, line, lo, hi, top, total, middle, ratio
        integer :: p, k, j, n, samples
        status = 1
        gamma_c = 0
        if (n_turns < 1 .or. n_level < 1 .or. n_panel < 1 .or. surf%iota == 0) return
        q = 1/surf%iota
        theta_hi = 2*pi*n_turns
        samples = orbit_wells_samples(surf)
        n = samples*n_turns
        lowest = huge(1.0_dp); highest = 0; line = 0
        !$omp parallel do private(fr) reduction(+:line) reduction(min:lowest) reduction(max:highest)
        do j = 1, n
            fr = boozer_frame(surf, theta_hi*(j - 0.5_dp)/n, phi0 + q*theta_hi*(j - 0.5_dp)/n)
            lowest = min(lowest, fr%bmod); highest = max(highest, fr%bmod)
            ! dl/B = (G + iota I) dphi_B/B^2
            line = line + abs((surf%g_cov + surf%iota*surf%i_cov)*q)*theta_hi/n/fr%bmod**2
        end do
        !$omp end parallel do
        call orbit_line(surf, phi0, 0.0_dp, theta_hi, samples, track)
        allocate (x(n_level), w(n_level))
        call gauss_legendre(n_level, x, w)
        total = 0
        ! Panels in 1/lambda cluster towards the largest |B|, where the wells grow long.
        do p = 1, n_panel
            lo = lowest + (highest - lowest)*(1 - 0.5_dp**(p - 1))
            hi = lowest + (highest - lowest)*(1 - 0.5_dp**p)
            if (p == n_panel) hi = highest
            !$omp parallel do default(shared) private(k, j, top, wells, middle, ratio) &
            !$omp reduction(+:total) schedule(dynamic)
            do k = 1, n_level
                top = lo + (hi - lo)*(x(k) + 1)/2
                call orbit_wells_find(track, 1/top, wells)
                do j = 1, size(wells)
                    call orbit_well_integrals(surf, track, 1/top, n_gauss, wells(j))
                    middle = phi0 + q*(wells(j)%theta_a + wells(j)%theta_b)/2
                    ratio = 2/pi*atan2(abs(wells(j)%drift_hat), &
                        abs(wells(j)%binormal_hat + surf%diota_ds*middle*wells(j)%drift_hat))
                    ! dlambda = d(1/lambda) lambda^2
                    total = total + (hi - lo)/2*w(k)/top**2*abs(wells(j)%tau_hat)/2*ratio**2
                end do
            end do
            !$omp end parallel do
        end do
        gamma_c = pi/(4*sqrt(2.0_dp))*total/line
        status = 0
        if (.not. present(error)) return
        error = huge(1.0_dp); status = 1
        if (min(n_turns, n_level, n_gauss) < 2) return
        call wells_gamma_c(surf, phi0, n_turns/2, n_panel, n_level, n_gauss, nearby(1), status)
        if (status == 0) call wells_gamma_c(surf, phi0, n_turns, n_panel, n_level/2, n_gauss, &
            nearby(2), status)
        if (status == 0) call wells_gamma_c(surf, phi0, n_turns, n_panel, n_level, n_gauss/2, &
            nearby(3), status)
        if (status == 0) error = sum(abs(gamma_c - nearby))
    end subroutine wells_gamma_c
end module milca_wells_gamma_c
