module milca_flux_map_error
    !! Error of a solved direct flux map from the same solve in two poorer spaces, as that of the inverse map
    !! (milca_nested_error, docs/spline-fourier-map.md#error-bands).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_integrals, SF_OK
    use milca_spline_fourier_flux_map, only: sfu_map_t, sfu_energy, sfu_surface_point, SFU_OK, SFU_NOT_FOUND
    implicit none
    private
    public :: sfu_quantities, sfu_distance

    real(dp), parameter :: pi = acos(-1.0_dp)
contains

    subroutine sfu_quantities(fm, chart, q, area, status)
        !! Magnetic and pressure energy (T^2 m^3), volume (m^3) and axis radius (m) of the direct map on its chart, and
        !! the mean area (m^2) of the section.
        type(sfu_map_t), intent(inout) :: fm
        type(sf_map_t), intent(in) :: chart
        real(dp), intent(out) :: q(4), area
        integer, intent(out) :: status
        real(dp) :: energy, unused(3), rz(2)
        integer :: k
        q = 0
        call sf_map_integrals(chart, q(3), area, unused(1), unused(2), unused(3), status)
        if (status /= SF_OK) return
        call sfu_energy(fm, energy, status, magnetic=q(1))
        if (status /= SFU_OK) return
        q(2) = q(1) - energy
        do k = 0, 63
            call sfu_surface_point(fm, chart, 0.0_dp, 0.0_dp, 2*pi*k/(64*chart%nfp), rz, status)
            if (status /= SFU_OK) return
            q(4) = q(4) + rz(1)/64
        end do
    end subroutine sfu_quantities

    subroutine sfu_distance(first, chart, second, second_chart, distance, status)
        !! Root mean square of the normal distance (m) in the planes phi = const of the flux surfaces of the two direct
        !! maps, uniform in rho and the angles, linear in the difference of the maps.
        type(sfu_map_t), intent(in) :: first, second
        type(sf_map_t), intent(in) :: chart, second_chart
        real(dp), intent(out) :: distance
        integer, intent(out) :: status
        integer, parameter :: nr = 12
        real(dp) :: x(2), y(2), ahead(2), behind(2), t(2), total, angle, step, phi, s
        integer :: i, j, k, nt, np, st(4), missing
        nt = 2*chart%mpol + 4; np = 2*chart%ntor + 1
        step = 2*pi/nt/20
        total = 0; missing = 0
        !$omp parallel do collapse(3) default(none) shared(first, chart, second, second_chart, nt, np, step) &
        !$omp private(i, j, k, x, y, ahead, behind, t, angle, phi, s, st) reduction(+:total, missing)
        do i = 1, nr
            do j = 1, np
                do k = 1, nt
                    s = (real(i, dp)/nr)**2; angle = 2*pi*(k - 0.5_dp)/nt; phi = 2*pi*(j - 0.5_dp)/(np*chart%nfp)
                    call sfu_surface_point(first, chart, s, angle, phi, x, st(1))
                    call sfu_surface_point(first, chart, s, angle + step, phi, ahead, st(2))
                    call sfu_surface_point(first, chart, s, angle - step, phi, behind, st(3))
                    call sfu_surface_point(second, second_chart, s, angle, phi, y, st(4))
                    if (any(st /= SFU_OK)) then
                        missing = missing + 1
                        cycle
                    end if
                    t = ahead - behind
                    total = total + ((y(1) - x(1))*t(2) - (y(2) - x(2))*t(1))**2/sum(t**2)
                end do
            end do
        end do
        distance = sqrt(total/(nr*np*nt))
        status = merge(SFU_OK, SFU_NOT_FOUND, missing == 0)
    end subroutine sfu_distance
end module milca_flux_map_error
