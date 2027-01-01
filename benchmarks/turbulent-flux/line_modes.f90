!> Linear modes of milca_gk_turbulent_flux at all wave numbers for many field lines (README.md).
!! usage: line_modes CASES FIRST LAST STRIDE > MODES_CSV
!! CASES, written by line_cases.py and turbulent_flux_runs.f90: unformatted stream, integers n_case, n_points, n_species, then
!! per case as doubles turns, dl, line(8, n_points) and for every species charge, density,
!! temperature, mass, fprim, tprim, nu, boltzmann. Cases FIRST, FIRST + STRIDE, ... up to LAST.
!! A row: case, k_x/k_y, k_y rho_i, mode, growth rate, frequency, heat flux of ions, heat and
!! particle flux of electrons per k_y <|phi|^2>, and with <.> = int .|phi|^2 dl/B/int |phi|^2 dl/B
!! the length int |phi|^2 dl/B/(max |phi|^2 <1/B>), <k_perp^2>/k_y^2, <k_perp^2/B^2>/k_y^2,
!! <|grad x|^2>, <|d phi/dl|^2>/<|phi|^2>, the length (int |phi|^2)^2/int |phi|^4 and
!! the curvature drift <kappa_y>
program line_modes
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use milca_gk_line, only: gk_species_t, gk_line_t, gk_line_setup, gk_line_flux
    use milca_gk_turbulent_flux, only: gk_turbulent_flux, gk_tracks_t, k_binormal, k_radial, &
        binormal, radial, branches
    implicit none
    character(512) :: path, word
    integer :: limits(3), count, points, kinds, unit, i, c, status
    integer(int64) :: record
    real(dp) :: head(2)
    real(dp), allocatable :: line(:, :), raw(:, :), flux(:, :, :)
    type(gk_species_t), allocatable :: s(:)
    type(gk_tracks_t) :: tracks

    call get_command_argument(1, path)
    do i = 1, 3
        call get_command_argument(i + 1, word)
        read (word, *) limits(i)
    end do
    open (newunit=unit, file=trim(path), access='stream', form='unformatted', status='old', action='read')
    read (unit) count, points, kinds
    allocate (line(8, points), raw(8, kinds), s(kinds), flux(2, 3, kinds))
    record = 8_int64*(2 + 8*points + 8*kinds)
    do c = limits(1), min(limits(2), count), limits(3)
        read (unit, pos=13 + (c - 1)*record) head, line, raw
        do i = 1, kinds
            s(i) = gk_species_t(raw(1, i), raw(2, i), raw(3, i), raw(4, i), raw(5, i), raw(6, i), &
                raw(7, i), boltzmann=raw(8, i) > 0)
        end do
        if (allocated(tracks%omega)) deallocate (tracks%omega, tracks%phi)
        tracks%carrier = 0
        call gk_turbulent_flux(line, head(2), head(1), s, flux, status, tracks)
        print '(i0, ",total,", i0, 2(",", es12.5))', c, status, heat(1), heat(kinds)
        if (any(tracks%carrier > 0)) call modes()
    end do
contains
    real(dp) function heat(k)
        integer, intent(in) :: k
        heat = sum(flux(2, :, k)*[1.0_dp, s(k)%fprim, s(k)%tprim])
    end function heat

    subroutine modes()
        type(gk_line_t) :: t
        real(dp) :: ion, ky, one(2, 3), kin(3), x, moment(7)
        real(dp) :: density(points), slope(points), shifted(8, points)
        integer :: i, j, q
        ion = sqrt(s(1)%temperature*s(1)%mass)/abs(s(1)%charge)
        do i = 1, radial
            if (all(aimag(tracks%omega(:, i, :)) <= 0)) cycle
            x = k_radial(i)
            shifted = line
            shifted(3, :) = line(3, :) + 2*x*line(4, :) + x**2*line(2, :)
            shifted(5:6, :) = line(5:6, :) + x*line(7:8, :)
            t%dl = head(2); t%bmag = line(1, :); t%wave2 = shifted(3, :)/line(1, :)**2
            t%curvature = shifted(5, :); t%gradb = shifted(6, :)
            call gk_line_setup(t, 14, 6, 10, max(1, nint(head(1))))
            do j = 1, binormal
                ky = k_binormal(j)/ion
                do q = 1, branches
                    if (aimag(tracks%omega(q, i, j)) <= 0) cycle
                    associate (phi => tracks%phi(:, q, i, j), omega => tracks%omega(q, i, j))
                        kin = 0
                        call gk_line_flux(t, s(1), ky, omega, phi, one)
                        kin(1) = sum(one(2, :)*[1.0_dp, s(1)%fprim, s(1)%tprim])*s(1)%temperature
                        if (kinds > 1) then
                            if (.not. s(2)%boltzmann) then
                                call gk_line_flux(t, s(2), ky, omega, phi, one)
                                kin(2) = sum(one(2, :)*[1.0_dp, s(2)%fprim, s(2)%tprim]) &
                                    *s(2)%temperature
                                kin(3) = sum(one(1, :)*[1.0_dp, s(2)%fprim, s(2)%tprim])
                            end if
                        end if
                        density = abs(phi)**2/line(1, :)
                        slope = 0
                        slope(2:points - 1) = abs(phi(3:) - phi(:points - 2))**2/(2*head(2))**2/line(1, 2:points - 1)
                        moment = [sum(density)/maxval(abs(phi))**2/sum(1/line(1, :))*points*head(2), &
                            sum(density*shifted(3, :))/sum(density), &
                            sum(density*t%wave2)/sum(density), &
                            sum(density*line(2, :))/sum(density), sum(slope)/sum(density), &
                            sum(abs(phi)**2)**2/sum(abs(phi)**4)*head(2), &
                            sum(density*line(5, :))/sum(density)]
                        print '(i0, 2(",", f0.3), ",", i0, 12(",", es11.4))', c, x, ky, q, &
                            aimag(omega), real(omega), kin, moment
                    end associate
                end do
            end do
        end do
    end subroutine modes
end program line_modes
