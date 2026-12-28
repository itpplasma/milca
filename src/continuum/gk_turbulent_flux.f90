module milca_gk_turbulent_flux
    !! Turbulent particle and heat fluxes of all species on a field line from its linear modes
    !! (docs/gyrokinetics.md, "Turbulent fluxes"). Units of milca_gk_line: fluxes over
    !! n_e v_ref (rho_ref/a)^2 and n_e T_ref v_ref (rho_ref/a)^2. With W the quasilinear flux per
    !! <|phi|^2>, gamma > 0 the growth rate and l the length of the mode over one turn,
    !!   flux = C int d ln k_y max_(k_x) W (gamma/k_y)^2 l,   l = turns <|phi|^2>/max |phi|^2.   (1)
    !! The k_x that carries most heat counts. C is the median over the nonlinear CGYRO runs of
    !! benchmarks/turbulent-flux. (1) holds for x with the toroidal flux pi x^2 B_ref. On a line of
    !! gk_miller_line the fluxes have to be multiplied by unit_field, the square of the ratio of
    !! this x and the half width.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_line, only: gk_line_t, gk_species_t, gk_line_setup, gk_line_modes, gk_line_root, &
        gk_line_flux
    implicit none
    private
    public :: gk_tracks_t, gk_turbulent_flux, gk_electron_scale

    integer, parameter, public :: binormal = 11, radial = 9
    !> k_y rho_i of the first species and k_x/k_y
    real(dp), parameter, public :: k_binormal(binormal) = [0.05_dp, 0.1_dp, 0.15_dp, 0.2_dp, &
        0.27_dp, 0.35_dp, 0.47_dp, 0.62_dp, 0.8_dp, 1.05_dp, 1.4_dp]
    real(dp), parameter, public :: k_radial(radial) = [-2.0_dp, -1.0_dp, -0.5_dp, -0.25_dp, 0.0_dp, &
        0.25_dp, 0.5_dp, 1.0_dp, 2.0_dp]
    real(dp), parameter, public :: saturation = 26.5_dp
    real(dp), parameter, public :: saturation_electron = 135.0_dp !! C of gk_electron_scale

    !> Leading mode at every wave number, start of the next call
    type :: gk_tracks_t
        complex(dp), allocatable :: omega(:, :), phi(:, :, :) !! (k_x, k_y), (z, k_x, k_y)
        integer :: carrier(binormal) = 0 !! k_x that carries the heat, 0 where all are stable
        logical :: search = .false. !! the next call searches for further modes
    end type gk_tracks_t
contains
    subroutine gk_turbulent_flux(line, dl, turns, species, flux, status, tracks, spectrum, &
            constant, beta)
        !! line and dl of field_line or gk_miller_line over the given number of poloidal turns,
        !! with the same number of points on each. flux(:, i, s): particles and heat of species s
        !! by the drives omega Z/T, f and t of gk_line_flux, so that f and t act as they do on a
        !! trace species. tracks: modes of a near state, followed instead of a new search at the k_x
        !! that carried the heat and its neighbours, unless tracks%search asks for both.
        !! spectrum: heat of all species at every k_y per unit ln k_y. constant: C of (1).
        !! beta of gk_line_t: magnetic fluctuations take part, and tracks hold both fields
        real(dp), intent(in) :: line(:, :), dl, turns
        type(gk_species_t), intent(in) :: species(:)
        real(dp), intent(out) :: flux(:, :, :)
        integer, intent(out) :: status
        type(gk_tracks_t), intent(inout), optional :: tracks
        real(dp), intent(out), optional :: spectrum(binormal)
        real(dp), intent(in), optional :: constant, beta
        integer, parameter :: columns = 14, nodes = 40, passes = radial + binormal
        real(dp), parameter :: tolerance = 1e-6_dp, faster = 1.001_dp
        real(dp) :: part(2, 3, size(species)), best(2, 3, size(species), binormal), top(binormal)
        real(dp) :: ky, heat, factor, ion, step, amplitude, pressure, reach
        integer :: n
        complex(dp) :: w(columns), omega(radial, binormal)
        complex(dp), allocatable :: phi(:, :), mode(:, :, :), form(:, :, :), shape_before(:, :, :)
        type(gk_line_t) :: t
        complex(dp) :: near(radial, binormal)
        complex(dp) :: before(radial, binormal)
        integer :: job, i, j, a, b, s, st, count, failed, carrier(binormal), centre(binormal), pass, &
            first
        logical :: follow, known, contour, fresh(radial, binormal)
        !> A search starts at drives stronger by these factors, where the modes grow well above the
        !! lower edge of the contour, and follows the modes down
        real(dp), parameter :: stronger(4) = [1.5_dp, 1.25_dp, 1.1_dp, 1.0_dp]
        type(gk_species_t) :: driven(size(species))
        integer :: stage
        ion = sqrt(species(1)%temperature*species(1)%mass)/abs(species(1)%charge)
        amplitude = saturation
        if (present(constant)) amplitude = constant
        pressure = 0
        if (present(beta)) pressure = beta
        n = size(line, 2)*merge(2, 1, pressure > 0)
        allocate (phi(n, columns), mode(n, radial, binormal), form(n, radial, binormal), &
            shape_before(n, radial, binormal))
        ! Modes of k_x and -k_x are alike on a symmetric line unless the plasma flows
        first = merge(1, (radial + 1)/2, any(species%sheared /= 0))
        follow = .false.; known = .false.
        if (present(tracks)) then
            if (allocated(tracks%omega)) &
                known = any(tracks%carrier > 0) .and. size(tracks%phi, 1) == n
            follow = known .and. .not. tracks%search
        end if
        omega = 0; mode = 0; carrier = 0; centre = 0
        if (follow) then
            do j = 1, binormal
                ! That of the nearest unstable k_y
                a = minloc(abs([(b, b=1, binormal)] - j), dim=1, mask=tracks%carrier > 0)
                centre(j) = tracks%carrier(a)
            end do
        end if
        best = 0; top = 0; failed = 0
        fresh = .false.; near = 0; form = 0
        if (follow) then
            near = tracks%omega; form = tracks%phi
            fresh = aimag(near) > 0
        end if
        ! Ballooning modes turn at the diamagnetic frequency of the ions
        reach = 0
        if (pressure > 0) reach = species(1)%fprim + species(1)%tprim
        do stage = merge(size(stronger), 1, follow), size(stronger)
            driven = species
            driven%fprim = stronger(stage)*species%fprim
            driven%tprim = stronger(stage)*species%tprim
            contour = .not. follow .and. (stage == 1 .or. stage == size(stronger))
            if (stage > 1 .and. .not. follow) then
                near = omega; form = mode
                fresh = aimag(near) > 0
                before = omega; shape_before = mode
                omega = 0; mode = 0
            end if
            do pass = 1, passes
                !$omp parallel do schedule(dynamic) default(none) reduction(+:failed) &
                !$omp shared(line, dl, turns, driven, ion, follow, contour, omega, mode, centre, &
                !$omp near, form, fresh, pass, pressure, reach, first) &
                !$omp private(ky, w, phi, t, i, j, a, b, s, st, count)
                do job = 0, radial*binormal - 1
                    i = mod(job, radial) + 1
                    j = job/radial + 1
                    if (i < first .or. (follow .and. abs(i - centre(j)) > 1)) cycle
                    if (follow .and. aimag(omega(i, j)) > 0) cycle
                    ky = k_binormal(j)/ion
                    call setup(i, t)
                    if (.not. contour .or. pass > 1) then
                        ! From the mode itself, or from faster ones next to it
                        do s = 0, 4
                            a = i + merge(2*s - 3, 0, s == 1 .or. s == 2)
                            b = j + merge(2*s - 7, 0, s > 2)
                            if (a < first .or. a > radial .or. b < 1 .or. b > binormal) cycle
                            if (.not. fresh(a, b)) cycle
                            w(1) = near(a, b)*k_binormal(j)/k_binormal(b)
                            if (aimag(w(1)) < faster*aimag(omega(i, j))) cycle
                            phi(:, 1) = form(:, a, b)
                            call gk_line_root(t, driven, ky, tolerance, w(1), phi(:, 1), st, &
                                floor=0.0_dp, known=omega(i:i, j))
                            if (st /= 0 .or. aimag(w(1)) <= aimag(omega(i, j))) cycle
                            omega(i, j) = w(1); mode(:, i, j) = phi(:, 1)
                            if (follow) exit
                        end do
                    else
                        associate (rate => sqrt(driven(1)%temperature/driven(1)%mass), &
                                frequency => 0.3_dp + max(2.0_dp, reach) &
                                *k_binormal(j)*driven(1)%temperature)
                            call gk_line_modes(t, driven, ky, cmplx(0, 0.51_dp*rate, dp), &
                                [frequency, 0.5_dp*rate], nodes, tolerance, w, phi, count, st)
                        end associate
                        if (st /= 0) failed = failed + 1
                        if (count > 0) then
                            omega(i, j) = w(1); mode(:, i, j) = phi(:, 1)
                        end if
                    end if
                end do
                !$omp end parallel do
                ! Modes that the contour misses, among them weakly growing ones at its lower edge,
                ! are found from their neighbours
                fresh = aimag(omega) > faster*aimag(near)
                if (.not. contour .and. pass == 1) fresh = aimag(omega) > 0
                near = omega; form = mode
                if (contour .and. pass == 1 .and. stage > 1) then
                    call offer(before, shape_before)
                    if (known) call offer(tracks%omega, tracks%phi)
                end if
                if (.not. any(fresh)) exit
            end do
        end do
        !$omp parallel do schedule(dynamic) default(none) &
        !$omp shared(line, dl, turns, species, amplitude, ion, omega, mode, best, top, carrier) &
        !$omp shared(pressure) &
        !$omp private(part, ky, heat, factor, t, i, j, s)
        do job = 0, radial*binormal - 1
            i = mod(job, radial) + 1
            j = job/radial + 1
            if (aimag(omega(i, j)) <= 0) cycle
            ky = k_binormal(j)/ion
            call setup(i, t)
            factor = amplitude*(aimag(omega(i, j))/ky)**2*turns &
                *sum(abs(mode(:t%nz, i, j))**2/t%bmag)/sum(1/t%bmag)/maxval(abs(mode(:t%nz, i, j)))**2
            heat = 0
            do s = 1, size(species)
                part(:, :, s) = 0
                if (species(s)%boltzmann) cycle
                call gk_line_flux(t, species(s), ky, omega(i, j), mode(:, i, j), part(:, :, s))
                part(:, :, s) = factor*part(:, :, s)*species(s)%density
                part(2, :, s) = part(2, :, s)*species(s)%temperature
                heat = heat + sum(part(2, :, s)*[1.0_dp, species(s)%fprim, species(s)%tprim])
            end do
            !$omp critical (milca_gk_turbulent_flux_best)
            if (heat > top(j)) then
                top(j) = heat; carrier(j) = i
                best(:, :, :, j) = part
            end if
            !$omp end critical (milca_gk_turbulent_flux_best)
        end do
        !$omp end parallel do
        status = merge(0, 1, failed == 0)
        flux = 0
        do j = 2, binormal
            step = log(k_binormal(j)/k_binormal(j - 1))/2
            flux = flux + step*(best(:, :, :, j - 1) + best(:, :, :, j))
        end do
        if (present(spectrum)) spectrum = top
        if (present(tracks)) then
            tracks%omega = omega
            tracks%phi = mode
            tracks%carrier = carrier
            tracks%search = .false.
        end if
    contains
        subroutine offer(others, shapes)
            !! Modes of another state that grow faster than those found are followed as well
            complex(dp), intent(in) :: others(:, :), shapes(:, :, :)
            integer :: i, j
            do j = 1, binormal
                do i = 1, radial
                    if (aimag(others(i, j)) <= aimag(near(i, j))) cycle
                    near(i, j) = others(i, j); form(:, i, j) = shapes(:, i, j)
                    fresh(i, j) = .true.
                end do
            end do
        end subroutine offer

        subroutine setup(i, t)
            !! The line at the radial wave number i
            integer, intent(in) :: i
            type(gk_line_t), intent(inout) :: t
            real(dp) :: shifted(size(line, 1), size(line, 2))
            shifted = line
            shifted(3, :) = line(3, :) + 2*k_radial(i)*line(4, :) + k_radial(i)**2*line(2, :)
            shifted(5:6, :) = line(5:6, :) + k_radial(i)*line(7:8, :)
            t%dl = dl; t%beta = pressure; t%bmag = shifted(1, :)
            t%wave2 = shifted(3, :)/shifted(1, :)**2
            t%curvature = shifted(5, :); t%gradb = shifted(6, :)
            call gk_line_setup(t, 14, 6, 10, max(1, nint(turns)))
        end subroutine setup
    end subroutine gk_turbulent_flux

    subroutine gk_electron_scale(line, dl, turns, species, heat, status, tracks)
        !! Heat flux of the electrons, species(2), by (1) at wave lengths of their gyroradius, where
        !! the ions do not respond. The same equation in the units of the electrons, with C of
        !! nonlinear runs at this scale. heat over n_e T_ref v_ref (rho_ref/a)^2
        real(dp), intent(in) :: line(:, :), dl, turns
        type(gk_species_t), intent(in) :: species(:)
        real(dp), intent(out) :: heat
        integer, intent(out) :: status
        type(gk_tracks_t), intent(inout), optional :: tracks
        type(gk_species_t) :: s(size(species))
        real(dp) :: flux(2, 3, size(species))
        integer :: j
        associate (e => species(2))
            do j = 1, size(species)
                associate (one => species(merge(3 - j, j, j < 3)))
                    s(j) = gk_species_t(one%charge, one%density, one%temperature/e%temperature, &
                        one%mass/e%mass, one%fprim, one%tprim, boltzmann=j > 1)
                end associate
            end do
            s(1)%nu = e%nu*sqrt(e%mass/e%temperature); s(1)%zeff = e%zeff
            call gk_turbulent_flux(line, dl, turns, s, flux, status, tracks, &
                constant=saturation_electron)
            heat = (flux(2, 1, 1) + flux(2, 2, 1)*e%fprim + flux(2, 3, 1)*e%tprim) &
                *e%temperature**2.5_dp*sqrt(e%mass)
        end associate
    end subroutine gk_electron_scale
end module milca_gk_turbulent_flux
