module milca_gk_turbulent_flux
    !! Turbulent particle and heat fluxes of all species on a field line from its linear modes
    !! (docs/gyrokinetics.md, "Turbulent fluxes"). Units of milca_gk_line: fluxes over
    !! n_e v_ref (rho_ref/a)^2 and n_e T_ref v_ref (rho_ref/a)^2. With W the quasilinear flux per
    !! k_y <|phi|^2> (gk_line_flux), gamma > 0 the growth rate and l the length of the mode over one turn,
    !!   flux = C int d ln k_y max_(k_x) sum p W (gamma/k_y)^2 l,
    !!   l = turns <|phi|^2>/max |phi|^2,  p = gamma^2/sum gamma^2,                             (1)
    !! summed over the unstable modes of a wave number. They share the intensity by p, so that the
    !! flux stays continuous where two of them grow alike. The k_x that carries most heat counts. C
    !! is the median over the nonlinear CGYRO runs of benchmarks/turbulent-flux. In a stellarator
    !! (gamma/k_y)^2 l gives way to
    !!   r^2 gamma/(gamma + c r) <|grad x|>/k_y,  r^2 = gamma^2 + max(omega, 0)^2,              (2)
    !! omega > 0 in the direction of the ions, with C and c from nonlinear GX and stella runs. Both
    !! hold for x with the toroidal flux pi x^2 B_ref. On a line of gk_miller_line the fluxes have to be
    !! multiplied by unit_field, the square of the ratio of this x and the half width.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_line, only: gk_line_t, gk_species_t, gk_line_setup, gk_line_modes, gk_line_root, &
        gk_line_flux
    !$ use omp_lib, only: omp_in_parallel
    implicit none
    private
    public :: gk_tracks_t, gk_turbulent_flux, gk_electron_scale, gk_stellarator_intensity

    integer, parameter, public :: binormal = 11, radial = 9
    !> k_y rho_i of the first species and k_x/k_y
    real(dp), parameter, public :: k_binormal(binormal) = [0.05_dp, 0.1_dp, 0.15_dp, 0.2_dp, &
        0.27_dp, 0.35_dp, 0.47_dp, 0.62_dp, 0.8_dp, 1.05_dp, 1.4_dp]
    real(dp), parameter, public :: k_radial(radial) = [-2.0_dp, -1.0_dp, -0.5_dp, -0.25_dp, &
        0.0_dp, 0.25_dp, 0.5_dp, 1.0_dp, 2.0_dp]
    real(dp), parameter, public :: saturation = 24.0_dp
    real(dp), parameter, public :: saturation_stellarator = 13.6_dp !! C of (2)
    real(dp), parameter, public :: saturation_electron = 156.0_dp !! C of gk_electron_scale

    integer, parameter, public :: branches = 3 !! modes at a wave number

    !> Modes at every wave number by growth rate, start of the next call. Without a carrier the
    !! state is stable and the modes belong to stronger drives
    type :: gk_tracks_t
        complex(dp), allocatable :: omega(:, :, :), phi(:, :, :, :) !! (mode, k_x, k_y), (z, ...)
        integer :: carrier(binormal) = 0 !! k_x that carries the heat, 0 where all are stable
        logical :: search = .false. !! the next call searches for further modes
        logical :: carriers = .false. !! a call follows the modes that carry the heat alone, for derivatives
    end type gk_tracks_t
contains
    subroutine gk_turbulent_flux(line, dl, turns, species, flux, status, tracks, spectrum, &
            constant, beta, stellarator, compression)
        !! line and dl of field_line or gk_miller_line over the given number of poloidal turns,
        !! with the same number of points on each. flux(:, i, s): particles and heat of species s
        !! by the drives omega Z/T, f and t of gk_line_flux, so that f and t act as they do on a
        !! trace species. tracks: modes of a near state, followed instead of a new search at the k_x
        !! that carried the heat and its neighbours, unless tracks%search asks for both.
        !! spectrum: heat of all species at every k_y per unit ln k_y. constant: C.
        !! stellarator: (2) in place of (1). beta and compression of gk_line_t: magnetic fluctuations take part, and tracks hold all fields
        real(dp), intent(in) :: line(:, :), dl, turns
        type(gk_species_t), intent(in) :: species(:)
        real(dp), intent(out) :: flux(:, :, :)
        integer, intent(out) :: status
        type(gk_tracks_t), intent(inout), optional :: tracks
        real(dp), intent(out), optional :: spectrum(binormal)
        real(dp), intent(in), optional :: constant, beta
        logical, intent(in), optional :: stellarator, compression
        logical :: inside
        inside = .true.
        !$ inside = omp_in_parallel()
        if (inside) then
            call turbulent_flux(line, dl, turns, species, flux, status, tracks, spectrum, &
                constant, beta, stellarator, compression)
        else
            !$omp parallel
            !$omp single
            call turbulent_flux(line, dl, turns, species, flux, status, tracks, spectrum, &
                constant, beta, stellarator, compression)
            !$omp end single
            !$omp end parallel
        end if
    end subroutine gk_turbulent_flux

    subroutine turbulent_flux(line, dl, turns, species, flux, status, tracks, spectrum, &
            constant, beta, stellarator, compression)
        !! gk_turbulent_flux within a team of threads. Its loops are tasks, so that several lines
        !! share the threads
        real(dp), intent(in) :: line(:, :), dl, turns
        type(gk_species_t), intent(in) :: species(:)
        real(dp), intent(out) :: flux(:, :, :)
        integer, intent(out) :: status
        type(gk_tracks_t), intent(inout), optional :: tracks
        real(dp), intent(out), optional :: spectrum(binormal)
        real(dp), intent(in), optional :: constant, beta
        logical, intent(in), optional :: stellarator, compression
        integer, parameter :: columns = 28, nodes = 40, passes = radial + binormal
        real(dp), parameter :: same = 1e-3_dp
        !> A search starts at drives stronger by these factors, where the modes grow well above the
        !! lower edge of the contour, and follows the modes down
        real(dp), parameter :: stronger(3) = [1.5_dp, 1.2_dp, 1.0_dp]
        type(gk_species_t) :: driven(size(species))
        type(gk_line_t), target :: lines(radial), rough(radial) !! for the modes, for those of stronger drives
        type(gk_line_t) :: coarse(radial) !! for their contour integrals
        type(gk_line_t), pointer :: here(:)
        real(dp) :: best(2, 3, size(species), binormal), top(binormal)
        real(dp) :: ion, step, amplitude, pressure, reach, tolerance
        complex(dp), dimension(branches, radial, binormal) :: omega, near, before, offered
        complex(dp), allocatable, dimension(:, :, :, :) :: mode, form, shape_before
        integer :: n, job, j, failed, first, stage, window, pass, every, aside
        integer, dimension(binormal) :: carrier, centre
        logical :: follow, known, twisted, resolved, squeezed, fresh(branches, radial, binormal)
        logical :: done(radial, binormal) !! by the former windows of k_x
        ion = sqrt(species(1)%temperature*species(1)%mass)/abs(species(1)%charge)
        twisted = .false.
        if (present(stellarator)) twisted = stellarator
        amplitude = merge(saturation_stellarator, saturation, twisted)
        if (present(constant)) amplitude = constant
        pressure = 0
        if (present(beta)) pressure = beta
        squeezed = .false.
        if (present(compression)) squeezed = compression
        n = size(line, 2)*merge(merge(3, 2, squeezed), 1, pressure > 0)
        allocate (mode(n, branches, radial, binormal), source=(0.0_dp, 0.0_dp))
        allocate (form, shape_before, source=mode)
        ! Modes of k_x and -k_x are alike on a symmetric line unless the plasma flows
        first = merge(1, (radial + 1)/2, any(species%sheared /= 0))
        ! Stellarators have 16 points per field period, and half of them give good start values
        every = 1
        if (size(line, 2) > 60*turns) every = 2
        ! The drift resonance of fast ions takes more energies, those of gk_species_t fast
        resolved = any(species%fast .or. species%birth > 0)
        !$omp taskloop grainsize(1) default(shared)
        do j = first, radial
            call setup(j, [14, 6, merge(20, 10, resolved)], 1, lines(j))
            call setup(j, [7, 3, merge(12, 6, resolved)], 1, rough(j))
            call setup(j, [7, 3, merge(12, 6, resolved)], every, coarse(j))
        end do
        !$omp end taskloop
        follow = .false.; known = .false.
        if (present(tracks)) then
            if (allocated(tracks%omega)) &
                known = any(aimag(tracks%omega) > 0) .and. size(tracks%phi, 1) == n
            follow = known .and. .not. tracks%search
        end if
        ! Neighbours in k_x show where the carrier moves
        aside = 1
        if (follow) aside = merge(0, 1, tracks%carriers)
        omega = 0; before = 0; carrier = 0; centre = 0
        if (known .and. .not. follow) then
            before = tracks%omega; shape_before = tracks%phi
        end if
        if (follow) then
            centre = tracks%carrier
            ! Modes of stronger drives alone
            if (all(centre == 0)) centre = [(merge(maxloc(aimag(tracks%omega(1, :, j)), 1), 0, &
                any(aimag(tracks%omega(1, :, j)) > 0)), j=1, binormal)]
            centre = nearest(centre)
        end if
        best = 0; top = 0; failed = 0; done = .false.
        ! Ballooning modes turn at the diamagnetic frequency of the ions
        reach = 0
        if (pressure > 0) reach = species(1)%fprim + species(1)%tprim
        ! The window of k_x moves until it holds the carrier and its neighbours
        do window = 1, merge(radial, 1, follow .and. aside > 0)
            ! The modes of the last state stand for those of stronger drives
            do stage = merge(size(stronger), 1, known), size(stronger)
                here => rough
                if (stage == size(stronger)) here => lines
                driven = species
                driven%fprim = stronger(stage)*species%fprim
                driven%tprim = stronger(stage)*species%tprim
                if (.not. follow) then
                    if (any(aimag(omega) > 0)) then
                        before = omega; shape_before = mode
                    end if
                    omega = 0; mode = 0
                end if
                ! The modes of stronger drives are start values alone
                tolerance = merge(merge(1e-4_dp, 1e-6_dp, aside == 0), 1e-3_dp, stage == size(stronger))
                call offer(before, shape_before)
                if (follow) call offer(tracks%omega, tracks%phi)
                if (.not. follow .and. (stage == 1 .or. stage == size(stronger))) then
                    !$omp taskloop grainsize(1) default(shared)
                    do job = 0, radial*binormal - 1
                        call contour(mod(job, radial) + 1, job/radial + 1)
                    end do
                    !$omp end taskloop
                end if
                ! Modes that these miss are found from those at the neighbouring wave numbers
                offered = 0
                do pass = 1, merge(passes, 0, aside > 0)
                    near = omega; form = mode
                    fresh = aimag(omega) > 0 .and. .not. listed(omega, offered)
                    if (.not. any(fresh)) exit
                    offered = omega
                    call improve()
                end do
            end do
            !$omp taskloop grainsize(1) default(shared)
            do job = 0, radial*binormal - 1
                call carry(mod(job, radial) + 1, job/radial + 1)
            end do
            !$omp end taskloop
            if (.not. follow) exit
            do j = 1, binormal
                done(max(centre(j) - aside, first):min(centre(j) + aside, radial), j) = .true.
            end do
            if (all(carrier == 0)) exit
            centre = nearest(carrier)
            if (all([(all(done(max(centre(j) - aside, first):min(centre(j) + aside, radial), j)), &
                j=1, binormal)])) exit
        end do
        status = merge(0, 1, failed == 0)
        flux = 0
        do j = 2, binormal
            step = log(k_binormal(j)/k_binormal(j - 1))/2
            flux = flux + step*(best(:, :, :, j - 1) + best(:, :, :, j))
        end do
        if (present(spectrum)) spectrum = top
        if (present(tracks)) then
            if (all(carrier == 0)) then
                ! A stable state keeps the modes of the next stronger drives for a state where they
                ! may grow
                if (.not. follow) then
                    omega = before; mode = shape_before
                else
                    omega = tracks%omega; mode = tracks%phi
                end if
            else if (follow) then
                ! Modes outside of the windows stay as start values
                do job = 0, radial*binormal - 1
                    associate (i => mod(job, radial) + 1, l => job/radial + 1)
                        if (done(i, l)) cycle
                        omega(:, i, l) = tracks%omega(:, i, l)
                        mode(:, :, i, l) = tracks%phi(:, :, i, l)
                    end associate
                end do
            end if
            tracks%omega = omega
            tracks%phi = mode
            tracks%carrier = carrier
            tracks%search = .false.
        end if
    contains
        pure function nearest(carrier)
            !! k_x of the nearest k_y with an unstable mode
            integer, intent(in) :: carrier(binormal)
            integer :: nearest(binormal), j, b
            nearest = [(carrier(minloc(abs([(b, b=1, binormal)] - j), dim=1, mask=carrier > 0)), &
                j=1, binormal)]
        end function nearest

        pure function listed(omega, others)
            !! Whether a mode is among the others at its wave number
            complex(dp), intent(in), dimension(:, :, :) :: omega, others
            logical :: listed(branches, radial, binormal)
            integer :: q
            do q = 1, branches
                listed(q, :, :) = any(abs(others - spread(omega(q, :, :), 1, branches)) &
                    < same*abs(spread(omega(q, :, :), 1, branches)), 1)
            end do
        end function listed

        subroutine offer(others, shapes)
            !! Modes of another state as start values
            complex(dp), intent(in) :: others(:, :, :), shapes(:, :, :, :)
            near = others; form = shapes
            fresh = aimag(others) > 0
            if (any(fresh)) call improve()
        end subroutine offer

        subroutine improve()
            integer :: job
            !$omp taskloop grainsize(1) default(shared)
            do job = 0, radial*binormal - 1
                call from_neighbours(mod(job, radial) + 1, job/radial + 1)
            end do
            !$omp end taskloop
        end subroutine improve

        subroutine contour(i, j)
            !! Modes at a wave number from contour integrals over an ellipse for strong growth and,
            !! where this is lower, one of height k_y, since slow modes of small k_y lie below or
            !! close to the edge of the first
            integer, intent(in) :: i, j
            complex(dp) :: w(columns), phi(n, columns)
            real(dp) :: high(2), wide(2)
            integer :: count, st, q, region
            if (i < first) return
            associate (rate => sqrt(driven(1)%temperature/driven(1)%mass), &
                    frequency => max(2.0_dp, reach)*k_binormal(j)*driven(1)%temperature)
                high = [0.5_dp, k_binormal(j)]*rate
                wide = [0.3_dp + frequency, frequency]
            end associate
            do region = 1, merge(2, 1, high(2) < high(1))
                call gk_line_modes(here(i), driven, k_binormal(j)/ion, &
                    cmplx(0, 1.02_dp*high(region), dp), [wide(region), high(region)], nodes, &
                    tolerance, w, phi, count, st, wanted=branches, coarse=coarse(i), &
                    known=omega(:, i, j))
                if (st /= 0) then
                    !$omp atomic
                    failed = failed + 1
                end if
                do q = 1, min(count, branches)
                    if (aimag(w(q)) <= aimag(omega(branches, i, j))) exit
                    if (any(abs(omega(:, i, j) - w(q)) < same*abs(w(q)))) cycle
                    call insert(w(q), phi(:, q), omega(:, i, j), mode(:, :, i, j))
                end do
            end do
        end subroutine contour

        subroutine from_neighbours(i, j)
            !! Further modes at a wave number from the fresh ones near it and next to it
            integer, intent(in) :: i, j
            complex(dp) :: w, phi(n)
            integer :: a, b, q, s, st
            if (i < first .or. (follow .and. abs(i - centre(j)) > aside)) return
            if (done(i, j)) return
            do s = 0, merge(0, 4, aside == 0)
                a = i + merge(2*s - 3, 0, s == 1 .or. s == 2)
                b = j + merge(2*s - 7, 0, s > 2)
                if (a < first .or. a > radial .or. b < 1 .or. b > binormal) cycle
                do q = 1, branches
                    if (.not. fresh(q, a, b)) cycle
                    w = near(q, a, b)*k_binormal(j)/k_binormal(b)
                    if (aimag(w) <= aimag(omega(branches, i, j))) cycle
                    ! Found before
                    if (any(abs(omega(:, i, j) - w) < merge(same, 0.3_dp, s == 0)*abs(w))) cycle
                    phi = form(:, q, a, b)
                    call gk_line_root(here(i), driven, k_binormal(j)/ion, tolerance, w, phi, st, &
                        floor=0.0_dp, known=omega(:, i, j))
                    if (st /= 0 .or. aimag(w) <= aimag(omega(branches, i, j))) cycle
                    if (any(abs(omega(:, i, j) - w) < same*abs(w))) cycle
                    call insert(w, phi, omega(:, i, j), mode(:, :, i, j))
                end do
            end do
        end subroutine from_neighbours

        pure subroutine insert(w, phi, omega, mode)
            !! Adds a mode to a list by growth rate
            complex(dp), intent(in) :: w, phi(:)
            complex(dp), intent(inout) :: omega(:), mode(:, :)
            integer :: q
            q = branches
            do while (q > 1)
                if (aimag(omega(q - 1)) >= aimag(w)) exit
                omega(q) = omega(q - 1); mode(:, q) = mode(:, q - 1)
                q = q - 1
            end do
            omega(q) = w; mode(:, q) = phi
        end subroutine insert

        subroutine carry(i, j)
            !! Fluxes of the modes at a wave number
            integer, intent(in) :: i, j
            real(dp) :: one(2, 3), part(2, 3, size(species)), ky, heat, factor
            integer :: q, s
            if (done(i, j) .or. aimag(omega(1, i, j)) <= 0) return
            ky = k_binormal(j)/ion
            part = 0; heat = 0
            do q = 1, branches
                if (aimag(omega(q, i, j)) <= 0) exit
                associate (phi => mode(:size(line, 2), q, i, j), rate => aimag(omega(:, i, j)))
                    factor = rate(q)**2/sum(rate**2)*amplitude
                    if (twisted) then
                        factor = factor*gk_stellarator_intensity(omega(q, i, j), ky, line)
                    else
                        factor = factor*(rate(q)/ky)**2*turns*sum(abs(phi)**2/line(1, :)) &
                            /sum(1/line(1, :))/maxval(abs(phi))**2
                    end if
                end associate
                do s = 1, size(species)
                    if (species(s)%boltzmann) cycle
                    call gk_line_flux(lines(i), species(s), ky, omega(q, i, j), mode(:, q, i, j), one)
                    one = factor*one*species(s)%density
                    one(2, :) = one(2, :)*species(s)%temperature
                    part(:, :, s) = part(:, :, s) + one
                    heat = heat + sum(one(2, :)*[1.0_dp, species(s)%fprim, species(s)%tprim])
                end do
            end do
            !$omp critical (milca_gk_turbulent_flux_best)
            if (heat > top(j)) then
                top(j) = heat; carrier(j) = i
                best(:, :, :, j) = part
            end if
            !$omp end critical (milca_gk_turbulent_flux_best)
        end subroutine carry

        subroutine setup(i, cells, every, t)
            !! The line at the radial wave number i with trapped and passing pitch cells and energies
            integer, intent(in) :: i, cells(3), every
            type(gk_line_t), intent(inout) :: t
            associate (l => line(:, ::every), k_x => k_radial(i))
                t%dl = every*dl; t%beta = pressure; t%compression = squeezed; t%bmag = l(1, :)
                t%wave2 = (l(3, :) + 2*k_x*l(4, :) + k_x**2*l(2, :))/l(1, :)**2
                t%curvature = l(5, :) + k_x*l(7, :)
                t%gradb = l(6, :) + k_x*l(8, :)
            end associate
            call gk_line_setup(t, cells(1), cells(2), cells(3), max(1, nint(turns)))
        end subroutine setup
    end subroutine turbulent_flux

    pure real(dp) function gk_stellarator_intensity(omega, ky, line) result(intensity)
        !! (2) without C. gamma/(gamma + c r) lets the flux start from zero where a mode appears
        complex(dp), intent(in) :: omega
        real(dp), intent(in) :: ky, line(:, :)
        real(dp), parameter :: slow = 0.3_dp !! c
        real(dp) :: rate
        rate = hypot(aimag(omega), max(real(omega), 0.0_dp))
        intensity = rate**2*aimag(omega)/(aimag(omega) + slow*rate)/ky &
            *sum(sqrt(line(2, :))/line(1, :))/sum(1/line(1, :))
    end function gk_stellarator_intensity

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
