!> Fast ions of any source as orbits in the confined plasma (docs/fast-ions.md): guiding centres of
!> ions born in space, charge exchange with atoms of the plasma with the flight of the fast atom,
!> and the profiles for the transport from the tally of milca_boozer_mc, also for a source that
!> changes in time.
module milca_fast_orbits
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_rng, only: rng_t, rng_uniform
    use milca_beam_source, only: line_on_wall
    use milca_beam_stopping, only: beam_cross_section
    use milca_beam_fusion, only: fast_rule_t, fast_rule, fast_target, target_reactivity
    use milca_boozer_mc
    use milca_edge_orbit, only: orbit_frame
    use milca_fast_ions, only: fast_ion_profiles_t, fast_ion_profiles, LOSS_PROMPT, LOSS_ORBIT, &
        LOSS_EXCHANGE, REACTION_CHANNELS
    use milca_fast_outside, only: fast_outside_t
    use milca_flux_chart, only: flux_point_t, flux_field
    use milca_fusion_channels, only: isotopes, isotope_mass, isotope_charge
    use milca_neutral_beam, only: beam_space_t, beam_plasma_t, beam_shielding
    use milca_species, only: qe => elementary_charge_si
    implicit none
    private
    public :: fast_exchange_t, fast_centres, fast_reactions, fast_ages, fast_orbit_profiles, &
        fast_scatter_t

    real(dp), parameter :: pi = acos(-1.0_dp), dalton = 1.66053906892e-27_dp

    !> Flights of the atoms. The space is one of Boozer angles. Ions of the charge 1.
    type, extends(boozer_mc_exchange_t) :: fast_exchange_t
        type(beam_space_t), pointer :: space => null()
        type(beam_plasma_t) :: plasma
        real(dp) :: mass = 0 !! [kg]
        !> step of the flight over the size of the plasma
        real(dp) :: step = 5.0e-3_dp
        !> Wall on which the atoms that leave the plasma end, and the way of an ion that is born
        !> again with its centre outside. It is lost at once without them
        type(fast_outside_t), pointer :: outside => null()
        !> Density of the gas [m^-3] as atoms, where that is a bound of it on the ring of gyration, see
        !> exchange_rings. Without it the ion meets the density at its centre
        real(dp), allocatable :: gas(:)
    contains
        procedure :: rings => exchange_rings
        procedure :: flight => atoms_flight
    end type

    !> Shift of the guiding centre by collisions in the space of Boozer angles
    type, extends(boozer_mc_scatter_t) :: fast_scatter_t
        type(beam_space_t), pointer :: space => null()
    contains
        procedure :: build => scatter_build
        procedure :: move => scatter_across
    end type
contains
    !> Steps of 0.3 % of the radius of the circular torus of the same volume
    subroutine scatter_build(self, space)
        class(fast_scatter_t), intent(out) :: self
        type(beam_space_t), intent(in), target :: space
        self%space => space
        self%reach = 3.0e-3_dp*sqrt(sum(space%volume)/(pi**2*sum(space%label%bounds(:, 1))))
    end subroutine scatter_build

    subroutine scatter_across(self, place, step, out)
        class(fast_scatter_t), intent(in) :: self
        real(dp), intent(inout) :: place(3)
        real(dp), intent(in) :: step(2)
        logical, intent(out) :: out
        real(dp) :: b(3), e1(3), e2(3), u(3), miss
        type(flux_point_t) :: p
        call self%space%label%eq%evaluate(hypot(place(1), place(2)), atan2(place(2), place(1)), &
            place(3), p)
        b = flux_field(p)
        call orbit_frame(b/norm2(b), e1, e2)
        call self%space%find(p%x + step(1)*e1 + step(2)*e2, u, p, miss)
        out = miss > 1.0e-9_dp*self%space%label%size
        place = [u(1)*cos(u(2)), u(1)*sin(u(2)), u(3)]
    end subroutine scatter_across

    !> Places s, theta, zeta and v_par/v of the guiding centres x + m v x B/(Z e B^2) of ions at x
    !> with the velocity v. s = 2 if it lies outside of the plasma.
    subroutine fast_centres(space, mass, charge, x, v, place)
        type(beam_space_t), intent(in) :: space
        real(dp), intent(in) :: mass, charge, x(:, :), v(:, :)
        real(dp), allocatable, intent(out) :: place(:, :)
        integer :: k
        allocate (place(4, size(x, 2)))
        !$omp parallel do schedule(dynamic, 16)
        do k = 1, size(x, 2)
            call centre(space, mass/(charge*qe), x(:, k), v(:, k), place(:, k))
        end do
        !$omp end parallel do
    end subroutine fast_centres

    subroutine centre(space, km, x, v, place)
        type(beam_space_t), intent(in) :: space
        real(dp), intent(in) :: km, x(3), v(3)
        real(dp), intent(out) :: place(4)
        real(dp) :: u(3), b(3), miss
        type(flux_point_t) :: p
        place = [2.0_dp, 0.0_dp, 0.0_dp, 0.0_dp]
        ! the field at the edge is that of an ion just outside of it
        call space%find(x, u, p, miss)
        b = space%unit*flux_field(p)
        call space%find(x + km*cross(v, b)/dot_product(b, b), u, p, miss)
        if (miss > 1.0e-9_dp*space%label%size .or. u(1) >= 1) return
        b = space%unit*flux_field(p)
        place = [u(1)**2, u(2), u(3), dot_product(v, b)/(norm2(v)*norm2(b))]
        place(4) = min(max(place(4), -1.0_dp), 1.0_dp)
    end subroutine centre

    !> The gyrating particle meets the gas [m^-3], given at equal distances of r from 0 to 1, not its
    !> centre. The events have the rate at the largest density on any ring of gyration up to the energy
    !> [J], and a tenth more, about a centre at r, and the flight refuses the share that is too much.
    subroutine exchange_rings(self, gas, energy)
        class(fast_exchange_t), intent(inout) :: self
        real(dp), intent(in) :: gas(:), energy
        integer, parameter :: nodes = 64, nt = 64, nz = 16
        real(dp) :: b(3), normal(3), ring(0:nodes), steep(0:nodes), density(0:nodes), bound(-1:nodes + 1), left
        type(flux_point_t) :: p
        integer :: i, j, k, last, way
        self%gas = max(gas, 1.0_dp)
        ring = 0; steep = 0; bound = 1
        !$omp parallel do private(b, normal, p, i, j)
        do k = 1, nodes
            do j = 1, nz
                do i = 1, nt
                    call self%space%label%eq%evaluate(real(k, dp)/nodes, 2*pi*i/nt, 2*pi*j/nz, p)
                    b = self%space%unit*flux_field(p)
                    normal = cross(p%xu(:, 2), p%xu(:, 3))
                    ring(k) = max(ring(k), sqrt(2*1.1_dp*energy*self%mass)/(qe*norm2(b)))
                    steep(k) = max(steep(k), norm2(normal)/abs(dot_product(p%xu(:, 1), normal)))
                end do
            end do
        end do
        !$omp end parallel do
        ring(0) = ring(1); steep(0) = steep(1)
        density = [(gas_at(self%gas, real(k, dp)/nodes), k=0, nodes)]
        ! a way of the length l passes no more surfaces than the steepest place of each allows
        do k = 0, nodes
            bound(k) = density(k)
            do way = -1, 1, 2
                left = ring(k); last = k
                do while (left > 0 .and. last + way >= 0 .and. last + way <= nodes)
                    left = left - 1/(nodes*max(steep(last), steep(last + way)))
                    last = last + way
                    bound(k) = max(bound(k), density(last))
                end do
            end do
        end do
        ! the neighbours cover what lies between the nodes
        self%atoms = [(maxval(bound(k - 1:k + 1)), k=0, nodes)]
    end subroutine exchange_rings

    !> Exponential between the nodes, as the rate takes it
    pure real(dp) function gas_at(gas, r)
        real(dp), intent(in) :: gas(:), r
        real(dp) :: x
        integer :: k
        x = min(max(r, 0.0_dp), 1.0_dp)*(size(gas) - 1)
        k = min(int(x) + 1, size(gas) - 1)
        x = x - k + 1
        gas_at = gas(k)**(1 - x)*gas(k + 1)**x
    end function gas_at

    !> Straight flight from the particle at a random gyration angle until the atom is ionised with
    !> the stopping cross section of the beam or leaves the plasma, with a wall for the last time.
    !> An event that the density at the particle does not allow leaves the ion as it is.
    subroutine atoms_flight(self, marker, place, speed, pitch, g, lost)
        class(fast_exchange_t), intent(in) :: self
        integer, intent(in) :: marker
        real(dp), intent(inout) :: place(3), pitch
        real(dp), intent(in) :: speed
        type(rng_t), intent(inout) :: g
        logical, intent(out) :: lost
        real(dp) :: u, b(3), e1(3), e2(3), e3(3), v(3), x(3), km, q(3), miss, h, l, depth, used, n, &
            t, sigma, d(4), gyration, last, rate, found(4), next
        type(flux_point_t) :: p
        integer :: k
        km = self%mass/qe
        call self%space%label%eq%evaluate(hypot(place(1), place(2)), atan2(place(2), place(1)), &
            place(3), p)
        b = self%space%unit*flux_field(p)
        e3 = b/norm2(b)
        call orbit_frame(e3, e1, e2)
        call rng_uniform(g, u)
        v = speed*(pitch*e3 + sqrt(max(1 - pitch**2, 0.0_dp))*(cos(2*pi*u)*e1 + sin(2*pi*u)*e2))
        x = p%x - km*cross(v, b)/dot_product(b, b)
        gyration = 2*km*speed/norm2(b)
        if (allocated(self%gas)) then
            call self%space%find(x, q, p, miss)
            n = 0
            if (miss < 1.0e-9_dp*self%space%label%size) n = gas_at(self%gas, q(1))
            call rng_uniform(g, u)
            lost = .false.
            if (u*gas_at(self%atoms, hypot(place(1), place(2))) >= n) return
        end if
        call rng_uniform(g, u)
        depth = -log(1 - u)
        h = self%step*self%space%label%size
        used = 0; l = 0; last = 0
        lost = .true.
        do k = 1, ceiling(4/self%step)
            ! middle of the step
            call self%space%find(x + (l + h/2)*v/speed, q, p, miss)
            rate = 0
            if (miss < 1.0e-9_dp*self%space%label%size) then
                call self%plasma%at(q(1), n, t)
                ! the fit begins at 10 keV per mass number
                call beam_cross_section(self%plasma%stopping, max(dalton*speed**2/(2.0e3_dp*qe), &
                    10.0_dp), n, t, self%plasma%zeff, sigma, d)
                rate = n*sigma
                last = l + h
            else if (l - last > gyration) then
                if (.not. associated(self%outside)) exit
                ! the atom can meet the plasma again behind the hole of the torus
                call self%outside%again(x + l*v/speed, v/speed, next)
                if (.not. next < huge(next)) exit
                l = l + next; last = l
                cycle
            end if
            if (used + rate*h >= depth) then
                l = l + (depth - used)/rate
                lost = .false.
                exit
            end if
            used = used + rate*h
            l = l + h
        end do
        if (lost) then
            if (.not. associated(self%outside)) return
            associate (hit => self%outside%hit(marker))
                hit%direction = v/speed
                ! from the last point that is certainly in the plasma
                x = x + max(last - h/2, 0.0_dp)*hit%direction
                call line_on_wall(self%outside%orbit%mesh, x, hit%direction, 0.0_dp, l, k)
                hit%triangle = k; hit%x = x
                if (k > 0) hit%x = x + l*hit%direction
            end associate
            return
        end if
        call centre(self%space, km, x + l*v/speed, v, found)
        lost = found(1) >= 1
        if (lost .and. associated(self%outside)) &
            call self%outside%start(marker, x + l*v/speed, v, g, found, lost)
        if (lost) return
        place = [sqrt(found(1))*cos(found(2)), sqrt(found(1))*sin(found(2)), found(3)]
        pitch = found(4)
    end subroutine atoms_flight

    !> Table of the reactions in the tally for fast ions of the mass [u], charge and largest energy
    !> [J]. Thermal ions: masses [u], charges, densities over that of the electrons, temperature
    !> ion_t [keV] at equidistant r. n_e from the plasma.
    subroutine fast_reactions(tally, mass, charge, largest, ions, charges, shares, plasma, ion_t)
        type(boozer_mc_tally_t), intent(inout) :: tally
        real(dp), intent(in) :: mass, charge, largest, ions(:), charges(:), shares(:), ion_t(:)
        type(beam_plasma_t), intent(in) :: plasma
        integer, parameter :: energies = 200
        type(fast_rule_t) :: rule
        real(dp) :: r, n, t, x, e, sigma_v, unused(2)
        integer :: i, j, k, m, fast, target(size(ions))
        if (allocated(tally%rate)) deallocate (tally%rate)
        allocate (tally%rate(energies, REACTION_CHANNELS, tally%shells), source=0.0_dp)
        ! from 1 keV, below which nothing reacts, to 1.5 times the largest energy
        tally%lowest = log(1.0e3_dp*qe)
        tally%spacing = (log(max(1.5_dp*largest, 2.0e3_dp*qe)) - tally%lowest)/(energies - 1)
        rule = fast_rule()
        fast = isotope(mass, charge)
        if (fast == 0) return
        target = [(isotope(ions(j), charges(j)), j=1, size(ions))]
        !$omp parallel do collapse(2) private(r, n, t, x, e, i, j, m, sigma_v, unused)
        do k = 1, tally%shells
            do i = 1, energies
                r = (k - 0.5_dp)/tally%shells
                call plasma%at(r, n, t)
                x = r*(size(ion_t) - 1); m = min(int(x) + 1, size(ion_t) - 1); x = x - m + 1
                t = (1 - x)*ion_t(m) + x*ion_t(m + 1)
                e = exp(tally%lowest + tally%spacing*(i - 1))/(1.0e3_dp*qe)
                do m = 1, REACTION_CHANNELS
                    do j = 1, size(ions)
                        if (target(j) == 0 .or. fast_target(m, fast) /= target(j)) cycle
                        call target_reactivity(rule, m, fast, sqrt(2*e/mass), t, sigma_v, &
                            unused(1), unused(2))
                        tally%rate(i, m, k) = tally%rate(i, m, k) + n*1.0e20_dp*shares(j)*sigma_v
                    end do
                end do
            end do
        end do
        !$omp end parallel do
    contains
        ! hydrogen isotope or helium-3 of the mass [u] and charge, 0 for other nuclei
        pure integer function isotope(mass, charge) result(k)
            real(dp), intent(in) :: mass, charge
            do k = isotopes, 1, -1
                if (nint(mass) == nint(isotope_mass(k)) .and. nint(charge) == isotope_charge(k)) return
            end do
        end function isotope
    end subroutine fast_reactions

    !> Edges of the ages with which the profiles at the times follow without interpolation from a
    !> source that changes at the times change.
    pure function fast_ages(times, change, longest) result(age)
        real(dp), intent(in) :: times(:), change(:), longest
        real(dp), allocatable :: age(:)
        real(dp) :: d, next
        integer :: i, j
        age = [0.0_dp]
        do
            next = longest
            do i = 1, size(times)
                do j = 1, size(change)
                    d = times(i) - change(j)
                    if (d > age(size(age))*(1 + 1.0e-9_dp) + 1.0e-12_dp*longest) next = min(next, d)
                end do
            end do
            age = [age, next]
            if (next >= longest) exit
        end do
    end function fast_ages

    !> Profiles at a time of the source that has the factors strength(j) from the times change(j)
    !> on, or without time the steady ones of a source that is on since the longest age of the tally.
    !> error holds the standard errors from the batches.
    subroutine fast_orbit_profiles(space, plasma, tally, profiles, error, change, strength, time)
        type(beam_space_t), intent(in) :: space
        type(beam_plasma_t), intent(in) :: plasma
        type(boozer_mc_tally_t), intent(in) :: tally
        type(fast_ion_profiles_t), intent(out) :: profiles, error
        real(dp), intent(in), optional :: change(:), strength(:), time
        real(dp) :: q(TALLY_N, tally%shells, tally%batches), lost(2, 3, tally%batches), &
            alive(2, tally%batches), born(2, tally%batches), factor, age, before, part
        real(dp) :: shield(tally%shells), root(tally%shells)
        integer :: i, j, k, bins
        bins = size(tally%age) - 1
        q = 0; lost = 0; alive = 0; born = 0
        k = 1
        if (present(time)) k = size(change)
        before = 0
        do j = 1, k
            factor = 1; age = tally%age(bins + 1)
            if (present(time)) then
                factor = strength(j) - before
                before = strength(j)
                age = min(time - change(j), age)
                if (age < 0) exit
            end if
            born = born + factor*tally%alive(:, 1, :)
            do i = 1, bins
                part = (age - tally%age(i))/(tally%age(i + 1) - tally%age(i))
                if (part > 1 - 1.0e-9_dp) part = 1
                if (part < 1.0e-9_dp) part = 0
                q = q + factor*part*tally%shell(:, :, i, :)
                lost = lost + factor*part*tally%lost(:, :, i, :)
                if (part < 1) then
                    alive = alive + factor*((1 - part)*tally%alive(:, i, :) &
                        + part*tally%alive(:, i + 1, :))
                    exit
                end if
                if (i == bins) alive = alive + factor*tally%alive(:, bins + 1, :)
            end do
        end do
        do k = 1, tally%shells
            shield(k) = beam_shielding(space, k, plasma, tally%charge)
            root(k) = sqrt(space%surface(k)%b2)
        end do
        profiles = average(spread(1.0_dp, 1, tally%batches))
        error = profiles
        call spreads()
    contains
        ! sum over the batches with the factors w, in the units of the profiles
        type(fast_ion_profiles_t) function average(w) result(o)
            real(dp), intent(in) :: w(:)
            real(dp) :: s(TALLY_N, tally%shells)
            integer :: m
            o = fast_ion_profiles([(m/real(tally%shells, dp), m=0, tally%shells)], space%volume)
            s = 0
            do m = 1, size(w)
                s = s + w(m)*q(:, :, m)/spread(space%volume, 1, TALLY_N)
                o%lost(LOSS_PROMPT) = o%lost(LOSS_PROMPT) + w(m)*lost(2, 1, m)
                o%lost(LOSS_ORBIT) = o%lost(LOSS_ORBIT) + w(m)*lost(2, 2, m)
                o%lost(LOSS_EXCHANGE) = o%lost(LOSS_EXCHANGE) + w(m)*lost(2, 3, m)
                o%escaped(LOSS_PROMPT) = o%escaped(LOSS_PROMPT) + w(m)*lost(1, 1, m)
                o%escaped(LOSS_ORBIT) = o%escaped(LOSS_ORBIT) + w(m)*lost(1, 2, m)
                o%escaped(LOSS_EXCHANGE) = o%escaped(LOSS_EXCHANGE) + w(m)*lost(1, 3, m)
                o%stored = o%stored + w(m)*alive(2, m); o%growth = o%growth + w(m)*alive(1, m)
                o%power = o%power + w(m)*born(2, m); o%source = o%source + w(m)*born(1, m)
            end do
            o%density = s(TALLY_NUMBER, :); o%parallel = s(TALLY_PARALLEL, :)
            o%perpendicular = s(TALLY_PERPENDICULAR, :)
            o%unshielded = s(TALLY_CURRENT, :)/root; o%current = o%unshielded*shield
            o%electrons = s(TALLY_ELECTRONS, :); o%ions = s(TALLY_IONS, :)
            o%thermal = s(TALLY_THERMAL, :); o%particles = s(TALLY_JOINED, :)
            o%reactions = s(TALLY_REACTION + 1:, :)
        end function average

        ! the sum of n batches varies by sqrt(n) times the standard deviation of one
        subroutine spreads()
            type(fast_ion_profiles_t) :: o
            real(dp) :: w(tally%batches), n
            integer :: m
            n = tally%batches
            error = fast_ion_profiles(profiles%rho, profiles%volume)
            do m = 1, tally%batches
                w = 0; w(m) = 1
                o = average(w)
                error%electrons = error%electrons + (o%electrons - profiles%electrons/n)**2
                error%ions = error%ions + (o%ions - profiles%ions/n)**2
                error%thermal = error%thermal + (o%thermal - profiles%thermal/n)**2
                error%particles = error%particles + (o%particles - profiles%particles/n)**2
                error%density = error%density + (o%density - profiles%density/n)**2
                error%parallel = error%parallel + (o%parallel - profiles%parallel/n)**2
                error%perpendicular = error%perpendicular &
                    + (o%perpendicular - profiles%perpendicular/n)**2
                error%unshielded = error%unshielded + (o%unshielded - profiles%unshielded/n)**2
                error%current = error%current + (o%current - profiles%current/n)**2
                error%reactions = error%reactions + (o%reactions - profiles%reactions/n)**2
                error%lost = error%lost + (o%lost - profiles%lost/n)**2
                error%escaped = error%escaped + (o%escaped - profiles%escaped/n)**2
                error%stored = error%stored + (o%stored - profiles%stored/n)**2
                error%growth = error%growth + (o%growth - profiles%growth/n)**2
            end do
            n = n/(n - 1)
            error%electrons = sqrt(n*error%electrons); error%ions = sqrt(n*error%ions)
            error%thermal = sqrt(n*error%thermal); error%particles = sqrt(n*error%particles)
            error%density = sqrt(n*error%density); error%parallel = sqrt(n*error%parallel)
            error%perpendicular = sqrt(n*error%perpendicular)
            error%unshielded = sqrt(n*error%unshielded); error%current = sqrt(n*error%current)
            error%reactions = sqrt(n*error%reactions)
            error%lost = sqrt(n*error%lost); error%escaped = sqrt(n*error%escaped)
            error%stored = sqrt(n*error%stored); error%growth = sqrt(n*error%growth)
        end subroutine spreads
    end subroutine fast_orbit_profiles

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function cross
end module milca_fast_orbits
