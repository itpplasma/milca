!> Steps of the centres by collisions with the sums of the squares of their parts in two directions
!> across the field and along it, of the product of the first two [m^2], and their number.
module watched_scatter
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_orbit, only: orbit_frame
    use milca_fast_orbits, only: fast_scatter_t
    use milca_flux_chart, only: flux_point_t, flux_field
    implicit none
    private
    public :: watched_t, sums_of_steps
    real(dp), target :: sums_of_steps(5) = 0
    type, extends(fast_scatter_t) :: watched_t
        real(dp), pointer :: sums(:) => null()
    contains
        procedure :: move => watched_move
    end type
contains
    subroutine watched_move(self, place, step, out)
        class(watched_t), intent(in) :: self
        real(dp), intent(inout) :: place(3)
        real(dp), intent(in) :: step(2)
        logical, intent(out) :: out
        type(flux_point_t) :: before, after
        real(dp) :: b(3), e1(3), e2(3), d(3)
        call chart_point(before)
        call self%fast_scatter_t%move(place, step, out)
        call chart_point(after)
        b = flux_field(before); b = b/norm2(b)
        call orbit_frame(b, e1, e2)
        d = after%x - before%x
        !$omp critical
        self%sums = self%sums + [dot_product(d, e1)**2, dot_product(d, e2)**2, dot_product(d, b)**2, &
            dot_product(d, e1)*dot_product(d, e2), 1.0_dp]
        !$omp end critical
    contains
        subroutine chart_point(p)
            type(flux_point_t), intent(out) :: p
            call self%space%label%eq%evaluate(hypot(place(1), place(2)), atan2(place(2), place(1)), &
                place(3), p)
        end subroutine chart_point
    end subroutine watched_move
end module watched_scatter

!> Checks of fast ions as orbits, docs/fast-ions.md. Usage: test_fast_orbits CASE WOUT, with the
!> tokamak of examples/heating.
program test_fast_orbits
    use, intrinsic :: iso_fortran_env, only: dp => real64
    !$ use omp_lib, only: omp_set_num_threads
    use fortnum_cubic_spline, only: cubic_spline_eval
    use fortnum_rng, only: rng_t
    use milca_beam_stopping, only: beam_stopping_build, beam_cross_section
    use fast_ion_life, only: over_life, frequencies
    use milca_beam_fusion, only: fast_rule, target_reactivity
    use milca_fusion_channels, only: DEUTERIUM
    use milca_boozer_mc
    use milca_edge_impurity_mc, only: marker_rng
    use milca_fast_ions
    use milca_fast_orbits
    use milca_flux_chart, only: flux_point_t, flux_field
    use milca_flux_sfl, only: sfl_flux_t, sfl_flux_init, SFL_BOOZER
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_neutral_beam
    use milca_neutral_beam_leaves, only: beam_exchange
    use milca_plasma_mc, only: mc_plasma_t, mc_particle_t
    use watched_scatter
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), qe = 1.602176634e-19_dp, eps0 = 8.8541878128e-12_dp, &
        dalton = 1.66053906892e-27_dp, deuteron = 2.014_dp*dalton
    type(vmec_flux_t) :: source
    type(sfl_flux_t), target :: chart
    type(boozer_mc_field_t) :: f
    type(beam_space_t), target :: space
    type(beam_plasma_t) :: plasma
    type(mc_plasma_t) :: ions
    type(mc_particle_t) :: particle
    type(boozer_mc_control_t) :: control
    type(boozer_mc_end_t), allocatable :: ends(:)
    character(1024) :: which, path, reason
    real(dp), save :: ions_at ! [eV]. Saved, or `fusion` as an argument would need a trampoline
    integer :: status
    call get_command_argument(1, which); call get_command_argument(2, path)
    if (which == 'reactions') then
        call reactions()
        stop
    end if
    call vmec_flux_read(trim(path), 1.0_dp, source, status, reason)
    if (status /= 0) error stop 'equilibrium'
    call sfl_flux_init(chart, source, SFL_BOOZER, 1, 33, 12, 0, 49, 1, status)
    if (status /= 0) error stop 'Boozer angles'
    particle%mass = deuteron; particle%nuclear = 1
    ions%mass = [deuteron]; ions%charge = [1.0_dp]; ions%share = [1.0_dp]
    call beam_stopping_build(2.014_dp, 6, plasma%stopping, status)
    plasma%zeff = 1; plasma%ion = 2.014_dp
    select case (which)
    case ('slowing'); call slowing()
    case ('losses'); call losses()
    case ('places'); call places()
    case ('scatter'); call scatter()
    case ('exchange'); call exchange_law()
    case ('births'); call births()
    case ('surface'); call surface()
    case default; error stop 'unknown case'
    end select
contains
    ! Field times factor, density [m^-3] and temperature [eV], also of the ions unless theirs is
    ! given, over the whole plasma
    subroutine uniform(factor, density, temperature, shells, ion_t)
        real(dp), intent(in) :: factor, density, temperature
        real(dp), intent(in), optional :: ion_t
        integer, intent(in) :: shells
        call boozer_mc_field(f, chart, 1, source%b0*factor, [32, 40, 14], status)
        if (status /= BOOZER_MC_OK) error stop 'field'
        call beam_space_build(chart, 1, source%b0*factor, shells, space, status, .true.)
        if (status /= 0) error stop 'shells'
        ions_at = temperature
        if (present(ion_t)) ions_at = ion_t
        call boozer_mc_profiles(f, [1, 1, 1, 1]*density, [1, 1, 1, 1]*temperature, &
            [1, 1, 1, 1]*1.0_dp, status, [1, 1, 1, 1]*ions_at)
        if (status /= BOOZER_MC_OK) error stop 'profiles'
        plasma%rho = [0.0_dp, 1.0_dp]
        plasma%density = [1, 1]*density/1.0e20_dp; plasma%temperature = [1, 1]*temperature/1.0e3_dp
    end subroutine uniform

    ! Thin orbits (100 T) in a uniform plasma, with the frequencies of the NRL formulary for the
    ! exact Maxwellian functions. The means over the life follow from the backward equation of the
    ! energy with its diffusion, those in time and the current without the diffusion, which
    ! neglects the order T/E = 0.5 %. Reactions follow E^2.5, and the energy of a step is that before
    ! its collision. The current needs the bounce-averaged scattering of the pitch
    ! on the surface.
    subroutine slowing()
        real(dp), parameter :: density = 2.0e20_dp, t = 200, ion_t = 300, energy = 6.0e4_dp*qe, &
            logarithm = 17
        integer, parameter :: n = 3200, shells = 10, steps = 20000
        real(dp) :: given(4, n), weight(n), energies(n), pitch(4), v, rate(2), turn, h, time, s, &
            number, stored, life(0:steps), e(0:steps), depth(0:steps), current, &
            free, expected, w(3), at(3), mean(5)
        real(dp), allocatable :: reference(:)
        type(boozer_mc_tally_t) :: tally
        type(fast_ion_profiles_t) :: o, d
        integer :: k, i, last
        ions%coulomb_log = logarithm
        call uniform(50.0_dp, density, t, shells, ion_t)
        pitch = [0.9_dp, 0.6_dp, 0.75_dp, 0.2_dp]
        do k = 1, n
            given(:, k) = [0.3025_dp, 0.0_dp, 2*pi*golden(k, 0.438447187_dp), &
                pitch(1 + mod((k - 1)/16, 4))]
        end do
        weight = 1.0e18_dp; energies = energy
        control%thermal_factor = 1.5_dp; control%t_max = 1; control%tolerance = 1.0e-6_dp
        ! reference from birth to 3 T/2
        v = sqrt(2*energy/deuteron)
        h = 2.0e-3_dp/steps
        life(0) = 0; e(0) = energy; depth(0) = 0; free = 0
        last = 0
        do i = 1, steps
            call frequencies(v, 2.014_dp, density, t, 2.014_dp, [1, 1]*logarithm, rate, turn, &
                ion_t=ion_t)
            ! midpoint
            expected = v*exp(-sum(rate)*h/4)
            call frequencies(expected, 2.014_dp, density, t, 2.014_dp, [1, 1]*logarithm, rate, turn, &
                ion_t=ion_t)
            e(i) = e(i - 1)*exp(-sum(rate)*h)
            if (e(i) < 1.5_dp*ion_t*qe) exit
            last = i
            life(i) = life(i - 1) + h; depth(i) = depth(i - 1) + turn*h
            v = sqrt(2*e(i)/deuteron)
            free = free + h*expected*exp(-(depth(i) + depth(i - 1))/2)
        end do
        number = life(last)
        if (last == steps) error stop 'reference too short'
        tally%shells = shells
        at = [0.3_dp, 0.7_dp, 0.9_dp]*number
        tally%age = fast_ages(at, [0.0_dp, 0.5_dp*number], control%t_max)
        call fast_reactions(tally, 2.014_dp, 1.0_dp, energy, [2.014_dp], [1.0_dp], [1.0_dp], plasma, &
            [1, 1]*ion_t/1.0e3_dp)
        call boozer_mc_run(f, ions, particle, 1.0_dp, energy, control, ends, status, given, &
            energies, weight, tally)
        if (status /= BOOZER_MC_OK) error stop 'run'
        call fast_orbit_profiles(space, plasma, tally, o, d)
        if (abs(o%energy_defect()) > 1.0e-10_dp*o%power .or. abs(o%particle_defect()) > &
            1.0e-10_dp*o%source) error stop 'balance'
        call same('source', o%power, sum(weight)*energy, 0.0_dp, 1.0e-12_dp)
        mean = over_life(energy, 2.014_dp, density, t, 2.014_dp, [1, 1]*logarithm, fusion, ion_t)
        call same('fast ions', total(o%density), sum(weight)*mean(1), sums(d%density), 2.0e-3_dp)
        call same('energy', total(o%parallel/2 + o%perpendicular), sum(weight)*mean(2), &
            sums(d%perpendicular), 2.0e-3_dp)
        call same('to electrons', total(o%electrons), sum(weight)*mean(3), sums(d%electrons), &
            2.0e-3_dp)
        call same('to ions', total(o%ions), sum(weight)*mean(4), sums(d%ions), 2.0e-3_dp)
        call same('reactions', total(o%reactions(REACTION_DDN, :)), sum(weight)*mean(5), &
            sums(d%reactions(REACTION_DDN, :)), 1.0e-2_dp)
        ! the ions stay on the surface of their birth, sqrt(0.3025) = 0.55
        if (o%particles(6)*space%volume(6) < 0.999_dp*o%source) error stop 'left the surface'
        ! current of every pitch
        call adjoint(pitch, depth(:last), [(sqrt(2*e(i)/deuteron), i=0, last)], h, reference)
        current = qe*sum(weight)*sum(reference)/4
        ! finite collisionality: 1.8 +- 0.3 % here, 0.9 +- 0.4 % at an eighth of the density
        call same('current', total(o%unshielded), current, sums(d%unshielded), 0.02_dp)
        print '(a, f8.4)', 'the same without mirrors over that with them: ', &
            qe*sum(weight)*sum(pitch)/4*free/current
        ! The electrons drag Z_b times as much current against ions of the charge Z_b: 1 - Z_b a is
        ! left, with the same a in the same plasma
        block
            type(boozer_mc_tally_t) :: other
            type(boozer_mc_end_t), allocatable :: few(:)
            type(boozer_mc_control_t) :: short
            type(fast_ion_profiles_t) :: p, unused
            real(dp) :: left(2)
            short = control; short%t_max = 1.0e-6_dp
            other%shells = shells
            call boozer_mc_run(f, ions, particle, 2.0_dp, energy, short, few, status, given(:, :32), &
                energies(:32), weight(:32), other)
            if (status /= BOOZER_MC_OK) error stop 'run with the charge 2'
            call fast_orbit_profiles(space, plasma, other, p, unused)
            left = [o%current(6)/o%unshielded(6), p%current(6)/p%unshielded(6)]
            call same('current left, charge 2', left(2), 2*left(1) - 1, 0.0_dp, 1.0e-9_dp)
        end block
        ! on for half of the life: W = S int E over the ages in the pulse
        do k = 1, 3
            call fast_orbit_profiles(space, plasma, tally, o, d, [0.0_dp, 0.5_dp*number], &
                [1.0_dp, 0.0_dp], at(k))
            if (abs(o%energy_defect()) > 1.0e-10_dp*sum(weight)*energy) error stop 'balance in time'
            time = 0
            do i = 1, last
                s = life(i) - h/2
                if (s < at(k) .and. s > at(k) - 0.5_dp*number) time = time + h*(e(i) + e(i - 1))/2
            end do
            w(k) = sum(weight)*time
            call same('energy in time', total(o%parallel/2 + o%perpendicular), w(k), &
                sums(d%perpendicular), 0.01_dp + 2*h/number)
        end do
    end subroutine slowing

    ! D(d,n)He3 per second and fast ion of the energy e [J] in the uniform plasma
    real(dp) function fusion(e) result(rate)
        real(dp), intent(in) :: e
        real(dp) :: unused(2)
        call target_reactivity(fast_rule(), REACTION_DDN, DEUTERIUM, sqrt(2*e/(1.0e3_dp*qe) &
            /2.014_dp), ions_at/1.0e3_dp, rate, unused(1), unused(2))
        rate = plasma%density(1)*1.0e20_dp*rate
    end function fusion

    ! <v_par B>/<B^2>^(1/2) over the life per ion [m] for births at theta = 0 with the pitches. u is its
    ! mean at the later scattering depth over v for the start at lambda:
    !   du/ds <B/|xi|> = 2 d/dlambda(lambda <|xi|> du/dlambda), xi = sqrt(1 - lambda B),
    ! u = <B^2>^(1/2)/<B/|xi|> at s = 0 and u = 0 for trapped ions.
    subroutine adjoint(pitch, depth, speed, h, moment)
        real(dp), intent(in) :: pitch(:), depth(0:), speed(0:), h
        real(dp), allocatable, intent(out) :: moment(:)
        integer, parameter :: nt = 256, nl = 400, ns = 4000
        real(dp) :: b(nt), w(nt), lambda(0:nl), mass(0:nl), flow(nl), u(0:nl), a(0:nl), c(0:nl), &
            r(0:nl), x, top, ds, seen(size(pitch), 0:ns), middle, field(3), y
        type(flux_point_t) :: p
        integer :: i, j, k
        do i = 1, nt
            call chart%evaluate(0.55_dp, 2*pi*(i - 1)/nt, 0.0_dp, p)
            field = flux_field(p)*space%unit
            b(i) = norm2(field)
        end do
        w = 1/b**2/sum(1/b**2)
        top = maxval(b)
        ! nodes denser at the boundary of the trapped ions
        lambda = [((1 - (1 - real(i, dp)/nl)**2)/top, i=0, nl)]
        do i = 1, nl
            middle = (lambda(i) + lambda(i - 1))/2
            flow(i) = 2*middle*sum(w*sqrt(max(1 - middle*b, 0.0_dp)))/(lambda(i) - lambda(i - 1))
        end do
        do i = 0, nl - 1
            x = lambda(i)
            mass(i) = sum(w*b/sqrt(1 - x*b))
            u(i) = sqrt(sum(w*b**2))/mass(i)
        end do
        u(nl) = 0
        do i = 0, nl - 1
            x = (lambda(i + 1) - lambda(max(i - 1, 0)))/2
            mass(i) = mass(i)*x
        end do
        ds = depth(ubound(depth, 1))/ns
        do k = 0, ns
            if (k > 0) then
                ! Crank-Nicolson after two damped steps
                y = merge(1.0_dp, 0.5_dp, k <= 2)
                do i = 0, nl - 1
                    r(i) = mass(i)*u(i) + (1 - y)*ds*flow(i + 1)*(u(i + 1) - u(i))
                    if (i > 0) r(i) = r(i) - (1 - y)*ds*flow(i)*(u(i) - u(i - 1))
                end do
                ! tridiagonal system, u(nl) = 0
                do i = 0, nl - 1
                    a(i) = mass(i) + y*ds*flow(i + 1)
                    if (i > 0) then
                        a(i) = a(i) + y*ds*flow(i) - (y*ds*flow(i))**2/a(i - 1)
                        r(i) = r(i) + y*ds*flow(i)*r(i - 1)/a(i - 1)
                    end if
                end do
                do i = nl - 1, 0, -1
                    u(i) = r(i)
                    if (i < nl - 1) u(i) = u(i) + y*ds*flow(i + 1)*u(i + 1)
                    u(i) = u(i)/a(i)
                end do
            end if
            do j = 1, size(pitch)
                x = (1 - pitch(j)**2)/b(1)
                seen(j, k) = 0
                if (x >= 1/top) cycle
                i = min(count(lambda <= x), nl)
                y = (x - lambda(i - 1))/(lambda(i) - lambda(i - 1))
                seen(j, k) = sign((1 - y)*u(i - 1) + y*u(i), pitch(j))
            end do
        end do
        c = 0
        allocate (moment(size(pitch)), source=0.0_dp)
        do i = 1, ubound(depth, 1)
            x = (depth(i) + depth(i - 1))/2/ds
            k = min(int(x), ns - 1)
            x = x - k
            moment = moment + h*(speed(i) + speed(i - 1))/2*((1 - x)*seen(:, k) + x*seen(:, k + 1))
        end do
    end subroutine adjoint

    ! Wide orbits in the field of the device, ions of two energies born everywhere, a cut in time:
    ! energy and particles are found again, and every weight counts.
    subroutine losses()
        integer, parameter :: n = 400, shells = 12, few = 100
        real(dp) :: given(4, n), weight(n), energies(n), lost
        type(boozer_mc_tally_t) :: tally
        type(fast_ion_profiles_t) :: o, d
        type(boozer_mc_end_t), allocatable :: tallied(:)
        integer :: k
        call uniform(1.0_dp, 1.0e20_dp, 800.0_dp, shells)
        do k = 1, n
            given(:, k) = [golden(k, 0.754877666_dp)*1.05_dp, 2*pi*golden(k, 0.569840291_dp), &
                2*pi*golden(k, 0.438447187_dp), 2*golden(k, 0.618033989_dp) - 1]
            weight(k) = 1.0e18_dp*(1 + mod(k, 3)); energies(k) = merge(8.0e4_dp, 4.0e4_dp, &
                mod(k, 2) == 0)*qe
        end do
        control%t_max = 4.0e-3_dp
        tally%shells = shells; tally%age = [0.0_dp, 1.0e-4_dp, 1.0e-3_dp, 4.0e-3_dp]
        call boozer_mc_run(f, ions, particle, 1.0_dp, 1.0_dp, control, ends, status, given, &
            energies, weight, tally)
        if (status /= BOOZER_MC_OK) error stop 'run'
        call fast_orbit_profiles(space, plasma, tally, o, d)
        print '(a, 5es11.3)', 'source, prompt, orbit, stored [W], defect: ', o%power, &
            o%lost(LOSS_PROMPT:LOSS_ORBIT), o%stored, o%energy_defect()
        call same('source', o%power, sum(weight*energies), 0.0_dp, 1.0e-12_dp)
        if (abs(o%energy_defect()) > 1.0e-10_dp*o%power) error stop 'energy'
        if (abs(o%particle_defect()) > 1.0e-10_dp*o%source) error stop 'particles'
        lost = sum(weight*ends%energy, ends%kind == END_LOST)
        call same('lost', sum(o%lost), lost, 0.0_dp, 1.0e-10_dp)
        call same('stored', o%stored, sum(weight*ends%energy, ends%kind == END_TIME), 0.0_dp, &
            1.0e-10_dp)
        if (o%lost(LOSS_PROMPT) < 0.02_dp*o%power .or. o%stored < 0.02_dp*o%power .or. &
            .not. o%lost(LOSS_ORBIT) > 0) error stop 'nothing tested'
        ! outside of the plasma at birth
        if (count(ends%kind == END_LOST .and. ends%prompt .and. ends%t <= 0) &
            /= count(given(1, :) >= 1)) error stop 'births outside'
        ! the same ends without the sums over the markers. One thread, because the rounding depends on
        ! the markers that are advanced together
        !$ call omp_set_num_threads(1)
        call boozer_mc_run(f, ions, particle, 1.0_dp, 1.0_dp, control, tallied, status, &
            given(:, :few), energies(:few), weight(:few), tally)
        if (status /= BOOZER_MC_OK) error stop 'run of few'
        call boozer_mc_run(f, ions, particle, 1.0_dp, 1.0_dp, control, ends, status, &
            given(:, :few), energies(:few), weight(:few))
        if (status /= BOOZER_MC_OK) error stop 'run without sums'
        if (any(ends%kind /= tallied%kind .or. abs(ends%t - tallied%t) > 0)) &
            error stop 'ends without sums'
        if (count(given(1, :few) >= 1) == 0) error stop 'no births outside'
    end subroutine losses

    ! Trapped ions of one pitch on wide orbits through a temperature that falls to a fifteenth and a
    ! density that is flat up to two thirds of the radius and falls to a quarter: the heat
    ! of the electrons in every shell is their rate times the energy density that the steps of the
    ! orbits give. Collisions after a fixed number of steps, or at the end of steps whose number
    ! depends on the last collision, put the heat elsewhere, by 4 to 10 % here.
    subroutine places()
        integer, parameter :: n = 1600, shells = 200, group = 20
        real(dp), parameter :: t = 1500, cold = 100, density = 2.0e20_dp, logarithm = 17
        real(dp) :: given(4, n), weight(n), energies(n), rate(2), turn, expected(shells), &
            heat(shells), error(shells), kinetic, x
        type(boozer_mc_tally_t) :: tally
        type(fast_ion_profiles_t) :: o, d
        integer :: k
        ions%coulomb_log = logarithm
        call uniform(1.0_dp, density, t, shells)
        call boozer_mc_profiles(f, [4, 4, 4, 1]*density/4, [(t + (cold - t)*k/3, k=0, 3)], &
            [1, 1, 1, 1]*1.0_dp, status)
        if (status /= BOOZER_MC_OK) error stop 'profiles'
        do k = 1, n
            given(:, k) = [0.45_dp + 0.1_dp*golden(k, 0.754877666_dp), 0.0_dp, &
                2*pi*golden(k, 0.438447187_dp), 0.375_dp]
        end do
        weight = 1.0e18_dp; energies = 8.0e4_dp*qe
        control%t_max = 2.0e-3_dp
        tally%shells = shells; tally%age = [0.0_dp, control%t_max]
        call boozer_mc_run(f, ions, particle, 1.0_dp, 1.0_dp, control, ends, status, given, &
            energies, weight, tally)
        if (status /= BOOZER_MC_OK) error stop 'run'
        call fast_orbit_profiles(space, plasma, tally, o, d)
        expected = 0
        do k = 1, shells
            if (.not. o%density(k) > 0) cycle
            ! at the mean energy, on which the rate hardly depends
            kinetic = o%parallel(k)/2 + o%perpendicular(k)
            x = (k - 0.5_dp)/shells
            call frequencies(sqrt(2*kinetic/o%density(k)/deuteron), 2.014_dp, &
                density*min(1 - 0.75_dp*(3*x - 2), 1.0_dp), t + (cold - t)*x, 2.014_dp, &
                [1, 1]*logarithm, rate, turn)
            expected(k) = rate(1)*kinetic
        end do
        heat = o%electrons*space%volume; error = d%electrons*space%volume
        expected = expected*space%volume
        do k = 7*group + 1, shells, group
            call same('electrons, '//achar(iachar('0') + k/group)//' tenths on', &
                sum(heat(k:k + group - 1)), sum(expected(k:k + group - 1)), &
                norm2(error(k:k + group - 1)), 0.01_dp)
        end do
    end subroutine places

    ! Classical diffusion: the mean square of the ways of the centres in space, per direction across the
    ! field the square of m/(Z e B) times the scatter of the velocity across the field, from the
    ! frequencies of the formulary, averaged over the time that a passing ion spends at a place.
    subroutine scatter()
        integer, parameter :: n = 1600, nt = 128
        real(dp), parameter :: density = 2.0e20_dp, t = 1000, energy = 6.0e4_dp*qe, pitch = 0.8_dp, &
            logarithm = 17, span = 2.0e-4_dp
        real(dp) :: given(4, n), rate(2), turn, along, v, b, first, xi2, w, weight, mean, expected, &
            sums(5)
        type(watched_t) :: shift
        type(flux_point_t) :: p
        integer :: i, k
        ions%coulomb_log = logarithm
        call uniform(50.0_dp, density, t, 10)
        call shift%build(space)
        shift%reach = 0 ! a step after every collision
        shift%sums => sums_of_steps
        do k = 1, n
            given(:, k) = [0.3025_dp, 0.0_dp, 2*pi*golden(k, 0.438447187_dp), pitch]
        end do
        control%t_max = span
        call boozer_mc_run(f, ions, particle, 1.0_dp, energy, control, ends, status, given, &
            scatter=shift)
        if (status /= BOOZER_MC_OK) error stop 'run'
        sums = sums_of_steps
        v = sqrt(2*energy/deuteron)
        call frequencies(v, 2.014_dp, density, t, 2.014_dp, [1, 1]*logarithm, rate, turn, along)
        mean = 0; weight = 0; first = 0
        do i = 1, nt
            call chart%evaluate(0.55_dp, 2*pi*(i - 1)/nt, 0.0_dp, p)
            b = norm2(flux_field(p))*space%unit
            if (i == 1) first = b
            ! (v_par/v)^2, and the time at a place, 1/(B v_par)
            xi2 = 1 - (1 - pitch**2)*b/first
            w = 1/(b*sqrt(xi2))
            mean = mean + w*(deuteron*v/(qe*b))**2*(turn*(1 + xi2) + along*(1 - xi2))/2
            weight = weight + w
        end do
        expected = n*span*mean/weight
        print '(a, f8.1)', 'steps per ion: ', sums(5)/n
        call same('across the field', sums(1), expected, sqrt(2/sums(5))*expected, 0.01_dp)
        call same('the other direction', sums(2), expected, sqrt(2/sums(5))*expected, 0.01_dp)
        if (sums(3) > 1.0e-6_dp*sums(1)) error stop 'along the field'
        ! equal squares alone do not tell two independent steps from one on the diagonal
        print '(a, f9.5)', 'correlation of both directions: ', sums(4)/expected
        if (abs(sums(4)) > 4*expected/sqrt(sums(5))) error stop 'the directions are not independent'
    end subroutine scatter

    ! Without collisions in a thin plasma every atom leaves it: the ions left at the age t are
    ! exp(-n_0 sigma v t). In a dense one the share that leaves is the mean of exp(-int n sigma dl)
    ! over the angle of gyration.
    subroutine exchange_law()
        integer, parameter :: n = 8000, flights = 40000, angles = 48, fine = 2000
        real(dp), parameter :: energy = 3.0e4_dp*qe, atoms = 1.0e17_dp
        real(dp) :: given(4, n), sigma, v, nu, share, mean, x(3), e(3), b(3), e1(3), e2(3), u(3), &
            miss, l, depth, start(3), place(3), pitch, d(4), stop_rate, sigma_cx, &
            way(3, fine), flown(3, fine)
        real(dp), allocatable :: centres(:, :)
        type(boozer_mc_tally_t) :: tally
        type(fast_exchange_t) :: exchange
        type(flux_point_t) :: p
        type(rng_t) :: g
        logical :: lost
        integer :: k, i
        call uniform(1.0_dp, 1.0e14_dp, 1000.0_dp, 10)
        v = sqrt(2*energy/deuteron)
        exchange%space => space; exchange%plasma = plasma; exchange%mass = deuteron
        exchange%atoms = [1, 1, 1]*atoms
        nu = exchange%rate(0.3_dp, v)
        call beam_exchange(energy/(1.0e3_dp*qe)/(deuteron/dalton), sigma)
        call same('rate', nu, atoms*sigma*1.0e-20_dp*v, 0.0_dp, 1.0e-12_dp)
        sigma_cx = sigma
        do k = 1, n
            given(:, k) = [0.1_dp*golden(k, 0.754877666_dp), 2*pi*golden(k, 0.569840291_dp), &
                2*pi*golden(k, 0.438447187_dp), 1 - 0.1_dp*golden(k, 0.618033989_dp)]
        end do
        control%collisions = .false.; control%t_max = 2/nu; control%tolerance = 1.0e-5_dp
        tally%shells = 10; tally%age = [0.0_dp, 0.5_dp/nu, 1/nu, 2/nu]
        call boozer_mc_run(f, ions, particle, 1.0_dp, energy, control, ends, status, given, &
            tally=tally, exchange=exchange)
        if (status /= BOOZER_MC_OK) error stop 'run'
        if (any(ends%kind == END_LOST)) error stop 'orbits are lost'
        do k = 2, 4
            share = exp(-tally%age(k)*nu)
            call same('ions left', sum(tally%alive(1, k, :))/n, share, sqrt(share*(1 - share)/n), &
                5.0e-3_dp)
        end do
        ! dense plasma, flights from r = 0.7. An ion whose centre lies outside is lost as well
        plasma%density = [0.2_dp, 0.2_dp]
        exchange%plasma = plasma
        start = [0.7_dp, 0.0_dp, 0.4_dp]
        call beam_cross_section(plasma%stopping, energy/(1.0e3_dp*qe)/(deuteron/dalton), 0.2_dp, &
            1.0_dp, 1.0_dp, sigma, d)
        stop_rate = 0.2_dp*sigma
        call chart%evaluate(0.7_dp, 0.0_dp, 0.4_dp, p)
        b = flux_field(p)*space%unit; e = b/norm2(b)
        e1 = cross(e, [0.0_dp, 0.0_dp, 1.0_dp]); e1 = e1/norm2(e1); e2 = cross(e, e1)
        x = p%x
        mean = 0
        do i = 1, angles
            u = 0.2_dp*e + sqrt(1 - 0.04_dp)*(cos(2*pi*i/angles)*e1 + sin(2*pi*i/angles)*e2)
            ! particle at x - m v x B/(Z e B^2)
            place = x - deuteron*v/(qe*dot_product(b, b))*cross(u, b)
            depth = 0; l = 4.0_dp/fine
            do k = 1, fine
                call space%find(place + (k - 0.5_dp)*l*u, d(:3), p, miss)
                if (miss > 1.0e-9_dp*space%label%size) exit
                way(:, k) = place + (k - 0.5_dp)*l*u
                flown(:, k) = v*u
            end do
            call fast_centres(space, deuteron, 1.0_dp, way(:, :k - 1), flown(:, :k - 1), centres)
            do k = 1, size(centres, 2)
                if (centres(1, k) >= 1) mean = mean + exp(-depth)*(1 - exp(-stop_rate*l))/angles
                depth = depth + stop_rate*l
            end do
            mean = mean + exp(-depth)/angles
        end do
        share = 0
        !$omp parallel do private(g, place, pitch, lost) reduction(+:share)
        do k = 1, flights
            call marker_rng(control%seed, k, g)
            place = start; pitch = 0.2_dp
            call exchange%flight(k, place, v, pitch, g, lost)
            if (lost) share = share + 1.0_dp/flights
            if (.not. lost .and. (hypot(place(1), place(2)) > 1 .or. abs(pitch) > 1)) &
                error stop 'place of the new ion'
        end do
        !$omp end parallel do
        call same('atoms that leave', share, mean, sqrt(mean*(1 - mean)/flights), 0.003_dp)
        if (mean < 0.1_dp .or. mean > 0.9_dp) error stop 'nothing tested'
        ! gas that grows by e over 1/30 of the minor radius, a gyration radius is 0.03: the events at the
        ! bound times the share that the flight takes have the rate at the gyrating particle
        exchange%plasma%density = [1, 1]*1.0e-12_dp
        call exchange%rings(1.0e10_dp*exp([0.0_dp, 30.0_dp]), energy)
        mean = 0
        do i = 1, angles
            u = 0.2_dp*e + sqrt(1 - 0.04_dp)*(cos(2*pi*i/angles)*e1 + sin(2*pi*i/angles)*e2)
            call space%find(x - deuteron*v/(qe*dot_product(b, b))*cross(u, b), d(:3), p, miss)
            mean = mean + 1.0e10_dp*exp(30*d(1))/angles
        end do
        share = 0
        !$omp parallel do private(g, place, pitch, lost) reduction(+:share)
        do k = 1, flights
            call marker_rng(control%seed, k, g)
            place = start; pitch = 0.2_dp
            call exchange%flight(k, place, v, pitch, g, lost)
            if (lost) share = share + 1.0_dp/flights
        end do
        !$omp end parallel do
        mean = mean/(exchange%rate(0.7_dp, v)/(sigma_cx*1.0e-20_dp*v))
        call same('gas at the particle', share, mean, sqrt(mean*(1 - mean)/flights), 0.01_dp)
        if (mean*exchange%rate(0.7_dp, v)/(sigma_cx*1.0e-20_dp*v) < 1.1_dp*1.0e10_dp*exp(21.0_dp)) &
            error stop 'no gyration tested'
        deallocate (exchange%gas)
        ! an atom that is ionised at once becomes an ion with the same guiding centre, up to the second
        ! order of the gyration radius. Two radii are 0.06 of the minor radius
        exchange%plasma%density = [1, 1]*1.0e6_dp
        l = 0
        do k = 1, 20
            call marker_rng(control%seed, k, g)
            place = start; pitch = 0.2_dp
            call exchange%flight(k, place, v, pitch, g, lost)
            if (lost) error stop 'ionised at once'
            l = max(l, norm2(place(:2) - start(:2)), abs(pitch - 0.2_dp))
        end do
        print '(a, es10.2)', 'shift of the guiding centre by an exchange without flight: ', l
        if (l > 5.0e-3_dp) error stop 'guiding centre after an exchange'
        ! another fit to the data of Barnett (1990) within 5 %: Swaczyna et al., arXiv:2411.13174, (A1)
        do k = 1, 4
            l = 5*2.0_dp**k
            call beam_exchange(l, sigma)
            call same('charge exchange', sigma, 4.8569_dp*log(21.906_dp/l + 31.487_dp)/(1 &
                + 0.12018_dp*l + 4.1402e-6_dp*l**3.7524_dp + 8.8476e-12_dp*l**6.1091_dp), 0.0_dp, &
                0.05_dp)
        end do
    end subroutine exchange_law

    ! Orbits without width, at 50 times the field, against the slowing down on the surface of birth.
    ! Ions born near the edge are lost also here, hence the shells up to r = 0.8. The
    ! orbits take the Coulomb logarithm at the present energy and with the ions in the Debye length, the
    ! surface at birth without them, and diffusion in energy lengthens the life in the orbits. Both
    ! together change density and heats by up to 6 % in a uniform plasma.
    subroutine surface()
        integer, parameter :: shells = 10, n = 1600
        type(beam_t) :: beam
        type(beam_line_t), allocatable :: lines(:)
        type(beam_result_t) :: result
        type(boozer_mc_tally_t) :: tally
        type(fast_ion_profiles_t) :: o, d, r
        real(dp), allocatable :: x(:, :), v(:, :), weight(:), place(:, :), energies(:)
        beam%energy = 60; beam%mass = 2.014_dp; beam%power = 1; beam%share = [0.6_dp, 0.3_dp, 0.1_dp]
        beam%position = [3.5_dp, 0.0_dp, 0.1_dp]; beam%direction = [-0.9_dp, 0.5_dp, 0.0_dp]
        beam%radius = 0.1_dp; beam%rings = 2; beam%spokes = 6
        call uniform(50.0_dp, 5.0e19_dp, 500.0_dp, shells)
        call beam_lines(space, beam, 400, lines)
        call beam_heat(space, lines, beam, plasma, result)
        call beam_births(space, lines, beam, plasma, n, x, v, weight, status)
        if (status /= 0) error stop 'births'
        r = beam_profiles(space, beam, plasma, result)
        call fast_centres(space, deuteron, 1.0_dp, x, v, place)
        energies = deuteron*sum(v**2, 1)/2
        tally%shells = shells; tally%age = [0.0_dp, 1.0_dp]
        control%t_max = 1
        call boozer_mc_run(f, ions, particle, 1.0_dp, maxval(energies), control, ends, status, &
            place, energies, weight, tally)
        if (status /= BOOZER_MC_OK) error stop 'run'
        call fast_orbit_profiles(space, plasma, tally, o, d)
        print '(a, 3f9.4)', 'lost, prompt and later: ', o%lost(LOSS_PROMPT:LOSS_ORBIT)/o%power
        print '(10f8.4)', o%density/r%density
        ! number of births, within the lines cut at r = 0.8
        call both('joined ions', o%particles, r%particles, 0.02_dp)
        call both('fast ions', o%density, r%density, 0.07_dp)
        call both('energy', o%parallel/2 + o%perpendicular, r%parallel/2 + r%perpendicular, 0.07_dp)
        call both('to electrons', o%electrons, r%electrons, 0.05_dp)
        call both('to ions', o%ions, r%ions, 0.07_dp)
    end subroutine surface

    subroutine both(name, value, expected, tolerance)
        character(*), intent(in) :: name
        real(dp), intent(in) :: value(:), expected(:), tolerance
        integer, parameter :: inner = 8
        call same(name, sum(value(:inner)*space%volume(:inner)), &
            sum(expected(:inner)*space%volume(:inner)), 0.0_dp, tolerance)
    end subroutine both

    ! Births of a beam against the shells of beam_heat, and their guiding centres: the canonical
    ! momentum of the particle, m v.e_zeta/(Z e) - chi, is that of the centre, u G - chi, up to the
    ! second order of the gyration radius.
    subroutine births()
        integer, parameter :: shells = 20, n = 20000
        type(beam_t) :: beam
        type(beam_line_t), allocatable :: lines(:)
        type(beam_result_t) :: result
        real(dp), allocatable :: x(:, :), v(:, :), weight(:), place(:, :)
        real(dp) :: counted(shells), defect(2), factor, u(3), miss, chi(0:4000), flux(2), &
            flux_s(2), momentum(2), km, larger(2)
        type(flux_point_t) :: p
        integer :: i, k, inside
        beam%energy = 60; beam%mass = 2.014_dp; beam%power = 1; beam%share = [0.6_dp, 0.3_dp, 0.1_dp]
        beam%position = [3.5_dp, 0.0_dp, 0.1_dp]; beam%direction = [-0.9_dp, 0.35_dp, 0.0_dp]
        beam%radius = 0.1_dp; beam%rings = 2; beam%spokes = 6
        do i = 1, 2
            factor = merge(1, 2, i == 1)
            call uniform(factor, 3.0e19_dp, 1000.0_dp, shells)
            call beam_lines(space, beam, 200, lines)
            call beam_heat(space, lines, beam, plasma, result)
            call beam_births(space, lines, beam, plasma, n, x, v, weight, status)
            if (status /= 0) error stop 'births'
            if (i == 1) then
                call same('atoms', sum(weight), sum(result%shell(BEAM_BIRTH, :))*1.0e20_dp, &
                    0.0_dp, 1.0e-3_dp)
                call same('power', sum(weight*sum(v**2, 1))*deuteron/2, &
                    1.0e6_dp*(1 - result%shine), 0.0_dp, 1.0e-6_dp)
                counted = 0
                do k = 1, n
                    call space%find(x(:, k), u, p, miss)
                    associate (c => counted(min(int(u(1)*shells) + 1, shells)))
                        c = c + weight(k)/1.0e20_dp
                    end associate
                end do
                larger(1) = maxval(abs(counted - result%shell(BEAM_BIRTH, :))) &
                    /maxval(result%shell(BEAM_BIRTH, :))
                print '(10f8.4)', counted/result%shell(BEAM_BIRTH, :)
                print '(a, es10.2)', 'births in shells, largest difference over largest: ', larger(1)
                if (larger(1) > 0.01_dp) error stop 'births in shells'
            end if
            call fast_centres(space, deuteron, 1.0_dp, x, v, place)
            km = deuteron/qe
            chi(0) = 0
            do k = 1, 4000
                call cubic_spline_eval(f%flux, (k - 0.5_dp)/4000, flux, flux_s)
                chi(k) = chi(k - 1) + flux(1)*f%psi_s/4000
            end do
            defect(i) = 0; inside = 0; larger = 0
            do k = 1, n, 20
                if (place(1, k) >= 1) cycle
                inside = inside + 1
                call space%find(x(:, k), u, p, miss)
                momentum(1) = km*dot_product(v(:, k), p%xu(:, 3)) - level(chi, u(1)**2)
                call chart%evaluate(sqrt(place(1, k)), place(2, k), place(3, k), p)
                call cubic_spline_eval(f%flux, place(1, k), flux, flux_s)
                momentum(2) = km*norm2(v(:, k))*place(4, k)/norm2(flux_field(p)*space%unit) &
                    *flux(2) - level(chi, place(1, k))
                defect(i) = defect(i) + (momentum(1) - momentum(2))**2/chi(4000)**2
                larger = larger + [1.0_dp, (level(chi, u(1)**2) - level(chi, place(1, k)))**2 &
                    /chi(4000)**2]
            end do
            defect(i) = sqrt(defect(i)/inside)
            print '(a, i6, 2es10.2)', 'centres inside, defect of the momentum, shift of the flux: ', &
                inside, defect(i), sqrt(larger(2)/inside)
            if (inside < 500) error stop 'nothing tested'
        end do
        ! second order in the gyration radius over the flux: falls by 4, first order by 2
        if (defect(1) > 0.01_dp .or. defect(1)/defect(2) < 3.5_dp .or. &
            defect(1)/defect(2) > 4.5_dp) error stop 'guiding centres'
    end subroutine births

    pure real(dp) function level(chi, s)
        real(dp), intent(in) :: chi(0:), s
        real(dp) :: y
        integer :: k
        y = s*ubound(chi, 1)
        k = min(int(y), ubound(chi, 1) - 1)
        level = chi(k) + (y - k)*(chi(k + 1) - chi(k))
    end function level

    ! Table of the reactions in a cold plasma of D, T and helium-3: n sigma v with the cross sections
    ! [mb] of Table V of Bosch and Hale (1992) at the energies e in the centre of mass, for a fast
    ! deuteron, and for a fast triton and helium-3 on deuterium
    ! The tally interpolates between energies h = 0.034 apart in their logarithm: an error of h^2/8 times
    ! the square of d ln(sigma)/d ln(E), 3e-3 for D-He3 at 50 keV, where that is 4.4, and less elsewhere.
    subroutine reactions()
        real(dp), parameter :: e(3) = [50.0_dp, 100.0_dp, 200.0_dp]
        real(dp), parameter :: table(3, REACTION_CHANNELS) = reshape([ &
            4.219e3_dp, 3.427e3_dp, 1.138e3_dp, 1.649e1_dp, 3.701e1_dp, 6.239e1_dp, &
            1.557e1_dp, 3.304e1_dp, 5.234e1_dp, 8.688_dp, 1.021e2_dp, 6.378e2_dp], &
            [3, REACTION_CHANNELS])
        real(dp), parameter :: mass(3) = [2.014_dp, 3.016_dp, 3.016_dp], charge(3) = [1, 1, 2], &
            share(3) = [0.4_dp, 0.3_dp, 0.15_dp]
        integer, parameter :: partner(REACTION_CHANNELS) = [2, 1, 1, 3]
        type(boozer_mc_tally_t) :: tally
        integer :: k, i, fast, target
        plasma%rho = [0.0_dp, 1.0_dp]; plasma%density = [0.5_dp, 0.5_dp]
        plasma%temperature = [1.0_dp, 1.0_dp]
        tally%shells = 1
        do fast = 1, 3
            call fast_reactions(tally, mass(fast), charge(fast), 6.0e5_dp*qe, mass, charge, share, &
                plasma, [1, 1]*1.0e-3_dp)
            do k = 1, REACTION_CHANNELS
                target = partner(k)
                if (fast > 1) target = merge(1, 0, partner(k) == fast)
                if (target == 0) then
                    if (any(tally%rate(:, k, 1) > 0)) error stop 'closed channel'
                    cycle
                end if
                do i = 1, size(e)
                    call same('reactions of fast ions', at_energy(tally, k, e(i)*(mass(fast) &
                        + mass(target))/mass(target)*1.0e3_dp*qe), 0.5e20_dp*share(target) &
                        *table(i, k)*1.0e-31_dp*sqrt(2*e(i)*(1/mass(fast) + 1/mass(target)) &
                        *1.0e3_dp*qe/dalton), 0.0_dp, 4.0e-3_dp)
                end do
            end do
        end do
        call fast_reactions(tally, 4.0015_dp, 2.0_dp, 6.0e5_dp*qe, mass, charge, share, plasma, &
            [1, 1]*1.0e-3_dp)
        if (any(tally%rate > 0)) error stop 'alpha particles'
    end subroutine reactions

    ! rate of the table at the energy [J], linear in its logarithm
    real(dp) function at_energy(tally, channel, energy)
        type(boozer_mc_tally_t), intent(in) :: tally
        integer, intent(in) :: channel
        real(dp), intent(in) :: energy
        real(dp) :: x
        integer :: i
        x = (log(energy) - tally%lowest)/tally%spacing
        i = int(x) + 1; x = x - i + 1
        at_energy = (1 - x)*tally%rate(i, channel, 1) + x*tally%rate(i + 1, channel, 1)
    end function at_energy

    real(dp) function total(density)
        real(dp), intent(in) :: density(:)
        total = sum(density*space%volume)
    end function total

    ! standard error of the sum of correlated shells, at most their sum
    real(dp) function sums(error)
        real(dp), intent(in) :: error(:)
        sums = sum(error*space%volume)
    end function sums

    pure real(dp) function golden(k, x)
        integer, intent(in) :: k
        real(dp), intent(in) :: x
        golden = k*x - floor(k*x)
    end function golden

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function cross

    subroutine same(name, value, expected, error, tolerance)
        character(*), intent(in) :: name
        real(dp), intent(in) :: value, expected, error, tolerance
        print '(a, t30, 2es14.5, g12.5, es10.2)', name, value, expected, value/expected, &
            error/abs(expected)
        if (abs(value - expected) > 4*error + tolerance*abs(expected)) error stop 1
    end subroutine same
end program test_fast_orbits
