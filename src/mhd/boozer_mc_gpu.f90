!> The markers of milca_boozer_mc with their collisions and tally, and the orbits of
!> milca_boozer_mc_path with their derivatives, on one GPU (boozer_mc_gpu.cu, docs/markers.md).
!> Equations, field, steps and random numbers are those of the CPU. With single the field and the
!> rates are in single precision, place, time and collisions stay in double.
!> Status: BOOZER_MC_OK, BOOZER_MC_BAD_INPUT, GPU_ABSENT without MILCA_ENABLE_CUDA or a card, and
!> above 100 the code of CUDA + 100.
module milca_boozer_mc_gpu
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    !$ use omp_lib, only: omp_get_max_threads
    use, intrinsic :: iso_c_binding, only: c_ptr, c_null_ptr, c_int, c_double, c_int64_t, c_associated
    use fortnum_rng, only: rng_t, rng_seed, rng_uniform
    use fortnum_status, only: fortnum_status_t
    use milca_boozer_mc, only: boozer_mc_field_t, boozer_mc_control_t, boozer_mc_end_t, &
        boozer_mc_births, boozer_mc_drift, boozer_mc_axis, boozer_mc_longest, BOOZER_MC_OK, &
        BOOZER_MC_BAD_INPUT, BOOZER_MC_STEP, END_LOST, END_EXCHANGE, COLDEST, TALLY_N, boozer_mc_tally_t, &
        boozer_mc_tally_start, boozer_mc_tally_end, boozer_mc_tally_away, boozer_mc_swap, &
        boozer_mc_away, boozer_mc_state_t, boozer_mc_finish, boozer_mc_exchange_t, boozer_mc_outside_t, boozer_mc_kev_per_u
    use milca_boozer_mc_collide, only: collide_electron_mass, collide_slowest
    use milca_boozer_mc_midpoint, only: midpoint_field_t, midpoint_step
    use milca_boozer_mc_path, only: boozer_mc_tables_t, boozer_mc_tables, boozer_mc_tableau
    use milca_edge_impurity_background, only: epsilon0_si
    use milca_edge_impurity_mc, only: marker_rng
    use milca_plasma_mc, only: mc_plasma_t, mc_particle_t
    use milca_species, only: qe => elementary_charge_si
    implicit none
    private
    public :: boozer_mc_gpu_t, boozer_mc_gpu_init, boozer_mc_gpu_free, boozer_mc_gpu_run, boozer_mc_gpu_midpoint, &
        boozer_mc_gpu_jvp, boozer_mc_gpu_vjp
    integer, parameter, public :: GPU_ABSENT = -1
    real(dp), parameter :: pi = acos(-1.0_dp)
    !> attempted steps between two looks of the host at the markers
    integer, parameter :: attempts = 1000
    integer(c_int), parameter :: FRESH = 1, FIRST_STEP = 2, AFTER_REJECT = 4, BACK_IN = 8, CAUGHT = -1, AT_EDGE = -2

    type :: boozer_mc_gpu_t
        private
        type(c_ptr) :: handle = c_null_ptr
        !> markers followed at once
        integer, public :: lanes = 262144
        !> the CPU finishes this many per thread: a step of one takes the card about 100 microseconds,
        !> however few are left, and a thread 1.5
        integer, public :: tail = 64
    end type

    !> Marker of boozer_mc_gpu.cu: y and mu = magnetic moment/(Z e), next step h, angle around the axis,
    !> optical depth up to the next charge exchange, the group of collisions (due, left, allowed,
    !> pause of boozer_mc.f90), the last step, |B| at the end and the number of random words taken.
    !> kind is an END_ of boozer_mc, 0 on the way, CAUGHT or AT_EDGE for the host.
    type, bind(C) :: marker_t
        real(c_double) :: y(4), mu, speed, t = 0, h, swept = 0, depth = 0, due = 0, left = 0, &
            allowed = 0, pause = 0, span = 0, inner = 0, outer = 0, b, weight, previous = 1
        integer(c_int64_t) :: words
        integer(c_int) :: turns = 0, state = FRESH + FIRST_STEP, kind = 0, steps = 0, index, prompt = 0
    end type

    !> Orbit of boozer_mc_gpu.cu for the midpoint rule: from birth on with last steps of 2 half [s],
    !> scale the size of u, place, t and energy/(Z e) at the end, the rest for the card alone.
    type, bind(C) :: orbit_t
        real(c_double) :: birth(4), w, half, scale, place(4) = 0, t = 0, energy = 0, y(4), middle(4) = 0, &
            z(4) = 0, past(4, 3) = 0, swept = 0
        integer(c_int) :: last, kind = 0, prompt = 1, age = 0, tries = 0, halved = 0, turns = 0, task = 0
    end type

    interface
        integer(c_int) function boozer_gpu_symplectic(handle, n, lanes, attempts, km, edge, orbits) bind(c)
            import :: c_int, c_double, c_ptr, orbit_t
            type(c_ptr), value :: handle
            integer(c_int), value :: n, lanes, attempts
            real(c_double), value :: km, edge
            type(orbit_t), intent(inout) :: orbits(*)
        end function boozer_gpu_symplectic
        integer(c_int) function boozer_gpu_create(single, n, p, coef, radial, angular, first, &
                profile, low, width, a, e, handle) bind(c)
            import :: c_int, c_double, c_ptr
            integer(c_int), value :: single
            integer(c_int), intent(in) :: n(*), first(*)
            real(c_double), intent(in) :: p(*), coef(*), radial(*), angular(*), profile(*), low(*), &
                width(*), a(*), e(*)
            type(c_ptr), intent(out) :: handle
        end function boozer_gpu_create
        subroutine boozer_gpu_destroy(handle) bind(c)
            import :: c_ptr
            type(c_ptr), value :: handle
        end subroutine boozer_gpu_destroy
        integer(c_int) function boozer_gpu_run(handle, n, p, species, profile, atoms, age, rate, &
                key, markers, shell, lost, alive) bind(c)
            import :: c_int, c_double, c_int64_t, c_ptr, marker_t
            type(c_ptr), value :: handle
            integer(c_int), intent(in) :: n(*)
            integer(c_int64_t), intent(in) :: key(*)
            real(c_double), intent(in) :: p(*), species(*), profile(*), atoms(*), age(*), rate(*)
            type(marker_t), intent(inout) :: markers(*)
            real(c_double), intent(inout) :: shell(*), lost(*), alive(*)
        end function boozer_gpu_run
        integer(c_int) function boozer_gpu_jvp(handle, n, steps, km, w, h, y, dx, dy) bind(c)
            import :: c_int, c_double, c_ptr
            type(c_ptr), value :: handle
            integer(c_int), value :: n, steps
            real(c_double), value :: km
            real(c_double), intent(in) :: w(*), h(*), dx(*)
            real(c_double), intent(inout) :: y(*)
            real(c_double), intent(out) :: dy(*)
        end function boozer_gpu_jvp
        integer(c_int) function boozer_gpu_vjp(handle, n, steps, km, w, h, y, ly, g) bind(c)
            import :: c_int, c_double, c_ptr
            type(c_ptr), value :: handle
            integer(c_int), value :: n, steps
            real(c_double), value :: km
            real(c_double), intent(in) :: w(*), h(*), ly(*)
            real(c_double), intent(inout) :: y(*)
            real(c_double), intent(out) :: g(*)
        end function boozer_gpu_vjp
    end interface
contains

    subroutine boozer_mc_gpu_init(g, f, single, status)
        type(boozer_mc_gpu_t), intent(inout) :: g
        type(boozer_mc_field_t), intent(in) :: f
        logical, intent(in) :: single
        integer, intent(out) :: status
        type(boozer_mc_tables_t) :: t
        real(dp) :: a(7, 7), e(7)
        integer :: n(4)
        call boozer_mc_gpu_free(g)
        status = BOOZER_MC_BAD_INPUT
        if (.not. allocated(f%b%coef)) return
        if (f%b%degree /= 5) return
        call boozer_mc_tables(f, t)
        call boozer_mc_tableau(a, e)
        n = shape(f%b%coef)
        status = boozer_gpu_create(merge(1, 0, single), [t%cells, n(2:4), t%first_angle, &
            f%b%axis(2)%n, f%b%axis(3)%n], [t%per, boozer_mc_axis, f%psi_s], f%b%coef, &
            t%radial, t%angular, t%first, t%profile, t%low, t%width, a, e, g%handle)
        if (status > 0) status = status + 100
    end subroutine boozer_mc_gpu_init

    subroutine boozer_mc_gpu_free(g)
        type(boozer_mc_gpu_t), intent(inout) :: g
        if (c_associated(g%handle)) call boozer_gpu_destroy(g%handle)
        g%handle = c_null_ptr
    end subroutine boozer_mc_gpu_free

    !> boozer_mc_run on the card: the same births, random numbers, ends, sums and errors per step.
    !> ions are needed with collisions alone. Without collisions and tally, ends%prompt is set for
    !> births outside of the edge only. steps holds the attempted steps of each marker.
    !> The flights of atoms and the ways outside of the plasma are those of the CPU, on its threads. These
    !> also finish the last markers.
    subroutine boozer_mc_gpu_run(g, f, mass, charge, energy, control, ends, status, given, energies, &
            weights, steps, ions, tally, exchange, outside)
        type(boozer_mc_gpu_t), intent(in) :: g
        type(boozer_mc_field_t), intent(in) :: f
        real(dp), intent(in) :: mass, charge, energy !! [kg], charge number, at birth [J]
        type(boozer_mc_control_t), intent(in) :: control
        type(boozer_mc_end_t), allocatable, intent(out) :: ends(:)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: given(:, :), energies(:), weights(:)
        integer, allocatable, intent(out), optional :: steps(:)
        type(mc_plasma_t), intent(in), optional :: ions
        type(boozer_mc_tally_t), intent(inout), optional :: tally
        class(boozer_mc_exchange_t), intent(in), optional :: exchange
        class(boozer_mc_outside_t), intent(in), optional :: outside
        type(boozer_mc_tally_t) :: none
        type(marker_t), allocatable :: markers(:)
        type(rng_t) :: root
        type(fortnum_status_t) :: fs
        real(dp), allocatable :: birth(:, :), y(:, :), d(:, :), w(:), b(:), v(:), species(:, :), &
            profile(:, :), rate(:, :, :), atoms(:)
        integer, allocatable :: inside(:), words(:)
        logical, allocatable :: finished(:)
        real(dp) :: km, along, p(17)
        integer :: n, m, i(16)
        status = GPU_ABSENT
        if (.not. c_associated(g%handle)) return
        status = BOOZER_MC_BAD_INPUT
        if (.not. (mass > 0 .and. charge > 0 .and. energy > 0 .and. control%tolerance > 0 .and. &
            control%t_max > 0 .and. control%edge > 0 .and. control%edge <= 1 .and. &
            control%collision_steps > 0 .and. g%lanes > 0 .and. &
            control%integrator == 'adaptive')) return
        if (control%collisions) then
            if (.not. (present(ions) .and. f%plasma)) return
            if (.not. allocated(ions%mass)) return
        end if
        if (present(given)) then
            if (size(given, 1) /= 4) return
            birth = given
            allocate (words(size(given, 2)), source=0)
        else
            if (.not. f%plasma .or. control%markers < 1) return
            allocate (birth(4, control%markers), words(control%markers))
            call boozer_mc_births(f, control%seed, birth, words)
        end if
        if (size(birth, 2) < 1) return
        if (.not. (all(birth(1, :) >= 0) .and. all(abs(birth(4, :)) <= 1))) return
        allocate (ends(size(birth, 2)))
        ends%born = energy
        if (present(energies)) then
            if (size(energies) /= size(ends)) return
            ends%born = energies
        end if
        if (present(weights)) then
            if (size(weights) /= size(ends)) return
            ends%weight = weights
        end if
        if (.not. all(ends%born > 0 .and. ends%weight >= 0)) return
        ! as on the CPU, which follows a birth of its own that lies outside of an edge below 1
        if (present(given)) then
            where (birth(1, :) >= control%edge) ends%kind = END_LOST
        end if
        ends%energy = ends%born; ends%prompt = .true.
        ends%s = birth(1, :); ends%pitch = birth(4, :)
        ends%s_end = birth(1, :); ends%theta = birth(2, :); ends%zeta = birth(3, :)
        if (present(tally)) then
            call boozer_mc_tally_start(tally, ends, charge, control, status)
            if (status /= BOOZER_MC_OK) return
        end if
        if (present(steps)) allocate (steps(size(ends)), source=0)
        inside = pack([(m, m=1, size(ends))], ends%kind == 0)
        birth = birth(:, inside)
        words = words(inside)
        n = size(inside)
        status = BOOZER_MC_OK
        if (n == 0) return
        km = mass/(charge*qe)
        allocate (markers(n), y(4, n), d(4, n), w(n), b(n))
        y(1, :) = sqrt(birth(1, :))*cos(birth(2, :))
        y(2, :) = sqrt(birth(1, :))*sin(birth(2, :))
        y(3, :) = birth(3, :)
        y(4, :) = 0; w = 0
        call boozer_mc_drift(f, km, w, y, d, b)
        v = sqrt(2*ends(inside)%born/mass)
        ends(inside)%b = b
        !$omp parallel do
        do m = 1, n
            markers(m)%y = [y(:3, m), km*v(m)*birth(4, m)/b(m)]
            markers(m)%mu = km*v(m)**2*(1 - birth(4, m)**2)/(2*b(m))
            markers(m)%speed = v(m); markers(m)%h = boozer_mc_longest/(f%variation*v(m))/4
            markers(m)%index = inside(m) - 1; markers(m)%weight = ends(inside(m))%weight; markers(m)%words = words(m)
            call first_draws(markers(m))
        end do
        !$omp end parallel do
        i = 0; p = 0
        i(:3) = [n, g%lanes, attempts]
        p(:8) = [km, control%t_max, control%tolerance, sqrt(control%edge), f%weakest(1), &
            boozer_mc_longest/f%variation, mass, charge*qe]
        allocate (species(3, 0), profile(0, 3))
        if (control%collisions) then
            species = reshape([collide_electron_mass, qe, 1.0_dp, &
                (ions%mass(m), ions%charge(m)*qe, ions%share(m), m=1, size(ions%mass))], &
                [3, size(ions%mass) + 1])
            profile = f%profile
            i(4:7) = [1, size(profile, 1) - 1, size(species, 2), control%collision_steps]
            p(9:14) = [control%thermal_factor, control%collision_share, ions%coulomb_log, &
                qe**2*(1 + sum(ions%share*ions%charge**2))/epsilon0_si, COLDEST, collide_slowest]
        end if
        atoms = [real(dp) ::]
        if (present(exchange)) then
            atoms = exchange%atoms
            i(14) = size(atoms); p(17) = boozer_mc_kev_per_u
        end if
        i(15) = merge(1, 0, present(outside))
        call rng_seed(root, control%seed, fs)
        allocate (rate(1, 1, 1))
        if (present(tally)) then
            i(8:12) = [1, TALLY_N, tally%shells, size(tally%age) - 1, tally%batches]
            p(15:16) = [tally%lowest, tally%spacing]
            if (allocated(tally%rate)) then
                i(13) = size(tally%rate, 1)
                rate = tally%rate
            end if
            call on_card(tally)
        else
            allocate (none%age(1), none%shell(1, 1, 1, 1), none%lost(1, 1, 1, 1), none%alive(1, 1, 1))
            call on_card(none)
        end if
        if (status > 0) status = status + 100
        if (status /= 0) return
        do m = 1, n
            if (finished(m)) cycle
            associate (e => ends(inside(m)), o => markers(m))
                along = o%y(4)*o%b/km
                e%kind = o%kind; e%t = o%t; e%prompt = o%prompt /= 0
                e%energy = mass*(along**2 + 2*o%mu*o%b/km)/2
                if (i(4) + i(14) > 0) e%energy = mass*o%speed**2/2
                e%s_end = o%y(1)**2 + o%y(2)**2
                e%theta = atan2(o%y(2), o%y(1)); e%zeta = o%y(3)
            end associate
        end do
        if (present(steps)) steps(inside) = markers%steps
    contains
        ! To the end of all markers, with what the host does in between
        subroutine on_card(sums)
            type(boozer_mc_tally_t), intent(inout) :: sums
            integer, allocatable :: alive(:), back(:)
            integer :: tail, threads
            threads = 1
            !$ threads = omp_get_max_threads()
            tail = g%tail*threads
            alive = [(m, m=1, n)]
            allocate (finished(n), source=.false.)
            do while (size(alive) > tail)
                ! with work for the host the last half of the lanes does not wait for the slowest
                call launch(alive, attempts, max(tail, merge(min(size(alive), g%lanes)/2, 0, &
                    present(exchange) .or. present(outside))), sums)
                if (status /= 0) return
                alive = pack(alive, markers(alive)%kind == 0)
            end do
            ! the collisions of the last step are still to come for an ion back in the plasma
            back = pack(alive, iand(markers(alive)%state, BACK_IN) /= 0)
            if (size(back) > 0) then
                call launch(back, 1, size(back), sums)
                if (status /= 0) return
                alive = pack(alive, markers(alive)%kind == 0)
            end if
            if (size(alive) > 0) call on_cpu(alive, sums)
        end subroutine on_card

        ! Steps of the markers in which until no more than stop go on without the host
        subroutine launch(which, most, stop, sums)
            integer, intent(in) :: which(:), most, stop
            type(boozer_mc_tally_t), intent(inout) :: sums
            type(marker_t), allocatable :: some(:)
            some = markers(which)
            i(1) = size(some); i(3) = most; i(16) = stop
            status = boozer_gpu_run(g%handle, i, p, species, profile, atoms, sums%age, rate, &
                root%key, some, sums%shell, sums%lost, sums%alive)
            if (status /= 0) return
            !$omp parallel do schedule(dynamic, 16)
            do m = 1, size(some)
                if (some(m)%kind < 0) call on_host(some(m), sums)
            end do
            !$omp end parallel do
            markers(which) = some
        end subroutine launch

        ! The rest of the way of the markers in which on the threads of the CPU
        subroutine on_cpu(which, sums)
            integer, intent(in) :: which(:)
            type(boozer_mc_tally_t), intent(inout) :: sums
            type(boozer_mc_state_t) :: states(size(which))
            type(mc_particle_t) :: particle
            type(mc_plasma_t) :: nothing
            particle%mass = mass
            do m = 1, size(which)
                associate (o => markers(which(m)), e => states(m))
                    e%marker = o%index + 1; e%turns = o%turns; e%steps = o%steps
                    e%y = o%y; e%w = o%mu; e%speed = o%speed; e%t = o%t; e%h = o%h
                    e%error = o%previous; e%swept = o%swept; e%depth = o%depth
                    e%due = o%due; e%left = o%left; e%allowed = o%allowed; e%pause = o%pause
                    e%rejected = iand(o%state, AFTER_REJECT) /= 0
                    ! plain orbits on the card do not look for prompt losses
                    if (i(4) + i(8) + i(14) + i(15) == 0) e%turns = 2
                    call resume(o, e%random)
                end associate
            end do
            if (present(tally)) then
                if (present(ions)) call boozer_mc_finish(f, ions, particle, charge, control, states, &
                    ends, sums, exchange, outside)
                if (.not. present(ions)) call boozer_mc_finish(f, nothing, particle, charge, control, &
                    states, ends, sums, exchange, outside)
            else
                if (present(ions)) call boozer_mc_finish(f, ions, particle, charge, control, states, &
                    ends, exchange=exchange, outside=outside)
                if (.not. present(ions)) call boozer_mc_finish(f, nothing, particle, charge, control, &
                    states, ends, exchange=exchange, outside=outside)
            end if
            markers(which)%steps = states%steps
            finished(which) = .true.
        end subroutine on_cpu

        ! Random numbers that boozer_mc takes at a birth
        subroutine first_draws(o)
            type(marker_t), intent(inout) :: o
            type(rng_t) :: random
            real(dp) :: u
            call resume(o, random)
            if (control%collisions) then
                call rng_uniform(random, u)
                o%due = 1 - u; o%left = 1
            end if
            if (present(exchange)) then
                call rng_uniform(random, u)
                o%depth = -log(1 - u)
            end if
            o%words = taken(random)
        end subroutine first_draws

        ! Flight of an atom, or way outside of the plasma
        subroutine on_host(o, sums)
            type(marker_t), intent(inout) :: o
            type(boozer_mc_tally_t), intent(inout) :: sums
            type(rng_t) :: random
            real(dp) :: from, x(2)
            logical :: lost
            integer :: kind
            call resume(o, random)
            from = o%t; kind = END_LOST
            x = o%weight*[1.0_dp, mass*o%speed**2/2]
            if (o%kind == CAUGHT) then
                kind = END_EXCHANGE
                call boozer_mc_swap(f, exchange, o%index + 1, km, p(4), o%speed, random, o%y, o%mu, &
                    o%depth, lost)
            else
                call boozer_mc_away(f, outside, o%index + 1, km, o%speed, random, o%y, o%mu, o%t, &
                    o%swept, o%turns, lost)
                if (present(tally)) then
                    !$omp critical (boozer_mc_gpu_sums)
                    call boozer_mc_tally_away(sums, o%index + 1, from, o%t, x)
                    !$omp end critical (boozer_mc_gpu_sums)
                end if
                o%state = ior(o%state, BACK_IN)
            end if
            o%words = taken(random)
            o%kind = merge(kind, 0, lost)
            if (.not. lost) return
            if (kind == END_LOST .and. abs(o%swept) < 2*pi .and. o%turns < 2) o%prompt = 1
            if (present(tally)) then
                !$omp critical (boozer_mc_gpu_sums)
                call boozer_mc_tally_end(sums, o%index + 1, kind, hypot(o%y(1), o%y(2)), o%t, x, &
                    o%prompt /= 0)
                !$omp end critical (boozer_mc_gpu_sums)
            end if
        end subroutine on_host

        ! The generator of a marker after the words that it has taken, two for each count
        subroutine resume(o, random)
            type(marker_t), intent(in) :: o
            type(rng_t), intent(out) :: random
            real(dp) :: u
            call marker_rng(control%seed, o%index + 1, random)
            random%counter(1) = o%words/2
            if (mod(o%words, 2_int64) == 1) call rng_uniform(random, u)
        end subroutine resume

        integer(int64) function taken(random)
            type(rng_t), intent(in) :: random
            taken = 2*random%counter(1) - merge(1, 0, random%have_buffer)
        end function taken
    end subroutine boozer_mc_gpu_run

    !> midpoint_run on the card, with the same steps. The CPU chooses their length.
    subroutine boozer_mc_gpu_midpoint(g, f, mass, charge, control, given, ends, status, length)
        type(boozer_mc_gpu_t), intent(in) :: g
        type(boozer_mc_field_t), intent(in) :: f
        real(dp), intent(in) :: mass, charge, given(:, :) !! [kg], charge number
        type(boozer_mc_control_t), intent(in) :: control
        type(boozer_mc_end_t), intent(inout) :: ends(:)
        integer, intent(out) :: status
        real(dp), intent(out) :: length
        type(midpoint_field_t) :: m
        type(orbit_t), allocatable :: orbits(:)
        real(dp), allocatable :: y(:, :), d(:, :), w(:), b(:)
        integer, allocatable :: inside(:)
        real(dp) :: km, speed, time
        integer :: k, n
        length = 0
        status = GPU_ABSENT
        if (.not. c_associated(g%handle)) return
        status = BOOZER_MC_BAD_INPUT
        if (g%lanes < 1) return
        call midpoint_step(f, mass, charge, control, given, ends, status, length, m)
        if (status /= BOOZER_MC_OK) return
        km = mass/(charge*qe)
        ends%s = given(1, :); ends%pitch = given(4, :); ends%prompt = .true.
        where (given(1, :) >= control%edge)
            ends%kind = END_LOST; ends%energy = ends%born
            ends%s_end = given(1, :); ends%theta = given(2, :); ends%zeta = given(3, :)
        end where
        inside = pack([(k, k=1, size(ends))], given(1, :) < control%edge)
        n = size(inside)
        if (n < 1) return
        allocate (orbits(n), y(4, n), d(4, n), b(n))
        allocate (w(n), source=0.0_dp)
        y(1, :) = sqrt(given(1, inside))*cos(given(2, inside))
        y(2, :) = sqrt(given(1, inside))*sin(given(2, inside))
        y(3, :) = given(3, inside); y(4, :) = 0
        call boozer_mc_drift(f, km, w, y, d, b)
        do k = 1, n
            speed = sqrt(2*ends(inside(k))%born/mass)
            associate (o => orbits(k), pitch => given(4, inside(k)))
                o%birth = [y(:3, k), km*speed*pitch/b(k)]
                o%y = o%birth
                o%w = km*speed**2*(1 - pitch**2)/(2*b(k))
                o%scale = km*speed/b(k)
                time = length/speed
                o%last = max(ceiling(min(control%t_max/time, real(huge(1)/1024, dp))), 1)
                o%half = min(time, control%t_max/o%last)/2
            end associate
        end do
        ends(inside)%b = b
        status = boozer_gpu_symplectic(g%handle, n, g%lanes, attempts, km, control%edge, orbits)
        if (status > 0) status = status + 100
        if (status /= BOOZER_MC_OK) return
        do k = 1, n
            associate (e => ends(inside(k)), o => orbits(k))
                e%kind = o%kind; e%t = o%t; e%energy = o%energy*mass/km; e%prompt = o%prompt == 1
                e%s_end = sum(o%place(:2)**2); e%theta = atan2(o%place(2), o%place(1)); e%zeta = o%place(3)
            end associate
        end do
        if (any(orbits%kind < 0)) status = BOOZER_MC_STEP
    end subroutine boozer_mc_gpu_midpoint

    !> boozer_mc_path_jvp on the card
    subroutine boozer_mc_gpu_jvp(g, km, w, h, steps, y, dx, dy, status)
        type(boozer_mc_gpu_t), intent(in) :: g
        real(dp), intent(in) :: km, w(:), h(:), dx(:, :)
        integer, intent(in) :: steps
        real(dp), intent(inout) :: y(:, :)
        real(dp), intent(out) :: dy(:, :)
        integer, intent(out) :: status
        status = GPU_ABSENT
        if (.not. c_associated(g%handle)) return
        status = boozer_gpu_jvp(g%handle, size(w), steps, km, w, h, y, dx, dy)
        if (status > 0) status = status + 100
    end subroutine boozer_mc_gpu_jvp

    !> boozer_mc_path_vjp on the card, which keeps 32 bytes per orbit and step
    subroutine boozer_mc_gpu_vjp(g, km, w, h, steps, y, ly, x, status)
        type(boozer_mc_gpu_t), intent(in) :: g
        real(dp), intent(in) :: km, w(:), h(:), ly(:, :)
        integer, intent(in) :: steps
        real(dp), intent(inout) :: y(:, :)
        real(dp), intent(out) :: x(:, :)
        integer, intent(out) :: status
        status = GPU_ABSENT
        if (.not. c_associated(g%handle)) return
        status = boozer_gpu_vjp(g%handle, size(w), steps, km, w, h, y, ly, x)
        if (status > 0) status = status + 100
    end subroutine boozer_mc_gpu_vjp
end module milca_boozer_mc_gpu
