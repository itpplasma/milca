!> Space around the plasma from which every ion comes back after a given time.
module delayed_return
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_rng, only: rng_t
    use milca_boozer_mc, only: boozer_mc_outside_t
    implicit none
    type, extends(boozer_mc_outside_t) :: delay_t
        real(dp) :: delay = 0 !! [s]
    contains
        procedure :: flight
    end type
contains
    subroutine flight(self, marker, place, along, w, speed, t, g, lost)
        class(delay_t), intent(in) :: self
        integer, intent(in) :: marker
        real(dp), intent(inout) :: place(3), along, t
        real(dp), intent(in) :: w, speed
        type(rng_t), intent(inout) :: g
        logical, intent(out) :: lost
        place(:2) = 0.999_dp*place(:2); along = -along; t = t + self%delay
        lost = .false.
    end subroutine flight
end module delayed_return

!> Ions that leave the plasma of a Solov'ev tokamak and go on in space (docs/fast-ions.md): the same
!> ions followed in space from their birth have to end at the same time and place.
program test_fast_outside
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use omp_lib, only: omp_get_thread_num
    use delayed_return, only: delay_t
    use fortnum_rng, only: rng_t, rng_uniform
    use milca_beam_stopping, only: beam_stopping_build, beam_cross_section
    use milca_boozer_mc
    use milca_edge_field, only: FIELD_OK
    use milca_edge_orbit, only: orbit_t, orbit_space_t, orbit_move, MOVE_CENTRE
    use milca_edge_impurity_mc, only: marker_rng
    use milca_edge_solovev, only: edge_solovev_t, solovev_fit, solovev_jet, solovev_q, SOLOVEV_SN
    use milca_edge_targets, only: edge_mesh_t, mesh_add_revolution, mesh_finalize
    use milca_fast_orbits, only: fast_exchange_t
    use milca_fast_outside, only: fast_outside_t, fast_hit_t
    use milca_flux_chart, only: flux_point_t, flux_field
    use milca_flux_sfl, only: sfl_flux_t, sfl_flux_init, SFL_BOOZER
    use milca_ideal_flux_tokamak, only: tokamak_chart_t, tokamak_chart_init
    use milca_neutral_beam, only: beam_space_t, beam_space_build
    use milca_plasma_mc, only: mc_plasma_t, mc_particle_t
    use milca_vacuum_surfaces, only: psi_grid_t, psi_grid_init
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), qe = 1.602176634e-19_dp, &
        deuteron = 2.014_dp*1.66053906892e-27_dp, energy = 8.0e4_dp*qe
    integer, parameter :: n = 400
    type(edge_solovev_t), target :: solovev
    type(edge_mesh_t), target :: wall
    type(beam_space_t), target :: space
    type(sfl_flux_t), target :: chart
    type(boozer_mc_field_t) :: f
    type(boozer_mc_control_t) :: control
    type(boozer_mc_end_t), allocatable :: ends(:)
    type(boozer_mc_tally_t) :: tally
    type(mc_plasma_t) :: ions
    type(mc_particle_t) :: particle
    type(fast_outside_t), target :: outside
    type(fast_hit_t), target :: hit(n)
    type(orbit_t) :: o
    type(flux_point_t) :: p
    real(dp) :: given(4, n), b(3), c(3), used, t, moment(2), far(n), late(n), change(n), share(2), speed
    integer :: k, status, tri, lost, back
    logical :: wrong(n), hits(n)
    call build()
    do k = 1, n
        given(:, k) = [0.45_dp + 0.5_dp*golden(k, 0.754877666_dp), 2*pi*golden(k, 0.569840291_dp), &
            2*pi*golden(k, 0.438447187_dp), 2*golden(k, 0.618033989_dp) - 1]
    end do
    particle%mass = deuteron
    control%collisions = .false.; control%t_max = 5.0e-5_dp; control%tolerance = 1.0e-8_dp
    outside%orbit%field => solovev; outside%orbit%mesh => wall
    outside%space => space; outside%mass = deuteron; outside%hit => hit
    call outside%build(1, status)
    if (status /= 0) error stop 'edge'
    tally%age = [0.0_dp, 1.0e-5_dp, 2.0e-5_dp, control%t_max]
    call boozer_mc_run(f, ions, particle, 1.0_dp, energy, control, ends, status, given, &
        tally=tally, outside=outside)
    if (status /= BOOZER_MC_OK) error stop 'run'
    speed = sqrt(2*energy/deuteron)
    far = 0; change = 0; late = 0
    !$omp parallel do private(p, b, o, moment, t, tri, used, status) schedule(dynamic)
    do k = 1, n
        ! the whole way in space, with the field at the birth
        call chart%evaluate(sqrt(given(1, k)), given(2, k), given(3, k), p)
        b = space%unit*flux_field(p)
        o%motion = MOVE_CENTRE; o%mass = deuteron; o%charge = 1; o%x = p%x
        o%u = given(4, k)*speed; o%w = deuteron*(speed**2 - o%u**2)/(2*norm2(b)*qe)
        moment(1) = momentum(o)
        t = 0; tri = 0
        do while (t < control%t_max .and. tri == 0)
            call orbit_move(outside%orbit, o, 0.01_dp/speed, 0.5_dp, used, tri, status)
            if (status /= FIELD_OK) error stop 'field'
            t = t + used
        end do
        wrong(k) = (ends(k)%kind == END_LOST) .neqv. (tri > 0)
        hits(k) = tri > 0 .and. .not. wrong(k)
        if (.not. hits(k)) cycle
        if (hit(k)%triangle == 0) error stop 'lost without a wall'
        far(k) = norm2(hit(k)%x - o%x); late(k) = abs(ends(k)%t - t)*speed
        o%x = hit(k)%x; o%u = speed*dot_product(hit(k)%direction, direction(hit(k)%x))
        moment(2) = momentum(o)
        change(k) = abs(moment(2) - moment(1))/abs(solovev%psi0*solovev%psi_axis)
    end do
    !$omp end parallel do
    lost = count(hits); back = count(hit%visits > 1)
    print '(a, 3i5)', 'other end, lost, came back: ', count(wrong), lost, back
    print '(a, 3es10.2)', 'largest distance of the places and of the ways [m], momentum: ', &
        maxval(far), maxval(late), maxval(change)
    ! collisionless: the steps in flux coordinates keep the energy to 1e-6, and so does the way back
    print '(a, es10.2)', 'energy of the ions: ', maxval(abs(ends%energy/energy - 1))
    if (maxval(abs(ends%energy/energy - 1)) > 1.0e-5_dp) error stop 'energy'
    ! 140 m of way. Place and momentum follow the error of the field of the chart: a chart with half the
    ! resolution has 3e-5 instead of 3e-7 and gives up to 7 cm and 2e-3
    if (any(wrong)) error stop 'another end'
    if (maxval(far) > 2.0e-3_dp) error stop 'place on the wall'
    if (maxval(change) > 1.0e-4_dp) error stop 'momentum'
    ! the ions at every age and the losses are those that were born
    do k = 1, 3
        share = [sum(tally%lost(1, :, :k, :)), sum(tally%alive(1, k + 1, :))]
        print '(a, 2f8.2)', 'lost before and alive at the age: ', share
        if (abs(sum(share) - n) > 1.0e-9_dp*n) error stop 'number of ions'
    end do
    if (lost < n/20 .or. back < 5) error stop 'nothing tested'
    call rings_on_the_wall()
    call no_collisions_outside()
    call centres_outside()
    call atoms_on_the_wall()
    call atoms_twice()
contains
    !> A wall 3 cm from the plasma, nearer than the radius of gyration of 2 to 4 cm: an ion hits it while its
    !> centre is still in the plasma. The ends are those of the same ions followed in space with their
    !> rings, except where the angle of gyration decides in front of the wall.
    subroutine rings_on_the_wall()
        type(edge_mesh_t), target :: close
        type(fast_outside_t), target :: near
        type(boozer_mc_end_t), allocatable :: seen(:)
        type(flux_point_t) :: p, q
        type(orbit_t) :: o
        type(rng_t) :: g
        real(dp) :: polygon(2, 65), normal(3), b(3), t, used, phase, u(3), miss
        integer :: i, tri, status, other, inside, all_lost, later
        do i = 0, 64
            call chart%evaluate(1.0_dp, 2*pi*i/64, 0.0_dp, p)
            normal = [p%xu(3, 2), 0.0_dp, -p%xu(1, 2)]/hypot(p%xu(1, 2), p%xu(3, 2))
            normal = sign(0.03_dp, dot_product(normal, p%xu(:, 1)))*normal
            polygon(:, i + 1) = [hypot(p%x(1), p%x(2)) + normal(1), p%x(3) + normal(3)]
        end do
        call mesh_add_revolution(close, 1, polygon, 0.0_dp, 2*pi, 360)
        call mesh_finalize(close, 48)
        near%orbit%field => solovev; near%orbit%mesh => close; near%orbit%gyro = .true.
        near%space => space; near%mass = deuteron; near%hit => hit
        hit = fast_hit_t()
        call near%build(1, status)
        if (status /= 0) error stop 'edge'
        call near%rings(energy)
        print '(a, f7.3, es10.2)', 'rings reach the wall from the radius, error of the distance [m]: ', near%reach, near%error
        call boozer_mc_run(f, ions, particle, 1.0_dp, energy, control, seen, status, given, outside=near)
        if (status /= BOOZER_MC_OK) error stop 'run with a close wall'
        other = 0; inside = 0; all_lost = 0; later = 0
        !$omp parallel do private(p, q, b, o, g, t, tri, used, phase, u, miss, status) schedule(dynamic) &
        !$omp reduction(+:other, inside, all_lost, later)
        do i = 1, n
            call marker_rng(3_int64, i, g)
            call chart%evaluate(sqrt(given(1, i)), given(2, i), given(3, i), p)
            b = space%unit*flux_field(p)
            o%motion = MOVE_CENTRE; o%mass = deuteron; o%charge = 1; o%x = p%x
            o%u = given(4, i)*speed; o%w = deuteron*(speed**2 - o%u**2)/(2*norm2(b)*qe)
            t = 0; tri = 0
            do while (t < control%t_max .and. tri == 0)
                call rng_uniform(g, phase)
                call orbit_move(near%orbit, o, 0.01_dp/speed, phase, used, tri, status)
                if (status /= FIELD_OK) error stop 'field'
                t = t + used
            end do
            if ((seen(i)%kind == END_LOST) .neqv. (tri > 0)) other = other + 1
            if (tri == 0) cycle
            all_lost = all_lost + 1
            ! the unknown angle of gyration is worth less than 1 m of the way
            if (seen(i)%kind == END_LOST .and. abs(seen(i)%t - t)*speed > 1) later = later + 1
            ! the centre of the particle at the hit
            call solovev%eval(o%x, b, status)
            o%x = o%x + deuteron/qe*[o%v(2)*b(3) - o%v(3)*b(2), o%v(3)*b(1) - o%v(1)*b(3), &
                o%v(1)*b(2) - o%v(2)*b(1)]/dot_product(b, b)
            call space%find(o%x, u, q, miss)
            if (miss < 1.0e-9_dp*space%label%size .and. u(1) < 1) inside = inside + 1
        end do
        !$omp end parallel do
        print '(a, 4i5)', 'close wall: lost in space, with the centre in the plasma, other end and later in flux coordinates: ', &
            all_lost, inside, other, later
        if (inside < 20) error stop 'no ring tested'
        ! without the rings 4 ions have another end and 11 hit the wall later
        if (other + later > 4) error stop 'rings on the wall'
    end subroutine rings_on_the_wall

    !> Ions born in the plasma with their centre outside. The canonical momentum of the particle at
    !> birth, exact in the field of Solovev, is that of its guiding centre up to the second order of
    !> the gyration radius over the minor radius, 0.05. A centre on the wrong side is off by 0.1.
    subroutine centres_outside()
        real(dp) :: x(3), v(3), born, place(4), field(3), u(3), miss, worst, jet(6)
        type(rng_t) :: g
        logical :: lost
        integer :: on_wall, inside, between, i, m, status
        type(orbit_t) :: o
        type(flux_point_t) :: p
        on_wall = 0; inside = 0; between = 0; worst = 0
        !$omp parallel do schedule(dynamic) private(x, v, born, place, field, u, miss, jet, g, lost, m, status, o, p) &
        !$omp reduction(+:on_wall, inside, between) reduction(max:worst)
        do i = 1, 1500
            m = 1 + omp_get_thread_num()
            call chart%evaluate(0.97_dp + 0.03_dp*golden(i, 0.754877666_dp), 2*pi*golden(i, &
                0.569840291_dp), 2*pi*golden(i, 0.438447187_dp), p)
            x = p%x
            call marker_rng(5_int64, i, g)
            call rng_uniform(g, v(1)); call rng_uniform(g, v(2))
            v(3) = 2*v(1) - 1
            v(:2) = sqrt(1 - v(3)**2)*[cos(2*pi*v(2)), sin(2*pi*v(2))]
            v = speed*v
            call solovev%eval(x, field, status)
            o%x = x + deuteron/qe*[v(2)*field(3) - v(3)*field(2), v(3)*field(1) - v(1)*field(3), &
                v(1)*field(2) - v(2)*field(1)]/dot_product(field, field)
            call space%find(o%x, u, p, miss)
            if (miss < 1.0e-3_dp) cycle
            call solovev_jet(solovev, [hypot(x(1), x(2)), x(3)]/solovev%r0, jet)
            born = deuteron/qe*(x(1)*v(2) - x(2)*v(1)) + solovev%psi0*jet(1)
            hit(m) = fast_hit_t()
            call outside%start(m, x, v, g, place, lost)
            o%mass = deuteron
            if (lost) then
                if (hit(m)%triangle == 0) then
                    between = between + 1
                    cycle
                end if
                on_wall = on_wall + 1
                o%x = hit(m)%x
                o%u = speed*dot_product(hit(m)%direction, direction(hit(m)%x))
                miss = momentum(o)
            else
                inside = inside + 1
                if (.not. place(1) < 1) error stop 'still outside'
                call chart%evaluate(sqrt(place(1)), place(2), place(3), p)
                o%x = p%x; o%u = speed*place(4)
                miss = momentum(o)
            end if
            worst = max(worst, abs(miss - born)/abs(solovev%psi0*solovev%psi_axis))
        end do
        !$omp end parallel do
        print '(a, 3i5, es10.2)', 'centres born outside: on the wall, in the plasma, between, momentum: ', &
            on_wall, inside, between, worst
        if (min(on_wall, inside) < 50 .or. between > on_wall + inside) error stop 'no centre outside tested'
        if (worst > 2.0e-2_dp) error stop 'momentum of a centre born outside'
    end subroutine centres_outside

    !> Atoms of fast ions in a plasma that is too thin to ionise them: they fly along the tangent
    !> of a circle with the radius of gyration around the centre, at the pitch of the ion.
    subroutine atoms_on_the_wall()
        type(fast_exchange_t) :: exchange
        real(dp) :: place(3), pitch, field(3), from(3), way(3), radius, worst(3)
        type(rng_t) :: g
        logical :: lost
        integer :: i
        exchange%space => space; exchange%mass = deuteron; exchange%outside => outside
        exchange%plasma%rho = [0.0_dp, 1.0_dp]
        exchange%plasma%density = [1, 1]*1.0e-12_dp; exchange%plasma%temperature = [1.0_dp, 1.0_dp]
        call beam_stopping_build(2.0_dp, 6, exchange%plasma%stopping, status)
        worst = 0
        do i = 1, 200
            place = [0.6_dp*cos(1.0_dp*i), 0.6_dp*sin(1.0_dp*i), 0.3_dp*i]
            pitch = 1.9_dp*golden(i, 0.618033989_dp) - 0.95_dp
            call chart%evaluate(0.6_dp, 1.0_dp*i, 0.3_dp*i, p)
            from = p%x
            call solovev%eval(from, field, status)
            hit(1) = fast_hit_t()
            call marker_rng(9_int64, i, g)
            call exchange%flight(1, place, speed, pitch, g, lost)
            if (.not. lost .or. hit(1)%triangle == 0) error stop 'atom without an end'
            associate (e => hit(1)%direction, v => wall%v(:, :, hit(1)%triangle))
                way = hit(1)%x - from
                way = way - dot_product(way, e)*e
                radius = deuteron*speed*sqrt(1 - pitch**2)/(qe*norm2(field))
                worst = max(worst, abs([norm2(way)/radius - 1, dot_product(e, field)/norm2(field) &
                    - pitch, dot_product(wall%normal(:, hit(1)%triangle), hit(1)%x - v(:, 1))]))
                if (dot_product(hit(1)%x - from, e) < 0) error stop 'backwards'
            end associate
        end do
        print '(a, 3es10.2)', 'atoms on the wall: distance from the centre, pitch, place: ', worst
        if (any(worst > [1.0e-4_dp, 1.0e-5_dp, 1.0e-9_dp])) error stop 'atoms on the wall'
    end subroutine atoms_on_the_wall

    !> Atoms in a uniform plasma: one is ionised again if its random depth is less than the density
    !> times the cross section times the way in the plasma, which counts every passage in front of
    !> the wall. The way is measured with the flux of Solovev on the line of the same atom in a thin plasma.
    subroutine atoms_twice()
        integer, parameter :: atoms = 1000, points = 1000
        type(fast_exchange_t) :: exchange(2)
        type(flux_point_t) :: p
        real(dp) :: place(3), pitch, from(3), x(3), jet(6), edge, rate, sigma, d(4), u, depth, ways(2), length
        type(rng_t) :: g
        logical :: lost, inside, before, again
        integer :: i, j, k, m, passage, second, other
        do j = 1, 2
            exchange(j)%space => space; exchange(j)%mass = deuteron; exchange(j)%outside => outside
            exchange(j)%plasma%rho = [0.0_dp, 1.0_dp]; exchange(j)%plasma%temperature = [2.0_dp, 2.0_dp]
            exchange(j)%plasma%density = [1, 1]*merge(1.0e-12_dp, 0.3_dp, j == 1)
            call beam_stopping_build(2.0_dp, 6, exchange(j)%plasma%stopping, status)
        end do
        call beam_cross_section(exchange(2)%plasma%stopping, energy/(2.014_dp*1.0e3_dp*qe), 0.3_dp, 2.0_dp, &
            exchange(2)%plasma%zeff, sigma, d)
        rate = 0.3_dp*sigma
        call chart%evaluate(1.0_dp, 0.5_dp, 0.0_dp, p)
        call solovev_jet(solovev, [hypot(p%x(1), p%x(2)), p%x(3)]/solovev%r0, jet)
        edge = jet(1)/solovev%psi_axis
        second = 0; other = 0
        !$omp parallel do schedule(dynamic) private(place, pitch, from, x, jet, u, depth, ways, length, g, lost) &
        !$omp private(inside, before, again, j, k, m, passage, p) reduction(+:second, other)
        do i = 1, atoms
            m = 1 + omp_get_thread_num()
            do j = 1, 2
                place = [0.9_dp*cos(1.0_dp*i), 0.9_dp*sin(1.0_dp*i), 0.3_dp*i]
                pitch = 1.9_dp*golden(i, 0.618033989_dp) - 0.95_dp
                hit(m) = fast_hit_t()
                call marker_rng(11_int64, i, g)
                call exchange(j)%flight(m, place, speed, pitch, g, lost)
                if (j == 2) exit
                call chart%evaluate(0.9_dp, 1.0_dp*i, 0.3_dp*i, p)
                from = p%x
                ! the atom starts at the point of its line next to the centre
                associate (e => hit(m)%direction)
                    length = dot_product(hit(m)%x - from, e)
                    from = hit(m)%x - length*e
                    ways = 0; passage = 1; before = .false.
                    do k = 1, points
                        x = from + (k - 0.5_dp)/points*length*e
                        call solovev_jet(solovev, [hypot(x(1), x(2)), x(3)]/solovev%r0, jet)
                        inside = jet(1)/solovev%psi_axis > edge
                        if (before .and. .not. inside) passage = 2
                        if (inside) ways(passage) = ways(passage) + length/points
                        before = inside
                    end do
                end associate
            end do
            call marker_rng(11_int64, i, g)
            call rng_uniform(g, u); call rng_uniform(g, u)
            depth = -log(1 - u)
            ! the flight finds the edge up to a step, at most three times
            if (abs(depth - rate*sum(ways)) < 3*rate*exchange(2)%step*space%label%size) cycle
            again = .not. lost .or. hit(m)%visits > 0
            if (again .neqv. depth < rate*sum(ways)) other = other + 1
            if (depth > rate*ways(1) .and. depth < rate*sum(ways)) second = second + 1
        end do
        !$omp end parallel do
        print '(a, 2i5)', 'atoms ionised on their second passage, other end than on the line: ', second, other
        if (other > 0 .or. second < 10) error stop 'second passage of an atom'
    end subroutine atoms_twice

    ! A hundred times longer outside than inside: the energy lost is that of the collisions inside, where
    ! the slowing-down time is 20 ms and the time 0.05 ms
    subroutine no_collisions_outside()
        type(delay_t) :: late
        real(dp) :: kept
        integer :: away
        late%delay = 5.0e-3_dp
        ions%mass = [deuteron]; ions%charge = [1.0_dp]; ions%share = [1.0_dp]
        call boozer_mc_profiles(f, [1, 1, 1, 1]*1.0e20_dp, [1, 1, 1, 1]*1.0e3_dp, &
            [1, 1, 1, 1]*1.0_dp, status)
        if (status /= BOOZER_MC_OK) error stop 'profiles'
        control%collisions = .true.
        call boozer_mc_run(f, ions, particle, 1.0_dp, energy, control, ends, status, given, &
            outside=late)
        if (status /= BOOZER_MC_OK) error stop 'run with collisions'
        away = count(ends%t > late%delay)
        kept = sum(ends%energy/energy, ends%t > late%delay)/away
        print '(a, i5, f8.4)', 'ions that were outside, energy that they keep: ', away, kept
        if (away < 20) error stop 'nobody outside'
        if (kept < 0.98_dp) error stop 'collisions outside of the plasma'
    end subroutine no_collisions_outside

    subroutine build()
        real(dp), parameter :: eps = 0.32_dp, kappa = 1.7_dp, delta = 0.33_dp
        integer, parameter :: nr = 257, nz = 385
        type(psi_grid_t) :: grid
        type(tokamak_chart_t) :: tokamak
        real(dp) :: psi(nr, nz), jet(6), r, z, q, polygon(2, 65), angle, largest
        integer :: i, j
        solovev%r0 = 1.7_dp; solovev%b0 = 2; solovev%psi0 = 1
        call solovev_fit(solovev, SOLOVEV_SN, eps, kappa, delta, [1 - 1.1_dp*delta*eps, &
            -1.1_dp*kappa*eps], [1.0_dp, 1.0_dp], 0.0_dp, status)
        if (status /= 0) error stop 'equilibrium'
        call solovev_q(solovev, 0.95_dp, 256, q, status)
        solovev%psi0 = solovev%psi0*q/4
        do j = 1, nz
            do i = 1, nr
                r = 0.95_dp + 1.5_dp*(i - 1)/(nr - 1); z = -1.25_dp + 2.4_dp*(j - 1)/(nz - 1)
                call solovev_jet(solovev, [r, z]/solovev%r0, jet)
                psi(i, j) = solovev%psi0*jet(1)
            end do
        end do
        if (command_argument_count() > 0) call write_geqdsk(psi)
        call psi_grid_init(grid, psi, 0.95_dp, 1.5_dp, -0.05_dp, 2.4_dp, solovev%axis(1), &
            solovev%axis(2), 0.0_dp, sign(1.0_dp, -solovev%psi0), [(solovev%r0*solovev%b0, i=1, 9)], &
            status)
        if (status /= 0) error stop 'grid'
        call tokamak_chart_init(tokamak, grid, 0.80_dp, 0, 80, 48, 192, 1024, 1.0_dp, status, &
            toroidal=.true.)
        if (status /= 0) error stop 'chart'
        call sfl_flux_init(chart, tokamak, SFL_BOOZER, 1, 129, 48, 0, 193, 1, status)
        if (status /= 0) error stop 'angles'
        call boozer_mc_field(f, chart, 1, 1.0_dp, [96, 128, 14], status)
        if (status /= BOOZER_MC_OK) error stop 'field'
        call beam_space_build(chart, 1, 1.0_dp, 10, space, status, .true.)
        if (status /= 0) error stop 'shells'
        largest = 0
        do i = 1, 50
            call chart%evaluate(0.05_dp + 0.95_dp*golden(i, 0.754877666_dp), 2*pi*golden(i, &
                0.569840291_dp), 2*pi*golden(i, 0.438447187_dp), p)
            b = flux_field(p)
            call solovev%eval(p%x, c, status)
            largest = max(largest, norm2(b - c)/norm2(c))
        end do
        print '(a, es10.2)', 'field of the chart against Solovev: ', largest
        if (largest > 1.0e-6_dp) error stop 'chart'
        do i = 0, 64
            angle = 2*pi*i/64
            polygon(:, i + 1) = [1.69_dp + 0.62_dp*cos(angle + 0.33_dp*sin(angle)), &
                1.1_dp*sin(angle) - 0.05_dp]
        end do
        call mesh_add_revolution(wall, 1, polygon, 0.0_dp, 2*pi, 360)
        call mesh_finalize(wall, 48)
    end subroutine build

    ! The plasma inside of 0.8 of the flux as a G-EQDSK file, for the programs
    subroutine write_geqdsk(psi)
        real(dp), intent(in) :: psi(:, :)
        character(200) :: path
        real(dp) :: edge, flat(size(psi, 1))
        integer :: io, nr, nz, i_part
        call get_command_argument(1, path)
        nr = size(psi, 1); nz = size(psi, 2); flat = 0
        edge = 0.2_dp*solovev%psi0*solovev%psi_axis
        open (newunit=io, file=trim(path), status='replace')
        write (io, '(a48, 3i4)') 'Solovev', 0, nr, nz
        write (io, '(5es16.9)') 1.5_dp, 2.4_dp, solovev%r0, 0.95_dp, -0.05_dp, solovev%axis, &
            solovev%psi0*solovev%psi_axis, edge, solovev%b0, sign(1.0e6_dp, -solovev%psi0), &
            solovev%psi0*solovev%psi_axis, 0.0_dp, solovev%axis(1), 0.0_dp, solovev%axis(2), 0.0_dp, &
            edge, 0.0_dp, 0.0_dp
        write (io, '(5es16.9)') flat + solovev%r0*solovev%b0
        do i_part = 1, 3
            write (io, '(5es16.9)') flat
        end do
        write (io, '(5es16.9)') psi
        write (io, '(5es16.9)') flat + 1
        write (io, '(2i5)') 0, 0
        close (io)
        stop
    end subroutine write_geqdsk

    ! canonical toroidal momentum over Z e of a guiding centre
    real(dp) function momentum(o)
        type(orbit_t), intent(in) :: o
        real(dp) :: r, jet(6), field(3)
        integer :: status
        r = hypot(o%x(1), o%x(2))
        call solovev_jet(solovev, [r, o%x(3)]/solovev%r0, jet)
        call solovev%eval(o%x, field, status)
        momentum = o%mass*o%u/(qe*norm2(field))*(o%x(1)*field(2) - o%x(2)*field(1)) &
            + solovev%psi0*jet(1)
    end function momentum

    function direction(x) result(e)
        real(dp), intent(in) :: x(3)
        real(dp) :: e(3)
        integer :: status
        call solovev%eval(x, e, status)
        e = e/norm2(e)
    end function direction

    pure real(dp) function golden(k, x)
        integer, intent(in) :: k
        real(dp), intent(in) :: x
        golden = k*x - floor(k*x)
    end function golden
end program test_fast_outside
