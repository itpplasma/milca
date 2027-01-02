!> Way of a fast ion in space from where it leaves the confined plasma to the first surface that it
!> meets, or back into the plasma (docs/fast-ions.md, "To the wall").
module milca_fast_outside
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_rng, only: rng_t, rng_uniform
    use milca_beam_source, only: line_on_wall
    use milca_boozer_mc, only: boozer_mc_outside_t
    use milca_edge_field, only: FIELD_OK
    use milca_edge_orbit, only: orbit_t, orbit_space_t, orbit_move, orbit_velocity, MOVE_CENTRE
    use milca_edge_targets, only: edge_mesh_t, mesh_add_triangles, mesh_finalize, mesh_segment_hit, mesh_nearest
    use milca_flux_chart, only: flux_point_t
    use milca_flux_label, only: flux_label_build
    use milca_flux_line, only: flux_space_t
    use milca_flux_sfl, only: sfl_flux_t
    use milca_neutral_beam, only: beam_space_t
    use milca_species, only: qe => elementary_charge_si
    implicit none
    private
    public :: fast_outside_t, fast_hit_t
    real(dp), parameter :: pi = acos(-1.0_dp)

    !> End of a marker: triangle of the wall, 0 if it has met none, place [m], direction of motion
    !> and number of visits to the space outside of the plasma
    type :: fast_hit_t
        integer :: triangle = 0, visits = 0
        real(dp) :: x(3) = 0, direction(3) = 0
    end type

    !> orbit holds the field around the plasma and the wall. An ion without a hit after the time
    !> longest [s] in one visit, or outside of the field, is lost without a triangle.
    type, extends(boozer_mc_outside_t) :: fast_outside_t
        type(orbit_space_t) :: orbit
        type(beam_space_t), pointer :: space => null()
        real(dp) :: mass = 0, charge = 1 !! [kg], charge number
        real(dp) :: step = 0.01_dp, longest = 1.0e-3_dp !! length [m] and time [s]
        type(fast_hit_t), pointer :: hit(:) => null()
        !> The last closed surface, that only ions close to it are searched in flux coordinates, and
        !> the distance [m] within which they are
        type(edge_mesh_t) :: edge
        real(dp) :: near = 0
        !> The same surfaces in the angles of the equilibrium, where a point costs a fifth of one in
        !> Boozer angles, which are a root of their own
        type(flux_space_t) :: surfaces
    contains
        procedure :: build => outside_build
        procedure :: rings => outside_rings
        procedure :: flight => outside_flight
        procedure :: start => outside_start
        procedure :: again => outside_again
    end type
contains
    !> Triangles of the edge of the plasma with nfp field periods. status /= 0: the flux coordinates
    !> jump on it, as Boozer angles of a strongly shaped edge with too few harmonics do.
    subroutine outside_build(self, nfp, status)
        class(fast_outside_t), intent(inout) :: self
        integer, intent(in) :: nfp
        integer, intent(out) :: status
        integer, parameter :: nt = 256, fine = 1024, planes = 4
        real(dp), allocatable :: x(:, :, :), tri(:, :, :)
        type(flux_point_t) :: p
        real(dp) :: c, s, q(3, 4), middle(3), way(0:fine), theta(nt + 1), last(3)
        integer :: i, j, k, nz, one, periods
        ! an axisymmetric plasma is the same after any turn
        periods = merge(32, nfp, self%space%axisymmetric)
        one = max(768/periods, 24); nz = one*periods
        allocate (x(3, nt, 0:nz), tri(3, 3, 2*nt*nz))
        self%surfaces%label = self%space%label; self%surfaces%axisymmetric = self%space%axisymmetric
        select type (eq => self%space%label%eq)
        type is (sfl_flux_t)
            call flux_label_build(eq%source, nfp, self%surfaces%label, self%space%axisymmetric)
        end select
        associate (eq => self%space%label%eq)
            ! the angle runs fast where |B| changes on a shaped surface: nodes at equal lengths
            way = 0
            do j = 0, planes - 1
                do i = 0, fine
                    call eq%evaluate(1.0_dp, 2*pi*i/fine, 2*pi*j/(planes*periods), p)
                    if (i > 0) way(i) = way(i) + norm2(p%x - last)
                    last = p%x
                end do
            end do
            do i = 1, fine
                way(i) = way(i) + way(i - 1)
            end do
            theta(1) = 0; theta(nt + 1) = 2*pi; k = 1
            do i = 2, nt
                c = way(fine)*(i - 1)/nt
                do while (way(k) < c)
                    k = k + 1
                end do
                theta(i) = 2*pi*(k - 1 + (c - way(k - 1))/(way(k) - way(k - 1)))/fine
            end do
            !$omp parallel do private(i, p) schedule(dynamic)
            do j = 0, one - 1
                do i = 1, nt
                    call eq%evaluate(1.0_dp, theta(i), 2*pi*j/nz, p)
                    x(:, i, j) = p%x
                end do
            end do
            !$omp end parallel do
            do j = one, nz
                c = cos(2*pi*(j/one)/periods); s = sin(2*pi*(j/one)/periods)
                do i = 1, nt
                    associate (a => x(:, i, mod(j, one)))
                        x(:, i, j) = [c*a(1) - s*a(2), s*a(1) + c*a(2), a(3)]
                    end associate
                end do
            end do
            k = 0; self%near = 0
            do j = 1, nz
                do i = 1, nt
                    q(:, 1) = x(:, i, j - 1); q(:, 2) = x(:, 1 + mod(i, nt), j - 1)
                    q(:, 3) = x(:, 1 + mod(i, nt), j); q(:, 4) = x(:, i, j)
                    tri(:, :, k + 1) = q(:, [1, 2, 3]); tri(:, :, k + 2) = q(:, [1, 3, 4])
                    k = k + 2
                    if (j > one .or. mod(i + j, 7) > 0) cycle
                    call eq%evaluate(1.0_dp, (theta(i) + theta(i + 1))/2, 2*pi*(j - 0.5_dp)/nz, p)
                    middle = (q(:, 1) + q(:, 3))/2
                    self%near = max(self%near, norm2(p%x - middle))
                end do
            end do
        end associate
        ! twice the largest distance between the surface and its triangles
        self%near = 2*self%near
        status = merge(0, 1, self%near < 0.02_dp*self%space%label%size)
        if (status /= 0) return
        call mesh_add_triangles(self%edge, 1, tri, spread(0, 1, k))
        call mesh_finalize(self%edge, 64)
    end subroutine outside_build

    !> Table of the distance to the wall where the ring of gyration of an ion of the energy [J], or a
    !> tenth more, can touch it with the centre still in the plasma.
    subroutine outside_rings(self, energy)
        class(fast_outside_t), intent(inout) :: self
        real(dp), intent(in) :: energy
        integer, parameter :: nt = 192, nz = 192, layers = 64
        real(dp), allocatable :: gap(:, :, :)
        real(dp) :: ring, weakest, b(3)
        type(flux_point_t) :: p
        integer :: i, j, k, last, status
        allocate (gap(nt, nz, 0:layers))
        weakest = huge(weakest)
        !$omp parallel do private(p, b, status) reduction(min:weakest)
        do j = 1, nz
            do i = 1, nt
                call self%space%label%eq%evaluate(1.0_dp, 2*pi*(i - 1)/nt, 2*pi*(j - 1)/nz, p)
                call self%orbit%field%eval(p%x, b, status)
                if (status == FIELD_OK) weakest = min(weakest, norm2(b))
            end do
        end do
        !$omp end parallel do
        ring = sqrt(2*1.1_dp*energy*self%mass)/(self%charge*qe*weakest)
        do last = 0, layers - 1
            !$omp parallel do
            do j = 1, nz
                do i = 1, nt
                    gap(i, j, last) = distance(1 - real(last, dp)/layers, i - 1.0_dp, j - 1.0_dp)
                end do
            end do
            !$omp end parallel do
            if (minval(gap(:, :, last)) > 1.2_dp*ring) exit
        end do
        if (last == 0) return
        last = min(last, layers - 1)
        self%reach = 1 - real(last, dp)/layers
        allocate (self%gap(0:last, nt, nz))
        do k = 0, last
            self%gap(k, :, :) = gap(:, :, last - k)
        end do
        ! between the nodes
        weakest = 0
        !$omp parallel do reduction(max:weakest)
        do j = 1, nz
            do i = 1, nt
                do k = 1, last
                    if (minval(self%gap(k - 1:k, i, j)) > ring) cycle
                    weakest = max(weakest, abs(distance(1 - (last - k + 0.5_dp)/layers, i - 0.5_dp, j - 0.5_dp) &
                        - sum(self%gap(k - 1:k, [i, 1 + mod(i, nt)], [j, 1 + mod(j, nz)]))/8))
                end do
            end do
        end do
        !$omp end parallel do
        self%error = weakest
    contains
        real(dp) function distance(r, i, j)
            real(dp), intent(in) :: r, i, j
            type(flux_point_t) :: p
            real(dp) :: q(3)
            integer :: tri
            call self%space%label%eq%evaluate(r, 2*pi*i/nt, 2*pi*j/nz, p)
            call mesh_nearest(self%orbit%mesh, p%x, 1.5_dp*ring, q, tri)
            distance = merge(norm2(p%x - q), 1.5_dp*ring, tri > 0)
        end function distance
    end subroutine outside_rings

    !> Distance [m] from the point x outside of the plasma along the unit vector to the edge of the
    !> plasma, huge if the line meets a wall before or misses it.
    subroutine outside_again(self, x, along, distance)
        class(fast_outside_t), intent(in) :: self
        real(dp), intent(in) :: x(3), along(3)
        real(dp), intent(out) :: distance
        real(dp) :: wall
        integer :: tri
        call line_on_wall(self%edge, x, along, 0.0_dp, distance, tri)
        if (tri == 0) return
        call line_on_wall(self%orbit%mesh, x, along, 0.0_dp, wall, tri)
        if (wall < distance) distance = huge(distance)
    end subroutine outside_again

    !> Way of an ion that begins at the point x [m] with the velocity v [m/s] and has its guiding
    !> centre outside of the plasma, until the centre is inside. place: s, theta, zeta and v_par/v
    !> there, as of fast_centres.
    subroutine outside_start(self, marker, x, v, g, place, lost)
        class(fast_outside_t), intent(in) :: self
        integer, intent(in) :: marker
        real(dp), intent(in) :: x(3), v(3)
        type(rng_t), intent(inout) :: g
        real(dp), intent(inout) :: place(4)
        logical, intent(out) :: lost
        type(orbit_t) :: o
        real(dp) :: b(3), c(3), t, at(3)
        integer :: status
        lost = .true.
        self%hit(marker)%visits = self%hit(marker)%visits + 1
        self%hit(marker)%x = x
        call self%orbit%field%eval(x, b, status)
        if (status /= FIELD_OK) return
        c = [v(2)*b(3) - v(3)*b(2), v(3)*b(1) - v(1)*b(3), v(1)*b(2) - v(2)*b(1)]
        o%motion = MOVE_CENTRE; o%mass = self%mass; o%charge = self%charge
        o%x = x + self%mass/(self%charge*qe)*c/dot_product(b, b)
        call self%orbit%field%eval(o%x, b, status)
        if (status /= FIELD_OK) return
        o%u = dot_product(v, b)/norm2(b)
        o%w = self%mass*max(dot_product(v, v) - o%u**2, 0.0_dp)/(2*norm2(b)*self%charge*qe)
        t = 0
        call travel(self, self%hit(marker), o, norm2(v), at, t, g, lost)
        if (.not. lost) place = [at(1)**2 + at(2)**2, atan2(at(2), at(1)), at(3), o%u/norm2(v)]
    end subroutine outside_start

    subroutine outside_flight(self, marker, place, along, w, speed, t, g, lost)
        class(fast_outside_t), intent(in) :: self
        integer, intent(in) :: marker
        real(dp), intent(inout) :: place(3), along, t
        real(dp), intent(in) :: w, speed
        type(rng_t), intent(inout) :: g
        logical, intent(out) :: lost
        type(orbit_t) :: o
        type(flux_point_t) :: p
        real(dp) :: b(3)
        integer :: status
        associate (hit => self%hit(marker))
            lost = .true.
            hit%visits = hit%visits + 1
            call self%space%label%eq%evaluate(hypot(place(1), place(2)), atan2(place(2), place(1)), &
                place(3), p)
            o%motion = MOVE_CENTRE; o%mass = self%mass; o%charge = self%charge
            o%x = p%x; o%w = w
            hit%x = o%x
            call self%orbit%field%eval(o%x, b, status)
            if (status /= FIELD_OK) return
            ! the speed is exact, the field on both sides of the edge equal up to its error
            o%u = sign(sqrt(max(speed**2 - 2*w*norm2(b)*self%charge*qe/self%mass, 0.0_dp)), along)
            call travel(self, hit, o, speed, place, t, g, lost)
            if (.not. lost) along = o%u
        end associate
    end subroutine outside_flight

    !> The centre o until it is inside of the plasma at place, hits the wall or is out of time.
    subroutine travel(self, hit, o, speed, place, t, g, lost)
        class(fast_outside_t), intent(in) :: self
        type(fast_hit_t), intent(inout) :: hit
        type(orbit_t), intent(inout) :: o
        real(dp), intent(in) :: speed
        real(dp), intent(inout) :: place(3), t
        type(rng_t), intent(inout) :: g
        logical, intent(out) :: lost
        type(flux_point_t) :: p
        real(dp) :: phase, used, u(3), miss, b(3), start, v(3)
        integer :: tri, status, cut
        logical :: close
        lost = .true.
        start = t; close = .true.
        do while (t - start < self%longest)
            call rng_uniform(g, phase)
            v = o%x
            call orbit_move(self%orbit, o, self%step/speed, phase, used, tri, status)
            t = t + used
            hit%x = o%x
            if (status /= FIELD_OK) return
            if (tri > 0) then
                hit%triangle = tri
                call rng_uniform(g, phase)
                call orbit_velocity(self%orbit, o, phase, v, b, status)
                hit%direction = v/max(norm2(v), tiny(1.0_dp))
                return
            end if
            ! a particle in front of the wall is no guiding centre
            if (o%motion /= MOVE_CENTRE) cycle
            if (.not. close) call mesh_segment_hit(self%edge, v, o%x, used, cut)
            if (.not. close .and. cut == 0) cycle
            call self%surfaces%find(o%x, u, p, miss)
            close = miss < self%near
            if (miss >= 1.0e-9_dp*self%space%label%size) cycle
            call self%space%find(o%x, u, p, miss)
            if (miss < 1.0e-9_dp*self%space%label%size .and. u(1) < 1) then
                place = [u(1)*cos(u(2)), u(1)*sin(u(2)), u(3)]
                if (self%reach < 1) then
                    call self%orbit%field%eval(o%x, b, status)
                    if (status /= FIELD_OK) return
                    if (self%touches(place, sqrt(2*o%w*o%mass/(o%charge*qe*norm2(b))))) cycle
                end if
                lost = .false.
                return
            end if
        end do
    end subroutine travel
end module milca_fast_outside
