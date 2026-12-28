!> Motion of one particle in a static field between triangulated walls
!> (docs/wall-loads.md), shared by every Monte Carlo model of the device.
!>
!> - MOVE_FREE: straight flight of an atom.
!> - MOVE_CENTRE: guiding centre (gc_cart), classical RK4 at fixed mu.
!> - MOVE_FULL: the particle itself, exact in the field at the middle of the
!>   step (uniform_field_orbit), so that its speed is kept without E.
!>
!> With space%gyro a guiding centre whose gyration ring reaches the wall is
!> followed as a particle until it hits the wall or its ring is clear again
!> after a full gyration. Place, energy and angle of the impact then include
!> the gyration. With sheath_drop the particle also feels the field in front
!> of a floating wall. Without gyro the guiding centre itself has to reach the wall.
module milca_edge_orbit
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_species, only: qe => elementary_charge_si
    use milca_edge_field, only: edge_field_t, FIELD_OK
    use milca_edge_targets, only: edge_mesh_t, mesh_segment_hit, mesh_near, mesh_nearest
    use milca_edge_background_3d, only: edge_bg3d_t, bg3d_eval, BG_PHI, BG_N, BG_T, BG_NF
    use milca_edge_divertor_leaves, only: gc_cart
    use milca_edge_impurity_leaves, only: uniform_field_orbit, presheath_layer, &
        sheath_profile
    use milca_edge_impurity_background, only: epsilon0_si
    implicit none
    private
    public :: orbit_t, orbit_space_t, orbit_move, orbit_centre, orbit_particle, orbit_velocity, &
        orbit_frame, orbit_sheath

    integer, parameter, public :: MOVE_FREE = 0, MOVE_CENTRE = 1, MOVE_FULL = 2
    real(dp), parameter :: pi = acos(-1.0_dp)
    ! points of the gyration ring that are tested, steps per gyration
    integer, parameter :: ring_points = 8, gyro_steps = 64
    ! the sheath field ends at this number of widths of the pre-sheath, and
    ! a step in it is at most this share of the distance to the wall
    real(dp), parameter :: sheath_reach = 7, sheath_step = 0.1_dp

    !> Position x [m] of the particle, or of its guiding centre for
    !> MOVE_CENTRE, where u is the parallel velocity and w = mu/(Ze).
    type :: orbit_t
        integer :: motion = MOVE_CENTRE
        real(dp) :: mass = 0, charge = 1
        real(dp) :: x(3) = 0, v(3) = 0, u = 0, w = 0
        real(dp) :: turn = 0
    end type

    !> Without bg there is no electric field. With gyro and bg, sheath_drop is
    !> the potential of a floating wall below the plasma over T_e/e, and
    !> ion_mass [kg] that of the ions of the plasma.
    type :: orbit_space_t
        class(edge_field_t), pointer :: field => null()
        type(edge_mesh_t), pointer :: mesh => null()
        type(edge_bg3d_t), pointer :: bg => null()
        logical :: gyro = .false.
        real(dp) :: sheath_drop = 0, ion_mass = 0
    end type
contains

    !> One step of at most dt [s]: time used, triangle hit (0: none), with x
    !> the point of the hit. phase in [0, 1) is the gyration angle with which
    !> a guiding centre near the wall becomes a particle.
    subroutine orbit_move(s, o, dt, phase, used, tri, status)
        type(orbit_space_t), intent(in) :: s
        type(orbit_t), intent(inout) :: o
        real(dp), intent(in) :: dt, phase
        real(dp), intent(out) :: used
        integer, intent(out) :: tri, status
        real(dp) :: x1(3), y(4), y1(4), f, step
        type(orbit_t) :: p
        logical :: touches
        status = FIELD_OK
        used = dt; tri = 0
        select case (o%motion)
        case (MOVE_FREE)
            x1 = o%x + o%v*dt
            call arrive()
        case (MOVE_FULL)
            call full_step()
        case default
            y = [o%x, o%u]
            do
                call centre_step(s, o, used, y, y1, status)
                if (status /= FIELD_OK) return
                if (.not. s%gyro) exit
                p = o
                p%x = y1(1:3); p%u = y1(4)
                touches = ring_touches(s, p)
                if (.not. touches) then
                    call mesh_segment_hit(s%mesh, y(1:3), y1(1:3), f, tri)
                    if (tri == 0) exit
                    tri = 0
                end if
                ! up to the wall as a guiding centre, the last step as a
                ! particle
                if (norm2(y1(1:3) - y(1:3)) > max(ring_radius(s, p), 1e-3_dp)) then
                    used = used/2
                    cycle
                end if
                call orbit_particle(s, o, phase, status)
                if (status /= FIELD_OK) return
                used = 0
                ! a ring born across the wall is on it at once
                call mesh_segment_hit(s%mesh, y(1:3), o%x, f, tri)
                if (tri > 0) o%x = y(1:3) + f*(o%x - y(1:3))
                return
            end do
            step = used
            x1 = y1(1:3)
            call arrive()
            o%u = o%u + used/step*(y1(4) - o%u)
        end select
    contains
        subroutine arrive()
            call mesh_segment_hit(s%mesh, o%x, x1, f, tri)
            if (tri > 0) then
                used = f*used
                x1 = o%x + f*(x1 - o%x)
            end if
            o%x = x1
        end subroutine arrive

        subroutine full_step()
            real(dp) :: b(3), bmod, e(3), e1(3), e2(3), e3(3), om, a, d(3), v(3), h, phi, room
            integer :: k
            h = 0
            tri = 0
            call orbit_sheath(s, o%x, phi, e, room)
            ! the field is needed for the length of the step, the middle of it
            ! for its value
            do k = 1, 2
                call s%field%eval(o%x + o%v*h/2, b, status)
                if (status /= FIELD_OK) return
                bmod = norm2(b)
                om = o%charge*qe*bmod/o%mass
                h = min(dt, 2*pi/(abs(om)*gyro_steps), room/max(norm2(o%v), tiny(1.0_dp)))
            end do
            used = h
            e3 = b/bmod
            call orbit_sheath(s, o%x + o%v*h/2, phi, e, room)
            e = (e + electric(s, o%x + o%v*h/2))*o%charge*qe/o%mass
            d = e - dot_product(e, e3)*e3
            a = norm2(d)
            if (a > 0) then
                e1 = d/a
                e2 = cross(e3, e1)
            else
                call orbit_frame(e3, e1, e2)
            end if
            call uniform_field_orbit(h, dot_product(o%v, e1), dot_product(o%v, e2), &
                dot_product(o%v, e3), om, a, dot_product(e, e3), d(1), d(2), d(3), v(1), v(2), v(3))
            x1 = o%x + d(1)*e1 + d(2)*e2 + d(3)*e3
            call arrive()
            ! the velocity at the time of the hit
            if (tri > 0) call uniform_field_orbit(used, dot_product(o%v, e1), &
                dot_product(o%v, e2), dot_product(o%v, e3), om, a, dot_product(e, e3), &
                d(1), d(2), d(3), v(1), v(2), v(3))
            o%v = v(1)*e1 + v(2)*e2 + v(3)*e3
            o%turn = o%turn + abs(om)*h
            if (tri > 0 .or. o%turn < 2*pi) return
            p = o
            call orbit_centre(s, p, status)
            if (status /= FIELD_OK) return
            if (.not. ring_touches(s, p)) o = p
            o%turn = 0
        end subroutine full_step
    end subroutine orbit_move

    !> Guiding centre of a particle, first order in the Larmor radius.
    subroutine orbit_centre(s, o, status)
        type(orbit_space_t), intent(in) :: s
        type(orbit_t), intent(inout) :: o
        integer, intent(out) :: status
        real(dp) :: b(3), bmod
        call s%field%eval(o%x, b, status)
        if (status /= FIELD_OK) return
        bmod = norm2(b)
        o%x = o%x + o%mass/(o%charge*qe*bmod**2)*cross(o%v, b)
        call s%field%eval(o%x, b, status)
        if (status /= FIELD_OK) return
        bmod = norm2(b)
        o%u = dot_product(o%v, b)/bmod
        o%w = o%mass/(o%charge*qe)*max(dot_product(o%v, o%v) - o%u**2, 0.0_dp)/(2*bmod)
        o%motion = MOVE_CENTRE
    end subroutine orbit_centre

    !> Particle at the gyration angle 2 pi phase of a guiding centre.
    subroutine orbit_particle(s, o, phase, status)
        type(orbit_space_t), intent(in) :: s
        type(orbit_t), intent(inout) :: o
        real(dp), intent(in) :: phase
        integer, intent(out) :: status
        real(dp) :: b(3)
        call orbit_velocity(s, o, phase, o%v, b, status)
        if (status /= FIELD_OK) return
        o%x = o%x - o%mass/(o%charge*qe*dot_product(b, b))*cross(o%v, b)
        o%motion = MOVE_FULL
        o%turn = 0
    end subroutine orbit_particle

    !> Velocity at the gyration angle 2 pi phase and field b at x. Free and
    !> full orbits return their own velocity.
    subroutine orbit_velocity(s, o, phase, v, b, status)
        type(orbit_space_t), intent(in) :: s
        type(orbit_t), intent(in) :: o
        real(dp), intent(in) :: phase
        real(dp), intent(out) :: v(3), b(3)
        integer, intent(out) :: status
        real(dp) :: e1(3), e2(3), e3(3), perp
        v = o%v
        call s%field%eval(o%x, b, status)
        if (status /= FIELD_OK .or. o%motion /= MOVE_CENTRE) return
        e3 = b/norm2(b)
        call orbit_frame(e3, e1, e2)
        perp = sqrt(2*max(o%w*o%charge, 0.0_dp)*qe*norm2(b)/o%mass)
        v = o%u*e3 + perp*(cos(2*pi*phase)*e1 + sin(2*pi*phase)*e2)
    end subroutine orbit_velocity

    !> Right-handed orthonormal frame (e1, e2, e3) about the unit vector e3.
    pure subroutine orbit_frame(e3, e1, e2)
        real(dp), intent(in) :: e3(3)
        real(dp), intent(out) :: e1(3), e2(3)
        if (abs(e3(3)) < 0.9_dp) then
            e1 = [e3(2), -e3(1), 0.0_dp]
        else
            e1 = [0.0_dp, e3(3), -e3(2)]
        end if
        e1 = e1/norm2(e1)
        e2 = cross(e3, e1)
    end subroutine orbit_frame

    !> Field in front of a floating wall: the potential phi over T_e/e, the
    !> field e [V/m] and the longest step [m] in it. The drop within the
    !> magnetic pre-sheath is that to the sound speed along the normal,
    !> -ln sin(angle between b and the wall), at most the whole drop.
    subroutine orbit_sheath(s, x, phi, e, step)
        type(orbit_space_t), intent(in) :: s
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: phi, e(3), step
        real(dp) :: f(BG_NF), b(3), q(3), te, width, d, v_c, slope, lambda, unused(3)
        integer :: tri, status
        phi = 0; e = 0; step = huge(1.0_dp)
        if (.not. (s%sheath_drop > 0 .and. s%gyro .and. associated(s%bg))) return
        call s%field%eval(x, b, status)
        if (status /= FIELD_OK) return
        call bg3d_eval(s%bg, x, f)
        te = max(f(BG_T)/qe, 1e-3_dp)
        call presheath_layer(te, te, s%ion_mass, norm2(b), qe, 1.0_dp, 0.0_dp, unused(1), width, &
            unused(2), unused(3))
        call mesh_nearest(s%mesh, x, sheath_reach*width, q, tri)
        if (tri == 0) return
        d = norm2(x - q)
        v_c = abs(dot_product(b, s%mesh%normal(:, tri)))/norm2(b)
        v_c = min(-log(max(v_c, 1e-9_dp)), s%sheath_drop)
        call sheath_profile(d, v_c, s%sheath_drop - v_c, width, te, max(f(BG_N), 1.0_dp), &
            epsilon0_si, qe, phi, slope, lambda)
        e = -te*slope*(x - q)/max(d, tiny(1.0_dp))
        step = sheath_step*(d + merge(lambda, width, v_c < s%sheath_drop))
    end subroutine orbit_sheath

    real(dp) function ring_radius(s, o) result(rho)
        type(orbit_space_t), intent(in) :: s
        type(orbit_t), intent(in) :: o
        real(dp) :: b(3)
        integer :: status
        rho = 0
        call s%field%eval(o%x, b, status)
        if (status == FIELD_OK) rho = sqrt(2*abs(o%w*o%mass/(o%charge*qe*norm2(b))))
    end function ring_radius

    ! The ring of a guiding centre, a tenth wider, meets the wall or its
    ! sheath.
    logical function ring_touches(s, o) result(touches)
        type(orbit_space_t), intent(in) :: s
        type(orbit_t), intent(in) :: o
        type(orbit_t) :: p
        real(dp) :: rho, f, phi, e(3), step
        integer :: k, status, tri
        touches = .false.
        rho = 1.1_dp*ring_radius(s, o)
        call orbit_sheath(s, o%x, phi, e, step)
        touches = phi < 0
        if (touches .or. .not. mesh_near(s%mesh, o%x, rho)) return
        touches = .true.
        do k = 1, ring_points
            p = o
            call orbit_particle(s, p, real(k, dp)/ring_points, status)
            call mesh_segment_hit(s%mesh, o%x, o%x + 1.1_dp*(p%x - o%x), f, tri)
            if (tri > 0) return
        end do
        touches = .false.
    end function ring_touches

    ! Classical RK4 step of y = (x, u) of a guiding centre.
    subroutine centre_step(s, o, h, y, y1, status)
        type(orbit_space_t), intent(in) :: s
        type(orbit_t), intent(in) :: o
        real(dp), intent(in) :: h, y(4)
        real(dp), intent(out) :: y1(4)
        integer, intent(out) :: status
        real(dp) :: k1(4), k2(4), k3(4), k4(4), km
        integer :: st(4)
        km = o%mass/(o%charge*qe)
        call rhs(y, k1, st(1))
        call rhs(y + h/2*k1, k2, st(2))
        call rhs(y + h/2*k2, k3, st(3))
        call rhs(y + h*k3, k4, st(4))
        status = maxval(st)
        y1 = y + h/6*(k1 + 2*k2 + 2*k3 + k4)
    contains
        subroutine rhs(z, d, s1)
            real(dp), intent(in) :: z(4)
            real(dp), intent(out) :: d(4)
            integer, intent(out) :: s1
            real(dp) :: b(3), j(3, 3), e(3), bmod
            d = 0
            call s%field%eval(z(1:3), b, s1, j)
            if (s1 /= FIELD_OK) return
            e = electric(s, z(1:3))
            call gc_cart(b(1), b(2), b(3), j(1, 1), j(1, 2), j(1, 3), j(2, 1), j(2, 2), j(2, 3), &
                j(3, 1), j(3, 2), j(3, 3), e(1), e(2), e(3), z(4), o%w, km, d(1), d(2), d(3), &
                d(4), bmod)
        end subroutine rhs
    end subroutine centre_step

    function electric(s, x) result(e)
        type(orbit_space_t), intent(in) :: s
        real(dp), intent(in) :: x(3)
        real(dp) :: e(3), f(BG_NF), df(3, BG_NF)
        e = 0
        if (.not. associated(s%bg)) return
        call bg3d_eval(s%bg, x, f, df)
        e = -df(:, BG_PHI)
    end function electric

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function cross
end module milca_edge_orbit
