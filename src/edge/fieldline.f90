!> Field lines of an edge_field_t parametrized by the toroidal angle
!> (docs/edge-divertor.md): classical RK4 for (R, Z, l) in phi, with the
!> arc length l. A line ends where its chord within one step crosses a
!> surface of the mesh. B_phi must keep its sign along the line.
module milca_edge_fieldline
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_field, only: edge_field_t, edge_field_cyl, FIELD_OK
    use milca_edge_targets, only: edge_mesh_t, mesh_segment_hit
    use milca_edge_divertor_leaves, only: fieldline_phi
    implicit none
    private
    public :: fieldline_step, fieldline_follow, fieldline_poincare, fieldline_point

    integer, parameter, public :: LINE_HIT = 0, LINE_OPEN_END = 1, LINE_FAILED = 2
    real(dp), parameter :: pi = acos(-1.0_dp)
contains

    !> One RK4 step of (R, Z, l) from phi over h (either sign); l grows
    !> by the arc length.
    subroutine fieldline_step(field, phi, y, h, y1, status)
        class(edge_field_t), intent(in) :: field
        real(dp), intent(in) :: phi, y(3), h
        real(dp), intent(out) :: y1(3)
        integer, intent(out) :: status
        real(dp) :: k1(3), k2(3), k3(3), k4(3)
        status = LINE_HIT
        call rhs(phi, y, k1)
        call rhs(phi + h/2, y + h/2*k1, k2)
        call rhs(phi + h/2, y + h/2*k2, k3)
        call rhs(phi + h, y + h*k3, k4)
        y1 = y + h/6*(k1 + 2*k2 + 2*k3 + k4)
        y1(3) = y(3) + abs(h)/6*(k1(3) + 2*k2(3) + 2*k3(3) + k4(3))
    contains
        subroutine rhs(p, z, d)
            real(dp), intent(in) :: p, z(3)
            real(dp), intent(out) :: d(3)
            real(dp) :: bc(3)
            integer :: st
            call edge_field_cyl(field, z(1), p, z(2), bc, st)
            if (st /= FIELD_OK .or. abs(bc(2)) <= tiny(1.0_dp)) then
                status = LINE_FAILED
                d = 0
                return
            end if
            call fieldline_phi(z(1), bc(1), bc(2), bc(3), d(1), d(2), d(3))
        end subroutine rhs
    end subroutine fieldline_step

    !> Follow the line through the Cartesian point x0 along +b (direction 1)
    !> or -b (direction -1) in steps of |dphi| until it crosses the mesh or
    !> reaches the length lmax: length [m], end point x1, triangle (0 if
    !> none) and status LINE_HIT, LINE_OPEN_END or LINE_FAILED.
    subroutine fieldline_follow(field, mesh, x0, direction, dphi, lmax, length, x1, tri, &
            status)
        class(edge_field_t), intent(in) :: field
        type(edge_mesh_t), intent(in) :: mesh
        real(dp), intent(in) :: x0(3), dphi, lmax
        integer, intent(in) :: direction
        real(dp), intent(out) :: length, x1(3)
        integer, intent(out) :: tri, status
        real(dp) :: y(3), y1(3), phi, h, bc(3), p0(3), p1(3), f
        integer :: st
        phi = atan2(x0(2), x0(1))
        y = [hypot(x0(1), x0(2)), x0(3), 0.0_dp]
        tri = 0
        length = 0
        x1 = x0
        status = LINE_FAILED
        call edge_field_cyl(field, y(1), phi, y(2), bc, st)
        if (st /= FIELD_OK .or. abs(bc(2)) <= tiny(1.0_dp)) return
        h = direction*sign(abs(dphi), bc(2))
        p0 = x0
        do
            st = LINE_HIT
            call fieldline_step(field, phi, y, h, y1, st)
            if (st == LINE_FAILED) return
            p1 = [y1(1)*cos(phi + h), y1(1)*sin(phi + h), y1(2)]
            call mesh_segment_hit(mesh, p0, p1, f, tri)
            if (tri > 0) then
                length = y(3) + f*(y1(3) - y(3))
                x1 = p0 + f*(p1 - p0)
                status = LINE_HIT
                return
            end if
            if (y1(3) >= lmax) then
                length = y1(3)
                x1 = p1
                status = LINE_OPEN_END
                return
            end if
            y = y1
            phi = phi + h
            p0 = p1
        end do
    end subroutine fieldline_follow

    !> Point at arc length s along the line from x0 in the given direction.
    subroutine fieldline_point(field, x0, direction, dphi, s, x1, status)
        class(edge_field_t), intent(in) :: field
        real(dp), intent(in) :: x0(3), dphi, s
        integer, intent(in) :: direction
        real(dp), intent(out) :: x1(3)
        integer, intent(out) :: status
        real(dp) :: y(3), y1(3), phi, h, bc(3), f
        integer :: st
        phi = atan2(x0(2), x0(1))
        y = [hypot(x0(1), x0(2)), x0(3), 0.0_dp]
        x1 = x0
        status = LINE_FAILED
        call edge_field_cyl(field, y(1), phi, y(2), bc, st)
        if (st /= FIELD_OK .or. abs(bc(2)) <= tiny(1.0_dp)) return
        h = direction*sign(abs(dphi), bc(2))
        do
            if (y(3) >= s) exit
            st = LINE_HIT
            call fieldline_step(field, phi, y, h, y1, st)
            if (st == LINE_FAILED) return
            if (y1(3) >= s) then
                ! final partial step
                f = (s - y(3))/(y1(3) - y(3))
                call fieldline_step(field, phi, y, f*h, y1, st)
                if (st == LINE_FAILED) return
                y = y1
                phi = phi + f*h
                exit
            end if
            y = y1
            phi = phi + h
        end do
        x1 = [y(1)*cos(phi), y(1)*sin(phi), y(2)]
        status = LINE_HIT
    end subroutine fieldline_point

    !> Poincare section phi = phi0 (mod 2 pi/periods, 2 pi if periods = 0)
    !> along +phi from (R, Z) at phi0, nsub steps per section interval, for
    !> n crossings or until the mesh is crossed: rz(2, n), count reached.
    subroutine fieldline_poincare(field, mesh, rz0, phi0, nsub, n, rz, count)
        class(edge_field_t), intent(in) :: field
        type(edge_mesh_t), intent(in), optional :: mesh
        real(dp), intent(in) :: rz0(2), phi0
        integer, intent(in) :: nsub, n
        real(dp), intent(out) :: rz(2, n)
        integer, intent(out) :: count
        real(dp) :: y(3), y1(3), phi, h, p0(3), p1(3), f
        integer :: k, j, st, tri
        h = 2*pi/(max(field%periods, 1)*nsub)
        y = [rz0, 0.0_dp]
        phi = phi0
        p0 = [y(1)*cos(phi), y(1)*sin(phi), y(2)]
        count = 0
        rz = 0
        do k = 1, n
            do j = 1, nsub
                st = LINE_HIT
                call fieldline_step(field, phi, y, h, y1, st)
                if (st == LINE_FAILED) return
                p1 = [y1(1)*cos(phi + h), y1(1)*sin(phi + h), y1(2)]
                if (present(mesh)) then
                    call mesh_segment_hit(mesh, p0, p1, f, tri)
                    if (tri > 0) return
                end if
                y = y1
                phi = phi + h
                p0 = p1
            end do
            count = k
            rz(:, k) = y(1:2)
        end do
    end subroutine fieldline_poincare
end module milca_edge_fieldline
