!> Model target plates that follow a field line (docs/edge-divertor.md).
!>
!> In every plane phi of [phi0, phi1] the plate is the straight segment
!> perpendicular to the direction e from a reference line (the magnetic
!> axis) to a guide line (an island O-point line), centred offset beyond
!> the guide line, of half width w. Both lines are traced from their
!> points at phi = 0. The plate consists of quads between neighbouring
!> planes and neighbouring points across it; every quad is one strip with
!> the coordinate across the plate. With stellarator symmetry the image
!> (R, phi, Z) -> (R, -phi, -Z) is added under the same tag, and the plate
!> is repeated in every field period. The plate is an open surface.
module milca_edge_plates
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_field, only: edge_field_t
    use milca_edge_targets, only: edge_mesh_t, mesh_add_triangles
    use milca_edge_fieldline, only: fieldline_step, LINE_FAILED
    implicit none
    private
    public :: mesh_add_line_plate

    real(dp), parameter :: pi = acos(-1.0_dp)
contains

    subroutine mesh_add_line_plate(mesh, tag, field, guide, ref, phi0, phi1, nphi, offset, w, &
            nw, stellsym, status)
        type(edge_mesh_t), intent(inout) :: mesh
        integer, intent(in) :: tag, nphi, nw
        class(edge_field_t), intent(in) :: field
        real(dp), intent(in) :: guide(2), ref(2), phi0, phi1, offset, w
        logical, intent(in) :: stellsym
        integer, intent(out) :: status
        real(dp), allocatable :: g(:, :), r(:, :), edge(:, :, :), tri(:, :, :)
        real(dp), allocatable :: s_lo(:), s_hi(:), rz(:, :), ph(:), area(:)
        integer, allocatable :: strip(:)
        real(dp) :: e(2), c(2), t(2), p(3, 4), phi, dphi
        integer :: j, i, k, n, flip, nflip, per, nper, ns, st
        status = LINE_FAILED
        dphi = (phi1 - phi0)/nphi
        call line_at(guide, g, st)
        if (st == LINE_FAILED) return
        call line_at(ref, r, st)
        if (st == LINE_FAILED) return
        ! plate edges: edge(:, i, j), i = 0..nw across, plane j = 0..nphi
        allocate (edge(2, 0:nw, 0:nphi))
        do j = 0, nphi
            e = (g(:, j) - r(:, j))/norm2(g(:, j) - r(:, j))
            t = [-e(2), e(1)]
            c = g(:, j) + offset*e
            do i = 0, nw
                edge(:, i, j) = c + w*(2*real(i, dp)/nw - 1)*t
            end do
        end do
        nflip = merge(2, 1, stellsym)
        nper = max(field%periods, 1)
        n = 2*nw*nphi*nflip*nper
        allocate (tri(3, 3, n), strip(n), s_lo(n/2), s_hi(n/2), rz(2, n/2), ph(n/2), area(n/2))
        k = 0
        ns = 0
        do per = 0, nper - 1
            do flip = 1, nflip
                do j = 1, nphi
                    do i = 1, nw
                        p(:, 1) = point(edge(:, i - 1, j - 1), phi0 + (j - 1)*dphi)
                        p(:, 2) = point(edge(:, i, j - 1), phi0 + (j - 1)*dphi)
                        p(:, 3) = point(edge(:, i, j), phi0 + j*dphi)
                        p(:, 4) = point(edge(:, i - 1, j), phi0 + j*dphi)
                        ns = ns + 1
                        tri(:, :, k + 1) = p(:, [1, 2, 3])
                        tri(:, :, k + 2) = p(:, [1, 3, 4])
                        strip(k + 1:k + 2) = mesh%nstrip + ns
                        k = k + 2
                        s_lo(ns) = 2*w*(i - 1)/nw
                        s_hi(ns) = 2*w*i/nw
                        rz(:, ns) = (edge(:, i - 1, j - 1) + edge(:, i, j - 1) + &
                            edge(:, i, j) + edge(:, i - 1, j))/4
                        phi = phi0 + (j - 0.5_dp)*dphi
                        if (flip == 2) then
                            rz(2, ns) = -rz(2, ns)
                            phi = -phi
                        end if
                        ph(ns) = phi + 2*pi*per/nper
                    end do
                end do
            end do
        end do
        call mesh_add_triangles(mesh, tag, tri, strip)
        mesh%tag_open(tag) = .true.
        area = 0
        mesh%s_lo = [mesh%s_lo, s_lo]
        mesh%s_hi = [mesh%s_hi, s_hi]
        mesh%strip_tag = [mesh%strip_tag, [(tag, i=1, ns)]]
        mesh%strip_rz = reshape([reshape(mesh%strip_rz, [2*mesh%nstrip]), &
            reshape(rz, [2*ns])], [2, mesh%nstrip + ns])
        mesh%strip_area = [mesh%strip_area, area]
        mesh%strip_phi = [mesh%strip_phi, ph]
        mesh%nstrip = mesh%nstrip + ns
        status = 0
    contains
        ! Cartesian point of the plate corner (R, Z) at phi in period per,
        ! mirrored for flip = 2.
        function point(q, phi_q) result(x)
            real(dp), intent(in) :: q(2), phi_q
            real(dp) :: x(3), a
            a = phi_q
            if (flip == 2) a = -phi_q
            a = a + 2*pi*per/nper
            x = [q(1)*cos(a), q(1)*sin(a), merge(-q(2), q(2), flip == 2)]
        end function point

        ! Positions (R, Z) of the line through x0 at phi = 0 on the planes
        ! phi0 + j dphi, traced in 16 steps per plane spacing.
        subroutine line_at(x0, out, st)
            real(dp), intent(in) :: x0(2)
            real(dp), allocatable, intent(out) :: out(:, :)
            integer, intent(out) :: st
            real(dp) :: y(3), y1(3), p0, h
            integer :: jj, m, ms
            allocate (out(2, 0:nphi))
            st = 0
            ! from phi = 0 to phi0, then plane by plane
            y = [x0, 0.0_dp]
            p0 = 0
            ms = max(1, ceiling(abs(phi0)/(abs(dphi)/16)))
            h = phi0/ms
            do m = 1, ms
                call fieldline_step(field, p0, y, h, y1, st)
                if (st == LINE_FAILED) return
                y = y1
                p0 = p0 + h
            end do
            out(:, 0) = y(1:2)
            do jj = 1, nphi
                do m = 1, 16
                    call fieldline_step(field, p0, y, dphi/16, y1, st)
                    if (st == LINE_FAILED) return
                    y = y1
                    p0 = p0 + dphi/16
                end do
                out(:, jj) = y(1:2)
            end do
        end subroutine line_at
    end subroutine mesh_add_line_plate
end module milca_edge_plates
