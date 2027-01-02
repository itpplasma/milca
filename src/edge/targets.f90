!> Triangulated plasma-facing surfaces (docs/edge-divertor.md).
!>
!> Triangles carry a surface tag and a strip index; a strip is a set of
!> triangles that share one profile coordinate, such as one segment of a
!> revolved (R, Z) polyline, so that toroidally averaged profiles follow
!> from strip sums. Segment queries use a uniform grid of cells over the
!> bounding box; a triangle is listed in every cell its bounding box
!> overlaps. Open surfaces such as plates may cross the closed wall; the
!> inside test counts the closed surface only.
module milca_edge_targets
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: edge_mesh_t, mesh_add_revolution, mesh_add_triangles, mesh_finalize, &
        mesh_segment_hit, mesh_inside, mesh_near, mesh_nearest

    real(dp), parameter :: pi = acos(-1.0_dp)

    type :: edge_mesh_t
        integer :: ntri = 0, nstrip = 0, ntag = 0
        ! tags of open surfaces, which mesh_inside ignores
        logical :: tag_open(32) = .false.
        ! the closed surfaces are solid walls (sheets of finite thickness)
        ! around the plasma rather than its boundary
        logical :: shell = .false.
        real(dp), allocatable :: v(:, :, :)        ! (3 xyz, 3 corners, ntri)
        integer, allocatable :: tag(:), strip(:)   ! per triangle
        real(dp), allocatable :: area(:), normal(:, :)
        !> Unit normal of each triangle and its product with a corner, with room for rounding.
        real(dp), allocatable :: plane(:, :)
        real(dp) :: margin = 0
        ! per strip: profile coordinate range [m], tag, area [m^2], the
        ! (R, Z) midpoint and toroidal angle of its centre
        real(dp), allocatable :: s_lo(:), s_hi(:), strip_area(:), strip_rz(:, :), &
            strip_phi(:)
        integer, allocatable :: strip_tag(:)
        real(dp) :: lo(3) = 0, h(3) = 1
        !> Longest piece of a segment searched at once: the narrowest cell, without the width
        !> across a flat mesh, which has one cell there.
        real(dp) :: piece = 1
        integer :: nc(3) = 0
        integer, allocatable :: first(:), items(:)
    end type
contains

    !> Revolve the polyline rz(2, n) [m] about the z axis between phi0 and
    !> phi1 in nphi facets per segment pair of triangles; every polyline
    !> segment is one strip whose coordinate is the arc length from rz(:, 1).
    subroutine mesh_add_revolution(mesh, tag, rz, phi0, phi1, nphi)
        type(edge_mesh_t), intent(inout) :: mesh
        integer, intent(in) :: tag, nphi
        real(dp), intent(in) :: rz(:, :), phi0, phi1
        real(dp), allocatable :: tri(:, :, :), s0(:), s1(:), area(:), mid(:, :)
        integer, allocatable :: strip(:)
        real(dp) :: p(3, 4), a, b, arc
        integer :: i, k, n, t
        n = size(rz, 2)
        allocate (tri(3, 3, 2*nphi*(n - 1)), strip(2*nphi*(n - 1)), s0(n - 1), s1(n - 1), &
            area(n - 1), mid(2, n - 1))
        t = 0
        arc = 0
        do i = 1, n - 1
            s0(i) = arc
            arc = arc + norm2(rz(:, i + 1) - rz(:, i))
            s1(i) = arc
            mid(:, i) = (rz(:, i) + rz(:, i + 1))/2
            area(i) = 0
            do k = 1, nphi
                a = phi0 + (phi1 - phi0)*(k - 1)/nphi
                b = phi0 + (phi1 - phi0)*k/nphi
                p(:, 1) = [rz(1, i)*cos(a), rz(1, i)*sin(a), rz(2, i)]
                p(:, 2) = [rz(1, i + 1)*cos(a), rz(1, i + 1)*sin(a), rz(2, i + 1)]
                p(:, 3) = [rz(1, i + 1)*cos(b), rz(1, i + 1)*sin(b), rz(2, i + 1)]
                p(:, 4) = [rz(1, i)*cos(b), rz(1, i)*sin(b), rz(2, i)]
                tri(:, :, t + 1) = p(:, [1, 2, 3])
                tri(:, :, t + 2) = p(:, [1, 3, 4])
                strip(t + 1:t + 2) = mesh%nstrip + i
                t = t + 2
            end do
        end do
        call mesh_add_triangles(mesh, tag, tri, strip)
        mesh%s_lo = [mesh%s_lo, s0]
        mesh%s_hi = [mesh%s_hi, s1]
        mesh%strip_tag = [mesh%strip_tag, [(tag, i=1, n - 1)]]
        mesh%strip_rz = reshape([reshape(mesh%strip_rz, [2*mesh%nstrip]), &
            reshape(mid, [2*(n - 1)])], [2, mesh%nstrip + n - 1])
        mesh%nstrip = mesh%nstrip + n - 1
        mesh%strip_area = [mesh%strip_area, area]
        ! centre of the first facet of each strip
        mesh%strip_phi = [mesh%strip_phi, [(phi0 + (phi1 - phi0)/(2*nphi), i=1, n - 1)]]
    end subroutine mesh_add_revolution

    !> Append triangles tri(3, 3, m) (xyz, corner, triangle) with strips
    !> already counted in mesh%nstrip by the caller, or 0.
    subroutine mesh_add_triangles(mesh, tag, tri, strip)
        type(edge_mesh_t), intent(inout) :: mesh
        integer, intent(in) :: tag, strip(:)
        real(dp), intent(in) :: tri(:, :, :)
        real(dp), allocatable :: v(:, :, :)
        integer :: m
        if (.not. allocated(mesh%v)) then
            allocate (mesh%v(3, 3, 0), mesh%tag(0), mesh%strip(0), mesh%s_lo(0), &
                mesh%s_hi(0), mesh%strip_tag(0), mesh%strip_rz(2, 0), mesh%strip_area(0), &
                mesh%strip_phi(0))
        end if
        m = size(tri, 3)
        allocate (v(3, 3, mesh%ntri + m))
        v(:, :, 1:mesh%ntri) = mesh%v
        v(:, :, mesh%ntri + 1:) = tri
        call move_alloc(v, mesh%v)
        mesh%tag = [mesh%tag, [(tag, m=1, size(tri, 3))]]
        mesh%strip = [mesh%strip, strip]
        mesh%ntri = mesh%ntri + size(tri, 3)
        mesh%ntag = max(mesh%ntag, tag)
    end subroutine mesh_add_triangles

    !> Areas, unit normals (corner order, right hand), strip areas and the
    !> cell lists of n cells along the longest box edge.
    subroutine mesh_finalize(mesh, n)
        type(edge_mesh_t), intent(inout) :: mesh
        integer, intent(in) :: n
        real(dp) :: hi(3), c(3), bl(3), bh(3)
        integer :: t, i, j, k, pass, cnt, lo3(3), hi3(3), cell
        integer, allocatable :: fill(:)
        allocate (mesh%area(mesh%ntri), mesh%normal(3, mesh%ntri), mesh%plane(4, mesh%ntri))
        mesh%strip_area = 0
        do t = 1, mesh%ntri
            associate (v => mesh%v(:, :, t))
                c = cross(v(:, 2) - v(:, 1), v(:, 3) - v(:, 1))
            end associate
            mesh%area(t) = norm2(c)/2
            mesh%normal(:, t) = c/max(norm2(c), tiny(1.0_dp))
            mesh%plane(:, t) = [mesh%normal(:, t), dot_product(mesh%normal(:, t), mesh%v(:, 1, t))]
            if (mesh%strip(t) > 0) mesh%strip_area(mesh%strip(t)) = &
                mesh%strip_area(mesh%strip(t)) + mesh%area(t)
        end do
        mesh%lo = minval(minval(mesh%v, dim=3), dim=2)
        hi = maxval(maxval(mesh%v, dim=3), dim=2)
        mesh%lo = mesh%lo - 1e-6_dp*(hi - mesh%lo) - 1e-9_dp
        hi = hi + 1e-6_dp*(hi - mesh%lo) + 1e-9_dp
        mesh%margin = 1e-10_dp*maxval(max(abs(mesh%lo), abs(hi)))
        mesh%nc = max(1, nint(n*(hi - mesh%lo)/maxval(hi - mesh%lo)))
        mesh%h = (hi - mesh%lo)/mesh%nc
        mesh%piece = minval(mesh%h, mask=mesh%nc > 1 .or. mesh%h >= maxval(mesh%h))
        allocate (mesh%first(product(mesh%nc) + 1), fill(product(mesh%nc)))
        do pass = 1, 2
            fill = 0
            do t = 1, mesh%ntri
                bl = minval(mesh%v(:, :, t), dim=2)
                bh = maxval(mesh%v(:, :, t), dim=2)
                lo3 = cell_index(mesh, bl)
                hi3 = cell_index(mesh, bh)
                do k = lo3(3), hi3(3)
                    do j = lo3(2), hi3(2)
                        do i = lo3(1), hi3(1)
                            cell = i + mesh%nc(1)*((j - 1) + mesh%nc(2)*(k - 1))
                            fill(cell) = fill(cell) + 1
                            if (pass == 2) mesh%items(mesh%first(cell) + fill(cell) - 1) = t
                        end do
                    end do
                end do
            end do
            if (pass == 1) then
                mesh%first(1) = 1
                do cnt = 1, size(fill)
                    mesh%first(cnt + 1) = mesh%first(cnt) + fill(cnt)
                end do
                allocate (mesh%items(mesh%first(size(fill) + 1) - 1))
            end if
        end do
    end subroutine mesh_finalize

    pure function cell_index(mesh, p) result(ijk)
        type(edge_mesh_t), intent(in) :: mesh
        real(dp), intent(in) :: p(3)
        integer :: ijk(3)
        ijk = min(mesh%nc, max(1, int((p - mesh%lo)/mesh%h) + 1))
    end function cell_index

    !> Earliest crossing of the segment p0 -> p1 with the mesh: fraction
    !> f in [0, 1] and triangle t, or t = 0 (Moller-Trumbore test).
    pure subroutine mesh_segment_hit(mesh, p0, p1, f, t, closed_only)
        type(edge_mesh_t), intent(in) :: mesh
        real(dp), intent(in) :: p0(3), p1(3)
        real(dp), intent(out) :: f
        integer, intent(out) :: t
        logical, intent(in), optional :: closed_only
        real(dp) :: a(3), b(3)
        integer :: n, k
        n = max(1, ceiling(norm2(p1 - p0)/mesh%piece))
        do k = 1, n
            a = p0 + (p1 - p0)*(k - 1)/n
            b = p0 + (p1 - p0)*k/n
            call piece_hit(mesh, a, b, f, t, closed_only)
            if (t > 0) then
                f = (k - 1 + f)/n
                return
            end if
        end do
    end subroutine mesh_segment_hit

    !> A cell with triangles overlaps the cube of half width r about p.
    pure logical function mesh_near(mesh, p, r) result(near)
        type(edge_mesh_t), intent(in) :: mesh
        real(dp), intent(in) :: p(3), r
        integer :: lo3(3), hi3(3), j, k, row
        near = .true.
        lo3 = cell_index(mesh, p - r)
        hi3 = cell_index(mesh, p + r)
        do k = lo3(3), hi3(3)
            do j = lo3(2), hi3(2)
                row = mesh%nc(1)*((j - 1) + mesh%nc(2)*(k - 1))
                if (mesh%first(row + hi3(1) + 1) > mesh%first(row + lo3(1))) return
            end do
        end do
        near = .false.
    end function mesh_near

    !> Closest point q of the mesh within the distance r of p, and its
    !> triangle t (0: none).
    pure subroutine mesh_nearest(mesh, p, r, q, t)
        type(edge_mesh_t), intent(in) :: mesh
        real(dp), intent(in) :: p(3), r
        real(dp), intent(out) :: q(3)
        integer, intent(out) :: t
        integer :: lo3(3), hi3(3), i, j, k, cell, m
        real(dp) :: best, c(3)
        q = p
        t = 0
        best = r**2
        lo3 = cell_index(mesh, p - r)
        hi3 = cell_index(mesh, p + r)
        do k = lo3(3), hi3(3)
            do j = lo3(2), hi3(2)
                do i = lo3(1), hi3(1)
                    cell = i + mesh%nc(1)*((j - 1) + mesh%nc(2)*(k - 1))
                    do m = mesh%first(cell), mesh%first(cell + 1) - 1
                        ! the plane is the cheaper bound
                        if (dot_product(p - mesh%v(:, 1, mesh%items(m)), &
                            mesh%normal(:, mesh%items(m)))**2 > best) cycle
                        c = closest_point(mesh%v(:, :, mesh%items(m)), p)
                        if (dot_product(p - c, p - c) >= best) cycle
                        best = dot_product(p - c, p - c)
                        q = c
                        t = mesh%items(m)
                    end do
                end do
            end do
        end do
    end subroutine mesh_nearest

    ! Closest point of a triangle: the foot of the perpendicular if it lies
    ! inside, else the closest point of the edges.
    pure function closest_point(v, p) result(c)
        real(dp), intent(in) :: v(3, 3), p(3)
        real(dp) :: c(3), e1(3), e2(3), d(3), a11, a12, a22, b1, b2, det, s, t, best, q(3), e(3)
        integer :: k
        e1 = v(:, 2) - v(:, 1)
        e2 = v(:, 3) - v(:, 1)
        d = p - v(:, 1)
        a11 = dot_product(e1, e1); a12 = dot_product(e1, e2); a22 = dot_product(e2, e2)
        b1 = dot_product(d, e1); b2 = dot_product(d, e2)
        det = a11*a22 - a12**2
        if (det > 0) then
            s = (a22*b1 - a12*b2)/det
            t = (a11*b2 - a12*b1)/det
            c = v(:, 1) + s*e1 + t*e2
            if (s >= 0 .and. t >= 0 .and. s + t <= 1) return
        end if
        best = huge(1.0_dp)
        do k = 1, 3
            e = v(:, mod(k, 3) + 1) - v(:, k)
            s = dot_product(p - v(:, k), e)/max(dot_product(e, e), tiny(1.0_dp))
            q = v(:, k) + min(max(s, 0.0_dp), 1.0_dp)*e
            if (dot_product(p - q, p - q) < best) then
                best = dot_product(p - q, p - q)
                c = q
            end if
        end do
    end function closest_point

    pure subroutine piece_hit(mesh, p0, p1, f, t, closed_only)
        type(edge_mesh_t), intent(in) :: mesh
        real(dp), intent(in) :: p0(3), p1(3)
        real(dp), intent(out) :: f
        integer, intent(out) :: t
        logical, intent(in), optional :: closed_only
        integer :: lo3(3), hi3(3), i, j, k, cell, m, tt
        real(dp) :: ft, d0, d1
        f = 2
        t = 0
        if (any(max(p0, p1) < mesh%lo) .or. any(min(p0, p1) > mesh%lo + mesh%nc*mesh%h)) &
            return
        lo3 = cell_index(mesh, min(p0, p1))
        hi3 = cell_index(mesh, max(p0, p1))
        do k = lo3(3), hi3(3)
            do j = lo3(2), hi3(2)
                do i = lo3(1), hi3(1)
                    cell = i + mesh%nc(1)*((j - 1) + mesh%nc(2)*(k - 1))
                    do m = mesh%first(cell), mesh%first(cell + 1) - 1
                        tt = mesh%items(m)
                        if (present(closed_only)) then
                            if (closed_only .and. mesh%tag_open(mesh%tag(tt))) cycle
                        end if
                        ! Most triangles of a cell lie beside the segment.
                        d0 = dot_product(mesh%plane(:3, tt), p0) - mesh%plane(4, tt)
                        d1 = dot_product(mesh%plane(:3, tt), p1) - mesh%plane(4, tt)
                        if (min(d0, d1) > mesh%margin .or. max(d0, d1) < -mesh%margin) cycle
                        call hit_triangle(mesh%v(:, :, tt), p0, p1, ft)
                        if (ft < f) then
                            f = ft
                            t = tt
                        end if
                    end do
                end do
            end do
        end do
        if (t == 0) f = 2
    end subroutine piece_hit

    pure subroutine hit_triangle(v, p0, p1, f)
        real(dp), intent(in) :: v(3, 3), p0(3), p1(3)
        real(dp), intent(out) :: f
        real(dp) :: e1(3), e2(3), d(3), pv(3), tv(3), qv(3), det, u, w
        f = 2
        e1 = v(:, 2) - v(:, 1)
        e2 = v(:, 3) - v(:, 1)
        d = p1 - p0
        pv = cross(d, e2)
        det = dot_product(e1, pv)
        if (abs(det) <= 1e-300_dp) return
        tv = p0 - v(:, 1)
        u = dot_product(tv, pv)/det
        if (u < 0 .or. u > 1) return
        qv = cross(tv, e1)
        w = dot_product(d, qv)/det
        if (w < 0 .or. u + w > 1) return
        u = dot_product(e2, qv)/det
        if (u >= 0 .and. u <= 1) f = u
    end subroutine hit_triangle

    !> Inside the closed surfaces (tags not marked open): odd number of
    !> their crossings by a ray to beyond the bounding box along a fixed
    !> skew direction. For a shell: outside the walls (even number), and
    !> enclosed by them, that is, each of eight rays at multiples of 45 deg
    !> from the R direction in the poloidal plane through p, tilted by 0.1
    !> rad toroidally so that they do not run along seams in that plane and
    !> cut at the z axis, meets a wall.
    pure logical function mesh_inside(mesh, p) result(inside)
        type(edge_mesh_t), intent(in) :: mesh
        real(dp), intent(in) :: p(3)
        real(dp) :: er(3), ep(3), d(3), size, f, a, s
        integer :: t, k
        inside = .false.
        if (any(p < mesh%lo) .or. any(p > mesh%lo + mesh%nc*mesh%h)) return
        if (.not. mesh%shell) then
            inside = odd_crossings(mesh, p)
            return
        end if
        if (odd_crossings(mesh, p)) return
        size = 2*norm2(mesh%nc*mesh%h)
        er = [p(1), p(2), 0.0_dp]/max(hypot(p(1), p(2)), tiny(1.0_dp))
        ep = [-er(2), er(1), 0.0_dp]
        do k = 0, 7
            a = k*pi/4
            d = (cos(a)*er + sin(a)*[0.0_dp, 0.0_dp, 1.0_dp] + 0.1_dp*ep)/sqrt(1.01_dp)
            s = size
            if (cos(a) < -1e-12_dp) s = min(s, hypot(p(1), p(2))/abs(cos(a)))
            call mesh_segment_hit(mesh, p, p + s*d, f, t, .true.)
            if (t == 0) return
        end do
        inside = .true.
    end function mesh_inside

    pure logical function odd_crossings(mesh, p) result(inside)
        type(edge_mesh_t), intent(in) :: mesh
        real(dp), intent(in) :: p(3)
        real(dp) :: d(3), q(3), f, e
        integer :: t, n
        d = [0.5741_dp, 0.3213_dp, 0.7531_dp]
        d = d/norm2(d)*2*norm2(mesh%nc*mesh%h)
        q = p
        n = 0
        e = 1e-9_dp*norm2(mesh%nc*mesh%h)
        do
            call mesh_segment_hit(mesh, q, p + d, f, t, .true.)
            if (t == 0) exit
            n = n + 1
            q = q + (f*norm2(p + d - q) + e)*(p + d - q)/norm2(p + d - q)
        end do
        inside = mod(n, 2) == 1
    end function odd_crossings

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function cross
end module milca_edge_targets
