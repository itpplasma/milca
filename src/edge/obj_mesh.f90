!> Wavefront OBJ surfaces as refined target strips (docs/edge-divertor.md).
!>
!> The surfaces are solid walls (mesh%shell): sheets of finite thickness,
!> each a closed surface, around the plasma. Reads the vertex lines
!> `v x y z` [m] and face lines `f i j k ...` (1-based vertex indices,
!> `i/t/n` forms allowed, polygons fanned from their first corner). Every
!> triangle is bisected at its longest edge until no edge exceeds ds, and
!> every piece is one strip whose (R, Z, phi) is its centroid.
module milca_edge_obj_mesh
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_targets, only: edge_mesh_t, mesh_add_triangles
    implicit none
    private
    public :: mesh_add_obj

contains

    subroutine mesh_add_obj(mesh, tag, path, ds, status)
        type(edge_mesh_t), intent(inout) :: mesh
        integer, intent(in) :: tag
        character(*), intent(in) :: path
        real(dp), intent(in) :: ds
        integer, intent(out) :: status
        real(dp), allocatable :: v(:, :), tri(:, :, :), rz(:, :), ph(:)
        integer, allocatable :: f(:, :), strip(:)
        real(dp) :: c(3)
        integer :: nt, t, k, pass
        call read_obj(path, v, f, status)
        if (status /= 0) return
        do pass = 1, 2
            nt = 0
            do t = 1, size(f, 2)
                call split(v(:, f(:, t)))
            end do
            if (pass == 1) allocate (tri(3, 3, nt))
        end do
        allocate (strip(nt), rz(2, nt), ph(nt))
        do k = 1, nt
            c = sum(tri(:, :, k), dim=2)/3
            rz(:, k) = [hypot(c(1), c(2)), c(3)]
            ph(k) = atan2(c(2), c(1))
            strip(k) = mesh%nstrip + k
        end do
        call mesh_add_triangles(mesh, tag, tri, strip)
        mesh%shell = .true.
        mesh%s_lo = [mesh%s_lo, [(0.0_dp, k=1, nt)]]
        mesh%s_hi = [mesh%s_hi, [(0.0_dp, k=1, nt)]]
        mesh%strip_tag = [mesh%strip_tag, [(tag, k=1, nt)]]
        mesh%strip_rz = reshape([reshape(mesh%strip_rz, [2*mesh%nstrip]), &
            reshape(rz, [2*nt])], [2, mesh%nstrip + nt])
        mesh%strip_area = [mesh%strip_area, [(0.0_dp, k=1, nt)]]
        mesh%strip_phi = [mesh%strip_phi, ph]
        mesh%nstrip = mesh%nstrip + nt
    contains
        ! Bisect the longest edge until all edges are at most ds; corner
        ! order, and so the normal, is kept.
        recursive subroutine split(p)
            real(dp), intent(in) :: p(3, 3)
            real(dp) :: e(3), m(3)
            integer :: i, j, k
            e = [norm2(p(:, 2) - p(:, 1)), norm2(p(:, 3) - p(:, 2)), norm2(p(:, 1) - p(:, 3))]
            if (maxval(e) <= ds) then
                nt = nt + 1
                if (pass == 2) tri(:, :, nt) = p
                return
            end if
            i = maxloc(e, dim=1)
            j = mod(i, 3) + 1
            k = mod(j, 3) + 1
            m = (p(:, i) + p(:, j))/2
            call split(reshape([p(:, i), m, p(:, k)], [3, 3]))
            call split(reshape([m, p(:, j), p(:, k)], [3, 3]))
        end subroutine split
    end subroutine mesh_add_obj

    !> Vertices v(3, nv) and triangles f(3, nf) of an OBJ file.
    subroutine read_obj(path, v, f, status)
        character(*), intent(in) :: path
        real(dp), allocatable, intent(out) :: v(:, :)
        integer, allocatable, intent(out) :: f(:, :)
        integer, intent(out) :: status
        character(len=4096) :: line
        integer :: unit, ios, nv, nf, pass, idx(64), n, k
        real(dp) :: x(3)
        status = 1
        open (newunit=unit, file=path, status='old', action='read', iostat=ios)
        if (ios /= 0) return
        do pass = 1, 2
            nv = 0
            nf = 0
            rewind (unit)
            do
                read (unit, '(a)', iostat=ios) line
                if (ios /= 0) exit
                line = adjustl(line)
                if (line(1:2) == 'v ') then
                    nv = nv + 1
                    if (pass == 2) then
                        read (line(3:), *, iostat=ios) x
                        if (ios /= 0) return
                        v(:, nv) = x
                    end if
                else if (line(1:2) == 'f ') then
                    call face_indices(line(3:), idx, n)
                    if (n < 3) return
                    if (pass == 2) then
                        do k = 2, n - 1
                            f(:, nf + k - 1) = [idx(1), idx(k), idx(k + 1)]
                        end do
                    end if
                    nf = nf + n - 2
                end if
            end do
            if (pass == 1) allocate (v(3, nv), f(3, nf))
        end do
        close (unit)
        if (nf == 0 .or. any(f < 1) .or. any(f > nv)) return
        status = 0
    end subroutine read_obj

    !> Vertex indices of a face line `i[/t[/n]] ...`.
    subroutine face_indices(s, idx, n)
        character(*), intent(in) :: s
        integer, intent(out) :: idx(:), n
        integer :: p, q, r, ios
        n = 0
        p = 1
        do while (p <= len_trim(s) .and. n < size(idx))
            do while (p <= len_trim(s) .and. s(p:p) == ' ')
                p = p + 1
            end do
            if (p > len_trim(s)) exit
            q = index(s(p:), ' ')
            q = merge(len_trim(s), p + q - 2, q == 0)
            r = index(s(p:q), '/')
            if (r > 0) q = p + r - 2
            n = n + 1
            read (s(p:q), *, iostat=ios) idx(n)
            if (ios /= 0) then
                n = 0
                return
            end if
            q = index(s(p:), ' ')
            p = merge(len_trim(s) + 1, p + q, q == 0)
        end do
    end subroutine face_indices
end module milca_edge_obj_mesh
