module milca_coils_3d
    !! K-C1: closed 3D polyline coils, closed-form straight-segment Biot-Savart
    !! field and vector potential, and projection of the field onto toroidal Fourier modes in the
    !! meridional plane.
    !!
    !! Conventions. Lengths in m, currents in A, field in T. Coil points are
    !! Cartesian (x, y, z) with z up and phi = atan2(y, x), so (R, phi, Z) is
    !! right handed. Each polyline is a closed loop: the last point connects
    !! back to the first (a duplicated closing point is dropped on input).
    !! The current flows from point i to point i+1.
    !!
    !! Fourier convention (two-sided):
    !!     B(R, phi, Z) = sum_n bn(n; R, Z) exp(i n phi),
    !!     bn(n)        = (1/Nphi) sum_j B(R, phi_j, Z) exp(-i n phi_j),
    !! with B_{-n} = conjg(B_n). The physical n-th harmonic has peak
    !! amplitude 2 |B_n| for n > 0. Components are cylindrical (R, phi, Z).
    !! The DFT aliases n -> n + k Nphi; the error is exp(-Nphi d / R) with d
    !! the distance to the nearest coil.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_island_leaves, only: segment_geometry, segment_field, segment_potential, &
        segment_geometry_jvp, segment_field_jvp, segment_field_hessian, &
        segment_potential_hessian, segment_field_outer, segment_field_outer_jvp, &
        segment_field_hessian_outer, segment_pullback, segment_pullback_outer
    implicit none
    private

    real(dp), parameter, public :: coil_mu0 = 4.0e-7_dp*3.14159265358979323846_dp
    real(dp), parameter :: pi = 3.14159265358979323846_dp
    integer, parameter, public :: coil_name_len = 32
    integer, parameter, public :: segment_on = 0, segment_outer = 1, segment_inner = 2

    type, public :: coil_set_t
        integer :: ncoil = 0
        integer :: nseg = 0
        integer, allocatable :: first(:)  ! segments of coil k: first(k):first(k+1)-1
        real(dp), allocatable :: a(:, :)        ! segment start (3, nseg)
        real(dp), allocatable :: l(:, :)        ! segment vector end - start (3, nseg)
        character(len=coil_name_len), allocatable :: name(:)
    end type

    public :: coil_set_from_polylines, coil_set_read, coil_set_rotated_copy
    public :: coil_read_currents
    public :: coil_set_b_cart, coil_set_modes, coil_synthesis, segment_b
    public :: coil_set_b_jacobian, segment_b_jacobian, coil_set_b_pullback
    public :: coil_set_a_jacobian, segment_a_jacobian
    public :: coil_set_a_cart, segment_a, segment_region

contains

    pure integer function segment_region(r1, l) result(region)
        !! Where p = a + r1 lies for the segment a -> a + l, r2 = r1 - l:
        !! segment_on on the segment, where its field is singular;
        !! segment_outer outside the ball over the segment (r1.r2 >= 0),
        !! where the *_outer leaves hold the field without cancellation;
        !! segment_inner inside it, where segment_field and
        !! segment_field_hessian do.
        real(dp), intent(in) :: r1(3), l(3)
        real(dp) :: c(3), c2, len2, n1, n2, t1, t2
        call segment_geometry(r1(1), r1(2), r1(3), l(1), l(2), l(3), &
            c(1), c(2), c(3), c2, len2, n1, n2, t1, t2)
        if (n1 <= 0.0_dp .or. n2 <= 0.0_dp) then
            region = segment_on
        else if (dot_product(r1, r1 - l) >= 0.0_dp) then
            region = segment_outer
        else if (c2 <= 1.0e-24_dp*len2*len2) then
            region = segment_on
        else
            region = segment_inner
        end if
    end function

    pure function segment_b(a, l, p) result(b)
        !! Field in T per ampere of the straight segment a -> a + l at p:
        !! B = mu0/(4 pi) (l x r1)/|l x r1|^2 (l.r1/|r1| - l.r2/|r2|)
        !!   = mu0/(4 pi) (l x r1) (|r1| + |r2|)/(|r1| |r2| (|r1| |r2| + r1.r2)),
        !! the second form outside the ball over the segment (segment_region).
        real(dp), intent(in) :: a(3), l(3), p(3)
        real(dp) :: b(3)
        real(dp) :: r1(3), c(3), c2, len2, n1, n2, t1, t2

        r1 = p - a
        select case (segment_region(r1, l))
        case (segment_outer)
            call segment_field_outer(r1(1), r1(2), r1(3), l(1), l(2), l(3), b(1), b(2), b(3))
        case (segment_inner)
            call segment_geometry(r1(1), r1(2), r1(3), l(1), l(2), l(3), &
                c(1), c(2), c(3), c2, len2, n1, n2, t1, t2)
            call segment_field(c(1), c(2), c(3), c2, n1, n2, t1, t2, b(1), b(2), b(3))
        case default
            b = 0 ! on the segment: singular
            return
        end select
        b = coil_mu0/(4*pi)*b
    end function

    pure subroutine segment_b_jacobian(a, l, p, b, jac, hess)
        !! segment_b at p and jac(c, i) = dB_c/dp_i (T/m per ampere), the
        !! generated tangents of the geometry and field leaves along e_i;
        !! with hess(c, i, k) = d2B_c/dp_i dp_k (T/m^2 per ampere) from the
        !! generated second-order leaf.
        real(dp), intent(in) :: a(3), l(3), p(3)
        real(dp), intent(out) :: b(3), jac(3, 3)
        real(dp), intent(out), optional :: hess(3, 3, 3)
        real(dp), parameter :: e(3, 3) = reshape([1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
        real(dp) :: r1(3), c(3), c2, len2, n1, n2, t1, t2
        real(dp), dimension(3) :: dcx, dcy, dcz, dc2, dlen2, dn1, dn2, dt1, dt2
        integer :: region

        r1 = p - a
        region = segment_region(r1, l)
        if (region == segment_on) then
            b = 0; jac = 0 ! as in segment_b
            if (present(hess)) hess = 0
            return
        end if
        if (present(hess)) then
            call field_hessian(r1, l, region == segment_outer, b, jac, hess)
            b = coil_mu0/(4*pi)*b
            jac = coil_mu0/(4*pi)*jac
            hess = coil_mu0/(4*pi)*hess
            return
        end if
        if (region == segment_outer) then
            call segment_field_outer(r1(1), r1(2), r1(3), l(1), l(2), l(3), b(1), b(2), b(3))
            call segment_field_outer_jvp(r1(1), r1(2), r1(3), l(1), l(2), l(3), e(1, :), &
                e(2, :), e(3, :), 0.0_dp, 0.0_dp, 0.0_dp, jac(1, :), jac(2, :), jac(3, :))
        else
            call segment_geometry(r1(1), r1(2), r1(3), l(1), l(2), l(3), &
                c(1), c(2), c(3), c2, len2, n1, n2, t1, t2)
            call segment_field(c(1), c(2), c(3), c2, n1, n2, t1, t2, b(1), b(2), b(3))
            call segment_geometry_jvp(r1(1), r1(2), r1(3), l(1), l(2), l(3), e(1, :), &
                e(2, :), e(3, :), 0.0_dp, 0.0_dp, 0.0_dp, dcx, dcy, dcz, dc2, dlen2, dn1, &
                dn2, dt1, dt2)
            call segment_field_jvp(c(1), c(2), c(3), c2, n1, n2, t1, t2, dcx, dcy, dcz, &
                dc2, dn1, dn2, dt1, dt2, jac(1, :), jac(2, :), jac(3, :))
        end if
        b = coil_mu0/(4*pi)*b
        jac = coil_mu0/(4*pi)*jac
    end subroutine

    pure subroutine field_hessian(r, l, outer, b, jac, hess)
        real(dp), intent(in) :: r(3), l(3)
        logical, intent(in) :: outer
        real(dp), intent(out) :: b(3), jac(3, 3), hess(3, 3, 3)
        real(dp) :: h(6, 3)
        if (outer) then
            call segment_field_hessian_outer(r(1), r(2), r(3), l(1), l(2), l(3), b(1), &
                b(2), b(3), jac(1, 1), jac(1, 2), jac(1, 3), jac(2, 1), jac(2, 2), &
                jac(2, 3), jac(3, 1), jac(3, 2), jac(3, 3), h(1, 1), h(2, 1), h(3, 1), &
                h(4, 1), h(5, 1), h(6, 1), h(1, 2), h(2, 2), h(3, 2), h(4, 2), h(5, 2), &
                h(6, 2), h(1, 3), h(2, 3), h(3, 3), h(4, 3), h(5, 3), h(6, 3))
        else
            call segment_field_hessian(r(1), r(2), r(3), l(1), l(2), l(3), b(1), b(2), &
                b(3), jac(1, 1), jac(1, 2), jac(1, 3), jac(2, 1), jac(2, 2), jac(2, 3), &
                jac(3, 1), jac(3, 2), jac(3, 3), h(1, 1), h(2, 1), h(3, 1), h(4, 1), &
                h(5, 1), h(6, 1), h(1, 2), h(2, 2), h(3, 2), h(4, 2), h(5, 2), h(6, 2), &
                h(1, 3), h(2, 3), h(3, 3), h(4, 3), h(5, 3), h(6, 3))
        end if
        hess = unpack_pairs(h)
    end subroutine

    pure function unpack_pairs(h) result(hess)
        ! h(xx, xy, xz, yy, yz, zz; c) to the symmetric hess(c, i, k)
        real(dp), intent(in) :: h(:, :)
        real(dp) :: hess(size(h, 2), 3, 3)
        integer, parameter :: pair(3, 3) = reshape([1, 2, 3, 2, 4, 5, 3, 5, 6], [3, 3])
        integer :: i, k
        do k = 1, 3
            do i = 1, 3
                hess(:, i, k) = h(pair(i, k), :)
            end do
        end do
    end function

    pure subroutine segment_a_jacobian(a, l, p, av, jac, hess)
        !! segment_a at p, jac(c, i) = dA_c/dp_i and optionally
        !! hess(c, i, k) = d2A_c/dp_i dp_k, from the generated derivatives of
        !! the potential coefficient (A is along l).
        real(dp), intent(in) :: a(3), l(3), p(3)
        real(dp), intent(out) :: av(3), jac(3, 3)
        real(dp), intent(out), optional :: hess(3, 3, 3)
        real(dp) :: r1(3), len, f, g(3), h(6, 1), e(3), hs(1, 3, 3)
        integer :: i
        r1 = p - a
        len = norm2(l)
        if (norm2(r1) + norm2(r1 - l) - len <= 1.0e-12_dp*len) then
            av = 0; jac = 0 ! on the segment, as in segment_a
            if (present(hess)) hess = 0
            return
        end if
        call segment_potential_hessian(r1(1), r1(2), r1(3), l(1), l(2), l(3), f, &
            g(1), g(2), g(3), h(1, 1), h(2, 1), h(3, 1), h(4, 1), h(5, 1), h(6, 1))
        e = coil_mu0/(4*pi)*l/len
        av = e*f
        do i = 1, 3
            jac(:, i) = e*g(i)
        end do
        if (.not. present(hess)) return
        hs = unpack_pairs(h)
        do i = 1, 3
            hess(i, :, :) = e(i)*hs(1, :, :)
        end do
    end subroutine

    pure function segment_a(a, l, p) result(av)
        !! Vector potential in T m per ampere of the segment a -> a + l at p
        !! (Coulomb gauge of the closed loop): A = mu0/(4 pi) lh
        !! ln((|r1| + |r2| + L)/(|r1| + |r2| - L)), curl A of a closed polyline
        !! is the sum of segment_b.
        real(dp), intent(in) :: a(3), l(3), p(3)
        real(dp) :: av(3)
        real(dp) :: r1(3), n1, n2, len, f

        r1 = p - a
        len = norm2(l)
        n1 = norm2(r1)
        n2 = norm2(r1 - l)
        if (n1 + n2 - len <= 1.0e-12_dp*len) then
            av = 0 ! on the segment: singular
            return
        end if
        call segment_potential(n1, n2, len, f)
        av = coil_mu0/(4*pi)*l/len*f
    end function

    subroutine coil_set_from_polylines(set, npts, pts, names, status)
        !! pts(3, sum(npts)) holds the coils one after another.
        type(coil_set_t), intent(out) :: set
        integer, intent(in) :: npts(:)
        real(dp), intent(in) :: pts(:, :)
        character(len=*), intent(in), optional :: names(:)
        integer, intent(out) :: status
        integer :: k, i, n, off, iseg, nclosed

        status = 1
        if (size(pts, 1) /= 3 .or. sum(npts) /= size(pts, 2) .or. any(npts < 3)) return
        set%ncoil = size(npts)
        allocate (set%first(set%ncoil + 1), set%name(set%ncoil))
        set%name = ''
        if (present(names)) then
            if (size(names) /= set%ncoil) return
            set%name = names
        end if
        ! drop a duplicated closing point; count segments
        nclosed = 0
        off = 0
        do k = 1, set%ncoil
            n = npts(k)
            if (norm2(pts(:, off + 1) - pts(:, off + n)) <= 0.0_dp) n = n - 1
            nclosed = nclosed + n
            off = off + npts(k)
        end do
        set%nseg = nclosed
        allocate (set%a(3, nclosed), set%l(3, nclosed))
        iseg = 0
        off = 0
        do k = 1, set%ncoil
            n = npts(k)
            if (norm2(pts(:, off + 1) - pts(:, off + n)) <= 0.0_dp) n = n - 1
            set%first(k) = iseg + 1
            do i = 1, n
                iseg = iseg + 1
                set%a(:, iseg) = pts(:, off + i)
                if (i < n) then
                    set%l(:, iseg) = pts(:, off + i + 1) - pts(:, off + i)
                else
                    set%l(:, iseg) = pts(:, off + 1) - pts(:, off + n)
                end if
                if (norm2(set%l(:, iseg)) <= 0.0_dp) return
            end do
            off = off + npts(k)
        end do
        set%first(set%ncoil + 1) = iseg + 1
        status = 0
    end subroutine

    subroutine coil_set_read(set, path, status)
        !! Neutral coil table: "ncoil"; then per coil "name npts" followed by
        !! npts lines "x y z" in m. Lines starting with '#' are comments.
        type(coil_set_t), intent(out) :: set
        character(len=*), intent(in) :: path
        integer, intent(out) :: status
        integer :: unit, ios, k, i, ncoil, total
        integer, allocatable :: npts(:)
        real(dp), allocatable :: pts(:, :)
        character(len=coil_name_len), allocatable :: names(:)
        character(len=256) :: line

        status = 1
        open (newunit=unit, file=path, status='old', action='read', iostat=ios)
        if (ios /= 0) return
        call next_data_line(unit, line, ios)
        if (ios /= 0) return
        read (line, *, iostat=ios) ncoil
        if (ios /= 0 .or. ncoil < 1) return
        allocate (npts(ncoil), names(ncoil), pts(3, 0))
        total = 0
        do k = 1, ncoil
            call next_data_line(unit, line, ios)
            if (ios /= 0) return
            read (line, *, iostat=ios) names(k), npts(k)
            if (ios /= 0 .or. npts(k) < 3) return
            call grow(pts, total + npts(k))
            do i = 1, npts(k)
                call next_data_line(unit, line, ios)
                if (ios /= 0) return
                read (line, *, iostat=ios) pts(:, total + i)
                if (ios /= 0) return
            end do
            total = total + npts(k)
        end do
        close (unit)
        call coil_set_from_polylines(set, npts, pts(:, 1:total), names, status)
    contains
        subroutine grow(x, n)
            real(dp), allocatable, intent(inout) :: x(:, :)
            integer, intent(in) :: n
            real(dp), allocatable :: tmp(:, :)
            allocate (tmp(3, n))
            tmp(:, 1:size(x, 2)) = x
            call move_alloc(tmp, x)
        end subroutine
    end subroutine

    subroutine next_data_line(unit, line, ios)
        integer, intent(in) :: unit
        character(len=*), intent(out) :: line
        integer, intent(out) :: ios
        do
            read (unit, '(a)', iostat=ios) line
            if (ios /= 0) return
            if (len_trim(line) > 0 .and. line(1:1) /= '#') return
        end do
    end subroutine

    subroutine coil_read_currents(path, ncoil, currents, status)
        !! One current in A per coil, in coil-table order ('#' comments allowed).
        character(len=*), intent(in) :: path
        integer, intent(in) :: ncoil
        real(dp), intent(out) :: currents(ncoil)
        integer, intent(out) :: status
        integer :: unit, ios
        character(len=4096) :: line
        status = 1
        open (newunit=unit, file=path, status='old', action='read', iostat=ios)
        if (ios /= 0) return
        call next_data_line(unit, line, ios)
        if (ios == 0) read (line, *, iostat=ios) currents
        close (unit)
        if (ios == 0) status = 0
    end subroutine

    subroutine coil_set_rotated_copy(src, k, angle, dst, status)
        !! Coil k of src rotated about the z axis by angle (rad), as a 1-coil set.
        type(coil_set_t), intent(in) :: src
        integer, intent(in) :: k
        real(dp), intent(in) :: angle
        type(coil_set_t), intent(out) :: dst
        integer, intent(out) :: status
        real(dp), allocatable :: pts(:, :)
        integer :: n, i, s
        n = src%first(k + 1) - src%first(k)
        allocate (pts(3, n))
        do i = 1, n
            s = src%first(k) + i - 1
            pts(:, i) = [cos(angle)*src%a(1, s) - sin(angle)*src%a(2, s), &
                         sin(angle)*src%a(1, s) + cos(angle)*src%a(2, s), src%a(3, s)]
        end do
        call coil_set_from_polylines(dst, [n], pts, status=status)
    end subroutine

    subroutine coil_set_b_cart(set, weights, p, b)
        !! Direct 3D Biot-Savart field (T) of the weighted coils (A) at p (m).
        type(coil_set_t), intent(in) :: set
        real(dp), intent(in) :: weights(:), p(3)
        real(dp), intent(out) :: b(3)
        integer :: k, s
        b = 0
        do k = 1, set%ncoil
            if (abs(weights(k)) <= 0.0_dp) cycle
            do s = set%first(k), set%first(k + 1) - 1
                b = b + weights(k)*segment_b(set%a(:, s), set%l(:, s), p)
            end do
        end do
    end subroutine

    subroutine coil_set_b_jacobian(set, weights, p, b, jac, hess)
        !! coil_set_b_cart at p, its exact gradient jac(c, i) = dB_c/dp_i (T/m)
        !! and optionally hess(c, i, k) = d2B_c/dp_i dp_k (T/m^2).
        type(coil_set_t), intent(in) :: set
        real(dp), intent(in) :: weights(:), p(3)
        real(dp), intent(out) :: b(3), jac(3, 3)
        real(dp), intent(out), optional :: hess(3, 3, 3)
        real(dp) :: bs(3), js(3, 3), hs(3, 3, 3)
        integer :: k, s
        b = 0; jac = 0
        if (present(hess)) hess = 0
        do k = 1, set%ncoil
            if (abs(weights(k)) <= 0.0_dp) cycle
            do s = set%first(k), set%first(k + 1) - 1
                if (present(hess)) then
                    call segment_b_jacobian(set%a(:, s), set%l(:, s), p, bs, js, hs)
                    hess = hess + weights(k)*hs
                else
                    call segment_b_jacobian(set%a(:, s), set%l(:, s), p, bs, js)
                end if
                b = b + weights(k)*bs
                jac = jac + weights(k)*js
            end do
        end do
    end subroutine

    subroutine coil_set_b_pullback(set, weights, p, a, m, current, points)
        !! Derivatives of S = sum_k a(:, k).B(p_k) + m(c, i, k) dB_c/dp_i(p_k), B the field
        !! of coil_set_b_cart, in the coil currents (weights) and in the polyline points
        !! (the starts set%a of the segments).
        type(coil_set_t), intent(in) :: set
        real(dp), intent(in) :: weights(:), p(:, :), a(:, :), m(:, :, :)
        real(dp), intent(out) :: current(:), points(:, :)
        real(dp) :: r(3), b(3), jac(3, 3), gr(3), gl(3), l(3)
        integer :: i, k, s, next
        current = 0; points = 0
        !$omp parallel do default(shared) schedule(static) &
        !$omp private(i, k, s, next, r, b, jac, gr, gl, l) reduction(+: current, points)
        do i = 1, size(p, 2)
            do k = 1, set%ncoil
                do s = set%first(k), set%first(k + 1) - 1
                    l = set%l(:, s)
                    r = p(:, i) - set%a(:, s)
                    call segment_b_jacobian(set%a(:, s), l, p(:, i), b, jac)
                    current(k) = current(k) + dot_product(a(:, i), b) + sum(m(:, :, i)*jac)
                    select case (segment_region(r, l))
                    case (segment_outer)
                        call segment_pullback_outer(r(1), r(2), r(3), l(1), l(2), l(3), a(1, i), &
                            a(2, i), a(3, i), m(1, 1, i), m(1, 2, i), m(1, 3, i), m(2, 1, i), &
                            m(2, 2, i), m(2, 3, i), m(3, 1, i), m(3, 2, i), m(3, 3, i), gr(1), &
                            gr(2), gr(3), gl(1), gl(2), gl(3))
                    case (segment_inner)
                        call segment_pullback(r(1), r(2), r(3), l(1), l(2), l(3), a(1, i), &
                            a(2, i), a(3, i), m(1, 1, i), m(1, 2, i), m(1, 3, i), m(2, 1, i), &
                            m(2, 2, i), m(2, 3, i), m(3, 1, i), m(3, 2, i), m(3, 3, i), gr(1), &
                            gr(2), gr(3), gl(1), gl(2), gl(3))
                    case default
                        cycle ! on the segment: singular, as in segment_b
                    end select
                    ! The start moves r and l by -1, the end moves l by +1.
                    next = s + 1
                    if (next == set%first(k + 1)) next = set%first(k)
                    points(:, s) = points(:, s) - weights(k)*coil_mu0/(4*pi)*(gr + gl)
                    points(:, next) = points(:, next) + weights(k)*coil_mu0/(4*pi)*gl
                end do
            end do
        end do
        !$omp end parallel do
    end subroutine

    subroutine coil_set_a_jacobian(set, weights, p, av, jac, hess)
        !! coil_set_a_cart at p, jac(c, i) = dA_c/dp_i (T) and optionally
        !! hess(c, i, k) = d2A_c/dp_i dp_k (T/m).
        type(coil_set_t), intent(in) :: set
        real(dp), intent(in) :: weights(:), p(3)
        real(dp), intent(out) :: av(3), jac(3, 3)
        real(dp), intent(out), optional :: hess(3, 3, 3)
        real(dp) :: as(3), js(3, 3), hs(3, 3, 3)
        integer :: k, s
        av = 0; jac = 0
        if (present(hess)) hess = 0
        do k = 1, set%ncoil
            if (abs(weights(k)) <= 0.0_dp) cycle
            do s = set%first(k), set%first(k + 1) - 1
                if (present(hess)) then
                    call segment_a_jacobian(set%a(:, s), set%l(:, s), p, as, js, hs)
                    hess = hess + weights(k)*hs
                else
                    call segment_a_jacobian(set%a(:, s), set%l(:, s), p, as, js)
                end if
                av = av + weights(k)*as
                jac = jac + weights(k)*js
            end do
        end do
    end subroutine

    subroutine coil_set_a_cart(set, weights, p, av)
        !! Direct 3D vector potential (T m) of the weighted coils (A) at p (m).
        type(coil_set_t), intent(in) :: set
        real(dp), intent(in) :: weights(:), p(3)
        real(dp), intent(out) :: av(3)
        integer :: k, s
        av = 0
        do k = 1, set%ncoil
            if (abs(weights(k)) <= 0.0_dp) cycle
            do s = set%first(k), set%first(k + 1) - 1
                av = av + weights(k)*segment_a(set%a(:, s), set%l(:, s), p)
            end do
        end do
    end subroutine

    subroutine coil_set_modes(set, weights, rz, nphi, modes, bn, status)
        !! Toroidal Fourier components bn(c, im, ip) of the cylindrical field
        !! components c = (R, phi, Z) at the meridional points rz(:, ip) = (R, Z).
        !! Every point is independent, so the result does not depend on the
        !! number of OpenMP threads.
        type(coil_set_t), intent(in) :: set
        real(dp), intent(in) :: weights(:), rz(:, :)
        integer, intent(in) :: nphi, modes(:)
        complex(dp), intent(out) :: bn(:, :, :)
        integer, intent(out) :: status
        real(dp), allocatable :: cp(:), sp(:)
        complex(dp), allocatable :: ph(:, :)
        integer, allocatable :: act(:)
        integer :: j, im, ip, nm, nact, k
        real(dp) :: bc(3), p(3), r, z, bcyl(3), arg
        complex(dp) :: acc(3, size(modes))

        status = 1
        nm = size(modes)
        if (size(weights) /= set%ncoil .or. size(rz, 1) /= 2 .or. nphi < 2) return
        if (any(shape(bn) /= [3, nm, size(rz, 2)])) return
        allocate (cp(nphi), sp(nphi), ph(nphi, nm))
        do j = 1, nphi
            cp(j) = cos(2*pi*(j - 1)/nphi)
            sp(j) = sin(2*pi*(j - 1)/nphi)
        end do
        do im = 1, nm
            do j = 1, nphi
            arg = 2*pi*real(mod(int(modes(im), 8)*int(j - 1, 8), int(nphi, 8)), dp)/nphi
                ph(j, im) = cmplx(cos(arg), -sin(arg), dp)
            end do
        end do
        nact = count(.not. (abs(weights) <= 0.0_dp))
        allocate (act(nact))
        act = pack([(k, k=1, set%ncoil)], .not. (abs(weights) <= 0.0_dp))
        !$omp parallel do default(none) schedule(dynamic, 1) &
        !$omp shared(set, weights, rz, nphi, nm, cp, sp, ph, bn, act, nact) &
        !$omp private(ip, j, im, k, p, r, z, bc, bcyl, acc)
        do ip = 1, size(rz, 2)
            r = rz(1, ip)
            z = rz(2, ip)
            acc = 0
            do j = 1, nphi
                p = [r*cp(j), r*sp(j), z]
                bc = 0
                do k = 1, nact
                    bc = bc + weights(act(k))*coil_b_one(set, act(k), p)
                end do
                bcyl = [bc(1)*cp(j) + bc(2)*sp(j), -bc(1)*sp(j) + bc(2)*cp(j), bc(3)]
                do im = 1, nm
                    acc(:, im) = acc(:, im) + bcyl*ph(j, im)
                end do
            end do
            bn(:, :, ip) = acc/nphi
        end do
        !$omp end parallel do
        status = 0
    end subroutine

    pure function coil_b_one(set, k, p) result(b)
        type(coil_set_t), intent(in) :: set
        integer, intent(in) :: k
        real(dp), intent(in) :: p(3)
        real(dp) :: b(3)
        integer :: s
        b = 0
        do s = set%first(k), set%first(k + 1) - 1
            b = b + segment_b(set%a(:, s), set%l(:, s), p)
        end do
    end function

    pure function coil_synthesis(bn, modes, phi) result(b)
        !! Real field at toroidal angle phi from the components of the modes
        !! n >= 0 (B_{-n} = conjg(B_n)): Re B_0 + 2 Re sum_{n>0} B_n exp(i n phi).
        complex(dp), intent(in) :: bn(:, :)
        integer, intent(in) :: modes(:)
        real(dp), intent(in) :: phi
        real(dp) :: b(3)
        integer :: im
        b = 0
        do im = 1, size(modes)
            if (modes(im) < 0) cycle
            b = b + merge(1.0_dp, 2.0_dp, modes(im) == 0)* &
                real(bn(:, im)*cmplx(cos(modes(im)*phi), sin(modes(im)*phi), dp), dp)
        end do
    end function

end module
