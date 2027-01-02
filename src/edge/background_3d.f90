!> B1 background on the open flux tubes of a general field
!> (docs/edge-divertor.md).
!>
!> On the nodes of a cylindrical grid (R, phi, Z) over one field period,
!> every field line inside the closed wall mesh is followed along +b and -b
!> to the mesh. A line that ends on the mesh in both directions within the
!> length lmax is open: it is a two-point tube of half length
!> L = (L+ + L-)/2 with the stagnation point at the arc-length midpoint,
!> and its label rho is the distance of that midpoint, in its poloidal
!> plane, from the boundary of the closed region. The boundary is the set
!> of midpoints between neighbouring closed and open nodes of the nearest
!> grid plane. Closed nodes carry the upstream state of rho = 0 and the
!> half length l_closed, and their label is minus the distance to the
!> boundary. Target distances below lmin = 1 mm are raised to lmin, and
!> labels beyond 30 decay lengths enter the two-point model as 30 decay
!> lengths. Nodes
!> outside the wall take the mean of their assigned neighbours, front by
!> front, so that the interpolation near the wall continues the plasma
!> side. A cubic tensor B-spline, periodic in phi, interpolates
!> (Phi, ln n, ln T, u_par, rho, L) between the nodes.
module milca_edge_background_3d
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_status, only: fortnum_status_t, FORTNUM_OK
    use fortnum_tensor_bspline, only: tensor_bspline_t, tensor_bspline_init, &
        tensor_bspline_eval, tensor_bspline_eval_grad
    use milca_edge_background, only: b1_t, b1_state_t, b1_setup, b1_tube_point, B1_OK
    use milca_edge_field, only: edge_field_t
    use milca_edge_cells, only: edge_cells_t, cell_of, cell_in_hole
    use milca_edge_targets, only: edge_mesh_t, mesh_inside
    use milca_edge_fieldline, only: fieldline_follow, fieldline_point, fieldline_step, LINE_HIT, &
        LINE_OPEN_END
    implicit none
    private
    public :: edge_bg3d_t, bg3d_build, bg3d_given, bg3d_cells, bg3d_core, bg3d_eval, bg3d_label, rho_cap

    integer, parameter, public :: BG3D_OK = 0, BG3D_BAD_INPUT = 1, BG3D_B1_FAILED = 2
    !> Components of the interpolated background.
    integer, parameter, public :: BG_PHI = 1, BG_N = 2, BG_T = 3, BG_U = 4, BG_RHO = 5, &
        BG_L = 6, BG_NF = 6
    real(dp), parameter :: pi = acos(-1.0_dp)
    ! shortest target distance [m] passed to the two-point model, for nodes
    ! on the mesh
    real(dp), parameter :: lmin = 1e-3_dp

    !> Node data: lengths along +b and -b [m] (lmax where open-ended),
    !> label rho [m], open and inside flags; boundary points iface(2, :, k)
    !> of the closed region on plane k, niface(k) of them.
    type :: edge_bg3d_t
        type(b1_t) :: b1
        real(dp) :: period = 2*pi, l_closed = 0, dphi = 0, lmax = 0
        real(dp), allocatable :: r(:), phi(:), z(:)
        real(dp), allocatable :: lplus(:, :, :), lminus(:, :, :), rho(:, :, :), &
            values(:, :, :, :), iface(:, :, :)
        integer, allocatable :: niface(:)
        logical, allocatable :: open(:, :, :), inside(:, :, :)
        type(tensor_bspline_t) :: spline
        !> One state per quadrilateral of cells instead, and those in the hole in their middle, 1,
        !> and outside of them, 2.
        type(edge_cells_t) :: cells
        real(dp), allocatable :: state(:, :), rest(:, :)
    end type
contains

    !> Background of b (upstream parameters; geometry fields unused) for the
    !> field and the closed mesh on the grid r(:) x nphi x z(:), lines
    !> followed in steps dphi up to lmax [m].
    subroutine bg3d_build(bg, field, mesh, b, r, z, nphi, dphi, lmax, l_closed, status)
        type(edge_bg3d_t), intent(out) :: bg
        class(edge_field_t), intent(in) :: field
        type(edge_mesh_t), intent(in) :: mesh
        type(b1_t), intent(in) :: b
        real(dp), intent(in) :: r(:), z(:), dphi, lmax, l_closed
        integer, intent(in) :: nphi
        integer, intent(out) :: status
        integer :: nr, nz, i, j, k, kk, st, tri, st2, bad, nk
        real(dp) :: x(3), lp, lm, xe(3), xm(3), d
        real(dp), allocatable :: mid(:, :, :, :)
        type(b1_state_t) :: s
        status = BG3D_BAD_INPUT
        nr = size(r)
        nz = size(z)
        if (nr < 4 .or. nz < 4 .or. nphi < 4 .or. .not. (lmax > 0 .and. l_closed > 0)) return
        bg%b1 = b
        call b1_setup(bg%b1, st)
        if (st /= B1_OK) return
        bg%period = 2*pi/max(field%periods, 1)
        bg%l_closed = l_closed
        bg%dphi = dphi
        bg%lmax = lmax
        bg%r = r
        bg%z = z
        bg%phi = [(bg%period*(k - 1)/nphi, k=1, nphi)]
        allocate (bg%lplus(nr, nphi, nz), bg%lminus(nr, nphi, nz), bg%rho(nr, nphi, nz), &
            bg%open(nr, nphi, nz), bg%inside(nr, nphi, nz), mid(3, nr, nphi, nz), &
            bg%values(BG_NF, nr, nphi, nz))
        ! axisymmetric fields need one plane
        nk = merge(1, nphi, field%periods == 0)
        !$omp parallel do collapse(2) schedule(dynamic) private(i, x, lp, lm, xe, tri, st, &
        !$omp st2, xm)
        do k = 1, nk
            do j = 1, nz
                do i = 1, nr
                    x = [r(i)*cos(bg%phi(k)), r(i)*sin(bg%phi(k)), z(j)]
                    bg%inside(i, k, j) = mesh_inside(mesh, x)
                    bg%open(i, k, j) = .false.
                    bg%lplus(i, k, j) = lmax
                    bg%lminus(i, k, j) = lmax
                    mid(:, i, k, j) = [r(i), bg%phi(k), z(j)]
                    if (.not. bg%inside(i, k, j)) cycle
                    call fieldline_follow(field, mesh, x, 1, dphi, lmax, lp, xe, tri, st)
                    call fieldline_follow(field, mesh, x, -1, dphi, lmax, lm, xe, tri, st2)
                    bg%lplus(i, k, j) = lp
                    bg%lminus(i, k, j) = lm
                    if (st /= LINE_HIT .or. st2 /= LINE_HIT) cycle
                    bg%open(i, k, j) = .true.
                    call fieldline_point(field, x, merge(1, -1, lp >= lm), dphi, &
                        abs(lp - lm)/2, xm, st)
                    mid(:, i, k, j) = [hypot(xm(1), xm(2)), atan2(xm(2), xm(1)), xm(3)]
                end do
            end do
        end do
        !$omp end parallel do
        do k = nk + 1, nphi
            bg%inside(:, k, :) = bg%inside(:, 1, :)
            bg%open(:, k, :) = bg%open(:, 1, :)
            bg%lplus(:, k, :) = bg%lplus(:, 1, :)
            bg%lminus(:, k, :) = bg%lminus(:, 1, :)
            mid(:, :, k, :) = mid(:, :, 1, :)
            mid(2, :, k, :) = bg%phi(k)
        end do
        ! boundary points of the closed region per plane
        allocate (bg%iface(2, 2*nr*nz, nphi), bg%niface(nphi))
        bg%niface = 0
        do k = 1, nphi
            do j = 1, nz
                do i = 1, nr
                    if (i < nr) call pair(i, j, i + 1, j)
                    if (j < nz) call pair(i, j, i, j + 1)
                end do
            end do
        end do
        bad = 0
        !$omp parallel do collapse(3) private(i, kk, d, s, st) reduction(+:bad)
        do k = 1, nphi
            do j = 1, nz
                do i = 1, nr
                    if (bg%open(i, k, j)) then
                        kk = modulo(nint(modulo(mid(2, i, k, j), bg%period)/bg%period*nphi), &
                            nphi) + 1
                        d = bg3d_distance(bg, kk, mid([1, 3], i, k, j))
                        bg%rho(i, k, j) = d
                        call b1_tube_point(bg%b1, min(d, rho_cap(bg%b1)), &
                            max(bg%lplus(i, k, j), lmin), &
                            max(bg%lminus(i, k, j), lmin), s, st)
                    else
                        d = bg3d_distance(bg, k, [r(i), z(j)])
                        bg%rho(i, k, j) = merge(-d, d, bg%inside(i, k, j))
                        call b1_tube_point(bg%b1, min(max(bg%rho(i, k, j), 0.0_dp), &
                            rho_cap(bg%b1)), l_closed, &
                            l_closed, s, st)
                    end if
                    if (st /= B1_OK) bad = bad + 1
                    bg%values(:, i, k, j) = [s%phi, s%n, s%t, s%u_par, bg%rho(i, k, j), &
                        s%half_length]
                end do
            end do
        end do
        !$omp end parallel do
        status = BG3D_B1_FAILED
        if (bad > 0) return
        call fill_outside(bg)
        call interpolate(bg, status)
    contains
        subroutine pair(i1, j1, i2, j2)
            integer, intent(in) :: i1, j1, i2, j2
            logical :: c1, c2
            c1 = bg%inside(i1, k, j1) .and. .not. bg%open(i1, k, j1)
            c2 = bg%inside(i2, k, j2) .and. .not. bg%open(i2, k, j2)
            if (c1 .eqv. c2) return
            bg%niface(k) = bg%niface(k) + 1
            bg%iface(:, bg%niface(k), k) = [(r(i1) + r(i2))/2, (z(j1) + z(j2))/2]
        end subroutine pair
    end subroutine bg3d_build

    !> Background from given values(BG_NF, size(r), nphi, size(z)) on uniform
    !> planes over the period [rad], for the result of another edge model.
    subroutine bg3d_given(bg, period, r, z, values, status)
        type(edge_bg3d_t), intent(out) :: bg
        real(dp), intent(in) :: period, r(:), z(:), values(:, :, :, :)
        integer, intent(out) :: status
        integer :: k, nphi
        status = BG3D_BAD_INPUT
        nphi = size(values, 3)
        if (any(shape(values) /= [BG_NF, size(r), nphi, size(z)]) .or. nphi < 4) return
        bg%period = period
        bg%r = r
        bg%z = z
        bg%phi = [(period*(k - 1)/nphi, k=1, nphi)]
        bg%values = values
        bg%rho = values(BG_RHO, :, :, :)
        call interpolate(bg, status)
    end subroutine bg3d_given

    !> Background with the state(:, n) in the quadrilateral n of cells, constant as the tallies are,
    !> and rest(:, 1) in the hole in their middle and rest(:, 2) outside of them.
    subroutine bg3d_cells(bg, cells, state, rest, status)
        type(edge_bg3d_t), intent(out) :: bg
        type(edge_cells_t), intent(in) :: cells
        real(dp), intent(in) :: state(:, :), rest(:, :)
        integer, intent(out) :: status
        status = BG3D_BAD_INPUT
        if (.not. allocated(cells%quad)) return
        if (any(shape(state) /= [BG_NF, cells%n]) .or. any(shape(rest) /= [BG_NF, 2])) return
        bg%cells = cells; bg%state = state; bg%rest = rest
        status = BG3D_OK
    end subroutine bg3d_cells

    !> Profiles of the closed region. The mean of the distance to its boundary
    !> along a field line is constant on nested surfaces, islands and
    !> stochastic regions alike. It gives the label x = 1 - mean/largest mean,
    !> 0 on the axis and 1 at the boundary, on which density [m^-3] and
    !> temperature [J] are linear between the knots x(:).
    subroutine bg3d_core(bg, field, x, n, t, turns, status)
        type(edge_bg3d_t), intent(inout) :: bg
        class(edge_field_t), intent(in) :: field
        real(dp), intent(in) :: x(:), n(:), t(:)
        integer, intent(in) :: turns
        integer, intent(out) :: status
        integer, parameter :: per_turn = 72
        real(dp) :: y(3), y1(3), f(BG_NF), w, sw, sm, phi, u, label
        real(dp), allocatable :: mean(:, :, :)
        integer :: i, j, k, m, st, nk, l
        status = BG3D_BAD_INPUT
        if (size(x) < 2 .or. size(n) /= size(x) .or. size(t) /= size(x) .or. turns < 1) return
        if (any(x(2:) <= x(:size(x) - 1)) .or. any(n < 0) .or. any(t <= 0)) return
        allocate (mean, mold=bg%rho)
        mean = 0
        nk = merge(1, size(bg%phi), field%periods == 0)
        !$omp parallel do collapse(3) schedule(dynamic, 16) &
        !$omp private(y, y1, f, w, sw, sm, phi, m, st, u)
        do j = 1, size(bg%z)
            do k = 1, nk
                do i = 1, size(bg%r)
                    if (.not. bg%inside(i, k, j) .or. bg%open(i, k, j)) cycle
                    y = [bg%r(i), bg%z(j), 0.0_dp]
                    sw = 0; sm = 0
                    do m = 1, turns*per_turn - 1
                        phi = bg%phi(k) + 2*pi*(m - 1)/per_turn
                        call fieldline_step(field, phi, y, 2*pi/per_turn, y1, st)
                        ! Outside of the grid the field may be singular
                        if (y1(1) < bg%r(1) .or. y1(1) > bg%r(size(bg%r)) .or. &
                            y1(2) < bg%z(1) .or. y1(2) > bg%z(size(bg%z))) st = LINE_OPEN_END
                        if (st /= 0) exit
                        y = y1
                        phi = phi + 2*pi/per_turn
                        call bg3d_eval(bg, [y(1)*cos(phi), y(1)*sin(phi), y(2)], f)
                        ! smooth window, the mean of a quasi-periodic line
                        ! then converges faster than any power
                        u = real(m, dp)/(turns*per_turn)
                        w = exp(-1/(u*(1 - u)))
                        sw = sw + w
                        sm = sm - w*f(BG_RHO)
                    end do
                    ! a line longer than lmax that leaves in the end belongs to
                    ! the boundary
                    if (st == 0) mean(i, k, j) = max(sm/sw, 0.0_dp)
                end do
            end do
        end do
        !$omp end parallel do
        do k = nk + 1, size(bg%phi)
            mean(:, k, :) = mean(:, 1, :)
        end do
        if (.not. maxval(mean) > 0) return
        do j = 1, size(bg%z)
            do k = 1, size(bg%phi)
                do i = 1, size(bg%r)
                    if (.not. bg%inside(i, k, j) .or. bg%open(i, k, j)) cycle
                    label = min(max(1 - mean(i, k, j)/maxval(mean(:, k, :)), x(1)), x(size(x)))
                    l = min(max(count(x <= label), 1), size(x) - 1)
                    u = (label - x(l))/(x(l + 1) - x(l))
                    bg%values(BG_N, i, k, j) = n(l) + u*(n(l + 1) - n(l))
                    bg%values(BG_T, i, k, j) = t(l) + u*(t(l + 1) - t(l))
                end do
            end do
        end do
        call interpolate(bg, status)
    end subroutine bg3d_core

    ! Density and temperature decay exponentially next to the closed region.
    ! The spline of their logarithms keeps them positive on a coarse grid.
    subroutine interpolate(bg, status)
        type(edge_bg3d_t), intent(inout) :: bg
        integer, intent(out) :: status
        real(dp), allocatable :: y(:, :, :, :)
        type(fortnum_status_t) :: fs
        y = bg%values
        y(BG_N:BG_T, :, :, :) = log(max(y(BG_N:BG_T, :, :, :), tiny(1.0_dp)))
        if (maxval(abs(y - spread(y(:, :, 1, :), 3, size(y, 3)))) <= 0) then
            ! Equal planes: the spline along them would cost four times as much for nothing.
            call tensor_bspline_init(bg%spline, bg%r, bg%z, y(:, :, 1, :), 3, [.false., .false.], &
                [0.0_dp, 0.0_dp], fs)
            status = merge(BG3D_OK, BG3D_BAD_INPUT, fs%code == FORTNUM_OK)
            return
        end if
        call tensor_bspline_init(bg%spline, bg%r, bg%phi, bg%z, y, 3, &
            [.false., .true., .false.], [0.0_dp, bg%period, 0.0_dp], fs)
        status = merge(BG3D_OK, BG3D_BAD_INPUT, fs%code == FORTNUM_OK)
    end subroutine interpolate

    !> Labels beyond 30 decay lengths enter the two-point model as 30 decay
    !> lengths, where the upstream density and heat flux are below 1e-13 of
    !> their separatrix values.
    pure real(dp) function rho_cap(b)
        type(b1_t), intent(in) :: b
        rho_cap = 30*max(b%lambda_n, b%lambda_q)
    end function rho_cap

    !> Distance in the plane k from p = (R, Z) to the closed region.
    pure real(dp) function bg3d_distance(bg, k, p) result(dmin)
        type(edge_bg3d_t), intent(in) :: bg
        integer, intent(in) :: k
        real(dp), intent(in) :: p(2)
        integer :: m
        dmin = huge(1.0_dp)
        do m = 1, bg%niface(k)
            dmin = min(dmin, norm2(p - bg%iface(:, m, k)))
        end do
    end function bg3d_distance

    !> Label rho and the target distances along +b and -b of the line
    !> through the Cartesian point x, traced as in bg3d_build; open is
    !> .false. when either end is not reached within lmax.
    subroutine bg3d_label(bg, field, mesh, x, rho, lplus, lminus, open)
        type(edge_bg3d_t), intent(in) :: bg
        class(edge_field_t), intent(in) :: field
        type(edge_mesh_t), intent(in) :: mesh
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: rho, lplus, lminus
        logical, intent(out) :: open
        real(dp) :: xe(3), xm(3), ph
        integer :: tri, st, st2, k
        rho = 0
        call fieldline_follow(field, mesh, x, 1, bg%dphi, bg%lmax, lplus, xe, tri, st)
        call fieldline_follow(field, mesh, x, -1, bg%dphi, bg%lmax, lminus, xe, tri, st2)
        open = st == LINE_HIT .and. st2 == LINE_HIT
        if (.not. open) return
        call fieldline_point(field, x, merge(1, -1, lplus >= lminus), bg%dphi, &
            abs(lplus - lminus)/2, xm, st)
        ph = atan2(xm(2), xm(1))
        k = modulo(nint(modulo(ph, bg%period)/bg%period*size(bg%phi)), size(bg%phi)) + 1
        rho = bg3d_distance(bg, k, [hypot(xm(1), xm(2)), xm(3)])
    end subroutine bg3d_label

    !> Nodes outside the wall take the mean of their already assigned
    !> neighbours in their plane, front by front, so that the spline near
    !> the wall continues the plasma side.
    subroutine fill_outside(bg)
        type(edge_bg3d_t), intent(inout) :: bg
        logical, allocatable :: set(:, :), next(:, :)
        real(dp) :: acc(BG_NF)
        integer :: i, j, k, nr, nz, n, di, dj, cnt
        nr = size(bg%r)
        nz = size(bg%z)
        do k = 1, size(bg%phi)
            set = bg%inside(:, k, :)
            if (.not. any(set)) cycle
            do while (.not. all(set))
                next = set
                do j = 1, nz
                    do i = 1, nr
                        if (set(i, j)) cycle
                        acc = 0
                        cnt = 0
                        do dj = -1, 1
                            do di = -1, 1
                                if (i + di < 1 .or. i + di > nr .or. j + dj < 1 .or. &
                                    j + dj > nz) cycle
                                if (.not. set(i + di, j + dj)) cycle
                                acc = acc + bg%values(:, i + di, k, j + dj)
                                cnt = cnt + 1
                            end do
                        end do
                        if (cnt == 0) cycle
                        bg%values(:, i, k, j) = acc/cnt
                        next(i, j) = .true.
                    end do
                end do
                n = count(next) - count(set)
                set = next
                if (n == 0) exit
            end do
        end do
    end subroutine fill_outside

    !> Background f(BG_NF) at the Cartesian point x and optionally its
    !> Cartesian gradient df(3, BG_NF).
    subroutine bg3d_eval(bg, x, f, df)
        type(edge_bg3d_t), intent(in) :: bg
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: f(BG_NF)
        real(dp), intent(out), optional :: df(3, BG_NF)
        real(dp) :: p(3, 1), f1(BG_NF, 1), d1(3, BG_NF, 1), d2(2, BG_NF, 1), r, c, s
        integer :: k
        type(fortnum_status_t) :: fs
        if (allocated(bg%state)) then
            if (present(df)) df = 0
            k = cell_of(bg%cells, x)
            if (k > 0) then
                f = bg%state(:, k)
            else
                f = bg%rest(:, merge(1, 2, cell_in_hole(bg%cells, x)))
            end if
            return
        end if
        r = sqrt(x(1)**2 + x(2)**2)
        c = x(1)/r
        s = x(2)/r
        p(:, 1) = [min(max(r, bg%r(1)), bg%r(size(bg%r))), 0.0_dp, &
            min(max(x(3), bg%z(1)), bg%z(size(bg%z)))]
        if (bg%spline%ndim == 2) then
            p(2, 1) = p(3, 1)
            if (present(df)) then
                call tensor_bspline_eval_grad(bg%spline, p(:2, :), f1, d2, fs)
                df(1, :) = c*d2(1, :, 1)
                df(2, :) = s*d2(1, :, 1)
                df(3, :) = d2(2, :, 1)
            else
                call tensor_bspline_eval(bg%spline, p(:2, :), f1, fs)
            end if
            f = f1(:, 1)
            f(BG_N:BG_T) = exp(f(BG_N:BG_T))
            if (.not. present(df)) return
            do k = BG_N, BG_T
                df(:, k) = f(k)*df(:, k)
            end do
            return
        end if
        p(2, 1) = modulo(atan2(x(2), x(1)), bg%period)
        if (present(df)) then
            call tensor_bspline_eval_grad(bg%spline, p, f1, d1, fs)
            df(1, :) = c*d1(1, :, 1) - s*d1(2, :, 1)/r
            df(2, :) = s*d1(1, :, 1) + c*d1(2, :, 1)/r
            df(3, :) = d1(3, :, 1)
        else
            call tensor_bspline_eval(bg%spline, p, f1, fs)
        end if
        f = f1(:, 1)
        f(BG_N:BG_T) = exp(f(BG_N:BG_T))
        if (.not. present(df)) return
        do k = BG_N, BG_T
            df(:, k) = f(k)*df(:, k)
        end do
    end subroutine bg3d_eval
end module milca_edge_background_3d
