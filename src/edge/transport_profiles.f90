!> Radius, surface averages, reduction to one dimension and loads for the transport on the
!> field-aligned mesh (docs/transport-3d.md).
!>
!> The radius needs no flux surfaces. Particles from a uniform source on the closed lines
!> that diffuse across the field, spread fast along it and leave at the wall with a given
!> speed have a density u that is constant on every surface, across islands and in
!> stochastic regions, and that decays in the open region. The radius is
!> rho = sqrt(V/V_a), with V the volume where u is larger and V_a that of the closed lines.
module milca_transport_profiles
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortsparse, only: csc_t, csc_from_triplet, csc_matmul, csc_transpose, &
        fortsparse_status_t
    use milca_edge_field, only: edge_field_t, FIELD_OK
    use milca_edge_targets, only: edge_mesh_t, mesh_inside
    use milca_edge_fieldline, only: fieldline_follow, LINE_OPEN_END, LINE_HIT
    use milca_field_aligned_mesh, only: fa_mesh_t
    use milca_field_aligned_solver, only: fa_solver_t, solver_solve
    implicit none
    private
    public :: fa_label_t, fa_diffusion, label_build, shell_mean, radial_mesh, wall_load, &
        free_path_length, plasma_nodes, flute_factor, flux_from

    real(dp), parameter :: pi = acos(-1.0_dp)

    type :: fa_label_t
        real(dp) :: volume = 0                    !< V_a [m^3], full torus
        real(dp) :: edge = 0                      !< u at rho = 1
        real(dp), allocatable :: u(:), rho(:)
        !> Lengths of the line from the node to the wall [m], lmax where it is longer.
        real(dp), allocatable :: reach(:, :)
        logical, allocatable :: open(:)
    end type
contains

    !> Matrix of -div(b par b.grad u + perp grad_perp u) + loss, integrated over the volume
    !> of every node. Particles leave at the ends on the wall with the speed exit. The
    !> matrix is symmetric.
    subroutine fa_diffusion(m, par, perp, exit, a)
        type(fa_mesh_t), intent(in) :: m
        real(dp), intent(in) :: par, perp(:), exit
        type(csc_t), intent(out) :: a
        integer, allocatable :: row(:), col(:)
        real(dp), allocatable :: v(:)
        type(csc_t) :: step, flow, back, part
        type(fortsparse_status_t) :: st
        integer :: l, k, q, i, id(3), nw
        real(dp) :: g(m%nlegs), end_area, c(3)
        ! Rows of step are node minus far end, so the parallel part is step^T g step.
        nw = size(m%node)
        allocate (row(m%nlegs + nw), col(m%nlegs + nw), v(m%nlegs + nw))
        do l = 1, m%nlegs
            g(l) = par*m%area(l)/m%length(l)
            row(l) = l; col(l) = m%from(l)
            v(l) = merge(1.0_dp, 0.0_dp, m%tri(l) == 0)
            row(m%nlegs + m%first(l):m%nlegs + m%first(l + 1) - 1) = l
        end do
        col(m%nlegs + 1:) = m%node
        v(m%nlegs + 1:) = -m%weight
        call csc_from_triplet(m%nlegs, m%n, row, col, v, step, st)
        call csc_from_triplet(m%nlegs, m%n, row, col, v*g(row), flow, st)
        call csc_transpose(step, back, st)
        call csc_matmul(back, flow, part, st)
        nw = size(part%val)
        deallocate (row, col, v)
        allocate (row(nw + 16*m%nlinks + m%nlegs)); allocate (col(size(row)), v(size(row)))
        row(:nw) = part%row_idx; v(:nw) = part%val
        do k = 1, m%n
            col(part%col_ptr(k):part%col_ptr(k + 1) - 1) = k
        end do
        q = nw
        do l = 1, m%nlegs
            if (m%tri(l) == 0) cycle
            end_area = m%area(l)*m%bmean(l)/m%bend(l)
            call put(m%from(l), m%from(l), g(l)*exit*end_area/(g(l) + exit*end_area))
        end do
        do i = 1, m%nlinks
            id = merge(m%link(:, i), m%link(1, i), m%link(:, i) > 0)
            c = perp(id(1))*m%c(:, i)
            call pair(id([1, 2]), id([1, 2]), c(1))
            call pair(id([1, 3]), id([1, 3]), c(3))
            call pair(id([1, 2]), id([1, 3]), c(2))
            call pair(id([1, 3]), id([1, 2]), c(2))
        end do
        call csc_from_triplet(m%n, m%n, row(:q), col(:q), v(:q), a, st)
    contains
        subroutine put(i1, j1, value)
            integer, intent(in) :: i1, j1
            real(dp), intent(in) :: value
            q = q + 1
            row(q) = i1; col(q) = j1; v(q) = value
        end subroutine put
        ! Energy value*(u(p1) - u(p2))*(u(r1) - u(r2)).
        subroutine pair(p, r, value)
            integer, intent(in) :: p(2), r(2)
            real(dp), intent(in) :: value
            if (p(1) == p(2) .or. r(1) == r(2)) return
            call put(p(1), r(1), value); call put(p(2), r(2), value)
            call put(p(1), r(2), -value); call put(p(2), r(1), -value)
        end subroutine pair
    end subroutine fa_diffusion

    !> Length over which a long mean free path conducts [m]: 0.3 of an open line between its
    !> walls, for which the kinetic heat flux of docs/edge-line-kinetics.md lies within 40 % of
    !> the fluid, and the given one on closed lines.
    elemental real(dp) function free_path_length(minus, plus, open, closed) result(length)
        real(dp), intent(in) :: minus, plus, closed
        logical, intent(in) :: open
        length = merge(0.3_dp*(minus + plus), closed, open)
    end function free_path_length

    !> perp [m^2/s], par [m^2/s] and exit [m/s] set the decay sqrt(perp L/exit) of u over
    !> the open lines of length L. Lines longer than lmax [m] count as closed. flux is what of
    !> the source arrives at the wall along each leg [m^3/s].
    subroutine label_build(label, m, field, wall, perp, par, exit, dphi, lmax, ok, flux)
        type(fa_label_t), intent(out) :: label
        type(fa_mesh_t), intent(in) :: m
        class(edge_field_t), intent(in) :: field
        type(edge_mesh_t), intent(in) :: wall
        real(dp), intent(in) :: perp, par, exit, dphi, lmax
        logical, intent(out) :: ok
        real(dp), intent(out), optional :: flux(:)
        integer, parameter :: levels = 64
        type(fa_solver_t) :: solver
        type(csc_t) :: a
        real(dp), allocatable :: d(:)
        real(dp) :: x(3), xe(3), v(0:levels), u(0:levels), w, h
        integer :: i, s, st(2), tri, j
        allocate (label%u(m%n), label%rho(m%n), label%reach(2, m%n), label%open(m%n))
        !$omp parallel do schedule(dynamic, 16) private(x, xe, s, st, tri)
        do i = 1, m%n
            x = [m%x(1, i)*cos(m%x(2, i)), m%x(1, i)*sin(m%x(2, i)), m%x(3, i)]
            do s = 1, 2
                call fieldline_follow(field, wall, x, 2*s - 3, dphi, lmax, label%reach(s, i), &
                    xe, tri, st(s))
                if (st(s) == LINE_OPEN_END) label%reach(s, i) = lmax
            end do
            ! A line that leaves the field between the coils is open as well.
            label%open(i) = any(st /= LINE_OPEN_END)
        end do
        label%volume = sum(m%vol, mask=.not. label%open)
        allocate (d(m%n), source=perp)
        call fa_diffusion(m, par, d, exit, a)
        call solver_solve(solver, m, a, merge(0.0_dp, m%vol, label%open), label%u, ok)
        ok = ok .and. label%volume > 0 .and. all(label%u < huge(1.0_dp))
        if (.not. ok) return
        if (present(flux)) then
            flux = 0
            do i = 1, m%nlegs
                if (m%tri(i) > 0) flux(i) = label%u(m%from(i))/(m%length(i)/(par*m%area(i)) + &
                    m%bend(i)/(exit*m%area(i)*m%bmean(i)))
            end do
        end if
        ! V falls with u. A node counts with the share of its cell above the level, which
        ! removes the noise of the count.
        associate (hi => maxval(label%u))
            u = [(hi*(1 - (real(j, dp)/levels)), j=0, levels)]
            v(0) = 0
            h = hi/levels
            do j = 1, levels
                v(j) = sum(m%vol*min(max((label%u - u(j))/h + 0.5_dp, 0.0_dp), 1.0_dp))
            end do
            j = count(v < label%volume) - 1
            w = (label%volume - v(j))/(v(j + 1) - v(j))
            label%edge = u(j) + w*(u(j + 1) - u(j))
            do i = 1, m%n
                j = min(int((1 - label%u(i)/hi)*levels), levels - 1)
                w = (1 - label%u(i)/hi)*levels - j
                label%rho(i) = sqrt(max(v(j) + w*(v(j + 1) - v(j)), 0.0_dp)/label%volume)
            end do
        end associate
    end subroutine label_build

    !> Nodes with u above the share vacuum of its value at the edge that are connected with
    !> the core inside their plane. Lines between the coils form no plasma.
    function plasma_nodes(m, label, vacuum) result(yes)
        type(fa_mesh_t), intent(in) :: m
        type(fa_label_t), intent(in) :: label
        real(dp), intent(in) :: vacuum
        logical :: yes(m%n), dense(m%n)
        integer :: i, before
        dense = label%u > vacuum*label%edge
        yes = dense .and. label%rho < 0.5_dp .and. .not. label%open
        do
            before = count(yes)
            do i = 1, m%nlinks
                call spread_to(m%link(2, i)); call spread_to(m%link(3, i))
            end do
            if (count(yes) == before) exit
        end do
    contains
        subroutine spread_to(j)
            integer, intent(in) :: j
            if (j == 0) return
            if (yes(m%link(1, i)) .and. dense(j)) yes(j) = .true.
            if (yes(j) .and. dense(m%link(1, i))) yes(m%link(1, i)) = .true.
        end subroutine spread_to
    end function plasma_nodes

    !> Poloidal flux over 2 pi of an axisymmetric field at the places (r, z) less that at start,
    !> the integral of R (B_Z dR - B_R dZ) along the straight line between them.
    subroutine flux_from(field, start, r, z, psi, ok)
        class(edge_field_t), intent(in) :: field
        real(dp), intent(in) :: start(2), r(:), z(:)
        real(dp), intent(out) :: psi(:)
        logical, intent(out) :: ok
        integer, parameter :: parts = 32
        real(dp), parameter :: gauss(2) = [-1, 1]/sqrt(3.0_dp)
        real(dp) :: b(3), x(2), d(2)
        integer :: i, j, k, status, bad
        bad = 0
        !$omp parallel do private(b, x, d, j, k, status) reduction(+:bad)
        do i = 1, size(r)
            d = [r(i), z(i)] - start
            psi(i) = 0
            do j = 1, parts
                do k = 1, 2
                    x = start + d*(2*j - 1 + gauss(k))/(2*parts)
                    call field%eval([x(1), 0.0_dp, x(2)], b, status)
                    if (status /= FIELD_OK) bad = bad + 1
                    psi(i) = psi(i) + x(1)*(b(3)*d(1) - b(1)*d(2))/(2*parts)
                end do
            end do
        end do
        ok = bad == 0
    end subroutine flux_from

    !> Mean and spread of f, weighted with w, in shells about the radii knots.
    subroutine shell_mean(rho, w, f, knots, mean, spread)
        real(dp), intent(in) :: rho(:), w(:), f(:), knots(:)
        real(dp), intent(out) :: mean(:)
        real(dp), intent(out), optional :: spread(:)
        real(dp) :: s(size(knots)), q(size(knots)), t, model
        integer :: i, j
        s = 0; mean = 0; q = 0
        do i = 1, size(rho)
            call locate(knots, rho(i), j, t)
            if (j == 0) cycle
            s(j:j + 1) = s(j:j + 1) + w(i)*[1 - t, t]
            mean(j:j + 1) = mean(j:j + 1) + w(i)*f(i)*[1 - t, t]
        end do
        mean = mean/max(s, tiny(1.0_dp))
        if (.not. present(spread)) return
        ! Deviation from the profile, not from the mean of a shell of finite width.
        do i = 1, size(rho)
            call locate(knots, rho(i), j, t)
            if (j == 0) cycle
            model = mean(j) + t*(mean(j + 1) - mean(j))
            q(j:j + 1) = q(j:j + 1) + w(i)*(f(i) - model)**2*[1 - t, t]
        end do
        spread = sqrt(q/max(s, tiny(1.0_dp)))
    end subroutine shell_mean

    pure subroutine locate(x, p, j, t)
        real(dp), intent(in) :: x(:), p
        integer, intent(out) :: j
        real(dp), intent(out) :: t
        j = count(x <= p)
        if (j == size(x)) j = merge(size(x) - 1, 0, p <= x(size(x)))
        t = 0
        if (j > 0) t = (p - x(j))/(x(j + 1) - x(j))
    end subroutine locate

    !> The same mesh reduced to functions of rho: one node per knot with the volume, the mean
    !> conductance int |grad_perp rho|^2 dV between them, and outside rho = 1 a leg to
    !> the wall that drains the shell. The heat of a uniform source flows on average over
    !> half of the line.
    subroutine radial_mesh(r, m, label, knots)
        type(fa_mesh_t), intent(out) :: r
        type(fa_mesh_t), intent(in) :: m
        type(fa_label_t), intent(in) :: label
        real(dp), intent(in) :: knots(:)
        real(dp) :: g(size(knots) - 1), t, d(2), e, lo, hi, drain(size(knots)), inverse(m%n)
        integer :: i, j, n, l, id(3)
        n = size(knots)
        r%n = n; r%stored = 1; r%before = [0, n]
        allocate (r%vol(n), r%side(n), source=0.0_dp)
        do i = 1, m%n
            call locate(knots, label%rho(i), j, t)
            if (j == 0) cycle
            r%vol(j:j + 1) = r%vol(j:j + 1) + m%vol(i)*[1 - t, t]
            r%side(j:j + 1) = r%side(j:j + 1) + m%side(i)*[1 - t, t]
        end do
        g = 0
        do i = 1, m%nlinks
            id = merge(m%link(:, i), m%link(1, i), m%link(:, i) > 0)
            associate (x => label%rho(id))
                d = x(1) - x(2:3)
                e = m%c(1, i)*d(1)**2 + 2*m%c(2, i)*d(1)*d(2) + m%c(3, i)*d(2)**2
                lo = minval(x); hi = max(maxval(x), lo + 1e-12_dp)
                ! The interval may be narrower than the cell, which then counts in part.
                g = g + e*max(min(knots(2:), hi) - max(knots(:n - 1), lo), 0.0_dp)/(hi - lo)
            end associate
        end do
        g = g/(knots(2:) - knots(:n - 1))**2
        r%nlinks = 2*(n - 1)
        allocate (r%link(3, r%nlinks), r%c(3, r%nlinks))
        r%c = 0
        do j = 1, n - 1
            r%link(:, 2*j - 1) = [j, j + 1, 0]
            r%link(:, 2*j) = [j + 1, j, 0]
            r%c(1, 2*j - 1:2*j) = g(j)/2
        end do
        ! Lines that leave the field between the coils have no length.
        inverse = 0
        where (label%open .and. minval(label%reach, 1) > 0) inverse = 2/sum(label%reach, 1)
        call shell_mean(label%rho, m%vol, inverse, knots, drain)
        where (knots < 1) drain = 0
        r%nlegs = 2*count(drain > 0)
        allocate (r%from(r%nlegs), r%dir(r%nlegs), r%tri(r%nlegs), r%first(r%nlegs + 1), &
            r%length(r%nlegs), r%area(r%nlegs), r%bend(r%nlegs), r%bmean(r%nlegs), &
            r%node(0), r%weight(0), r%share(0))
        l = 0
        do j = 1, n
            if (.not. drain(j) > 0) cycle
            do i = 1, 2
                l = l + 1
                r%from(l) = j; r%dir(l) = 2*i - 3
                r%length(l) = 0.5_dp/drain(j)
                r%area(l) = r%vol(j)*drain(j)/2
            end do
        end do
        r%tri = 1; r%first = 1; r%bend = 1; r%bmean = 1
        allocate (r%door(r%nlegs), source=0)
        allocate (r%part(r%nlegs), r%doorway(n), r%ending(n), source=0.0_dp)
        allocate (r%b(3, n), source=0.0_dp)
        r%b(2, :) = 1
    end subroutine radial_mesh

    !> Power on the triangles of the wall [W] over one field period from the power that the
    !> legs carry into the wall over the full torus, or any other quantity per row. Each leg
    !> stands for the tube of its cell: n x n lines through the cell share its power, so
    !> nothing is lost.
    subroutine wall_load(m, power, field, wall, n, load)
        type(fa_mesh_t), intent(in) :: m
        real(dp), intent(in) :: power(:, :)
        class(edge_field_t), intent(in) :: field
        type(edge_mesh_t), intent(in) :: wall
        integer, intent(in) :: n
        real(dp), intent(out) :: load(:, :)
        ! Threads keep the copy of an allocatable array off their stacks.
        real(dp), allocatable :: total(:, :)
        real(dp) :: x(3), h(2), reach
        integer :: l, i, j, k, st, tri(n*n), copies, legs, a
        copies = max(field%periods, 1)
        allocate (total(size(power, 1), wall%ntri), source=0.0_dp)
        !$omp parallel do schedule(dynamic, 16) reduction(+:total) &
        !$omp private(x, h, reach, i, j, k, st, tri, legs, a)
        do l = 1, m%nlegs
            if (m%tri(l) == 0) cycle
            a = m%from(l)
            k = merge(1, modulo(nint(m%x(2, a)*m%grid%planes/(2*pi)), m%stored) + 1, &
                m%stored == 1)
            if (allocated(m%plate)) then
                h = m%plate(:, 2, l) - m%plate(:, 1, l)
                reach = m%length(l)
            else
                h = [m%grid%r(2, k) - m%grid%r(1, k), m%grid%z(2, k) - m%grid%z(1, k)]
                ! Neighbours may pass the edge of a target and end later.
                reach = 2*pi*m%x(1, a)/m%grid%planes*norm2(m%b(:, a))/abs(m%b(2, a))
            end if
            legs = 0
            do j = 1, n
                do i = 1, n
                    x = m%x(:, a)
                    ! Over the cell, or over the width of the flux tube in front of the plate.
                    if (n > 1 .and. allocated(m%plate)) then
                        x([1, 3]) = x([1, 3]) + h*((n*(j - 1) + i - 0.5_dp)/n**2 - 0.5_dp)
                    else if (n > 1) then
                        x([1, 3]) = x([1, 3]) + h*(([i, j] - 0.5_dp)/n - 0.5_dp)
                    end if
                    if (.not. mesh_inside(wall, cartesian(x))) cycle
                    call strike(x, m%dir(l)*nint(sign(1.0_dp, m%b(2, a))), 2*reach, st)
                    if (st == 0) cycle
                    legs = legs + 1
                    tri(legs) = st
                end do
            end do
            if (legs == 0) then
                legs = 1
                tri(1) = m%tri(l)
            end if
            do i = 1, legs
                total(:, tri(i)) = total(:, tri(i)) + power(:, l)/(legs*copies)
            end do
        end do
        load = total
    contains
        ! Triangle in the first field period, which the line is turned to if necessary.
        subroutine strike(x0, along, longest, t)
            real(dp), intent(in) :: x0(3), longest
            integer, intent(in) :: along
            integer, intent(out) :: t
            real(dp) :: xe(3), length, angle, turn
            integer :: status
            call fieldline_follow(field, wall, cartesian(x0), along, &
                2*pi/(m%grid%planes*m%grid%substeps), longest, length, xe, t, status)
            if (status /= LINE_HIT .or. field%periods < 2) return
            turn = 2*pi/field%periods
            angle = turn*floor(modulo(atan2(xe(2), xe(1)), 2*pi)/turn)
            if (.not. angle > 0) return
            call fieldline_follow(field, wall, cartesian(x0 - [0.0_dp, angle, 0.0_dp]), along, &
                2*pi/(m%grid%planes*m%grid%substeps), longest, length, xe, t, status)
        end subroutine strike
        pure function cartesian(y) result(z)
            real(dp), intent(in) :: y(3)
            real(dp) :: z(3)
            z = [y(1)*cos(y(2)), y(1)*sin(y(2)), y(3)]
        end function cartesian
    end subroutine wall_load

    !> A potential that is constant along the field line moves a tube by the same step in psi
    !> everywhere on it, so in an axisymmetric field the diffusivity in psi is constant and
    !> that in space goes with 1/|grad psi|^2, |grad psi| = R B_pol. The factor is one at the
    !> outermost closed node and at most limit.
    pure function flute_factor(m, closed, limit) result(factor)
        type(fa_mesh_t), intent(in) :: m
        logical, intent(in) :: closed(:)
        real(dp), intent(in) :: limit
        real(dp) :: factor(m%n), slope(m%n)
        slope = m%x(1, :)*norm2(m%b([1, 3], :), 1)
        factor = min((slope(maxloc(m%x(1, :), 1, mask=closed))/ &
            max(slope, tiny(1.0_dp)**0.25_dp))**2, limit)
    end function flute_factor
end module milca_transport_profiles
