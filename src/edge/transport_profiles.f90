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
    use milca_edge_field, only: edge_field_t, edge_field_cyl, FIELD_OK
    use milca_edge_targets, only: edge_mesh_t, mesh_inside
    use milca_edge_fieldline, only: fieldline_follow, LINE_OPEN_END
    use milca_field_aligned_mesh, only: fa_mesh_t, fa_trace_t, fa_trace, fa_foot
    use milca_field_aligned_solver, only: fa_solver_t, solver_solve
    use milca_heat_3d, only: heat_model_t, wall_state
    implicit none
    private
    public :: fa_label_t, fa_diffusion, label_build, shell_mean, radial_mesh, wall_load, &
        plasma_nodes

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

    !> perp [m^2/s], par [m^2/s] and exit [m/s] set the decay sqrt(perp L/exit) of u over
    !> the open lines of length L. Lines longer than lmax [m] count as closed.
    subroutine label_build(label, m, field, wall, perp, par, exit, dphi, lmax, ok)
        type(fa_label_t), intent(out) :: label
        type(fa_mesh_t), intent(in) :: m
        class(edge_field_t), intent(in) :: field
        type(edge_mesh_t), intent(in) :: wall
        real(dp), intent(in) :: perp, par, exit, dphi, lmax
        logical, intent(out) :: ok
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
            r%node(0), r%weight(0))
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
    end subroutine radial_mesh

    !> Heat flux density into the wall [W/m^2] of electrons and ions at the point p of the
    !> wall with the given normal: the line is followed back to the next plane, where the
    !> state is interpolated.
    subroutine wall_load(m, model, y, field, wall, p, normal, q, incidence, ok)
        type(fa_mesh_t), intent(in) :: m
        type(heat_model_t), intent(in) :: model
        real(dp), intent(in) :: y(:, :), p(3), normal(3)
        class(edge_field_t), intent(in) :: field
        type(edge_mesh_t), intent(in) :: wall
        real(dp), intent(out) :: q(2), incidence
        logical, intent(out) :: ok
        type(fa_mesh_t) :: one
        type(fa_trace_t) :: t
        real(dp) :: x(3), b(3), z(2), df(2, 3), yn(2), ln, dphi, h, w(m%grid%order**2)
        integer :: node(m%grid%order**2), n, k, st, side, plane
        q = 0; ok = .false.
        dphi = 2*pi/m%grid%planes
        do side = -1, 1, 2
            ! Off the wall by a distance that is small against its structures.
            x = p + side*1e-4_dp*normal
            if (.not. mesh_inside(wall, x)) cycle
            x = [hypot(x(1), x(2)), atan2(x(2), x(1)), x(3)]
            call edge_field_cyl(field, x(1), x(2), x(3), b, st)
            if (st /= FIELD_OK) return
            incidence = dot_product(b, side*[normal(1)*cos(x(2)) + normal(2)*sin(x(2)), &
                -normal(1)*sin(x(2)) + normal(2)*cos(x(2)), normal(3)])/norm2(b)
            ! Follow the field line away from the wall, over half a step at least.
            k = nint(sign(1.0_dp, incidence*b(2)))
            incidence = abs(incidence)
            if (m%stored == 1) then
                h = k*dphi; plane = 1
            else
                plane = nint(x(2)/dphi)
                if (k*(plane*dphi - x(2)) < dphi/2) plane = plane + k
                h = plane*dphi - x(2)
                plane = modulo(plane, m%stored) + 1
            end if
            call fa_trace(field, wall, x, h, m%grid%substeps, t)
            ok = t%ok
            if (.not. ok .or. t%tri > 0) return
            call fa_foot(m, plane, t%x([1, 3]), node, w, n)
            yn = matmul(y(:, node(:n)), w(:n))
            ln = dot_product(model%ln_n(node(:n)), w(:n))
            one%length = [t%length]
            one%bmean = [t%bint/t%length]
            one%bend = [norm2(b)]
            one%area = one%bend/one%bmean
            call wall_state(model, one, 1, ln, yn, z, q, df, ok)
            q = q*incidence
            return
        end do
        ok = .true.
        incidence = 0
    end subroutine wall_load
end module milca_transport_profiles
