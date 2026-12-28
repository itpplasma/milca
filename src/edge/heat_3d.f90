!> Steady electron and ion heat balance on the field-aligned mesh, from the
!> axis to the wall (docs/transport-3d.md). Tokamak, stellarator, limiter and
!> divertor differ in the mesh only. The unknowns are the logarithms of the
!> temperatures in eV. One Newton iteration with the exact Jacobian solves
!> all nodes together.
module milca_heat_3d
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortsparse, only: csc_t, csc_from_triplet, csc_matmul, csc_transpose, csc_matvec, &
        fortsparse_status_t
    use fortnum_krylov, only: real_fgmres, real_linear_operator_t, KRYLOV_OK
    use milca_edge_background_leaves, only: spitzer_kappa0
    use milca_species, only: qe => elementary_charge_si, m_e => electron_mass_si, coulomb_si
    use milca_edge_transport_leaves, only: parallel_heat, cross_heat, sheath_heat, &
        ion_electron_exchange
    use milca_field_aligned_mesh, only: fa_mesh_t
    use milca_field_aligned_solver, only: fa_factor_t, factor_build, factor_apply
    implicit none
    private
    public :: heat_model_t, heat_state_t, heat_coulomb, heat_solve, heat_residual, &
        heat_response, wall_state

    integer, parameter, public :: HEAT_OK = 0, HEAT_BAD_INPUT = 1, HEAT_NO_CONVERGENCE = 2, &
        HEAT_FACTOR = 3

    !> Index 1 electrons, 2 ions. Arrays run over the nodes of the mesh.
    type :: heat_model_t
        !> Parallel conduction kap0 T^power in W/(m eV), T in eV.
        real(dp) :: kap0(2) = 0, power(2) = 2.5_dp
        !> Largest share of n v T, v = sqrt(T/m), and the length over which a
        !> long mean free path conducts [m].
        real(dp) :: limit(2) = [0.2_dp, 1.0_dp], length = 10
        real(dp) :: mass(2) = [m_e, 3.3435837768e-27_dp]
        !> Heat transmission of the sheath.
        real(dp) :: gamma(2) = [4.5_dp, 2.5_dp]
        !> Collision time of electrons tau0 T^(3/2)/n, 0 without exchange.
        real(dp) :: tau0 = 0
        !> Decay length of the temperature at the side of the wall [m], 0: no loss.
        real(dp) :: decay = 0
        real(dp), allocatable :: ln_n(:)
        real(dp), allocatable :: chi(:, :)     !< (species, node) [m^2/s]
        real(dp), allocatable :: heat(:, :)    !< (species, node) [W]
        !> Nodes with given temperature.
        logical, allocatable :: fixed(:)
        real(dp), allocatable :: value(:, :)   !< ln(T/eV) there
    end type

    type :: heat_state_t
        real(dp), allocatable :: y(:, :)       !< ln(T/eV), (species, node)
        real(dp), allocatable :: wall(:, :)    !< power into the wall per leg [W]
        real(dp) :: side(2) = 0, exchange = 0, defect = 0
        integer :: iterations = 0, factors = 0, krylov = 0
        real(dp) :: change = huge(1.0_dp), seconds = 0
    end type

    type, extends(real_linear_operator_t) :: jacobian_t
        type(csc_t) :: a
    contains
        procedure :: apply => jacobian_apply
    end type

    type, extends(real_linear_operator_t) :: inverse_t
        type(fa_factor_t) :: factor
        logical :: ready = .false.
    contains
        procedure :: apply => inverse_apply
    end type
contains

    !> Classical coefficients of a hydrogen plasma, Braginskii: 3.2 n T tau_e/m_e
    !> and 3.9 n T tau_i/m_i.
    subroutine heat_coulomb(model, lnlambda)
        type(heat_model_t), intent(inout) :: model
        real(dp), intent(in) :: lnlambda
        real(dp) :: k
        call spitzer_kappa0(lnlambda, qe, coulomb_si, m_e, k)
        model%kap0(1) = k*qe**3.5_dp
        model%kap0(2) = model%kap0(1)*3.9_dp/3.2_dp*sqrt(2*m_e/model%mass(2))
        model%power = 2.5_dp
        model%tau0 = k*m_e/3.2_dp*qe**1.5_dp
    end subroutine heat_coulomb

    !> Temperatures z in front of the wall and powers f into it for a leg that
    !> ends there, with derivatives in (ln n, ln Te, ln Ti) of the node. The
    !> conduction to the wall equals the flux through the sheath.
    subroutine wall_state(model, m, l, ln, y, z, f, df, ok)
        type(heat_model_t), intent(in) :: model
        type(fa_mesh_t), intent(in) :: m
        integer, intent(in) :: l
        real(dp), intent(in) :: ln, y(2)
        real(dp), intent(out) :: z(2), f(2), df(2, 3)
        logical, intent(out) :: ok
        real(dp) :: g(2), dg(2, 5), h, dh(5), a(2, 2), d(2), dz(2, 3), det, end_area, r(2)
        integer :: it, s
        z = y - 1
        ! The flux tube has the cross section area at the mean field; at the wall the
        ! flux through it is that of the field there.
        end_area = m%area(l)*m%bmean(l)/m%bend(l)
        ok = .false.
        do it = 1, 200
            call sheath_heat(ln, y(1), y(2), z(1), z(2), model%gamma(1), model%gamma(2), qe, &
                model%mass(2), end_area, g(1), dg(1, 1), dg(1, 2), dg(1, 3), dg(1, 4), dg(1, 5), &
                g(2), dg(2, 1), dg(2, 2), dg(2, 3), dg(2, 4), dg(2, 5))
            ! ln h - ln g falls steadily with z and tends to -infinity at z = y.
            do s = 1, 2
                call parallel_heat(ln, ln, y(s), z(s), model%kap0(s), model%power(s), qe, &
                    model%mass(s), model%limit(s), model%length, m%length(l), m%area(l), 1.0_dp, &
                    h, dh(1), dh(2), dh(3), dh(4))
                if (.not. h > 0) return
                r(s) = log(h/g(s))
                a(s, :) = -dg(s, 4:5)/g(s)
                a(s, s) = a(s, s) + dh(4)/h
                dz(s, :) = -dg(s, 1:3)/g(s)
                dz(s, 1) = dz(s, 1) + (dh(1) + dh(2))/h
                dz(s, 1 + s) = dz(s, 1 + s) + dh(3)/h
            end do
            det = a(1, 1)*a(2, 2) - a(1, 2)*a(2, 1)
            d = -[a(2, 2)*r(1) - a(1, 2)*r(2), a(1, 1)*r(2) - a(2, 1)*r(1)]/det
            if (.not. all(ieee_is_finite(d))) return
            z = min(z + d*min(1.0_dp, 2/max(maxval(abs(d)), tiny(1.0_dp))), (9*y + z)/10)
            if (maxval(abs(d)) < 1e-13_dp) exit
        end do
        ok = maxval(abs(d)) < 1e-9_dp
        f = g
        do s = 1, 3
            d = -[a(2, 2)*dz(1, s) - a(1, 2)*dz(2, s), a(1, 1)*dz(2, s) - a(2, 1)*dz(1, s)]/det
            df(:, s) = dg(:, s) + dg(:, 4)*d(1) + dg(:, 5)*d(2)
        end do
    end subroutine wall_state

    !> Net power that leaves each node [W], size 2 n with electrons first, and
    !> its derivative. d_chi is the derivative in the logarithm of all chi of
    !> one species.
    subroutine heat_residual(m, model, y, r, ok, jac, wall, side, exchange, d_chi)
        type(fa_mesh_t), intent(in) :: m
        type(heat_model_t), intent(in) :: model
        real(dp), intent(in) :: y(:, :)
        real(dp), intent(out) :: r(:)
        logical, intent(out) :: ok
        type(csc_t), intent(out), optional :: jac
        real(dp), intent(out), optional :: wall(:, :), side(2), exchange, d_chi(:, :)
        type(csc_t) :: far, step, back, part(2)
        type(fortsparse_status_t) :: st
        real(dp), allocatable :: yf(:), lf(:), f(:), fa(:), fb(:), v(:), dw(:, :, :), &
            w(:, :), t(:), cross(:, :), flow(:, :)
        integer, allocatable :: row(:), col(:), rl(:), rn(:)
        real(dp) :: d(5), e(5), h(4), z(2), u(2, 3), dcy
        integer :: s, l, a, q, k, j, n, nw, bad, o, i
        n = m%n
        allocate (yf(m%nlegs), lf(m%nlegs), f(m%nlegs), fa(m%nlegs), fb(m%nlegs))
        allocate (w(2, m%nlegs), dw(2, 2, m%nlegs), cross(5, m%nlinks), flow(2*n, 2))
        r = 0; w = 0; dw = 0; flow = 0
        if (present(d_chi)) d_chi = 0
        nw = size(m%node)
        q = 0
        if (present(jac)) then
            allocate (row(2*(9*m%nlinks + 2*m%nlegs + 2*n)))
            allocate (col(size(row)), v(size(row)))
        end if
        bad = 0
        !$omp parallel do schedule(dynamic, 64) private(z, u, ok) reduction(+:bad)
        do l = 1, m%nlegs
            if (m%tri(l) == 0) cycle
            call wall_state(model, m, l, model%ln_n(m%from(l)), y(:, m%from(l)), z, w(:, l), u, &
                ok)
            dw(:, :, l) = u(:, 2:3)
            if (.not. ok) bad = bad + 1
        end do
        ok = bad == 0
        if (.not. ok) return
        do l = 1, m%nlegs
            if (m%tri(l) == 0) cycle
            a = m%from(l)
            do s = 1, 2
                r((s - 1)*n + a) = r((s - 1)*n + a) + w(s, l)
                if (.not. present(jac)) cycle
                call put((s - 1)*n + a, a, dw(s, 1, l))
                call put((s - 1)*n + a, n + a, dw(s, 2, l))
            end do
        end do
        do s = 1, 2
            o = (s - 1)*n
            !$omp parallel do private(k, a)
            do l = 1, m%nlegs
                yf(l) = 0; lf(l) = 0; f(l) = 0; fa(l) = 0; fb(l) = 0
                if (m%tri(l) > 0) cycle
                a = m%from(l)
                do k = m%first(l), m%first(l + 1) - 1
                    yf(l) = yf(l) + m%weight(k)*y(s, m%node(k))
                    lf(l) = lf(l) + m%weight(k)*model%ln_n(m%node(k))
                end do
                call parallel_heat(model%ln_n(a), lf(l), y(s, a), yf(l), model%kap0(s), &
                    model%power(s), qe, model%mass(s), model%limit(s), model%length, &
                    m%length(l), m%area(l), 0.5_dp, f(l), h(1), h(2), fa(l), fb(l))
            end do
            do l = 1, m%nlegs
                if (m%tri(l) > 0) cycle
                a = m%from(l)
                r(o + a) = r(o + a) + f(l)
                do k = m%first(l), m%first(l + 1) - 1
                    r(o + m%node(k)) = r(o + m%node(k)) - m%weight(k)*f(l)
                end do
            end do
            if (present(jac)) then
                ! Rows of G are node minus far end, so the parallel part is G^T dF.
                allocate (rl(m%nlegs + nw), rn(m%nlegs + nw), t(m%nlegs + nw))
                do l = 1, m%nlegs
                    rl(l) = l; rn(l) = m%from(l)
                    rl(m%nlegs + m%first(l):m%nlegs + m%first(l + 1) - 1) = l
                end do
                rn(m%nlegs + 1:) = m%node
                t(:m%nlegs) = 1; t(m%nlegs + 1:) = -m%weight
                where (m%tri > 0) t(:m%nlegs) = 0
                call csc_from_triplet(m%nlegs, n, rl, rn, t, step, st)
                do l = 1, m%nlegs
                    t(l) = fa(l)
                    do k = m%first(l), m%first(l + 1) - 1
                        t(m%nlegs + k) = m%weight(k)*fb(l)
                    end do
                end do
                call csc_from_triplet(m%nlegs, n, rl, rn, t, far, st)
                call csc_transpose(step, back, st)
                call csc_matmul(back, far, part(s), st)
                deallocate (rl, rn, t)
            end if
            do i = 1, m%nlinks
                a = m%link(1, i); j = m%link(2, i); k = m%link(3, i)
                if (j == 0) j = a
                if (k == 0) k = a
                call cross_heat(model%ln_n(a), y(s, a), y(s, j), y(s, k), model%chi(s, a), qe, &
                    m%c(1, i), m%c(2, i), m%c(3, i), d(1), d(2), d(3), d(4), d(5), e(1), e(2), &
                    e(3), e(4), e(5))
                flow(o + a, s) = flow(o + a, s) + d(1) + e(1)
                flow(o + j, s) = flow(o + j, s) - d(1)
                flow(o + k, s) = flow(o + k, s) - e(1)
                if (.not. present(jac)) cycle
                call put(o + a, o + a, d(3) + e(3))
                call put(o + a, o + j, d(4) + e(4))
                call put(o + a, o + k, d(5) + e(5))
                call put(o + j, o + a, -d(3))
                call put(o + j, o + j, -d(4))
                call put(o + j, o + k, -d(5))
                call put(o + k, o + a, -e(3))
                call put(o + k, o + j, -e(4))
                call put(o + k, o + k, -e(5))
            end do
            if (present(side)) side(s) = 0
            if (model%decay > 0) then
                do a = 1, n
                    if (m%side(a) <= 0) cycle
                    dcy = m%side(a)/model%decay
                    call cross_heat(model%ln_n(a), y(s, a), -700.0_dp, -700.0_dp, &
                        model%chi(s, a), qe, dcy, 0.0_dp, 0.0_dp, d(1), d(2), d(3), d(4), d(5), &
                        e(1), e(2), e(3), e(4), e(5))
                    flow(o + a, s) = flow(o + a, s) + d(1)
                    if (present(side)) side(s) = side(s) + d(1)
                    if (present(jac)) call put(o + a, o + a, d(3))
                end do
            end if
            r(o + 1:o + n) = r(o + 1:o + n) + flow(o + 1:o + n, s) - model%heat(s, :)
        end do
        if (present(exchange)) exchange = 0
        if (model%tau0 > 0) then
            do a = 1, n
                call ion_electron_exchange(model%ln_n(a), y(1, a), y(2, a), qe, model%mass(1), &
                    model%mass(2), model%tau0, h(1), h(2), h(3), h(4))
                h = h*m%vol(a)
                r(a) = r(a) + h(1)
                r(n + a) = r(n + a) - h(1)
                if (present(exchange)) exchange = exchange + h(1)
                if (.not. present(jac)) cycle
                call put(a, a, h(3)); call put(a, n + a, h(4))
                call put(n + a, a, -h(3)); call put(n + a, n + a, -h(4))
            end do
        end if
        if (present(d_chi)) d_chi = flow
        if (present(wall)) wall = w
        if (present(jac)) then
            call join(jac)
            call hold(jac)
        end if
        if (allocated(model%fixed)) then
            do s = 1, 2
                where (model%fixed) r((s - 1)*n + 1:s*n) = y(s, :) - model%value(s, :)
                if (.not. present(d_chi)) cycle
                do i = 1, 2
                    where (model%fixed) d_chi((s - 1)*n + 1:s*n, i) = 0
                end do
            end do
        end if
        ok = all(ieee_is_finite(r))
    contains
        subroutine put(i1, j1, value)
            integer, intent(in) :: i1, j1
            real(dp), intent(in) :: value
            q = q + 1
            row(q) = i1; col(q) = j1; v(q) = value
        end subroutine put

        subroutine join(a1)
            type(csc_t), intent(out) :: a1
            integer, allocatable :: ri(:), ci(:)
            real(dp), allocatable :: vi(:)
            integer :: p, c1, s1, total
            total = q + size(part(1)%val) + size(part(2)%val)
            allocate (ri(total), ci(total), vi(total))
            ri(:q) = row(:q); ci(:q) = col(:q); vi(:q) = v(:q)
            p = q
            do s1 = 1, 2
                do c1 = 1, n
                    do k = part(s1)%col_ptr(c1), part(s1)%col_ptr(c1 + 1) - 1
                        p = p + 1
                        ri(p) = (s1 - 1)*n + part(s1)%row_idx(k)
                        ci(p) = (s1 - 1)*n + c1
                        vi(p) = part(s1)%val(k)
                    end do
                end do
            end do
            call csc_from_triplet(2*n, 2*n, ri, ci, vi, a1, st)
        end subroutine join

        subroutine hold(a1)
            type(csc_t), intent(inout) :: a1
            integer :: c1, r1
            if (.not. allocated(model%fixed)) return
            do c1 = 1, 2*n
                do k = a1%col_ptr(c1), a1%col_ptr(c1 + 1) - 1
                    r1 = a1%row_idx(k)
                    if (model%fixed(1 + mod(r1 - 1, n))) a1%val(k) = merge(1.0_dp, 0.0_dp, &
                        r1 == c1)
                end do
            end do
        end subroutine hold
    end subroutine heat_residual

    subroutine heat_solve(m, model, state, status, tolerance, max_iterations, verbose)
        type(fa_mesh_t), intent(in) :: m
        type(heat_model_t), intent(in) :: model
        type(heat_state_t), intent(inout) :: state
        integer, intent(out) :: status
        real(dp), intent(in), optional :: tolerance
        integer, intent(in), optional :: max_iterations
        logical, intent(in), optional :: verbose
        type(jacobian_t) :: jac
        type(inverse_t) :: inverse
        real(dp), allocatable :: r(:), d(:)
        real(dp) :: tol
        integer(8) :: c0, c1, rate
        integer :: it, limit
        logical :: ok
        status = HEAT_BAD_INPUT
        tol = 1e-9_dp; limit = 60
        if (present(tolerance)) tol = tolerance
        if (present(max_iterations)) limit = max_iterations
        if (.not. (allocated(model%ln_n) .and. allocated(model%chi) .and. &
            allocated(model%heat) .and. allocated(state%y))) return
        if (any(model%chi < 0) .or. any(model%kap0 < 0) .or. model%length <= 0) return
        call system_clock(c0, rate)
        allocate (r(2*m%n), d(2*m%n))
        if (allocated(state%wall)) deallocate (state%wall)
        allocate (state%wall(2, m%nlegs))
        state%factors = 0; state%krylov = 0
        do it = 1, limit
            call heat_residual(m, model, state%y, r, ok, jac=jac%a)
            if (.not. ok) exit
            status = HEAT_FACTOR
            call newton_step(m, jac, inverse, -r, d, state, ok)
            if (.not. ok) return
            state%change = maxval(abs(d))
            state%iterations = it
            if (.not. ieee_is_finite(state%change)) exit
            if (present(verbose)) then
                if (verbose) print '(a, i4, 2es12.3, 2i5)', ' newton', it, state%change, &
                    norm2(r), state%krylov, state%factors
            end if
            state%y = state%y + reshape(d, [2, m%n], order=[2, 1])*min(1.0_dp, 1/state%change)
            if (state%change < tol) exit
        end do
        status = HEAT_NO_CONVERGENCE
        call system_clock(c1)
        state%seconds = real(c1 - c0, dp)/rate
        call heat_residual(m, model, state%y, r, ok, wall=state%wall, side=state%side, &
            exchange=state%exchange)
        if (.not. ok .or. state%change >= tol) return
        state%defect = sum(r)
        if (allocated(model%fixed)) state%defect = sum(pack(r(:m%n) + r(m%n + 1:), &
            .not. model%fixed))
        status = HEAT_OK
    end subroutine heat_solve

    !> Solve jac d = b. The factors of an earlier matrix serve as long as they converge
    !> within a few iterations.
    subroutine newton_step(m, jac, inverse, b, d, state, ok)
        type(fa_mesh_t), intent(in) :: m
        type(jacobian_t), intent(inout) :: jac
        type(inverse_t), intent(inout) :: inverse
        real(dp), intent(in) :: b(:)
        real(dp), intent(out) :: d(:)
        type(heat_state_t), intent(inout) :: state
        logical, intent(out) :: ok
        real(dp), parameter :: tolerance = 1e-7_dp
        integer, parameter :: reuse = 15, most = 100
        real(dp) :: residual, scale, c(size(b))
        integer :: info, its, s, attempt
        ok = .true.
        d = 0
        call eliminate(jac%a, b, c)
        scale = norm2(c)
        if (.not. scale > 0) return
        do attempt = merge(1, 2, inverse%ready), 2
            if (.not. inverse%ready) then
                call factor_build(inverse%factor, m, jac%a, ok)
                if (.not. ok) return
                state%factors = state%factors + 1
            end if
            its = merge(reuse, most, inverse%ready)
            inverse%ready = .true.
            call real_fgmres(jac, inverse, c/scale, d, tolerance, its, min(its, 60), info, s, &
                residual)
            state%krylov = state%krylov + s
            ! Rounding of the stiff parallel terms bounds the reduction of a residual that
            ! is already small. Newton repeats an inexact step.
            ok = info == KRYLOV_OK .or. (attempt == 2 .and. residual < 1e-2_dp)
            if (ok) d = scale*d
            if (ok) return
            d = 0
            inverse%ready = .false.
        end do
    end subroutine newton_step

    !> An unknown whose row holds the diagonal only is known. Its column moves to the
    !> right-hand side.
    subroutine eliminate(a, b, c)
        type(csc_t), intent(inout) :: a
        real(dp), intent(in) :: b(:)
        real(dp), intent(out) :: c(:)
        real(dp) :: diagonal(size(b)), known(size(b))
        logical :: alone(size(b))
        integer :: j, k
        alone = .true.
        do j = 1, a%ncol
            do k = a%col_ptr(j), a%col_ptr(j + 1) - 1
                if (a%row_idx(k) == j) diagonal(j) = a%val(k)
                if (a%row_idx(k) /= j .and. abs(a%val(k)) > 0) alone(a%row_idx(k)) = .false.
            end do
        end do
        known = 0
        where (alone) known = b/diagonal
        c = b - csc_matvec(a, known)
        where (alone) c = b
        do j = 1, a%ncol
            if (.not. alone(j)) cycle
            do k = a%col_ptr(j), a%col_ptr(j + 1) - 1
                if (a%row_idx(k) /= j) a%val(k) = 0
            end do
        end do
    end subroutine eliminate

    subroutine jacobian_apply(self, input, output)
        class(jacobian_t), intent(inout) :: self
        real(dp), intent(in) :: input(:)
        real(dp), intent(out) :: output(:)
        output = csc_matvec(self%a, input)
    end subroutine jacobian_apply

    subroutine inverse_apply(self, input, output)
        class(inverse_t), intent(inout) :: self
        real(dp), intent(in) :: input(:)
        real(dp), intent(out) :: output(:)
        call factor_apply(self%factor, input, output)
    end subroutine inverse_apply

    !> Derivative of the solution in ln chi_e and ln chi_i, dy(species, node, 1:2).
    subroutine heat_response(m, model, state, dy, status)
        type(fa_mesh_t), intent(in) :: m
        type(heat_model_t), intent(in) :: model
        type(heat_state_t), intent(inout) :: state
        real(dp), intent(out) :: dy(:, :, :)
        integer, intent(out) :: status
        type(jacobian_t) :: jac
        type(inverse_t) :: inverse
        real(dp) :: r(2*m%n), d(2*m%n, 2), x(2*m%n)
        integer :: s
        logical :: ok
        status = HEAT_FACTOR
        call heat_residual(m, model, state%y, r, ok, jac=jac%a, d_chi=d)
        if (.not. ok) return
        do s = 1, 2
            call newton_step(m, jac, inverse, -d(:, s), x, state, ok)
            if (.not. ok) return
            dy(:, :, s) = reshape(x, [2, m%n], order=[2, 1])
        end do
        status = HEAT_OK
    end subroutine heat_response

end module milca_heat_3d
