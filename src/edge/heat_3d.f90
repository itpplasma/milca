!> Steady electron and ion heat balance on the field-aligned mesh, from the
!> axis to the wall (docs/transport-3d.md). Tokamak, stellarator, limiter and
!> divertor differ in the mesh only. The unknowns are the logarithms of the
!> temperatures in eV. One Newton iteration with the exact Jacobian solves
!> all nodes together.
module milca_heat_3d
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortsparse, only: csc_t, csc_from_triplet, csc_matmul, csc_transpose, fortsparse_status_t
    use milca_edge_background_leaves, only: spitzer_kappa0
    use milca_species, only: qe => elementary_charge_si, m_e => electron_mass_si, coulomb_si
    use milca_edge_transport_leaves, only: parallel_heat, cross_heat, sheath_heat, &
        ion_electron_exchange, slow_collisions
    use milca_field_aligned_mesh, only: fa_mesh_t
    use milca_field_aligned_solver, only: fa_solver_t, solver_solve
    implicit none
    private
    public :: heat_model_t, heat_state_t, heat_coulomb, coulomb_ratio, heat_solve, heat_residual, &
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
        !> Form of the limits of heat and stress at x times the limit, 0: 1/(1 + x^2)^(1/2),
        !> 1: 1/(1 + x).
        real(dp) :: limit_form = 0
        !> The limit of the electrons holds for their thermal force too.
        logical :: limit_force = .false.
        !> The density at the wall follows from the momentum on the way there. Otherwise it is that
        !> of the node, and the ions leave with the speed of sound even if they were faster.
        logical :: wall_momentum = .true.
        !> Momentum leaves through a plate with the mean speed of the last cell and the plate and not
        !> with that of the plate.
        logical :: mean_speed = .false.
        !> The flow along the field carries the density upstream and not the mean flux of both ends.
        logical :: upstream_density = .false.
        !> Share of the first-order part of (12) between similar ends, 1 as written there.
        real(dp) :: damping = 1
        !> The same length per node instead.
        real(dp), allocatable :: free(:)
        real(dp) :: mass(2) = [m_e, 3.3435837768e-27_dp]
        !> Heat transmission of the sheath.
        real(dp) :: gamma(2) = [4.5_dp, 2.5_dp]
        !> Collision time of electrons tau0 T^(3/2)/n, 0 without exchange.
        real(dp) :: tau0 = 0
        !> Share of that exchange per node, 1 if not allocated.
        real(dp), allocatable :: coupled(:)
        !> Coulomb logarithm of kap0 and tau0 over that at each node. If allocated, the solver
        !> renews it before each step and holds it within.
        real(dp), allocatable :: log_ratio(:)
        !> That logarithm is the one of cold electrons at every temperature.
        logical :: cold_log = .false.
        !> With an impurity the logarithms of the electrons and of the ions of all kinds per ion
        !> of the fuel, and the factors of the conduction of electrons and ions along the field, of
        !> the conductivity, of the exchange of heat and of the thermal force, each per node. heavy is
        !> the mass of all ions per ion of the fuel over that of this ion.
        real(dp), allocatable :: rich(:, :), mixed(:, :), heavy(:)
        !> Few collisions of the ions on closed surfaces weaken their conduction along the field
        !> (1) and their stress (2). surface has the inverse aspect ratio and the length of the
        !> field line per poloidal turn over 2 pi [m] per node, 0 on open lines.
        logical :: slow(2) = .false.
        real(dp), allocatable :: surface(:, :)
        !> Their factors per node, renewed as log_ratio is: conduction, stress and its part that
        !> the heat flux drives.
        real(dp), allocatable :: weak(:, :)
        !> Decay length of the temperature at the side of the wall [m], 0: no loss.
        real(dp) :: decay = 0
        real(dp), allocatable :: ln_n(:)
        real(dp), allocatable :: chi(:, :)     !< (species, node) [m^2/s]
        real(dp), allocatable :: heat(:, :)    !< (species, node) [W]
        !> Nodes with given temperature.
        logical, allocatable :: fixed(:)
        real(dp), allocatable :: value(:, :)   !< ln(T/eV) there
    contains
        procedure :: over => free_length
        procedure :: clog => log_ratio_at
        procedure :: renew_log
        procedure :: renew_weak
        procedure :: weaker => weak_at
        procedure :: richer => rich_at
        procedure :: mixing => mixed_at
        procedure :: ion_mass => mass_at
        procedure :: force => force_at
        procedure :: force_limit
        procedure :: to_ions => exchange_at
    end type

    type :: heat_state_t
        real(dp), allocatable :: y(:, :)       !< ln(T/eV), (species, node)
        real(dp), allocatable :: wall(:, :)    !< power into the wall per leg [W]
        real(dp) :: side(2) = 0, exchange = 0, defect = 0
        integer :: iterations = 0, factors = 0, krylov = 0
        real(dp) :: change = huge(1.0_dp), seconds = 0
    end type

contains

    pure real(dp) function free_length(self, a) result(length)
        class(heat_model_t), intent(in) :: self
        integer, intent(in) :: a
        length = self%length
        if (allocated(self%free)) length = self%free(a)
    end function free_length

    !> Heat from electrons to ions at node a [W/m^3] and its derivatives in ln n, ln Te, ln Ti.
    pure function exchange_at(self, a, ln, ye, yi) result(h)
        class(heat_model_t), intent(in) :: self
        integer, intent(in) :: a
        real(dp), intent(in) :: ln, ye, yi
        real(dp) :: h(4)
        h = 0
        if (.not. self%tau0 > 0) return
        call ion_electron_exchange(ln, ye, yi, qe, self%mass(1), self%mass(2), &
            self%tau0*self%clog(a), h(1), h(2), h(3), h(4))
        if (allocated(self%coupled)) h = self%coupled(a)*h
        h = self%mixing(4, a)*h
    end function exchange_at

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

    !> Logarithm that belongs to tau0 over that of electrons with ions of charge 1 at ln Te
    !> and ln n [NRL Plasma Formulary]. Below e^2 eV the classical distance of closest
    !> approach replaces the wavelength of the electron, with cold at every temperature.
    elemental real(dp) function coulomb_ratio(tau0, lt, ln, cold) result(ratio)
        real(dp), intent(in) :: tau0, lt, ln
        logical, intent(in) :: cold
        real(dp), parameter :: per_cm3 = 1e-6_dp
        real(dp) :: held, k
        call spitzer_kappa0(1.0_dp, qe, coulomb_si, m_e, k)
        held = k*m_e/3.2_dp*qe**1.5_dp/tau0
        ratio = held/max(24 - (ln + log(per_cm3))/2 + lt + merge(lt/2 - 1, &
            min(0.0_dp, lt/2 - 1), cold), 2.0_dp)
    end function coulomb_ratio

    !> log_ratio, where it is in use, for the plasma ln Te and ln n of the fuel.
    pure subroutine renew_log(self, lt, ln)
        class(heat_model_t), intent(inout) :: self
        real(dp), intent(in) :: lt(:), ln(:)
        integer :: a
        if (.not. allocated(self%log_ratio)) return
        do a = 1, size(lt)
            self%log_ratio(a) = coulomb_ratio(self%tau0, lt(a), ln(a) + self%richer(1, a), &
                self%cold_log)
        end do
    end subroutine renew_log

    !> weak, where surfaces are given, for the plasma ln Ti and ln n of the fuel with the
    !> logarithm of log_ratio.
    pure subroutine renew_weak(self, li, ln)
        class(heat_model_t), intent(inout) :: self
        real(dp), intent(in) :: li(:), ln(:)
        real(dp) :: f(3), dn(3), dt(3)
        integer :: a
        if (.not. allocated(self%surface)) return
        if (.not. allocated(self%weak)) allocate (self%weak(3, size(li)))
        do a = 1, size(li)
            f = 1
            if (self%surface(1, a) > 0) call slow_collisions(ln(a), li(a), self%surface(1, a), &
                self%surface(2, a), self%tau0*sqrt(2*self%mass(2)/self%mass(1))*self%clog(a)* &
                self%mixing(2, a), self%mass(2), qe, f(1), dn(1), dt(1), &
                f(2), dn(2), dt(2), f(3), dn(3), dt(3))
            self%weak(:, a) = merge(f, 1.0_dp, [self%slow(1), self%slow(2), self%slow(2)])
        end do
    end subroutine renew_weak

    pure real(dp) function weak_at(self, k, a)
        class(heat_model_t), intent(in) :: self
        integer, intent(in) :: k, a
        weak_at = 1
        if (allocated(self%weak)) weak_at = self%weak(k, a)
    end function weak_at

    !> The ratio at the node a, 1 with the same logarithm everywhere.
    pure real(dp) function log_ratio_at(self, a) result(ratio)
        class(heat_model_t), intent(in) :: self
        integer, intent(in) :: a
        ratio = 1
        if (allocated(self%log_ratio)) ratio = self%log_ratio(a)
    end function log_ratio_at

    pure real(dp) function rich_at(self, s, a)
        class(heat_model_t), intent(in) :: self
        integer, intent(in) :: s, a
        rich_at = 0
        if (allocated(self%rich)) rich_at = self%rich(s, a)
    end function rich_at

    pure real(dp) function mixed_at(self, k, a)
        class(heat_model_t), intent(in) :: self
        integer, intent(in) :: k, a
        mixed_at = 1
        if (allocated(self%mixed)) mixed_at = self%mixed(k, a)
    end function mixed_at

    !> Mass [kg] of all ions per ion of the fuel, which moves with them.
    pure real(dp) function mass_at(self, a)
        class(heat_model_t), intent(in) :: self
        integer, intent(in) :: a
        mass_at = self%mass(2)
        if (allocated(self%heavy)) mass_at = self%heavy(a)*mass_at
    end function mass_at

    !> Thermal force of the electrons at node a.
    pure real(dp) function force_at(self, a)
        class(heat_model_t), intent(in) :: self
        integer, intent(in) :: a
        force_at = 0.71_dp*self%mixing(5, a)
    end function force_at

    !> Share of n v T that limits the thermal force.
    pure real(dp) function force_limit(self)
        class(heat_model_t), intent(in) :: self
        force_limit = merge(self%limit(1), 1e30_dp, self%limit_force)
    end function force_limit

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
                call parallel_heat(ln, ln, y(s), z(s), model%kap0(s)*model%clog(m%from(l)), &
                    model%power(s), qe, &
                    model%mass(s), model%limit(s), model%over(m%from(l)), m%length(l), m%area(l), &
                    1.0_dp, model%limit_form, h, dh(1), dh(2), dh(3), dh(4))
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
            allocate (row(2*(9*m%nlinks + 2*m%nlegs + 3*n)))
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
                ! The hot side limits the flux. With a mean the flux would grow with the
                ! temperature of the cold side.
                call parallel_heat(model%ln_n(a), lf(l), y(s, a), yf(l), &
                    model%kap0(s)*model%clog(a), model%power(s), qe, model%mass(s), &
                    model%limit(s), model%over(a), m%length(l), m%area(l), merge(1.0_dp, 0.0_dp, y(s, a) > yf(l)), &
                    model%limit_form, f(l), &
                    h(1), h(2), fa(l), fb(l))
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
                h = m%vol(a)*model%to_ions(a, model%ln_n(a), y(1, a), y(2, a))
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
        type(csc_t) :: jac
        type(fa_solver_t) :: solver
        type(heat_model_t) :: now
        real(dp), allocatable :: r(:), d(:), store(:)
        real(dp) :: tol, step
        integer(8) :: c0, c1, rate
        integer :: it, limit, s, j, k
        logical :: ok
        status = HEAT_BAD_INPUT
        tol = 1e-9_dp; limit = 60
        if (present(tolerance)) tol = tolerance
        if (present(max_iterations)) limit = max_iterations
        if (.not. (allocated(model%ln_n) .and. allocated(model%chi) .and. &
            allocated(model%heat) .and. allocated(state%y))) return
        if (any(model%chi < 0) .or. any(model%kap0 < 0) .or. model%length <= 0) return
        if (allocated(model%free)) then
            if (size(model%free) /= m%n .or. any(model%free <= 0)) return
        end if
        call system_clock(c0, rate)
        allocate (r(2*m%n), d(2*m%n), store(2*m%n))
        step = 1e30_dp
        solver%common = model%tau0 > 0
        if (allocated(state%wall)) deallocate (state%wall)
        allocate (state%wall(2, m%nlegs))
        state%factors = 0; state%krylov = 0
        now = model
        do it = 1, limit
            call now%renew_log(state%y(1, :), model%ln_n)
            call heat_residual(m, now, state%y, r, ok, jac=jac)
            if (.not. ok) exit
            ! Heat capacity over a time step. Newton tries the steady state at once. If that
            ! is far, the plasma evolves with a step that grows without bound.
            do s = 1, 2
                store((s - 1)*m%n + 1:s*m%n) = 1.5_dp*qe*m%vol*exp(model%ln_n + state%y(s, :))
            end do
            if (allocated(model%fixed)) then
                where ([model%fixed, model%fixed]) store = 0
            end if
            do j = 1, jac%ncol
                do k = jac%col_ptr(j), jac%col_ptr(j + 1) - 1
                    if (jac%row_idx(k) == j) jac%val(k) = jac%val(k) + store(j)/step
                end do
            end do
            status = HEAT_FACTOR
            call solver_solve(solver, m, jac, -r, d, ok)
            if (.not. ok) return
            state%krylov = solver%steps; state%factors = solver%factors
            state%change = maxval(abs(d))
            state%iterations = it
            if (.not. ieee_is_finite(state%change)) exit
            if (present(verbose)) then
                if (verbose) print '(a, i4, 3es12.3, 2i5)', ' newton', it, state%change, &
                    norm2(r), step, state%krylov, state%factors
            end if
            if (it == 1 .and. state%change > 2) then
                step = 1e-3_dp
                cycle
            end if
            ! Conduction is linear in T^(7/2), its loss exponential in ln T. Heating follows
            ! the first, cooling the second, and neither overshoots.
            where (d > 0)
                d = log(1 + 3.5_dp*d)/3.5_dp
            elsewhere
                d = max(d, -1.0_dp)
            end where
            state%y = state%y + reshape(d, [2, m%n], order=[2, 1])
            if (state%change < tol .and. step > 1e3_dp) exit
            if (state%change > 2) step = min(step, 1e-2_dp)
            step = min(max(step*min(1/state%change, 30.0_dp), 1e-4_dp), 1e30_dp)
        end do
        status = HEAT_NO_CONVERGENCE
        call system_clock(c1)
        state%seconds = real(c1 - c0, dp)/rate
        call heat_residual(m, now, state%y, r, ok, wall=state%wall, side=state%side, &
            exchange=state%exchange)
        if (.not. ok .or. state%change >= tol) return
        state%defect = sum(r)
        if (allocated(model%fixed)) state%defect = sum(pack(r(:m%n) + r(m%n + 1:), &
            .not. model%fixed))
        status = HEAT_OK
    end subroutine heat_solve

    !> Derivative of the solution in ln chi_e and ln chi_i, dy(species, node, 1:2).
    subroutine heat_response(m, model, state, dy, status)
        type(fa_mesh_t), intent(in) :: m
        type(heat_model_t), intent(in) :: model
        type(heat_state_t), intent(inout) :: state
        real(dp), intent(out) :: dy(:, :, :)
        integer, intent(out) :: status
        type(csc_t) :: jac
        type(fa_solver_t) :: solver
        type(heat_model_t) :: now
        real(dp) :: r(2*m%n), d(2*m%n, 2), x(2*m%n)
        integer :: s
        logical :: ok
        status = HEAT_FACTOR
        solver%common = model%tau0 > 0
        now = model
        call now%renew_log(state%y(1, :), model%ln_n)
        call heat_residual(m, now, state%y, r, ok, jac=jac, d_chi=d)
        if (.not. ok) return
        do s = 1, 2
            call solver_solve(solver, m, jac, -d(:, s), x, ok)
            if (.not. ok) return
            dy(:, :, s) = reshape(x, [2, m%n], order=[2, 1])
        end do
        status = HEAT_OK
    end subroutine heat_response

end module milca_heat_3d
