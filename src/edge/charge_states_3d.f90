!> Charge states of an impurity on the field-aligned mesh (docs/transport-3d.md).
!>
!> Every charge k = 1..Z has a density that the plasma drags along the field, that the
!> electric field and the temperature gradients push, and that diffuses. Ionisation and
!> recombination couple neighbours. The balance is linear, one solution gives all charges.
!> mixture gives what the impurity changes in the plasma.
module milca_charge_states_3d
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortsparse, only: csc_t, csc_from_triplet, csc_matmul, csc_matvec, csc_transpose, &
        fortsparse_status_t
    use milca_edge_impurity_leaves, only: impurity_force_coefficients, impurity_friction_time, &
        impurity_fluid_force, impurity_inertia
    use milca_field_aligned_mesh, only: fa_mesh_t
    use milca_field_aligned_solver, only: fa_solver_t, solver_solve
    use milca_flow_3d, only: speed, volt, drift_through, surface_stencil, plate_slip
    use milca_transport_profiles, only: fa_diffusion
    implicit none
    private
    public :: impurity_t, charge_states_solve, charge_drift, mixture

    real(dp), parameter :: qe = 1.602176634e-19_dp, amu = 1.66053906892e-27_dp

    type :: impurity_t
        !> Masses of the impurity and of the main ions [u], logarithm for their collisions.
        real(dp) :: mass = 12.011_dp, ion = 2.014_dp, coulomb_log = 15
        !> coulomb_log over the logarithm at the nodes as in heat_model_t, 1 if absent.
        real(dp), allocatable :: log_ratio(:)
        !> Longest mean free path [m] at the nodes, beyond which the ions stream freely.
        real(dp), allocatable :: length(:)
        !> Decay length [m] of the density beside the plasma, 0 without loss to that side.
        real(dp) :: decay = 0
        !> Area [m^2] per node through which the ions leave with the speed of sound, none if
        !> absent, and that speed [m/s], without the impurity if absent.
        real(dp), allocatable :: leak(:), sound(:)
        !> Ionisation of k = 1..Z-1 to k + 1 and recombination back [m^3/s], charge and node.
        real(dp), allocatable :: ionisation(:, :), recombination(:, :)
        !> Diffusivity across the field [m^2/s] and ions of charge 1 made per time [1/s].
        real(dp), allocatable :: d(:), source(:)
        !> Nodes on lines that do not reach a wall. Temperatures are constant there along the
        !> field up to the error of the interpolation, which the thermal force would multiply
        !> by up to 3 Z^2. Flow and forces are left out.
        logical, allocatable :: closed(:)
        !> Logarithm of the electrons per main ion, whose pressure the field along itself balances,
        !> 0 if absent. Without it a place that the impurity has emptied of main ions would attract
        !> still more of its charges.
        real(dp), allocatable :: rich(:)
        !> Strength of the drifts at the nodes, none if absent. They need the potential in y.
        real(dp), allocatable :: drift(:)
        !> Nodes that share one density of every charge, none if absent. Behind the inner surface
        !> of a cut plasma the potential follows from no balance, and ions that drifted in it
        !> alone would pile up.
        logical, allocatable :: core(:)
        !> What flight takes along: the inertia of the charges and their friction on each other.
        logical :: inertia = .true., mutual = .false.
        !> Faces m%rim that the drifts pass, those not 0, as in milca_flow_3d. None if absent.
        integer, allocatable :: passing(:), beside(:, :)
        real(dp), allocatable :: share(:, :)
    end type
contains

    !> Density n(charge, node) [m^-3] in the plasma y = (ln Te, ln Ti, ln n, u/speed and, if
    !> present, potential/volt) and ions per time [1/s] into the wall per leg and charge. With
    !> drifts the density guess of a similar plasma and the factors kept from it save steps, and
    !> carried are the ions through the faces that they pass. momentum(1, :) is that
    !> along the field which the charges carry out of every node per time [N], into it where less
    !> than 0, (2, :) the mass that they take along [kg/s], by which (1, :) follows the speed of the
    !> node, and (3, :) their kinetic energy [W] that goes to other nodes, whose sum is 0. It is
    !> that of ions with the speed of the fuel, at which the plasma carries the heat of all ions and
    !> the pressure does its work on them. With flight the ions have inertia: flight(1, :, :) is the
    !> rate [1/s] per ion at which others arrive in a node, are born there or, with mutual, rub on it,
    !> and (2, :, :) their mean speed along the field [m/s], for every charge and node. It enters as
    !> the guess, 0 if none.
    subroutine charge_states_solve(m, imp, y, n, wall, ok, guess, kept, carried, momentum, flight)
        type(fa_mesh_t), intent(in) :: m
        type(impurity_t), intent(in) :: imp
        real(dp), intent(in) :: y(:, :)
        real(dp), intent(out) :: n(:, :), wall(:, :)
        logical, intent(out) :: ok
        real(dp), intent(in), optional :: guess(:, :)
        type(fa_solver_t), intent(inout), optional, target :: kept
        real(dp), intent(out), optional :: carried, momentum(:, :)
        real(dp), intent(inout), optional :: flight(:, :, :)
        type(fa_solver_t), target :: own
        type(fa_solver_t), pointer :: solver
        type(csc_t) :: a, across, step, back, flux, along
        type(fortsparse_status_t) :: st
        real(dp), allocatable :: v(:), x(:), b(:), give(:, :), take(:, :), size1(:), &
            conduct(:, :), slip(:), rest(:, :), out(:, :)
        integer, allocatable :: row(:), col(:), r2(:), c2(:), into(:)
        integer :: z, k, l, i, at, top, round, held
        !> Drifts of every charge and the largest exchange between cells that they ask for.
        type(csc_t), allocatable :: move(:), back1(:)
        real(dp), allocatable :: old(:)
        !> By how much the speeds of the last round changed, relative to the largest, by density.
        real(dp) :: behind
        !> The exchange from cell pair(1, :) to pair(2, :) of the charge pair(3, :) is
        !> by(1, :) n(pair(1, :)) - by(2, :) n(pair(2, :)).
        integer, allocatable :: pair(:, :)
        real(dp), allocatable :: by(:, :)
        integer :: pairs
        real(dp), parameter :: settled = 1e-4_dp
        !> The inertia settles more slowly than the exchange of the drifts.
        integer, parameter :: rounds(2) = [30, 200]
        z = size(imp%ionisation, 1) + 1
        pairs = 0
        allocate (give(z, m%nlegs), take(z, m%nlegs), conduct(z, m%nlegs))
        allocate (slip(m%n), rest(2, m%n))
        slip = 1
        if (allocated(imp%drift)) call plate_slip(m, imp%drift, [(sound_at(imp, y, i), i=1, m%n)], &
            y(5, :), slip, rest(1, :), rest(2, :), imp%passing)
        call leg_fluxes(m, imp, y, slip, give, take, conduct, flight)
        ! What leaves the node arrives at the nodes around the far end. The conduction takes the
        ! density there with the accurate weights: d_k exceeds D by five orders, and positive
        ! weights would spread the ions across the field like a D of this size. The flow
        ! takes the ions of every node with the positive weights.
        r2 = [(l, l=1, m%nlegs), ((l, i=m%first(l), m%first(l + 1) - 1), l=1, m%nlegs)]
        c2 = [m%from, m%node]
        call csc_from_triplet(m%nlegs, m%n, r2, c2, [spread(1.0_dp, 1, m%nlegs), -m%weight], &
            step, st)
        call csc_transpose(step, back, st)
        ! With no conduction along the field only the part across it remains.
        call fa_diffusion(m, tiny(1.0_dp), imp%d, 1.0_dp, across)
        ! Every charge: transport in the nodes and to the neighbours, side and reactions.
        top = z*(size(across%val) + 8*m%n + &
            m%nlegs + 3*size(m%node))
        call csc_matmul(back, step, along, st)
        top = top + z*size(along%val)
        if (allocated(imp%drift)) then
            allocate (move(z), back1(z), out(m%n, z))
            do k = 1, z
                call charge_drift(m, imp%mass*amu, imp%drift, y, k, move(k), imp%passing, out(:, k), &
                    imp%beside, imp%share)
                call csc_transpose(move(k), back1(k), st)
                top = top + 5*size(move(k)%val)
            end do
            i = sum([(size(move(k)%val), k=1, z)])
            allocate (pair(3, i), by(2, i))
        end if
        allocate (row(top), col(top), v(top), b(z*m%n), x(z*m%n), size1(m%n))
        top = 0
        size1 = m%vol*exp(y(3, :))
        b = 0
        into = [(i, i=1, z*m%n)]
        if (allocated(imp%core)) then
            do k = 1, z
                where (imp%core) into((k - 1)*m%n + 1:k*m%n) = (k - 1)*m%n + findloc(imp%core, &
                    .true., 1)
            end do
        end if
        do i = 1, m%n
            b(into(i)) = b(into(i)) + imp%source(i)
        end do
        call fixed_part()
        ! Reactions are faster than transport and tie the charges of a node together.
        solver => own
        if (present(kept)) solver => kept
        solver%group = spread(1, 1, z)
        if (present(guess)) old = reshape(transpose(guess), [z*m%n])
        do round = 1, rounds(merge(2, 1, present(flight)))
            if (round > 1 .and. present(flight)) then
                call leg_fluxes(m, imp, y, slip, give, take, conduct, flight)
                call fixed_part()
            end if
            top = held
            if (allocated(move)) call drifts()
            call csc_from_triplet(z*m%n, z*m%n, row(:top), col(:top), v(:top), a, st)
            call solver_solve(solver, m, a, b, x, ok)
            x = x(into)
            if (.not. ok .or. .not. (allocated(move) .or. present(flight))) exit
            if (present(flight)) then
                n = transpose(reshape(x, [m%n, z]))
                call fly()
            end if
            if (allocated(old)) then
                ok = maxval(abs(x - old)) < settled*maxval(abs(x))
                ! Where nothing flows apart the densities settle before the speeds.
                if (present(flight)) ok = ok .and. behind < settled
                if (ok) exit
            end if
            old = x
        end do
        if (.not. ok) return
        n = transpose(reshape(x, [m%n, z]))
        if (present(carried)) carried = 0
        if (present(carried) .and. allocated(out)) carried = sum(transpose(out)*n)
        wall = 0
        do l = 1, m%nlegs
            if (m%tri(l) == 0) cycle
            wall(:, l) = give(:, l)*n(:, m%from(l))
            i = m%door(l)
            if (i > 0) wall(:, l) = wall(:, l) + (1 - slip(i))*sound_at(imp, y, i)* &
                m%ending(i)*m%part(l)*n(:, i)
        end do
        if (present(momentum)) call momentum_out()
    contains
        !> What does not depend on the densities: every charge in the nodes and to the neighbours,
        !> side and reactions.
        subroutine fixed_part()
            integer :: k, l, i
            top = 0
            do k = 1, z
                at = (k - 1)*m%n
                call csc_from_triplet(m%nlegs, m%n, r2, c2, [conduct(k, :), &
                    -m%weight*conduct(k, r2(m%nlegs + 1:))], flux, st)
                call csc_matmul(back, flux, along, st)
                call add(across); call add(along)
                do l = 1, m%nlegs
                    if (give(k, l) + take(k, l) <= 0) cycle
                    call put(at + m%from(l), at + m%from(l), give(k, l))
                    do i = m%first(l), m%first(l + 1) - 1
                        call put(at + m%node(i), at + m%from(l), -m%share(i)*give(k, l))
                        call put(at + m%from(l), at + m%node(i), -m%share(i)*take(k, l))
                        call put(at + m%node(i), at + m%node(i), m%share(i)*take(k, l))
                    end do
                end do
                do i = 1, m%n
                    if (imp%decay > 0) call put(at + i, at + i, m%side(i)*imp%d(i)/imp%decay)
                    if (allocated(imp%leak)) call put(at + i, at + i, imp%leak(i)*sound_at(imp, y, i))
                    ! What E x B brings to a cell at the wall enters the sheath there.
                    call put(at + i, at + i, (1 - slip(i))*m%ending(i)*sound_at(imp, y, i))
                    if (k == z) cycle
                    call put(at + i, at + i, size1(i)*imp%ionisation(k, i))
                    call put(at + m%n + i, at + i, -size1(i)*imp%ionisation(k, i))
                    call put(at + m%n + i, at + m%n + i, size1(i)*imp%recombination(k, i))
                    call put(at + i, at + m%n + i, -size1(i)*imp%recombination(k, i))
                end do
            end do
            do i = 1, z*m%n
                if (into(i) == i) cycle
                top = top + 1
                row(top) = i; col(top) = i; v(top) = 1
            end do
            held = top
        end subroutine fixed_part

        !> flight of the densities x. Between two nodes the ions that flow in net bring the speed of
        !> the other one, those that change their charge bring that of the old charge, and atoms are
        !> ionised at rest. The speeds of all nodes for these flows come from sweeps: with the last
        !> ones alone the inertia would move on by one node per round. Charges that collide in a node
        !> draw on each other in the same way.
        subroutine fly()
            type(csc_t) :: into_node
            real(dp) :: u(z, m%n), drive(z, m%n), tau(z, m%n), rate(z, m%n), lead(z, m%n), f(z, m%nlegs)
            real(dp) :: logarithm(m%n), moved, last
            real(dp), allocatable :: net(:), part(:)
            integer, allocatable :: first(:), source(:)
            integer :: i1, i2, j1, k1, p1, sweep, count
            call speeds(u, f)
            logarithm = imp%coulomb_log
            if (allocated(imp%log_ratio)) logarithm = logarithm/imp%log_ratio
            do i1 = 1, m%n
                do k1 = 1, z
                    call impurity_friction_time(imp%mass, imp%ion, exp(y(2, i1)), exp(y(3, i1)), &
                        real(k1, dp), logarithm(i1), tau(k1, i1))
                end do
            end do
            drive = u + flight(1, :, :)*tau*(u - flight(2, :, :))
            call csc_transpose(a, into_node, st)
            allocate (net(z*m%n), source=0.0_dp)
            i1 = 2*size(a%val) + z*(z - 1)*m%n
            allocate (part(i1), source(i1), first(z*m%n + 1))
            count = 0; rate = 0
            do j1 = 1, z*m%n
                first(j1) = count + 1
                i1 = mod(j1 - 1, m%n) + 1; k1 = (j1 - 1)/m%n + 1
                if (allocated(imp%closed)) then
                    if (imp%closed(i1)) cycle
                end if
                moved = m%vol(i1)*max(x(j1), 1e-12_dp*maxval(x))
                do p1 = merge(1, z + 1, imp%mutual), z
                    i2 = (p1 - 1)*m%n + i1
                    if (p1 == k1 .or. .not. x(i2) > 0) cycle
                    count = count + 1
                    ! Ions of the density n and the charge p rub like n p^2 of charge 1.
                    call impurity_friction_time(imp%mass, imp%mass, exp(y(2, i1)), x(i2)*p1**2, &
                        real(k1, dp), logarithm(i1), part(count))
                    part(count) = 1/part(count); source(count) = i2
                    rate(k1, i1) = rate(k1, i1) + part(count)
                end do
                if (.not. imp%inertia) cycle
                associate (from => into_node%row_idx(into_node%col_ptr(j1):into_node%col_ptr(j1 + 1) - 1), &
                        coming => into_node%val(into_node%col_ptr(j1):into_node%col_ptr(j1 + 1) - 1), &
                        to => a%row_idx(a%col_ptr(j1):a%col_ptr(j1 + 1) - 1), &
                        going => a%val(a%col_ptr(j1):a%col_ptr(j1 + 1) - 1))
                    do p1 = 1, size(from)
                        net(from(p1)) = net(from(p1)) - coming(p1)*x(from(p1))
                    end do
                    do p1 = 1, size(to)
                        if ((to(p1) - 1)/m%n + 1 == k1) net(to(p1)) = net(to(p1)) + going(p1)*x(j1)
                    end do
                    net(j1) = 0
                    if (k1 == 1) rate(k1, i1) = rate(k1, i1) + max(imp%source(i1), 0.0_dp)/moved
                    do p1 = 1, size(from) + size(to)
                        if (p1 <= size(from)) then
                            i2 = from(p1)
                        else
                            i2 = to(p1 - size(from))
                        end if
                        if (net(i2) > 0) then
                            count = count + 1
                            source(count) = i2; part(count) = net(i2)/moved
                            rate(k1, i1) = rate(k1, i1) + part(count)
                        end if
                        net(i2) = 0
                    end do
                end associate
            end do
            first(z*m%n + 1) = count + 1
            do sweep = 1, 1000
                last = 0
                do p1 = 1, z*m%n
                    j1 = merge(p1, z*m%n + 1 - p1, mod(sweep, 2) == 1)
                    i1 = mod(j1 - 1, m%n) + 1; k1 = (j1 - 1)/m%n + 1
                    lead(k1, i1) = 0
                    do count = first(j1), first(j1 + 1) - 1
                        lead(k1, i1) = lead(k1, i1) + part(count)*u((source(count) - 1)/m%n + 1, &
                            mod(source(count) - 1, m%n) + 1)
                    end do
                    moved = (drive(k1, i1) + tau(k1, i1)*lead(k1, i1))/(1 + tau(k1, i1)*rate(k1, i1))
                    last = max(last, abs(moved - u(k1, i1)))
                    u(k1, i1) = moved
                end do
                if (last < 1e-6_dp*maxval(abs(u))) exit
            end do
            where (rate > 0) lead = lead/rate
            behind = maxval(n*abs(lead - flight(2, :, :)))/max(maxval(n*abs(lead)), tiny(1.0_dp))
            flight(1, :, :) = (flight(1, :, :) + rate)/2
            flight(2, :, :) = (flight(2, :, :) + lead)/2
        end subroutine fly

        !> The ions of a charge move with the speed u of its node, the mean over the legs to other
        !> nodes of their flux over the density that it comes from. f are the ions per time along the
        !> legs. On lines that close, where (18) has no flow, and in cells between two walls u is that
        !> of the fuel.
        subroutine speeds(u, f)
            real(dp), intent(out) :: u(:, :), f(:, :)
            real(dp) :: share(z, m%n), dense(z), past(z), most(z), full(z), sg
            integer :: l1, i1, a1
            logical :: still(m%n)
            still = .false.
            if (allocated(imp%closed)) still = imp%closed
            u = 0; share = 0
            do l1 = 1, m%nlegs
                a1 = m%from(l1)
                f(:, l1) = give(:, l1)*n(:, a1)
                if (m%tri(l1) > 0) cycle
                past = 0; f(:, l1) = f(:, l1) + conduct(:, l1)*n(:, a1)
                do i1 = m%first(l1), m%first(l1 + 1) - 1
                    past = past + m%share(i1)*n(:, m%node(i1))
                    f(:, l1) = f(:, l1) - m%weight(i1)*conduct(:, l1)*n(:, m%node(i1))
                end do
                f(:, l1) = f(:, l1) - take(:, l1)*past
                sg = m%dir(l1)*sign(1.0_dp, m%b(2, a1))
                dense = max(merge(n(:, a1), past, f(:, l1) > 0), 0.0_dp)
                ! The accurate weights of the conduction can draw more out of an end that is almost
                ! empty than positive densities allow.
                most = conduct(:, l1) + merge(give(:, l1), take(:, l1), f(:, l1) > 0)
                full = 0
                where (most*dense > 0) full = min(abs(f(:, l1))/(most*dense), 1.0_dp)
                ! A flow that turns around must not change the weight of its leg by a step, or the
                ! speeds of charges that drag each other along jump back and forth there.
                dense = full*dense + (1 - full)*max(n(:, a1) + past, 0.0_dp)/2
                most = sg*sign(full*most*dense, f(:, l1))
                dense = m%area(l1)*dense
                u(:, a1) = u(:, a1) + most; share(:, a1) = share(:, a1) + dense
                do i1 = m%first(l1), m%first(l1 + 1) - 1
                    u(:, m%node(i1)) = u(:, m%node(i1)) + m%share(i1)*most
                    share(:, m%node(i1)) = share(:, m%node(i1)) + m%share(i1)*dense
                end do
            end do
            do a1 = 1, m%n
                where (still(a1) .or. .not. share(:, a1) > 0)
                    u(:, a1) = speed*y(4, a1)
                elsewhere
                    u(:, a1) = u(:, a1)/share(:, a1)
                end where
            end do
        end subroutine speeds

        !> All that leaves a node, by the legs, by drifts, by diffusion and into the wall, takes the
        !> speed of the node with it.
        subroutine momentum_out()
            real(dp) :: fuel(m%n), u(z, m%n), f(z, m%nlegs), past(z), at_far(z), spread1(z), sg
            integer :: l1, i1, k1, a1
            call speeds(u, f)
            momentum = 0; fuel = speed*y(4, :)
            do l1 = 1, m%nlegs
                a1 = m%from(l1)
                if (m%tri(l1) > 0) then
                    call take_along(a1, 0, f(:, l1), u(:, a1), past)
                    cycle
                end if
                ! Ions that flow leave their node with its speed and arrive with the same weights as
                ! in the balance. What diffuses has the speed of the end that the ions come from.
                spread1 = conduct(:, l1)*n(:, a1); at_far = 0; past = 0
                do i1 = m%first(l1), m%first(l1 + 1) - 1
                    spread1 = spread1 - m%weight(i1)*conduct(:, l1)*n(:, m%node(i1))
                    at_far = at_far + m%share(i1)*u(:, m%node(i1))
                    past = past + m%share(i1)*fuel(m%node(i1))
                end do
                at_far = merge(u(:, a1), at_far, f(:, l1) > 0)
                past = merge(fuel(a1), past, f(:, l1) > 0)
                do i1 = m%first(l1), m%first(l1 + 1) - 1
                    call take_along(a1, m%node(i1), m%share(i1)*give(:, l1)*n(:, a1), u(:, a1), &
                        spread(fuel(a1), 1, z))
                    call take_along(m%node(i1), a1, m%share(i1)*take(:, l1)*n(:, m%node(i1)), &
                        u(:, m%node(i1)), spread(fuel(m%node(i1)), 1, z))
                    call take_along(a1, m%node(i1), m%weight(i1)*spread1, at_far, past)
                end do
            end do
            do k1 = 1, z
                momentum(1, :) = momentum(1, :) + csc_matvec(across, n(k1, :)*u(k1, :))
                momentum(3, :) = momentum(3, :) + csc_matvec(across, n(k1, :)*fuel**2/2)
                if (.not. allocated(move)) cycle
                momentum(1, :) = momentum(1, :) + csc_matvec(move(k1), n(k1, :)*u(k1, :))
                ! Without what passes the surfaces in the vacuum.
                momentum(3, :) = momentum(3, :) + csc_matvec(move(k1), n(k1, :)*fuel**2/2) - &
                    out(:, k1)*n(k1, :)*fuel**2/2
                do a1 = 1, m%n
                    associate (val => move(k1)%val(move(k1)%col_ptr(a1):move(k1)%col_ptr(a1 + 1) - 1), &
                            to => move(k1)%row_idx(move(k1)%col_ptr(a1):move(k1)%col_ptr(a1 + 1) - 1))
                        ! A face takes the mean of both cells, half of it from here.
                        momentum(2, a1) = momentum(2, a1) + 2*max(n(k1, a1), 0.0_dp)* &
                            sum(max(-val, 0.0_dp), to /= a1)
                    end associate
                end do
            end do
            do i1 = 1, pairs
                associate (one => pair(1, i1), two => pair(2, i1), q => pair(3, i1))
                    sg = by(1, i1)*n(q, one) - by(2, i1)*n(q, two)
                    a1 = merge(one, two, sg > 0)
                    momentum([1, 3], one) = momentum([1, 3], one) + sg*[u(q, a1), fuel(a1)**2/2]
                    momentum([1, 3], two) = momentum([1, 3], two) - sg*[u(q, a1), fuel(a1)**2/2]
                end associate
            end do
            do i1 = 1, m%n
                sg = (1 - slip(i1))*m%ending(i1)*sound_at(imp, y, i1)
                if (imp%decay > 0) sg = sg + m%side(i1)*imp%d(i1)/imp%decay
                if (allocated(imp%leak)) sg = sg + imp%leak(i1)*sound_at(imp, y, i1)
                call take_along(i1, 0, sg*n(:, i1), u(:, i1), past)
            end do
            momentum = imp%mass*amu*momentum
            ! No balance of a single node holds where all share one density.
            if (allocated(imp%core)) then
                do i1 = 1, m%n
                    if (imp%core(i1)) momentum(:, i1) = 0
                end do
            end if
        end subroutine momentum_out

        !> Ions per time with the speed w from node one to node two, where the fuel has the speed v
        !> at the end that they come from, or out of the plasma if that is 0,
        !> where the wall gets their energy from the last node with that of the fuel.
        subroutine take_along(one, two, ions, w, v)
            integer, intent(in) :: one, two
            real(dp), intent(in) :: ions(:), w(:), v(:)
            momentum(1, one) = momentum(1, one) + dot_product(ions, w)
            momentum(2, one) = momentum(2, one) + sum(ions, ions > 0)
            if (two == 0) return
            momentum(3, one) = momentum(3, one) + dot_product(ions, v**2)/2
            momentum(1, two) = momentum(1, two) - dot_product(ions, w)
            momentum(3, two) = momentum(3, two) - dot_product(ions, v**2)/2
        end subroutine take_along

        subroutine add(part)
            type(csc_t), intent(in) :: part
            integer :: j1, k1
            do j1 = 1, m%n
                do k1 = part%col_ptr(j1), part%col_ptr(j1 + 1) - 1
                    call put(at + part%row_idx(k1), at + j1, part%val(k1))
                end do
            end do
        end subroutine add

        !> The mean of two cells on their face lets values alternate, since the drifts carry more
        !> than diffusion does. Exchange between cells with the largest rate that the drifts ask
        !> for makes the scheme that of the upstream cell. It counts with the square of the
        !> relative difference of the cells, rate (a - b)^3/(a + b)^2, all of it without a guess.
        !> The others are steps of Newton. As the term is of first degree in the densities, its
        !> derivatives times the densities are the term itself.
        !> A cell that the drifts fill through a surface in the vacuum with its own density, and
        !> that loses only the mean with its neighbours, would grow by itself. The exchange keeps
        !> the share of its outflow that makes up for this. Otherwise only its nonlinear part would
        !> bound the density, with several solutions between which Newton cycles.
        subroutine drifts()
            integer :: k1, j1, i1, p1
            real(dp) :: rate, up, down, ends(2), least(m%n), leaves, own1, share1
            pairs = 0
            do k1 = 1, z
                at = (k1 - 1)*m%n
                call add(move(k1))
                do j1 = 1, m%n
                    leaves = 0; own1 = 0
                    do p1 = back1(k1)%col_ptr(j1), back1(k1)%col_ptr(j1 + 1) - 1
                        if (back1(k1)%row_idx(p1) == j1) then
                            own1 = back1(k1)%val(p1)
                        else
                            leaves = leaves + max(back1(k1)%val(p1), 0.0_dp)
                        end if
                    end do
                    least(j1) = min(max(-own1, 0.0_dp)/max(leaves, tiny(1.0_dp)), 1.0_dp)
                end do
                do j1 = 1, m%n
                    do p1 = move(k1)%col_ptr(j1), move(k1)%col_ptr(j1 + 1) - 1
                        i1 = move(k1)%row_idx(p1)
                        if (i1 >= j1) cycle
                        rate = max(move(k1)%val(p1), back1(k1)%val(p1), 0.0_dp)
                        if (.not. rate > 0) cycle
                        up = 1; down = 1
                        if (allocated(old)) then
                            ends = max(old(at + [i1, j1]), 0.0_dp)/ &
                                max(sum(old(at + [i1, j1]), old(at + [i1, j1]) > 0), tiny(1.0_dp))
                            up = (ends(1) - ends(2))**2*(ends(1) + 5*ends(2))
                            down = (ends(1) - ends(2))**2*(5*ends(1) + ends(2))
                            share1 = least(merge(i1, j1, move(k1)%val(p1) > 0))
                            up = share1 + (1 - share1)*up; down = share1 + (1 - share1)*down
                        end if
                        pairs = pairs + 1
                        pair(:, pairs) = [i1, j1, k1]; by(:, pairs) = rate*[up, down]
                        call put(at + i1, at + i1, rate*up); call put(at + i1, at + j1, -rate*down)
                        call put(at + j1, at + j1, rate*down); call put(at + j1, at + i1, -rate*up)
                    end do
                end do
            end do
        end subroutine drifts

        subroutine put(i1, j1, value)
            integer, intent(in) :: i1, j1
            real(dp), intent(in) :: value
            top = top + 1
            row(top) = into(i1); col(top) = into(j1); v(top) = value
        end subroutine put
    end subroutine charge_states_solve

    !> Outflow [1/s] of every node as matrix a times the density of ions of the charge k and the
    !> mass [kg] for the drifts of the strength at the nodes: E x B through the faces and that of
    !> the gradient and the curvature of the field as in milca_flow_3d, for the means of a
    !> Maxwellian that moves with the plasma. They pass the faces m%rim where passing is not 0,
    !> to E x B with the density that falls towards the surface like that of the fuel,
    !> out [m^3/s] per node and density.
    subroutine charge_drift(m, mass, strength, y, k, a, passing, out, beside, share)
        type(fa_mesh_t), intent(in) :: m
        real(dp), intent(in) :: mass, strength(:), y(:, :)
        integer, intent(in) :: k
        type(csc_t), intent(out) :: a
        integer, intent(in), optional :: passing(:)
        real(dp), intent(out), optional :: out(:)
        integer, intent(in), optional :: beside(:, :)
        real(dp), intent(in), optional :: share(:, :)
        type(fortsparse_status_t) :: st
        integer, allocatable :: row(:), col(:)
        real(dp), allocatable :: v(:)
        real(dp) :: flux, energy(2), past(m%n), v1(2), part(9)
        integer :: l, i, id(size(m%face, 1)), top, id1(9)
        top = 4*(size(m%face, 1) + 1)*size(m%face, 2) + (2*size(m%face, 1) + 3)*size(m%rim, 2)
        allocate (row(top), col(top), v(top))
        top = 0
        do l = 1, size(m%face, 2)
            id = m%face(:, l)
            flux = sum(strength(id(:2)))/2*volt*dot_product(m%turn(:, l), y(5, id))
            energy = strength(id(:2))*(exp(y(2, id(:2))) + mass*(speed*y(4, id(:2)))**2/(2*qe))/k
            do i = 1, 2
                call put(id(1), id(i), flux/2); call put(id(2), id(i), -flux/2)
            end do
            do i = 1, size(m%face, 1)
                call put(id(i), id(2), m%turn(i, l)*energy(2))
                call put(id(i), id(1), -m%turn(i, l)*energy(1))
            end do
            ! Both orders, so that the matrix and its transpose share the pattern.
            do i = 1, size(m%face, 1)
                call put(id(1), id(i), 0.0_dp); call put(id(2), id(i), 0.0_dp)
            end do
        end do
        past = 0
        ! No ion passes the faces at the wall, as in milca_flow_3d.
        do l = 1, size(m%rim, 2)
            id = m%rim(:, l)
            energy(1) = strength(id(1))*(exp(y(2, id(1))) + mass*(speed*y(4, id(1)))**2/(2*qe))/k
            do i = 1, size(m%face, 1)
                call put(id(i), id(1), -m%turn_rim(i, l)*energy(1)); call put(id(1), id(i), 0.0_dp)
            end do
            if (.not. present(passing)) cycle
            if (passing(l) == 0) cycle
            v1 = drift_through(m, l, volt*y(5, :))*[strength(id(1)), energy(1)]
            call surface_stencil(m, l, beside, share, id1, part)
            v1(1) = v1(1)*exp(dot_product(part, y(3, id1)) - y(3, id(1)))
            call put(id(1), id(1), sum(v1))
            past(id(1)) = past(id(1)) + sum(v1)
        end do
        if (present(out)) out = past
        call csc_from_triplet(m%n, m%n, row(:top), col(:top), v(:top), a, st)
    contains
        subroutine put(i1, j1, value)
            integer, intent(in) :: i1, j1
            real(dp), intent(in) :: value
            top = top + 1
            row(top) = i1; col(top) = j1; v(top) = value
        end subroutine put
    end subroutine charge_drift

    !> Logarithms rich of the electrons and of all ions per ion of the fuel in a plasma with the
    !> density fuel of its ions and the densities n(k) of an impurity of the charges k, and the
    !> factors mixed of milca_heat_3d. That of the electrons' conduction is
    !> (Z + 0.24)/(Z (Z + 4.2)), a fit to the coefficients of Braginskii, and that of the
    !> conductivity 1/(Z (0.58 + 0.74/(0.76 + Z))) [Sauter 1999, Eq. (18a)], with Z = Z_eff, each
    !> over that of Z = 1.
    !> The heat flux of every kind of ions goes with its relaxation by collisions with all, whose
    !> rates are as the squares of the charges and the root of the reduced mass.
    pure subroutine mixture(fuel, n, mass, ion, rich, mixed)
        real(dp), intent(in) :: fuel, n(:), mass, ion
        real(dp), intent(out) :: rich(2), mixed(5)
        real(dp) :: electrons, square, z, own, other, both
        integer :: k
        electrons = fuel; square = 0
        do k = 1, size(n)
            electrons = electrons + k*n(k)
            square = square + k**2*n(k)
        end do
        rich = log([electrons, fuel + sum(n)]/fuel)
        z = (fuel + square)/electrons
        mixed(1) = (z + 0.24_dp)/(z*(z + 4.2_dp))*5.2_dp/1.24_dp
        mixed(3) = (0.58_dp + 0.74_dp/1.76_dp)/(z*(0.58_dp + 0.74_dp/(0.76_dp + z)))
        ! Within 1.3 % of the coefficients of Braginskii for z = 1, 2, 3, 4 and infinity.
        mixed(5) = (z + 0.485_dp)/(z + 2.176_dp)*3.176_dp/1.485_dp
        both = sqrt(2*mass/(mass + ion))
        own = fuel/(fuel + both*square)
        other = 0
        do k = 1, size(n)
            other = other + n(k)/(k**2*(both*fuel + sqrt(mass/ion)*square))
        end do
        mixed(2) = own + other
        ! Per square of the density of the fuel.
        mixed(4) = electrons*(fuel + ion/mass*square)/fuel**2
    end subroutine mixture

    !> Ions per time from the node to the far end of a leg per charge,
    !>   F = give n_node - take n_far + conduct (n_node - n_far).
    !> The flux with the drift w and the diffusivity d is that of the exact solution between the
    !> ends, A d/s (B(-p) n_node - B(p) n_far), p = w s/d, B(p) = p/(exp(p) - 1) = B(-p) - p.
    !> At the wall the ions arrive with the share slip of the speed of sound.
    subroutine leg_fluxes(m, imp, y, slip, give, take, conduct, flight)
        type(fa_mesh_t), intent(in) :: m
        type(impurity_t), intent(in) :: imp
        real(dp), intent(in) :: y(:, :), slip(:)
        real(dp), intent(out) :: give(:, :), take(:, :), conduct(:, :)
        real(dp), intent(in), optional :: flight(:, :, :)
        real(dp) :: here(4), far(4), te(2), ti(2), phi(2), u, field, mu, alpha, beta, tau, logarithm, &
            other, w, d, s, sg, area, sound, fast, along, free, p, more(2), &
            fly(2, size(give, 1))
        integer :: l, a, k, i
        logical :: rest
        !$omp parallel do schedule(static) private(here, far, te, ti, phi, u, field, mu, alpha, &
        !$omp beta, tau, logarithm, other, w, d, s, sg, area, sound, fast, along, free, p, a, k, i, rest, more, fly)
        do l = 1, m%nlegs
            a = m%from(l)
            sg = m%dir(l)*sign(1.0_dp, m%b(2, a))
            rest = .false.
            if (allocated(imp%closed)) rest = imp%closed(a)
            s = m%length(l)
            here = y(:4, a)
            te = exp(here(1)); ti = exp(here(2))
            sound = sound_at(imp, y, a)
            ! A faster flow leaves with its own speed, as that of the fuel does.
            along = 1
            if (m%door(l) > 0) along = slip(m%door(l))
            fast = sg*speed*y(4, a)/sound - along
            sound = sound*(along + (fast + sqrt(fast**2 + 0.01_dp))/2)
            area = m%area(l)
            phi = 0; more = 0
            if (m%tri(l) > 0) then
                far = here
                far(4) = sg*sound/speed
            else
                far = 0
                if (allocated(imp%rich)) more(1) = imp%rich(a)
                do i = m%first(l), m%first(l + 1) - 1
                    if (allocated(imp%rich)) more(2) = more(2) + m%share(i)*imp%rich(m%node(i))
                    far = far + m%share(i)*y(:4, m%node(i))
                    if (size(y, 1) > 4) phi(2) = phi(2) + volt*m%share(i)*y(5, m%node(i))
                end do
                te(2) = exp(far(1)); ti(2) = exp(far(2))
            end if
            if (size(y, 1) > 4 .and. m%tri(l) == 0) then
                phi(1) = volt*y(5, a)
            else
                ! Without current the field balances the pressure and the thermal force of the
                ! electrons.
                phi = [0.0_dp, sum(te)/2*(far(3) + more(2) - here(3) - more(1)) + &
                    1.71_dp*(te(2) - te(1))]
            end if
            field = (phi(1) - phi(2))/s
            logarithm = imp%coulomb_log
            if (allocated(imp%log_ratio)) logarithm = logarithm/imp%log_ratio(a)
            u = sg*speed*(here(4) + far(4))/2
            if (present(flight)) then
                fly = flight(:, :, a)
                if (m%tri(l) == 0) then
                    do i = m%first(l), m%first(l + 1) - 1
                        fly = fly + m%share(i)*flight(:, :, m%node(i))
                    end do
                    fly = fly/2
                end if
            end if
            do k = 1, size(give, 1)
                call impurity_force_coefficients(real(k, dp), imp%mass, imp%ion, mu, alpha, beta)
                call impurity_friction_time(imp%mass, imp%ion, sum(ti)/2, &
                    exp((here(3) + far(3))/2), real(k, dp), logarithm, tau)
                ! The conduction below is that of the density alone, the rest of the pressure is here.
                call impurity_fluid_force(real(k, dp), alpha, beta - 1, qe, field, (te(2) - te(1))/s, &
                    (ti(2) - ti(1))/s, u, tau, imp%mass*amu, other, w)
                if (present(flight)) then
                    p = w; other = tau
                    call impurity_inertia(p, other, fly(1, k), sg*fly(2, k), w, tau)
                end if
                d = tau*qe*sum(ti)/(2*imp%mass*amu)
                ! Free ions carry no more than their thermal speed over the length allows.
                free = 1/(1 + d/(sqrt(qe*sum(ti)/(2*imp%mass*amu))*imp%length(a)))
                d = d*free
                w = u + (w - u)*free
                if (rest) w = 0
                p = w*s/d
                conduct(k, l) = area*d/s*bernoulli(abs(p))
                give(k, l) = area*max(w, 0.0_dp)
                take(k, l) = area*max(-w, 0.0_dp)
                if (m%tri(l) == 0) cycle
                associate (out => area*m%bmean(l)/m%bend(l)*sound)
                    give(k, l) = (conduct(k, l) + give(k, l))*out/(out + conduct(k, l) + take(k, l))
                end associate
                take(k, l) = 0
                conduct(k, l) = 0
            end do
        end do
    end subroutine leg_fluxes

    pure real(dp) function sound_at(imp, y, a)
        type(impurity_t), intent(in) :: imp
        real(dp), intent(in) :: y(:, :)
        integer, intent(in) :: a
        if (allocated(imp%sound)) then
            sound_at = imp%sound(a)
        else
            sound_at = sqrt(qe*sum(exp(y(:2, a)))/(imp%ion*amu))
        end if
    end function sound_at

    pure real(dp) function bernoulli(p)
        real(dp), intent(in) :: p
        if (abs(p) < 1e-3_dp) then
            bernoulli = 1 - p/2 + p**2/12
        else if (p > 700) then
            bernoulli = 0
        else
            bernoulli = p/(exp(p) - 1)
        end if
    end function bernoulli
end module milca_charge_states_3d
