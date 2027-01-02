!> Steady density, parallel flow and temperatures of a plasma from the axis to the wall
!> (docs/transport-3d.md). The mesh, the conduction and the coefficients are those of
!> milca_heat_3d. Unknowns per node are ln Te, ln Ti (eV), ln n (m^-3) and the parallel
!> flow in units of speed, with ds the potential and with atoms the logarithm of their
!> density as last one. One Newton iteration with the exact Jacobian solves all of them.
module milca_flow_3d
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use fortsparse, only: csc_sum_t
    use fortsparse, only: csc_t, csc_from_triplet, csc_matvec, csc_transpose, fortsparse_status_t
    use milca_species, only: qe => elementary_charge_si
    use milca_atoms_3d, only: atoms_t, impurity_radiation_t, entries_t, triplets_t, &
        atoms_terms, leg_matrix, radiation_terms, ionisation_ev, ln_rate, molecule_rate, &
        approach
    use milca_edge_background_leaves, only: sheath_floating
    use milca_edge_transport_leaves, only: parallel_heat, cross_heat, &
        leg_flow, leg_viscosity, cross_flow, target_flow, carried_face, leg_current, &
        cross_current, side_flow, &
        drift_moments, drift_fade, ion_drift_fade
    use milca_anderson, only: anderson
    use milca_field_aligned_mesh, only: fa_mesh_t
    use milca_field_aligned_solver, only: fa_solver_t, solver_solve
    use milca_heat_3d, only: heat_model_t, HEAT_OK, HEAT_BAD_INPUT, HEAT_NO_CONVERGENCE, &
        HEAT_FACTOR
    implicit none
    private
    public :: flow_model_t, flow_state_t, flow_work_t, flow_solve, flow_residual, flow_response, &
        target_state, density_gauge, linear_mean, flow_leak, side_ions, drift_through, &
        surface_stencil, plate_slip

    real(dp), parameter, public :: speed = 1e5_dp    !< unit of the flow [m/s]
    real(dp), parameter, public :: volt = 100        !< unit of the potential [V]

    !> Fields that the preconditioner of several planes solves together.
    integer, parameter :: groups(5) = [2, 3, 1, 1, 4], group_atoms = 1

    type, extends(heat_model_t) :: flow_model_t
        !> Diffusivity of particles and of parallel momentum [m^2/s], per node.
        real(dp), allocatable :: d(:), eta(:)
        !> Viscosity of the ions along the field over n Ti tau_i, 4/3 0.96 for Braginskii and 0
        !> without, and the share of the pressure that the stress does not exceed.
        real(dp) :: viscosity = 0, stress_limit = 0.5_dp
        !> The flow across the field stretches the ions as well, W in (2a).
        logical :: drift_stress = .true.
        !> Share of the limits of the stress and of the heat fluxes in the derivatives (see
        !> approach) and the last change of the plasma. At a limit the flux hardly changes with
        !> the plasma, and Newton far from the solution would overshoot.
        real(dp) :: tangent = 1, change = 0
        !> Particles [1/s] and momentum along the field [N] given to each node.
        real(dp), allocatable :: source(:), push(:)
        !> Force (1) [N] and its slope (2) [kg/s] in the speed of the node with which an impurity
        !> slows the fuel down, none if absent. It is the momentum that its charges carry out of the
        !> node (charge_states_solve), and grows with a speed that friction gives to them. The work
        !> on the flow is heat of the ions.
        real(dp), allocatable :: drag(:, :)
        !> Atoms at each node besides those of the last unknown, a negative number if there are
        !> less. The electrons ionise them and make them shine. extra(1:2) is the heat of the
        !> ions [W], with the energy that new ions gain from the flow, and the momentum along the
        !> field [N] that come with them. They were found in the plasma held: ln n, ln Ti, the last
        !> unknown and the flow. More atoms are ionised with this n, since atoms that do not
        !> deplete would let n grow without bound. Less atoms are a share of those of the last
        !> unknown. extra(3:4) is the heat [W] that the ions lose in proportion to Ti, not less
        !> than -extra(1), so that no node gives more than it has, and their friction [kg/s].
        real(dp), allocatable :: more_atoms(:), extra(:, :), held(:, :)
        !> Of molecules at each node: ions made less those used [1/s], the power that the
        !> electrons pay for them [W], ln of the rate coefficient at which they broke in the plasma
        !> held and its part from ions. Both follow this coefficient with Te, a loss of ions also n.
        real(dp), allocatable :: broken(:, :)
        !> Diffusivity of the current e^2 n/Te ds across the field [m^2/s], per node. With it
        !> the potential follows from the balance of currents, without it no current flows.
        real(dp), allocatable :: ds(:)
        !> The same per eV of Te, which makes the conductivity a multiple of n alone.
        real(dp) :: ds_per_ev = 0
        !> Electrons that leave the wall per electron that arrives, with a potential only.
        real(dp) :: secondary = 0
        !> Nodes where the field balances the ion pressure (1) and the poloidal flow there in
        !> units of dT/dr/(e B).
        real(dp), allocatable :: ambipolar(:), poloidal(:)
        !> Strength of the drifts, 0 without and 1 with them, and its factor per node.
        real(dp) :: drift = 0
        real(dp), allocatable :: drifting(:)
        !> The magnetic drifts contain that by the centrifugal force of the flow.
        logical :: centrifugal = .true.
        !> Share of the conductivity along the field, below 1 on the way to the solution only.
        real(dp) :: link = 1
        !> Atoms of the fuel and radiation of an impurity, if allocated.
        type(atoms_t), allocatable :: atoms
        type(impurity_radiation_t), allocatable :: dirt
        !> Weights of the sum of ln n over the nodes that a multiple of source holds at aim,
        !> or the density of core where it is allocated.
        real(dp), allocatable :: gauge(:)
        real(dp) :: aim = 0
        !> Nodes beyond the inner boundary of the plasma, if allocated. They have the density
        !> exp(ln_core), no flow along the field and one temperature per species, at which the heat
        !> given to them enters the plasma: by conduction, with 5/2 T per particle that diffuses
        !> and 3/2 T per particle that E x B carries [b2.5, as its published solutions show].
        logical, allocatable :: core(:)
        real(dp) :: ln_core = 0
        !> core and the nodes between it and the surface where the plasma begins, if allocated.
        !> The flux through that surface passes them, without radiation, atoms or exchange. The
        !> profiles go on smoothly there. With a kink at the surface the interpolation along the
        !> field would mix the plasma next to it across the field.
        logical, allocatable :: behind(:)
        !> Area [m^2] per node of an outer boundary inside the vacuum. Through it leave the share
        !> leaks(1) of n c_s, which returns as atoms, and the heat leaks(2) n c_s T of each species.
        real(dp), allocatable :: leak(:)
        !> Distance [m] of this boundary from the node, 0 if not allocated.
        real(dp), allocatable :: deep(:)
        real(dp) :: leaks(2) = 0
        !> Number of the surface inside the vacuum that a face m%rim lies at, 0 at the wall, which
        !> no plasma passes. Through the surfaces the drifts carry plasma in either direction,
        !> besides what the other conditions there let out. The ions that are lost through a
        !> surface return as atoms. All faces are at the wall if absent.
        integer, allocatable :: passing(:)
        !> Nodes and weights of fa_onto that continue the plasma to the surface for E x B, which
        !> carries the plasma of the cell if absent.
        integer, allocatable :: beside(:, :)
        real(dp), allocatable :: share(:, :)
    end type

    type :: flow_state_t
        !> (ln Te, ln Ti, ln n, u/speed, potential/volt, ln of the density of atoms; node)
        real(dp), allocatable :: y(:, :)
        real(dp), allocatable :: wall(:, :)    !< power e, i [W] and particles [1/s] per leg
        !> Te, Ti [eV] and potential [V] at the entrance of the sheath and current into the
        !> wall [A] per leg.
        real(dp), allocatable :: plate(:, :)
        real(dp) :: side(3) = 0                !< the same through the side of the wall
        !> Power [W] and particles [1/s] given but not found on the wall.
        real(dp) :: defect(2) = 0, change = huge(1.0_dp)
        !> Energy of electrons and ions [W] and particles [1/s] through the inner boundary.
        real(dp) :: inner(3) = 0
        !> Radiation of the fuel [W], ions made [1/s], atoms kept by the wall [1/s] and power of
        !> atoms to the wall, radiation of the impurity [W], multiple of the source.
        real(dp) :: atoms(4) = 0, dirt = 0, fuel = 1
        integer :: iterations = 0, factors = 0, krylov = 0
    end type

    !> Matrix of the Newton steps and its factors.
    type :: flow_work_t
        type(csc_sum_t) :: jac
        type(fa_solver_t) :: solver
        type(fa_solver_t) :: current    ! of the potential alone
    end type

contains

    !> Ions [1/s] and heat of both species [W] of node a through the outer boundary with their
    !> derivatives in ln Te, ln Ti and ln n. Density and temperatures at the boundary follow from
    !> the diffusion and conduction over its distance from the node.
    pure function flow_leak(model, a, y) result(f)
        type(flow_model_t), intent(in) :: model
        integer, intent(in) :: a
        real(dp), intent(in) :: y(:)
        real(dp) :: f(4, 3), z(3), t(7, 6), j(3, 3), d(3, 4), deep
        integer :: it, k
        f = 0
        if (.not. allocated(model%leak)) return
        if (.not. model%leak(a) > 0) return
        deep = 0
        if (allocated(model%deep)) deep = model%deep(a)
        z = y([3, 1, 2])
        do it = 1, 100
            call side_flow(y(3), y(1), y(2), z(1), z(2), z(3), model%leaks(1), model%leaks(2), &
                deep, model%d(a), model%chi(1, a), model%chi(2, a), model%ion_mass(a), qe, &
                exp(model%richer(1, a)), exp(model%richer(2, a)), &
                t(1, 1), t(2, 1), t(3, 1), t(4, 1), t(5, 1), t(6, 1), t(7, 1), t(1, 2), t(2, 2), &
                t(3, 2), t(4, 2), t(5, 2), t(6, 2), t(7, 2), t(1, 3), t(2, 3), t(3, 3), t(4, 3), &
                t(5, 3), t(6, 3), t(7, 3), t(1, 4), t(2, 4), t(3, 4), t(4, 4), t(5, 4), t(6, 4), &
                t(7, 4), t(1, 5), t(2, 5), t(3, 5), t(4, 5), t(5, 5), t(6, 5), t(7, 5), t(1, 6), &
                t(2, 6), t(3, 6), t(4, 6), t(5, 6), t(6, 6), t(7, 6))
            j = transpose(t(5:7, 4:6))
            d(:, 1) = -t(1, 4:6)
            d(:, 2:) = -transpose(t([3, 4, 2], 4:6))
            call solve3(j, d)
            d(:, 1) = d(:, 1)*min(1.0_dp, 1/max(maxval(abs(d(:, 1))), tiny(1.0_dp)))
            z = z + d(:, 1)
            if (maxval(abs(d(:, 1))) < 1e-12_dp) exit
        end do
        if (it > 100) z = ieee_value(z, ieee_quiet_nan)
        f(1, :) = t(1, :3)
        f(2:, :) = t([3, 4, 2], :3) + matmul(transpose(d(:, 2:)), t(5:7, :3))
        f = f*model%leak(a) + 0*z(1)
    end function flow_leak

    !> x of a x = b for three unknowns, in place of b, by the rule of Cramer.
    !> Volume [m^3/s] that E x B of the potential phi [V] and, per eV, the gradient and curvature
    !> of the field carry out of the cell through its face l without a neighbour.
    pure function drift_through(m, l, phi) result(v)
        type(fa_mesh_t), intent(in) :: m
        integer, intent(in) :: l
        real(dp), intent(in) :: phi(:)
        real(dp) :: v(2)
        v = [dot_product(m%turn_rim(:, l), phi(m%rim(:, l))), m%lift(l)]
    end function drift_through

    !> Nodes id and weights w of the state that E x B carries through the face l without a
    !> neighbour, in either direction. Steps of the grid let the flow along a surface out of one
    !> cell and into the next. With the state at the surface itself that of both is the same, and
    !> the flow along it leaves no plasma behind. The states of the cells, at different distances
    !> from the surface, would make the steps a source or a sink.
    pure subroutine surface_stencil(m, l, beside, share, id, w)
        type(fa_mesh_t), intent(in) :: m
        integer, intent(in) :: l
        integer, intent(in), optional :: beside(:, :)
        real(dp), intent(in), optional :: share(:, :)
        integer, intent(out) :: id(9)
        real(dp), intent(out) :: w(9)
        id = m%rim(1, l); w = [1.0_dp, spread(0.0_dp, 1, 8)]
        if (.not. present(share)) return
        id = beside(:, l); w = share(:, l)
    end subroutine surface_stencil

    !> Ions [1/s] that leave every node through the surfaces in the vacuum and return as atoms.
    !> Steps of the grid let the flow along a surface out of one cell and into the next. The
    !> nodes that ions leave therefore count with a share, the same at a surface, which makes
    !> their sum that of all nodes there.
    function side_ions(m, model, y) result(ions)
        type(fa_mesh_t), intent(in) :: m
        type(flow_model_t), intent(in) :: model
        real(dp), intent(in) :: y(:, :)
        real(dp) :: ions(m%n), out(m%n), leaving
        integer :: at(m%n), s
        call through_surfaces(m, model, y, out, at)
        ions = 0
        do s = 1, maxval(at)
            leaving = sum(out, at == s .and. out > 0)
            if (.not. leaving > 0) cycle
            where (at == s .and. out > 0) ions = out*max(sum(out, at == s)/leaving, 0.0_dp)
        end do
    end function side_ions

    !> Ions out [1/s] of every node through a surface in the vacuum, less than 0 into it, the
    !> number at of the surface, 0 elsewhere, and the derivatives of out in the unknowns.
    subroutine through_surfaces(m, model, y, out, at, jac)
        type(fa_mesh_t), intent(in) :: m
        type(flow_model_t), intent(in) :: model
        real(dp), intent(in) :: y(:, :)
        real(dp), intent(out) :: out(:)
        integer, intent(out) :: at(:)
        type(triplets_t), intent(inout), optional :: jac
        real(dp) :: f(4, 3), v(2), w, flow, heat, density, part(9)
        integer :: a, l, k, n, id(9)
        out = 0; at = 0; n = m%n
        if (allocated(model%leak)) then
            do a = 1, n
                if (.not. model%leak(a) > 0) cycle
                f = flow_leak(model, a, y(:, a))
                out(a) = f(1, 1); at(a) = 1
                if (.not. present(jac)) cycle
                do k = 1, 3
                    call jac%add(a, (k - 1)*n + a, f(1 + k, 1))
                end do
            end do
        end if
        if (.not. (allocated(model%passing) .and. model%drift > 0)) return
        do l = 1, size(m%rim, 2)
            if (model%passing(l) == 0) cycle
            a = m%rim(1, l); at(a) = model%passing(l)
            w = model%drift
            if (allocated(model%drifting)) w = w*model%drifting(a)
            v = w*drift_through(m, l, volt*y(5, :))
            call surface_stencil(m, l, model%beside, model%share, id, part)
            density = exp(dot_product(part, y(3, id)))
            v(2) = v(2)*exp(y(3, a))
            heat = exp(y(2, a)); flow = model%mass(2)*speed**2*y(4, a)/(2*qe)
            out(a) = out(a) + v(1)*density + v(2)*(heat + flow*y(4, a))
            if (.not. present(jac)) cycle
            do k = 1, 9
                if (abs(part(k)) > 0) call jac%add(a, 2*n + id(k), part(k)*v(1)*density)
            end do
            call jac%add(a, 2*n + a, v(2)*(heat + flow*y(4, a)))
            call jac%add(a, n + a, v(2)*heat)
            call jac%add(a, 3*n + a, 2*v(2)*flow)
            do k = 1, size(m%face, 1)
                if (abs(m%turn_rim(k, l)) > 0) call jac%add(a, 4*n + m%rim(k, l), &
                    w*density*volt*m%turn_rim(k, l))
            end do
        end do
    end subroutine through_surfaces

    pure subroutine solve3(a, b)
        real(dp), intent(in) :: a(3, 3)
        real(dp), intent(inout) :: b(:, :)
        real(dp) :: c(3, 3)
        integer :: k
        do k = 1, 3
            associate (u => a(:, mod(k, 3) + 1), v => a(:, mod(k + 1, 3) + 1))
                c(k, :) = [u(2)*v(3) - u(3)*v(2), u(3)*v(1) - u(1)*v(3), u(1)*v(2) - u(2)*v(1)]
            end associate
        end do
        b = matmul(c, b)/dot_product(c(1, :), a(:, 1))
    end subroutine solve3

    !> Weights of the nodes for flow_model_t%gauge, whose sum over ln n is ln n at the radius
    !> rho = 1: on all of the surface, or next to place = [R, Z] in every plane if R > 0.
    function density_gauge(m, rho, place) result(w)
        type(fa_mesh_t), intent(in) :: m
        real(dp), intent(in) :: rho(:), place(2)
        real(dp) :: w(m%n)
        real(dp), parameter :: around = 0.03_dp, along = 0.05_dp    ! radius and metres
        if (.not. place(1) > 0) then
            w = m%vol*exp(-((rho - 1)/0.02_dp)**2)
            w = w/sum(w)
            return
        end if
        w = m%vol*exp(-((rho - 1)/around)**2 - ((m%x(1, :) - place(1))**2 + &
            (m%x(3, :) - place(2))**2)/along**2)
        w = linear_mean(w, rho - 1)
    end function density_gauge

    !> The weights w0 changed so that the mean of a function linear in x is its value at x = 0.
    pure function linear_mean(w0, x) result(w)
        real(dp), intent(in) :: w0(:), x(:)
        real(dp) :: w(size(x)), first, second
        w = w0/sum(w0)
        first = sum(w*x); second = sum(w*x**2)
        w = w*(second - first*x)/(second - first**2)
    end function linear_mean

    !> Derivatives of the heat flux q(1) from ya to yb, both ln T, with those in ya and yb at the
    !> places at: the share tangent of the full ones, the rest with the ratio of q(1) to the
    !> difference of T^p held.
    pure subroutine hold_heat(tangent, p, ya, yb, at, q)
        real(dp), intent(in) :: tangent, p, ya, yb
        integer, intent(in) :: at(2)
        real(dp), intent(inout) :: q(:)
        real(dp) :: gap
        gap = 1 - exp(p*(yb - ya))
        if (.not. abs(gap) > 1e-9_dp) return
        q(2:) = tangent*q(2:)
        q(at) = q(at) + (1 - tangent)*q(1)*p/gap*[1.0_dp, gap - 1]
    end subroutine hold_heat

    !> Plasma y = (ln Te, ln Ti, ln n, v towards the wall in m/s, potential in V) of a node in
    !> front of the wall: ln T at the wall, heat of electrons and ions, particles, energy of
    !> the ions from the flow and the current, current through the sheath, momentum along the field
    !> that leaves the node, particles at the speed of sound and their momentum with the flow along
    !> the field at the wall, all in f, work w of the
    !> pressures and the field on the way, and their derivatives in y. barrier is the potential
    !> at the entrance of the sheath in units of Te there.
    !> The flow along the field has the share slip of the speed of sound there, all of it if
    !> absent, and by_slip are the derivatives of f and w in it.
    subroutine target_state(model, m, l, y, z, f, df, w, dw, ok, barrier, slip, by_slip)
        class(heat_model_t), intent(in) :: model
        type(fa_mesh_t), intent(in) :: m
        integer, intent(in) :: l
        real(dp), intent(in) :: y(5)
        real(dp), intent(out) :: z(2), f(8), df(8, 5), w(2), dw(2, 5)
        logical, intent(out) :: ok
        real(dp), intent(out), optional :: barrier
        real(dp), intent(in), optional :: slip
        real(dp), intent(out), optional :: by_slip(10)
        real(dp) :: t(10, 16), flow(8), h, dh(4), a(2, 2), b(2, 5), r(2), d(2), det, end_area, &
            top, last, v, out, small(2), more(2), heavy, part, c(2), dc(2)
        integer :: it, s, j
        integer, parameter :: at(5) = [3, 4, 2, 6, 5]    ! of (Te, Ti, n, v, potential)
        integer, parameter :: of(8) = [7, 8, 1, 2, 9, 13, 14, 16]
        end_area = m%area(l)*m%bmean(l)/m%bend(l)
        more = [(model%richer(s, m%from(l)), s=1, 2)]
        heavy = model%ion_mass(m%from(l))
        part = 1
        if (present(slip)) part = slip
        v = y(4)
        ! A sheath at the ion saturation current takes next to no heat of electrons. The same
        ! small power on both sides keeps the logarithm of the balance finite.
        small = 1e-3_dp*end_area*exp(y(3))*qe*exp(y(:2))*sqrt(qe*exp(y(:2))/heavy)
        z = y(:2) - 1
        d = 1
        last = huge(last)
        ok = .false.
        do it = 1, 200
            call sheath(model, m, l, y, v, z, part, end_area, t, ok, barrier)
            if (.not. ok) exit
            do s = 1, 2
                call parallel_heat(y(3) + more(s), y(3) + more(s), y(s), z(s), &
                    model%kap0(s)*model%clog(m%from(l))*model%mixing(s, m%from(l)), &
                    model%power(s), qe, &
                    model%mass(s), model%limit(s), model%over(m%from(l)), m%length(l), m%area(l), &
                    1.0_dp, model%limit_form, h, dh(1), dh(2), dh(3), dh(4))
                ! Conduction and convection from the node and work on the way feed the sheath.
                flow = t(:8, 4 + s) + t(:8, 2 + s)
                if (s == 1) flow = flow + t(:8, 10)
                c(s) = t(10, 4 + s) + t(10, 2 + s) + merge(t(10, 10), 0.0_dp, s == 1)
                top = h + flow(1)
                top = top + small(s)
                if (.not. top > 0) exit
                out = t(1, 6 + s) + small(s)
                c(s) = c(s)/top - t(10, 6 + s)/out
                r(s) = log(top/out)
                a(s, :) = flow(7:8)/top - t(7:8, 6 + s)/out
                a(s, s) = a(s, s) + dh(4)/top
                b(s, :) = flow(at)/top - t(at, 6 + s)/out
                b(s, 3) = b(s, 3) + (dh(1) + dh(2))/top
                b(s, s) = b(s, s) + dh(3)/top
            end do
            if (s < 3 .or. .not. norm2(r) < last) then
                ! The flux limit bends the balance, and conduction back from a wall that is too
                ! hot may exceed the convection.
                d = d/2
                z = z - d
                cycle
            end if
            det = a(1, 1)*a(2, 2) - a(1, 2)*a(2, 1)
            last = max(norm2(r), 1e-14_dp)
            d = -[a(2, 2)*r(1) - a(1, 2)*r(2), a(1, 1)*r(2) - a(2, 1)*r(1)]/det
            if (.not. all(ieee_is_finite(d))) return
            d = d*min(1.0_dp, 1/max(maxval(abs(d)), tiny(1.0_dp)))
            z = z + d
            if (maxval(abs(d)) < 1e-12_dp) exit
        end do
        ! Without heat that arrives there is no balance, and r, a and b have no value.
        ok = ok .and. s > 2 .and. maxval(abs(d)) < 1e-9_dp
        t(:, 7) = t(:, 7) - t(:, 15)
        ! The ions gain the energy of the flow and that of the current in the sheath.
        t(:, 2) = t(:, 2) + t(:, 11)
        f = t(1, of)
        w = t(1, 3:4) + [t(1, 10), 0.0_dp]
        do j = 1, 5
            d = -[a(2, 2)*b(1, j) - a(1, 2)*b(2, j), a(1, 1)*b(2, j) - a(2, 1)*b(1, j)]/det
            df(:, j) = t(at(j), of) + matmul(d, t(7:8, of))
            dw(:, j) = t(at(j), 3:4) + matmul(d, t(7:8, 3:4))
            dw(1, j) = dw(1, j) + t(at(j), 10) + dot_product(d, t(7:8, 10))
        end do
        ! What the work and the flow of the node exceed the kinetic energy at the wall heats
        ! the ions. The part of the current has gone to the electrons and the wall. An impurity has
        ! its kinetic energy at the wall from them too, and its momentum at the node in drag.
        associate (kin => t(:, 2) - t(:, 11) + t(:, 3) + t(:, 4))
            w(2) = w(2) + f(6)*v - model%mass(2)*y(4)**2/2*f(3) - kin(1)
            do j = 1, 5
                dw(2, j) = dw(2, j) + v*df(6, j) - model%mass(2)*y(4)**2/2*df(3, j) - kin(at(j)) - &
                    dot_product(kin(7:8), -[a(2, 2)*b(1, j) - a(1, 2)*b(2, j), &
                    a(1, 1)*b(2, j) - a(2, 1)*b(1, j)]/det)
            end do
        end associate
        dw(2, 4) = dw(2, 4) + f(6) - model%mass(2)*y(4)*f(3)
        if (.not. present(by_slip)) return
        dc = -[a(2, 2)*c(1) - a(1, 2)*c(2), a(1, 1)*c(2) - a(2, 1)*c(1)]/det
        by_slip(:8) = t(10, of) + matmul(dc, t(7:8, of))
        by_slip(9) = t(10, 3) + t(10, 10) + dot_product(dc, t(7:8, 3) + t(7:8, 10))
        ! The kinetic energy in t(:, 2) has got the power of the current as well.
        by_slip(10) = v*by_slip(6) + t(10, 4) + dot_product(dc, t(7:8, 4)) - &
            model%mass(2)*y(4)**2/2*by_slip(3) - (t(10, 2) - t(10, 11) + t(10, 3) + t(10, 4)) - dot_product(dc, t(7:8, 2) - &
            t(7:8, 11) + t(7:8, 3) + t(7:8, 4))
    end subroutine target_state

    !> Stress of the ions between a node and the wall, where they speed up most. terms(1, :) is the
    !> momentum along the field towards the wall that it takes from the node, less than zero in a flow
    !> that speeds up, the heat of the ions it takes, and the power it brings to the wall.
    !> terms(2:6, :) are the derivatives in y and terms(7, :) those in the share of the flow along
    !> the field at the wall. y, f and df are those of target_state, by_slip its derivatives.
    pure subroutine wall_stress(model, m, l, y, f, df, by_slip, strain, terms)
        type(flow_model_t), intent(in) :: model
        type(fa_mesh_t), intent(in) :: m
        integer, intent(in) :: l
        real(dp), intent(in) :: y(5), f(8), df(8, 5), by_slip(10), strain
        real(dp), intent(out) :: terms(7, 3)
        real(dp) :: t(7, 3), u, du(6), n, dn(6), p(2), b(2)
        integer :: a, j
        integer, parameter :: at(5) = [0, 4, 2, 6, 0]    ! of (Te, Ti, n, v, potential) in t
        terms = 0
        a = m%from(l)
        if (.not. f(7) > 0) return
        b = [norm2(m%b(:, a)), m%bend(l)]/m%bmean(l)
        ! Flow and density at the wall, from the ions there and their momentum.
        u = f(8)/(model%mass(2)*f(7))
        du = ([df(8, :), by_slip(8)]/model%mass(2) - u*[df(7, :), by_slip(7)])/f(7)
        p = qe*exp(y(:2) + [model%richer(1, a), model%richer(2, a)])
        n = log(f(7)/(m%area(l)/b(2))) - log(sum(p)/model%ion_mass(a))/2
        dn = [df(7, :), by_slip(7)]/f(7)
        dn(:2) = dn(:2) - p/sum(p)/2
        call leg_viscosity(y(3), n, y(2), y(2), y(4), u, m%area(l), m%length(l), sqrt(b(1)), &
            sqrt(b(2)), model%viscosity*qe*model%tau0* &
            sqrt(2*model%mass(2)/model%mass(1))*model%clog(a)*model%mixing(2, a)* &
            model%weaker(2, a), model%stress_limit, model%over(a), model%mass(2), qe, strain, &
            model%limit_form, &
            t(1, 1), t(2, 1), t(3, 1), t(4, 1), t(5, 1), t(6, 1), t(7, 1), &
            t(1, 2), t(2, 2), t(3, 2), t(4, 2), t(5, 2), t(6, 2), t(7, 2), &
            t(1, 3), t(2, 3), t(3, 3), t(4, 3), t(5, 3), t(6, 3), t(7, 3))
        call hold_stress(model%tangent, strain*m%length(l), sqrt(b), [y(4), u], t)
        t(4, :) = t(4, :) + t(5, :)
        terms(1, :) = -[t(1, 1), t(1, 3), t(1, 2)*u]
        do j = 1, 6
            terms(1 + j, :) = -[t(7, 1), t(7, 3), t(7, 2)*u + t(1, 2)]*du(j) - &
                [t(3, 1), t(3, 3), t(3, 2)*u]*dn(j)
            if (j > 5) cycle
            if (at(j) > 0) terms(1 + j, :) = terms(1 + j, :) - [t(at(j), 1), t(at(j), 3), t(at(j), 2)*u]
        end do
    end subroutine wall_stress

    !> Derivatives t(2:7, :) of leg_viscosity at the share tangent of Newton, the rest with the
    !> viscosity held. A limited stress hardly changes with the flow, and from its tangent Newton
    !> leaps to the limit on the other side. more is the part of the speed difference from
    !> elsewhere, root the weights of the speeds u of both ends.
    pure subroutine hold_stress(tangent, more, root, u, t)
        real(dp), intent(in) :: tangent, more, root(2), u(2)
        real(dp), intent(inout) :: t(7, 3)
        real(dp) :: gap
        if (.not. tangent < 1) return
        gap = more + root(2)*u(2) - root(1)*u(1)
        if (.not. abs(gap) > 0) return
        t(2:7, :) = tangent*t(2:7, :)
        t(6, :2) = t(6, :2) - (1 - tangent)*root(1)*t(1, :2)/gap
        t(7, :2) = t(7, :2) + (1 - tangent)*root(2)*t(1, :2)/gap
    end subroutine hold_stress

    !> Share of the flow along the field in the speed of sound at the wall, next to each of its
    !> cells. E x B has the rest: with the normal component V of its speed and that b of the
    !> field it is 1 - V/(b c). Plasma that comes along the field does not return from the wall,
    !> where E x B is faster, so the share stays above zero by a hundredth or so. It stays below most:
    !> no density at the wall keeps the momentum if E x B leaves it faster than 2 b c. by_flux is its
    !> derivative in the flux of E x B [m^3/s] and by_log that in the logarithm of this flux.
    subroutine plate_slip(m, strength, sound, potential, slip, by_flux, by_log, passing)
        type(fa_mesh_t), intent(in) :: m
        real(dp), intent(in) :: strength(:), sound(:), potential(:)
        real(dp), intent(out) :: slip(:), by_flux(:), by_log(:)
        !> Faces that the drifts pass, those not 0. What leaves there does not reach the plate.
        integer, intent(in), optional :: passing(:)
        real(dp), parameter :: round = 0.01_dp, most = 2.5_dp
        real(dp) :: flux(m%n), x, slope, below, norm
        integer :: l, a
        flux = 0
        do l = 1, size(m%rim, 2)
            a = m%rim(1, l)
            if (present(passing)) then
                if (passing(l) > 0) cycle
            end if
            flux(a) = flux(a) + strength(a)*volt*dot_product(m%turn_rim(:, l), &
                potential(m%rim(:, l)))
        end do
        slip = 1; by_flux = 0; by_log = 0
        do a = 1, m%n
            if (.not. m%doorway(a) > 0) cycle
            x = 1 - flux(a)/(sound(a)*m%doorway(a))
            slip(a) = (x + sqrt(x**2 + round))/(1 + sqrt(1 + round))
            slope = (1 + x/sqrt(x**2 + round))/(1 + sqrt(1 + round))
            ! Both limits leave the share without E x B at one.
            below = most - slip(a)
            norm = (most - 1)/(most - 1 + sqrt((most - 1)**2 + round))
            slip(a) = most - norm*(below + sqrt(below**2 + round))
            slope = slope*norm*(1 + below/sqrt(below**2 + round))
            by_flux(a) = -slope/(sound(a)*m%doorway(a))
            by_log(a) = slope*(x - 1)
        end do
    end subroutine plate_slip

    !> Quantities t of the leaf target_flow with their derivatives in all but the potential x
    !> of the sheath in units of its temperature. Without a potential in the model the sheath
    !> floats at the given heat transmission. With it x carries the current of Ohm's law and
    !> the barrier without current follows from the masses, Ti/Te and the secondary electrons.
    subroutine sheath(model, m, l, y, v, z, slip, end_area, t, ok, barrier)
        class(heat_model_t), intent(in) :: model
        type(fa_mesh_t), intent(in) :: m
        integer, intent(in) :: l
        real(dp), intent(in) :: y(5), v, z(2), slip, end_area
        real(dp), intent(out) :: t(10, 16)
        logical, intent(out) :: ok
        real(dp), intent(out), optional :: barrier
        real(dp) :: x, f(10), step, span(2), lam, two, falls, rest(3), many(2), ions
        logical :: current
        integer :: it, k
        current = .false.
        many = [exp(model%richer(1, m%from(l))), exp(model%richer(2, m%from(l)))]
        lam = model%gamma(1) - 2; two = 2; falls = 0
        x = lam
        select type (model)
        class is (flow_model_t)
            current = allocated(model%ds)
            if (current) then
                ! The leaf takes off ln(1 + Ti/Te)/2.
                call sheath_floating(model%mass(1)/model%ion_mass(m%from(l)), 0.0_dp, lam, rest(1), &
                    rest(2), rest(3))
                lam = lam + log(1 - model%secondary)
                two = 2/(1 - model%secondary)
                falls = 1
                x = lam - log(many(1) + many(2)*exp(z(2) - z(1)))/2
            end if
        end select
        if (present(barrier)) barrier = x
        ok = .true.
        call leaf()
        if (.not. current) return
        ! The current of the sheath grows with x from that of the random flux of electrons to
        ! that of the ions, between which the falling line of Ohm's law bounds the root.
        ions = t(1, 1)/t(1, 14) + 1 - slip    ! speed of the ions in that of sound
        span = many(1)*t(1, 14)*qe*[ions, ions - exp(x)]
        span = x + (span - t(1, 12))/t(9, 12)
        ok = .false.
        do it = 1, 200
            call leaf()
            f = t(:, 12) - t(:, 9)
            if (f(1) > 0) span(1) = x
            if (.not. f(1) > 0) span(2) = x
            step = -f(1)/f(9)
            ! The rounded corner of the barrier can send Newton back and forth within the bounds.
            if (it > 50 .or. .not. (x + step >= span(1) .and. x + step <= span(2))) &
                step = sum(span)/2 - x
            x = x + step
            if (abs(step) < 1e-13_dp*(1 + abs(x))) exit
        end do
        ok = abs(step) < 1e-9_dp*(1 + abs(x))
        do k = 1, 16
            t([2, 3, 4, 5, 6, 7, 8, 10], k) = t([2, 3, 4, 5, 6, 7, 8, 10], k) - &
                t(9, k)*f([2, 3, 4, 5, 6, 7, 8, 10])/f(9)
        end do
        if (present(barrier)) barrier = x
    contains
        subroutine leaf()
            call target_flow(y(3), y(1), y(2), y(5), v, z(1), z(2), x, slip, &
                end_area, lam, model%gamma(2), model%ion_mass(m%from(l)), qe, &
                model%kap0(1)*model%clog(m%from(l))*model%mixing(3, m%from(l)), &
                model%mass(1), model%over(m%from(l)), m%length(l), m%area(l), &
                falls, two, many(1), many(2), model%force(m%from(l)), model%force_limit(), &
                model%limit_form, merge(1.0_dp, 0.0_dp, v > 0), &    ! no pressure by a flow away
                merge(1.0_dp, 0.0_dp, model%wall_momentum), &
                merge(1.0_dp, 0.0_dp, .not. model%wall_momentum .and. v > slip*sqrt(qe*(many(1)* &
                exp(z(1)) + many(2)*exp(z(2)))/model%ion_mass(m%from(l)))), model%mass(2)/model%ion_mass(m%from(l)), &
                merge(1.0_dp, 0.0_dp, model%mean_speed), &
                t(1, 1), t(2, 1), t(3, 1), t(4, 1), t(5, 1), t(6, 1), t(7, 1), t(8, 1), &
                t(9, 1), t(10, 1), t(1, 2), t(2, 2), t(3, 2), t(4, 2), t(5, 2), t(6, 2), &
                t(7, 2), t(8, 2), t(9, 2), t(10, 2), t(1, 3), t(2, 3), t(3, 3), t(4, 3), &
                t(5, 3), t(6, 3), t(7, 3), t(8, 3), t(9, 3), t(10, 3), t(1, 4), t(2, 4), &
                t(3, 4), t(4, 4), t(5, 4), t(6, 4), t(7, 4), t(8, 4), t(9, 4), t(10, 4), &
                t(1, 5), t(2, 5), t(3, 5), t(4, 5), t(5, 5), t(6, 5), t(7, 5), t(8, 5), &
                t(9, 5), t(10, 5), t(1, 6), t(2, 6), t(3, 6), t(4, 6), t(5, 6), t(6, 6), &
                t(7, 6), t(8, 6), t(9, 6), t(10, 6), t(1, 7), t(2, 7), t(3, 7), t(4, 7), &
                t(5, 7), t(6, 7), t(7, 7), t(8, 7), t(9, 7), t(10, 7), t(1, 8), t(2, 8), &
                t(3, 8), t(4, 8), t(5, 8), t(6, 8), t(7, 8), t(8, 8), t(9, 8), t(10, 8), &
                t(1, 9), t(2, 9), t(3, 9), t(4, 9), t(5, 9), t(6, 9), t(7, 9), t(8, 9), &
                t(9, 9), t(10, 9), t(1, 10), t(2, 10), t(3, 10), t(4, 10), t(5, 10), t(6, 10), &
                t(7, 10), t(8, 10), t(9, 10), t(10, 10), t(1, 11), t(2, 11), t(3, 11), &
                t(4, 11), t(5, 11), t(6, 11), t(7, 11), t(8, 11), t(9, 11), t(10, 11), &
                t(1, 12), t(2, 12), t(3, 12), t(4, 12), t(5, 12), t(6, 12), t(7, 12), t(8, 12), &
                t(9, 12), t(10, 12), t(1, 13), t(2, 13), t(3, 13), t(4, 13), t(5, 13), &
                t(6, 13), t(7, 13), t(8, 13), t(9, 13), t(10, 13), t(1, 14), t(2, 14), &
                t(3, 14), t(4, 14), t(5, 14), t(6, 14), t(7, 14), t(8, 14), t(9, 14), &
                t(10, 14), t(1, 15), t(2, 15), t(3, 15), t(4, 15), t(5, 15), t(6, 15), &
                t(7, 15), t(8, 15), t(9, 15), t(10, 15), t(1, 16), t(2, 16), t(3, 16), &
                t(4, 16), t(5, 16), t(6, 16), t(7, 16), t(8, 16), t(9, 16), t(10, 16))
        end subroutine leaf
    end subroutine sheath

    !> Net outflow of electron and ion energy [W], particles and momentum of each node, the
    !> last two in the units part and speed that turn them into powers. rate is the inverse of
    !> a time step, which enters the Jacobian only.
    subroutine flow_residual(m, model, y, r, ok, jac, rate, wall, side, losses, &
            plate, inner)
        type(fa_mesh_t), intent(in) :: m
        type(flow_model_t), intent(in) :: model
        real(dp), intent(in) :: y(:, :)
        real(dp), intent(out) :: r(:, :)
        logical, intent(out) :: ok
        !> Keeps its pattern from call to call.
        type(csc_sum_t), intent(inout), optional, target :: jac
        real(dp), intent(in), optional :: rate
        !> losses are state%atoms and state%dirt.
        real(dp), intent(out), optional :: wall(:, :), side(3), losses(5), plate(:, :), inner(3)
        !> Units of the equations: particles count with 100 eV, momentum with the unit speed.
        real(dp), parameter :: unit(5) = [1.0_dp, 1.0_dp, 100*qe, speed, volt]
        type(entries_t) :: own_terms
        type(fortsparse_status_t) :: st
        !> Flux of the flow and of conduction to the far end and terms of the own node, per
        !> equation: value, derivatives in the own and in the far state.
        real(dp), allocatable :: f(:, :, :), hot(:, :, :), g(:, :, :)
        !> Power of the current in the field of a leg, which heats the electrons of the node.
        real(dp), allocatable :: joule(:, :), power(:), turning(:)
        real(dp) :: pushed(2)    ! work of E x B at the inner boundary [W]
        !> Power of electrons and ions and ions through the surfaces in the vacuum by drifts.
        real(dp) :: carried(3)
        logical :: core(m%n), behind(m%n), first_time
        real(dp) :: far(5), warm(5), rich(2), ends(2), means(2), t(9, 7), h(5), z(2), w(2), dw(2, 5), both, &
            df(8, 5), wl(8), send, half, lead, sg, aa, ab, b0, kin, own(5), lost_atoms(5), x
        integer :: nf, nt, to(9), n, l, a, k, q, e, bad, s
        !> Share of the flow along the field in the speed of sound at each cell of the wall and its
        !> derivatives in the potential flux, in ln Te and ln Ti there, those of the terms of a leg
        !> in the share at its end and in that of its node, and the leg that carries what E x B
        !> brings to the cell.
        real(dp), allocatable :: slip(:, :), by(:, :, :), enters(:, :)
        integer, allocatable :: gate(:), faces(:, :)
        real(dp) :: more_out, rise, moved(10), drag(7, 3), ride, by_ride(2)
        logical :: good
        !> Nodes and unknowns of the derivatives of the current across the field.
        integer, parameter :: who(12) = [1, 2, 3, 1, 1, 2, 3, 1, 2, 3, 1, 2], &
            what(12) = [3, 3, 3, 1, 2, 2, 2, 5, 5, 5, 4, 4]
        real(dp) :: unit_all(size(y, 1))
        n = m%n; nf = merge(5, 4, allocated(model%ds))
        nt = size(y, 1)
        allocate (f(1 + 2*nt, nt, m%nlegs), hot(1 + 2*nt, nt, m%nlegs), &
            g(1 + 2*nt, nt, m%nlegs), joule(1 + 2*nt, m%nlegs), source=0.0_dp)
        to = [1, 2, 3, 4, 5, 2 + nt, 3 + nt, 4 + nt, 5 + nt]
        r = 0; bad = 0; pushed = 0; carried = 0
        core = .false.
        if (allocated(model%core)) core = model%core
        behind = core
        if (allocated(model%behind)) behind = model%behind
        ! Atoms count in the unit of the ions.
        unit_all = unit(3); unit_all(:nf) = unit(:nf)
        if (present(wall)) wall = 0
        if (present(plate)) plate = 0
        if (model%viscosity > 0 .and. model%drift > 0 .and. model%drift_stress) turning = across()
        allocate (by(5, m%nlegs, 2), enters(3, m%nlegs), source=0.0_dp)
        call open_doors()
        !$omp parallel do schedule(dynamic, 64) reduction(+:bad) &
        !$omp private(a, k, far, warm, rich, ends, means, t, kin) &
        !$omp private(h, z, w, dw, df, wl, sg, aa, ab, both, b0, own, s, good, x, more_out, &
        !$omp rise, moved, e, drag, ride, by_ride, send, half, lead)
        do l = 1, m%nlegs
            a = m%from(l)
            sg = m%dir(l)*sign(1.0_dp, m%b(2, a))
            b0 = norm2(m%b(:, a))
            if (m%tri(l) > 0) then
                own = [y(:3, a), sg*speed*y(4, a), 0.0_dp]
                if (nf > 4) own(5) = volt*y(5, a)
                e = m%door(l)
                moved = 0
                if (e > 0) then
                    call target_state(model, m, l, own, z, wl, df, w, dw, good, x, slip(1, e), &
                        moved)
                else
                    call target_state(model, m, l, own, z, wl, df, w, dw, good, x)
                end if
                if (.not. good) bad = bad + 1
                drag = 0
                if (model%viscosity > 0 .and. good) then
                    kin = 0
                    if (allocated(turning)) kin = turning(a)
                    call wall_stress(model, m, l, own, wl, df, moved, kin, drag)
                end if
                if (present(wall)) wall(:, l) = [wl(1), wl(2) + wl(4) + drag(1, 3), wl(3)]
                if (present(plate)) plate(:, l) = [exp(z), x*exp(z(1)), &
                    merge(wl(5), 0.0_dp, nf > 4)]
                df(:, 4) = df(:, 4)*sg*speed; dw(:, 4) = dw(:, 4)*sg*speed
                df(:, 5) = df(:, 5)*volt; dw(:, 5) = dw(:, 5)*volt
                drag(5, :) = drag(5, :)*sg*speed; drag(6, :) = drag(6, :)*volt
                g(1, 1:3, l) = wl(:3) - [w, 0.0_dp]
                g(2:1 + nf, 1:3, l) = transpose(df(:3, :nf))
                g(2:1 + nf, 1:2, l) = g(2:1 + nf, 1:2, l) - transpose(dw(:, :nf))
                if (nf > 4) then
                    g(1, 5, l) = wl(5)
                    g(2:6, 5, l) = df(5, :)
                end if
                ! Pressure drop and momentum into the wall.
                g(1, 4, l) = sg*(wl(6) + drag(1, 1))
                g(2:1 + nf, 4, l) = sg*(df(6, :nf) + drag(2:1 + nf, 1))
                g(:1 + nf, 2, l) = g(:1 + nf, 2, l) + drag(:1 + nf, 2)
                if (e > 0) then
                    by(:3, l, 1) = moved(:3) - [moved(9:10), 0.0_dp]
                    by(4, l, 1) = sg*(moved(6) + drag(7, 1))
                    by(2, l, 1) = by(2, l, 1) + drag(7, 2)
                    by(5, l, 1) = moved(5)
                end if
                if (gate(a) == l) then
                    ! E x B takes plasma of the cell into the sheath, with the flow along the field
                    ! there. What this costs in kinetic energy is heat of the ions.
                    rise = gate_ratio(l)
                    more_out = (1 - slip(1, a))*rise
                    kin = model%mass(2)*(speed*y(4, a))**2/2
                    both = (wl(8)/model%mass(2))**2/(2*wl(7))
                    ! An impurity arrives with the speed of sound also where the fuel is faster.
                    ride = (model%ion_mass(a) - model%mass(2))/2*slip(1, a)**2*wl(7)**3/ &
                        (m%area(l)*m%bmean(l)/m%bend(l)*exp(y(3, a)))**2
                    by_ride = [3*ride/wl(7), 0.0_dp]
                    if (model%wall_momentum) then
                        ride = (model%ion_mass(a) - model%mass(2))*both
                        by_ride = [-ride/wl(7), 2*ride/wl(8)]
                    end if
                    both = model%mass(2)*both
                    half = merge(0.5_dp, 0.0_dp, model%mean_speed)
                    lead = model%mass(2)*own(4)
                    send = (1 - half)*wl(8) + half*lead*wl(7)
                    rich = qe*[2.5_dp, model%gamma(2)]*exp(y(:2, a) + [model%richer(1, a), &
                        model%richer(2, a)])
                    enters(:, l) = more_out*[rich(1)*wl(7), rich(2)*wl(7) + both + ride, wl(7)]
                    h = [rich(1)*wl(7), (rich(2) + kin)*wl(7) + both + ride - own(4)*send, wl(7), &
                        sg*send, 0.0_dp]
                    g(1, :nf, l) = g(1, :nf, l) + more_out*h(:nf)
                    by(:, l, 2) = -rise*h
                    if (.not. model%wall_momentum) by(2, l, 2) = by(2, l, 2) + more_out*2*ride/slip(1, a)
                    moved(1:5) = push(moved(7), moved(8), rich, [kin, both, own(4), half, lead], &
                        wl(7:8), sg)
                    moved(2) = moved(2) + dot_product(by_ride, moved(7:8))
                    by(:, l, 1) = by(:, l, 1) + more_out*moved(1:5)
                    do s = 1, nf
                        moved(1:5) = push(df(7, s), df(8, s), rich, [kin, both, own(4), half, lead], &
                            wl(7:8), sg)
                        moved(2) = moved(2) + dot_product(by_ride, df(7:8, s))
                        if (s == 3 .and. .not. model%wall_momentum) moved(2) = moved(2) - 2*ride
                        if (s < 3) moved(s) = moved(s) + rich(s)*wl(7)
                        if (s == 4) moved(2) = moved(2) + model%mass(2)*speed**2*y(4, a)*wl(7) &
                            - sg*speed*send
                        if (s == 4) moved([2, 4]) = moved([2, 4]) + &
                            half*model%mass(2)*speed*wl(7)*[-sg*own(4), 1.0_dp]
                        g(1 + s, :nf, l) = g(1 + s, :nf, l) + more_out*moved(:nf)
                    end do
                end if
                cycle
            end if
            far = 0; warm = 0; ends = 0; means = 0
            rich = [model%richer(1, a), model%richer(2, a)]
            both = model%ion_mass(a)/2
            do k = m%first(l), m%first(l + 1) - 1
                far(:nf) = far(:nf) + m%share(k)*y(:nf, m%node(k))
                warm(:nf) = warm(:nf) + m%weight(k)*y(:nf, m%node(k))
                both = both + m%share(k)*model%ion_mass(m%node(k))/2
                do s = 1, 2
                    ends(s) = ends(s) + m%share(k)*model%richer(s, m%node(k))
                    means(s) = means(s) + m%weight(k)*model%richer(s, m%node(k))
                end do
            end do
            aa = m%area(l)*m%bmean(l)/b0
            ab = m%area(l)*m%bmean(l)/m%bend(l)
            do s = 1, 0, -1
                ! Temperatures times the electrons and ions per ion of the fuel, which moves all
                ! of them: the pressure of an impurity drags the fuel with it. Its inertia is in drag.
                call leg_flow(y(3, a), far(3), y(1, a) + rich(1), far(1) + ends(1), &
                    y(2, a) + rich(2), far(2) + ends(2), &
                    sg*speed*y(4, a), sg*speed*far(4), aa, ab, model%mass(2), model%ion_mass(a), &
                    2*both - model%ion_mass(a), qe, real(s, dp), &
                    merge(1.0_dp, 0.0_dp, model%upstream_density), &
                    merge(1.0_dp, 0.0_dp, sg*(aa*y(4, a) + ab*far(4)) > 0), model%damping, &
                    t(1, 1), t(2, 1), t(3, 1), t(4, 1), t(5, 1), t(6, 1), t(7, 1), t(8, 1), &
                    t(9, 1), t(1, 2), t(2, 2), t(3, 2), t(4, 2), t(5, 2), t(6, 2), t(7, 2), &
                    t(8, 2), t(9, 2), t(1, 3), t(2, 3), t(3, 3), t(4, 3), t(5, 3), t(6, 3), &
                    t(7, 3), t(8, 3), t(9, 3), t(1, 4), t(2, 4), t(3, 4), t(4, 4), t(5, 4), &
                    t(6, 4), t(7, 4), t(8, 4), t(9, 4), t(1, 5), t(2, 5), t(3, 5), t(4, 5), &
                    t(5, 5), t(6, 5), t(7, 5), t(8, 5), t(9, 5), t(1, 6), t(2, 6), t(3, 6), &
                    t(4, 6), t(5, 6), t(6, 6), t(7, 6), t(8, 6), t(9, 6), t(1, 7), t(2, 7), &
                    t(3, 7), t(4, 7), t(5, 7), t(6, 7), t(7, 7), t(8, 7), t(9, 7))
                if (t(1, 1) >= 0) exit
            end do
            ! Leaf order: n, momentum, energies, force, works; la, lb, ea, eb, ia, ib, ua, ub.
            t(8:9, :) = t(8:9, :)*sg*speed
            f(to, 3, l) = t([1, 4, 6, 2, 8, 5, 7, 3, 9], 1)
            f(to, 4, l) = sg*t([1, 4, 6, 2, 8, 5, 7, 3, 9], 2)
            f(to, 1, l) = t([1, 4, 6, 2, 8, 5, 7, 3, 9], 3)
            f(to, 2, l) = t([1, 4, 6, 2, 8, 5, 7, 3, 9], 4)
            g(to, 4, l) = sg*t([1, 4, 6, 2, 8, 5, 7, 3, 9], 5)
            g(to, 1, l) = -t([1, 4, 6, 2, 8, 5, 7, 3, 9], 6)
            g(to, 2, l) = -t([1, 4, 6, 2, 8, 5, 7, 3, 9], 7)
            if (model%viscosity > 0) then
                kin = 0
                if (allocated(turning)) kin = (turning(a) + sum(m%weight(m%first(l): &
                    m%first(l + 1) - 1)*turning(m%node(m%first(l):m%first(l + 1) - 1))))/2
                call leg_viscosity(y(3, a), warm(3), y(2, a), warm(2), sg*speed*y(4, a), &
                    sg*speed*warm(4), m%area(l), m%length(l), sqrt(b0/m%bmean(l)), &
                    sqrt(m%bend(l)/m%bmean(l)), model%viscosity*qe*model%tau0* &
                    sqrt(2*model%mass(2)/model%mass(1))*model%clog(a)*model%mixing(2, a)* &
                    model%weaker(2, a), model%stress_limit, &
                    model%over(a), model%mass(2), qe, kin, model%limit_form, &
                    t(1, 1), t(2, 1), t(3, 1), t(4, 1), t(5, 1), t(6, 1), t(7, 1), &
                    t(1, 2), t(2, 2), t(3, 2), t(4, 2), t(5, 2), t(6, 2), t(7, 2), &
                    t(1, 3), t(2, 3), t(3, 3), t(4, 3), t(5, 3), t(6, 3), t(7, 3))
                call hold_stress(model%tangent, kin*m%length(l), [sqrt(b0/m%bmean(l)), &
                    sqrt(m%bend(l)/m%bmean(l))], sg*speed*[y(4, a), warm(4)], t(:7, :3))
                t(6:7, :3) = t(6:7, :3)*sg*speed
                associate (at => [1, 4, 4 + nt, 3, 3 + nt, 5, 5 + nt])
                    hot(at, 4, l) = -sg*t(:7, 2)
                    g(at, 4, l) = g(at, 4, l) + sg*(t(:7, 2) - t(:7, 1))
                    g(at, 2, l) = g(at, 2, l) - t(:7, 3)
                end associate
            end if
            do s = 1, 2
                both = merge(1.0_dp, model%weaker(1, a), s == 1)
                call parallel_heat(y(3, a) + rich(s), warm(3) + means(s), y(s, a), warm(s), &
                    model%kap0(s)*model%clog(a)*model%mixing(s, a)*both, model%power(s), qe, model%mass(s), &
                    model%limit(s), model%over(a), m%length(l), m%area(l), &
                    merge(1.0_dp, 0.0_dp, y(s, a) > warm(s)), model%limit_form, &
                    hot(1, s, l), hot(4, s, l), hot(4 + nt, s, l), hot(1 + s, s, l), &
                    hot(1 + nt + s, s, l))
                if (model%tangent < 1) call hold_heat(model%tangent, model%power(s) + 1, &
                    y(s, a), warm(s), [1 + s, 1 + nt + s], hot(:, s, l))
            end do
            if (nf < 5) cycle
            do s = 1, 0, -1
                call leg_current(y(3, a) + rich(1), warm(3) + means(1), y(1, a), warm(1), &
                    volt*y(5, a), volt*warm(5), model%kap0(1)*model%clog(a)*model%mixing(3, a), &
                    model%mass(1), model%over(a), m%length(l), &
                    model%link*m%area(l), qe, real(s, dp), model%force(a), model%force_limit(), &
                    model%limit_form, merge(1.0_dp, 0.0_dp, y(1, a) > warm(1)), t(1, 1), t(2, 1), t(3, 1), &
                    t(4, 1), t(5, 1), t(6, 1), &
                    t(7, 1), t(1, 2), t(2, 2), t(3, 2), t(4, 2), t(5, 2), t(6, 2), t(7, 2), t(1, 3), &
                    t(2, 3), t(3, 3), t(4, 3), t(5, 3), t(6, 3), t(7, 3))
                ! Electrons bring the heat of the end they come from.
                if (t(1, 1) < 0) exit
            end do
            t(6:7, :) = t(6:7, :)*volt
            associate (at => [1, 4, 4 + nt, 2, 2 + nt, 6, 6 + nt])
                hot(at, 5, l) = t(:7, 1)
                hot(at, 1, l) = hot(at, 1, l) + t(:7, 2)
                joule(at, l) = -t(:7, 3)
            end associate
        end do
        ok = bad == 0
        if (.not. ok) return
        do e = 3, nf
            f(:, e, :) = f(:, e, :)*unit(e); g(:, e, :) = g(:, e, :)*unit(e)
            hot(:, e, :) = hot(:, e, :)*unit(e)
            by(e, :, :) = by(e, :, :)*unit(e)
        end do
        if (present(wall)) call through_doors()
        if (present(jac)) call jacobian_of_legs()
        lost_atoms = 0
        if (allocated(model%atoms)) then
            if (present(jac)) then
                call atoms_terms(m, model%atoms, model%mass(2), speed, y, &
                    g(:nf + 1, 3, :)/unit(3), unit_all, r, lost_atoms(:4), own_terms)
            else
                call atoms_terms(m, model%atoms, model%mass(2), speed, y, &
                    g(:nf + 1, 3, :)/unit(3), unit_all, r, lost_atoms(:4))
            end if
        end if
        ! Only what the plasma itself carries counts at the inner boundary. The heat of the atoms
        ! leaves with them.
        lost_atoms(4) = lost_atoms(4) - sum(r(2, :), mask=behind)
        where (spread(behind, 1, 4)) r(:4, :) = 0
        do l = 1, m%nlegs
            a = m%from(l)
            r(:, a) = r(:, a) + f(1, :, l) + hot(1, :, l) + g(1, :, l)
            r(1, a) = r(1, a) + joule(1, l)
            do k = m%first(l), m%first(l + 1) - 1
                r(:, m%node(k)) = r(:, m%node(k)) - m%share(k)*f(1, :, l) &
                    - m%weight(k)*hot(1, :, l)
            end do
        end do
        call links()
        if (nf > 4) call drifts()
        if (present(jac)) call follow_doors()
        if (allocated(model%dirt)) then
            allocate (power(n))
            if (present(jac)) then
                call radiation_terms(m, model%dirt, y, r, own_terms, power, &
                    [(model%richer(1, a), a=1, n)])
            else
                call radiation_terms(m, model%dirt, y, r, power=power, &
                    rich=[(model%richer(1, a), a=1, n)])
            end if
            where (behind) r(1, :) = r(1, :) - power
            lost_atoms(5) = sum(power, mask=.not. behind)
        end if
        if (allocated(model%leak)) call leaks(side)
        if (present(side)) side = side + carried
        if (allocated(model%atoms) .and. (allocated(model%leak) .or. allocated(model%passing))) &
            call come_back()
        do a = 1, n
            if (core(a)) then
                r(:2, a) = r(:2, a) - model%heat(:, a)
                if (.not. present(rate)) cycle
                do s = 1, 2
                    kin = 1.5_dp*qe*m%vol(a)*exp(y(3, a) + y(s, a))*rate
                    call put(s, a, s, a, kin); call put(s, a, 3, a, kin)
                end do
                cycle
            end if
            r(:4, a) = r(:4, a) - unit(:4)*[model%heat(1, a), model%heat(2, a), model%source(a), &
                model%push(a)]
            if (allocated(model%extra)) then
                call more(a)
                if (allocated(model%broken)) call molecules(a)
            end if
            if (model%tau0 > 0 .and. .not. behind(a)) then
                h(:4) = m%vol(a)*model%to_ions(a, y(3, a), y(1, a), y(2, a))
                r(1:2, a) = r(1:2, a) + [h(1), -h(1)]
                call put(1, a, 3, a, h(2)); call put(1, a, 1, a, h(3)); call put(1, a, 2, a, h(4))
                call put(2, a, 3, a, -h(2)); call put(2, a, 1, a, -h(3))
                call put(2, a, 2, a, -h(4))
            end if
            ! New ions are at rest and gain the energy of the flow as heat.
            kin = model%mass(2)*speed**2/2*model%source(a)
            r(2, a) = r(2, a) - kin*y(4, a)**2
            call put(2, a, 4, a, -2*kin*y(4, a))
            if (allocated(model%drag)) then
                kin = model%drag(1, a) + model%drag(2, a)*speed*y(4, a)
                r(4, a) = r(4, a) + unit(4)*kin
                r(2, a) = r(2, a) - speed*y(4, a)*kin
                call put(4, a, 4, a, unit(4)*model%drag(2, a)*speed)
                call put(2, a, 4, a, -speed*(kin + model%drag(2, a)*speed*y(4, a)))
            end if
            if (.not. present(rate)) cycle
            ! Energy, particles and momentum stored in the volume of the node.
            kin = m%vol(a)*exp(y(3, a))*rate
            do s = 1, 2
                call put(s, a, s, a, 1.5_dp*qe*kin*exp(y(s, a)))
                call put(s, a, 3, a, 1.5_dp*qe*kin*exp(y(s, a)))
            end do
            call put(3, a, 3, a, kin*unit(3))
            call put(4, a, 4, a, kin*model%ion_mass(a)*speed*unit(4))
            if (.not. allocated(model%atoms) .or. behind(a)) cycle
            s = size(y, 1)
            kin = m%vol(a)*exp(y(s, a))*rate
            call put(s, a, s, a, kin*unit(3))
            call put(2, a, 2, a, 1.5_dp*qe*kin*exp(y(2, a)))
            call put(2, a, s, a, 1.5_dp*qe*kin*exp(y(2, a)))
            call put(4, a, 4, a, kin*model%mass(2)*speed*unit(4))
        end do
        if (present(losses)) losses = lost_atoms
        if (present(inner)) inner = 0
        if (any(core)) call one_core()
        ok = all(ieee_is_finite(r))
        if (.not. present(jac)) return
        if (any(core)) call one_core_rows()
        call jac%finish(st)
    contains
        !> The sum of the balances of all nodes beyond the inner boundary in place of that of
        !> the first one, and the conditions of flow_model_t%core in place of all others.
        subroutine one_core()
            integer :: first, a1
            if (present(inner)) inner = [sum(r(1, :), core) + sum(model%heat(1, :), core) + &
                pushed(1), sum(r(2, :), core) + sum(model%heat(2, :), core) + pushed(2), &
                sum(r(3, :), core)/unit(3)]
            first = findloc(core, .true., 1)
            r(:2, first) = [sum(r(1, :), core), sum(r(2, :), core)]
            do a1 = first, n
                if (.not. core(a1)) cycle
                r(3:4, a1) = [y(3, a1) - model%ln_core, y(4, a1)]
                if (a1 > first) r(:2, a1) = y(:2, a1) - y(:2, first)
            end do
        end subroutine one_core

        !> The pattern of the matrix and what the legs give. Of the nodes beyond the inner boundary
        !> the first one gets the energy of all, and no other balance counts.
        subroutine jacobian_of_legs()
            integer :: first, a1
            ! With the zeros of the first matrix the pattern holds most of what comes later.
            first_time = .not. allocated(jac%a%val)
            call jac%start(nt*n, nt*n)
            if (any(core)) then
                first = findloc(core, .true., 1)
                jac%into = [(a1, a1=1, nt*n)]
                jac%into(:n) = merge(first, jac%into(:n), core)
                jac%into(n + 1:2*n) = merge(n + first, jac%into(n + 1:2*n), core)
                jac%into(2*n + 1:3*n) = merge(0, jac%into(2*n + 1:3*n), core)
                jac%into(3*n + 1:4*n) = merge(0, jac%into(3*n + 1:4*n), core)
            end if
            own_terms%total => jac
            own_terms%drop = [behind, behind, behind, behind]
            call leg_matrix(m, m%share, f, g, jac)
            call leg_matrix(m, m%weight, hot, reshape(joule, [1 + 2*nt, 1, m%nlegs]), jac)
            ! Most of the pattern is known with this, and the rest finds its place.
            if (first_time) call jac%finish(st)
        end subroutine jacobian_of_legs

        subroutine one_core_rows()
            integer :: first, a1, e1
            first = findloc(core, .true., 1)
            deallocate (jac%into)
            do a1 = first, n
                if (.not. core(a1)) cycle
                do e1 = 1, 4
                    if (e1 < 3 .and. a1 == first) cycle
                    call put(e1, a1, e1, a1, 1.0_dp)
                    if (e1 < 3) call put(e1, a1, e1, first, -1.0_dp)
                end do
            end do
        end subroutine one_core_rows

        !> What E x B carries into the faces of a cell at the wall enters the sheath there. The
        !> flow along the field of the legs next to it then arrives with the rest of the speed of
        !> sound (docs/transport-3d.md, (17a)).
        subroutine open_doors()
            integer :: l1, a1
            real(dp) :: hot1(2)
            allocate (slip(4, n), gate(n))
            slip = 0; slip(1, :) = 1; gate = 0
            if (nf < 5 .or. .not. model%drift > 0) return
            call plate_slip(m, [(drift_share(a1), a1=1, n)], &
                [(sqrt(qe*(exp(y(1, a1) + model%richer(1, a1)) + exp(y(2, a1) + &
                model%richer(2, a1)))/model%ion_mass(a1)), a1=1, n)], y(5, :), slip(1, :), &
                slip(2, :), slip(3, :), model%passing)
            do a1 = 1, n
                hot1 = [exp(y(1, a1) + model%richer(1, a1)), exp(y(2, a1) + model%richer(2, a1))]
                ! The flux is given over the speed of sound.
                slip(3:4, a1) = slip(3, a1)*(-hot1/sum(hot1)/2)
            end do
            do l1 = 1, m%nlegs
                a1 = m%from(l1)
                if (m%tri(l1) == 0 .or. .not. m%doorway(a1) > 0) cycle
                if (gate(a1) > 0) then
                    if (m%length(gate(a1)) < m%length(l1)) cycle
                end if
                gate(a1) = l1
            end do
            allocate (faces(4, n), source=0)
            do l1 = 1, size(m%rim, 2)
                a1 = m%rim(1, l1)
                if (allocated(model%passing)) then
                    if (model%passing(l1) > 0) cycle
                end if
                faces(1 + count(faces(:, a1) > 0), a1) = l1
            end do
        end subroutine open_doors

        !> Change of h with those of wl(7), wl(8) and send.
        pure function push(d7, d8, heat, flow, now, sign1) result(dh)
            real(dp), intent(in) :: d7, d8, heat(2), flow(5), now(2), sign1
            real(dp) :: dh(5), d9
            d9 = (1 - flow(4))*d8 + flow(4)*flow(5)*d7
            dh = [heat(1)*d7, (heat(2) + flow(1))*d7 + flow(2)*(2*d8/now(2) - d7/now(1)) - &
                flow(3)*d9, d7, sign1*d9, 0.0_dp]
        end function push

        !> Cross section of the legs that end next to the node of a leg over that of the leg.
        real(dp) function gate_ratio(l1)
            integer, intent(in) :: l1
            gate_ratio = m%ending(m%from(l1))*m%bend(l1)/(m%area(l1)*m%bmean(l1))
        end function gate_ratio

        !> What E x B brings arrives at the ends of all legs next to the cell.
        subroutine through_doors()
            real(dp) :: add1(3, n)
            integer :: l1, a1
            add1 = 0
            do a1 = 1, n
                l1 = gate(a1)
                if (l1 > 0) add1(:, a1) = enters(:, l1)
            end do
            do l1 = 1, m%nlegs
                a1 = m%door(l1)
                if (a1 == 0) cycle
                wall(:, l1) = wall(:, l1) + add1(:, a1)*m%part(l1)
            end do
        end subroutine through_doors

        !> Derivatives of the legs in the share of the flow along the field at the wall.
        subroutine follow_doors()
            integer :: l1, a1, b1, e1, way
            real(dp) :: back
            if (.not. allocated(faces)) return
            back = 0
            if (allocated(model%atoms)) back = model%atoms%recycling
            do l1 = 1, m%nlegs
                b1 = m%from(l1)
                do way = 1, 2
                    a1 = merge(m%door(l1), b1, way == 1)
                    if (a1 == 0 .or. (way == 2 .and. gate(b1) /= l1)) cycle
                    do e1 = 1, nf
                        call follow(e1, b1, a1, by(e1, l1, way))
                    end do
                    if (.not. back > 0) cycle
                    call follow(nt, b1, a1, -back*by(3, l1, way))
                    if (model%atoms%carries) call follow(2, b1, a1, -back*by(3, l1, way)/unit(3)* &
                        (qe*model%atoms%release + model%mass(2)*(speed*y(4, b1))**2/2))
                end do
            end do
        end subroutine follow_doors

        subroutine follow(e1, b1, a1, slope)
            integer, intent(in) :: e1, b1, a1
            real(dp), intent(in) :: slope
            real(dp) :: rate1
            integer :: k1, q1
            do k1 = 1, 2
                call put(e1, b1, k1, a1, slope*slip(2 + k1, a1))
            end do
            do q1 = 1, count(faces(:, a1) > 0)
                do k1 = 1, size(m%face, 1)
                    rate1 = m%turn_rim(k1, faces(q1, a1))
                    if (abs(rate1) > 0) call put(e1, b1, 5, m%rim(k1, faces(q1, a1)), &
                        slope*slip(2, a1)*drift_share(a1)*volt*rate1)
                end do
            end do
        end subroutine follow

        !> Ions, with the momentum along the field that they have, and heat through the outer
        !> boundary.
        subroutine leaks(lost)
            real(dp), intent(inout), optional :: lost(3)
            real(dp) :: f1(4, 3)
            integer :: a1, e1, s1
            do a1 = 1, n
                if (.not. model%leak(a1) > 0) cycle
                f1 = flow_leak(model, a1, y(:, a1))
                r(:3, a1) = r(:3, a1) + [f1(1, 2:), unit(3)*f1(1, 1)]
                r(4, a1) = r(4, a1) + unit(4)*model%mass(2)*speed*y(4, a1)*f1(1, 1)
                if (present(lost)) lost = lost + f1(1, [2, 3, 1]) + &
                    [0.0_dp, model%mass(2)*(speed*y(4, a1))**2/2*f1(1, 1), 0.0_dp]
                call put(4, a1, 4, a1, unit(4)*model%mass(2)*speed*f1(1, 1))
                do e1 = 1, 3
                    do s1 = 1, 2
                        call put(s1, a1, e1, a1, f1(1 + e1, 1 + s1))
                    end do
                    call put(3, a1, e1, a1, unit(3)*f1(1 + e1, 1))
                    call put(4, a1, e1, a1, unit(4)*model%mass(2)*speed*y(4, a1)* &
                        f1(1 + e1, 1))
                end do
            end do
        end subroutine leaks

        !> Atoms from the ions that leave through the surfaces in the vacuum, as in side_ions. The
        !> sums over a surface couple all its nodes.
        subroutine come_back()
            type(triplets_t) :: by1
            real(dp) :: out1(n), ions1(n), heat1(n), back, leaving, share1, sums(size(y), 2)
            integer :: at(n), s1, a1, i1, c1
            back = model%atoms%recycling
            ions1 = back*side_ions(m, model, y)
            r(nt, :) = r(nt, :) - ions1*unit(3)
            ! They start at rest with the energy of release, as those from the wall.
            heat1 = 0
            if (model%atoms%carries) then
                heat1 = qe*model%atoms%release + model%mass(2)*(speed*y(4, :))**2/2
                r(2, :) = r(2, :) - ions1*heat1
                lost_atoms(4) = lost_atoms(4) - sum(ions1)*qe*model%atoms%release
                do a1 = 1, n
                    call put(2, a1, 4, a1, -ions1(a1)*model%mass(2)*speed**2*y(4, a1))
                end do
            end if
            if (.not. present(jac)) return
            call through_surfaces(m, model, y, out1, at, by1)
            do s1 = 1, maxval(at)
                leaving = sum(out1, at == s1 .and. out1 > 0)
                if (.not. leaving > 0) cycle
                share1 = sum(out1, at == s1)/leaving
                if (.not. share1 > 0) cycle
                sums = 0
                do i1 = 1, by1%top
                    a1 = by1%row(i1)
                    if (at(a1) /= s1) cycle
                    associate (sum1 => sums(by1%col(i1), :))
                        sum1(1) = sum1(1) + by1%value(i1)
                        if (out1(a1) > 0) sum1(2) = sum1(2) + by1%value(i1)
                    end associate
                    if (out1(a1) > 0) call born(a1, by1%col(i1), heat1(a1), &
                        back*share1*by1%value(i1))
                end do
                do c1 = 1, size(sums, 1)
                    sums(c1, 1) = back*(sums(c1, 1) - share1*sums(c1, 2))/leaving
                    if (.not. abs(sums(c1, 1)) > 0) cycle
                    do a1 = 1, n
                        if (at(a1) == s1 .and. out1(a1) > 0) call born(a1, c1, heat1(a1), &
                            sums(c1, 1)*out1(a1))
                    end do
                end do
            end do
        end subroutine come_back

        !> Derivative of the atoms that start at node a1 in the unknown c1, each with the energy heat1.
        subroutine born(a1, c1, heat1, value)
            integer, intent(in) :: a1, c1
            real(dp), intent(in) :: heat1, value
            call own_terms%add((nt - 1)*n + a1, c1, -value*unit(3))
            if (model%atoms%carries) call own_terms%add(n + a1, c1, -value*heat1)
        end subroutine born

        subroutine put(e1, a1, e2, a2, value)
            integer, intent(in) :: e1, a1, e2, a2
            real(dp), intent(in) :: value
            if (.not. present(jac)) return
            if (abs(value) > 0 .or. first_time) call jac%add((e1 - 1)*n + a1, (e2 - 1)*n + a2, value)
        end subroutine put

        !> Ions of molecules and what the electrons spend on them beyond the energy of ions.
        !> That goes to the atoms and with them to the wall.
        subroutine molecules(a)
            integer, intent(in) :: a
            real(dp) :: f, df(2), ions, power, kin, di(2)
            call molecule_rate(model%atoms, y(1, a), y(3, a) + model%richer(1, a), &
                model%broken(4, a), f, df)
            power = model%broken(2, a)*exp(f - model%broken(3, a))
            ions = model%broken(1, a)*exp(f - model%broken(3, a))
            di = df
            if (ions < 0) then
                ions = ions*exp(y(3, a) - model%held(1, a)); di(2) = di(2) + 1
            end if
            kin = model%mass(2)*(speed*y(4, a))**2/2
            lost_atoms([2, 4]) = lost_atoms([2, 4]) + [ions, power - qe*ionisation_ev*ions + &
                kin*ions]
            r(3, a) = r(3, a) - unit(3)*ions
            r(1, a) = r(1, a) + power
            call put(3, a, 1, a, -unit(3)*ions*di(1))
            call put(3, a, 3, a, -unit(3)*ions*di(2))
            call put(1, a, 1, a, power*df(1))
            call put(1, a, 3, a, power*df(2))
        end subroutine molecules

        !> Ions made of more_atoms, what the electrons spend on them, and extra.
        subroutine more(a)
            integer, intent(in) :: a
            real(dp) :: f(2), df(2, 2), made, light, heat, density, u, &
                hot, force
            logical :: less
            density = y(3, a) + model%richer(1, a)
            call ln_rate(model%atoms%ionisation, y(1, a), density, f(1), df(:, 1))
            call ln_rate(model%atoms%line, y(1, a), density, f(2), df(:, 2))
            density = model%held(1, a) + model%richer(1, a)
            less = model%more_atoms(a) < 0
            if (less) then
                density = y(3, a) + model%richer(1, a) + y(nf + 1, a) - model%held(3, a); df(2, :) = df(2, :) + 1
            end if
            made = model%more_atoms(a)*exp(f(1) + density)
            light = model%more_atoms(a)*exp(f(2) + density)
            hot = model%extra(3, a)*exp(y(2, a) - model%held(2, a))
            heat = model%extra(1, a) + model%extra(3, a) - hot
            ! The energy given to the plasma is its heat and that of its flow.
            u = speed*y(4, a)
            force = model%extra(2, a) - model%extra(4, a)*(u - speed*model%held(4, a))
            lost_atoms([1, 2, 4]) = lost_atoms([1, 2, 4]) + [light, made, &
                model%mass(2)*u**2/2*made - u*force - heat]
            r(3, a) = r(3, a) - unit(3)*made
            r(4, a) = r(4, a) - unit(4)*force
            r(1, a) = r(1, a) + qe*ionisation_ev*made + light
            r(2, a) = r(2, a) - heat
            call put(3, a, 1, a, -unit(3)*made*df(1, 1))
            call put(3, a, 3, a, -unit(3)*made*df(2, 1))
            call put(1, a, 1, a, qe*ionisation_ev*made*df(1, 1) + light*df(1, 2))
            call put(1, a, 3, a, qe*ionisation_ev*made*df(2, 1) + light*df(2, 2))
            call put(2, a, 2, a, hot)
            call put(4, a, 4, a, unit(4)*model%extra(4, a)*speed)
            if (less) call put(3, a, nf + 1, a, -unit(3)*made)
            if (less) call put(1, a, nf + 1, a, qe*ionisation_ev*made + light)
        end subroutine more

        !> Diffusion across the field with the density gradient, viscosity and conduction.
        subroutine links()
            integer :: i, id(3), side1
            real(dp) :: c(3), lost(3)
            lost = 0
            do i = 1, m%nlinks
                id = merge(m%link(:, i), m%link(1, i), m%link(:, i) > 0)
                c = m%c(:, i)
                if (id(2) /= id(1)) call flow_to(id, c(1:2), .false., lost)
                if (id(3) /= id(1)) call flow_to(id([1, 3, 2]), c([3, 2]), .false., lost)
                if (nf < 5) cycle
                if (id(2) /= id(1)) call current_to(id, c(1:2))
                if (id(3) /= id(1)) call current_to(id([1, 3, 2]), c([3, 2]))
            end do
            if (model%decay > 0) then
                do side1 = 1, n
                    if (m%side(side1) > 0) call flow_to([side1, side1, side1], &
                        [m%side(side1)/model%decay, 0.0_dp], .true., lost)
                end do
            end if
            if (present(side)) side = lost
        end subroutine links

        !> From node id(1) to id(2) with the gradient towards id(3), or out of the plasma.
        subroutine flow_to(id, c, out, lost)
            integer, intent(in) :: id(3)
            real(dp), intent(in) :: c(2)
            logical, intent(in) :: out
            real(dp), intent(inout) :: lost(3)
            real(dp) :: u(11, 5), yn(4, 3), x(5), e2(5), near(2), next(2)
            integer :: i1, j1, eq, who(10), what(10)
            yn = y(:4, id)
            if (out) then
                yn(:3, 2:3) = -700; yn(4, 2:3) = 0
            end if
            near = [(model%richer(i1, id(1)), i1=1, 2)]; next = [(model%richer(i1, id(2)), i1=1, 2)]
            call cross_flow(yn(3, 1), yn(3, 2), yn(3, 3), yn(1, 1) + near(1), yn(1, 2) + next(1), &
                yn(2, 1) + near(2), yn(2, 2) + next(2), speed*yn(4, 1), speed*yn(4, 2), speed*yn(4, 3), model%d(id(1)), &
                model%eta(id(1)), c(1), c(2), model%mass(2), qe, &
                u(1, 1), u(2, 1), u(3, 1), u(4, 1), u(5, 1), u(6, 1), u(7, 1), u(8, 1), &
                u(9, 1), u(10, 1), u(11, 1), u(1, 2), u(2, 2), u(3, 2), u(4, 2), u(5, 2), &
                u(6, 2), u(7, 2), u(8, 2), u(9, 2), u(10, 2), u(11, 2), u(1, 3), u(2, 3), &
                u(3, 3), u(4, 3), u(5, 3), u(6, 3), u(7, 3), u(8, 3), u(9, 3), u(10, 3), &
                u(11, 3), u(1, 4), u(2, 4), u(3, 4), u(4, 4), u(5, 4), u(6, 4), u(7, 4), &
                u(8, 4), u(9, 4), u(10, 4), u(11, 4), &
                u(1, 5), u(2, 5), u(3, 5), u(4, 5), u(5, 5), u(6, 5), u(7, 5), u(8, 5), &
                u(9, 5), u(10, 5), u(11, 5))
            u(9:11, :) = u(9:11, :)*speed
            who = [1, 2, 3, 1, 2, 1, 2, 1, 2, 3]
            what = [3, 3, 3, 1, 1, 2, 2, 4, 4, 4]
            ! Leaf order n, momentum, e, i.
            do i1 = 1, 4
                eq = merge(i1 + 2, i1 - 2, i1 < 3)
                u(:, i1) = u(:, i1)*unit(eq)
                r(eq, id(1)) = r(eq, id(1)) + u(1, i1)
                if (.not. out) r(eq, id(2)) = r(eq, id(2)) - u(1, i1)
                if (out .and. eq < 4) lost(eq) = lost(eq) + u(1, i1)/unit(eq)
                do j1 = 1, 10
                    if (.not. abs(u(1 + j1, i1)) > 0) cycle
                    if (out .and. who(j1) > 1) cycle
                    call put(eq, id(1), what(j1), id(who(j1)), u(1 + j1, i1))
                    if (.not. out) call put(eq, id(2), what(j1), id(who(j1)), -u(1 + j1, i1))
                end do
            end do
            ! Both nodes share the heat of the viscosity, or the wall takes it.
            if (out) then
                lost(2) = lost(2) + u(1, 5)
            else
                do i1 = 1, 2
                    r(2, id(i1)) = r(2, id(i1)) - u(1, 5)/2
                    do j1 = 1, 10
                        if (abs(u(1 + j1, 5)) > 0) call put(2, id(i1), what(j1), id(who(j1)), &
                            -u(1 + j1, 5)/2)
                    end do
                end do
            end if
            do i1 = 1, 2
                call cross_heat(yn(3, 1) + near(i1), yn(i1, 1), yn(i1, 2), yn(i1, 3), model%chi(i1, id(1)), &
                    qe, c(1), c(2), 0.0_dp, x(1), x(2), x(3), x(4), x(5), e2(1), e2(2), e2(3), &
                    e2(4), e2(5))
                r(i1, id(1)) = r(i1, id(1)) + x(1)
                call put(i1, id(1), 3, id(1), x(2)); call put(i1, id(1), i1, id(1), x(3))
                if (out) then
                    lost(i1) = lost(i1) + x(1)
                    cycle
                end if
                r(i1, id(2)) = r(i1, id(2)) - x(1)
                call put(i1, id(1), i1, id(2), x(4)); call put(i1, id(1), i1, id(3), x(5))
                call put(i1, id(2), 3, id(1), -x(2)); call put(i1, id(2), i1, id(1), -x(3))
                call put(i1, id(2), i1, id(2), -x(4)); call put(i1, id(2), i1, id(3), -x(5))
            end do
        end subroutine flow_to

        !> Current from node id(1) to id(2) with the gradient towards id(3). None passes the
        !> side of the wall. Ions carry it: inside the separatrix it balances their magnetic
        !> drift, and without it the two would not leave a closed surface at the same rate.
        subroutine current_to(id, c)
            integer, intent(in) :: id(3)
            real(dp), intent(in) :: c(2)
            real(dp) :: u(13, 4), yn(5, 3), amb, flow, inertia
            integer :: i1, j1
            yn = y(:5, id)
            amb = 0; flow = 0
            if (allocated(model%ambipolar)) amb = model%ambipolar(id(1))
            if (allocated(model%poloidal)) flow = model%poloidal(id(1))
            call cross_current(yn(3, 1), yn(3, 2), yn(3, 3), yn(1, 1), yn(2, 1), yn(2, 2), &
                yn(2, 3), volt*yn(5, 1), volt*yn(5, 2), volt*yn(5, 3), speed*yn(4, 1), &
                speed*yn(4, 2), model%ds(id(1)), c(1), c(2), qe, amb, flow, model%mass(2), &
                model%ds_per_ev, &
                u(1, 1), u(2, 1), u(3, 1), u(4, 1), u(5, 1), u(6, 1), u(7, 1), u(8, 1), &
                u(9, 1), u(10, 1), u(11, 1), u(12, 1), u(13, 1), u(1, 2), u(2, 2), u(3, 2), &
                u(4, 2), u(5, 2), u(6, 2), u(7, 2), u(8, 2), u(9, 2), u(10, 2), u(11, 2), &
                u(12, 2), u(13, 2), u(1, 3), u(2, 3), u(3, 3), u(4, 3), u(5, 3), u(6, 3), &
                u(7, 3), u(8, 3), u(9, 3), u(10, 3), u(11, 3), u(12, 3), u(13, 3), u(1, 4), &
                u(2, 4), u(3, 4), u(4, 4), u(5, 4), u(6, 4), u(7, 4), u(8, 4), u(9, 4), &
                u(10, 4), u(11, 4), u(12, 4), u(13, 4))
            u(9:11, :) = u(9:11, :)*volt
            u(12:13, :) = u(12:13, :)*speed
            call between(id, 5, u(:, 1)*unit(5))
            ! On the way to the solution the inertia of the ions, n m/B^2 dE/dt, lets the potential
            ! change no faster than in a plasma. Nothing else ties its value on a closed surface to
            ! the one before, and a jump heats electrons on the way. Before the drifts set in the
            ! potential still has no value to keep.
            if (present(rate) .and. model%drift > 0) then
                inertia = (exp(yn(3, 1)) + exp(yn(3, 2)))/2*model%mass(2)/ &
                    sum(m%b(:, id(1))**2)*c(1)*rate*volt*unit(5)
                call put(5, id(1), 5, id(1), inertia); call put(5, id(1), 5, id(2), -inertia)
                call put(5, id(2), 5, id(2), inertia); call put(5, id(2), 5, id(1), -inertia)
            end if
            call between(id, 3, u(:, 1)*unit(3)/qe)
            call between(id, 4, u(:, 2)*unit(4))
            call between(id, 2, u(:, 3))
            ! The ions of both nodes share the heat.
            do i1 = 1, 2
                r(2, id(i1)) = r(2, id(i1)) - u(1, 4)/2
                do j1 = 1, 12
                    call put(2, id(i1), what(j1), id(who(j1)), -u(1 + j1, 4)/2)
                end do
            end do
        end subroutine current_to

        !> Flux f from node id(1) to id(2) in the balance eq, with the derivatives of current_to.
        subroutine between(id, eq, f)
            integer, intent(in) :: id(3), eq
            real(dp), intent(in) :: f(13)
            integer :: j1
            r(eq, id(1)) = r(eq, id(1)) + f(1)
            r(eq, id(2)) = r(eq, id(2)) - f(1)
            do j1 = 1, 12
                if (.not. abs(f(1 + j1)) > 0) cycle
                call put(eq, id(1), what(j1), id(who(j1)), f(1 + j1))
                call put(eq, id(2), what(j1), id(who(j1)), -f(1 + j1))
            end do
        end subroutine between

        !> E x B carries plasma through the faces and works against its pressure. The drifts of
        !> the gradient and the curvature of the field have the divergence of the flux
        !> b x grad(p)/(e B), which here is the adjoint of the work, so that the work of both
        !> species is the power that their current takes from the field.
        subroutine drifts()
            real(dp) :: p(5, n), dp1(5, 4, n), t1(5, 2), f1(5), work(2), content(4), z1(2), &
                flux, jump, weight, u1, bend, still(3), two(2), share1(2)
            real(dp) :: out1(nf, n)
            integer :: l1, k1, e1, s1, i1, id(size(m%face, 1)), from
            if (.not. model%drift > 0) return
            out1 = 0
            !> E x B carries enthalpy, particles and momentum. p is what the magnetic drifts
            !> exchange, for the ions the means of a moving Maxwellian: fast ions drift more, so
            !> that a slow flow takes twice the mean momentum with it.
            content = [2.5_dp*qe, 2.5_dp*qe, unit(3), model%mass(2)*speed*unit(4)]
            dp1 = 0
            do i1 = 1, n
                associate (te => exp(y(1, i1)), ti => exp(y(2, i1)), &
                        ne => exp(y(3, i1) + model%richer(1, i1)), &
                        ni => exp(y(3, i1) + model%richer(2, i1)))
                    p([1, 5], i1) = [-2.5_dp*qe*ne*te**2, qe*(ne*te + ni*ti)*unit(5)]
                    dp1(1, :3, i1) = [2*p(1, i1), 0.0_dp, p(1, i1)]
                    dp1(5, :3, i1) = [qe*ne*te*unit(5), qe*ni*ti*unit(5), p(5, i1)]
                end associate
                call drift_moments(y(3, i1), y(2, i1), y(4, i1), model%mass(2)*speed**2/(2*qe), &
                    merge(1.0_dp, 0.0_dp, model%centrifugal), p(3, i1), dp1(3, 3, i1), dp1(3, 2, i1), dp1(3, 4, i1), &
                    p(4, i1), dp1(4, 3, i1), dp1(4, 2, i1), dp1(4, 4, i1), &
                    p(2, i1), dp1(2, 3, i1), dp1(2, 2, i1), dp1(2, 4, i1))
            end do
            still = [qe, unit(3), content(4)]
            p(2:4, :) = p(2:4, :)*spread(still, 2, n)
            dp1(2:4, :, :) = dp1(2:4, :, :)*spread(spread(still, 2, 4), 3, n)
            do l1 = 1, size(m%face, 2)
                id = m%face(:, l1)
                share1 = [drift_share(id(1)), drift_share(id(2))]
                weight = sum(share1)/2
                if (.not. weight > 0) cycle
                flux = weight*volt*dot_product(m%turn(:, l1), y(5, id))
                do e1 = 1, 4
                    z1 = y(3, id(:2))
                    if (e1 < 3) z1 = z1 + y(e1, id(:2)) + [model%richer(e1, id(1)), &
                        model%richer(e1, id(2))]
                    if (e1 < 4) call carried_face(z1(1), z1(2), y(4, id(1)), y(4, id(2)), &
                        sign(1.0_dp, flux), t1(1, 1), t1(2, 1), t1(3, 1), t1(4, 1), t1(5, 1), &
                        t1(1, 2), t1(2, 2), t1(3, 2), t1(4, 2), t1(5, 2))
                    f1 = content(e1)*t1(:, merge(2, 1, e1 == 4))
                    ! The mean pressure on the face against that of the node is the work.
                    work = merge(qe/2*exp(z1)*share1/weight, 0.0_dp, e1 < 3)
                    jump = work(2) - work(1)
                    out1(e1, id(1)) = out1(e1, id(1)) + flux*(f1(1) - jump)
                    out1(e1, id(2)) = out1(e1, id(2)) - flux*(f1(1) + jump)
                    do k1 = 1, size(m%face, 1)
                        if (.not. abs(m%turn(k1, l1)) > 0) cycle
                        call place(e1, id(1), 5, id(k1), weight*volt*m%turn(k1, l1)* &
                            (f1(1) - jump))
                        call place(e1, id(2), 5, id(k1), -weight*volt*m%turn(k1, l1)* &
                            (f1(1) + jump))
                    end do
                    do i1 = 1, 2
                        jump = (2*i1 - 3)*work(i1)
                        do s1 = 1, 3
                            if (s1 < 3 .and. s1 /= e1) cycle
                            call place(e1, id(1), s1, id(i1), flux*(f1(1 + i1) - jump))
                            call place(e1, id(2), s1, id(i1), -flux*(f1(1 + i1) + jump))
                        end do
                        if (e1 < 4) cycle
                        call place(4, id(1), 4, id(i1), flux*f1(3 + i1))
                        call place(4, id(2), 4, id(i1), -flux*f1(3 + i1))
                    end do
                end do
                if (behind(id(1)) .neqv. behind(id(2))) call enter(id, l1, flux, weight)
                ! Energy of the flow through the face. The upstream cell gets no heat, the other
                ! one that of the difference of the velocities, never a loss.
                two = y(4, id(:2))
                u1 = model%mass(2)*speed**2
                from = merge(1, 2, flux > 0)
                f1 = u1*two(from)*(t1(:, 2) - two(from)/2*t1(:, 1))
                f1(3 + from) = f1(3 + from) + u1*(t1(1, 2) - two(from)*t1(1, 1))
                do i1 = 1, 2
                    jump = 3 - 2*i1
                    out1(2, id(i1)) = out1(2, id(i1)) + jump*flux*f1(1)
                    do k1 = 1, size(m%face, 1)
                        if (.not. abs(m%turn(k1, l1)) > 0) cycle
                        call put(2, id(i1), 5, id(k1), jump*weight*volt*m%turn(k1, l1)*f1(1))
                    end do
                    do s1 = 1, 2
                        call put(2, id(i1), 3, id(s1), jump*flux*f1(1 + s1))
                        call put(2, id(i1), 4, id(s1), jump*flux*f1(3 + s1))
                    end do
                end do
                ! v_E moves the ions along the curvature k = grad(ln B) of the field, which changes
                ! the velocity by u v_E.k and keeps the angular momentum about the axis. The current
                ! m n u^2 k x b/B takes the energy from the field.
                bend = content(4)*log(norm2(m%b(:, id(2)))/norm2(m%b(:, id(1))))/2
                do i1 = 1, 2
                    u1 = bend*exp(y(3, id(i1)))
                    out1(4, id(i1)) = out1(4, id(i1)) - flux*u1*two(i1)
                    out1(2, id(i1)) = out1(2, id(i1)) - flux*u1*two(i1)**2
                    call place(4, id(i1), 3, id(i1), -flux*u1*two(i1))
                    call place(4, id(i1), 4, id(i1), -flux*u1)
                    call put(2, id(i1), 3, id(i1), -flux*u1*two(i1)**2)
                    call put(2, id(i1), 4, id(i1), -2*flux*u1*two(i1))
                    do k1 = 1, size(m%face, 1)
                        if (.not. abs(m%turn(k1, l1)) > 0) cycle
                        jump = weight*volt*m%turn(k1, l1)*u1*two(i1)
                        call place(4, id(i1), 5, id(k1), -jump)
                        call put(2, id(i1), 5, id(k1), -jump*two(i1))
                        out1(5, id(k1)) = out1(5, id(k1)) + jump*two(i1)
                        call put(5, id(k1), 3, id(i1), jump*two(i1))
                        call put(5, id(k1), 4, id(i1), 2*jump)
                    end do
                end do
                do e1 = 1, 5
                    jump = share1(2)*p(e1, id(2)) - share1(1)*p(e1, id(1))
                    do k1 = 1, size(m%face, 1)
                        if (.not. abs(m%turn(k1, l1)) > 0) cycle
                        out1(e1, id(k1)) = out1(e1, id(k1)) + m%turn(k1, l1)*jump
                        do s1 = 1, 4
                            call place(e1, id(k1), s1, id(2), share1(2)*m%turn(k1, l1)* &
                                dp1(e1, s1, id(2)))
                            call place(e1, id(k1), s1, id(1), -share1(1)*m%turn(k1, l1)* &
                                dp1(e1, s1, id(1)))
                        end do
                    end do
                end do
            end do
            ! The wall takes what arrives through the sheath and not through the face of the cell.
            ! Without these faces the pressure along the wall would count as a drift into it, larger
            ! than that of the gradient of the field by the radius over the length of the pressure.
            do l1 = 1, size(m%rim, 2)
                id = m%rim(:, l1)
                if (core(id(1))) cycle
                weight = drift_share(id(1))
                flux = weight*volt*dot_product(m%turn_rim(:, l1), y(5, id))
                do e1 = 1, 2
                    jump = qe*exp(y(3, id(1)) + y(e1, id(1)) + model%richer(e1, id(1)))
                    out1(e1, id(1)) = out1(e1, id(1)) + flux*jump
                    call place(e1, id(1), 3, id(1), flux*jump)
                    call place(e1, id(1), e1, id(1), flux*jump)
                    do k1 = 1, size(m%face, 1)
                        if (abs(m%turn_rim(k1, l1)) > 0) call place(e1, id(1), 5, id(k1), &
                            weight*volt*m%turn_rim(k1, l1)*jump)
                    end do
                end do
                do e1 = 1, 5
                    do k1 = 1, size(m%face, 1)
                        if (.not. abs(m%turn_rim(k1, l1)) > 0) cycle
                        out1(e1, id(k1)) = out1(e1, id(k1)) - weight*m%turn_rim(k1, l1)*p(e1, id(1))
                        do s1 = 1, 4
                            call place(e1, id(k1), s1, id(1), -weight*m%turn_rim(k1, l1)* &
                                dp1(e1, s1, id(1)))
                        end do
                    end do
                end do
            end do
            if (allocated(model%passing)) call pass(p, dp1, content, out1)
            call upwind(p, dp1, out1)
            call damp(p, dp1, content, out1)
            ! The drifts change the kinetic energy of the ions as well. What the flow gains or
            ! loses there is heat of the ions.
            do i1 = 1, n
                u1 = speed*y(4, i1)
                out1(2, i1) = out1(2, i1) - u1*out1(4, i1)/unit(4) + &
                    model%mass(2)*u1**2/2*out1(3, i1)/unit(3)
                call put(2, i1, 4, i1, speed*(model%mass(2)*u1*out1(3, i1)/unit(3) - &
                    out1(4, i1)/unit(4)))
            end do
            r(:nf, :) = r(:nf, :) + out1
        end subroutine drifts

        !> What the drifts carry through the surfaces in the vacuum. The faces of the cells there
        !> have given the work of the pressure against E x B, T per particle, above.
        subroutine pass(p, dp1, content, out1)
            real(dp), intent(in) :: p(:, :), dp1(:, :, :), content(4)
            real(dp), intent(inout) :: out1(:, :)
            real(dp) :: q1(4), dq(4, 4), v1(2), w1, rich1(2), y1(4), part(9)
            integer :: l1, a1, e1, s1, k1, id1(9)
            do l1 = 1, size(m%rim, 2)
                if (model%passing(l1) == 0) cycle
                a1 = m%rim(1, l1)
                w1 = drift_share(a1)
                rich1 = [model%richer(1, a1), model%richer(2, a1)]
                v1 = w1*drift_through(m, l1, volt*y(5, :))
                call surface_stencil(m, l1, model%beside, model%share, id1, part)
                y1 = matmul(y(:4, id1), part)
                dq = 0
                q1(:2) = 1.5_dp*qe*exp(y1(3) + y1(:2) + rich1)
                dq(1, 1) = q1(1); dq(2, 2) = q1(2)
                q1(3:) = content(3:)*exp(y1(3))*[1.0_dp, y1(4)]
                dq(4, 4) = content(4)*exp(y1(3))
                dq(2, 4) = model%mass(2)*speed**2*y1(4)*exp(y1(3))
                q1(2) = q1(2) + dq(2, 4)*y1(4)/2
                dq(:, 3) = q1
                carried(:2) = carried(:2) + v1(1)*q1(:2) + v1(2)*(p(:2, a1) + volt*y(5, a1)* &
                    qe*exp(y(3, a1) + y(:2, a1) + rich1))
                carried(3) = carried(3) + (v1(1)*q1(3) + v1(2)*p(3, a1))/unit(3)
                do e1 = 1, 5
                    if (e1 < 5) out1(e1, a1) = out1(e1, a1) + v1(1)*q1(e1)
                    out1(e1, a1) = out1(e1, a1) + v1(2)*p(e1, a1)
                    do s1 = 1, 4
                        call place(e1, a1, s1, a1, v1(2)*dp1(e1, s1, a1))
                    end do
                    if (e1 == 5) cycle
                    do k1 = 1, 9
                        if (.not. abs(part(k1)) > 0) cycle
                        do s1 = 1, 4
                            call place(e1, a1, s1, id1(k1), part(k1)*v1(1)*dq(e1, s1))
                        end do
                    end do
                    do k1 = 1, size(m%face, 1)
                        if (abs(m%turn_rim(k1, l1)) > 0) call place(e1, a1, 5, m%rim(k1, l1), &
                            w1*volt*m%turn_rim(k1, l1)*q1(e1))
                    end do
                end do
            end do
        end subroutine pass

        !> E x B enters with 3/2 T per particle and the work of the pressure is not in the heat.
        !> The core gives it, so that this holds at the surface where the plasma begins.
        subroutine enter(id, l1, flux, weight)
            integer, intent(in) :: id(size(m%face, 1)), l1
            real(dp), intent(in) :: flux, weight
            real(dp) :: p1
            integer :: h, s1, k1, to, a1
            h = merge(1, 2, behind(id(1))); to = 3 - 2*h
            a1 = findloc(core, .true., 1)
            do s1 = 1, 2
                p1 = qe*exp(y(3, id(h)) + y(s1, id(h)))
                pushed(s1) = pushed(s1) + to*flux*p1
                r(s1, a1) = r(s1, a1) - to*flux*p1
                call put(s1, a1, 3, id(h), -to*flux*p1)
                call put(s1, a1, s1, id(h), -to*flux*p1)
                do k1 = 1, size(m%face, 1)
                    if (abs(m%turn(k1, l1)) > 0) call put(s1, a1, 5, id(k1), &
                        -to*weight*volt*m%turn(k1, l1)*p1)
                end do
            end do
        end subroutine enter

        !> Strength of the drifts at a node. Where they set in, it belongs under the gradient,
        !> b x grad(share p)/(e B), whose divergence is that of the drifts in the field and stays
        !> small. A factor in front of the gradient would add a large one with the slope of share.
        real(dp) function drift_share(node)
            integer, intent(in) :: node
            drift_share = model%drift
            if (allocated(model%drifting)) drift_share = drift_share*model%drifting(node)
        end function drift_share

        !> Slope that the flow across the field adds to that of B^(1/2) u in the stress of the
        !> ions, curl(b/B) . (grad phi + grad p/(e n) + c grad T/e)/4 [Braginskii; Rozhansky 2009,
        !> Eq. (11)]. A plasma that rotates as a rigid body has no stress. The heat flux adds
        !> c = 1.61, and -k where the poloidal flow is k dT/dr/(e B). The Jacobian leaves it out.
        function across() result(slope)
            real(dp) :: slope(n), sums(3, n), rest(n), all1(n), part1(3), k1
            integer :: l1, i1, id(size(m%face, 1))
            sums = 0; rest = 0; all1 = 0
            do l1 = 1, size(m%face, 2)
                id = m%face(:, l1)
                part1 = [volt*dot_product(m%turn(:, l1), y(5, id)), &
                    dot_product(m%turn(:, l1), exp(y(2, id) + y(3, id))), &
                    dot_product(m%turn(:, l1), exp(y(2, id)))]
                sums(:, id(1)) = sums(:, id(1)) + part1
                sums(:, id(2)) = sums(:, id(2)) - part1
                ! A cell at the wall misses faces, and a flow without divergence leaves it.
                k1 = dot_product(m%turn(:, l1), sin(real(id, dp)))/ &
                    sum(m%span(id(:2)))
                rest(id(1)) = rest(id(1)) + k1; rest(id(2)) = rest(id(2)) - k1
                all1(id(:2)) = all1(id(:2)) + abs(k1)
            end do
            do i1 = 1, n
                k1 = 1.61_dp*model%weaker(3, i1)
                if (allocated(model%ambipolar) .and. allocated(model%poloidal)) then
                    if (model%ambipolar(i1) > 0) k1 = -model%poloidal(i1)
                end if
                slope(i1) = 0
                if (abs(rest(i1)) < 1e-9_dp*all1(i1)) slope(i1) = drift_share(i1)/(4*m%vol(i1))* &
                    (sums(1, i1) + sums(2, i1)*exp(-y(3, i1)) + k1*sums(3, i1))
            end do
        end function across

        !> The magnetic drifts take from node a what the pressures around it say, C(a, j) p_j,
        !> also when a is empty. Exchange with max(C(a, j), C(j, a), 0) (p_a - p_j) makes the
        !> outflow scale with p_a. It fades out where neighbours differ little, for all means of
        !> the ions together.
        !> With fa_span the same on all faces around a node the sum is zero for any p. What the
        !> value at a contributes is therefore left out of C(a, j), or its large terms, which
        !> cancel, would set the exchange [Rozhansky 2009, Eq. (9)].
        subroutine upwind(p, dp1, out1)
            real(dp), intent(in) :: p(:, :), dp1(:, :, :)
            real(dp), intent(inout) :: out1(:, :)
            type(csc_t) :: from, onto
            type(fortsparse_status_t) :: st1
            integer, allocatable :: row1(:), col1(:)
            real(dp), allocatable :: v1(:)
            real(dp) :: span, own1, fade, dfade(4, 2), rate2, sign2, gap, change
            integer :: l2, k2, a2, b2, e2, s2, i2, top2, ends(2)
            top2 = 2*size(m%face, 1)*(2*size(m%face, 2) + size(m%rim, 2))
            allocate (row1(top2), col1(top2))
            allocate (v1(top2), source=0.0_dp)
            top2 = 0
            do l2 = 1, size(m%face, 2)
                span = sum(m%span(m%face(:2, l2)))/2
                do k2 = 1, size(m%face, 1)
                    if (.not. abs(m%turn(k2, l2)) > 0) cycle
                    a2 = m%face(k2, l2)
                    own1 = 1 - m%span(a2)/span
                    do i2 = 1, 2
                        ! Both orders, so that the matrix and its transpose share the pattern.
                        row1(top2 + 1:top2 + 2) = [m%face(k2, l2), m%face(i2, l2)]
                        col1(top2 + 1:top2 + 2) = [m%face(i2, l2), m%face(k2, l2)]
                        v1(top2 + 1) = (2*i2 - 3)*drift_share(m%face(i2, l2))* &
                            own1*m%turn(k2, l2)
                        top2 = top2 + 2
                    end do
                end do
            end do
            do l2 = 1, size(m%rim, 2)
                b2 = m%rim(1, l2)
                if (core(b2)) cycle
                do k2 = 2, size(m%rim, 1)
                    a2 = m%rim(k2, l2)
                    if (.not. abs(m%turn_rim(k2, l2)) > 0) cycle
                    row1(top2 + 1:top2 + 2) = [a2, b2]
                    col1(top2 + 1:top2 + 2) = [b2, a2]
                    v1(top2 + 1) = -drift_share(b2)*m%turn_rim(k2, l2)* &
                        (1 - m%span(a2)/m%span_rim(l2))
                    top2 = top2 + 2
                end do
            end do
            call csc_from_triplet(n, n, row1(:top2), col1(:top2), v1(:top2), from, st1)
            call csc_transpose(from, onto, st1)
            do b2 = 1, n
                do l2 = from%col_ptr(b2), from%col_ptr(b2 + 1) - 1
                    a2 = from%row_idx(l2)
                    if (a2 >= b2) cycle
                    ends = [a2, b2]
                    do e2 = 1, 4
                        sign2 = merge(-1.0_dp, 1.0_dp, e2 == 1)
                        rate2 = sign2*max(sign2*from%val(l2), sign2*onto%val(l2), 0.0_dp)
                        if (.not. abs(rate2) > 0) cycle
                        if (e2 == 1) then
                            call drift_fade(p(1, a2), p(1, b2), fade, change, gap)
                            dfade(:, 1) = change*dp1(1, :, a2)
                            dfade(:, 2) = gap*dp1(1, :, b2)
                        else if (e2 == 2) then
                            dfade = 0
                            call ion_drift_fade(y(3, a2), y(2, a2), y(4, a2), y(3, b2), y(2, b2), &
                                y(4, b2), model%mass(2)*speed**2/(2*qe), fade, dfade(3, 1), &
                                dfade(2, 1), dfade(4, 1), dfade(3, 2), dfade(2, 2), dfade(4, 2))
                        end if
                        gap = p(e2, a2) - p(e2, b2)
                        out1(e2, a2) = out1(e2, a2) + rate2*fade*gap
                        out1(e2, b2) = out1(e2, b2) - rate2*fade*gap
                        do i2 = 1, 2
                            do s2 = 1, 4
                                change = rate2*(gap*dfade(s2, i2) + &
                                    (3 - 2*i2)*fade*dp1(e2, s2, ends(i2)))
                                if (.not. abs(change) > 0) cycle
                                call place(e2, a2, s2, ends(i2), change)
                                call place(e2, b2, s2, ends(i2), -change)
                            end do
                        end do
                    end do
                end do
            end do
        end subroutine upwind

        !> E x B carries far more than diffusion from cell to cell, and the mean of two cells lets
        !> values alternate between neighbours. A small part of the third difference of what it
        !> carries flows down these jumps. More of it lets a turning plasma out of closed surfaces,
        !> at the full speed of an upstream scheme faster than turbulence does. It fades out where
        !> cells differ by a large factor, so that none gives more than it holds.
        subroutine damp(p, dp1, content, out1)
            real(dp), intent(in) :: p(:, :), dp1(:, :, :), content(4)
            real(dp), intent(inout) :: out1(:, :)
            real(dp) :: q1(4, n), dq(4, 4, n), c1(4), left(3, 2), dleft(4, 2, 0:4, 2), rate1, &
                weight, flux, gap, all_left, kin1, &
                others(0:4), change
            integer :: who(4), l1, i1, k1, s1, e1, sp
            dq = 0
            do i1 = 1, n
                kin1 = model%mass(2)*speed**2*y(4, i1)*exp(y(3, i1))
                q1(1:2, i1) = content(1:2)*exp(y(3, i1) + y(1:2, i1) + [model%richer(1, i1), &
                    model%richer(2, i1)])
                q1(3, i1) = content(3)*exp(y(3, i1))
                q1(4, i1) = content(4)*exp(y(3, i1))*y(4, i1)
                dq(1, 1, i1) = q1(1, i1); dq(2, 2, i1) = q1(2, i1)
                q1(2, i1) = q1(2, i1) + kin1*y(4, i1)/2
                dq(:, 3, i1) = q1(:, i1)
                dq(2, 4, i1) = kin1; dq(4, 4, i1) = content(4)*exp(y(3, i1))
            end do
            do l1 = 1, size(m%face, 2)
                weight = (drift_share(m%face(1, l1)) + drift_share(m%face(2, l1)))/2
                if (.not. weight > 0) cycle
                weight = weight*volt/128
                flux = dot_product(m%turn(:, l1), y(5, m%face(:, l1)))
                who = [m%beyond(1, l1), m%face(:2, l1), m%beyond(2, l1)]
                ! Where the next node is missing the values go on in a straight line.
                c1 = [-0.5_dp, 1.5_dp, -1.5_dp, 0.5_dp]
                if (who(1) == 0) c1(1:3) = c1(1:3) - 0.5_dp*[-1, 2, -1]
                if (who(4) == 0) c1(2:4) = c1(2:4) + 0.5_dp*[-1, 2, -1]
                left = 1; dleft = 0
                do k1 = 1, 3
                    if (any(who(k1:k1 + 1) == 0)) cycle
                    associate (a2 => who(k1), b2 => who(k1 + 1))
                        call drift_fade(p(1, a2), p(1, b2), left(k1, 1), rate1, gap)
                        dleft(:, 1, k1, 1) = -rate1*dp1(1, :, a2)
                        dleft(:, 2, k1, 1) = -gap*dp1(1, :, b2)
                        call ion_drift_fade(y(3, a2), y(2, a2), y(4, a2), y(3, b2), y(2, b2), &
                            y(4, b2), model%mass(2)*speed**2/(2*qe), left(k1, 2), &
                            dleft(3, 1, k1, 2), dleft(2, 1, k1, 2), dleft(4, 1, k1, 2), &
                            dleft(3, 2, k1, 2), dleft(2, 2, k1, 2), dleft(4, 2, k1, 2))
                        dleft(:, :, k1, 2) = -dleft(:, :, k1, 2)
                        left(k1, :) = 1 - left(k1, :)
                    end associate
                end do
                do e1 = 1, 4
                    sp = merge(1, 2, e1 == 1)
                    all_left = product(left(:, sp))
                    others = 0
                    others(1:3) = [left(2, sp)*left(3, sp), left(1, sp)*left(3, sp), &
                        left(1, sp)*left(2, sp)]
                    gap = 0
                    do k1 = 1, 4
                        if (who(k1) > 0) gap = gap + c1(k1)*q1(e1, who(k1))
                    end do
                    change = weight*abs(flux)*all_left*gap
                    out1(e1, who(2)) = out1(e1, who(2)) + change
                    out1(e1, who(3)) = out1(e1, who(3)) - change
                    do k1 = 1, size(m%face, 1)
                        if (.not. abs(m%turn(k1, l1)) > 0) cycle
                        change = weight*sign(1.0_dp, flux)*m%turn(k1, l1)*all_left*gap
                        call place(e1, who(2), 5, m%face(k1, l1), change)
                        call place(e1, who(3), 5, m%face(k1, l1), -change)
                    end do
                    do s1 = 1, 4
                        do k1 = 1, 4
                            if (who(k1) == 0) cycle
                            change = all_left*c1(k1)*dq(e1, s1, who(k1)) + gap*( &
                                dleft(s1, 1, k1, sp)*others(k1) + &
                                dleft(s1, 2, k1 - 1, sp)*others(k1 - 1))
                            if (.not. abs(change) > 0) cycle
                            change = weight*abs(flux)*change
                            call place(e1, who(2), s1, who(k1), change)
                            call place(e1, who(3), s1, who(k1), -change)
                        end do
                    end do
                end do
            end do
        end subroutine damp

        !> Entry of an equation of the drifts and its part in the heat of the ions.
        subroutine place(e1, a1, e2, a2, value)
            integer, intent(in) :: e1, a1, e2, a2
            real(dp), intent(in) :: value
            call put(e1, a1, e2, a2, value)
            if (e1 == 3) call put(2, a1, e2, a2, model%mass(2)*(speed*y(4, a1))**2/2*value/unit(3))
            if (e1 == 4) call put(2, a1, e2, a2, -speed*y(4, a1)*value/unit(4))
        end subroutine place
    end subroutine flow_residual

    !> Steady state from the first guess state. A guess that is already a plasma with currents
    !> and drifts, such as the one before the atoms were added, is given with begun = .true. The
    !> path then starts at its goal with a short step instead of without conductivity and drifts,
    !> which such a plasma leaves far behind.
    subroutine flow_solve(m, model, state, status, tolerance, max_iterations, verbose, begun, &
            first_step, kept)
        type(fa_mesh_t), intent(in) :: m
        type(flow_model_t), intent(in) :: model
        type(flow_state_t), intent(inout) :: state
        integer, intent(out) :: status
        real(dp), intent(in), optional :: tolerance
        integer, intent(in), optional :: max_iterations
        logical, intent(in), optional :: verbose, begun
        !> Time [s] of the first step, longer for a guess close to the solution.
        real(dp), intent(in), optional :: first_step
        !> Matrix and factors of the last call with this mesh and these equations, which serve
        !> again.
        type(flow_work_t), intent(inout), optional, target :: kept
        type(flow_model_t) :: now
        type(flow_work_t), target :: own
        type(flow_work_t), pointer :: work
        real(dp) :: r(size(state%y, 1), m%n), d(size(state%y, 1), m%n), tol, step
        real(dp) :: largest, path, goal, rise, last, losses(5), more, least, top, part
        real(dp), allocatable :: settled(:, :)
        !> The plasma before the last step, its source or core, and the size of its residual and step.
        real(dp) :: before(size(state%y, 1), m%n), part_before, size_before, step_size
        !> The last steps without inertia, and the unknowns of the next.
        real(dp), allocatable :: history(:, :, :), x(:, :), fx(:, :)
        integer :: it, limit, halving, stuck, na, cycling, i, steady
        logical :: ok, electric
        status = HEAT_BAD_INPUT
        tol = 1e-8_dp; limit = 200
        if (present(tolerance)) tol = tolerance
        if (present(max_iterations)) limit = max_iterations
        if (.not. (allocated(state%y) .and. allocated(model%d) .and. allocated(model%source))) &
            return
        electric = allocated(model%ds)
        na = merge(6, 5, electric)
        if (size(state%y, 1) /= merge(na, na - 1, allocated(model%atoms))) return
        if (allocated(state%wall)) deallocate (state%wall)
        allocate (state%wall(3, m%nlegs))
        if (allocated(state%plate)) deallocate (state%plate)
        allocate (state%plate(4, m%nlegs))
        work => own
        if (present(kept)) work => kept
        ! Sound couples density and flow along the lines.
        work%solver%group = fields_together(m, model)
        ! The potential has no inertia and settles before the plasma moves.
        step = merge(1e-14_dp, 1e-5_dp, electric)
        cycling = 0; steady = 0; size_before = huge(1.0_dp); step_size = 0
        if (present(first_step)) step = first_step
        ! The full conductivity drives large currents between plates of the first guess, whose
        ! heat runs away. It is raised once the plasma has settled, and the drifts after it.
        now = model
        now%tangent = 0
        now%source = state%fuel*model%source
        now%ln_core = core_density(model, state%y)
        if (allocated(now%atoms)) now%atoms%tangent = 0
        goal = 1; rise = 0.1_dp; last = 0
        if (model%drift > 0) goal = 2
        path = merge(0.0_dp, goal, electric)
        if (present(begun)) then
            if (begun) path = goal
        end if
        call follow(path)
        do it = 1, limit
            call now%renew_log(state%y(1, :), state%y(3, :))
            call now%renew_weak(state%y(2, :), state%y(3, :))
            call flow_residual(m, now, state%y, r, ok, jac=work%jac, rate=1/step)
            ! A potential below that of the sheath draws electrons without bound.
            do halving = 1, 20
                if (ok .or. it == 1) exit
                d = d/2
                state%y = state%y - d
                call flow_residual(m, now, state%y, r, ok, jac=work%jac, rate=1/step)
            end do
            if (.not. ok) then
                ! No valid plasma near this one. A smaller part of the path from the last
                ! settled one may avoid it.
                if (.not. allocated(settled) .or. path - last < 1e-3_dp) exit
                rise = (path - last)/2
                state%y = settled; d = 0
                step = 1e-4_dp
                call follow(last + rise)
                cycle
            end if
            ! Nothing but Newton brings the current into balance, and its surplus heats the plasma
            ! however short the step is.
            if (electric .and. step <= 1e-2_dp) call settle_potential(m, now, work, state%y, r, 1/step)
            if (step > 1e-2_dp .and. step_size > 0.3_dp .and. norm2(r) > 30*size_before) then
                ! The step was too long. From where it led only very short ones would go on.
                state%y = before
                if (allocated(model%core)) then
                    now%ln_core = part_before
                else
                    state%fuel = part_before
                    now%source = state%fuel*model%source
                end if
                step = min(step, 1.0_dp)/100
                steady = 0; size_before = huge(1.0_dp); d = 0
                cycle
            end if
            size_before = norm2(r); before = state%y
            part_before = merge(now%ln_core, state%fuel, allocated(model%core))
            status = HEAT_FACTOR
            ! On the way the density approaches its aim within the time of the particles.
            call solve_linear(m, now, model%source, work%solver, work%jac%a, state%y, -r, &
                step/(step + 1e-3_dp), d, more, ok)
            if (.not. ok) return
            state%krylov = work%solver%steps; state%factors = work%solver%factors
            state%change = maxval(abs(d(:4, :)))
            ! The potential changes against the temperature.
            if (electric) state%change = max(state%change, volt*maxval(abs(d(5, :))* &
                exp(-state%y(1, :))))
            if (allocated(model%atoms)) then
                state%change = max(state%change, maxval(abs(d(na, :))))
                call approach(now%atoms%tangent, now%atoms%change, maxval(abs(d(na, :))), 2.5_dp)
            end if
            if (allocated(model%gauge)) state%change = max(state%change, abs(more))
            state%iterations = it
            call approach(now%tangent, now%change, maxval(abs(d(:4, :))), 2.5_dp)
            if (.not. ieee_is_finite(state%change)) exit
            if (present(verbose)) then
                if (verbose) print '(a, i4, 8es11.3, i5)', ' newton', it, &
                    maxval(abs(d(:4, :)), 2), state%change, norm2(r), step, path, state%krylov
            end if
            largest = maxval(abs(d(:4, :)))
            if (largest > 1 .and. step > 1e-9_dp .and. (step < 1e-2_dp .or. path > 1)) then
                ! The linear equation holds for small changes only. With drifts Newton may cycle
                ! between states, which the time of the plasma, about 0.1 s, ends.
                step = min(step, 1e-2_dp)*max(0.1_dp, 0.5_dp/largest)
                d = 0
                cycle
            end if
            d(:4, :) = d(:4, :)*min(1.0_dp, 1/largest)
            if (electric) then
                ! The current through a sheath saturates on both sides of its potential. Newton may
                ! jump from one to the other while the plasma stands still.
                cycling = merge(cycling + 1, 0, largest < 1e-3_dp .and. state%change > 1)
                if (cycling > 5) then
                    do i = 1, m%n
                        top = 2*exp(state%y(1, i))/volt
                        d(5, i) = max(-top, min(top, d(5, i)))
                    end do
                end if
            end if
            if (allocated(model%atoms)) d(na, :) = d(na, :)*min(1.0_dp, 1/largest)
            more = more*min(1.0_dp, 1/largest)
            ! The upstream end of a leg or face changes from step to step. The mean of two
            ! states ends such a cycle, and full steps would start it again.
            if (stuck > 3 .and. part > 0.25_dp) then
                part = part/2
                stuck = 0; least = largest
            end if
            d = part*d; more = part*more
            ! The balance of the atoms is linear in their density.
            if (allocated(model%atoms)) d(na, :) = log(max(1 + d(na, :), 0.1_dp))
            ! The matrix lacks how the plasma changes the Coulomb logarithm, the factors of few
            ! collisions and the upstream ends. Near the steady state the last steps supply it.
            steady = merge(steady + 1, 0, step > 1 .and. path >= goal .and. state%change < 0.3_dp)
            if (steady > 0) then
                if (.not. allocated(history)) allocate (history(size(d) + 1, 2, 0:5))
                x = reshape([state%y, part_before], [size(d) + 1, 1])
                fx = x + reshape([d, more], shape(x))
                call anderson(steady, history, x, fx, 1.0_dp)
                if (maxval(abs(x(:size(d), 1) - reshape(state%y, [size(d)]))) < 1) then
                    d = reshape(x(:size(d), 1), shape(d)) - state%y
                    more = x(size(x), 1) - part_before
                else
                    steady = 0
                end if
            end if
            step_size = maxval(abs(d(:4, :)))
            if (allocated(model%core)) then
                now%ln_core = now%ln_core + more
            else
                state%fuel = state%fuel + more
                now%source = state%fuel*model%source
            end if
            state%y = state%y + d
            if (step > 1e-2_dp .and. path < goal .and. state%change < 0.1_dp) then
                settled = state%y; last = path
                rise = min(1.5_dp*rise, 0.2_dp)
                call follow(min(goal, last + rise))
                if (path > 1) step = min(step, 1e-3_dp)
                cycle
            end if
            if (allocated(settled) .and. path > last .and. largest > 1) then
                ! Back to the last settled plasma and a smaller step from there.
                rise = (path - last)/2
                state%y = settled
                call follow(last + rise)
                cycle
            end if
            if (state%change < tol .and. step > 1e3_dp) exit
            ! The potential follows the plasma at once, so its change bounds the step less and
            ! lets it double at least.
            if (electric) largest = max(largest, min(state%change/10, 0.25_dp))
            if (step <= 1e-2_dp .or. largest < 0.8_dp*least) then
                stuck = 0
                least = merge(huge(1.0_dp), largest, step <= 1e-2_dp)
            else
                stuck = stuck + 1
            end if
            if (stuck > 8) then
                ! Newton without the time derivative cycles between states. The plasma takes
                ! up its own time again.
                step = 1e-4_dp
                stuck = 0
                cycle
            end if
            top = merge(1e3_dp, 20.0_dp, step > 1e-2_dp .and. largest < 1e-2_dp)
            step = min(max(step*min(max(0.5_dp/largest, 0.2_dp), top), 1e-14_dp), 1e30_dp)
        end do
        status = HEAT_NO_CONVERGENCE
        now%link = 1; now%drift = model%drift
        call flow_residual(m, now, state%y, r, ok, wall=state%wall, side=state%side, losses=losses, &
            plate=state%plate, inner=state%inner)
        if (.not. ok .or. state%change >= tol) return
        state%atoms = losses(:4); state%dirt = losses(5)
        top = sum(model%heat)
        if (allocated(model%core)) top = sum(model%heat, mask=.not. spread(model%core, 1, 2)) + &
            sum(state%inner(:2))
        state%defect = [top - sum(state%wall(:2, :)) - sum(state%side(:2)) - &
            losses(1) - qe*ionisation_ev*losses(2) - sum(losses(4:5)), &
            sum(now%source) + state%inner(3) - sum(state%wall(3, :)) - state%side(3)]
        if (allocated(model%extra)) then
            ! The atoms are particles, and the fluid does not know what the wall keeps of them.
            state%defect(2) = state%defect(2) + losses(2)
        else if (allocated(model%atoms)) then
            state%defect(2) = state%defect(2) - losses(3) + &
                model%atoms%recycling*sum(state%wall(3, :))
            state%defect(2) = state%defect(2) + model%atoms%recycling*sum(side_ions(m, model, &
                state%y))
        end if
        status = HEAT_OK
    contains
        !> Conductivity up to its value on the first part of the path, drifts on the second.
        subroutine follow(to)
            real(dp), intent(in) :: to
            path = to
            stuck = 0; least = huge(1.0_dp); part = 1
            now%link = 1e-3_dp**(1 - min(path, 1.0_dp))
            now%drift = model%drift*max(path - 1, 0.0_dp)
        end subroutine follow
    end subroutine flow_solve

    !> The potential that balances the current (5) in the plasma of y, with drifts that at the end
    !> of the time 1/rate, in which the inertia of the ions holds it. r and work%jac are those of
    !> y before and after. Newton goes back where the balance gets worse, because the current of the
    !> electrons grows with the exponential of the potential on one side of it and is constant on
    !> the other.
    subroutine settle_potential(m, model, work, y, r, rate)
        type(fa_mesh_t), intent(in) :: m
        type(flow_model_t), intent(in) :: model
        type(flow_work_t), intent(inout) :: work
        real(dp), intent(inout) :: y(:, :), r(:, :)
        real(dp), intent(in) :: rate
        real(dp), parameter :: settled = 1e-2_dp    ! of Te
        type(csc_t) :: a, first, still
        type(fortsparse_status_t) :: st
        real(dp) :: d(m%n), trial(size(y, 1), m%n), now(size(y, 1), m%n), start(m%n), left(m%n), &
            new(m%n), share
        integer :: it
        logical :: ok, good
        work%current%group = [1]
        start = y(5, :); left = r(5, :)
        do it = 1, 30
            call block_of(work%jac%a, 4*m%n, m%n, a, st)
            call solver_solve(work%current, m, a, -left, d, ok, 1e-4_dp)
            if (.not. ok) return
            if (.not. volt*maxval(abs(d)*exp(-y(1, :))) > settled) return
            if (it == 1 .and. model%drift > 0) then
                first = a
                call flow_residual(m, model, y, now, ok, jac=work%jac, rate=0.0_dp)
                call block_of(work%jac%a, 4*m%n, m%n, still, st)
            end if
            share = 1; trial = y
            do
                trial(5, :) = y(5, :) + share*d
                call flow_residual(m, model, trial, now, ok)
                new = now(5, :)
                if (allocated(first%val)) new = new + csc_matvec(first, trial(5, :) - start) - &
                    csc_matvec(still, trial(5, :) - start)
                if (ok) ok = norm2(new) < (1 - 1e-4_dp*share)*norm2(left)
                if (ok .or. share < 1e-6_dp) exit
                share = share/2
            end do
            if (ok) then
                y = trial; left = new
            end if
            call flow_residual(m, model, y, r, good, jac=work%jac, rate=rate)
            if (.not. ok) return
        end do
    end subroutine settle_potential

    !> The rows and columns first + 1 to first + n of a.
    subroutine block_of(a, first, n, part, st)
        type(csc_t), intent(in) :: a
        integer, intent(in) :: first, n
        type(csc_t), intent(out) :: part
        type(fortsparse_status_t), intent(out) :: st
        integer, allocatable :: row(:), col(:)
        real(dp), allocatable :: val(:)
        integer :: j, k, top
        associate (from => a%col_ptr(first + 1), to => a%col_ptr(first + n + 1) - 1)
            allocate (row(to - from + 1), col(to - from + 1), val(to - from + 1))
        end associate
        top = 0
        do j = 1, n
            do k = a%col_ptr(first + j), a%col_ptr(first + j + 1) - 1
                if (a%row_idx(k) <= first .or. a%row_idx(k) > first + n) cycle
                top = top + 1
                row(top) = a%row_idx(k) - first; col(top) = j; val(top) = a%val(k)
            end do
        end do
        call csc_from_triplet(n, n, row(:top), col(:top), val(:top), part, st)
    end subroutine block_of

    !> Ionisation couples all fields of a node, so they stay together while the blocks are small.
    pure function fields_together(m, model) result(group)
        type(fa_mesh_t), intent(in) :: m
        type(flow_model_t), intent(in) :: model
        integer, allocatable :: group(:)
        integer, parameter :: largest_block = 4000
        group = groups(:merge(5, 4, allocated(model%ds)))
        if (.not. allocated(model%atoms)) return
        group = [group, group_atoms]
        if (size(group)*(m%n/m%stored) < largest_block) group = 1
    end function fields_together

    !> ln n of flow_model_t%core, which a gauge leaves to the solution y.
    pure real(dp) function core_density(model, y) result(ln_n)
        type(flow_model_t), intent(in) :: model
        real(dp), intent(in) :: y(:, :)
        ln_n = model%ln_core
        if (allocated(model%gauge) .and. allocated(model%core)) &
            ln_n = y(3, findloc(model%core, .true., 1))
    end function core_density

    !> Solution d of jac d = b. With a gauge a further part more of source, or of ln n in the
    !> core, brings the density the share part of the way to its aim.
    subroutine solve_linear(m, model, source, solver, jac, y, b, part, d, more, ok)
        type(fa_mesh_t), intent(in) :: m
        type(flow_model_t), intent(in) :: model
        real(dp), intent(in) :: source(:), y(:, :), b(:, :), part
        type(fa_solver_t), intent(inout) :: solver
        type(csc_t), intent(in) :: jac
        real(dp), intent(out) :: d(:, :), more
        logical, intent(out) :: ok
        !> Newton repeats an inexact step.
        real(dp), parameter :: accuracy = 1e-4_dp
        real(dp) :: x(size(y)), gain(size(y, 1), m%n)
        more = 0
        call solver_solve(solver, m, jac, reshape(transpose(b), [size(y)]), x, ok, accuracy)
        d = transpose(reshape(x, [m%n, size(y, 1)]))
        if (.not. (ok .and. allocated(model%gauge))) return
        gain = 0
        if (allocated(model%core)) then
            where (model%core) gain(3, :) = 1
        else
            gain(3, :) = 100*qe*source
            gain(2, :) = model%mass(2)*(speed*y(4, :))**2/2*source
        end if
        call solver_solve(solver, m, jac, reshape(transpose(gain), [size(y)]), x, ok, accuracy)
        gain = transpose(reshape(x, [m%n, size(y, 1)]))
        more = part*(model%aim - sum(model%gauge*y(3, :)))
        if (allocated(model%core)) then
            ! In less than the time of diffusion from the core to the surface the density there
            ! hardly follows, and nothing holds it.
            more = (more - part*sum(model%gauge*d(3, :)))/max(sum(model%gauge*gain(3, :)), 0.3_dp)
        else
            more = (more - sum(model%gauge*d(3, :)))/sum(model%gauge*gain(3, :))
        end if
        d = d + more*gain
    end subroutine solve_linear

    !> Derivatives dy(unknown, node, k) of the solution in the logarithm of the coefficient
    !> names(k): d with the viscosity across the field, viscosity alone,
    !> chi_e, chi_i, power of the heating, density where the model has a gauge, loss = 1 - recycling and
    !> radiator, the share of the impurity. All but density are at the given density. wall is
    !> that of the ions into the wall per leg [1/s].
    !>
    !> The matrix lacks how ln n and T change the Coulomb logarithm and the factors of few
    !> collisions and how the drifts change the stress. Differences of the whole balance along dy supply both, until it is met.
    subroutine flow_response(m, model, state, names, dy, status, wall)
        type(fa_mesh_t), intent(in) :: m
        type(flow_model_t), intent(in) :: model
        type(flow_state_t), intent(in) :: state
        character(len=*), intent(in) :: names(:)
        real(dp), intent(out) :: dy(:, :, :)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: wall(:, :)
        type(flow_model_t) :: now
        type(csc_sum_t) :: jac
        type(fa_solver_t) :: solver
        real(dp), parameter :: largest = 1e-4_dp    ! change of y in a difference
        real(dp) :: r(size(dy, 1), m%n), up(size(dy, 1), m%n), down(size(dy, 1), m%n), &
            d(size(dy, 1), m%n), high(3, m%nlegs), low(3, m%nlegs), h, more, fuel, level, &
            before, aim
        integer :: k, it
        logical :: ok, good
        status = HEAT_BAD_INPUT
        if (size(dy, 3) /= size(names)) return
        solver%group = fields_together(m, model)
        now = with(0.0_dp, '', 0.0_dp, state%y)
        status = HEAT_FACTOR
        call flow_residual(m, now, state%y, r, ok, jac=jac)
        if (.not. ok) return
        level = 0
        if (allocated(model%gauge)) level = sum(model%gauge*state%y(3, :))
        do k = 1, size(names)
            if (.not. known(names(k))) then
                status = HEAT_BAD_INPUT
                return
            end if
            dy(:, :, k) = 0; fuel = 0; before = huge(1.0_dp)
            do it = 1, 60
                h = largest/max(1.0_dp, maxval(abs(dy(:, :, k))))
                call flow_residual(m, with(h, names(k), fuel, state%y + h*dy(:, :, k)), &
                    state%y + h*dy(:, :, k), up, ok, wall=high)
                call flow_residual(m, with(-h, names(k), fuel, state%y - h*dy(:, :, k)), &
                    state%y - h*dy(:, :, k), down, good, wall=low)
                if (.not. (ok .and. good)) return
                aim = merge(1.0_dp, 0.0_dp, names(k) == 'density')
                if (allocated(model%gauge)) now%aim = level + aim - sum(model%gauge*dy(3, :, k))
                call solve_linear(m, now, model%source, solver, jac%a, state%y, (down - up)/(2*h), &
                    1.0_dp, d, more, ok)
                if (.not. ok) return
                dy(:, :, k) = dy(:, :, k) + d; fuel = fuel + more
                if (maxval(abs(d)) < 1e-5_dp*max(maxval(abs(dy(:, :, k))), 1e-2_dp)) exit
                if (it > 10 .and. maxval(abs(d)) > 2*before) exit
                before = maxval(abs(d))
            end do
            if (maxval(abs(d)) > 1e-3_dp*max(maxval(abs(dy(:, :, k))), 1e-2_dp)) then
                status = HEAT_NO_CONVERGENCE
                return
            end if
            if (present(wall)) wall(:, k) = (high(3, :) - low(3, :))/(2*h)
        end do
        status = HEAT_OK
    contains
        pure logical function known(name)
            character(len=*), intent(in) :: name
            known = any(name == [character(9) :: 'd', 'viscosity', 'chi_e', 'chi_i', 'power'])
            if (name == 'density') known = allocated(model%gauge)
            if (name == 'loss') known = allocated(model%atoms)
            if (name == 'radiator') known = allocated(model%dirt)
        end function known

        !> The model with the coefficient times 1 + g, that of the source changed by g rate and
        !> the Coulomb logarithm of the plasma at.
        function with(g, name, rate, at) result(w)
            real(dp), intent(in) :: g, rate, at(:, :)
            character(len=*), intent(in) :: name
            type(flow_model_t) :: w
            w = model
            call w%renew_log(at(1, :), at(3, :))
            call w%renew_weak(at(2, :), at(3, :))
            w%source = (state%fuel + g*rate)*model%source
            w%ln_core = core_density(model, state%y) + g*rate
            select case (name)
            case ('d'); w%d = (1 + g)*model%d; w%eta = (1 + g)*model%eta
            case ('viscosity'); w%eta = (1 + g)*model%eta
            case ('chi_e'); w%chi(1, :) = (1 + g)*model%chi(1, :)
            case ('chi_i'); w%chi(2, :) = (1 + g)*model%chi(2, :)
            case ('power'); w%heat = (1 + g)*model%heat
            case ('loss'); w%atoms%recycling = 1 - (1 + g)*(1 - model%atoms%recycling)
            case ('radiator'); w%dirt%share = (1 + g)*model%dirt%share
            end select
        end function with
    end subroutine flow_response
end module milca_flow_3d
