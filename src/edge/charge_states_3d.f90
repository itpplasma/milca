!> Charge states of a trace impurity on the field-aligned mesh (docs/transport-3d.md).
!>
!> Every charge k = 1..Z has a density that the plasma drags along the field, that the
!> electric field and the temperature gradients push, and that diffuses. Ionisation and
!> recombination couple neighbours. The balance is linear, one solution gives all charges.
module milca_charge_states_3d
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortsparse, only: csc_t, csc_from_triplet, csc_matmul, csc_transpose, fortsparse_status_t
    use milca_edge_impurity_leaves, only: impurity_force_coefficients, impurity_collision_times, &
        impurity_fluid_force
    use milca_field_aligned_mesh, only: fa_mesh_t
    use milca_field_aligned_solver, only: fa_solver_t, solver_solve
    use milca_flow_3d, only: speed, volt
    use milca_transport_profiles, only: fa_diffusion
    implicit none
    private
    public :: impurity_t, charge_states_solve

    real(dp), parameter :: qe = 1.602176634e-19_dp, amu = 1.66053906892e-27_dp

    type :: impurity_t
        !> Masses of the impurity and of the main ions [u], logarithm for their collisions.
        real(dp) :: mass = 12.011_dp, ion = 2.014_dp, coulomb_log = 15
        !> Longest mean free path [m], beyond which the ions stream freely.
        real(dp) :: length = 10
        !> Decay length [m] of the density beside the plasma, 0 without loss to that side.
        real(dp) :: decay = 0
        !> Ionisation of k = 1..Z-1 to k + 1 and recombination back [m^3/s], charge and node.
        real(dp), allocatable :: ionisation(:, :), recombination(:, :)
        !> Diffusivity across the field [m^2/s] and ions of charge 1 made per time [1/s].
        real(dp), allocatable :: d(:), source(:)
        !> Nodes on lines that do not reach a wall. Temperatures are constant there along the
        !> field up to the error of the interpolation, which the thermal force would multiply
        !> by up to 3 Z^2. Flow and forces are left out.
        logical, allocatable :: closed(:)
    end type
contains

    !> Density n(charge, node) [m^-3] in the plasma y = (ln Te, ln Ti, ln n, u/speed and, if
    !> present, potential/volt) and ions per time [1/s] into the wall per leg and charge.
    !> ion_mass [kg] sets the speed of sound.
    subroutine charge_states_solve(m, imp, y, n, wall, ok)
        type(fa_mesh_t), intent(in) :: m
        type(impurity_t), intent(in) :: imp
        real(dp), intent(in) :: y(:, :)
        real(dp), intent(out) :: n(:, :), wall(:, :)
        logical, intent(out) :: ok
        type(fa_solver_t) :: solver
        type(csc_t) :: a, across, step, back, flux, along
        type(fortsparse_status_t) :: st
        real(dp), allocatable :: v(:), x(:), b(:), give(:, :), take(:, :), ends(:), size1(:), &
            mean(:)
        logical, allocatable :: own(:)
        integer, allocatable :: row(:), col(:), r2(:), c2(:)
        integer :: z, k, l, i, at, top
        z = size(imp%ionisation, 1) + 1
        allocate (give(z, m%nlegs), take(z, m%nlegs))
        call leg_fluxes(m, imp, y, give, take)
        ! What leaves the node arrives at the nodes around the far end. In the closed region the
        ! density there is their mean with the same weights, which is accurate but may take
        ! ions from an empty node. Where all weights are positive every node gives its own.
        own = [(minval(m%share(m%first(l):m%first(l + 1) - 1)) >= 0, l=1, m%nlegs)]
        own = own .and. m%tri == 0
        mean = merge(0.0_dp, 1.0_dp, own)
        r2 = [(l, l=1, m%nlegs), ((l, i=m%first(l), m%first(l + 1) - 1), l=1, m%nlegs)]
        c2 = [m%from, m%node]
        ends = [mean, -m%share*mean(r2(m%nlegs + 1:))]
        call csc_from_triplet(m%nlegs, m%n, r2, c2, ends, step, st)
        call csc_transpose(step, back, st)
        ! With no conduction along the field only the part across it remains.
        call fa_diffusion(m, tiny(1.0_dp), imp%d, 1.0_dp, across)
        ! Every charge: transport in the nodes and to the neighbours, side and reactions.
        top = z*(size(across%val) + 5*m%n + sum((m%first(2:m%nlegs + 1) - m%first(:m%nlegs) + 1)**2, &
            mask=own))
        call csc_matmul(back, step, along, st)
        top = top + z*size(along%val)
        allocate (row(top), col(top), v(top), b(z*m%n), x(z*m%n), size1(m%n))
        top = 0
        size1 = m%vol*exp(y(3, :))
        b = 0
        b(:m%n) = imp%source
        do k = 1, z
            at = (k - 1)*m%n
            call csc_from_triplet(m%nlegs, m%n, r2, c2, [give(k, :), &
                -m%share*take(k, r2(m%nlegs + 1:))], flux, st)
            call csc_matmul(back, flux, along, st)
            call add(across); call add(along)
            do l = 1, m%nlegs
                if (.not. own(l)) cycle
                call put(at + m%from(l), at + m%from(l), give(k, l))
                do i = m%first(l), m%first(l + 1) - 1
                    call put(at + m%node(i), at + m%from(l), -m%share(i)*give(k, l))
                    call put(at + m%from(l), at + m%node(i), -m%share(i)*take(k, l))
                    call put(at + m%node(i), at + m%node(i), m%share(i)*take(k, l))
                end do
            end do
            do i = 1, m%n
                if (imp%decay > 0) call put(at + i, at + i, m%side(i)*imp%d(i)/imp%decay)
                if (k == z) cycle
                call put(at + i, at + i, size1(i)*imp%ionisation(k, i))
                call put(at + m%n + i, at + i, -size1(i)*imp%ionisation(k, i))
                call put(at + m%n + i, at + m%n + i, size1(i)*imp%recombination(k, i))
                call put(at + i, at + m%n + i, -size1(i)*imp%recombination(k, i))
            end do
        end do
        call csc_from_triplet(z*m%n, z*m%n, row(:top), col(:top), v(:top), a, st)
        ! Reactions are faster than transport and tie the charges of a node together.
        solver%group = spread(1, 1, z)
        call solver_solve(solver, m, a, b, x, ok)
        if (.not. ok) return
        n = transpose(reshape(x, [m%n, z]))
        wall = 0
        do l = 1, m%nlegs
            if (m%tri(l) > 0) wall(:, l) = give(:, l)*n(:, m%from(l))
        end do
    contains
        subroutine add(part)
            type(csc_t), intent(in) :: part
            integer :: j1, k1
            do j1 = 1, m%n
                do k1 = part%col_ptr(j1), part%col_ptr(j1 + 1) - 1
                    call put(at + part%row_idx(k1), at + j1, part%val(k1))
                end do
            end do
        end subroutine add

        subroutine put(i1, j1, value)
            integer, intent(in) :: i1, j1
            real(dp), intent(in) :: value
            top = top + 1
            row(top) = i1; col(top) = j1; v(top) = value
        end subroutine put
    end subroutine charge_states_solve

    !> Ions per time out of the node, give n(node), and back from the far end, take n(far), of
    !> a leg per charge. The flux with the drift w and the diffusivity d is that of the exact
    !> solution between the ends,
    !>   F = A d/s (B(-w s/d) n_node - B(w s/d) n_far), B(p) = p/(exp(p) - 1).
    !> At the wall the ions arrive with the speed of sound.
    subroutine leg_fluxes(m, imp, y, give, take)
        type(fa_mesh_t), intent(in) :: m
        type(impurity_t), intent(in) :: imp
        real(dp), intent(in) :: y(:, :)
        real(dp), intent(out) :: give(:, :), take(:, :)
        real(dp) :: here(4), far(4), te(2), ti(2), phi(2), u, field, mu, alpha, beta, tau, t2, t3, &
            other, w, d, s, sg, area, sound, free, p
        integer :: l, a, k, i
        logical :: rest
        take = 0
        !$omp parallel do schedule(static) private(here, far, te, ti, phi, u, field, mu, alpha, &
        !$omp beta, tau, t2, t3, other, w, d, s, sg, area, sound, free, p, a, k, i, rest)
        do l = 1, m%nlegs
            a = m%from(l)
            sg = m%dir(l)*sign(1.0_dp, m%b(2, a))
            rest = .false.
            if (allocated(imp%closed)) rest = imp%closed(a)
            s = m%length(l)
            here = y(:4, a)
            te = exp(here(1)); ti = exp(here(2))
            sound = sqrt(qe*(te(1) + ti(1))/(imp%ion*amu))
            area = m%area(l)
            phi = 0
            if (m%tri(l) > 0) then
                far = here
                far(4) = sg*sound/speed
            else
                far = 0
                do i = m%first(l), m%first(l + 1) - 1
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
                phi = [0.0_dp, sum(te)/2*(far(3) - here(3)) + 1.71_dp*(te(2) - te(1))]
            end if
            field = (phi(1) - phi(2))/s
            u = sg*speed*(here(4) + far(4))/2
            do k = 1, size(give, 1)
                call impurity_force_coefficients(real(k, dp), imp%mass, imp%ion, mu, alpha, beta)
                call impurity_collision_times(imp%mass, imp%ion, sum(ti)/2, sum(ti)/2, &
                    exp((here(3) + far(3))/2), real(k, dp), imp%coulomb_log, tau, t2, t3)
                call impurity_fluid_force(real(k, dp), alpha, beta, qe, field, (te(2) - te(1))/s, &
                    (ti(2) - ti(1))/s, u, tau, imp%mass*amu, other, w)
                d = tau*qe*sum(ti)/(2*imp%mass*amu)
                ! Free ions carry no more than their thermal speed over the length allows.
                free = 1/(1 + d/(sqrt(qe*sum(ti)/(2*imp%mass*amu))*imp%length))
                d = d*free
                w = u + (w - u)*free
                if (rest) w = 0
                p = w*s/d
                give(k, l) = area*d/s*bernoulli(-p)
                take(k, l) = area*d/s*bernoulli(p)
                if (m%tri(l) == 0) cycle
                associate (out => area*m%bmean(l)/m%bend(l)*sound)
                    give(k, l) = give(k, l)*out/(out + take(k, l))
                end associate
                take(k, l) = 0
            end do
        end do
    end subroutine leg_fluxes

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
