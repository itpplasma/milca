!> Atoms of the fuel and radiation in the plasma of milca_flow_3d (docs/transport-3d.md).
!>
!> Charge exchange ties the atoms to the temperature and the flow of the ions, so they add
!> one unknown per node, the logarithm of their density, to the same Newton matrix. The
!> equations of the ions for energy and momentum become those of ions and atoms together.
module milca_atoms_3d
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_csc_sum, only: csc_sum_t
    use fortsparse, only: sparse_solver_t, sparse_factor, sparse_solve, sparse_free, &
        fortsparse_status_t, status_ok, FORTSPARSE_LU_SUPERNODAL
    use milca_edge_atomic_data, only: atomic_data_t, atomic_eval, ATOMIC_OK
    use milca_edge_cooling_rate, only: cooling_t, cooling_rate_smooth
    use milca_edge_transport_leaves, only: atom_node, atom_cross, atom_leg, &
        atom_side, atom_cross_limit, atom_leg_limit
    use milca_field_aligned_mesh, only: fa_mesh_t
    use milca_species, only: qe => elementary_charge_si
    implicit none
    private
    public :: charges_power, atoms_t, impurity_radiation_t, triplets_t, atoms_terms, atoms_solve, &
        radiation_terms, leg_matrix, entries_t, ln_rate, molecule_rate, approach

    real(dp), parameter, public :: ionisation_ev = 13.598_dp

    type :: atoms_t
        !> The atoms have the temperature of the ions and give them momentum and energy. Without
        !> this only their number counts, at 10 eV, and total(4) is what new ions cost the flow.
        logical :: carries = .true.
        !> Share of the ions into the wall that returns as atoms, share of the atoms that the
        !> wall keeps when they meet it, and the energy of those that it releases [eV].
        real(dp) :: recycling = 1, pump = 0, release = 3
        !> Largest flux in units of that of a Maxwellian through a surface, n (T/(2 pi m))^(1/2).
        real(dp) :: limit = 0.7_dp
        !> Share of the limit in the derivatives (see approach) and the last change of the atoms.
        real(dp) :: tangent = 1, change = 0
        !> Logarithm of the electrons per ion of the fuel at each node, if an impurity brings more.
        real(dp), allocatable :: electrons(:)
        !> Share of the side faces of the cells next to the wall that is wall for the atoms.
        real(dp) :: side = 1
        !> Nodes beyond a surface that lets no atom back, if allocated. They only swallow atoms.
        logical, allocatable :: sink(:)
        !> Rate coefficients [m^3/s] of ionisation, recombination and charge exchange and
        !> powers [W m^3] of lines and of recombination with bremsstrahlung, by temperature and
        !> density. A process without data is absent.
        type(atomic_data_t) :: ionisation, recombination, exchange, line, continuum
        !> Rate coefficients by which electrons break molecules of the fuel, for the particles of
        !> milca_atoms_kinetic_3d, and of charge exchange with them at Ti m_H/m.
        type(atomic_data_t), allocatable :: molecule(:)
        type(atomic_data_t) :: molecule_exchange
    end type

    !> Impurity of the density share(a) n at node a with the cooling rate of species. Or else
    !> the density n(k, a) of every charge k = 0..Z, for which the electrons pay with the lines,
    !> continuum (also of charge exchange), ionisation from k to k + 1 with the energy potential(k)
    !> [eV] less that of the recombination back.
    type :: impurity_radiation_t
        type(cooling_t) :: species
        real(dp) :: ne_tau = 5e16_dp           !< [s/m^3]
        real(dp), allocatable :: share(:), n(:, :), potential(:)
        type(atomic_data_t), allocatable :: line(:), continuum(:), ionisation(:), recombination(:)
    end type

    !> Entries of a sparse matrix.
    !> Entries of the matrix total, without those in the first skip rows and columns and in the
    !> rows where drop holds.
    type :: entries_t
        type(csc_sum_t), pointer :: total => null()
        integer :: skip = 0
        logical, allocatable :: drop(:)
    contains
        procedure :: add => entries_add
    end type

    type :: triplets_t
        integer :: top = 0
        integer, allocatable :: row(:), col(:)
        real(dp), allocatable :: value(:)
    contains
        procedure :: add => triplets_add
    end type
contains

    subroutine entries_add(self, row, col, value)
        class(entries_t), intent(inout) :: self
        integer, intent(in) :: row, col
        real(dp), intent(in) :: value
        if (.not. abs(value) > 0 .or. min(row, col) <= self%skip) return
        if (allocated(self%drop)) then
            if (row <= size(self%drop)) then
                if (self%drop(row)) return
            end if
        end if
        call self%total%add(row - self%skip, col - self%skip, value)
    end subroutine entries_add

    subroutine triplets_add(self, row, col, value)
        class(triplets_t), intent(inout) :: self
        integer, intent(in) :: row, col
        real(dp), intent(in) :: value
        if (.not. abs(value) > 0) return
        if (.not. allocated(self%row)) allocate (self%row(1024), self%col(1024), self%value(1024))
        if (self%top == size(self%row)) then
            self%row = [self%row, self%row]; self%col = [self%col, self%col]
            self%value = [self%value, self%value]
        end if
        self%top = self%top + 1
        self%row(self%top) = row; self%col(self%top) = col; self%value(self%top) = value
    end subroutine triplets_add

    !> Share tangent of the derivative of a flux limit for the next step after a change of the
    !> unknowns by change, last the one before. Where the flux is close to its limit, Newton
    !> converges from nearby only: atoms fly over many cells and the limit switches with the sign
    !> of the gradient. With a held limit the steps converge from any guess, but linearly. The
    !> derivative of the limit comes in as far as the changes fall. Half the missing part doubles
    !> a step, so growth up to a larger factor is no divergence.
    subroutine approach(tangent, last, change, growth)
        real(dp), intent(inout) :: tangent, last
        real(dp), intent(in) :: change, growth
        real(dp) :: left
        logical :: well
        well = change < growth*last
        left = (1 - tangent)*merge(0.5_dp, 4.0_dp, well)
        if (left < 1e-3_dp) left = merge(0.0_dp, 0.1_dp, well)
        tangent = merge(0.0_dp, 1 - min(left, 1.0_dp), change > 0.1_dp)
        last = change
    end subroutine approach

    !> Logarithm of a rate at ln T and ln n and its derivatives. The tables end where the
    !> values hardly matter.
    subroutine ln_rate(data, ln_t, ln_n, f, df)
        type(atomic_data_t), intent(in) :: data
        real(dp), intent(in) :: ln_t, ln_n
        real(dp), intent(out) :: f, df(2)
        real(dp) :: t, n, x(2), value
        integer :: status
        f = -700; df = 0
        if (data%form == 0) return
        associate (p => data%provenance)
            t = exp(ln_t); n = exp(ln_n)
            x(1) = min(max(t, p%x_range(1)), p%x_range(2)); x(2) = n
            if (data%second_dependent) x(2) = min(max(n, p%second_range(1)), p%second_range(2))
        end associate
        call atomic_eval(data, x(1), x(2), value, df(1), df(2), status)
        if (status /= ATOMIC_OK) value = -1
        f = log(value)
        df = merge(df*x/value, 0.0_dp, .not. abs(x - [t, n]) > 0 .and. [.true., &
            data%second_dependent])
    end subroutine ln_rate

    !> Logarithm of the rate coefficient at which molecules break, by electrons at ln T and ln n
    !> or else with the coefficient other, and its derivatives.
    subroutine molecule_rate(gas, ln_t, ln_n, other, f, df)
        type(atoms_t), intent(in) :: gas
        real(dp), intent(in) :: ln_t, ln_n, other
        real(dp), intent(out) :: f, df(2)
        real(dp) :: one, slope(2), total
        integer :: k
        total = other; df = 0
        do k = 1, size(gas%molecule)
            call ln_rate(gas%molecule(k), ln_t, ln_n, one, slope)
            total = total + exp(one); df = df + exp(one)*slope
        end do
        total = max(total, tiny(1.0_dp))
        f = log(total); df = df/total
    end subroutine molecule_rate

    !> Adds to the outflow r(equation, node) of milca_flow_3d what atoms carry, gain and lose.
    !> plasma holds ln Te, ln Ti, ln n, u in units of speed and in its last row the logarithm of
    !> the density of the atoms. ions(1, l) is the flux [1/s] into the wall along leg l, the
    !> rest its derivatives in the plasma of its node. unit are the units of the equations.
    !> total: radiated power, ions made [1/s], atoms kept by the wall [1/s] and the power that
    !> atoms bring to the wall less that of those released.
    subroutine atoms_terms(m, gas, mass, speed, plasma, ions, unit, r, total, jac)
        type(fa_mesh_t), intent(in) :: m
        type(atoms_t), intent(in) :: gas
        real(dp), intent(in) :: mass, speed, plasma(:, :), ions(:, :), unit(:)
        real(dp), intent(inout) :: r(:, :)
        type(entries_t), intent(inout), optional :: jac
        real(dp), intent(out) :: total(4)
        real(dp), parameter :: one_way = 1/sqrt(8*atan(1.0_dp))
        !> Rate [1/s] of a sink, in which atoms move by less than a millimetre.
        real(dp), parameter :: swallow = 1e10_dp
        !> Logarithm of the diffusivity and share of the flow with derivatives in the unknowns
        !> of the node.
        real(dp) :: path(5, m%n), follow(5, m%n)
        real(dp) :: y(size(plasma, 1), m%n), lim, flux, u, heat, slowed
        real(dp), allocatable :: kept(:, :)
        integer :: n, na, a, l, i
        n = m%n; na = size(y, 1); total = 0; slowed = 0
        y = plasma
        if (.not. gas%carries) then
            kept = r([2, 4], :)
            y(2, :) = log(10.0_dp)
        end if
        lim = gas%limit*one_way
        call nodes()
        do i = 1, m%nlinks
            associate (at => merge(m%link(:, i), m%link(1, i), m%link(:, i) > 0))
                if (at(2) /= at(1)) call cross(at(:2), m%c(1, i))
                if (at(3) /= at(1)) call cross(at([1, 3]), m%c(3, i))
            end associate
        end do
        do l = 1, m%nlegs
            a = m%from(l)
            if (m%tri(l) == 0) then
                call leg()
                cycle
            end if
            ! Ions return from the wall at rest.
            flux = gas%recycling*ions(1, l); u = speed*y(4, a)
            heat = qe*gas%release + mass*u**2/2
            total(4) = total(4) - flux*qe*gas%release
            r(na, a) = r(na, a) - flux*unit(na)
            r(2, a) = r(2, a) - flux*heat
            do i = 1, size(ions, 1) - 1
                call put(na, a, i, a, -gas%recycling*ions(1 + i, l)*unit(na))
                call put(2, a, i, a, -gas%recycling*ions(1 + i, l)*heat)
            end do
            call put(2, a, 4, a, -flux*mass*u*speed)
        end do
        if (gas%carries) return
        r([2, 4], :) = kept
        total(4) = slowed
    contains
        subroutine put(e1, a1, e2, a2, value)
            integer, intent(in) :: e1, a1, e2, a2
            real(dp), intent(in) :: value
            if (.not. present(jac)) return
            if (.not. gas%carries .and. (e1 == 2 .or. e1 == 4 .or. e2 == 2)) return
            call jac%add((e1 - 1)*n + a1, (e2 - 1)*n + a2, value)
        end subroutine put

        ! Ionisation, recombination, radiation and the wall beside the node.
        subroutine nodes()
            real(dp) :: k(5), dk(2, 5), f(9, 4), s(4, 3), d(5, 4), cost, more
            integer :: b, e, j
            integer, parameter :: of(5) = [2, 1, 1, 1, 1]    ! temperature of each rate
            do b = 1, n
                more = 0
                if (allocated(gas%electrons)) more = gas%electrons(b)
                call ln_rate(gas%exchange, y(2, b), y(3, b), k(1), dk(:, 1))
                call ln_rate(gas%ionisation, y(1, b), y(3, b) + more, k(2), dk(:, 2))
                call ln_rate(gas%recombination, y(1, b), y(3, b) + more, k(3), dk(:, 3))
                call ln_rate(gas%line, y(1, b), y(3, b) + more, k(4), dk(:, 4))
                call ln_rate(gas%continuum, y(1, b), y(3, b) + more, k(5), dk(:, 5))
                k(2:) = k(2:) + more
                call atom_node(y(3, b), y(na, b), y(2, b), k(1), k(2), k(3), k(4), k(5), &
                    m%vol(b), mass, qe, f(1, 1), f(2, 1), f(3, 1), f(4, 1), f(5, 1), f(6, 1), &
                    f(7, 1), f(8, 1), f(9, 1), f(1, 2), f(2, 2), f(3, 2), f(4, 2), f(5, 2), &
                    f(6, 2), f(7, 2), f(8, 2), f(9, 2), f(1, 3), f(2, 3), f(3, 3), f(4, 3), &
                    f(5, 3), f(6, 3), f(7, 3), f(8, 3), f(9, 3), f(1, 4), f(2, 4), f(3, 4), &
                    f(4, 4), f(5, 4), f(6, 4), f(7, 4), f(8, 4), f(9, 4))
                ! Derivatives in ln Te, ln Ti, ln n and the density of the atoms.
                d = 0
                d(1, :) = f(1, :)
                d(3, :) = f(4, :)
                d(4, :) = f(2, :) + matmul(dk(2, :), f(5:9, :))
                d(5, :) = f(3, :)
                do j = 1, 5
                    d(1 + of(j), :) = d(1 + of(j), :) + dk(1, j)*f(4 + j, :)
                end do
                path(:, b) = d(:, 1); follow(:, b) = d(:, 2)
                if (allocated(gas%sink)) then
                    if (gas%sink(b)) then
                        cost = swallow*m%vol(b)*exp(y(na, b))
                        r(na, b) = r(na, b) + cost*unit(na)
                        call put(na, b, na, b, cost*unit(na))
                        total(3) = total(3) + cost
                        cycle
                    end if
                end if
                cost = qe*ionisation_ev
                r(1, b) = r(1, b) + cost*d(1, 3) + d(1, 4)
                r(3, b) = r(3, b) - d(1, 3)*unit(3)
                r(na, b) = r(na, b) + d(1, 3)*unit(na)
                total(1:2) = total(1:2) + d(1, [4, 3])
                slowed = slowed + mass*(speed*y(4, b))**2/2*d(1, 3)
                do j = 1, 4
                    e = merge(na, j, j == 4)
                    call put(1, b, e, b, cost*d(1 + j, 3) + d(1 + j, 4))
                    call put(3, b, e, b, -d(1 + j, 3)*unit(3))
                    call put(na, b, e, b, d(1 + j, 3)*unit(na))
                end do
                if (.not. gas%side*m%side(b) > 0) cycle
                call atom_side(y(na, b), y(2, b), speed*y(4, b), gas%side*m%side(b), gas%pump, &
                    gas%release, one_way, mass, qe, s(1, 1), s(2, 1), s(3, 1), s(4, 1), s(1, 2), &
                    s(2, 2), s(3, 2), s(4, 2), s(1, 3), s(2, 3), s(3, 3), s(4, 3))
                s(4, :) = s(4, :)*speed
                total(3) = total(3) + s(1, 1)
                total(4) = total(4) + s(1, 3) + speed*y(4, b)*s(1, 2) - &
                    mass*(speed*y(4, b))**2/2*s(1, 1)
                do j = 1, 3
                    e = merge(na, merge(4, 2, j == 2), j == 1)
                    r(e, b) = r(e, b) + s(1, j)*unit(e)
                    call put(e, b, na, b, s(2, j)*unit(e))
                    call put(e, b, 2, b, s(3, j)*unit(e))
                    call put(e, b, 4, b, s(4, j)*unit(e))
                end do
            end do
        end subroutine nodes

        ! Derivatives in the diffusivity or the share of the flow of node b, times df.
        subroutine chain(e1, a1, b, df, by)
            integer, intent(in) :: e1, a1, b
            real(dp), intent(in) :: df, by(:)
            integer :: j
            do j = 1, 3
                call put(e1, a1, j, b, df*by(1 + j))
            end do
        end subroutine chain

        ! From node at(1) to at(2).
        subroutine cross(at, c)
            integer, intent(in) :: at(2)
            real(dp), intent(in) :: c
            real(dp) :: f(9, 4), g(2, 3), h(6)
            integer :: i1, j, k, e, sg
            integer, parameter :: eq(4) = [0, 4, 2, 2]
            g(:, 1) = y(na, at); g(:, 2) = y(2, at); g(:, 3) = speed*y(4, at)
            call atom_cross_limit(g(1, 1), g(2, 1), g(1, 2), g(2, 2), path(1, at(1)), c, &
                m%vol(at(1))/4, lim, mass, qe, &
                merge(1.0_dp, 0.0_dp, sum(g(1, :2)) > sum(g(2, :2))), h(1), h(2), h(3), h(4), &
                h(5), h(6))
            call atom_cross(g(1, 1), g(2, 1), g(1, 2), g(2, 2), g(1, 3), g(2, 3), &
                path(1, at(1)), h(1), c, mass, qe, &
                f(1, 1), f(2, 1), f(3, 1), f(4, 1), f(5, 1), f(6, 1), f(7, 1), f(8, 1), &
                f(9, 1), f(1, 2), f(2, 2), f(3, 2), f(4, 2), f(5, 2), f(6, 2), f(7, 2), &
                f(8, 2), f(9, 2), f(1, 3), f(2, 3), f(3, 3), f(4, 3), f(5, 3), f(6, 3), &
                f(7, 3), f(8, 3), f(9, 3), f(1, 4), f(2, 4), f(3, 4), f(4, 4), f(5, 4), &
                f(6, 4), f(7, 4), f(8, 4), f(9, 4))
            do i1 = 1, 4
                f([2, 3, 4, 5, 8], i1) = f([2, 3, 4, 5, 8], i1) + gas%tangent*f(9, i1)*h(2:6)
            end do
            f(6:7, :) = f(6:7, :)*speed
            do i1 = 1, 4
                e = merge(na, eq(i1), i1 == 1)
                ! Both nodes share the heat of the viscosity.
                f(:, i1) = f(:, i1)*merge(-0.5_dp, unit(e), i1 == 4)
                do k = 1, 2
                    sg = merge(1, 3 - 2*k, i1 == 4)
                    r(e, at(k)) = r(e, at(k)) + sg*f(1, i1)
                    do j = 1, 2
                        call put(e, at(k), na, at(j), sg*f(1 + j, i1))
                        call put(e, at(k), 2, at(j), sg*f(3 + j, i1))
                        call put(e, at(k), 4, at(j), sg*f(5 + j, i1))
                    end do
                    call chain(e, at(k), at(1), sg*f(8, i1), path(:, at(1)))
                end do
            end do
        end subroutine cross

        ! From the node of leg l to every node b around its far end, and force and work on the
        ! node. Each of them trades with its own density and a positive weight: with the mean of
        ! the logarithms an empty node pays for the atoms of its neighbours.
        subroutine leg()
            real(dp) :: t(10, 5), h(9), end(3), own(3), aa, ab, w, all, sg, wp, line(1 + 2*na)
            integer :: i1, j, k, e, p, b, up
            integer, parameter :: what(3) = [0, 2, 4], eq(5) = [0, 4, 2, 4, 2]
            sg = m%dir(l)*sign(1.0_dp, m%b(2, a))
            own = [y(na, a), y(2, a), sg*speed*y(4, a)]
            all = sum(max(m%share(m%first(l):m%first(l + 1) - 1), 0.0_dp))
            do k = m%first(l), m%first(l + 1) - 1
                if (.not. m%share(k) > 0) cycle
                b = m%node(k); w = m%share(k)/all
                end = [y(na, b), y(2, b), sg*speed*y(4, b)]
                aa = w*m%area(l)*m%bmean(l)/norm2(m%b(:, a))
                ab = w*m%area(l)*m%bmean(l)/m%bend(l)
                wp = merge(1.0_dp, 0.0_dp, aa*own(3) + ab*end(3) > 0)
                do up = 1, 0, -1
                    call atom_leg_limit(own(1), end(1), own(2), end(2), own(3), end(3), &
                        path(1, a), follow(1, a), aa, ab, w*m%area(l), m%length(l), lim, mass, &
                        qe, wp, real(up, dp), h(1), h(2), h(3), h(4), h(5), h(6), h(7), h(8), &
                        h(9))
                    call atom_leg(own(1), end(1), own(2), end(2), own(3), end(3), path(1, a), &
                        follow(1, a), h(1), aa, ab, w*m%area(l), m%length(l), mass, qe, &
                        real(up, dp), wp, &
                        t(1, 1), t(2, 1), t(3, 1), t(4, 1), t(5, 1), t(6, 1), t(7, 1), t(8, 1), &
                        t(9, 1), t(10, 1), t(1, 2), t(2, 2), t(3, 2), t(4, 2), t(5, 2), &
                        t(6, 2), t(7, 2), t(8, 2), t(9, 2), t(10, 2), t(1, 3), t(2, 3), &
                        t(3, 3), t(4, 3), t(5, 3), t(6, 3), t(7, 3), t(8, 3), t(9, 3), &
                        t(10, 3), t(1, 4), t(2, 4), t(3, 4), t(4, 4), t(5, 4), t(6, 4), &
                        t(7, 4), t(8, 4), t(9, 4), t(10, 4), t(1, 5), t(2, 5), t(3, 5), &
                        t(4, 5), t(5, 5), t(6, 5), t(7, 5), t(8, 5), t(9, 5), t(10, 5))
                    if (t(1, 1) >= 0) exit
                end do
                do i1 = 1, 5
                    t(2:9, i1) = t(2:9, i1) + gas%tangent*t(10, i1)*h(2:9)
                end do
                t(6:7, :) = t(6:7, :)*sg*speed
                do i1 = 1, 5
                    e = merge(na, eq(i1), i1 == 1)
                    t(:, i1) = t(:, i1)*unit(e)*merge(sg, 1.0_dp, e == 4)*merge(-1, 1, i1 == 5)
                    ! Value and derivatives in the node, those of the diffusivity and of the
                    ! share among them, and in the far end.
                    line = 0
                    line(1) = t(1, i1)
                    line(2:4) = t(8, i1)*path(2:4, a) + t(9, i1)*follow(2:4, a)
                    do j = 1, 3
                        p = merge(na, what(j), j == 1)
                        line(1 + p) = line(1 + p) + t(2*j, i1)
                        line(1 + na + p) = t(2*j + 1, i1)
                    end do
                    r(e, a) = r(e, a) + line(1)
                    if (i1 < 4) r(e, b) = r(e, b) - line(1)
                    do p = 1, na
                        call put(e, a, p, a, line(1 + p))
                        call put(e, a, p, b, line(1 + na + p))
                        if (i1 > 3) cycle
                        call put(e, b, p, a, -line(1 + p))
                        call put(e, b, p, b, -line(1 + na + p))
                    end do
                end do
            end do
        end subroutine leg
    end subroutine atoms_terms

    !> Logarithm of the density of atoms in the last row of y for a plasma in the other rows,
    !> which gives the atoms source [1/s] at each node and ions [1/s] along each leg.
    subroutine atoms_solve(m, gas, mass, speed, y, ions, ok, source, tol)
        type(fa_mesh_t), intent(in) :: m
        type(atoms_t), intent(in) :: gas
        real(dp), intent(in) :: mass, speed, ions(:)
        real(dp), intent(inout) :: y(:, :)
        logical, intent(out) :: ok
        real(dp), intent(in), optional :: source(:), tol
        type(entries_t) :: jac
        type(csc_sum_t), target :: a
        type(sparse_solver_t) :: solver
        type(fortsparse_status_t) :: st
        real(dp) :: r(size(y, 1), m%n), arrive(size(y, 1), m%nlegs), unit(size(y, 1)), d(m%n), &
            total(4), enough
        type(atoms_t) :: now
        integer :: it, na, j, k
        na = size(y, 1)
        jac%total => a; jac%skip = (na - 1)*m%n
        arrive = 0; arrive(1, :) = ions
        ok = .false.
        enough = 1e-9_dp
        if (present(tol)) enough = tol
        ! Without the limit of the flux the equation is linear.
        now = gas
        now%limit = 1e9_dp; now%tangent = 0
        do it = 1, 200
            ! Every equation counts in units of its own node.
            unit = 1
            r = 0
            call a%start(m%n, m%n)
            call atoms_terms(m, now, mass, speed, y, arrive, unit, r, total, jac)
            if (present(source)) r(na, :) = r(na, :) - source
            call a%finish(st)
            d = 0
            do j = 1, m%n
                do k = a%a%col_ptr(j), a%a%col_ptr(j + 1) - 1
                    if (a%a%row_idx(k) == j) d(j) = a%a%val(k)
                end do
            end do
            a%a%val = a%a%val/d(a%a%row_idx)
            solver%options%lu_method = FORTSPARSE_LU_SUPERNODAL
            call sparse_factor(solver, a%a, st)
            if (.not. status_ok(st)) return
            r(na, :) = -r(na, :)/d
            call sparse_solve(solver, r(na, :), d, st)
            call sparse_free(solver)
            y(na, :) = y(na, :) + log(max(1 + d, 0.1_dp))
            if (it > 2) now%limit = gas%limit
            if (it > 3) call approach(now%tangent, now%change, maxval(abs(d)), 2.5_dp)
            ok = it > 4 .and. maxval(abs(d)) < enough
            if (ok) return
        end do
    end subroutine atoms_solve

    !> Adds to total what the legs give. The flux df goes from the node to the far end, step^T dF
    !> with the rows own node minus far end in step, and own counts in the balances of the node
    !> only. Both hold the value and its derivatives in the state of the node and in that of the
    !> far end, which has the given weights. Every column of the matrix is summed by one thread.
    subroutine leg_matrix(m, weight, df, own, total)
        type(fa_mesh_t), intent(in) :: m
        real(dp), intent(in) :: weight(:), df(:, :, :), own(:, :, :)
        type(csc_sum_t), intent(inout) :: total
        integer :: head(m%n + 1), leg(m%nlegs + size(m%node)), place(m%nlegs + size(m%node)), &
            into(0:size(df, 2)*m%n)
        integer, allocatable :: rows(:), mark(:)
        real(dp), allocatable :: work(:)
        real(dp) :: d, share
        integer :: n, nt, j, s, e, i, k, l, p, q, at, top, nodes, here
        n = m%n; nt = size(df, 2)
        into = [(i, i=0, nt*n)]
        if (allocated(total%into)) into(1:) = total%into
        ! Legs around each node, with their weight there, place 0 for the node they start from.
        head = 0
        do l = 1, m%nlegs
            head(m%from(l)) = head(m%from(l)) + 1
            do k = m%first(l), m%first(l + 1) - 1
                if (abs(weight(k)) > 0) head(m%node(k)) = head(m%node(k)) + 1
            end do
        end do
        do j = 2, n + 1
            head(j) = head(j) + head(j - 1)
        end do
        do l = m%nlegs, 1, -1
            leg(head(m%from(l))) = l; place(head(m%from(l))) = 0
            head(m%from(l)) = head(m%from(l)) - 1
            do k = m%first(l), m%first(l + 1) - 1
                if (.not. abs(weight(k)) > 0) cycle
                leg(head(m%node(k))) = l; place(head(m%node(k))) = k
                head(m%node(k)) = head(m%node(k)) - 1
            end do
        end do
        !$omp parallel private(rows, mark, work, d, share, s, e, i, k, l, p, q, at, top, nodes, here)
        allocate (rows(nt*n), mark(n), source=0)
        allocate (work(0:nt*n), source=0.0_dp)
        !$omp do schedule(dynamic, 32)
        do j = 1, n
            nodes = 0
            do p = head(j) + 1, head(j + 1)
                l = leg(p)
                call touch(m%from(l), j, mark, rows, nodes)
                do q = m%first(l), m%first(l + 1) - 1
                    if (abs(weight(q)) > 0) call touch(m%node(q), j, mark, rows, nodes)
                end do
            end do
            top = nodes
            do e = 2, nt
                rows(top + 1:top + nodes) = rows(:nodes) + (e - 1)*n
                top = top + nodes
            end do
            k = 0
            do i = 1, top
                if (into(rows(i)) == 0) cycle
                k = k + 1
                rows(k) = into(rows(i))
            end do
            top = k
            do s = 1, nt
                do p = head(j) + 1, head(j + 1)
                    l = leg(p); k = place(p)
                    share = 1; at = 1 + s
                    if (k > 0) then
                        share = weight(k); at = 1 + nt + s
                    end if
                    here = m%from(l)
                    do e = 1, size(own, 2)
                        d = share*own(at, e, l)
                        work(into((e - 1)*n + here)) = work(into((e - 1)*n + here)) + d
                    end do
                    do e = 1, nt
                        d = share*df(at, e, l)
                        if (.not. abs(d) > 0) cycle
                        work(into((e - 1)*n + here)) = work(into((e - 1)*n + here)) + d
                        do q = m%first(l), m%first(l + 1) - 1
                            i = into((e - 1)*n + m%node(q))
                            work(i) = work(i) - weight(q)*d
                        end do
                    end do
                end do
                call total%add_column((s - 1)*n + j, work(1:), rows, top)
                work(0) = 0
            end do
        end do
        !$omp end parallel
    contains
        subroutine touch(node, j1, mark1, rows1, nodes1)
            integer, intent(in) :: node, j1
            integer, intent(inout) :: mark1(:), rows1(:), nodes1
            if (mark1(node) == j1) return
            mark1(node) = j1
            nodes1 = nodes1 + 1
            rows1(nodes1) = node
        end subroutine touch
    end subroutine leg_matrix

    !> Power that an impurity takes from the electrons of every node, which are exp(rich(a)) per
    !> ion of the fuel.
    subroutine radiation_terms(m, dirt, y, r, jac, power, rich)
        type(fa_mesh_t), intent(in) :: m
        type(impurity_radiation_t), intent(in) :: dirt
        real(dp), intent(in) :: y(:, :)
        real(dp), intent(inout) :: r(:, :)
        type(entries_t), intent(inout), optional :: jac
        real(dp), intent(out) :: power(:)
        real(dp), intent(in), optional :: rich(:)
        real(dp) :: rate, dt, t, part(3)
        integer :: a
        if (allocated(dirt%n)) then
            do a = 1, m%n
                part = charges_power(dirt, dirt%n(:, a), y(1, a), y(3, a) + rich(a))*m%vol(a)
                power(a) = part(1)
                r(1, a) = r(1, a) + part(1)
                if (.not. present(jac)) cycle
                call jac%add(a, a, part(2))
                call jac%add(a, 2*m%n + a, part(3))
            end do
            return
        end if
        do a = 1, m%n
            t = exp(y(1, a))
            call cooling_rate_smooth(dirt%species, t, dirt%ne_tau, rate, dt)
            power(a) = m%vol(a)*dirt%share(a)*exp(2*y(3, a))
            r(1, a) = r(1, a) + power(a)*rate
            if (present(jac)) then
                call jac%add(a, a, power(a)*t*dt)
                call jac%add(a, 2*m%n + a, 2*power(a)*rate)
            end if
            power(a) = power(a)*rate
        end do
    end subroutine radiation_terms

    !> Power [W/m^3] that the charges of the densities n take from electrons at ln T and ln n and
    !> its derivatives. light leaves out what ionisation stores and recombination returns.
    function charges_power(dirt, n, ln_t, ln_n, light) result(p)
        type(impurity_radiation_t), intent(in) :: dirt
        real(dp), intent(in) :: n(0:), ln_t, ln_n
        logical, intent(in), optional :: light
        real(dp) :: p(3)
        logical :: all_of_it
        integer :: k
        all_of_it = .true.
        if (present(light)) all_of_it = .not. light
        p = 0
        do k = 1, ubound(n, 1)
            call add(dirt%line(k), n(k - 1))
            call add(dirt%continuum(k), n(k))
            if (.not. all_of_it) cycle
            call add(dirt%ionisation(k), qe*dirt%potential(k)*n(k - 1))
            call add(dirt%recombination(k), -qe*dirt%potential(k)*n(k))
        end do
    contains
        subroutine add(data, weight)
            type(atomic_data_t), intent(in) :: data
            real(dp), intent(in) :: weight
            real(dp) :: f, df(2)
            call ln_rate(data, ln_t, ln_n, f, df)
            f = weight*exp(f + ln_n)
            p = p + f*[1.0_dp, df(1), df(2) + 1]
        end subroutine add
    end function charges_power
end module milca_atoms_3d
