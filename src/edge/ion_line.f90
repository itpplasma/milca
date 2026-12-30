!> Kinetic ions along a field line between two absorbing walls (docs/edge-ion-kinetics.md).
!>
!> f(s, v, mu), v the velocity along the field, obeys
!>   d_s(v f) + d_v(a f) = S + C,   a = -mu dB/ds - dphi/ds,
!> with velocities in c = sqrt(T_e/m), phi in T_e/e, mu B in T_e and S over c. Electrons
!> in a Boltzmann distribution give phi = ln n + const, so that the density closes the
!> system. Finite volumes, second order upwind in s and v. The tube has the area 1/B, which
!> cancels the B of the velocity space, and the ions on the walls equal the source.
!> C is the Landau operator for ions of the same mass in a given Maxwellian,
!>   C = div(F D grad(f/F)),
!> as symmetric form on bilinear elements between the centres in v and mu, which conserves
!> the ions and leaves the Maxwellian F alone. With nonlinear the ions collide with their
!> own distribution, C = gam/2 div int U (f' grad f - f grad' f') d^3v', U = (1 - g g/g^2)/g.
module milca_ion_line
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortsparse, only: csc_t, csc_from_triplet, sparse_solver_t, sparse_factor, sparse_solve, &
        sparse_free, fortsparse_status_t, status_ok, FORTSPARSE_LU_SUPERNODAL
    use milca_anderson, only: anderson
    use milca_atoms_3d, only: triplets_t
    use milca_edge_test_collisions, only: landau_rates
    use milca_landau_ring_leaves, only: ring_tensor
    implicit none
    private
    public :: ion_line_t, ion_line_solve, ion_line_collisions

    integer, parameter, public :: ION_LINE_OK = 0, ION_LINE_BAD_INPUT = 1, &
        ION_LINE_NO_CONVERGENCE = 2

    type :: ion_line_t
        !> Faces of the cells in s and v. v has a face at 0.
        real(dp), allocatable :: s(:), v(:)
        !> Magnetic moments and their weights, sum_m weight int f dv B = n.
        real(dp), allocatable :: mu(:), weight(:)
        !> |B| and dB/ds per cell of s.
        real(dp), allocatable :: b(:), slope(:)
        !> Source S(v, mu, s) as mean of the cell.
        real(dp), allocatable :: source(:, :, :)
        !> Given force -dphi/ds per cell instead of that of the density.
        real(dp), allocatable :: force(:)
        !> Collisions, if allocated, with a Maxwellian per cell of s: gam of landau_rates [c^4
        !> over the unit of s], temperature [T_e] and flow [c]. mu then needs a node at 0.
        real(dp), allocatable :: rate(:), t(:), u(:)
        !> D = rate t in all directions, with rate a collision frequency [c over the unit of
        !> s]: the operator of Dougherty (1964).
        logical :: dougherty = .false.
        !> The ions collide with each other: t and u follow from f, and rate of the Landau
        !> collisions is multiplied by the density.
        logical :: own = .false.
        !> With own: Landau collisions with f itself instead of a Maxwellian of its flow and
        !> temperature. The cells in v then need equal widths.
        logical :: nonlinear = .false.
        !> D along v and across it (zz, zr, rr) and the term of grad' f' (z, r), at the points of
        !> the elements in v, mu, for each cell of s.
        real(dp), allocatable, private :: potential(:, :, :, :)
        !> Results: f(v, mu, s), density per cell, ions and their energy
        !> (v^2/2 + mu B) on the walls at both ends.
        real(dp), allocatable :: f(:, :, :), n(:)
        real(dp) :: ions(2) = 0, energy(2) = 0
        integer :: iterations = 0
    end type

contains

    !> Newton from f and n if they are allocated, else from the ions in a potential that falls
    !> by 0.85 T_e/e to both walls.
    recursive subroutine ion_line_solve(line, status, tolerance, max_iterations)
        type(ion_line_t), intent(inout) :: line
        integer, intent(out) :: status
        real(dp), intent(in), optional :: tolerance
        integer, intent(in), optional :: max_iterations
        type(ion_line_t) :: first
        type(sparse_solver_t) :: solver
        type(fortsparse_status_t) :: st
        type(triplets_t) :: jac
        type(csc_t) :: a
        real(dp), allocatable :: z(:), y(:), r(:), d(:), history(:, :, :)
        real(dp) :: tol, largest, change, given(2, size(line%b))
        integer :: nv, nm, ns, nf, n, limit, it, mixed
        status = ION_LINE_BAD_INPUT
        tol = 1e-10_dp; limit = 100
        if (present(tolerance)) tol = tolerance
        if (present(max_iterations)) limit = max_iterations
        ns = size(line%s) - 1; nv = size(line%v) - 1; nm = size(line%mu)
        if (size(line%b) /= ns .or. size(line%slope) /= ns .or. size(line%weight) /= nm) return
        if (any(shape(line%source) /= [nv, nm, ns])) return
        if (allocated(line%rate)) then
            if (.not. (allocated(line%t) .and. allocated(line%u))) return
            if (any([size(line%rate), size(line%t), size(line%u)] /= ns)) return
        end if
        if (line%own .and. .not. allocated(line%rate)) return
        if (.not. any(abs(line%v) < 1e-12_dp*maxval(abs(line%v)))) return
        nf = nv*nm*ns; n = nf + ns
        if (line%nonlinear) then
            if (.not. line%own .or. line%dougherty) return
            if (maxval(line%v(2:) - line%v(:nv)) > (1 + 1e-9_dp)*minval(line%v(2:) - line%v(:nv))) &
                return
            first = line
            first%nonlinear = .false.
            call ion_line_solve(first, status, tolerance=1e-2_dp)
            if (status /= ION_LINE_OK) return
            line%f = first%f; line%n = first%n; line%t = first%t; line%u = first%u
            allocate (line%potential(5, nv - 1, 2*(nm - 1), ns), source=0.0_dp)
            status = ION_LINE_BAD_INPUT
        else if (.not. (allocated(line%f) .or. allocated(line%force))) then
            first = line
            associate (x => (line%s(2:) + line%s(:ns))/2, ends => line%s([1, ns + 1]))
                ! phi = 0.85 (sqrt(1 - z^2) - 1), close to the drop of ions born at rest
                z = (2*x - sum(ends))/(ends(2) - ends(1))
                first%force = 2*0.85_dp*z/sqrt(1 - z**2)/(ends(2) - ends(1))
            end associate
            call ion_line_solve(first, status, tolerance=1e-2_dp)
            if (status /= ION_LINE_OK) return
            if (.not. all(first%n > 0)) return
            line%f = first%f; line%n = first%n
            if (line%own) then
                line%t = first%t; line%u = first%u
            end if
            status = ION_LINE_BAD_INPUT
        end if
        allocate (y(n), source=0.0_dp)
        if (line%own) allocate (history(merge(size(line%potential), 2*ns, line%nonlinear), 2, 0:4))
        if (allocated(line%n)) y(nf + 1:) = log(line%n)
        if (allocated(line%f)) y(:nf) = reshape(line%f, [nf])
        mixed = 0
        do it = 1, limit
            change = 0
            if (line%nonlinear) then
                call own_potentials(line, mixed, y(:nf), history, change)
                call ion_line_residual(line, y, r, jac, given)
            else
                call ion_line_residual(line, y, r, jac, given)
                if (line%own .and. it > 1) then
                    call own_background(line, mixed, y(nf + 1:), given, history, change)
                    call ion_line_residual(line, y, r, jac, given)
                end if
            end if
            call csc_from_triplet(n, n, jac%row(:jac%top), jac%col(:jac%top), &
                jac%value(:jac%top), a, st)
            if (.not. status_ok(st)) return
            solver%options%lu_method = FORTSPARSE_LU_SUPERNODAL
            call sparse_factor(solver, a, st)
            if (.not. status_ok(st)) return
            allocate (d(n))
            call sparse_solve(solver, -r, d, st)
            call sparse_free(solver)
            if (.not. status_ok(st)) return
            largest = maxval(abs(d(nf + 1:)))
            y = y + min(1.0_dp, 0.5_dp/max(largest, tiny(1.0_dp)))*d
            deallocate (d)
            line%iterations = it
            if (max(largest, change) < tol .and. (it > 1 .or. .not. line%own)) exit
        end do
        line%f = reshape(y(:nf), [nv, nm, ns])
        line%n = exp(y(nf + 1:))
        call walls(line)
        status = merge(ION_LINE_OK, ION_LINE_NO_CONVERGENCE, max(largest, change) < tol)
    end subroutine ion_line_solve

    !> Change of f per time by the collisions, with t and u of line, or of f with nonlinear.
    function ion_line_collisions(line, f) result(rate)
        type(ion_line_t), intent(in) :: line
        real(dp), intent(in) :: f(:, :, :)
        real(dp) :: rate(size(f, 1), size(f, 2), size(f, 3))
        type(ion_line_t) :: a
        type(triplets_t) :: jac
        real(dp), allocatable :: y(:), with(:), without(:)
        real(dp) :: given(2, size(f, 3))
        integer :: i, j
        a = line
        a%source = f
        if (a%nonlinear) then
            allocate (a%potential(5, size(f, 1) - 1, 2*(size(f, 2) - 1), size(f, 3)))
            do i = 1, size(f, 3)
                call cell_potentials(a, i, f(:, :, i), a%potential(:, :, :, i))
            end do
        end if
        y = [reshape(f, [size(f)]), spread(0.0_dp, 1, size(f, 3))]
        call ion_line_residual(a, y, with, jac, given)
        a%rate = 0*a%rate; a%potential = 0*a%potential
        call ion_line_residual(a, y, without, jac, given)
        rate = reshape(without(:size(f)) - with(:size(f)), shape(f))
        do i = 1, size(f, 3)
            do j = 1, size(f, 1)
                rate(j, :, i) = rate(j, :, i)/(line%v(j + 1) - line%v(j))/(line%s(i + 1) - line%s(i))
            end do
        end do
    end function ion_line_collisions

    !> y holds f(v, mu, s) and then ln n(s). given is the momentum and the energy that the
    !> collisions give to the ions of each cell.
    subroutine ion_line_residual(line, y, r, jac, given)
        type(ion_line_t), intent(in) :: line
        real(dp), intent(in) :: y(:)
        real(dp), allocatable, intent(out) :: r(:)
        type(triplets_t), intent(inout) :: jac
        real(dp), intent(out) :: given(:, :)
        real(dp) :: x(size(line%b)), u(size(line%v) - 1), dv(size(line%v) - 1), coef(2), a, da(2), &
            flux, soft, part, slope
        integer :: cell(2), side(2), nv, nm, ns, nf, i, j, m, k, up, from
        ns = size(line%b); nv = size(u); nm = size(line%mu); nf = nv*nm*ns
        x = (line%s(2:) + line%s(:ns))/2; u = (line%v(2:) + line%v(:nv))/2
        dv = line%v(2:) - line%v(:nv)
        allocate (r(nf + ns), source=0.0_dp)
        jac%top = 0; given = 0
        do i = 1, ns
            side = [max(i - 1, 1), min(i + 1, ns)]
            do m = 1, nm
                a = -line%mu(m)*line%slope(i); da = 0
                if (allocated(line%force)) then
                    a = a + line%force(i)
                else
                    da = [1, -1]/(x(side(2)) - x(side(1)))
                    a = a + sum(da*y(nf + side))
                end if
                do j = 1, nv
                    k = at(j, m, i)
                    r(k) = r(k) - line%source(j, m, i)*dv(j)*(line%s(i + 1) - line%s(i))
                    r(nf + i) = r(nf + i) + line%b(i)*line%weight(m)*dv(j)*y(k)
                    call jac%add(nf + i, k, line%b(i)*line%weight(m)*dv(j))
                    ! Upper face of the cell in s, and the wall below the first cell.
                    call upwind(x, line%s(i + 1), i, u(j), cell, coef)
                    call stream(k, merge(at(j, m, i + 1), 0, i < ns), 1)
                    if (i == 1 .and. u(j) < 0) then
                        call upwind(x, line%s(1), 0, u(j), cell, coef)
                        call stream(0, k, 1)
                    end if
                    ! Upper face in v. Nothing leaves at the ends of the grid.
                    if (j == nv) cycle
                    ! From below for a > 0 and from above for a < 0, with a smooth change
                    ! where a is small. A jump makes Newton switch sides in every step.
                    up = at(j + 1, m, i)
                    soft = dv(j)**2/(line%s(ns + 1) - line%s(1))
                    do from = 1, -1, -2
                        part = (1 + from*a/hypot(a, soft))/2
                        slope = part + a*from*soft**2/hypot(a, soft)**3/2
                        call upwind(u, line%v(j + 1), j, real(from, dp), cell, coef)
                        coef = coef*(line%s(i + 1) - line%s(i))
                        flux = 0
                        do k = 1, 2
                            if (cell(k) == 0) cycle
                            flux = flux + coef(k)*y(at(cell(k), m, i))
                            call jac%add(at(j, m, i), at(cell(k), m, i), a*part*coef(k))
                            call jac%add(up, at(cell(k), m, i), -a*part*coef(k))
                        end do
                        r(at(j, m, i)) = r(at(j, m, i)) + a*part*flux
                        r(up) = r(up) - a*part*flux
                        if (allocated(line%force)) cycle
                        do k = 1, 2
                            call jac%add(at(j, m, i), nf + side(k), da(k)*slope*flux)
                            call jac%add(up, nf + side(k), -da(k)*slope*flux)
                        end do
                    end do
                end do
            end do
            if (allocated(line%rate)) call collide(i)
            r(nf + i) = r(nf + i) - exp(y(nf + i))
            call jac%add(nf + i, nf + i, -exp(y(nf + i)))
        end do
    contains
        pure integer function at(jv, mm, is)
            integer, intent(in) :: jv, mm, is
            at = jv + nv*(mm - 1 + nm*(is - 1))
        end function at

        !> int F grad(psi_b) D grad(f/F) over the elements of the cell i in s, with the gradient
        !> d/dv and sqrt(2 mu/B) d/dmu.
        subroutine collide(is)
            integer, intent(in) :: is
            real(dp), parameter :: point(2) = 0.5_dp + [-0.5_dp, 0.5_dp]/sqrt(3.0_dp)
            real(dp) :: hv, hm, w, across, speed2, drag, par, perp, mix, d(3), k(2), g(2, 4), e(4), &
                part, value, v(4), rate
            real(dp) :: along, shape(4)
            integer :: node(4), row, col, jv, mm, qv, qm, points
            points = merge(1, 2, line%nonlinear)
            rate = line%rate(is)
            if (line%own .and. .not. line%dougherty) rate = rate*exp(y(nf + is))
            do mm = 1, nm - 1
                hm = line%mu(mm + 1) - line%mu(mm)
                do jv = 1, nv - 1
                    hv = u(jv + 1) - u(jv)
                    node = [at(jv, mm, is), at(jv + 1, mm, is), at(jv, mm + 1, is), &
                        at(jv + 1, mm + 1, is)]
                    v = u([jv, jv + 1, jv, jv + 1])
                    e = (v - line%u(is))**2/2 + &
                        line%mu([mm, mm, mm + 1, mm + 1])*line%b(is)
                    do qm = 1, 2
                        do qv = 1, points
                            along = merge(0.5_dp, point(qv), line%nonlinear)
                            w = u(jv) + along*hv - line%u(is)
                            across = sqrt(2*(line%mu(mm) + point(qm)*hm)*line%b(is))
                            speed2 = w**2 + across**2
                            par = 2*rate*line%t(is); perp = par
                            if (.not. (line%dougherty .or. line%nonlinear)) call landau_rates(sqrt(speed2), &
                                sqrt(2*line%t(is)), 1.0_dp, rate, drag, par, perp)
                            ! D along the velocity is half the variance per time
                            mix = (par - perp)/2/speed2
                            across = across/line%b(is)
                            d = [perp/2 + mix*w**2, mix*w*across**2*line%b(is), &
                                (perp/2 + mix*(across*line%b(is))**2)*across**2]
                            k = 0
                            if (line%nonlinear) then
                                ! Momentum and energy of a pair cancel with one point in v.
                                associate (p => line%potential(:, jv, 2*(mm - 1) + qm, is))
                                    d = [p(1), p(2)*across, p(3)*across**2]
                                    k = [p(4), p(5)*across]
                                end associate
                            end if
                            g(1, :) = [-1, 1, -1, 1]*[1 - point(qm), 1 - point(qm), point(qm), &
                                point(qm)]/hv
                            g(2, :) = [-1, -1, 1, 1]*[1 - along, along, 1 - along, along]/hm
                            shape = [(1 - along)*(1 - point(qm)), along*(1 - point(qm)), &
                                (1 - along)*point(qm), along*point(qm)]
                            part = hv*hm/(2*points)*(line%s(is + 1) - line%s(is))
                            do col = 1, 4
                                do row = 1, 4
                                    value = part*exp((e(col) - speed2/2)/line%t(is))* &
                                        (d(1)*g(1, row)*g(1, col) + d(2)*(g(1, row)*g(2, col) + &
                                        g(2, row)*g(1, col)) + d(3)*g(2, row)*g(2, col) - &
                                        shape(col)*(k(1)*g(1, row) + k(2)*g(2, row)))/ &
                                        line%weight(merge(mm, mm + 1, row < 3))
                                    r(node(row)) = r(node(row)) + value*y(node(col))
                                    given(:, is) = given(:, is) - line%b(is)*value*y(node(col))* &
                                        line%weight(merge(mm, mm + 1, row < 3))*[v(row), &
                                        v(row)**2/2 + line%mu(merge(mm, mm + 1, row < 3))* &
                                        line%b(is)]
                                    call jac%add(node(row), node(col), value)
                                end do
                            end do
                        end do
                    end do
                end do
            end do
        end subroutine collide

        !> Flux through a face in s from one row to the other, 0 for a wall.
        subroutine stream(from, to, sign)
            integer, intent(in) :: from, to, sign
            integer :: l, c
            do l = 1, 2
                if (cell(l) == 0) cycle
                c = at(j, m, cell(l))
                if (from > 0) then
                    r(from) = r(from) + sign*u(j)*dv(j)*coef(l)*y(c)
                    call jac%add(from, c, sign*u(j)*dv(j)*coef(l))
                end if
                if (to > 0) then
                    r(to) = r(to) - sign*u(j)*dv(j)*coef(l)*y(c)
                    call jac%add(to, c, -sign*u(j)*dv(j)*coef(l))
                end if
            end do
        end subroutine stream
    end subroutine ion_line_residual

    !> Step k + 1 of Anderson's iteration, or a plain step while the change is large, where an
    !> extrapolation leaves the range of the solution.
    subroutine mix(k, history, x, fx, change)
        integer, intent(inout) :: k
        real(dp), intent(inout) :: history(:, :, 0:), x(:, :)
        real(dp), intent(in) :: fx(:, :), change
        if (change > 0.1_dp) then
            k = 0
            x = fx
        else
            k = k + 1
            call anderson(k, history, x, fx, 1.0_dp)
        end if
    end subroutine mix

    !> Potentials of f, with f = M h, M the Maxwellian exp(-w^2/(2 t)) of its flow and
    !> temperature and h bilinear, so that U (w - w') = 0 takes M out of
    !>   f' grad f - f grad' f' = M M' (h' grad h - h grad' h').
    !> A point does not act on itself, the bracket vanishes there. The kernel is needed at all
    !> distances in v and pairs in mu only.
    subroutine own_potentials(line, k, f, history, change)
        type(ion_line_t), intent(inout) :: line
        integer, intent(inout) :: k
        real(dp), intent(in) :: f(:)
        real(dp), intent(inout) :: history(:, :, 0:)
        real(dp), intent(out) :: change
        real(dp), allocatable :: d(:, :, :, :), x(:, :)
        integer :: is, nf
        nf = size(f)/size(line%b)
        allocate (d, mold=line%potential)
        !$omp parallel do schedule(dynamic)
        do is = 1, size(line%b)
            call cell_potentials(line, is, f((is - 1)*nf + 1:is*nf), d(:, :, :, is))
        end do
        !$omp end parallel do
        change = maxval(abs(d - line%potential))/maxval(abs(d))
        x = reshape(line%potential, [size(d), 1])
        call mix(k, history, x, reshape(d, shape(x)), change)
        line%potential = reshape(x, shape(d))
    end subroutine own_potentials

    subroutine cell_potentials(line, is, f, p)
        type(ion_line_t), intent(inout) :: line
        integer, intent(in) :: is
        real(dp), intent(in) :: f(size(line%v) - 1, size(line%mu))
        real(dp), intent(out) :: p(:, :, :)
        real(dp), parameter :: point(2) = 0.5_dp + [-0.5_dp, 0.5_dp]/sqrt(3.0_dp), &
            pi = acos(-1.0_dp)
        real(dp) :: v(size(f, 1)), h(size(f, 1), size(f, 2)), n, hv, hm, w, speed2, maxwell, part
        real(dp) :: r(size(p, 3)), source(3, size(p, 2), size(p, 3)), u(5), kernel(5, 0:size(p, 2) - 1)
        integer :: j, m, q, a, b, i, nv
        nv = size(v); hv = line%v(2) - line%v(1)
        v = (line%v(2:) + line%v(:nv))/2
        n = 0; line%u(is) = 0; line%t(is) = 0
        do m = 1, size(line%mu)
            n = n + line%weight(m)*sum(f(:, m))
            line%u(is) = line%u(is) + line%weight(m)*sum(f(:, m)*v)
            line%t(is) = line%t(is) + line%weight(m)*sum(f(:, m)*(v**2 + 2*line%mu(m)*line%b(is)))
        end do
        line%u(is) = line%u(is)/n
        line%t(is) = (line%t(is)/n - line%u(is)**2)/3
        do m = 1, size(line%mu)
            h(:, m) = f(:, m)*exp(((v - line%u(is))**2/2 + line%mu(m)*line%b(is))/line%t(is))
        end do
        ! M h, M dh/dv and M dh/dv_perp times the volume of the velocities over 2 pi
        do m = 1, size(line%mu) - 1
            hm = line%mu(m + 1) - line%mu(m)
            do q = 1, 2
                b = 2*(m - 1) + q
                r(b) = sqrt(2*(line%mu(m) + point(q)*hm)*line%b(is))
                do j = 1, nv - 1
                    w = (v(j) + v(j + 1))/2 - line%u(is)
                    speed2 = w**2 + r(b)**2
                    maxwell = exp(-speed2/2/line%t(is))
                    part = line%rate(is)/2*line%b(is)*hv*hm/2/(2*pi)*maxwell
                    source(:, j, b) = part*[ &
                        ((1 - point(q))*(h(j, m) + h(j + 1, m)) + &
                        point(q)*(h(j, m + 1) + h(j + 1, m + 1)))/2, &
                        ((1 - point(q))*(h(j + 1, m) - h(j, m)) + &
                        point(q)*(h(j + 1, m + 1) - h(j, m + 1)))/hv, &
                        r(b)/line%b(is)*(h(j, m + 1) + h(j + 1, m + 1) - h(j, m) - h(j + 1, m))/2/hm]
                end do
            end do
        end do
        p = 0
        do b = 1, size(r)
            do a = 1, size(r)
                do i = 0, nv - 2
                    kernel(:, i) = 0
                    if (i == 0 .and. a == b) cycle
                    call ring_tensor(i*hv, r(a), r(b), kernel(1, i), kernel(2, i), kernel(3, i), &
                        kernel(4, i), kernel(5, i))
                end do
                do i = 1, nv - 1
                    do j = 1, nv - 1
                        u = kernel(:, abs(j - i))
                        if (j < i) u([2, 4]) = -u([2, 4])
                        p(:, j, a) = p(:, j, a) + [u(1:3)*source(1, i, b), &
                            u(1)*source(2, i, b) + u(4)*source(3, i, b), &
                            u(2)*source(2, i, b) + u(5)*source(3, i, b)]
                    end do
                end do
            end do
        end do
    end subroutine cell_potentials

    !> Flow and temperature of the background with which the discrete collisions give neither
    !> momentum nor energy to the ions, and the largest change of both. k counts the steps
    !> of mix.
    subroutine own_background(line, k, ln_n, given, history, change)
        type(ion_line_t), intent(inout) :: line
        integer, intent(inout) :: k
        real(dp), intent(in) :: ln_n(:), given(:, :)
        real(dp), intent(inout) :: history(:, :, 0:)
        real(dp), intent(out) :: change
        real(dp) :: collisions(size(ln_n)), d(size(ln_n), 2), x(size(ln_n), 2), heat
        collisions = exp(ln_n)*line%rate*(line%s(2:) - line%s(:size(ln_n)))
        heat = 3
        if (.not. line%dougherty) then
            ! Friction of two Maxwellians of the same temperature, exchange of heat at half of it
            collisions = collisions*exp(ln_n)*8/(3*sqrt(acos(-1.0_dp)))/(4*line%t)**1.5_dp
            heat = 1.5_dp
        end if
        d(:, 1) = -given(1, :)/collisions
        d(:, 2) = -(given(2, :) - line%u*given(1, :))/collisions/heat
        change = maxval(abs(d))
        x = reshape([line%u, line%t], shape(x))
        call mix(k, history, x, x + d, change)
        line%u = x(:, 1); line%t = max(x(:, 2), line%t/2)
    end subroutine own_background

    !> Value at the face between the cells below and below + 1 from the two cells upstream.
    !> A cell 0 means none, so nothing comes in at an end.
    pure subroutine upwind(centre, face, below, speed, cell, coef)
        real(dp), intent(in) :: centre(:), face, speed
        integer, intent(in) :: below
        integer, intent(out) :: cell(2)
        real(dp), intent(out) :: coef(2)
        integer :: n
        n = size(centre)
        cell = merge([below, below - 1], [below + 1, below + 2], speed > 0)
        coef = [1, 0]
        if (cell(1) < 1 .or. cell(1) > n) then
            cell = 0; coef = 0
        else if (cell(2) < 1 .or. cell(2) > n) then
            cell(2) = 0
        else
            coef(2) = -(face - centre(cell(1)))/(centre(cell(1)) - centre(cell(2)))
            coef(1) = 1 - coef(2)
        end if
    end subroutine upwind

    subroutine walls(line)
        type(ion_line_t), intent(inout) :: line
        real(dp) :: x(size(line%b)), u, f, b, part
        real(dp) :: coef(2)
        integer :: cell(2), ns, i, j, m, k
        ns = size(line%b)
        x = (line%s(2:) + line%s(:ns))/2
        line%ions = 0; line%energy = 0
        do i = 1, 2
            b = merge(line%b(1) + line%slope(1)*(line%s(1) - x(1)), &
                line%b(ns) + line%slope(ns)*(line%s(ns + 1) - x(ns)), i == 1)
            do m = 1, size(line%mu)
                do j = 1, size(line%v) - 1
                    u = (line%v(j + 1) + line%v(j))/2
                    if ((i == 1) .eqv. (u > 0)) cycle
                    call upwind(x, merge(line%s(1), line%s(ns + 1), i == 1), merge(0, ns, i == 1), &
                        u, cell, coef)
                    f = 0
                    do k = 1, 2
                        if (cell(k) > 0) f = f + coef(k)*line%f(j, m, cell(k))
                    end do
                    part = line%weight(m)*abs(u)*f*(line%v(j + 1) - line%v(j))
                    line%ions(i) = line%ions(i) + part
                    line%energy(i) = line%energy(i) + part*(u**2/2 + line%mu(m)*b)
                end do
            end do
        end do
    end subroutine walls
end module milca_ion_line
