!> Drift kinetics along one field line between two walls (docs/edge-line-kinetics.md):
!> heat flux and losses of electrons where the mean free path is not short.
!>
!> The deviation f1 = F h from the local Maxwellian F(n, T) obeys
!>   v xi d_s h - v (1 - xi^2)/2 (d_s ln B) d_xi h = C[h] + drive + sources,
!> speed on the elements of milca_dk_collop, pitch in Legendre polynomials,
!> even degrees e at the nodes of the line, odd degrees o between them. The odd
!> part is eliminated, and the adjoint of its streaming acts on the even part,
!> so that particles are conserved. A block tridiagonal system remains.
!>
!> A wall returns the electrons with v^2 xi^2 < phi v_t^2 and takes the others,
!> or it returns a Maxwellian of its own temperature.
module milca_edge_line_kinetic
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_legendre
    use milca_dk_collop, only: collop_species_t, collop_grid_t, collop_t, collop_make_grid, &
        collop_build, collop_basis, collop_moments, collop_vth, COLLOP_OK
    implicit none
    private
    public :: line_operator_t, line_case_t, line_result_t, line_operator_build, line_solve, &
        line_float

    integer, parameter, public :: LINE_KINETIC_OK = 0, LINE_KINETIC_BAD_INPUT = 1, &
        LINE_KINETIC_SINGULAR = 2, LINE_KINETIC_CURRENT = 3
    real(dp), parameter :: pi = acos(-1.0_dp)
    !> Moments over the Maxwellian: 4/sqrt(pi) int x^2 .. exp(-x^2) dx.
    real(dp), parameter :: shell = 4/sqrt(pi)

    !> Collisions of one species at a reference density and temperature.
    type :: line_operator_t
        type(collop_grid_t) :: grid
        type(collop_species_t) :: species
        integer :: nv = 0, half = 0                 !< speeds, even degrees = odd degrees
        real(dp), allocatable :: x(:)
        real(dp), allocatable :: even(:, :, :)      !< -int phi P_l C, l = 0, 2, ..
        real(dp), allocatable :: resolvent(:, :, :) !< inverse of the same, l = 1, 3, ..
        !> int x^3 phi phi exp(-x^2) dx, and int x^2 phi x^(0,2) exp(-x^2) dx
        real(dp), allocatable :: stream(:, :), number(:), square(:)
    end type

    !> Nodes s(0:) of the line [m] with B, density [m^-3], temperature [J] of the
    !> species. phi: drop of the sheath over T at both ends. For phi < 0 the wall returns a
    !> Maxwellian at the temperature T (1 + wall_t).
    type :: line_case_t
        real(dp), allocatable :: s(:), b(:), n(:), t(:)
        real(dp) :: phi(2) = 0, wall_t(2) = 0
        !> Sources per volume at the nodes, Maxwellian [1/(m^3 s)] and heat [W/m^3].
        real(dp), allocatable :: particles(:), heat(:)
        !> .true.: the gradient of T drives, and heat sources keep n and T of f1 at zero.
        !> .false.: n1 and T1 follow from the sources, for small deviations.
        logical :: closure = .false.
        !> .true.: the walls take the tail of F itself.
        logical :: losses = .false.
    end type

    type :: line_result_t
        !> n1/n and T1/T at the nodes, heat source that keeps T [W/m^3]
        real(dp), allocatable :: n1(:), t1(:), heat(:)
        !> Between the nodes: particle flux [1/(m^2 s)], heat flux q = Q - 5/2 T Gamma [W/m^2]
        real(dp), allocatable :: flux(:), q(:)
        !> Into both walls: particles [1/(m^2 s)] and energy over T Gamma.
        real(dp) :: wall(2) = 0, gamma(2) = 0
    end type

    interface
        subroutine dgetrf(m, n, a, lda, ipiv, info)
            import :: dp
            integer, intent(in) :: m, n, lda
            real(dp), intent(inout) :: a(lda, *)
            integer, intent(out) :: ipiv(*), info
        end subroutine dgetrf
        subroutine dgetrs(trans, n, nrhs, a, lda, ipiv, b, ldb, info)
            import :: dp
            character, intent(in) :: trans
            integer, intent(in) :: n, nrhs, lda, ldb, ipiv(*)
            real(dp), intent(in) :: a(lda, *)
            real(dp), intent(inout) :: b(ldb, *)
            integer, intent(out) :: info
        end subroutine dgetrs
        subroutine dgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
            import :: dp
            character, intent(in) :: transa, transb
            integer, intent(in) :: m, n, k, lda, ldb, ldc
            real(dp), intent(in) :: alpha, beta, a(lda, *), b(ldb, *)
            real(dp), intent(inout) :: c(ldc, *)
        end subroutine dgemm
    end interface
contains

    !> The first of the species moves, the others are Maxwellians at rest. lmax odd.
    subroutine line_operator_build(op, species, lnlambda, edges, order, lmax, model, status)
        type(line_operator_t), intent(out) :: op
        type(collop_species_t), intent(in) :: species(:)
        real(dp), intent(in) :: lnlambda(:, :), edges(0:)
        integer, intent(in) :: order, lmax, model
        integer, intent(out) :: status
        type(collop_t) :: c
        real(dp), allocatable :: a(:, :), eye(:, :)
        integer, allocatable :: piv(:)
        integer :: info, i, k
        status = LINE_KINETIC_BAD_INPUT
        if (lmax < 1 .or. mod(lmax, 2) == 0) return
        call collop_make_grid(edges(ubound(edges, 1)), size(edges) - 1, order, op%grid, info, edges)
        if (info /= COLLOP_OK) return
        call collop_build(species, lnlambda, op%grid, model, lmax, c, info)
        if (info /= COLLOP_OK) return
        op%species = species(1)
        op%nv = op%grid%n; op%half = (lmax + 1)/2
        op%x = op%grid%x
        associate (nv => op%nv)
            allocate (op%even(nv, nv, op%half), op%resolvent(nv, nv, op%half), op%stream(nv, nv), &
                op%number(nv), op%square(nv), a(nv, nv), eye(nv, nv), piv(nv))
            call collop_moments(op%grid, 3, 2, op%stream, op%number)
            call collop_moments(op%grid, 3, 4, op%stream, op%square)
            do k = 1, op%half
                op%even(:, :, k) = -c%a(:nv, :nv, 2*k - 2)
                a = -c%a(:nv, :nv, 2*k - 1)
                eye = 0
                do i = 1, nv
                    eye(i, i) = 1
                end do
                call dgetrf(nv, nv, a, nv, piv, info)
                if (info /= 0) return
                call dgetrs('N', nv, nv, a, nv, piv, eye, nv, info)
                op%resolvent(:, :, k) = eye
            end do
        end associate
        status = LINE_KINETIC_OK
    end subroutine line_operator_build

    !> line_solve with drops c%phi of the sheaths at which both walls take electrons in the
    !> ratio of ions(1:2) [1/(m^2 s)], so that no current flows along the line. The sources
    !> of c set the sum, and a common change of phi is one of n1.
    subroutine line_float(op, c, ions, res, status)
        type(line_operator_t), intent(in) :: op
        type(line_case_t), intent(inout) :: c
        real(dp), intent(in) :: ions(2)
        type(line_result_t), intent(out) :: res
        integer, intent(out) :: status
        real(dp) :: change, excess, last
        integer :: i
        last = 0; change = 0
        do i = 1, 30
            call line_solve(op, c, res, status)
            if (status /= LINE_KINETIC_OK) return
            if (.not. all(res%wall > 0)) exit
            excess = log(res%wall(1)/ions(1)*ions(2)/res%wall(2))/2
            if (abs(excess) < 1e-8_dp) return
            ! secant after the first step
            if (i > 1) change = -excess*change/(excess - last)
            if (i == 1) change = excess
            last = excess
            c%phi = c%phi + [change, -change]
        end do
        status = LINE_KINETIC_CURRENT
    end subroutine line_float

    subroutine line_solve(op, c, res, status)
        type(line_operator_t), intent(in) :: op
        type(line_case_t), intent(in) :: c
        type(line_result_t), intent(out) :: res
        integer, intent(out) :: status
        real(dp), allocatable :: diag(:, :, :), up(:, :, :), rhs(:, :, :), left(:, :), &
            right(:, :), weight(:), volume(:), drive(:), wall(:, :, :), e(:, :), o(:), &
            one(:), thermal(:), source(:), column(:), part(:, :), bend(:), small(:, :), amount(:, :)
        integer, allocatable :: piv(:)
        real(dp) :: scale, area, slope, factor
        integer :: ns, nb, nv, j, k, m, info, nrhs
        status = LINE_KINETIC_BAD_INPUT
        ns = size(c%s) - 1; nv = op%nv; nb = nv*op%half
        if (ns < 2 .or. any([size(c%b), size(c%n), size(c%t)] /= ns + 1)) return
        nrhs = merge(ns + 2, 1, c%closure)
        allocate (diag(nb, nb, 0:ns), up(nb, nb, ns), rhs(nb, nrhs, 0:ns), source=0.0_dp)
        allocate (left(nb, nb), right(nb, nb), weight(ns), volume(0:ns), drive(nb), o(nb), &
            one(nb), thermal(nb), source(nb), part(nb, nb), bend(ns), wall(nb, nb, 2), e(nb, 0:ns))
        allocate (piv(nb))
        one = 0; thermal = 0
        one(:nv) = 1; thermal(:nv) = op%x**2 - 1.5_dp
        volume = 0
        do m = 1, ns
            ! flux tube of the area 1/B
            area = 2/(c%b(m) + c%b(m + 1))
            weight(m) = area*(c%s(m + 1) - c%s(m))
            volume(m - 1) = volume(m - 1) + weight(m)/2
            volume(m) = volume(m) + weight(m)/2
            call streaming(m, left, right)
            part = resolved(m, nb, left)
            call add_coupled(weight(m), left, part, diag(:, :, m - 1))
            part = resolved(m, nb, right)
            call add_coupled(weight(m), right, part, diag(:, :, m))
            call add_coupled(weight(m), left, part, up(:, :, m))
            if (.not. c%closure) cycle
            call gradient(m, drive)
            o = reshape(resolved(m, 1, reshape(drive, [nb, 1])), [nb])
            rhs(:, 1, m - 1) = rhs(:, 1, m - 1) - weight(m)*matmul(transpose(left), o)
            rhs(:, 1, m) = rhs(:, 1, m) - weight(m)*matmul(transpose(right), o)
        end do
        source = 0
        do j = 0, ns
            scale = volume(j)*collisions(j + 1)
            do k = 1, op%half
                associate (r => (k - 1)*nv)
                    diag(r + 1:r + nv, r + 1:r + nv, j) = diag(r + 1:r + nv, r + 1:r + nv, j) + &
                        scale*op%even(:, :, k)
                end associate
            end do
            ! int phi F d^3v = n 4/sqrt(pi) int x^2 phi exp(-x^2) dx
            if (allocated(c%particles)) then
                source(:nv) = shell*op%number*c%particles(j + 1)*volume(j)
                rhs(:, 1, j) = rhs(:, 1, j) + source
            end if
            source(:nv) = shell*(op%square - 1.5_dp*op%number)*volume(j)/(1.5_dp*c%t(j + 1))
            if (allocated(c%heat)) rhs(:, 1, j) = rhs(:, 1, j) + source*c%heat(j + 1)
            if (c%closure) rhs(:, j + 2, j) = source
        end do
        do k = 1, 2
            j = merge(0, ns, k == 1)
            call wall_matrix(j + 1, max(c%phi(k), 0.0_dp), wall(:, :, k))
            diag(:, :, j) = diag(:, :, j) + wall(:, :, k)
            if (c%losses) rhs(:, 1, j) = rhs(:, 1, j) - matmul(wall(:, :, k), one)
            ! incoming F (1 + (x^2 - 2) dT/T) carries no change of the particle flux
            if (c%phi(k) < 0) rhs(:, 1, j) = rhs(:, 1, j) + &
                matmul(wall(:, :, k), (thermal - 0.5_dp*one)*c%wall_t(k))
        end do

        ! Elimination from the first node to the last and back.
        do j = 0, ns
            if (j > 0) then
                call add_coupled(-1.0_dp, up(:, :, j), left, diag(:, :, j))
                rhs(:, :, j) = rhs(:, :, j) - matmul(transpose(up(:, :, j)), rhs(:, :, j - 1))
            end if
            call dgetrf(nb, nb, diag(1, 1, j), nb, piv, info)
            if (info /= 0) then
                status = LINE_KINETIC_SINGULAR
                return
            end if
            call dgetrs('N', nb, nrhs, diag(1, 1, j), nb, piv, rhs(1, 1, j), nb, info)
            if (j == ns) exit
            left = up(:, :, j + 1)
            call dgetrs('N', nb, nb, diag(1, 1, j), nb, piv, left, nb, info)
            diag(:, :, j) = left
        end do
        do j = ns - 1, 0, -1
            rhs(:, :, j) = rhs(:, :, j) - matmul(diag(:, :, j), rhs(:, :, j + 1))
        end do

        allocate (res%n1(0:ns), res%t1(0:ns), res%heat(0:ns), res%flux(ns), &
            res%q(ns), source=0.0_dp)
        amount = reshape([1.0_dp], [1, 1])
        if (c%closure) then
            ! heat sources with which no node has a temperature of its own
            allocate (small(0:ns, 0:ns)); deallocate (piv, amount)
            allocate (piv(ns + 1), amount(0:ns, 1))
            do j = 0, ns
                amount(j, 1) = -temperature(rhs(:, 1, j))
                do k = 0, ns
                    small(j, k) = temperature(rhs(:, k + 2, j))
                end do
            end do
            call dgetrf(ns + 1, ns + 1, small, ns + 1, piv, info)
            if (info /= 0) then
                status = LINE_KINETIC_SINGULAR
                return
            end if
            call dgetrs('N', ns + 1, 1, small, ns + 1, piv, amount, ns + 1, info)
            res%heat = amount(:, 1)
        end if
        do j = 0, ns
            column = rhs(:, 1, j)
            if (c%closure) column = column + matmul(rhs(:, 2:, j), res%heat)
            e(:, j) = column
            res%n1(j) = shell*dot_product(op%number, column(:nv))
            res%t1(j) = temperature(column)
        end do
        do m = 1, ns
            call streaming(m, left, right)
            drive = 0
            if (c%closure) call gradient(m, drive)
            o = -reshape(resolved(m, 1, reshape(matmul(left, e(:, m - 1)) + matmul(right, e(:, m)) + &
                drive, [nb, 1])), [nb])
            factor = shell/3*(c%n(m) + c%n(m + 1))/2*thermal_speed(m)
            slope = (c%t(m) + c%t(m + 1))/2
            res%flux(m) = factor*sum(matmul(op%stream, o(:nv)))
            res%q(m) = factor*slope*dot_product(op%x**2 - 2.5_dp, matmul(op%stream, o(:nv)))
        end do
        do k = 1, 2
            j = merge(0, ns, k == 1)
            column = e(:, j)
            if (c%losses) column = column + one
            column = matmul(wall(:, :, k), column)*c%b(j + 1)
            res%wall(k) = sum(column(:nv))
            if (res%wall(k) > 0) res%gamma(k) = dot_product(op%x**2, column(:nv))/res%wall(k)
        end do
        status = LINE_KINETIC_OK
    contains

        !> n^2/T^(3/2) of a node over the reference of the operator.
        pure real(dp) function collisions(i) result(r)
            integer, intent(in) :: i
            r = (c%n(i)/op%species%n)**2*(op%species%t/c%t(i))**1.5_dp
        end function collisions

        pure real(dp) function thermal_speed(m1) result(v)
            integer, intent(in) :: m1
            v = sqrt((c%t(m1) + c%t(m1 + 1))/op%species%m)
        end function thermal_speed

        pure real(dp) function temperature(h) result(t1)
            real(dp), intent(in) :: h(:)
            t1 = shell*dot_product(op%square/1.5_dp - op%number, h(:nv))
        end function temperature

        !> v xi d_s h between two nodes, tested with the odd degrees, from the even part at the
        !> left and right node, at fixed energy and magnetic moment.
        subroutine streaming(m1, a, b)
            integer, intent(in) :: m1
            real(dp), intent(out) :: a(:, :), b(:, :)
            real(dp) :: ds, lnb, amplitude, advance, mirror
            integer :: i, k1, l, lt, r, q1
            a = 0; b = 0
            ds = c%s(m1 + 1) - c%s(m1)
            lnb = log(c%b(m1 + 1)/c%b(m1))/ds
            amplitude = shell/2*(c%n(m1) + c%n(m1 + 1))/2*thermal_speed(m1)
            do i = 1, op%half
                lt = 2*i - 1
                do k1 = i, min(i + 1, op%half)
                    l = 2*k1 - 2
                    ! int P_lt xi P_l and -int P_lt (1 - xi^2) P_l'/2 over the pitch
                    advance = 2.0_dp*max(l, lt)/((2*l + 1)*(2*lt + 1))
                    mirror = l*(l + 1)*merge(1, -1, lt > l)/real((2*l + 1)*(2*lt + 1), dp)
                    r = (i - 1)*nv; q1 = (k1 - 1)*nv
                    a(r + 1:r + nv, q1 + 1:q1 + nv) = &
                        amplitude*(lnb*mirror/2 - advance/ds)*op%stream
                    b(r + 1:r + nv, q1 + 1:q1 + nv) = &
                        amplitude*(lnb*mirror/2 + advance/ds)*op%stream
                end do
            end do
        end subroutine streaming

        !> v xi (x^2 - 5/2) d_s ln T.
        subroutine gradient(m1, d)
            integer, intent(in) :: m1
            real(dp), intent(out) :: d(:)
            d = 0
            d(:nv) = shell/2*(c%n(m1) + c%n(m1 + 1))/2*thermal_speed(m1)*2/3.0_dp* &
                log(c%t(m1 + 1)/c%t(m1))/(c%s(m1 + 1) - c%s(m1))* &
                matmul(op%stream, op%x**2 - 2.5_dp)
        end subroutine gradient

        !> c + scale a^T b, where a couples only neighbouring degrees
        subroutine add_coupled(scale1, a, b, c1)
            real(dp), intent(in) :: scale1, a(nb, nb), b(nb, nb)
            real(dp), intent(inout) :: c1(nb, nb)
            integer :: i, k1
            do i = 1, op%half
                do k1 = max(i - 1, 1), min(i + 1, op%half)
                    call dgemm('T', 'N', nv, nb, nv, scale1, a((k1 - 1)*nv + 1, (i - 1)*nv + 1), nb, &
                        b((k1 - 1)*nv + 1, 1), nb, 1.0_dp, c1((i - 1)*nv + 1, 1), nb)
                end do
            end do
        end subroutine add_coupled

        !> The inverse of the collisions of the odd degrees between two nodes.
        function resolved(m1, columns, a) result(r)
            integer, intent(in) :: m1, columns
            real(dp), intent(in) :: a(nb, columns)
            real(dp) :: r(nb, columns)
            integer :: i
            do i = 1, op%half
                associate (row => (i - 1)*nv + 1)
                    call dgemm('N', 'N', nv, columns, nv, 1.0_dp, op%resolvent(1, 1, i), nv, &
                        a(row, 1), nb, 0.0_dp, r(row, 1), nb)
                end associate
            end do
            r = r*2/(collisions(m1) + collisions(m1 + 1))
        end function resolved

        !> Flux through the wall: 2 int over xi > sqrt(phi)/x of x^3 xi g h exp(-x^2).
        subroutine wall_matrix(i, phi, w)
            integer, intent(in) :: i
            real(dp), intent(in) :: phi
            real(dp), intent(out) :: w(:, :)
            real(dp) :: node(max(24, 2*op%half)), gauss(max(24, 2*op%half)), phi_x(op%grid%order), unused(op%grid%order), &
                xq, wq, pitch(op%half, op%half), cuts(3), p(0:2*op%half), xi, low, factor
            integer :: nx, el, q1, k1, k2, first, l, piece, i1, i2
            ! exact for xi times a product of two Legendre polynomials
            nx = size(node)
            call gauss_legendre(nx, node, gauss)
            w = 0
            factor = shell/2*c%n(i)*sqrt(2*c%t(i)/op%species%m)/c%b(i)
            do el = 1, op%grid%nelem + 1
                ! the last one is the tail, where the last element continues
                low = op%grid%edges(el - 1)
                xi = op%grid%edges(op%grid%nelem) + 6
                if (el <= op%grid%nelem) xi = op%grid%edges(el)
                cuts = [low, min(max(sqrt(phi), low), xi), xi]
                do piece = 1, 2
                    if (cuts(piece + 1) <= sqrt(phi) .or. .not. cuts(piece + 1) > cuts(piece)) cycle
                    do q1 = 1, nx
                        xq = (cuts(piece) + cuts(piece + 1) + &
                            node(q1)*(cuts(piece + 1) - cuts(piece)))/2
                        wq = gauss(q1)*(cuts(piece + 1) - cuts(piece))/2*xq**3*exp(-xq**2)*factor
                        low = min(sqrt(phi)/xq, 1.0_dp)
                        pitch = 0
                        do k1 = 1, nx
                            xi = (1 + low + node(k1)*(1 - low))/2
                            p(0) = 1; p(1) = xi
                            do l = 2, 2*op%half
                                p(l) = ((2*l - 1)*xi*p(l - 1) - (l - 1)*p(l - 2))/l
                            end do
                            do k2 = 1, op%half
                                pitch(:, k2) = pitch(:, k2) + gauss(k1)*(1 - low)*xi* &
                                    p(0:2*op%half - 2:2)*p(2*k2 - 2)
                            end do
                        end do
                        call collop_basis(op%grid, xq, first, phi_x, unused)
                        do k2 = 1, op%half
                            do k1 = 1, op%half
                                do i2 = 1, op%grid%order
                                    do i1 = 1, op%grid%order
                                        associate (a => w((k1 - 1)*nv + first + i1 - 1, &
                                                (k2 - 1)*nv + first + i2 - 1))
                                            a = a + wq*pitch(k1, k2)*phi_x(i1)*phi_x(i2)
                                        end associate
                                    end do
                                end do
                            end do
                        end do
                    end do
                end do
            end do
        end subroutine wall_matrix
    end subroutine line_solve
end module milca_edge_line_kinetic
