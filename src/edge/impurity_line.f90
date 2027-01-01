!> Steady distribution of the charge states of a trace impurity along a field line
!> (docs/edge-impurities.md, Continuum solution), without random numbers: the same kinetic
!> equation as the fluid force model of milca_edge_impurity_mc,
!>   v d_z f_k + d_v[(v_eq - v)/tau f_k - T_i/(m tau) d_v f_k] = sources and charge changes,
!> v along b. Continuous Gauss-Lobatto elements in v with an edge at v = 0, discontinuous
!> Gauss elements in z with the upwind flux, so that outflow and source agree to rounding.
!> Elements in z end where the background has kinks.
module milca_edge_impurity_line
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_legendre
    use milca_species, only: qe => elementary_charge_si
    use milca_edge_impurity_background, only: imp_background_t, imp_state_t, &
        imp_background_eval, amu_si
    use milca_edge_impurity_leaves, only: impurity_force_coefficients, &
        impurity_collision_times, impurity_fluid_force
    use milca_edge_impurity_mc, only: imp_rates_t, imp_rate_eval, END_REFLECT
    implicit none
    private
    public :: impurity_line_t, impurity_line_solve

    integer, parameter, public :: IMP_LINE_OK = 0, IMP_LINE_BAD_INPUT = 1, IMP_LINE_SINGULAR = 2
    real(dp), parameter :: pi = acos(-1.0_dp)

    !> Moments per charge state at the nodes z [m] with the weights w [m].
    type :: impurity_line_t
        real(dp), allocatable :: z(:), w(:)
        !> density [1/m^3], flux along b [1/(m^2 s)], temperature along b [eV] (node, charge)
        real(dp), allocatable :: density(:, :), flux(:, :), temperature(:, :)
        !> particles [1/(m^2 s)] and energy along b [W/m^2] into the low and high end
        real(dp), allocatable :: wall(:, :), power(:, :)
        real(dp) :: balance = 0 !< outflow over source - 1
    end type

    interface
        subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
            import :: dp
            integer, intent(in) :: n, nrhs, lda, ldb
            real(dp), intent(inout) :: a(lda, *), b(ldb, *)
            integer, intent(out) :: ipiv(*), info
        end subroutine dgesv
    end interface
contains

    !> Ions of the charges 1..charges (masses m_z, background m_i [u]) born with the charge
    !> born at rate_s [1/(m^2 s)], uniform in source(1) < z < source(2), Maxwellian at source_t
    !> [eV]. z_edges: elements of the line with z_order nodes each. v_edges >= 0, from 0:
    !> elements of |v| over sqrt(T_max/m), of degree v_order. ends: END_TARGET or END_OPEN
    !> absorbs, END_REFLECT returns.
    subroutine impurity_line_solve(bg, charges, born, m_z, m_i, lnlambda, rates, rate_s, source, &
            source_t, ends, z_edges, z_order, v_edges, v_order, res, status)
        type(imp_background_t), intent(in) :: bg
        integer, intent(in) :: charges, born, ends(2), z_order, v_order
        real(dp), intent(in) :: m_z, m_i, lnlambda, rate_s, source(2), source_t, z_edges(0:), &
            v_edges(0:)
        type(imp_rates_t), intent(in) :: rates
        type(impurity_line_t), intent(out) :: res
        integer, intent(out) :: status
        real(dp), allocatable :: v(:), mass(:, :), up(:, :), down(:, :), g0(:, :), g1(:, :), &
            stiff(:, :), moment(:, :), birth(:), xg(:), wg(:), left(:), right(:), dz(:, :), &
            a(:, :), b(:, :), coupling(:, :, :), sol(:, :), trace(:), block(:, :)
        integer, allocatable :: piv(:)
        type(imp_state_t) :: st
        real(dp) :: vth, h, tau, tau_par, tau_t, mu, alpha, beta, other, v_eq, s_rate, a_rate, &
            share, total, jac
        integer :: ne, nv, nk, n, m, e, i, j, k, info, oor(2), row, col
        status = IMP_LINE_BAD_INPUT
        ne = ubound(z_edges, 1); nk = charges
        if (ne < 1 .or. nk < 1 .or. born < 1 .or. born > nk .or. z_order < 1 .or. v_order < 1) return
        if (.not. (rate_s > 0 .and. source(2) > source(1) .and. source_t > 0)) return
        if (abs(v_edges(0)) > 0 .or. any(z_edges(1:) <= z_edges(:ne - 1))) return
        allocate (xg(z_order), wg(z_order), left(z_order), right(z_order), dz(z_order, z_order))
        call gauss_legendre(z_order, xg, wg)
        call lagrange(xg, [-1.0_dp], left); call lagrange(xg, [1.0_dp], right)
        call lagrange_slope(xg, dz)
        vth = 0
        do e = 1, ne
            do i = 1, z_order
                call imp_background_eval(bg, place(e, i), st)
                vth = max(vth, sqrt(st%ti*qe/(m_z*amu_si)))
            end do
        end do
        vth = max(vth, sqrt(source_t*qe/(m_z*amu_si)))
        call velocity_matrices()
        nv = size(v); n = nv*nk; m = n*z_order
        allocate (a(m, m), b(m, n + 1), coupling(m, n, ne), sol(m, ne), piv(m), block(nv, nv), trace(n))
        allocate (res%z(ne*z_order), res%w(ne*z_order), res%density(ne*z_order, nk), &
            res%flux(ne*z_order, nk), res%temperature(ne*z_order, nk), res%wall(2, nk), &
            res%power(2, nk))
        total = 0
        ! Elimination from the low end: x_e = sol_e - coupling_e (trace of x_(e+1) at its low edge)
        do e = 1, ne
            h = z_edges(e) - z_edges(e - 1)
            a = 0; b = 0
            do i = 1, z_order
                jac = wg(i)*h/2
                res%z((e - 1)*z_order + i) = place(e, i); res%w((e - 1)*z_order + i) = jac
                call imp_background_eval(bg, place(e, i), st)
                do k = 1, nk
                    call impurity_collision_times(m_z, m_i, st%ti, st%ti, st%n, real(k, dp), lnlambda, &
                        tau, tau_par, tau_t)
                    call impurity_force_coefficients(real(k, dp), m_z, m_i, mu, alpha, beta)
                    call impurity_fluid_force(real(k, dp), alpha, beta, qe, st%e_b, st%dte, st%dti, &
                        st%v_b, tau, m_z*amu_si, other, v_eq)
                    call imp_rate_eval(rates, k, nk, st, s_rate, a_rate, oor)
                    if (any(oor /= 0)) return
                    ! the chain is closed, as atoms and higher charges are not followed
                    if (k == 1) a_rate = 0
                    block = jac*((s_rate + a_rate)*mass - v_eq/tau*g0 + g1/tau &
                        + st%ti*qe/(m_z*amu_si*tau)*stiff)
                    call add(i, k, i, k, block)
                    if (k < nk) call add(i, k + 1, i, k, -jac*s_rate*mass)
                    if (k > 1) call add(i, k - 1, i, k, -jac*a_rate*mass)
                    do j = 1, z_order
                        call add(i, k, j, k, -wg(j)*dz(j, i)*(up + down) + right(i)*right(j)*up &
                            - left(i)*left(j)*down)
                        if (e == ne .and. ends(2) == END_REFLECT) &
                            call add(i, k, j, k, right(i)*right(j)*down(:, nv:1:-1))
                        if (e == 1 .and. ends(1) == END_REFLECT) &
                            call add(i, k, j, k, -left(i)*left(j)*up(:, nv:1:-1))
                    end do
                end do
                share = merge(1.0_dp, 0.0_dp, place(e, i) > source(1) .and. place(e, i) < source(2))
                row = ((i - 1)*nk + born - 1)*nv
                b(row + 1:row + nv, n + 1) = jac*share*rate_s/(source(2) - source(1))*birth
                total = total + jac*share*rate_s/(source(2) - source(1))*sum(birth)
            end do
            do i = 1, z_order
                do k = 1, nk
                    row = ((i - 1)*nk + k - 1)*nv; col = (k - 1)*nv
                    if (e < ne) b(row + 1:row + nv, col + 1:col + nv) = right(i)*down
                end do
            end do
            if (e > 1) then
                ! inflow right-going from the element before: its trace is sol - coupling y
                do k = 1, nk
                    call inflow(e, k)
                end do
            end if
            call dgesv(m, n + 1, a, m, piv, b, m, info)
            if (info /= 0) then
                status = IMP_LINE_SINGULAR
                return
            end if
            coupling(:, :, e) = b(:, :n); sol(:, e) = b(:, n + 1)
        end do
        do e = ne - 1, 1, -1
            call edge_trace(sol(:, e + 1), left, trace)
            sol(:, e) = sol(:, e) - matmul(coupling(:, :, e), trace)
        end do
        call collect()
        status = IMP_LINE_OK
    contains
        real(dp) function place(e, i)
            integer, intent(in) :: e, i
            place = z_edges(e - 1) + (xg(i) + 1)/2*(z_edges(e) - z_edges(e - 1))
        end function place

        !> Block of the equation of node i and charge k for the unknowns of node j and charge l.
        subroutine add(i, k, j, l, mat)
            integer, intent(in) :: i, k, j, l
            real(dp), intent(in) :: mat(:, :)
            integer :: r, c
            r = ((i - 1)*nk + k - 1)*nv; c = ((j - 1)*nk + l - 1)*nv
            a(r + 1:r + nv, c + 1:c + nv) = a(r + 1:r + nv, c + 1:c + nv) + mat
        end subroutine add

        subroutine edge_trace(x, phi, t)
            real(dp), intent(in) :: x(:), phi(:)
            real(dp), intent(out) :: t(:)
            integer :: i
            t = 0
            do i = 1, z_order
                t = t + phi(i)*x((i - 1)*n + 1:i*n)
            end do
        end subroutine edge_trace

        !> -left(i) up (right trace of element e - 1), which depends on the left trace of e.
        subroutine inflow(e, k)
            integer, intent(in) :: e, k
            real(dp) :: t(n), c(nv, n)
            integer :: i, j, r, q
            call edge_trace(sol(:, e - 1), right, t)
            c = 0
            do i = 1, z_order
                r = ((i - 1)*nk + k - 1)*nv
                c = c + right(i)*coupling(r + 1:r + nv, :, e - 1)
            end do
            c = matmul(up, c)
            do i = 1, z_order
                r = ((i - 1)*nk + k - 1)*nv
                b(r + 1:r + nv, n + 1) = b(r + 1:r + nv, n + 1) &
                    + left(i)*matmul(up, t((k - 1)*nv + 1:k*nv))
                do j = 1, z_order
                    q = (j - 1)*n
                    a(r + 1:r + nv, q + 1:q + n) = a(r + 1:r + nv, q + 1:q + n) + left(i)*left(j)*c
                end do
            end do
        end subroutine inflow

        subroutine velocity_matrices()
            real(dp), allocatable :: edges(:), node(:), xq(:), wq(:), phi(:), slope(:)
            real(dp) :: x, w, half, d
            integer :: el, nel, q, i, j, r, c
            nel = ubound(v_edges, 1)
            allocate (edges(-nel:nel), node(0:v_order), xq(v_order + 2), wq(v_order + 2), &
                phi(0:v_order), slope(0:v_order))
            edges(0:) = v_edges*vth; edges(-nel:0) = -v_edges(nel:0:-1)*vth
            do i = 0, v_order ! Chebyshev-Lobatto nodes, the integrals below are exact
                node(i) = -cos(pi*i/v_order)
            end do
            call gauss_legendre(v_order + 2, xq, wq)
            r = 2*nel*v_order + 1
            allocate (v(r), mass(r, r), up(r, r), down(r, r), g0(r, r), g1(r, r), stiff(r, r), &
                moment(r, 0:4), birth(r), source=0.0_dp)
            do el = -nel, nel - 1
                half = (edges(el + 1) - edges(el))/2
                c = (el + nel)*v_order + 1
                v(c:c + v_order) = edges(el) + (node + 1)*half
                do q = 1, size(xq)
                    call lagrange(node, xq(q:q), phi); call lagrange_slope_at(node, xq(q), slope)
                    x = edges(el) + (xq(q) + 1)*half; w = wq(q)*half
                    slope = slope/half
                    do j = 0, v_order
                        do i = 0, v_order
                            d = w*phi(i)*phi(j)
                            mass(c + i, c + j) = mass(c + i, c + j) + d
                            if (el >= 0) up(c + i, c + j) = up(c + i, c + j) + d*x
                            if (el < 0) down(c + i, c + j) = down(c + i, c + j) + d*x
                            g0(c + i, c + j) = g0(c + i, c + j) + w*slope(i)*phi(j)
                            g1(c + i, c + j) = g1(c + i, c + j) + w*slope(i)*x*phi(j)
                            stiff(c + i, c + j) = stiff(c + i, c + j) + w*slope(i)*slope(j)
                        end do
                        moment(c + j, :) = moment(c + j, :) + w*phi(j)*[1.0_dp, x, x*x, &
                            max(x, 0.0_dp)**3, max(-x, 0.0_dp)**3]
                    end do
                end do
                ! the source is integrated on its own, finer rule
                call gauss_birth(edges(el), half, node, birth(c:c + v_order))
            end do
        end subroutine velocity_matrices

        subroutine gauss_birth(low, half, node, b)
            real(dp), intent(in) :: low, half, node(0:)
            real(dp), intent(inout) :: b(0:)
            real(dp) :: xq(32), wq(32), phi(0:ubound(node, 1)), vs, x
            integer :: q
            vs = sqrt(source_t*qe/(m_z*amu_si))
            call gauss_legendre(32, xq, wq)
            do q = 1, 32
                call lagrange(node, xq(q:q), phi)
                x = (low + (xq(q) + 1)*half)/vs
                b = b + wq(q)*half*phi*exp(-x*x/2)/(sqrt(2*pi)*vs)
            end do
        end subroutine gauss_birth

        subroutine collect()
            real(dp) :: f(nv), t(n), x(0:2)
            integer :: e, i, k, r
            res%temperature = 0
            do e = 1, ne
                do i = 1, z_order
                    do k = 1, nk
                        r = ((i - 1)*nk + k - 1)*nv
                        f = sol(r + 1:r + nv, e)
                        x = [dot_product(moment(:, 0), f), dot_product(moment(:, 1), f), &
                            dot_product(moment(:, 2), f)]
                        r = (e - 1)*z_order + i
                        res%density(r, k) = x(0); res%flux(r, k) = x(1)
                        if (x(0) > 0) res%temperature(r, k) = m_z*amu_si/qe*(x(2)/x(0) - (x(1)/x(0))**2)
                    end do
                end do
            end do
            res%wall = 0; res%power = 0
            if (ends(1) /= END_REFLECT) then
                call edge_trace(sol(:, 1), left, t)
                do k = 1, nk
                    f = t((k - 1)*nv + 1:k*nv)
                    res%wall(1, k) = -sum(matmul(down, f))
                    res%power(1, k) = m_z*amu_si/2*dot_product(moment(:, 4), f)
                end do
            end if
            if (ends(2) /= END_REFLECT) then
                call edge_trace(sol(:, ne), right, t)
                do k = 1, nk
                    f = t((k - 1)*nv + 1:k*nv)
                    res%wall(2, k) = sum(matmul(up, f))
                    res%power(2, k) = m_z*amu_si/2*dot_product(moment(:, 3), f)
                end do
            end if
            res%balance = sum(res%wall)/total - 1
        end subroutine collect
    end subroutine impurity_line_solve

    !> Lagrange polynomials of the nodes at x(1).
    subroutine lagrange(node, x, phi)
        real(dp), intent(in) :: node(:), x(:)
        real(dp), intent(out) :: phi(:)
        integer :: i, j
        phi = 1
        do i = 1, size(node)
            do j = 1, size(node)
                if (j /= i) phi(i) = phi(i)*(x(1) - node(j))/(node(i) - node(j))
            end do
        end do
    end subroutine lagrange

    !> d(j, i): slope of polynomial i at node j.
    subroutine lagrange_slope(node, d)
        real(dp), intent(in) :: node(:)
        real(dp), intent(out) :: d(:, :)
        integer :: j
        do j = 1, size(node)
            call lagrange_slope_at(node, node(j), d(j, :))
        end do
    end subroutine lagrange_slope

    subroutine lagrange_slope_at(node, x, s)
        real(dp), intent(in) :: node(:), x
        real(dp), intent(out) :: s(:)
        real(dp) :: p
        integer :: i, j, k
        s = 0
        do i = 1, size(node)
            do k = 1, size(node)
                if (k == i) cycle
                p = 1/(node(i) - node(k))
                do j = 1, size(node)
                    if (j /= i .and. j /= k) p = p*(x - node(j))/(node(i) - node(j))
                end do
                s(i) = s(i) + p
            end do
        end do
    end subroutine lagrange_slope_at
end module milca_edge_impurity_line
