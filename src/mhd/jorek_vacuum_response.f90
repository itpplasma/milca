module milca_jorek_vacuum
    ! Vacuum response of JOREK's free-boundary interface and the response file
    ! JOREK reads (docs/jorek-vacuum-response.md).
    !
    ! Boundary. JOREK's interface Gamma is a chain of cubic boundary elements
    ! (boundary.txt). On element e with parameter s in [0, 1]
    !     Psi(s) = sum_{v,d} Psi_{b(v),d} size(v,d) H_{v,d}(s)
    ! with the node values Psi_{b,d} (d = 1 value, d = 2 derivative) and the
    ! same expansion for (R, Z). b_k denotes these global boundary functions.
    !
    ! Response for n >= 1. B_n = d_l Psi/R, so the conormal flux of the
    ! exterior problem L_n u = -div(R grad u) + n^2 u/R = 0 is t = R d_n u =
    ! d_l Psi (n out of the plasma, l the arc length along s). Then
    ! grad Psi . n/R = -d_l u on Gamma, whatever the orientations, and its
    ! L2(dl) projection onto the b_k is
    !     c = G^{-1} F^T u,  G_kj = int b_k b_j dl,  F_ij = int phi_i d_s b_j ds,
    ! where phi_i is the P2 trace basis of the boundary-element curve (panels
    ! on the cubic Gamma, ppe per element). The exterior trace is u = -S_n^{-1} F
    ! (FortFEM's symmetric Steklov-Poincare map). An ideal wall Gamma_w adds
    ! d_n u = 0 on Gamma_w. The annulus Neumann problem is the direct
    ! system tested with the discontinuous flux basis psi (least squares),
    !     (M/2 - K_gg) u_g + K_gw u_w = -V_gg t_g + V_gw t_w
    !     -K_wg u_g + (M/2 + K_ww) u_w = -V_wg t_g + V_ww t_w,
    ! from Green's representation in the annulus (normals of FortFEM's
    ! counter-clockwise curves). FortFEM's single-curve operators give the
    ! self blocks. The cross blocks have smooth kernels and use Gauss rules on
    ! subdivided panels, because FortFEM assembles one curve at a time.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortfem_axisymmetric_gs_boundary_operators_2d, only: gs_bem_curve_t, &
        gs_bem_operators_t, gs_bem_curve_from_nodes, gs_bem_panel_point, &
        gs_bem_trace_node_index, p2_basis, flux_basis
    use fortfem_toroidal_mode_boundary_operators_2d, only: tm_bem_assemble, &
        tm_bem_steklov_symmetric
    use fortfem_toroidal_mode_kernel, only: tm_green_gradient
    use fortnum_quadrature, only: gauss_legendre
    implicit none
    private

    public :: jorek_boundary_t, jorek_boundary_read, jorek_boundary_point
    public :: jorek_basis, jorek_response_n, jorek_response, jorek_response_write
    public :: jorek_annulus_neumann

    real(dp), parameter :: pi = 3.14159265358979323846264338327950288_dp
    integer, parameter :: ng = 8
    ! Degree of the discontinuous flux basis of the annulus system. Degree 1
    ! pairs singularly with the P2 traces (the continuous piecewise Legendre
    ! P2 is orthogonal to it), so degree 2 is used with least squares.
    integer, parameter, public :: jorek_flux_degree = 2
    integer, parameter :: file_version = 6

    type :: jorek_boundary_t
        integer :: nel = 0, nnode = 0
        integer, allocatable :: vertex(:, :)       ! (2, nel) boundary node per element end
        real(dp), allocatable :: x(:, :, :)        ! (2, 2, nel) (R, Z) of the ends
        real(dp), allocatable :: dx(:, :, :)       ! (2, 2, nel) derivative vectors
        real(dp), allocatable :: size(:, :, :)     ! (2, 2, nel) (end, dof)
    end type jorek_boundary_t

    interface
        subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
            import :: dp
            integer, intent(in) :: n, nrhs, lda, ldb
            real(dp), intent(inout) :: a(lda, *), b(ldb, *)
            integer, intent(out) :: ipiv(*), info
        end subroutine dgesv
        subroutine dgels(trans, m, n, nrhs, a, lda, b, ldb, work, lwork, info)
            import :: dp
            character(len=1), intent(in) :: trans
            integer, intent(in) :: m, n, nrhs, lda, ldb, lwork
            real(dp), intent(inout) :: a(lda, *), b(ldb, *)
            real(dp), intent(out) :: work(*)
            integer, intent(out) :: info
        end subroutine dgels
    end interface

contains

    pure subroutine jorek_basis(s, h, hs)
        ! Cubic 1D basis H_{v,d}(s) of JOREK's boundary elements and d/ds.
        real(dp), intent(in) :: s
        real(dp), intent(out) :: h(2, 2), hs(2, 2)
        h(1, 1) = (1 - s)**2*(1 + 2*s)
        h(1, 2) = 3*s*(1 - s)**2
        h(2, 1) = s**2*(3 - 2*s)
        h(2, 2) = 3*s**2*(1 - s)
        hs(1, 1) = 6*s*(s - 1)
        hs(1, 2) = 3*(1 - s)*(1 - 3*s)
        hs(2, 1) = 6*s*(1 - s)
        hs(2, 2) = 3*s*(2 - 3*s)
    end subroutine jorek_basis

    pure subroutine jorek_boundary_point(bnd, e, s, x, xs)
        type(jorek_boundary_t), intent(in) :: bnd
        integer, intent(in) :: e
        real(dp), intent(in) :: s
        real(dp), intent(out) :: x(2), xs(2)
        real(dp) :: h(2, 2), hs(2, 2)
        integer :: v
        call jorek_basis(s, h, hs)
        x = 0
        xs = 0
        do v = 1, 2
            x = x + bnd%x(:, v, e)*bnd%size(v, 1, e)*h(v, 1) &
                + bnd%dx(:, v, e)*bnd%size(v, 2, e)*h(v, 2)
            xs = xs + bnd%x(:, v, e)*bnd%size(v, 1, e)*hs(v, 1) &
                + bnd%dx(:, v, e)*bnd%size(v, 2, e)*hs(v, 2)
        end do
    end subroutine jorek_boundary_point

    subroutine jorek_boundary_read(path, bnd, status)
        ! boundary.txt of JOREK's export_boundary (version 2, axisymmetric grid).
        character(len=*), intent(in) :: path
        type(jorek_boundary_t), intent(out) :: bnd
        integer, intent(out) :: status
        integer :: u, ios, nel, nnode, ncoord, nperiod, version, e, i, idx(3), ndof
        real(dp) :: r(12)
        status = 1
        open (newunit=u, file=path, status='old', action='read', iostat=ios)
        if (ios /= 0) return
        read (u, *, iostat=ios) nel, nnode, ncoord, nperiod, version
        if (ios /= 0 .or. version /= 2 .or. ncoord /= 1 .or. nel < 4) then
            close (u)
            return
        end if
        bnd%nel = nel
        bnd%nnode = nnode
        allocate (bnd%vertex(2, nel), bnd%x(2, 2, nel), bnd%dx(2, 2, nel), &
            bnd%size(2, 2, nel))
        do e = 1, nel
            read (u, *, iostat=ios) idx, r
            if (ios /= 0 .or. idx(1) /= e) then
                close (u)
                return
            end if
            bnd%vertex(:, e) = idx(2:3)
            bnd%x(:, 1, e) = r(1:2)
            bnd%dx(:, 1, e) = r(3:4)
            bnd%size(1, :, e) = r(5:6)
            bnd%x(:, 2, e) = r(7:8)
            bnd%dx(:, 2, e) = r(9:10)
            bnd%size(2, :, e) = r(11:12)
        end do
        do i = 1, nnode
            read (u, *, iostat=ios) idx, ndof
            if (ios /= 0 .or. idx(1) /= i .or. idx(2) /= 2*i - 1 .or. &
                idx(3) /= 2*i .or. ndof /= 2) then
                close (u)
                return
            end if
        end do
        close (u)
        status = chain_status(bnd)
    end subroutine jorek_boundary_read

    integer function chain_status(bnd) result(status)
        ! The elements must form one closed chain through all boundary nodes.
        type(jorek_boundary_t), intent(in) :: bnd
        integer :: e
        status = 1
        if (any(bnd%vertex < 1) .or. any(bnd%vertex > bnd%nnode)) return
        if (bnd%nnode /= bnd%nel) return
        do e = 1, bnd%nel
            if (bnd%vertex(2, e) /= bnd%vertex(1, mod(e, bnd%nel) + 1)) return
        end do
        status = 0
    end function chain_status

    subroutine boundary_curve(bnd, ppe, curve, reversed, status)
        ! P2 panels with their nodes on Gamma, ppe per element, counter-clockwise.
        type(jorek_boundary_t), intent(in) :: bnd
        integer, intent(in) :: ppe
        type(gs_bem_curve_t), intent(out) :: curve
        logical, intent(out) :: reversed
        integer, intent(out) :: status
        real(dp), allocatable :: nodes(:, :)
        real(dp) :: xs(2), area
        integer :: e, q, k, np
        np = bnd%nel*ppe
        allocate (nodes(2, 2*np))
        do e = 1, bnd%nel
            do q = 1, ppe
                k = 2*((e - 1)*ppe + q) - 1
                call jorek_boundary_point(bnd, e, (q - 1.0_dp)/ppe, nodes(:, k), xs)
                call jorek_boundary_point(bnd, e, (q - 0.5_dp)/ppe, nodes(:, k + 1), xs)
            end do
        end do
        area = 0
        do k = 1, 2*np
            q = mod(k, 2*np) + 1
            area = area + nodes(1, k)*nodes(2, q) - nodes(1, q)*nodes(2, k)
        end do
        reversed = area < 0
        if (reversed) nodes = nodes(:, [1, (k, k=2*np, 2, -1)])
        call gs_bem_curve_from_nodes(nodes, curve, status)
    end subroutine boundary_curve

    pure subroutine panel_of(np, reversed, ip, xi, p, xc)
        ! Curve panel p and its parameter xc for chain panel ip at xi.
        integer, intent(in) :: np, ip
        logical, intent(in) :: reversed
        real(dp), intent(in) :: xi
        integer, intent(out) :: p
        real(dp), intent(out) :: xc
        p = ip
        xc = xi
        if (reversed) then
            p = np + 1 - ip
            xc = 1 - xi
        end if
    end subroutine panel_of


    subroutine boundary_matrices(bnd, ppe, curve, reversed, g, f, ff, mf)
        ! G_kj = int b_k b_j dl, F_ij = int phi_i d_s b_j ds and, for the
        ! flux basis psi, ff_ij = int psi_i d_s b_j ds and the flux mass
        ! mf_ij = int psi_i psi_j dl.
        type(jorek_boundary_t), intent(in) :: bnd
        integer, intent(in) :: ppe
        type(gs_bem_curve_t), intent(in) :: curve
        logical, intent(in) :: reversed
        real(dp), intent(out) :: g(:, :), f(:, :), ff(:, :), mf(:, :)
        real(dp) :: xg(ng), wg(ng), h(2, 2), hs(2, 2), x(2), xs(2), xp(2), tau(2)
        real(dp) :: s, xc, w, psi(3), dpsi(3), phi(jorek_flux_degree + 1), speed
        real(dp) :: bv(4), bs(4)
        integer :: e, q, i, k, p, idx(4), tr(3), fl(jorek_flux_degree + 1)
        call unit_gauss(ng, xg, wg)
        g = 0
        f = 0
        ff = 0
        mf = 0
        do e = 1, bnd%nel
            idx = [2*bnd%vertex(1, e) - 1, 2*bnd%vertex(1, e), &
                2*bnd%vertex(2, e) - 1, 2*bnd%vertex(2, e)]
            do q = 1, ppe
                do i = 1, ng
                    s = (q - 1 + xg(i))/ppe
                    w = wg(i)/ppe
                    call jorek_basis(s, h, hs)
                    bv = [bnd%size(1, 1, e)*h(1, 1), bnd%size(1, 2, e)*h(1, 2), &
                        bnd%size(2, 1, e)*h(2, 1), bnd%size(2, 2, e)*h(2, 2)]
                    bs = [bnd%size(1, 1, e)*hs(1, 1), bnd%size(1, 2, e)*hs(1, 2), &
                        bnd%size(2, 1, e)*hs(2, 1), bnd%size(2, 2, e)*hs(2, 2)]
                    call jorek_boundary_point(bnd, e, s, x, xs)
                    g(idx, idx) = g(idx, idx) + w*norm2(xs)*outer(bv, bv)
                    call panel_of(curve%n_panels, reversed, (e - 1)*ppe + q, xg(i), &
                        p, xc)
                    call p2_basis(xc, psi, dpsi)
                    do k = 1, 3
                        tr(k) = gs_bem_trace_node_index(curve, p, k)
                    end do
                    f(tr, idx) = f(tr, idx) + w*outer(psi, bs)
                    call flux_basis(jorek_flux_degree, xc, phi)
                    fl = [((p - 1)*(jorek_flux_degree + 1) + k, k=1, jorek_flux_degree + 1)]
                    ff(fl, idx) = ff(fl, idx) + w*outer(phi, bs)
                    call gs_bem_panel_point(curve, p, xc, xp, tau, speed)
                    mf(fl, fl) = mf(fl, fl) + wg(i)*speed*outer(phi, phi)
                end do
            end do
        end do
    end subroutine boundary_matrices

    pure function outer(a, b) result(c)
        real(dp), intent(in) :: a(:), b(:)
        real(dp) :: c(size(a), size(b))
        c = spread(a, 2, size(b))*spread(b, 1, size(a))
    end function outer

    subroutine unit_gauss(n, x, w)
        integer, intent(in) :: n
        real(dp), intent(out) :: x(n), w(n)
        call gauss_legendre(n, x, w)
        x = 0.5_dp*(x + 1)
        w = 0.5_dp*w
    end subroutine unit_gauss

    subroutine solve(a, b, status)
        ! b <- a^{-1} b
        real(dp), intent(in) :: a(:, :)
        real(dp), intent(inout) :: b(:, :)
        integer, intent(out) :: status
        real(dp), allocatable :: lu(:, :)
        integer, allocatable :: ipiv(:)
        integer :: n
        n = size(a, 1)
        lu = a
        allocate (ipiv(n))
        call dgesv(n, size(b, 2), lu, n, ipiv, b, n, status)
    end subroutine solve

    subroutine jorek_response_n(bnd, n, ppe, m, status, wall)
        ! m (2 nnode x 2 nnode) maps the node values Psi_{b,d} of harmonic n
        ! to the coefficients of grad Psi . n/R in the b_k (JOREK units, no 2 pi).
        ! wall: P2 nodes (2, 2 np_w) of a counter-clockwise ideal wall.
        type(jorek_boundary_t), intent(in) :: bnd
        integer, intent(in) :: n, ppe
        real(dp), allocatable, intent(out) :: m(:, :)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: wall(:, :)
        type(gs_bem_curve_t) :: curve, cwall
        type(gs_bem_operators_t) :: ops
        real(dp), allocatable :: g(:, :), f(:, :), ff(:, :), mf(:, :), s(:, :), u(:, :)
        real(dp), allocatable :: uw(:, :), tw(:, :)
        logical :: reversed
        integer :: nb, nx, ny
        status = 1
        if (n < 1 .or. ppe < 1) return
        if (chain_status(bnd) /= 0) return
        call boundary_curve(bnd, ppe, curve, reversed, status)
        if (status /= 0) return
        nb = 2*bnd%nnode
        nx = 2*curve%n_panels
        ny = (jorek_flux_degree + 1)*curve%n_panels
        allocate (g(nb, nb), f(nx, nb), ff(ny, nb), mf(ny, ny))
        call boundary_matrices(bnd, ppe, curve, reversed, g, f, ff, mf)
        if (present(wall)) then
            call gs_bem_curve_from_nodes(wall, cwall, status)
            if (status /= 0) return
            call solve(mf, ff, status)
            if (status /= 0) return
            allocate (tw((jorek_flux_degree + 1)*cwall%n_panels, nb))
            tw = 0
            call jorek_annulus_neumann(curve, cwall, n, ff, tw, u, uw, status)
        else
            call tm_bem_assemble(curve, n, 2, ops, status)
            if (status /= 0) return
            call tm_bem_steklov_symmetric(ops, s, status)
            if (status /= 0) return
            u = -f
            call solve(s, u, status)
        end if
        if (status /= 0) return
        m = matmul(transpose(f), u)
        call solve(g, m, status)
    end subroutine jorek_response_n

    subroutine jorek_annulus_neumann(cg, cw, n, tg, tw, ug, uw, status)
        ! Traces ug, uw of L_n u = 0 between cg and the enclosing curve cw for
        ! the conormal fluxes R d_n u (normals of the counter-clockwise curves)
        ! tg on cg and tw on cw in the flux basis (columns). The flux-tested
        ! system has more rows than unknowns and is solved by least squares.
        type(gs_bem_curve_t), intent(in) :: cg, cw
        integer, intent(in) :: n
        real(dp), intent(in) :: tg(:, :), tw(:, :)
        real(dp), allocatable, intent(out) :: ug(:, :), uw(:, :)
        integer, intent(out) :: status
        type(gs_bem_operators_t) :: og, ow
        real(dp), allocatable :: a(:, :), rhs(:, :), kgw(:, :), kwg(:, :), vwg(:, :)
        real(dp), allocatable :: work(:)
        real(dp) :: query(1)
        integer :: nxg, nxw, nyg, nyw, ny, nx, nrhs
        call tm_bem_assemble(cg, n, jorek_flux_degree, og, status, hypersingular=.false.)
        if (status /= 0) return
        call tm_bem_assemble(cw, n, jorek_flux_degree, ow, status, hypersingular=.false.)
        if (status /= 0) return
        nxg = og%nx
        nxw = ow%nx
        nyg = og%ny
        nyw = ow%ny
        nx = nxg + nxw
        ny = nyg + nyw
        nrhs = size(tg, 2)
        call cross_blocks(cg, cw, n, kgw, kwg, vwg)
        allocate (a(ny, nx), rhs(ny, nrhs))
        a(1:nyg, 1:nxg) = 0.5_dp*og%m - og%k
        a(1:nyg, nxg + 1:) = kgw
        a(nyg + 1:, 1:nxg) = -kwg
        a(nyg + 1:, nxg + 1:) = 0.5_dp*ow%m + ow%k
        rhs(1:nyg, :) = -matmul(og%v, tg) + matmul(transpose(vwg), tw)
        rhs(nyg + 1:, :) = -matmul(vwg, tg) + matmul(ow%v, tw)
        call dgels('N', ny, nx, nrhs, a, ny, rhs, ny, query, -1, status)
        if (status /= 0) return
        allocate (work(int(query(1))))
        call dgels('N', ny, nx, nrhs, a, ny, rhs, ny, work, size(work), status)
        if (status /= 0) return
        ug = rhs(1:nxg, :)
        uw = rhs(nxg + 1:nx, :)
    end subroutine jorek_annulus_neumann

    subroutine cross_blocks(cg, cw, n, kgw, kwg, vwg)
        ! kgw_ij = int_g psi_i int_w R_y d_ny G phi_j, kwg_ij = int_w psi_i
        ! int_g R_y d_ny G phi_j, vwg_ij = int_w psi_i int_g G psi_j (flux
        ! basis psi, P2 traces phi). Each panel pair is split into nsub^2
        ! subpanel pairs with nsub set by the ratio of length to distance.
        type(gs_bem_curve_t), intent(in) :: cg, cw
        integer, intent(in) :: n
        real(dp), allocatable, intent(out) :: kgw(:, :), kwg(:, :), vwg(:, :)
        integer, parameter :: nq = 6
        real(dp) :: xq(nq), wq(nq), xa(2), ta(2), sa, yb(2), tb(2), sb, gv, grad(4)
        integer, parameter :: nf = jorek_flux_degree + 1
        real(dp) :: pa(3), pb(3), dpa(3), dpb(3), fa(nf), fb(nf), dmin, len, wt
        real(dp) :: xia, xib, ka, kb
        integer :: a, b, i, j, ia, ib, nsub, tra(3), trb(3), k, fla(nf), flb(nf)
        call gauss_legendre(nq, xq, wq)
        xq = 0.5_dp*(xq + 1)
        wq = 0.5_dp*wq
        allocate (kgw(nf*cg%n_panels, 2*cw%n_panels), kwg(nf*cw%n_panels, 2*cg%n_panels), &
            vwg(nf*cw%n_panels, nf*cg%n_panels))
        kgw = 0
        kwg = 0
        vwg = 0
        !$omp parallel do schedule(dynamic) default(shared) private(b, i, j, ia, ib, &
        !$omp& nsub, tra, trb, k, xa, ta, sa, yb, tb, sb, gv, grad, pa, pb, dpa, dpb, &
        !$omp& fa, fb, dmin, len, wt, xia, xib, ka, kb, fla, flb) &
        !$omp& reduction(+:kgw, kwg, vwg)
        do a = 1, cg%n_panels
            fla = [((a - 1)*nf + k, k=1, nf)]
            do k = 1, 3
                tra(k) = gs_bem_trace_node_index(cg, a, k)
            end do
            do b = 1, cw%n_panels
                flb = [((b - 1)*nf + k, k=1, nf)]
                do k = 1, 3
                    trb(k) = gs_bem_trace_node_index(cw, b, k)
                end do
                dmin = huge(1.0_dp)
                do i = 1, 3
                    do j = 1, 3
                        dmin = min(dmin, norm2(cg%nodes(:, tra(i)) - cw%nodes(:, trb(j))))
                    end do
                end do
                len = max(panel_length(cg, tra), panel_length(cw, trb))
                nsub = min(64, max(1, ceiling(2*len/dmin)))
                do ia = 1, nsub*nq
                    xia = ((ia - 1)/nq + xq(mod(ia - 1, nq) + 1))/nsub
                    call gs_bem_panel_point(cg, a, xia, xa, ta, sa)
                    call p2_basis(xia, pa, dpa)
                    call flux_basis(jorek_flux_degree, xia, fa)
                    do ib = 1, nsub*nq
                        xib = ((ib - 1)/nq + xq(mod(ib - 1, nq) + 1))/nsub
                        call gs_bem_panel_point(cw, b, xib, yb, tb, sb)
                        call p2_basis(xib, pb, dpb)
                        call flux_basis(jorek_flux_degree, xib, fb)
                        call tm_green_gradient(n, xa(1), xa(2), yb(1), yb(2), gv, grad)
                        wt = wq(mod(ia - 1, nq) + 1)*wq(mod(ib - 1, nq) + 1)*sa*sb/nsub**2
                        ! R d_n G at the wall point (source y) and at the boundary point
                        kb = yb(1)*(grad(3)*tb(2) - grad(4)*tb(1))
                        ka = xa(1)*(grad(1)*ta(2) - grad(2)*ta(1))
                        kgw(fla, trb) = kgw(fla, trb) + wt*kb*outer(fa, pb)
                        kwg(flb, tra) = kwg(flb, tra) + wt*ka*outer(fb, pa)
                        vwg(flb, fla) = vwg(flb, fla) + wt*gv*outer(fb, fa)
                    end do
                end do
            end do
        end do
        !$omp end parallel do
    end subroutine cross_blocks

    pure real(dp) function panel_length(c, tr) result(len)
        type(gs_bem_curve_t), intent(in) :: c
        integer, intent(in) :: tr(3)
        len = norm2(c%nodes(:, tr(2)) - c%nodes(:, tr(1))) &
            + norm2(c%nodes(:, tr(3)) - c%nodes(:, tr(2)))
    end function panel_length

    subroutine jorek_response(bnd, i_tor, ppe, ee, status, wall)
        ! Full response in JOREK's order (R3): row 2 n_tor (b - 1) + 2 (h - 1) + d
        ! for boundary node b, file harmonic h (code i_tor(h)) and dof d. An
        ! axisymmetric Gamma couples neither harmonics nor cos and sin.
        type(jorek_boundary_t), intent(in) :: bnd
        integer, intent(in) :: i_tor(:), ppe
        real(dp), allocatable, intent(out) :: ee(:, :)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: wall(:, :)
        real(dp), allocatable :: m(:, :)
        integer :: nt, h, h2, b, c, d, e, done(size(i_tor))
        status = 1
        nt = size(i_tor)
        if (nt < 1 .or. any(i_tor < 2)) return
        allocate (ee(2*nt*bnd%nnode, 2*nt*bnd%nnode))
        ee = 0
        done = 0
        do h = 1, nt
            if (done(h) /= 0) cycle
            call jorek_response_n(bnd, i_tor(h)/2, ppe, m, status, wall)
            if (status /= 0) return
            do h2 = h, nt
                if (i_tor(h2)/2 /= i_tor(h)/2) cycle
                done(h2) = 1
                do c = 1, bnd%nnode
                    do e = 1, 2
                        do b = 1, bnd%nnode
                            do d = 1, 2
                                ee(2*nt*(b - 1) + 2*(h2 - 1) + d, &
                                    2*nt*(c - 1) + 2*(h2 - 1) + e) = &
                                    m(2*(b - 1) + d, 2*(c - 1) + e)
                            end do
                        end do
                    end do
                end do
            end do
        end do
        status = 0
    end subroutine jorek_response

    subroutine jorek_response_write(path, n_bnd, i_tor, ee, status, comment, n_w)
        ! starwall-response.dat, file_version 6, without coils. The file holds
        ! ee/(2 pi). n_w > 0 adds that many wall modes without coupling
        ! (yy = 1, ye = ey = 0, s_ww = s_ww_inv = 1) and one wall potential at
        ! the origin. JOREK's MPI reader rejects n_w = 0 (zero-size subarray)
        ! and its potential reconstruction writes element npot_w, so a run
        ! needs n_w >= the number of MPI tasks and npot_w >= 1.
        character(len=*), intent(in) :: path
        integer, intent(in) :: n_bnd, i_tor(:)
        real(dp), intent(in) :: ee(:, :)
        integer, intent(out) :: status
        character(len=*), intent(in), optional :: comment
        integer, intent(in), optional :: n_w
        character(len=512) :: text
        real(dp), allocatable :: eye(:, :)
        integer :: u, nd, nw, i
        nd = size(ee, 1)
        nw = 0
        if (present(n_w)) nw = n_w
        text = 'MILCA vacuum response'
        if (present(comment)) text = comment
        open (newunit=u, file=path, access='stream', form='unformatted', &
            status='replace', action='write', iostat=status)
        if (status /= 0) return
        write (u) 42, 42.0_dp, text
        call intparam('file_version', file_version)
        call intparam('n_bnd', n_bnd)
        call intparam('nd_bez', nd)
        call intparam('nv', 0)
        call intparam('n_points', 0)
        call intparam('ncoil', 0)
        call intparam('npot_w', min(nw, 1))
        call intparam('n_w', nw)
        call intparam('ntri_w', 0)
        call intparam('iwall', 0)
        call intparam('nwu', 0)
        call intparam('nwv', 0)
        call intparam('mn_w', 0)
        call intparam('MAX_MN_W', 0)
        call header('m_w', 1, 'int', 0, 0)
        call header('n_w_fourier', 1, 'int', 0, 0)
        call header('rc_w', 1, 'float', 0, 0)
        call header('rs_w', 1, 'float', 0, 0)
        call header('zc_w', 1, 'float', 0, 0)
        call header('zs_w', 1, 'float', 0, 0)
        call intparam('n_tor', size(i_tor))
        call header('i_tor', 1, 'int', size(i_tor), 0)
        write (u) i_tor
        call intparam('ntri_c', 0)
        call intparam('n_pol_coils', 0)
        call intparam('n_rmp_coils', 0)
        call intparam('n_voltage_coils', 0)
        call intparam('n_diag_coils', 0)
        call intparam('ind_start_pol_coils', 1)
        call intparam('ind_start_rmp_coils', 1)
        call intparam('ind_start_voltage_coils', 1)
        call intparam('ind_start_diag_coils', 1)
        call header('eta_thin_w', 1, 'float', 1, 0)
        write (u) 0.0_dp
        call header('yy', 1, 'float', nw, 0)
        write (u) [(1.0_dp, i=1, nw)]
        call header('ye', 2, 'float', nw, nd)
        write (u) [(0.0_dp, i=1, nw*nd)]
        call header('ey', 2, 'float', nd, nw)
        write (u) [(0.0_dp, i=1, nw*nd)]
        call header('ee', 2, 'float', nd, nd)
        write (u) ee/(2*pi)
        allocate (eye(nw, nw))
        eye = 0
        do i = 1, nw
            eye(i, i) = 1
        end do
        call header('s_ww', 2, 'float', nw, nw)
        write (u) eye
        call header('s_ww_inv', 2, 'float', nw, nw)
        write (u) eye
        call header('xyzpot_w', 2, 'float', min(nw, 1), 3)
        write (u) [(0.0_dp, i=1, 3*min(nw, 1))]
        call header('jpot_w', 2, 'int', 0, 3)
        call header('phi0_w', 2, 'float', 0, 3)
        close (u)
        status = 0
    contains
        subroutine intparam(name, value)
            character(len=*), intent(in) :: name
            integer, intent(in) :: value
            character(len=12) :: marker
            character(len=24) :: label
            marker = '#@intparam'
            label = name
            write (u) marker, label, value
        end subroutine intparam

        subroutine header(name, rank, kind, d1, d2)
            character(len=*), intent(in) :: name, kind
            integer, intent(in) :: rank, d1, d2
            character(len=12) :: marker
            character(len=24) :: label, datatype
            marker = '#@array'
            label = name
            datatype = kind
            write (u) marker, label, rank, datatype, d1, d2
        end subroutine header
    end subroutine jorek_response_write

end module milca_jorek_vacuum
