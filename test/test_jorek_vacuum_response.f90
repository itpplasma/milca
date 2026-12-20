program test_jorek_vacuum_response
    ! Vacuum response for JOREK (docs/jorek-vacuum-response.md).
    !
    ! file_roundtrip: the file read back in the record order, markers, names,
    !   dimensions and types that JOREK's read_starwall_response checks, with
    !   its 2 pi import normalisation, gives the written response bit for bit.
    ! toroidal_oracle: outside the torus eta = eta0 (toroidal coordinates,
    !   focus c) u = sqrt(cosh eta - cos theta) P^n_{m-1/2}(cosh eta) sin(m theta)
    !   is harmonic, regular and decaying (P from Laplace's integral, gradient by
    !   central differences). Its R d_n u fixes Psi on JOREK's cubic boundary
    !   and -d_l u is the target of the response. With 4 panels per element it
    !   converges at order 4, within a factor 5 of the best approximation in
    !   JOREK's cubic space.
    ! boundary_orientation: boundary.txt in JOREK's format is read back, and a
    !   clockwise chain of the same boundary gives the same response.
    ! ideal_wall: in the annulus between two circles u = u_P + (R/R0)^n Z
    !   (the second term is a regular solid harmonic) is reproduced from its
    !   Neumann data on both curves, and the ideal-wall response approaches
    !   the no-wall response as the wall recedes.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortfem_axisymmetric_gs_boundary_operators_2d, only: gs_bem_curve_t, &
        gs_bem_curve_from_nodes, gs_bem_panel_point, gs_bem_trace_node_index, &
        flux_basis
    use fortnum_quadrature, only: gauss_legendre
    use milca_jorek_vacuum, only: jorek_boundary_t, jorek_boundary_point, jorek_boundary_read, &
        jorek_basis, jorek_response_n, jorek_response, jorek_response_write, &
        jorek_annulus_neumann, jorek_flux_degree
    implicit none

    real(dp), parameter :: pi = 3.14159265358979323846_dp
    real(dp), parameter :: r0 = 3.0_dp, amin = 1.0_dp
    character(len=64) :: which
    logical :: ok
    integer :: mo, no, u, rank
    real(dp) :: focus

    ok = .true.
    focus = sqrt(r0**2 - amin**2)
    call get_command_argument(1, which)
    select case (trim(which))
    case ('file_roundtrip')
        call file_roundtrip()
    case ('toroidal_oracle')
        call toroidal_oracle(1, 1)
        call toroidal_oracle(1, 2)
        call toroidal_oracle(2, 3)
    case ('boundary_orientation')
        call boundary_orientation()
    case ('ideal_wall')
        call annulus_oracle()
        call wall_limit()
    case default
        error stop 'unknown case'
    end select
    if (.not. ok) error stop 1
    print '(a)', 'test_jorek_vacuum_response '//trim(which)//': passed'

contains

    subroutine check(c, text)
        logical, intent(in) :: c
        character(len=*), intent(in) :: text
        ok = ok .and. c
        if (c) then
            print '(2a)', '  PASS ', text
        else
            print '(2a)', '  FAIL ', text
        end if
    end subroutine check

    subroutine circle_boundary(nel, centre, bnd)
        ! JOREK-like cubic boundary of the circle (r0, 0), amin: nodes at
        ! theta_b, unit tangents and the cubic-arc handle k = 4/3 tan(dtheta/4).
        integer, intent(in) :: nel
        real(dp), intent(in) :: centre
        type(jorek_boundary_t), intent(out) :: bnd
        real(dp) :: th(2), k
        integer :: e, v
        bnd%nel = nel
        bnd%nnode = nel
        allocate (bnd%vertex(2, nel), bnd%x(2, 2, nel), bnd%dx(2, 2, nel), &
            bnd%size(2, 2, nel))
        k = 4.0_dp/3*tan(pi/(2*nel))*amin
        do e = 1, nel
            bnd%vertex(:, e) = [e, mod(e, nel) + 1]
            th = 2*pi*[e - 1, e]/nel
            do v = 1, 2
                bnd%x(:, v, e) = [centre + amin*cos(th(v)), amin*sin(th(v))]
                bnd%dx(:, v, e) = [-sin(th(v)), cos(th(v))]
            end do
            bnd%size(:, 1, e) = 1
            bnd%size(:, 2, e) = [k, -k]
        end do
    end subroutine circle_boundary

    real(dp) function legendre_p(n, nu, z) result(p)
        ! P^n_nu(z), z > 1, up to a constant: int_0^pi (z + sqrt(z^2-1) cos t)^nu cos(n t) dt.
        integer, intent(in) :: n
        real(dp), intent(in) :: nu, z
        integer, parameter :: nt = 400
        integer :: i
        real(dp) :: t, w
        p = 0
        do i = 0, nt
            t = pi*i/nt
            w = 1
            if (i == 0 .or. i == nt) w = 0.5_dp
            p = p + w*(z + sqrt(z*z - 1)*cos(t))**nu*cos(n*t)
        end do
        p = p*pi/nt
    end function legendre_p

    real(dp) function u_exact(x, n, m, solid) result(u)
        real(dp), intent(in) :: x(2), solid
        integer, intent(in) :: n, m
        real(dp) :: d1, d2, eta, th
        d1 = sqrt((x(1) + focus)**2 + x(2)**2)
        d2 = sqrt((x(1) - focus)**2 + x(2)**2)
        eta = log(d1/d2)
        th = atan2(2*focus*x(2), x(1)**2 + x(2)**2 - focus**2)
        u = sqrt(cosh(eta) - cos(th))*legendre_p(n, m - 0.5_dp, cosh(eta))*sin(m*th)
        u = u + solid*(x(1)/r0)**n*x(2)
    end function u_exact

    function grad_exact(x, n, m, solid) result(gr)
        real(dp), intent(in) :: x(2), solid
        integer, intent(in) :: n, m
        real(dp) :: gr(2)
        real(dp), parameter :: h = 1.0e-5_dp
        gr(1) = (u_exact(x + [h, 0.0_dp], n, m, solid) &
            - u_exact(x - [h, 0.0_dp], n, m, solid))/(2*h)
        gr(2) = (u_exact(x + [0.0_dp, h], n, m, solid) &
            - u_exact(x - [0.0_dp, h], n, m, solid))/(2*h)
    end function grad_exact

    subroutine toroidal_oracle(n, m)
        ! Error of the response against the best approximation of the exact
        ! B_tan in JOREK's cubic space (the export floor), which converges at
        ! order 4.
        integer, intent(in) :: n, m
        real(dp) :: err(3), floor(3)
        integer :: level
        mo = m
        no = n
        do level = 1, 3
            err(level) = oracle_error(8*2**level)
            floor(level) = export_floor(8*2**level)
        end do
        print '(a,2i3,a,3es10.2,a,3es10.2,a,f5.2)', '  n, m =', n, m, &
            '  error at 16, 32, 64 el.:', err, '  floor:', floor, &
            '  order 32-64:', log(err(2)/err(3))/log(2.0_dp)
        call check(err(3) < 5*floor(3), 'toroidal oracle error within 5 times the export floor')
        call check(log(err(2)/err(3))/log(2.0_dp) > 3.5_dp, 'toroidal oracle order above 3.5')
    end subroutine toroidal_oracle

    real(dp) function export_floor(nel) result(err)
        ! L2(dl) projection of -d_l u onto the b_k.
        integer, intent(in) :: nel
        integer, parameter :: nq = 16
        type(jorek_boundary_t) :: bnd
        real(dp) :: xq(nq), wq(nq), x(2), xs(2), h(2, 2), hs(2, 2), bv(4), bex
        real(dp), allocatable :: g(:, :), r(:, :)
        integer :: e, i, idx(4), ipiv(2*nel), info, pass
        interface
            subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
                import :: dp
                integer, intent(in) :: n, nrhs, lda, ldb
                real(dp), intent(inout) :: a(lda, *), b(ldb, *)
                integer, intent(out) :: ipiv(*), info
            end subroutine dgesv
        end interface
        call circle_boundary(nel, r0, bnd)
        call gauss_legendre(nq, xq, wq)
        xq = 0.5_dp*(xq + 1)
        wq = 0.5_dp*wq
        allocate (g(2*nel, 2*nel), r(2*nel, 1))
        g = 0
        r = 0
        do pass = 1, 2
            if (pass == 2) call dgesv(2*nel, 1, g, 2*nel, ipiv, r, 2*nel, info)
            err = 0
            do e = 1, nel
                idx = [2*e - 1, 2*e, 2*bnd%vertex(2, e) - 1, 2*bnd%vertex(2, e)]
                do i = 1, nq
                    call jorek_boundary_point(bnd, e, xq(i), x, xs)
                    call jorek_basis(xq(i), h, hs)
                    bv = [h(1, 1), bnd%size(1, 2, e)*h(1, 2), h(2, 1), &
                        bnd%size(2, 2, e)*h(2, 2)]
                    bex = -dot_product(grad_exact(x, no, mo, 0.0_dp), xs/norm2(xs))
                    if (pass == 1) then
                        g(idx, idx) = g(idx, idx) + wq(i)*norm2(xs)*spread(bv, 2, 4)*spread(bv, 1, 4)
                        r(idx, 1) = r(idx, 1) + wq(i)*norm2(xs)*bv*bex
                    else
                        err = err + wq(i)*norm2(xs)*(dot_product(bv, r(idx, 1)) - bex)**2
                                    end if
                end do
            end do
        end do
        err = sqrt(err)/sqrt(oracle_norm(bnd))
    end function export_floor

    real(dp) function oracle_norm(bnd) result(nrm)
        type(jorek_boundary_t), intent(in) :: bnd
        integer, parameter :: nq = 16
        real(dp) :: xq(nq), wq(nq), x(2), xs(2)
        integer :: e, i
        call gauss_legendre(nq, xq, wq)
        xq = 0.5_dp*(xq + 1)
        wq = 0.5_dp*wq
        nrm = 0
        do e = 1, bnd%nel
            do i = 1, nq
                call jorek_boundary_point(bnd, e, xq(i), x, xs)
                nrm = nrm + wq(i)*norm2(xs)*dot_product(grad_exact(x, no, mo, 0.0_dp), &
                    xs/norm2(xs))**2
            end do
        end do
    end function oracle_norm

    real(dp) function oracle_error(nel) result(err)
        integer, intent(in) :: nel
        integer, parameter :: nq = 16
        type(jorek_boundary_t) :: bnd
        real(dp), allocatable :: m(:, :), psi(:), c(:)
        real(dp) :: xq(nq), wq(nq), x(2), xs(2), nrm(2), h(2, 2), hs(2, 2)
        real(dp) :: bh, bex, num, den
        integer :: e, i, st, v, d
        call circle_boundary(nel, r0, bnd)
        call gauss_legendre(nq, xq, wq)
        xq = 0.5_dp*(xq + 1)
        wq = 0.5_dp*wq
        call oracle_psi(bnd, psi)
        call jorek_response_n(bnd, no, 4, m, st)
        call check(st == 0, 'response assembled')
        c = matmul(m, psi)
        num = 0
        den = 0
        do e = 1, nel
            do i = 1, nq
                call jorek_boundary_point(bnd, e, xq(i), x, xs)
                call jorek_basis(xq(i), h, hs)
                bh = 0
                do v = 1, 2
                    do d = 1, 2
                        bh = bh + c(2*bnd%vertex(v, e) - 2 + d)*bnd%size(v, d, e)*h(v, d)
                    end do
                end do
                nrm = xs/norm2(xs)
                bex = -dot_product(grad_exact(x, no, mo, 0.0_dp), nrm)
                num = num + wq(i)*norm2(xs)*(bh - bex)**2
                den = den + wq(i)*norm2(xs)*bex**2
            end do
        end do
        err = sqrt(num/den)
    end function oracle_error

    subroutine oracle_psi(bnd, psi)
        ! Hermite node values of Psi with d_s Psi = R d_n u |x_s|.
        type(jorek_boundary_t), intent(in) :: bnd
        real(dp), allocatable, intent(out) :: psi(:)
        integer, parameter :: nq = 16
        real(dp) :: xq(nq), wq(nq), x(2), xs(2), acc, k
        integer :: e, i
        call gauss_legendre(nq, xq, wq)
        xq = 0.5_dp*(xq + 1)
        wq = 0.5_dp*wq
        allocate (psi(2*bnd%nel))
        k = bnd%size(1, 2, 1)
        acc = 0
        do e = 1, bnd%nel
            psi(2*e - 1) = acc
            call jorek_boundary_point(bnd, e, 0.0_dp, x, xs)
            psi(2*e) = flux_density(x, xs)/(3*k)
            do i = 1, nq
                call jorek_boundary_point(bnd, e, xq(i), x, xs)
                acc = acc + wq(i)*flux_density(x, xs)
            end do
        end do
        call check(abs(acc) < 1.0e-8_dp*maxval(abs(psi)), 'oracle flux closes')
    end subroutine oracle_psi

    real(dp) function flux_density(x, xs) result(f)
        ! d_s Psi = R d_n u |x_s| with the outward normal of the
        ! counter-clockwise boundary.
        real(dp), intent(in) :: x(2), xs(2)
        f = x(1)*dot_product(grad_exact(x, no, mo, 0.0_dp), [xs(2), -xs(1)])
    end function flux_density

    subroutine circle_nodes(centre, radius, np, nodes)
        real(dp), intent(in) :: centre, radius
        integer, intent(in) :: np
        real(dp), intent(out) :: nodes(2, 2*np)
        integer :: k
        do k = 1, 2*np
            nodes(:, k) = [centre + radius*cos(pi*(k - 1)/np), radius*sin(pi*(k - 1)/np)]
        end do
    end subroutine circle_nodes

    subroutine neumann_flux(c, n, m, solid, t)
        ! L2 projection of R d_n u onto the flux basis of each panel.
        type(gs_bem_curve_t), intent(in) :: c
        integer, intent(in) :: n, m
        real(dp), intent(in) :: solid
        real(dp), intent(out) :: t(:, :)
        integer, parameter :: nq = 8, nf = jorek_flux_degree + 1
        real(dp) :: xq(nq), wq(nq), x(2), tau(2), sp, phi(nf), mm(nf, nf), b(nf, 1)
        integer :: p, i, ipiv(nf), info
        interface
            subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
                import :: dp
                integer, intent(in) :: n, nrhs, lda, ldb
                real(dp), intent(inout) :: a(lda, *), b(ldb, *)
                integer, intent(out) :: ipiv(*), info
            end subroutine dgesv
        end interface
        call gauss_legendre(nq, xq, wq)
        xq = 0.5_dp*(xq + 1)
        wq = 0.5_dp*wq
        do p = 1, c%n_panels
            mm = 0
            b = 0
            do i = 1, nq
                call gs_bem_panel_point(c, p, xq(i), x, tau, sp)
                call flux_basis(jorek_flux_degree, xq(i), phi)
                mm = mm + wq(i)*sp*spread(phi, 2, nf)*spread(phi, 1, nf)
                b(:, 1) = b(:, 1) + wq(i)*sp*phi*x(1)*dot_product( &
                    grad_exact(x, n, m, solid), [tau(2), -tau(1)])
            end do
            call dgesv(nf, 1, mm, nf, ipiv, b, nf, info)
            t((p - 1)*nf + 1:p*nf, 1) = b(:, 1)
        end do
    end subroutine neumann_flux

    real(dp) function trace_error(c, u, n, m, solid) result(err)
        type(gs_bem_curve_t), intent(in) :: c
        real(dp), intent(in) :: u(:)
        integer, intent(in) :: n, m
        real(dp), intent(in) :: solid
        real(dp) :: ex(size(u))
        integer :: k
        do k = 1, size(u)
            ex(k) = u_exact(c%nodes(:, k), n, m, solid)
        end do
        err = maxval(abs(u - ex))/maxval(abs(ex))
    end function trace_error

    subroutine annulus_oracle()
        integer, parameter :: n = 1, m = 2
        real(dp), parameter :: solid = 0.3_dp
        type(gs_bem_curve_t) :: cg, cw
        real(dp), allocatable :: ng(:, :), nw(:, :), tg(:, :), tw(:, :), ug(:, :), uw(:, :)
        real(dp) :: err(2, 3)
        integer :: level, np, st
        do level = 1, 3
            np = 8*2**level
            allocate (ng(2, 2*np), nw(2, 2*np), tg((jorek_flux_degree + 1)*np, 1), &
                tw((jorek_flux_degree + 1)*np, 1))
            call circle_nodes(r0, amin, np, ng)
            call circle_nodes(r0, 1.5_dp*amin, np, nw)
            call gs_bem_curve_from_nodes(ng, cg, st)
            call gs_bem_curve_from_nodes(nw, cw, st)
            call neumann_flux(cg, n, m, solid, tg)
            call neumann_flux(cw, n, m, solid, tw)
            call jorek_annulus_neumann(cg, cw, n, tg, tw, ug, uw, st)
            call check(st == 0, 'annulus Neumann problem solved')
            err(:, level) = [trace_error(cg, ug(:, 1), n, m, solid), &
                trace_error(cw, uw(:, 1), n, m, solid)]
            deallocate (ng, nw, tg, tw)
        end do
        print '(a,6es10.2)', '  annulus trace errors (16, 32, 64 panels; g, w):', err
        call check(all(err(:, 3) < 2.0e-4_dp), 'annulus traces within 2e-4 at 64 panels')
        call check(all(log(err(:, 2)/err(:, 3))/log(2.0_dp) > 3.3_dp), 'annulus trace order above 3.3')
    end subroutine annulus_oracle

    subroutine wall_limit()
        ! Response to the m = 1, n = 1 oracle Psi with a wall at b and without.
        ! At aspect ratio 20 and n/R a = 0.05 the cylinder limit holds: u =
        ! u = r^-m + b^-2m r^m gives M_wall/M_nowall = (1 + x)/(1 - x), x = (a/b)^2m.
        type(jorek_boundary_t) :: bnd
        real(dp), allocatable :: m0(:, :), mw(:, :), nw(:, :), psi(:)
        real(dp), parameter :: centre = 20.0_dp, radius(2) = [2.0_dp, 8.0_dp]
        real(dp) :: diff(2), x(2)
        integer :: i, st
        focus = sqrt(centre**2 - amin**2)
        mo = 1
        no = 1
        call circle_boundary(32, centre, bnd)
        call oracle_psi(bnd, psi)
        call jorek_response_n(bnd, 1, 2, m0, st)
        do i = 1, 2
            allocate (nw(2, 128))
            call circle_nodes(centre, radius(i)*amin, 64, nw)
            call jorek_response_n(bnd, 1, 2, mw, st, wall=nw)
            call check(st == 0, 'ideal-wall response assembled')
            diff(i) = norm2(matmul(mw - m0, psi))/norm2(matmul(m0, psi))
            deallocate (nw)
        end do
        x = (amin/radius)**2
        print '(a,4es11.3)', '  m = 1: |(M_wall - M_nowall) Psi|/|M_nowall Psi| at b/a = 2, 8 '// &
            'and the cylinder value 2x/(1 - x), x = (a/b)^2:', diff, 2*x/(1 - x)
        call check(all(abs(diff/(2*x/(1 - x)) - 1) < 0.05_dp), &
            'ideal-wall response matches the cylinder limit within 5 %')
    end subroutine wall_limit

    subroutine boundary_orientation()
        integer, parameter :: nel = 12
        type(jorek_boundary_t) :: ccw, cw, back
        real(dp), allocatable :: m1(:, :), m2(:, :), m3(:, :)
        integer :: e, st, uu
        call circle_boundary(nel, r0, ccw)
        cw = ccw
        do e = 1, nel
            cw%vertex(:, e) = ccw%vertex([2, 1], nel + 1 - e)
            cw%x(:, :, e) = ccw%x(:, [2, 1], nel + 1 - e)
            cw%dx(:, :, e) = ccw%dx(:, [2, 1], nel + 1 - e)
            cw%size(:, :, e) = ccw%size([2, 1], :, nel + 1 - e)
        end do
        open (newunit=uu, file='jorek_vacuum_boundary.txt', status='replace')
        write (uu, '(5i7)') nel, nel, 1, 1, 2
        do e = 1, nel
            write (uu, '(3i7,999e16.8)') e, cw%vertex(:, e), cw%x(:, 1, e), cw%dx(:, 1, e), &
                cw%size(1, :, e), cw%x(:, 2, e), cw%dx(:, 2, e), cw%size(2, :, e)
        end do
        do e = 1, nel
            write (uu, '(4i7)') e, 2*e - 1, 2*e, 2
        end do
        close (uu)
        call jorek_boundary_read('jorek_vacuum_boundary.txt', back, st)
        call check(st == 0 .and. all(back%vertex == cw%vertex) .and. &
            maxval(abs(back%x - cw%x)) < 1.0e-7_dp .and. &
            maxval(abs(back%size - cw%size)) < 1.0e-7_dp, 'boundary.txt read back')
        call jorek_response_n(ccw, 1, 2, m1, st)
        call jorek_response_n(cw, 1, 2, m2, st)
        call jorek_response_n(back, 1, 2, m3, st)
        print '(a,2es11.3)', '  |M_cw - M_ccw|/|M_ccw|, |M_file - M_ccw|/|M_ccw|:', &
            norm2(m2 - m1)/norm2(m1), norm2(m3 - m1)/norm2(m1)
        call check(norm2(m2 - m1) < 1.0e-12_dp*norm2(m1), 'clockwise chain gives the same response')
        call check(norm2(m3 - m1) < 1.0e-6_dp*norm2(m1), 'response from boundary.txt')
    end subroutine boundary_orientation

    subroutine file_roundtrip()
        type(jorek_boundary_t) :: bnd
        real(dp), allocatable :: ee(:, :), back(:, :)
        integer :: st, nw
        call circle_boundary(8, r0, bnd)
        call jorek_response(bnd, [2, 3, 4, 5], 2, ee, st)
        call check(st == 0, 'response assembled')
        call check(all(ee(1:32:8, 3:32:8) == 0) .and. all(ee(1:32:8, 5:32:8) == 0) &
            .and. any(ee(1:32:8, 1:32:8) /= 0), 'harmonics decoupled')
        call check(all(ee(1:32:8, 1:32:8) == ee(3:32:8, 3:32:8)) .and. &
            all(ee(2:32:8, 1:32:8) == ee(4:32:8, 3:32:8)), 'cos and sin blocks equal')
        do nw = 0, 3, 3
            call jorek_response_write('jorek_vacuum_roundtrip.dat', bnd%nel, &
                [2, 3, 4, 5], ee, st, n_w=nw)
            call check(st == 0, 'file written')
            call read_like_jorek('jorek_vacuum_roundtrip.dat', bnd%nel, nw, back)
            call check(all(abs(back - ee) <= 4*epsilon(1.0_dp)*abs(ee)), &
                'read back with the 2 pi import factor')
        end do
    end subroutine file_roundtrip

    subroutine read_like_jorek(path, n_bnd, nw_expected, ee)
        character(len=*), intent(in) :: path
        integer, intent(in) :: n_bnd, nw_expected
        real(dp), allocatable, intent(out) :: ee(:, :)
        character(len=512) :: comment
        integer :: i42, nd, n_w, n_tor, mx, ncoil, version, i, last, npot
        integer, allocatable :: itor(:)
        real(dp) :: r42
        open (newunit=u, file=path, access='stream', form='unformatted', &
            status='old', action='read')
        read (u) i42, r42, comment
        call check(i42 == 42 .and. r42 == 42.0_dp, 'magic numbers')
        version = intparam('file_version')
        call check(version == 6, 'file_version 6')
        call check(intparam('n_bnd') == n_bnd, 'n_bnd')
        nd = intparam('nd_bez')
        i = intparam('nv')
        i = intparam('n_points')
        ncoil = intparam('ncoil')
        npot = intparam('npot_w')
        call check(npot == min(nw_expected, 1), 'npot_w >= 1 with wall modes')
        n_w = intparam('n_w')
        call check(n_w == nw_expected, 'n_w')
        i = intparam('ntri_w')
        i = intparam('iwall')
        i = intparam('nwu')
        i = intparam('nwv')
        i = intparam('mn_w')
        mx = intparam('MAX_MN_W')
        call array('m_w', 'int', mx, 0)
        call array('n_w_fourier', 'int', mx, 0)
        call array('rc_w', 'float', mx, 0)
        call array('rs_w', 'float', mx, 0)
        call array('zc_w', 'float', mx, 0)
        call array('zs_w', 'float', mx, 0)
        n_tor = intparam('n_tor')
        call header('i_tor', 'int', n_tor, 0)
        allocate (itor(n_tor))
        read (u) itor
        call check(nd == 2*n_tor*n_bnd, 'nd_bez = 2 n_tor n_bnd_nodes')
        i = intparam('ntri_c')
        call check(intparam('n_pol_coils') == 0 .and. intparam('n_rmp_coils') == 0 &
            .and. intparam('n_voltage_coils') == 0 .and. intparam('n_diag_coils') == 0 &
            .and. ncoil == 0, 'no coils')
        i = intparam('ind_start_pol_coils')
        i = intparam('ind_start_rmp_coils')
        i = intparam('ind_start_voltage_coils')
        i = intparam('ind_start_diag_coils')
        call array('eta_thin_w', 'float', 1, 0)
        call array('yy', 'float', n_w, 0)
        call array('ye', 'float', n_w, nd)
        call array('ey', 'float', nd, n_w)
        call header('ee', 'float', nd, nd)
        allocate (ee(nd, nd))
        read (u) ee
        ee = ee*2*pi
        call array('s_ww', 'float', n_w, n_w)
        call array('s_ww_inv', 'float', n_w, n_w)
        call array('xyzpot_w', 'float', npot, 3)
        call array('jpot_w', 'int', 0, 3)
        call array('phi0_w', 'float', 0, 3)
        inquire (unit=u, pos=last)
        inquire (unit=u, size=i)
        call check(last == i + 1, 'no trailing bytes')
        close (u)
    end subroutine read_like_jorek

    integer function intparam(name) result(v)
        character(len=*), intent(in) :: name
        character(len=12) :: marker
        character(len=24) :: label
        read (u) marker, label, v
        call check(trim(adjustl(marker)) == '#@intparam' .and. &
            trim(adjustl(label)) == name, 'intparam '//name)
    end function intparam

    subroutine header(name, kind, d1, d2)
        character(len=*), intent(in) :: name, kind
        integer, intent(in) :: d1, d2
        character(len=12) :: marker
        character(len=24) :: label, datatype
        integer :: d(2)
        read (u) marker, label, rank, datatype, d
        call check(trim(adjustl(marker)) == '#@array' .and. &
            trim(adjustl(label)) == name .and. trim(adjustl(datatype)) == kind &
            .and. all(d == [d1, d2]), 'array '//name)
    end subroutine header

    subroutine array(name, kind, d1, d2)
        character(len=*), intent(in) :: name, kind
        integer, intent(in) :: d1, d2
        integer, allocatable :: ijunk(:)
        real(dp), allocatable :: junk(:)
        call header(name, kind, d1, d2)
        if (kind == 'int') then
            allocate (ijunk(merge(d1*d2, d1, rank == 2)))
            read (u) ijunk
            deallocate (ijunk)
        else
            allocate (junk(merge(d1*d2, d1, rank == 2)))
            read (u) junk
            deallocate (junk)
        end if
    end subroutine array

end program test_jorek_vacuum_response
