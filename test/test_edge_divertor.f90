module edge_divertor_torus_field
    ! Circular torus of constant safety factor (docs/edge-background.md) as
    ! an edge_field_t.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_field, only: edge_field_t, FIELD_OK
    use milca_edge_background_leaves, only: torus_field
    implicit none
    private
    public :: torus_t

    type, extends(edge_field_t) :: torus_t
        real(dp) :: r0 = 1, b0 = 1, qs = 3
    contains
        procedure :: eval => torus_eval
    end type

contains

    subroutine torus_eval(self, x, b, status, jac)
        class(torus_t), intent(in) :: self
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: b(3)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: jac(3, 3)
        real(dp) :: r, th, ph, p(3), bp(3), bm(3), h
        integer :: i
        call chart(self, x, r, th, ph)
        call torus_field(r, th, ph, self%r0, self%b0, self%qs, p(1), p(2), p(3), b(1), &
            b(2), b(3))
        status = FIELD_OK
        if (present(jac)) then
            ! centred differences; the guiding-centre check needs 1e-7 only
            h = 1e-5_dp
            do i = 1, 3
                p = x
                p(i) = p(i) + h
                call chart(self, p, r, th, ph)
                call torus_field(r, th, ph, self%r0, self%b0, self%qs, p(1), p(2), p(3), &
                    bp(1), bp(2), bp(3))
                p = x
                p(i) = p(i) - h
                call chart(self, p, r, th, ph)
                call torus_field(r, th, ph, self%r0, self%b0, self%qs, p(1), p(2), p(3), &
                    bm(1), bm(2), bm(3))
                jac(:, i) = (bp - bm)/(2*h)
            end do
        end if
    end subroutine torus_eval

    pure subroutine chart(self, x, r, th, ph)
        class(torus_t), intent(in) :: self
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: r, th, ph
        r = hypot(hypot(x(1), x(2)) - self%r0, x(3))
        th = atan2(x(3), hypot(x(1), x(2)) - self%r0)
        ph = atan2(x(2), x(1))
    end subroutine chart

end module edge_divertor_torus_field

program test_edge_divertor
    ! Divertor geometry layer (docs/edge-divertor.md):
    !   solovev     the shape conditions of single, connected and
    !               disconnected double null to rounding, the X-points by
    !               Newton, div B = 0 and the toroidal current -Delta* Psi/R
    !               from the field Jacobian, the Jacobian against centred
    !               differences;
    !   q95         the contour-integral safety factor against field-line
    !               tracing over one poloidal turn, and Psi along 20 toroidal
    !               turns of a traced line;
    !   torus       connection length to a poloidal limiter plate in the B1
    !               torus against the B1 field-line quadrature, and the
    !               toroidal angle of one poloidal turn against
    !               2 pi q r0/sqrt(r0^2 - r^2);
    !   gc          the Cartesian guiding-centre leaf against the toroidal
    !               leaf of the B1 torus with an electric field;
    !   mesh        area, inside test and segment hits of a closed box mesh;
    !   obj         an OBJ file of a hollow box (solid shell): refinement,
    !               area, closure and the inside test of the cavity;
    !   balance     Monte Carlo in a single-null background: every marker
    !               ends once, and without collisions the energy at the end
    !               equals the birth energy.
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use milca_edge_field, only: edge_field_t, edge_field_cyl, FIELD_OK, FIELD_OUTSIDE
    use milca_edge_solovev
    use milca_edge_targets
    use milca_edge_fieldline
    use milca_edge_background, only: b1_t, b1_setup, b1_line, B1_TORUS, B1_OK
    use milca_edge_background_3d, only: edge_bg3d_t, bg3d_build, BG3D_OK
    use milca_edge_wall_3d, only: wall3d_t, wall3d_result_t, wall3d_run, W3D_OK
    use milca_edge_divertor_leaves, only: gc_cart
    use edge_divertor_torus_field, only: torus_t
    use milca_edge_torus_orbit_leaves, only: torus_gc_e
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), eps = 0.32_dp, kappa = 1.7_dp, &
        delta = 0.33_dp
    character(len=32) :: check

    call get_command_argument(1, check)
    select case (trim(check))
    case ('solovev')
        call solovev_checks()
    case ('q95')
        call q95_check()
    case ('torus')
        call torus_check()
    case ('gc')
        call gc_check()
    case ('obj')
        call obj_check()
    case ('mesh')
        call mesh_check()
    case ('balance')
        call balance_check()
    case default
        error stop 'usage: test_edge_divertor solovev|q95|torus|gc|mesh|balance'
    end select
    print '(a)', 'edge divertor: '//trim(check)

contains

    subroutine fit(sv, kind, psi_up)
        type(edge_solovev_t), intent(out) :: sv
        integer, intent(in) :: kind
        real(dp), intent(in) :: psi_up
        real(dp) :: xl(2)
        integer :: st
        xl = [1 - 1.1_dp*delta*eps, -1.1_dp*kappa*eps]
        sv%r0 = 1.65_dp
        sv%b0 = 2.5_dp
        sv%psi0 = 5
        call solovev_fit(sv, kind, eps, kappa, delta, xl, [xl(1), -xl(2)], psi_up, st)
        if (st /= SOLOVEV_OK) error stop 'Solovev fit'
    end subroutine fit

    !> Rounding of the jet entries k at p: the solve for the 12 coefficients and
    !> the sum over the 12 solutions each lose at most 12 epsilon of the sum of
    !> the magnitudes of the terms.
    function roundoff(sv, p, k) result(bound)
        type(edge_solovev_t), intent(in) :: sv
        real(dp), intent(in) :: p(2)
        integer, intent(in) :: k(:)
        real(dp) :: bound(size(k)), part(6), jet(6)
        type(edge_solovev_t) :: one
        integer :: j
        one = sv
        one%c = 0
        call solovev_jet(one, p, part)
        bound = abs(part(k))
        do j = 1, 12
            one%c = 0
            one%c(j) = 1
            call solovev_jet(one, p, jet)
            bound = bound + abs(sv%c(j)*(jet(k) - part(k)))
        end do
        bound = 24*epsilon(1.0_dp)*bound
    end function roundoff

    subroutine solovev_checks()
        type(edge_solovev_t) :: sv
        real(dp) :: jet(6), xl(2), p(2), x(3), b(3), jac(3, 3), bp(3), bm(3), r, src, &
            curl_phi, err
        integer :: kind, st, i, k
        xl = [1 - 1.1_dp*delta*eps, -1.1_dp*kappa*eps]
        do k = 1, 3
            kind = merge(SOLOVEV_SN, SOLOVEV_DN, k == 1)
            call fit(sv, kind, merge(0.0_dp, 4e-4_dp, k < 3))
            call solovev_jet(sv, [1 + eps, 0.0_dp], jet)
            call require(all(abs(jet([1, 3])) <= &
                roundoff(sv, [1 + eps, 0.0_dp], [1, 3])), 'outer point')
            call solovev_jet(sv, [1 - eps, 0.0_dp], jet)
            call require(all(abs(jet([1, 3])) <= &
                roundoff(sv, [1 - eps, 0.0_dp], [1, 3])), 'inner point')
            call solovev_jet(sv, xl, jet)
            call require(all(abs(jet(1:3)) <= roundoff(sv, xl, [1, 2, 3])), 'lower X-point')
            call solovev_null(sv, xl + [0.02_dp, -0.03_dp], p, st)
            call require(st == SOLOVEV_OK .and. norm2(p - xl) < 1e-12_dp, 'Newton X-point')
            if (k == 2) call require(maxval(abs(sv%c(8:12))) < 1e-13_dp, &
                'connected double null is up-down symmetric')
            if (k == 3) then
                call solovev_jet(sv, [xl(1), -xl(2)], jet)
                call require(all(abs(jet(1:3) - [4e-4_dp, 0.0_dp, 0.0_dp]) <= &
                    roundoff(sv, [xl(1), -xl(2)], [1, 2, 3])), 'upper X-point on psi_up')
            end if
            ! div B, toroidal current and the Jacobian at points around the plasma
            do i = 1, 40
                r = sv%r0*(0.75_dp + 0.6_dp*i/40)
                x = [r*cos(0.3_dp*i), r*sin(0.3_dp*i), sv%r0*(-0.6_dp + 1.2_dp*mod(7*i, 40)/40)]
                call sv%eval(x, b, st, jac)
                call require(abs(jac(1, 1) + jac(2, 2) + jac(3, 3)) < 1e-12_dp*norm2(jac), &
                    'div B')
                ! mu0 j_phi R = -Delta* Psi = -psi0 ((1 - A) x^2 + A)/r0^2
                src = -sv%psi0*((hypot(x(1), x(2))/sv%r0)**2)/sv%r0**2
                curl_phi = (x(1)*(jac(1, 3) - jac(3, 1)) - x(2)*(jac(3, 2) - jac(2, 3)))/ &
                    hypot(x(1), x(2))
                call require(abs(curl_phi*hypot(x(1), x(2)) - src) < 1e-12_dp*abs(src), &
                    'toroidal current')
                err = 0
                do st = 1, 3
                    call sv%eval(x + 1e-5_dp*unit(st), bp, kind)
                    call sv%eval(x - 1e-5_dp*unit(st), bm, kind)
                    err = max(err, norm2((bp - bm)/2e-5_dp - jac(:, st)))
                end do
                call require(err < 1e-7_dp*norm2(jac), 'Jacobian against differences')
            end do
        end do
    end subroutine solovev_checks

    pure function unit(i) result(e)
        integer, intent(in) :: i
        real(dp) :: e(3)
        e = 0
        e(i) = 1
    end function unit

    ! q95 from the contour integral against one poloidal turn of a traced
    ! line from the outboard point of the surface; Psi along the line.
    subroutine q95_check()
        type(edge_solovev_t) :: sv
        real(dp) :: q, lo, hi, mid, y(3), y1(3), phi, h, th, th0, dth, total, jet(6), &
            psi0, drift
        integer :: st, k
        call fit(sv, SOLOVEV_SN, 0.0_dp)
        call solovev_q(sv, 0.95_dp, 512, q, st)
        call require(st == SOLOVEV_OK, 'q95 contour')
        lo = sv%axis(1)
        hi = sv%r0*(1 + eps)
        do k = 1, 200
            mid = (lo + hi)/2
            if (solovev_psin(sv, [mid, sv%axis(2)]) < 0.95_dp) then
                lo = mid
            else
                hi = mid
            end if
        end do
        y = [mid, sv%axis(2), 0.0_dp]
        phi = 0
        h = 2*pi/4000
        th0 = 0
        total = 0
        call solovev_jet(sv, y(1:2)/sv%r0, jet)
        psi0 = jet(1)
        drift = 0
        do k = 1, 1000000
            call fieldline_step(sv, phi, y, h, y1, st)
            th = atan2(y1(2) - sv%axis(2), y1(1) - sv%axis(1))
            dth = modulo(th - th0 + pi, 2*pi) - pi
            if (abs(total + dth) >= 2*pi) then
                ! linear crossing of one full turn within the step
                phi = phi + h*(2*pi - abs(total))/abs(dth)
                exit
            end if
            total = total + dth
            th0 = th
            y = y1
            phi = phi + h
            call solovev_jet(sv, y(1:2)/sv%r0, jet)
            drift = max(drift, abs(jet(1) - psi0))
        end do
        print '(a,2es22.14)', 'q95 contour, traced:', q, phi/(2*pi)
        call require(abs(phi/(2*pi)/q - 1) < 1e-6_dp, 'q95 contour against tracing')
        do k = 1, 80000
            call fieldline_step(sv, phi, y, h, y1, st)
            y = y1
            phi = phi + h
            call solovev_jet(sv, y(1:2)/sv%r0, jet)
            drift = max(drift, abs(jet(1) - psi0))
        end do
        print '(a,es10.2)', 'largest |dpsi|/|psi_axis| over 20 turns:', drift/abs(sv%psi_axis)
        call require(drift < 1e-9_dp*abs(sv%psi_axis), 'Psi along a field line')
    end subroutine q95_check

    ! Limiter plate phi = 0 over r_lcfs < r < r_w of the B1 torus; a line
    ! from phi = pi reaches it along +b after pi in phi.
    subroutine torus_check()
        type(torus_t) :: tor
        type(edge_mesh_t) :: mesh
        type(b1_t) :: b
        real(dp), allocatable :: tri(:, :, :)
        real(dp) :: x(3), len, x1(3), ref, dth, r, th, a, c, y(3), y1(3), phi, total, th0, &
            th1, d
        integer :: i, j, n, t, st, tr, nt
        tor = torus_t(r0=1.0_dp, b0=2.0_dp, qs=3.0_dp, periods=0)
        ! annulus 0.4 < r < 0.6 in the plane phi = 0 (x-z plane, y = 0)
        n = 256
        allocate (tri(3, 3, 2*n))
        do j = 1, n
            a = 2*pi*(j - 1)/n
            c = 2*pi*j/n
            tri(:, 1, 2*j - 1) = ring(0.4_dp, a)
            tri(:, 2, 2*j - 1) = ring(0.6_dp, a)
            tri(:, 3, 2*j - 1) = ring(0.6_dp, c)
            tri(:, 1, 2*j) = ring(0.4_dp, a)
            tri(:, 2, 2*j) = ring(0.6_dp, c)
            tri(:, 3, 2*j) = ring(0.4_dp, c)
        end do
        call mesh_add_triangles(mesh, 1, tri, [(0, i=1, 2*n)])
        call mesh_finalize(mesh, 32)
        b = b1_t(geometry=B1_TORUS, r0=1.0_dp, qs=3.0_dp, b0=2.0_dp, rho_lcfs=0.4_dp, &
            r_wall=0.6_dp)
        call b1_setup(b, st)
        do i = 1, 5
            r = 0.42_dp + 0.03_dp*i
            th = 0.7_dp*i
            x = [-(1 + r*cos(th)), 1e-12_dp, r*sin(th)]
            call fieldline_follow(tor, mesh, x, 1, 2*pi/20000, 100.0_dp, len, x1, t, st)
            call require(st == LINE_HIT .and. t > 0, 'limiter reached')
            ! B1 quadrature from phi = pi to 2 pi
            call b1_line(b, r, th, pi, ref, dth)
            print '(a,f6.3,2es22.14)', 'r, L traced, L B1:', r, len, ref
            call require(abs(len/ref - 1) < 1e-8_dp, 'connection length')
        end do
        ! one poloidal turn at r = 0.5 from theta = 0
        r = 0.5_dp
        y = [1 + r, 0.0_dp, 0.0_dp]
        phi = 0
        total = 0
        th0 = 0
        nt = 200000
        do tr = 1, nt
            call fieldline_step(tor, phi, y, 2*pi/2000, y1, st)
            th1 = atan2(y1(2), y1(1) - 1)
            d = modulo(th1 - th0 + pi, 2*pi) - pi
            if (total + d >= 2*pi) then
                phi = phi + 2*pi/2000*(2*pi - total)/d
                exit
            end if
            total = total + d
            th0 = th1
            y = y1
            phi = phi + 2*pi/2000
        end do
        ref = 2*pi*3*1/sqrt(1 - r**2)
        print '(a,2es22.14)', 'poloidal turn dphi traced, analytic:', phi, ref
        call require(abs(phi/ref - 1) < 1e-6_dp, 'poloidal turn')
    end subroutine torus_check

    pure function ring(rr, ang) result(p)
        real(dp), intent(in) :: rr, ang
        real(dp) :: p(3)
        p = [1 + rr*cos(ang), 0.0_dp, rr*sin(ang)]
    end function ring

    ! gc_cart in the torus field (Jacobian by centred differences) against
    ! torus_gc_e with E given in the toroidal frame.
    subroutine gc_check()
        type(torus_t) :: tor
        real(dp) :: x(3), b(3), jac(3, 3), r, th, ph, u, w, km, e(3), d(4), bm, rd, phd, &
            thd, ud, bm2, er, eph, eth, er_v(3), eph_v(3), eth_v(3), v(3), big_r
        integer :: i, st
        tor = torus_t(r0=1.0_dp, b0=2.0_dp, qs=3.0_dp, periods=0)
        km = 3.3435837768e-27_dp/1.602176634e-19_dp
        do i = 1, 20
            r = 0.1_dp + 0.02_dp*i
            th = 0.9_dp*i
            ph = 0.3_dp*i
            u = 1e5_dp*(-1)**i
            w = 20*i
            er = 1e3_dp*sin(1.0_dp*i)
            eph = 2e2_dp*cos(1.0_dp*i)
            eth = -5e2_dp
            big_r = 1 + r*cos(th)
            x = [big_r*cos(ph), big_r*sin(ph), r*sin(th)]
            er_v = [cos(th)*cos(ph), cos(th)*sin(ph), sin(th)]
            eph_v = [-sin(ph), cos(ph), 0.0_dp]
            eth_v = [-sin(th)*cos(ph), -sin(th)*sin(ph), cos(th)]
            e = er*er_v + eph*eph_v + eth*eth_v
            call tor%eval(x, b, st, jac)
            call gc_cart(b(1), b(2), b(3), jac(1, 1), jac(1, 2), jac(1, 3), jac(2, 1), &
                jac(2, 2), jac(2, 3), jac(3, 1), jac(3, 2), jac(3, 3), e(1), e(2), e(3), u, w, &
                km, d(1), d(2), d(3), d(4), bm)
            call torus_gc_e(r, th, u, w, km, 1.0_dp, 2.0_dp, 3.0_dp, er, eph, eth, rd, phd, &
                thd, ud, bm2)
            v = rd*er_v + big_r*phd*eph_v + r*thd*eth_v
            call require(norm2(d(1:3) - v) < 1e-7_dp*norm2(v), 'drift velocity')
            call require(abs(d(4) - ud) < 1e-7_dp*abs(ud) + 1e-12_dp, 'parallel acceleration')
            call require(abs(bm - bm2) < 1e-14_dp*bm, '|B|')
        end do
    end subroutine gc_check

    ! Unit cube as twelve triangles.
    subroutine mesh_check()
        type(edge_mesh_t) :: mesh
        real(dp) :: tri(3, 3, 12), f, p(3, 8)
        integer :: faces(4, 6), k, t
        p = reshape([0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 1, &
            1]*1.0_dp, [3, 8])
        faces = reshape([1, 4, 3, 2, 5, 6, 7, 8, 1, 2, 6, 5, 2, 3, 7, 6, 3, 4, 8, 7, 4, 1, 5, 8], &
            [4, 6])
        do k = 1, 6
            tri(:, :, 2*k - 1) = p(:, faces([1, 2, 3], k))
            tri(:, :, 2*k) = p(:, faces([1, 3, 4], k))
        end do
        call mesh_add_triangles(mesh, 1, tri, [(0, k=1, 12)])
        call mesh_finalize(mesh, 8)
        call require(abs(sum(mesh%area) - 6) < 1e-14_dp, 'cube area')
        call require(mesh_inside(mesh, [0.3_dp, 0.6_dp, 0.2_dp]), 'inside')
        call require(.not. mesh_inside(mesh, [1.3_dp, 0.6_dp, 0.2_dp]), 'outside')
        call mesh_segment_hit(mesh, [0.5_dp, 0.5_dp, 0.5_dp], [0.5_dp, 0.5_dp, 2.5_dp], f, t)
        call require(t > 0 .and. abs(f - 0.25_dp) < 1e-14_dp, 'segment hit')
        call require(abs(mesh%normal(3, t)) > 1 - 1e-14_dp, 'hit on the top face')
    end subroutine mesh_check

    ! Hollow box: outer cube [1, 3] x [-1, 1]^2 with outward and inner cube
    ! [1.2, 2.8] x [-0.8, 0.8]^2 with inward normals, written as quads in
    ! the v/vt/vn face form.
    subroutine obj_check()
        use milca_edge_obj_mesh, only: mesh_add_obj
        type(edge_mesh_t) :: mesh
        character(len=*), parameter :: path = 'edge_divertor_obj_check.obj'
        integer :: faces(4, 6), unit, k, c, st
        real(dp) :: lo(3), hi(3), a(3), edge
        faces = reshape([1, 4, 3, 2, 5, 6, 7, 8, 1, 2, 6, 5, 2, 3, 7, 6, 3, 4, 8, 7, 4, 1, 5, &
            8], [4, 6])
        open (newunit=unit, file=path, status='replace', action='write')
        write (unit, '(a)') '# hollow box'
        do c = 1, 2
            lo = merge([1.0_dp, -1.0_dp, -1.0_dp], [1.2_dp, -0.8_dp, -0.8_dp], c == 1)
            hi = merge([3.0_dp, 1.0_dp, 1.0_dp], [2.8_dp, 0.8_dp, 0.8_dp], c == 1)
            do k = 0, 7
                write (unit, '(a,3f6.2)') 'v ', merge(hi(1), lo(1), btest(k, 0) .neqv. &
                    btest(k, 1)), merge(hi(2), lo(2), btest(k, 1)), merge(hi(3), lo(3), &
                    btest(k, 2))
            end do
            do k = 1, 6
                if (c == 1) then
                    write (unit, '(a,4(i0,"/1/1 "))') 'f ', faces(:, k)
                else
                    write (unit, '(a,4(i0,"//1 "))') 'f ', faces(4:1:-1, k) + 8
                end if
            end do
        end do
        close (unit)
        call mesh_add_obj(mesh, 2, path, 0.3_dp, st)
        open (newunit=unit, file=path)
        close (unit, status='delete')
        call require(st == 0, 'OBJ read')
        call mesh_finalize(mesh, 16)
        edge = 0
        do k = 1, mesh%ntri
            associate (v => mesh%v(:, :, k))
                edge = max(edge, norm2(v(:, 2) - v(:, 1)), norm2(v(:, 3) - v(:, 2)), &
                    norm2(v(:, 1) - v(:, 3)))
            end associate
        end do
        a = matmul(mesh%normal, mesh%area)
        print '(a,i0,a,f8.4,a,es10.2)', 'OBJ hollow box: ', mesh%nstrip, ' strips, area ', &
            sum(mesh%area), ', |sum of n dA|', norm2(a)
        call require(mesh%ntri == mesh%nstrip .and. edge <= 0.3_dp, 'refinement')
        call require(abs(sum(mesh%area) - (24 + 6*1.6_dp**2)) < 1e-12_dp .and. &
            norm2(a) < 1e-12_dp, 'area and closure')
        call require(mesh_inside(mesh, [2.0_dp, 0.1_dp, 0.05_dp]), 'cavity inside')
        call require(.not. mesh_inside(mesh, [1.1_dp, 0.1_dp, 0.05_dp]), 'wall outside')
        call require(.not. mesh_inside(mesh, [3.5_dp, 0.1_dp, 0.05_dp]), 'beyond outside')
        call require(.not. mesh_inside(mesh, [0.5_dp, 0.1_dp, 0.05_dp]), 'towards axis outside')
    end subroutine obj_check

    ! Small single-null case: particle balance and, without collisions, the
    ! energy balance of the guiding-centre motion in the static field.
    subroutine balance_check()
        type(edge_solovev_t) :: sv
        type(edge_mesh_t) :: mesh
        type(b1_t) :: b
        type(edge_bg3d_t) :: bg
        type(wall3d_t) :: c
        type(wall3d_result_t) :: res
        real(dp), allocatable :: r(:), z(:)
        real(dp) :: wall(2, 8), eout
        integer :: k, st, ends
        call fit(sv, SOLOVEV_SN, 0.0_dp)
        wall = reshape([1.0_dp, -1.25_dp, 1.4_dp, -1.25_dp, 1.48_dp, -1.25_dp, 1.85_dp, -1.25_dp, &
            2.35_dp, -0.6_dp, 2.35_dp, 1.1_dp, 1.0_dp, 1.1_dp, 1.0_dp, -1.25_dp], [2, 8])
        call mesh_add_revolution(mesh, 1, wall, 0.0_dp, 2*pi, 90)
        call mesh_finalize(mesh, 32)
        r = [(1.0_dp + 1.35_dp*k/23, k=0, 23)]
        z = [(-1.25_dp + 2.35_dp*k/39, k=0, 39)]
        b = b1_t(n_sep=1e19_dp, q_sep=1e8_dp, lambda_n=0.01_dp, lambda_q=0.01_dp)
        call bg3d_build(bg, sv, mesh, b, r, z, 4, 2*pi/360, 100.0_dp, 30.0_dp, st)
        call require(st == BG3D_OK, 'background')
        call require(count(bg%open(:, 1, :)) > 0 .and. count(bg%inside(:, 1, :) .and. &
            .not. bg%open(:, 1, :)) > 0, 'open and closed nodes')
        c = wall3d_t(n_sep=1e19_dp, lambda_n=0.01_dp, rho_birth=0.05_dp, collisions=.false., &
            t_max=1e-3_dp)
        call wall3d_run(c, sv, mesh, bg, 200, 0.02_dp, 7_int64, res, st)
        call require(st == W3D_OK .and. res%stuck == 0, 'Monte Carlo')
        ends = nint(sum(res%tri(1, :)) + sum(res%other(1, :)))
        call require(ends == res%markers, 'particle balance')
        eout = sum(res%tri(2, :)) + sum(res%other(2, :))
        print '(a,es10.2)', 'collisionless energy out/birth - 1:', eout/res%birth_energy - 1
        call require(abs(eout/res%birth_energy - 1) < 1e-6_dp, 'energy balance')
        c%collisions = .true.
        call wall3d_run(c, sv, mesh, bg, 200, 0.05_dp, 8_int64, res, st)
        ends = nint(sum(res%tri(1, :)) + sum(res%other(1, :)))
        call require(st == W3D_OK .and. ends == res%markers, 'particle balance with collisions')
    end subroutine balance_check

    subroutine require(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (.not. ok) then
            print '(a)', 'FAILED: '//what
            error stop 1
        end if
    end subroutine require
end program test_edge_divertor
