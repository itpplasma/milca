program test_coils_3d
    !! K-C1 oracles: segment Biot-Savart field and vector potential against
    !! quadrature, curl A = B, polygon ring against
    !! the on-axis ring formula, div/curl of the field, toroidal selection rules,
    !! Fourier synthesis against the direct 3D field and thread invariance.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_coils_3d
    use, intrinsic :: ieee_exceptions, only: ieee_set_flag, ieee_get_flag, &
        ieee_invalid, ieee_divide_by_zero
!$  use omp_lib
    implicit none
    real(dp), parameter :: pi = 3.14159265358979323846_dp
    integer :: failures = 0

    call test_segment_quadrature()
    call test_segment_reference()
    call test_square_centre()
    call test_segment_domain()
    call test_ring_on_axis()
    call test_div_curl()
    call test_segment_potential()
    call test_curl_a()
    call test_b_jacobian()
    call test_second_derivatives()
    call test_segment_taylor()
    call test_selection_and_synthesis()
    if (failures > 0) then
        print '(a,i0,a)', 'test_coils_3d: ', failures, ' failure(s)'
        error stop 1
    end if
    print '(a)', 'test_coils_3d: all passed'

contains

    subroutine check(name, value, limit)
        character(len=*), intent(in) :: name
        real(dp), intent(in) :: value, limit
        logical :: ok
        ok = value <= limit
        print '(a,a,es12.4,a,es10.2,a)', merge('ok   ', 'FAIL ', ok), name, value, &
            ' (limit ', limit, ')'
        if (.not. ok) failures = failures + 1
    end subroutine

    subroutine gauss_legendre(n, x, w)
        integer, intent(in) :: n
        real(dp), intent(out) :: x(n), w(n)
        integer :: i, it
        real(dp) :: z, p1, p2, p3, pp
        integer :: j
        do i = 1, n
            z = cos(pi*(i - 0.25_dp)/(n + 0.5_dp))
            do it = 1, 100
                p1 = 1; p2 = 0
                do j = 1, n
                    p3 = p2; p2 = p1
                    p1 = ((2*j - 1)*z*p2 - (j - 1)*p3)/j
                end do
                pp = n*(z*p1 - p2)/(z*z - 1)
                z = z - p1/pp
                if (abs(p1/pp) < 1.0e-16_dp) exit
            end do
            x(i) = z
            w(i) = 2/((1 - z*z)*pp*pp)
        end do
    end subroutine

    subroutine test_segment_quadrature()
        real(dp) :: x(64), w(64), a(3), l(3), p(3), b(3), bq(3), r(3), err, scale
        integer :: i, trial
        call gauss_legendre(64, x, w)
        err = 0
        scale = 0
        do trial = 1, 5
            a = [1.0_dp, -0.4_dp, 0.2_dp*trial]
            l = [0.3_dp, 0.8_dp, -0.5_dp + 0.1_dp*trial]
            p = [0.2_dp*trial, 0.9_dp, 1.5_dp - 0.3_dp*trial]
            bq = 0
            do i = 1, 64
                r = p - (a + l*(x(i) + 1)/2)
                bq = bq + w(i)/2*cross3(l, r)/norm2(r)**3
            end do
            bq = bq*coil_mu0/(4*pi)
            b = segment_b(a, l, p)
            err = max(err, norm2(b - bq))
            scale = max(scale, norm2(bq))
        end do
       call check('segment vs 64-pt Gauss quadrature (relative)', err/scale, 1.0e-13_dp)
    end subroutine

    subroutine test_segment_reference()
        ! Generated segment field against the unit-vector form
        ! B = mu0/(4 pi) (lh x r1)/|lh x r1|^2 (lh.r1/|r1| - lh.r2/|r2|),
        ! from near the supporting line to far away, and zero on the line.
        ! Both forms lose eps |r1|/d to cancellation in lh x r1 at distance
        ! d from the line and eps kappa, kappa = (|t1| + |t2|)/|t1 - t2|, in
        ! t1 - t2 = lh.r1/|r1| - lh.r2/|r2| far away; the error is measured
        ! in units of their sum.
        real(dp) :: a(3), l(3), p(3), b(3), r1(3), r2(3), lh(3), c(3), bref(3)
        real(dp) :: err, t1, t2, jl(3, 3)
        integer :: trial
        err = 0
        do trial = 1, 200
            a = [sin(1.1_dp*trial), cos(2.3_dp*trial), sin(0.7_dp*trial)]
            l = [0.3_dp + 0.2_dp*cos(trial*1.7_dp), 0.8_dp*sin(trial*0.3_dp), &
                -0.5_dp + 0.1_dp*cos(trial*0.9_dp)]
            p = a + 0.5_dp*l + 10.0_dp**(-4 + 6*mod(trial, 7)/6.0_dp) &
                *[cos(3.1_dp*trial), sin(3.1_dp*trial), cos(0.4_dp*trial)]
            r1 = p - a; r2 = r1 - l
            lh = l/norm2(l)
            c = cross3(lh, r1)
            t1 = dot_product(lh, r1)/norm2(r1); t2 = dot_product(lh, r2)/norm2(r2)
            bref = coil_mu0/(4*pi)*c/dot_product(c, c)*(t1 - t2)
            b = segment_b(a, l, p)
            err = max(err, norm2(b - bref)/norm2(bref)/(epsilon(1.0_dp)* &
                (norm2(r1)/norm2(c) + (abs(t1) + abs(t2))/abs(t1 - t2))))
        end do
        call check('segment vs unit-vector form, 200 points (conditioning units)', &
                   err, 16.0_dp)
        ! past the end on the supporting line B vanishes to the rounding of
        ! the point and dB/dx does not
        call segment_b_jacobian(a, l, a + 2.5_dp*l, b, jl)
        call check('segment field on the supporting line / (|dB/dx| |r1| eps)', &
            norm2(b)/(norm2(jl)*norm2(2.5_dp*l)*epsilon(1.0_dp)), 4.0_dp)
    end subroutine

    subroutine test_segment_domain()
        real(dp) :: b(3)
        logical :: raised(2)
        integer :: point
        do point = 0, 2
            call ieee_set_flag([ieee_invalid, ieee_divide_by_zero], .false.)
            b = segment_b([0.0_dp, 0.0_dp, 0.0_dp], [1.0_dp, 0.0_dp, 0.0_dp], &
                [real(point, dp), 0.0_dp, 0.0_dp])
            call ieee_get_flag([ieee_invalid, ieee_divide_by_zero], raised)
            if (any(raised)) error stop 'segment domain guard evaluated singular field'
            call check('segment domain guard', norm2(b), 0.0_dp)
        end do
    end subroutine

    subroutine test_square_centre()
        ! Square loop of side s at its centre: B = 2 sqrt(2) mu0 I/(pi s).
        type(coil_set_t) :: set
        real(dp), parameter :: s = 0.7_dp
        real(dp) :: pts(3, 4), b(3), exact
        integer :: st
        pts = reshape([s/2, -s/2, 0.3_dp, s/2, s/2, 0.3_dp, -s/2, s/2, 0.3_dp, &
            -s/2, -s/2, 0.3_dp], [3, 4])
        call coil_set_from_polylines(set, [4], pts, status=st)
        if (st /= 0) error stop 'square'
        call coil_set_b_cart(set, [1.0_dp], [0.0_dp, 0.0_dp, 0.3_dp], b)
        exact = 2*sqrt(2.0_dp)*coil_mu0/(pi*s)
        call check('square loop centre field (relative)', &
                   norm2(b - [0.0_dp, 0.0_dp, exact])/exact, 1.0e-14_dp)
    end subroutine

    pure function cross3(u, v) result(w)
        real(dp), intent(in) :: u(3), v(3)
        real(dp) :: w(3)
        w = [u(2)*v(3) - u(3)*v(2), u(3)*v(1) - u(1)*v(3), u(1)*v(2) - u(2)*v(1)]
    end function

    subroutine ring_set(set, n, rho, z0)
        type(coil_set_t), intent(out) :: set
        integer, intent(in) :: n
        real(dp), intent(in) :: rho, z0
        real(dp) :: pts(3, n)
        integer :: i, st
        do i = 1, n
            pts(:, i) = [rho*cos(2*pi*(i - 1)/n), rho*sin(2*pi*(i - 1)/n), z0]
        end do
        call coil_set_from_polylines(set, [n], pts, status=st)
        if (st /= 0) error stop 'ring'
    end subroutine

    subroutine test_ring_on_axis()
        type(coil_set_t) :: set
        real(dp) :: b(3), exact, e1, e2, p(3)
        real(dp), parameter :: rho = 2.0_dp, z = 1.3_dp
        p = [0.0_dp, 0.0_dp, 0.0_dp]
        exact = coil_mu0*rho**2/(2*(rho**2 + z**2)**1.5_dp)
        call ring_set(set, 64, rho, z)
        call coil_set_b_cart(set, [1.0_dp], p, b)
        e1 = abs(b(3) - exact)/exact
        call ring_set(set, 128, rho, z)
        call coil_set_b_cart(set, [1.0_dp], p, b)
        e2 = abs(b(3) - exact)/exact
        call check('polygon ring on axis, N=128', e2, 2.0e-4_dp)
        ! inscribed N-gon: error is O(N^-2)
        call check('polygon ring N^-2 convergence (4 - e1/e2 deviation)', &
                   abs(e1/e2 - 4), 0.05_dp)
    end subroutine

    subroutine test_segment_potential()
        real(dp) :: x(64), w(64), a(3), l(3), p(3), av(3), aq(3), err, scale
        integer :: i, trial
        call gauss_legendre(64, x, w)
        err = 0
        scale = 0
        do trial = 1, 5
            a = [1.0_dp, -0.4_dp, 0.2_dp*trial]
            l = [0.3_dp, 0.8_dp, -0.5_dp + 0.1_dp*trial]
            p = [0.2_dp*trial, 0.9_dp, 1.5_dp - 0.3_dp*trial]
            aq = 0
            do i = 1, 64
                aq = aq + w(i)/2*l/norm2(p - (a + l*(x(i) + 1)/2))
            end do
            aq = aq*coil_mu0/(4*pi)
            av = segment_a(a, l, p)
            err = max(err, norm2(av - aq))
            scale = max(scale, norm2(aq))
        end do
        call check('segment A vs 64-pt Gauss quadrature (relative)', err/scale, &
                   1.0e-13_dp)
    end subroutine

    subroutine test_curl_a()
        ! The closed-form A and B are independent formulas; curl A = B links them.
        ! Limit per point: the stencil truncation (curl_2h - curl_h)/15
        ! (Richardson, fourth order) plus its rounding 3 gamma S/h, from the
        ! weights 18/12 per derivative, two derivatives per component and the
        ! sum S of the nseg segment terms |A_s|, gamma = (nseg + 10) 2^-53.
        type(coil_set_t) :: set
        real(dp) :: w(9), p(3), h, b(3), curla(3), coarse(3), terms, limit, ratio
        integer :: trial, seg
        call tilted_coil_set(set, 9)
        w = 1.0e4_dp
        h = 2.5e-4_dp
        ratio = 0
        do trial = 1, 4
            p = [6.1_dp + 0.4_dp*trial, 1.7_dp - 0.5_dp*trial, 0.8_dp + 0.3_dp*trial]
            curla = stencil_curl(set, w, p, h)
            coarse = stencil_curl(set, w, p, 2*h)
            call coil_set_b_cart(set, w, p, b)
            terms = 0
            do seg = 1, set%nseg
                terms = terms + w(1)*norm2(segment_a(set%a(:, seg), set%l(:, seg), p))
            end do
            limit = norm2(coarse - curla)/15 &
                    + 3*(set%nseg + 10)*epsilon(1.0_dp)/2*terms/h
            print '(a,i0,3es11.3)', '  curl A point, error, limit, |B| (T): ', &
                trial, norm2(curla - b), limit, norm2(b)
            ratio = max(ratio, norm2(curla - b)/limit)
        end do
        call check('|curl A - B| / stencil limit', ratio, 1.0_dp)
    end subroutine

    function stencil_curl(set, w, p, step) result(curl)
        type(coil_set_t), intent(in) :: set
        real(dp), intent(in) :: w(:), p(3), step
        real(dp) :: curl(3), g(3, 3), ap(3), am(3), ap2(3), am2(3)
        real(dp), parameter :: e(3, 3) = reshape([1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
        integer :: i
        do i = 1, 3
            call coil_set_a_cart(set, w, p + step*e(:, i), ap)
            call coil_set_a_cart(set, w, p - step*e(:, i), am)
            call coil_set_a_cart(set, w, p + 2*step*e(:, i), ap2)
            call coil_set_a_cart(set, w, p - 2*step*e(:, i), am2)
            g(:, i) = (8*(ap - am) - (ap2 - am2))/(12*step)
        end do
        curl = [g(3, 2) - g(2, 3), g(1, 3) - g(3, 1), g(2, 1) - g(1, 2)]
    end function

    subroutine test_b_jacobian()
        ! Exact gradient of the coil field against central differences, and
        ! the vacuum identities div B = 0 and curl B = 0 of the closed loops
        ! to rounding of the segment sum. Step 3e-6 m: the difference error
        ! is 5e-9 at 1e-5 m (truncation) and 2e-9 at 1e-6 m (rounding of
        ! the cancelling segment sum), 1e-9 here.
        type(coil_set_t) :: set
        real(dp) :: w(9), p(3), h, b(3), bj(3), jac(3, 3), fd(3, 3), bp(3), bm(3)
        real(dp) :: js(3, 3), terms, fd_err, div_err, curl_err
        integer :: trial, i, k, s
        call tilted_coil_set(set, 9)
        w = [(1.0e4_dp*(1 + 0.1_dp*k), k=1, 9)]
        h = 3.0e-6_dp
        fd_err = 0; div_err = 0; curl_err = 0
        do trial = 1, 6
            p = [6.1_dp + 0.4_dp*trial, 1.7_dp - 0.5_dp*trial, 0.8_dp + 0.3_dp*trial]
            call coil_set_b_jacobian(set, w, p, bj, jac)
            call coil_set_b_cart(set, w, p, b)
            fd_err = max(fd_err, norm2(bj - b)/norm2(b))
            do i = 1, 3
                call coil_set_b_cart(set, w, p + h*unit(i), bp)
                call coil_set_b_cart(set, w, p - h*unit(i), bm)
                fd(:, i) = (bp - bm)/(2*h)
            end do
            fd_err = max(fd_err, maxval(abs(jac - fd))/maxval(abs(fd)))
            terms = 0
            do k = 1, set%ncoil
                do s = set%first(k), set%first(k + 1) - 1
                    call segment_b_jacobian(set%a(:, s), set%l(:, s), p, b, js)
                    terms = terms + w(k)*maxval(abs(js))
                end do
            end do
            div_err = max(div_err, abs(jac(1, 1) + jac(2, 2) + jac(3, 3))/terms)
            curl_err = max(curl_err, maxval(abs(jac - transpose(jac)))/terms)
        end do
        call check('coil field Jacobian vs central differences (relative)', fd_err, &
                   1.0e-8_dp)
        call check('div B from the Jacobian / sum of segment terms', div_err, 1.0e-14_dp)
        call check('curl B from the Jacobian / sum of segment terms', curl_err, 1.0e-14_dp)
    end subroutine

    subroutine test_second_derivatives()
        ! d2B/dx2 and d2A/dx2 against central differences of the exact
        ! Jacobians (step 1e-5 m), the Hessian path's B and dB/dx against
        ! the first-order path, and the closed-loop identities: curl A = B
        ! and curl dA/dx = dB/dx, div B = 0 differentiated once.
        type(coil_set_t) :: set
        real(dp) :: w(9), p(3), h, b(3), jb(3, 3), hb(3, 3, 3), b1(3), jb1(3, 3)
        real(dp) :: av(3), ja(3, 3), ha(3, 3, 3), jp(3, 3), jm(3, 3), bc(3)
        real(dp) :: fdb, fda, path, curl, curl_j, div_j, curla(3), curlja(3, 3)
        integer :: trial, i
        call tilted_coil_set(set, 9)
        w = [(1.0e4_dp*(1 + 0.1_dp*i), i=1, 9)]
        h = 1.0e-5_dp
        fdb = 0; fda = 0; path = 0; curl = 0; curl_j = 0; div_j = 0
        do trial = 1, 6
            p = [6.1_dp + 0.4_dp*trial, 1.7_dp - 0.5_dp*trial, 0.8_dp + 0.3_dp*trial]
            call coil_set_b_jacobian(set, w, p, b, jb, hb)
            call coil_set_b_jacobian(set, w, p, b1, jb1)
            path = max(path, maxval(abs(b - b1))/maxval(abs(b1)), &
                maxval(abs(jb - jb1))/maxval(abs(jb1)))
            call coil_set_a_jacobian(set, w, p, av, ja, ha)
            do i = 1, 3
                call coil_set_b_jacobian(set, w, p + h*unit(i), b1, jp)
                call coil_set_b_jacobian(set, w, p - h*unit(i), b1, jm)
                fdb = max(fdb, maxval(abs(hb(:, :, i) - (jp - jm)/(2*h)))/maxval(abs(hb)))
                call coil_set_a_jacobian(set, w, p + h*unit(i), b1, jp)
                call coil_set_a_jacobian(set, w, p - h*unit(i), b1, jm)
                fda = max(fda, maxval(abs(ha(:, :, i) - (jp - jm)/(2*h)))/maxval(abs(ha)))
                ! d/dx_i of div B
                div_j = max(div_j, abs(hb(1, 1, i) + hb(2, 2, i) + hb(3, 3, i)) &
                    /maxval(abs(hb)))
                ! curl of dA/dx_i against dB/dx_i
                curlja(:, i) = [ha(3, 2, i) - ha(2, 3, i), ha(1, 3, i) - ha(3, 1, i), &
                    ha(2, 1, i) - ha(1, 2, i)]
            end do
            curla = [ja(3, 2) - ja(2, 3), ja(1, 3) - ja(3, 1), ja(2, 1) - ja(1, 2)]
            call coil_set_b_cart(set, w, p, bc)
            curl = max(curl, maxval(abs(curla - bc))/maxval(abs(bc)))
            curl_j = max(curl_j, maxval(abs(curlja - jb))/maxval(abs(jb)))
        end do
        call check('d2B/dx2 vs differences of dB/dx (relative)', fdb, 1.0e-7_dp)
        call check('d2A/dx2 vs differences of dA/dx (relative)', fda, 1.0e-7_dp)
        call check('B, dB/dx of the second-order leaf vs first order', path, 1.0e-13_dp)
        call check('curl A - B from dA/dx (relative)', curl, 1.0e-13_dp)
        call check('curl dA/dx - dB/dx (relative)', curl_j, 1.0e-13_dp)
        call check('grad div B from d2B/dx2 (relative)', div_j, 1.0e-13_dp)
    end subroutine

    subroutine test_segment_taylor()
        ! Taylor remainder r(t) = |B(p + t v) - B - t J v - t^2/2 H[v, v]| of
        ! one segment of length L at t = 2e-3 and 1e-3 of the distance s to
        ! the nearer end: log2 r(t)/r(t/2) = 3 when J and H are the
        ! derivatives of B. Points past the end at rho from the supporting
        ! line, where l.r1/|r1| - l.r2/|r2| cancels to (rho/s)^2, on it, and
        ! one off it.
        real(dp), parameter :: len = 0.036_dp, l(3) = [len, 0.0_dp, 0.0_dp]
        real(dp), parameter :: q(3, 5) = reshape([4.0_dp, 1.0e-3_dp, 5.0e-4_dp, &
            4.0_dp, 1.0e-5_dp, 5.0e-6_dp, 14.0_dp, 1.0e-4_dp, 5.0e-5_dp, &
            4.0_dp, 0.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 0.3_dp], [3, 5])
        real(dp) :: p(3), v(3, 2), b(3), j(3, 3), h(3, 3, 3), r(2), t, worst
        integer :: k, d, m
        v(:, 1) = [0.48_dp, -0.6_dp, 0.64_dp]
        v(:, 2) = [-0.36_dp, 0.48_dp, 0.8_dp]
        worst = 0
        do k = 1, size(q, 2)
            p = len*q(:, k)
            call segment_b_jacobian([0.0_dp, 0.0_dp, 0.0_dp], l, p, b, j, h)
            do d = 1, 2
                do m = 1, 2
                    t = 2.0e-3_dp*min(norm2(p), norm2(p - l))/m
                    r(m) = norm2(segment_b([0.0_dp, 0.0_dp, 0.0_dp], l, p + t*v(:, d)) &
                        - b - t*matmul(j, v(:, d)) &
                        - t**2/2*matmul(reshape(h, [3, 9]), [v(:, d)*v(1, d), &
                        v(:, d)*v(2, d), v(:, d)*v(3, d)]))
                end do
                worst = max(worst, abs(log(r(1)/r(2))/log(2.0_dp) - 3))
            end do
        end do
        call check('segment field Taylor remainder order - 3', worst, 0.05_dp)
    end subroutine

    pure function unit(i) result(e)
        integer, intent(in) :: i
        real(dp) :: e(3)
        e = 0; e(i) = 1
    end function

    subroutine tilted_coil_set(set, ncopy)
        !! ncopy exact 40-degree rotated copies of one nonplanar loop near R = 8.
        type(coil_set_t), intent(out) :: set
        integer, intent(in) :: ncopy
        real(dp) :: base(3, 12), pts(3, 12*ncopy), c, s, ang
        integer :: i, k, st, npts(ncopy)
        do i = 1, 12
            ang = 2*pi*(i - 1)/12
            base(:, i) = [8.0_dp + 0.45_dp*cos(ang) + 0.05_dp*sin(2*ang), &
                          0.35_dp*sin(ang), 2.5_dp + 0.4_dp*sin(ang) + 0.1_dp*cos(ang)]
        end do
        do k = 1, ncopy
            ang = 2*pi*(k - 1)/ncopy
            c = cos(ang); s = sin(ang)
            do i = 1, 12
                pts(:, 12*(k - 1) + i) = [c*base(1, i) - s*base(2, i), &
                                          s*base(1, i) + c*base(2, i), base(3, i)]
            end do
            npts(k) = 12
        end do
        call coil_set_from_polylines(set, npts, pts, status=st)
        if (st /= 0) error stop 'tilted'
    end subroutine

    subroutine test_div_curl()
        type(coil_set_t) :: set
        real(dp) :: w(9), p(3), h, g(3, 3), bp(3), bm(3), bmag, divb, curlb(3)
        real(dp), parameter :: e(3, 3) = reshape([1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
        integer :: i
        call tilted_coil_set(set, 9)
        w = 1.0e4_dp
        p = [6.1_dp, 1.7_dp, 0.8_dp]
        h = 1.0e-3_dp
        do i = 1, 3
            call coil_set_b_cart(set, w, p + h*e(:, i), bp)
            call coil_set_b_cart(set, w, p - h*e(:, i), bm)
            g(:, i) = (bp - bm)/(2*h)         ! g(c, i) = dB_c / dx_i
        end do
        call coil_set_b_cart(set, w, p, bp)
        bmag = norm2(bp)
        divb = g(1, 1) + g(2, 2) + g(3, 3)
        curlb = [g(3, 2) - g(2, 3), g(1, 3) - g(3, 1), g(2, 1) - g(1, 2)]
        call check('div B / (|B| / 1 m)', abs(divb)/bmag, 1.0e-6_dp)
        call check('|curl B| / (|B| / 1 m)', norm2(curlb)/bmag, 1.0e-6_dp)
    end subroutine

    subroutine test_selection_and_synthesis()
        integer, parameter :: nphi = 256, nmode = 128
        type(coil_set_t) :: set
       real(dp) :: w(9), rz(2, 3), amp(0:nmode - 1), off, on, phi, b3(3), bsyn(3), bd(3)
        real(dp) :: err, bmag, cyl(3)
        complex(dp) :: bn(3, nmode, 3), bn1(3, nmode, 3)
        integer :: modes(nmode), k, ip, im, st, i
        real(dp) :: i0, th(9)
        call tilted_coil_set(set, 9)
        i0 = 9.0e4_dp
        do k = 1, 9
            th(k) = 2*pi*(k - 1)/9
            w(k) = i0*cos(3*th(k) + 0.3_dp)
        end do
        modes = [(i, i=0, nmode - 1)]
        rz = reshape([6.0_dp, 0.5_dp, 6.4_dp, -0.3_dp, 5.2_dp, 1.0_dp], [2, 3])
        call coil_set_modes(set, w, rz, nphi, modes, bn, st)
        if (st /= 0) error stop 'modes'
        ! selection rule: only n = 3, 6 (mod 9) survive for a cos(3 phi) pattern
        off = 0; on = 0
        do ip = 1, 3
            do im = 1, nmode
                amp(im - 1) = maxval(abs(bn(:, im, ip)))
            end do
            do im = 0, nmode - 1
                if (mod(im, 9) == 3 .or. mod(im, 9) == 6) then
                    on = max(on, amp(im)/maxval(amp))
                else
                    off = max(off, amp(im)/maxval(amp))
                end if
            end do
        end do
        call check('non-selected n amplitude / max (roundoff)', off, 1.0e-13_dp)
        call check('selected modes are populated (inverted: 1 if max<0.5)', &
                   merge(0.0_dp, 1.0_dp, on > 0.5_dp), 0.5_dp)
        call check('n=3,6,12 nonzero (inverted)', merge(0.0_dp, 1.0_dp, &
                           minval([maxval(abs(bn(:, 4, 1))), maxval(abs(bn(:, 7, 1))), &
                                       maxval(abs(bn(:, 13, 1)))]) > 1.0e-9_dp), 0.5_dp)
        ! synthesis against the direct field at off-grid angles
        err = 0
        do ip = 1, 3
            do k = 1, 7
                phi = 0.1_dp + 0.9_dp*k
                bsyn = coil_synthesis(bn(:, :, ip), modes, phi)
                call coil_set_b_cart(set, w, [rz(1, ip)*cos(phi), rz(1, ip)*sin(phi), &
                                              rz(2, ip)], b3)
        cyl = [b3(1)*cos(phi) + b3(2)*sin(phi), -b3(1)*sin(phi) + b3(2)*cos(phi), b3(3)]
                bd = cyl
                bmag = norm2(bd)
                err = max(err, norm2(bsyn - bd)/bmag)
            end do
        end do
        call check('Fourier synthesis vs direct Biot-Savart (relative)', err, 1.0e-8_dp)
        ! thread invariance
!$      call omp_set_num_threads(1)
        call coil_set_modes(set, w, rz, nphi, modes, bn, st)
!$      call omp_set_num_threads(4)
        call coil_set_modes(set, w, rz, nphi, modes, bn1, st)
        call check('thread invariance max|diff| (1 vs 4 threads)', &
                   maxval(abs(bn - bn1)), 0.0_dp)
    end subroutine

end program
