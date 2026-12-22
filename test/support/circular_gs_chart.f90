module circular_gs_chart
    ! Reference equilibrium for the toroidal benchmarks: the circular
    ! fixed-boundary Grad-Shafranov problem solved spectrally, and its PEST
    ! chart for milca_ideal_flux (docs/stability-benchmarks.md; internal kink of Kerner et al. 1998, Sect. 5).
    !
    ! Units mu0 = 1, minor radius a = 1, major radius R0, vacuum field
    ! F0/R0 = 1. With psi the poloidal flux per radian, B = grad phi x grad psi
    ! + F grad phi, psi = Psi u, u = -1 on the magnetic axis and 0 on the wall
    ! r = 1, psibar = 1 + u, and the profiles
    !     p = p0 (1 - psibar),  d(F^2/2)/dpsibar = -k G(psibar),
    !     G = c0 + c1 psibar,
    ! the equation Delta* psi = -R^2 dp/dpsi - F dF/dpsi becomes
    !     Delta* u = lambda (b R^2 + G(1 + u)),  lambda = k/Psi^2, b = p0/k,
    ! linear in u for fixed lambda; lambda follows from u(axis) = -1. In polar
    ! coordinates about the geometric centre, R = R0 + r cos t, Z = r sin t,
    !     Delta* u = u_rr + u_r/r + u_tt/r^2 - (cos t u_r - sin t u_t/r)/R,
    ! collocated on Chebyshev points in r in [-1, 1] (u(-r, t) = u(r, t + pi),
    ! Trefethen, Spectral Methods in MATLAB, Program 29) times a uniform
    ! angle grid. Psi then sets q on the axis, F^2 = F0^2 + 2 k int_psibar^1 G.
    !
    ! Chart: rho = sqrt(psibar), theta the PEST angle about the axis, zeta =
    ! phi. On Chebyshev-Gauss nodes in s = rho^2 each surface is traced along
    ! rays from the axis; q = (1/2 pi) oint F rho'/(R psi_rho') d alpha and the
    ! PEST angle are periodic quadratures, R and Z Fourier series in theta
    ! whose coefficients, divided by rho^k with k = min(m, 2 - mod(m, 2)), and
    ! q are Chebyshev series in s.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_ideal_flux, only: flux_equilibrium_t, flux_point_t
    implicit none
    private
    public :: circular_gs_t, circular_gs_solve, circular_gs_eval, &
        circular_gs_field, gs_chart_t, gs_chart_init, gs_chart_position, &
        cheb_eval

    real(dp), parameter :: pi = acos(-1.0_dp)

    type :: circular_gs_t
        real(dp) :: r0 = 10, b = 0, c0 = 1, c1 = -1, q0 = 0.9_dp
        integer :: nr = 0, nt = 0
        real(dp) :: lambda = 0, raxis = 0, psi_scale = 1, k = 0, p0 = 0, f0 = 0
        !> Chebyshev (in r on [-1, 1]) coefficients of the cos and sin
        !> harmonics of u, and of u_r and u_rr: coef(0:nr, 0:nt/2, 2, 0:2).
        real(dp), allocatable :: coef(:, :, :, :)
    end type circular_gs_t

    type, extends(flux_equilibrium_t) :: gs_chart_t
        type(circular_gs_t) :: gs
        integer :: mmax = 0, ns = 0
        real(dp) :: psi_sign = 1, iota_sign = 1, density = 1
        !> Chebyshev coefficients in t = 2 s - 1 of R_m/rho^k (cos), Z_m/rho^k
        !> (sin), m = 0..mmax, then q and r_eq = sqrt(area/pi):
        !> cs(0:ns-1, 2 mmax + 4, 0:2) with the s derivatives in the last index.
        real(dp), allocatable :: cs(:, :, :)
    contains
        procedure :: evaluate => gs_chart_evaluate
    end type gs_chart_t

    interface
        subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
            import :: dp
            integer, intent(in) :: n, nrhs, lda, ldb
            real(dp), intent(inout) :: a(lda, *), b(ldb, *)
            integer, intent(out) :: ipiv(*), info
        end subroutine dgesv
    end interface
contains
    subroutine circular_gs_solve(gs, nr, nt, status)
        ! nr odd (Chebyshev degree), nt even (angles).
        type(circular_gs_t), intent(inout) :: gs
        integer, intent(in) :: nr, nt
        integer, intent(out) :: status
        real(dp) :: x(0:nr), d1(0:nr, 0:nr), d2(0:nr, 0:nr), t(0:nt - 1)
        real(dp) :: f1(0:nt - 1, 0:nt - 1), f2(0:nt - 1, 0:nt - 1)
        real(dp), allocatable :: lop(:, :), a(:, :), rhs(:), u(:), big(:, :), res(:), &
            wts(:)
        real(dp) :: h, r, ct, st, rr, um, lm, src
        integer, allocatable :: ipiv(:), piv2(:)
        integer :: nh, n, i, j, k, l, row, col, it, info, ii, jj
        status = 1
        if (mod(nr, 2) /= 1 .or. mod(nt, 2) /= 0 .or. nr < 5 .or. nt < 4) return
        gs%nr = nr; gs%nt = nt
        call cheb_matrix(nr, x, d1)
        d2 = matmul(d1, d1)
        h = 2*pi/nt
        do j = 0, nt - 1
            t(j) = h*j
        end do
        f1 = 0; f2 = 0
        do j = 0, nt - 1
            do l = 0, nt - 1
                if (j == l) then
                    f2(j, l) = -pi**2/(3*h**2) - 1.0_dp/6
                else
                    f1(j, l) = 0.5_dp*(-1)**(j - l)/tan((j - l)*h/2)
                    f2(j, l) = -0.5_dp*(-1)**(j - l)/sin((j - l)*h/2)**2
                end if
            end do
        end do
        nh = (nr - 1)/2; n = nh*nt
        allocate(lop(n, n), a(n, n), rhs(n), u(n), ipiv(n))
        lop = 0
        do j = 0, nt - 1
            ct = cos(t(j)); st = sin(t(j))
            do i = 1, nh
                r = x(i); rr = gs%r0 + r*ct
                row = idx(i, j)
                do k = 1, nr - 1
                    if (k <= nh) then
                        col = idx(k, j)
                    else
                        col = idx(nr - k, mod(j + nt/2, nt))
                    end if
                    lop(row, col) = lop(row, col) + d2(i, k) + (1/r - ct/rr)*d1(i, k)
                end do
                do l = 0, nt - 1
                    col = idx(i, l)
                    lop(row, col) = lop(row, col) + f2(j, l)/r**2 + st/(rr*r)*f1(j, l)
                end do
            end do
        end do
        ! Start: Delta* u = b R^2 + c0 scaled to u(axis) = -1, then Newton on
        ! (u, lambda) with the bordered row u(axis) = -1; the axis moves
        ! between steps (u is stationary there).
        do jj = 0, nt - 1
            do ii = 1, nh
                rhs(idx(ii, jj)) = gs%b*(gs%r0 + x(ii)*cos(t(jj)))**2 + gs%c0 + gs%c1/2
            end do
        end do
        a = lop
        call dgesv(n, 1, a, n, ipiv, rhs, n, info)
        if (info /= 0) return
        u = rhs
        call set_coefficients(gs, u, nh)
        call find_axis(gs, gs%raxis, um)
        u = -u/um; lm = -1/um
        allocate(big(n + 1, n + 1), res(n + 1), piv2(n + 1))
        do it = 1, 40
            call set_coefficients(gs, u, nh)
            call find_axis(gs, gs%raxis, um)
            wts = axis_weights(gs%raxis)
            big = 0
            big(1:n, 1:n) = lop
            do jj = 0, nt - 1
                do ii = 1, nh
                    row = idx(ii, jj)
                    src = gs%b*(gs%r0 + x(ii)*cos(t(jj)))**2 + gs%c0 + gs%c1*(1 + u(row))
                    big(row, row) = big(row, row) - lm*gs%c1
                    big(row, n + 1) = -src
                    res(row) = -(dot_product(lop(row, :), u) - lm*src)
                end do
            end do
            big(n + 1, 1:n) = wts
            res(n + 1) = -(dot_product(wts, u) + 1)
            call dgesv(n + 1, 1, big, n + 1, piv2, res, n + 1, info)
            if (info /= 0) return
            u = u + res(1:n); lm = lm + res(n + 1)
            if (maxval(abs(res(1:n))) < 1e-14_dp .and. it > 2) exit
        end do
        call set_coefficients(gs, u, nh)
        call find_axis(gs, gs%raxis, um)
        if (.not. abs(um + 1) < 1e-12_dp) return
        gs%lambda = lm
        status = 0
    contains
        integer function idx(i, j)
            integer, intent(in) :: i, j
            idx = j*nh + i
        end function idx

        function axis_weights(xa) result(w)
            ! u(xa, theta = 0) from the nodal values: the midplane is the
            ! Lobatto line, theta = 0 for x > 0 and theta = pi for x < 0;
            ! barycentric weights (-1)^k, halved at the ends.
            real(dp), intent(in) :: xa
            real(dp) :: w(n), bw(0:nr), tot
            integer :: kk
            tot = 0
            do kk = 0, nr
                bw(kk) = (-1)**kk*merge(0.5_dp, 1.0_dp, kk == 0 .or. kk == nr)/(xa - x(kk))
                tot = tot + bw(kk)
            end do
            w = 0
            do kk = 1, nr - 1
                if (kk <= nh) then
                    w(idx(kk, 0)) = w(idx(kk, 0)) + bw(kk)/tot
                else
                    w(idx(nr - kk, nt/2)) = w(idx(nr - kk, nt/2)) + bw(kk)/tot
                end if
            end do
        end function axis_weights
    end subroutine circular_gs_solve

    subroutine set_coefficients(gs, u, nh)
        ! Fourier in the angle, then Chebyshev (Lobatto) in r on [-1, 1] with
        ! u(-r, t) = u(r, t + pi): harmonic m has the parity (-1)^m in r.
        type(circular_gs_t), intent(inout) :: gs
        real(dp), intent(in) :: u(:)
        integer, intent(in) :: nh
        integer :: nr, nt, m, j, k, n, comp
        real(dp) :: fm(0:gs%nr), w, val
        nr = gs%nr; nt = gs%nt
        if (allocated(gs%coef)) deallocate(gs%coef)
        allocate(gs%coef(0:nr, 0:nt/2, 2, 0:2))
        gs%coef = 0
        do m = 0, nt/2
            do comp = 1, 2
                if (comp == 2 .and. (m == 0 .or. m == nt/2)) cycle
                fm = 0
                do k = 1, nh
                    val = 0
                    do j = 0, nt - 1
                        if (comp == 1) then
                            val = val + u(j*nh + k)*cos(m*2*pi*j/nt)
                        else
                            val = val + u(j*nh + k)*sin(m*2*pi*j/nt)
                        end if
                    end do
                    val = val*2/nt
                    if (m == 0 .or. m == nt/2) val = val/2
                    fm(k) = val
                    fm(nr - k) = (-1)**m*val
                end do
                ! Lobatto points x_k = cos(pi k/nr), fm(0) = fm(nr) = 0.
                do n = 0, nr
                    w = 0
                    do k = 0, nr
                        val = fm(k)*cos(pi*n*k/nr)
                        if (k == 0 .or. k == nr) val = val/2
                        w = w + val
                    end do
                    w = 2*w/nr
                    if (n == 0 .or. n == nr) w = w/2
                    gs%coef(n, m, comp, 0) = w
                end do
                call cheb_derivative(gs%coef(:, m, comp, 0), gs%coef(:, m, comp, 1))
                call cheb_derivative(gs%coef(:, m, comp, 1), gs%coef(:, m, comp, 2))
            end do
        end do
    end subroutine set_coefficients

    subroutine find_axis(gs, xaxis, umin)
        ! Minimum of u on the midplane, the Chebyshev series u(x, 0) on [-1, 1]
        ! (x < 0 is the inboard side).
        type(circular_gs_t), intent(in) :: gs
        real(dp), intent(out) :: xaxis, umin
        real(dp) :: c(0:gs%nr, 0:2), v(0:2), best, xx
        integer :: i, it
        do i = 0, 2
            c(:, i) = sum(gs%coef(:, :, 1, i), dim=2)
        end do
        best = huge(1.0_dp); xaxis = 0
        do i = -200, 200
            xx = 0.995_dp*i/200
            v(0) = cheb_eval(c(:, 0), xx)
            if (v(0) < best) then
                best = v(0); xaxis = xx
            end if
        end do
        do it = 1, 50
            v(1) = cheb_eval(c(:, 1), xaxis); v(2) = cheb_eval(c(:, 2), xaxis)
            xx = xaxis - v(1)/v(2)
            if (abs(xx - xaxis) < 1e-15_dp) exit
            xaxis = xx
        end do
        umin = cheb_eval(c(:, 0), xaxis)
    end subroutine find_axis

    subroutine circular_gs_eval(gs, rr, zz, u, ur, uz)
        ! u and its (R, Z) gradient at a point.
        type(circular_gs_t), intent(in) :: gs
        real(dp), intent(in) :: rr, zz
        real(dp), intent(out) :: u, ur, uz
        real(dp) :: x, t, v(0:1), vt, cm, sm, tn(0:gs%nr)
        integer :: m, n
        x = sqrt((rr - gs%r0)**2 + zz**2); t = atan2(zz, rr - gs%r0)
        tn(0) = 1
        if (gs%nr > 0) tn(1) = x
        do n = 2, gs%nr
            tn(n) = 2*x*tn(n - 1) - tn(n - 2)
        end do
        v = 0; vt = 0
        do m = 0, gs%nt/2
            cm = cos(m*t); sm = sin(m*t)
            do n = 0, 1
                v(n) = v(n) + dot_product(tn, gs%coef(:, m, 1, n))*cm &
                    + dot_product(tn, gs%coef(:, m, 2, n))*sm
            end do
            vt = vt + m*(dot_product(tn, gs%coef(:, m, 2, 0))*cm &
                - dot_product(tn, gs%coef(:, m, 1, 0))*sm)
        end do
        u = v(0)
        ! grad u = u_r e_r + u_t/r e_t; u_t/r is regular, x > 0 here except on
        ! the centre, where the chart never evaluates.
        ur = cos(t)*v(1) - sin(t)*vt/max(x, tiny(x))
        uz = sin(t)*v(1) + cos(t)*vt/max(x, tiny(x))
    end subroutine circular_gs_eval

    function circular_gs_field(gs, rr, zz) result(b)
        ! (B_R, B_phi, B_Z) = (psi_Z/R, F/R, -psi_R/R) of B = grad phi x grad psi
        ! + F grad phi.
        type(circular_gs_t), intent(in) :: gs
        real(dp), intent(in) :: rr, zz
        real(dp) :: b(3), u, ur, uz
        call circular_gs_eval(gs, rr, zz, u, ur, uz)
        b = [gs%psi_scale*uz/rr, ffun(gs, 1 + u)/rr, -gs%psi_scale*ur/rr]
    end function circular_gs_field

    real(dp) function ffun(gs, psibar)
        type(circular_gs_t), intent(in) :: gs
        real(dp), intent(in) :: psibar
        ffun = sqrt(gs%f0**2 + 2*gs%k*(gs%c0*(1 - psibar) + gs%c1*(1 - psibar**2)/2))
    end function ffun

    subroutine gs_chart_init(chart, gs, mmax, ns, ntq, status)
        ! Surfaces at ns Chebyshev-Gauss nodes in s, ntq angles. Sets Psi,
        ! k, p0 and F0 of gs from q0 and R0.
        type(gs_chart_t), intent(out) :: chart
        type(circular_gs_t), intent(in) :: gs
        integer, intent(in) :: mmax, ns, ntq
        integer, intent(out) :: status
        real(dp) :: s(ns), vals(ns, 2*mmax + 4), raxis, rho, al(0:ntq - 1), &
            rp(0:ntq - 1), f(0:ntq - 1), fa(0:ntq/2), fb(0:ntq/2), q, area, &
            ths(0:ntq - 1), rr(0:ntq - 1), zz(0:ntq - 1), qshape0, fax, c(0:ns - 1)
        real(dp) :: alpha, th, dth, u, ur, uz, prev
        integer :: l, j, m, it, i, kk
        status = 1
        if (ntq < 4*mmax .or. mod(ntq, 2) /= 0) return
        chart%gs = gs; chart%mmax = mmax; chart%ns = ns
        raxis = gs%r0 + gs%raxis
        ! Shape pass with Psi = 1, F = 1 gives q0 up to F(0)/Psi.
        chart%gs%psi_scale = 1; chart%gs%k = 0; chart%gs%f0 = 1
        do l = 1, ns
            s(l) = (1 + cos(pi*(l - 0.5_dp)/ns))/2
        end do
        do l = ns, 1, -1
            rho = sqrt(s(l))
            prev = rho*0.5_dp
            do j = 0, ntq - 1
                al(j) = 2*pi*j/ntq
                rp(j) = ray(al(j), s(l) - 1, prev)
                prev = rp(j)
                call circular_gs_eval(chart%gs, raxis + rp(j)*cos(al(j)), &
                    rp(j)*sin(al(j)), u, ur, uz)
                f(j) = rp(j)/((raxis + rp(j)*cos(al(j)))*(ur*cos(al(j)) + uz*sin(al(j))))
            end do
            call fourier(f, fa, fb)
            q = fa(0)
            area = sum(rp**2)/2*2*pi/ntq
            ! theta*(alpha) = alpha + (1/q) sum (a_m sin m alpha + b_m (1 - cos m alpha))/m.
            do j = 0, ntq - 1
                th = 2*pi*j/ntq
                alpha = th
                do it = 1, 60
                    dth = alpha - th
                    do m = 1, ntq/2
                        dth = dth + (fa(m)*sin(m*alpha) + fb(m)*(1 - cos(m*alpha)))/(m*q)
                    end do
                    alpha = alpha - dth/(fsum(alpha)/q)
                    if (abs(dth) < 1e-15_dp) exit
                end do
                ths(j) = alpha
                rr(j) = ray(alpha, s(l) - 1, rp(j))
                zz(j) = rr(j)*sin(alpha); rr(j) = raxis + rr(j)*cos(alpha)
            end do
            call fourier(rr, fa, fb)
            do m = 0, mmax
                vals(l, 1 + m) = fa(m)/rho**power(m)
            end do
            call fourier(zz, fa, fb)
            do m = 0, mmax
                vals(l, 2 + mmax + m) = fb(m)/rho**power(m)
            end do
            vals(l, 2*mmax + 3) = q
            vals(l, 2*mmax + 4) = sqrt(area/pi)
        end do
        allocate(chart%cs(0:ns - 1, 2*mmax + 4, 0:2))
        do i = 1, 2*mmax + 4
            do kk = 0, ns - 1
                c(kk) = 2.0_dp/ns*sum(vals(:, i)*cos(kk*pi*([(l, l = 1, ns)] - 0.5_dp)/ns))
            end do
            c(0) = c(0)/2
            chart%cs(:, i, 0) = c
            ! d/ds = 2 d/dt
            call cheb_derivative(chart%cs(:, i, 0), chart%cs(:, i, 1))
            chart%cs(:, i, 1) = 2*chart%cs(:, i, 1)
            call cheb_derivative(chart%cs(:, i, 1), chart%cs(:, i, 2))
            chart%cs(:, i, 2) = 2*chart%cs(:, i, 2)
        end do
        ! Physical scale: q0 = Q0 F(0)/Psi with F(0)^2 = F0^2 + 2 lambda Psi^2
        ! (c0 + c1/2) and F0 = R0.
        qshape0 = cheb_eval(chart%cs(:, 2*mmax + 3, 0), -1.0_dp)
        chart%gs%f0 = gs%r0
        fax = qshape0**2*gs%lambda*(2*gs%c0 + gs%c1)
        if (gs%q0**2 - fax <= 0) return
        chart%gs%psi_scale = qshape0*gs%r0/sqrt(gs%q0**2 - fax)
        chart%gs%k = gs%lambda*chart%gs%psi_scale**2
        chart%gs%p0 = gs%b*chart%gs%k
        ! q of the shape pass times F(psibar)/Psi.
        do l = 1, ns
            vals(l, 2*mmax + 3) = vals(l, 2*mmax + 3)*ffun(chart%gs, s(l)) &
                /chart%gs%psi_scale
        end do
        i = 2*mmax + 3
        do kk = 0, ns - 1
            c(kk) = 2.0_dp/ns*sum(vals(:, i)*cos(kk*pi*([(l, l = 1, ns)] - 0.5_dp)/ns))
        end do
        c(0) = c(0)/2
        chart%cs(:, i, 0) = c
        call cheb_derivative(chart%cs(:, i, 0), chart%cs(:, i, 1))
        chart%cs(:, i, 1) = 2*chart%cs(:, i, 1)
        call cheb_derivative(chart%cs(:, i, 1), chart%cs(:, i, 2))
        chart%cs(:, i, 2) = 2*chart%cs(:, i, 2)
        call orient(chart)
        status = 0
    contains
        real(dp) function fsum(a)
            real(dp), intent(in) :: a
            integer :: mm
            fsum = fa(0)
            do mm = 1, ntq/2
                fsum = fsum + fa(mm)*cos(mm*a) + fb(mm)*sin(mm*a)
            end do
        end function fsum

        real(dp) function ray(a, level, guess)
            ! Distance from the axis along angle a to u = level: safeguarded
            ! Newton between the axis and the wall.
            real(dp), intent(in) :: a, level, guess
            real(dp) :: lo, hi, x0, uu, gr, gz, step, ca, sa, dx, dz, bq
            integer :: n
            ca = cos(a); sa = sin(a)
            dx = raxis - gs%r0
            ! wall: |(dx + t ca, t sa)| = 1
            bq = dx*ca
            hi = -bq + sqrt(bq**2 - (dx**2 - 1)); lo = 0
            x0 = min(max(guess, 0.0_dp), hi)
            do n = 1, 100
                call circular_gs_eval(chart%gs, raxis + x0*ca, x0*sa, uu, gr, gz)
                if (uu > level) then
                    hi = x0
                else
                    lo = x0
                end if
                step = -(uu - level)/(gr*ca + gz*sa)
                if (x0 + step <= lo .or. x0 + step >= hi) then
                    step = (lo + hi)/2 - x0
                end if
                x0 = x0 + step
                if (abs(step) < 1e-15_dp) exit
            end do
            ray = x0
        end function ray

        subroutine fourier(g, ga, gb)
            real(dp), intent(in) :: g(0:)
            real(dp), intent(out) :: ga(0:), gb(0:)
            integer :: mm, jj, nq
            nq = size(g)
            do mm = 0, nq/2
                ga(mm) = 0; gb(mm) = 0
                do jj = 0, nq - 1
                    ga(mm) = ga(mm) + g(jj)*cos(mm*2*pi*jj/nq)
                    gb(mm) = gb(mm) + g(jj)*sin(mm*2*pi*jj/nq)
                end do
                ga(mm) = 2*ga(mm)/nq; gb(mm) = 2*gb(mm)/nq
            end do
            ga(0) = ga(0)/2; ga(nq/2) = ga(nq/2)/2; gb(nq/2) = 0
        end subroutine fourier
    end subroutine gs_chart_init

    subroutine orient(chart)
        ! psi_sign and iota_sign so that the chart field equals the GS field.
        type(gs_chart_t), intent(inout) :: chart
        type(flux_point_t) :: pt
        real(dp) :: x(2), b(3), jac, dual(3, 3)
        chart%psi_sign = 1; chart%iota_sign = 1
        call chart%evaluate(0.5_dp, 0.3_dp, 0.0_dp, pt)
        x = gs_chart_position(chart, 0.5_dp, 0.3_dp)
        ! Cartesian at phi = 0 is (B_R, B_phi, B_Z).
        b = circular_gs_field(chart%gs, x(1), x(2))
        jac = dot_product(pt%xu(:, 1), cross(pt%xu(:, 2), pt%xu(:, 3)))
        dual(:, 2) = cross(pt%xu(:, 3), pt%xu(:, 1))/jac
        dual(:, 3) = cross(pt%xu(:, 1), pt%xu(:, 2))/jac
        chart%psi_sign = sign(1.0_dp, jac*dot_product(b, dual(:, 3)))
        chart%iota_sign = sign(1.0_dp, dot_product(b, dual(:, 2))/dot_product(b, dual(:, 3)))
    end subroutine orient

    function gs_chart_position(chart, rho, theta) result(x)
        ! (R, Z) of a chart point.
        type(gs_chart_t), intent(in) :: chart
        real(dp), intent(in) :: rho, theta
        real(dp) :: x(2), rj(0:5), zj(0:5)
        call jets(chart, rho, theta, rj, zj)
        x = [rj(0), zj(0)]
    end function gs_chart_position

    subroutine jets(chart, rho, theta, rj, zj)
        ! R, Z and their (rho, theta) derivatives: 0 value, 1 rho, 2 theta,
        ! 3 rho rho, 4 rho theta, 5 theta theta.
        type(gs_chart_t), intent(in) :: chart
        real(dp), intent(in) :: rho, theta
        real(dp), intent(out) :: rj(0:5), zj(0:5)
        real(dp) :: a(0:2), f0, f1, f2, cs, sn, t
        integer :: m, d
        t = 2*rho*rho - 1
        rj = 0; zj = 0
        do m = 0, chart%mmax
            cs = cos(m*theta); sn = sin(m*theta)
            do d = 0, 2
                a(d) = cheb_eval(chart%cs(:, 1 + m, d), t)
            end do
            call radial(power(m), rho, a, f0, f1, f2)
            rj(0) = rj(0) + f0*cs; rj(1) = rj(1) + f1*cs; rj(3) = rj(3) + f2*cs
            rj(2) = rj(2) - m*f0*sn; rj(4) = rj(4) - m*f1*sn; rj(5) = rj(5) - m*m*f0*cs
            do d = 0, 2
                a(d) = cheb_eval(chart%cs(:, 2 + chart%mmax + m, d), t)
            end do
            call radial(power(m), rho, a, f0, f1, f2)
            zj(0) = zj(0) + f0*sn; zj(1) = zj(1) + f1*sn; zj(3) = zj(3) + f2*sn
            zj(2) = zj(2) + m*f0*cs; zj(4) = zj(4) + m*f1*cs; zj(5) = zj(5) - m*m*f0*sn
        end do
    end subroutine jets

    subroutine gs_chart_evaluate(self, rho, theta, zeta, point)
        class(gs_chart_t), intent(in) :: self
        real(dp), intent(in) :: rho, theta, zeta
        type(flux_point_t), intent(out) :: point
        real(dp) :: rj(0:5), zj(0:5), rd(3), zd(3), rh(3, 3), zh(3, 3), cp, sp, &
            q, qs, t, qr
        integer :: i, j
        call jets(self, rho, theta, rj, zj)
        rd = [rj(1), rj(2), 0.0_dp]; zd = [zj(1), zj(2), 0.0_dp]
        rh = 0; zh = 0
        rh(1, 1) = rj(3); rh(1, 2) = rj(4); rh(2, 1) = rj(4); rh(2, 2) = rj(5)
        zh(1, 1) = zj(3); zh(1, 2) = zj(4); zh(2, 1) = zj(4); zh(2, 2) = zj(5)
        cp = cos(zeta); sp = sin(zeta)
        do i = 1, 3
            point%xu(:, i) = [rd(i)*cp, rd(i)*sp, zd(i)]
            do j = 1, 3
                point%xuu(:, i, j) = [rh(i, j)*cp, rh(i, j)*sp, zh(i, j)]
            end do
        end do
        point%xu(:, 3) = point%xu(:, 3) + rj(0)*[-sp, cp, 0.0_dp]
        do i = 1, 3
            point%xuu(:, i, 3) = point%xuu(:, i, 3) + rd(i)*[-sp, cp, 0.0_dp]
            point%xuu(:, 3, i) = point%xuu(:, 3, i) + rd(i)*[-sp, cp, 0.0_dp]
        end do
        point%xuu(:, 3, 3) = point%xuu(:, 3, 3) - rj(0)*[cp, sp, 0.0_dp]
        t = 2*rho*rho - 1
        q = cheb_eval(self%cs(:, 2*self%mmax + 3, 0), t)
        qs = cheb_eval(self%cs(:, 2*self%mmax + 3, 1), t)
        qr = 2*rho*qs
        ! psi_t' = q psi_pol', psi_pol = Psi (s - 1).
        point%psi1 = self%psi_sign*q*2*rho*self%gs%psi_scale
        point%psi2 = self%psi_sign*2*self%gs%psi_scale*(q + rho*qr)
        point%iota = self%iota_sign/q
        point%iota1 = -self%iota_sign*qr/q**2
        point%lam = 0
        point%p = self%gs%p0*(1 - rho*rho); point%pp = -2*rho*self%gs%p0
        point%density = self%density
    end subroutine gs_chart_evaluate

    pure integer function power(m)
        integer, intent(in) :: m
        power = min(m, 2 - mod(m, 2))
    end function power

    pure subroutine radial(k, rho, a, v0, v1, v2)
        ! f(rho) = rho^k a(rho^2) and its first two rho derivatives.
        integer, intent(in) :: k
        real(dp), intent(in) :: rho, a(0:2)
        real(dp), intent(out) :: v0, v1, v2
        real(dp) :: rm, rm1, rm2
        rm = rho**k
        rm1 = 0
        if (k >= 1) rm1 = k*rho**(k - 1)
        rm2 = 0
        if (k >= 2) rm2 = k*(k - 1)*rho**(k - 2)
        v0 = rm*a(0)
        v1 = rm1*a(0) + 2*rho*rm*a(1)
        v2 = rm2*a(0) + 4*rho*rm1*a(1) + 2*rm*a(1) + 4*rho*rho*rm*a(2)
    end subroutine radial

    subroutine cheb_matrix(n, x, d)
        ! Chebyshev-Lobatto points x_k = cos(pi k/n) and the differentiation
        ! matrix (Trefethen, Spectral Methods in MATLAB, cheb.m).
        integer, intent(in) :: n
        real(dp), intent(out) :: x(0:n), d(0:n, 0:n)
        real(dp) :: c(0:n)
        integer :: i, j
        do i = 0, n
            x(i) = cos(pi*i/n)
            c(i) = merge(2.0_dp, 1.0_dp, i == 0 .or. i == n)*(-1)**i
        end do
        do j = 0, n
            do i = 0, n
                if (i /= j) d(i, j) = c(i)/c(j)/(x(i) - x(j))
            end do
        end do
        do i = 0, n
            d(i, i) = 0
            d(i, i) = -sum(d(i, :))
        end do
    end subroutine cheb_matrix

    pure subroutine cheb_derivative(c, dc)
        real(dp), intent(in) :: c(0:)
        real(dp), intent(out) :: dc(0:)
        integer :: n, k
        n = size(c) - 1
        dc = 0
        if (n == 0) return
        dc(n - 1) = 2*n*c(n)
        do k = n - 1, 1, -1
            if (k >= 2) then
                dc(k - 1) = dc(k + 1) + 2*k*c(k)
            else
                dc(0) = dc(2) + 2*c(1)
            end if
        end do
        if (n == 1) dc(0) = 2*c(1)
        dc(0) = dc(0)/2
    end subroutine cheb_derivative

    pure real(dp) function cheb_eval(c, x)
        ! Clenshaw sum of sum c_n T_n(x).
        real(dp), intent(in) :: c(0:), x
        real(dp) :: b0, b1, b2
        integer :: k
        b1 = 0; b2 = 0
        do k = size(c) - 1, 1, -1
            b0 = 2*x*b1 - b2 + c(k)
            b2 = b1; b1 = b0
        end do
        cheb_eval = x*b1 - b2 + c(0)
    end function cheb_eval

    pure function cross(p, q) result(w)
        real(dp), intent(in) :: p(3), q(3)
        real(dp) :: w(3)
        w = [p(2)*q(3) - p(3)*q(2), p(3)*q(1) - p(1)*q(3), p(1)*q(2) - p(2)*q(1)]
    end function cross
end module circular_gs_chart
