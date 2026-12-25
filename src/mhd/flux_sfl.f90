module milca_flux_sfl
    ! Boozer, Hamada and PEST angles over any chart of milca_flux_chart
    ! (docs/stability-flux-coordinates.md, (S3.14)-(S3.21)). With the generating function
    ! nu(rho, theta, zeta) of the source chart the new angles are
    ! theta' = theta + lambda + iota nu, zeta' = zeta + nu, in which the
    ! stream function vanishes (nu = 0 for PEST). nu is a real Fourier series on each surface
    ! of a grid uniform in s = rho^2, its coefficients over rho^mod(m, 2)
    ! cubic splines in s. A point (rho, theta', zeta') is mapped back to the
    ! source angles by Newton's method, and the chart jets follow from the
    ! source jets by the FortSym leaf flux_angle_change.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use milca_flux_chart, only: flux_point_t, flux_equilibrium_t
    use milca_ideal_flux_leaves, only: flux_angle_change, flux_covariant
    use milca_vmec_state, only: spline_moments, radial_spline
    implicit none
    private
    public :: sfl_flux_t, sfl_flux_init, sfl_flux_angles, sfl_flux_pullback, &
        SFL_BOOZER, SFL_HAMADA, SFL_PEST

    integer, parameter :: SFL_BOOZER = 1, SFL_HAMADA = 2, SFL_PEST = 3
    real(dp), parameter :: twopi = 2*acos(-1.0_dp)

    type, extends(flux_equilibrium_t) :: sfl_flux_t
        class(flux_equilibrium_t), allocatable :: source
        integer :: kind = 0, nfp = 1, nm = 0, ns = 0, ntheta = 0, nzeta = 0
        !> Half-plane modes (m > 0, or m = 0 and n > 0), n over the full torus.
        integer, allocatable :: m(:), n(:), parity(:)
        real(dp), allocatable :: sgrid(:)
        !> Coefficients over rho^parity of nu and iota nu: cos rows 1:nm, sin
        !> rows nm+1:2nm, (row, surface), with their spline moments.
        real(dp), allocatable :: hn(:, :), mn(:, :), hi(:, :), mi(:, :)
        !> Boozer: covariant B_theta, B_zeta averages I, G; Hamada: mean
        !> sqrt(g) and 0. (2, surface).
        real(dp), allocatable :: surf(:, :)
        !> Hamada: resonant harmonics dropped and their largest source.
        integer :: nres = 0
        real(dp) :: fres = 0
    contains
        procedure :: evaluate => sfl_evaluate
    end type sfl_flux_t
contains
    subroutine sfl_flux_init(chart, source, kind, nfp, ns, mmax, kmax, ntheta, &
            nzeta, status)
        ! Surfaces s_k = (k - 1)/(ns - 1), k >= 2, sampled on ntheta x nzeta
        ! points of one field period; harmonics m <= mmax, n = k nfp with
        ! |k| <= kmax. The axis row is extrapolated quadratically in s.
        type(sfl_flux_t), intent(out) :: chart
        class(flux_equilibrium_t), intent(in) :: source
        integer, intent(in) :: kind, nfp, ns, mmax, kmax, ntheta, nzeta
        integer, intent(out) :: status
        real(dp), allocatable :: th(:), ze(:), fa(:), fb(:), fc(:, :), cs(:, :)
        real(dp), allocatable :: rowa(:), rowb(:), iotas(:)
        logical, allocatable :: missing(:)
        integer :: k, mm, kk, at, npt, i, j, r, near(4), dropped, nres, ok, failed
        real(dp) :: rho, largest, fres
        status = 1
        if (kind < SFL_BOOZER .or. kind > SFL_PEST) return
        if (nfp < 1 .or. ns < 5 .or. mmax < 0 .or. kmax < 0) return
        if (ntheta <= 2*mmax .or. nzeta <= 2*kmax) return
        allocate(chart%source, source=source)
        chart%kind = kind; chart%nfp = nfp; chart%ns = ns
        chart%ntheta = ntheta; chart%nzeta = nzeta
        chart%nm = mmax*(2*kmax + 1) + kmax
        allocate(chart%m(chart%nm), chart%n(chart%nm))
        at = 0
        do mm = 0, mmax
            do kk = -kmax, kmax
                if (mm == 0 .and. kk <= 0) cycle
                at = at + 1; chart%m(at) = mm; chart%n(at) = kk*nfp
            end do
        end do
        chart%parity = [mod(chart%m, 2), mod(chart%m, 2)]
        chart%sgrid = [((k - 1.0_dp)/(ns - 1), k=1, ns)]
        allocate(chart%hn(2*chart%nm, ns), chart%hi(2*chart%nm, ns), &
            chart%mn(2*chart%nm, ns), chart%mi(2*chart%nm, ns), chart%surf(2, ns))
        chart%hn = 0; chart%hi = 0; chart%surf = 0
        npt = ntheta*nzeta
        allocate(th(npt), ze(npt), fa(npt), fb(npt), fc(npt, 2), cs(npt, 2))
        do j = 1, nzeta
            do i = 1, ntheta
                th(i + ntheta*(j - 1)) = twopi*(i - 1)/ntheta
                ze(i + ntheta*(j - 1)) = twopi*(j - 1)/(nfp*nzeta)
            end do
        end do
        allocate(rowa(chart%nm), rowb(chart%nm), iotas(ns), missing(ns))
        missing = .false.
        nres = 0; fres = chart%fres; failed = 0
        !$omp parallel do schedule(dynamic) private(rho, rowa, rowb, dropped, largest, ok) &
        !$omp& reduction(+: nres) reduction(max: fres, failed)
        do k = 2, ns
            rho = sqrt(chart%sgrid(k))
            call surface(chart, rho, th, ze, rowa, rowb, chart%surf(:, k), &
                iotas(k), dropped, largest, ok)
            failed = max(failed, ok)
            nres = nres + dropped; fres = max(fres, largest)
            missing(k) = dropped > 0
            chart%hn(1:chart%nm, k) = rowa/rho**chart%parity(1:chart%nm)
            chart%hn(chart%nm + 1:, k) = rowb/rho**chart%parity(1:chart%nm)
        end do
        !$omp end parallel do
        if (failed /= 0) return
        chart%nres = nres; chart%fres = fres
        ! A Hamada surface with a dropped resonant harmonic takes nu from its
        ! four nearest regular neighbours (cubic in s).
        do k = 2, ns
            if (.not. missing(k)) cycle
            near = 0; at = 0
            do i = 1, ns
                do j = max(2, k - i), min(ns, k + i), max(1, 2*i)
                    if (missing(j) .or. at == 4 .or. any(near == j)) cycle
                    at = at + 1; near(at) = j
                end do
                if (at == 4) exit
            end do
            if (at < 4) then
                status = 1; return
            end if
            chart%hn(:, k) = 0
            do i = 1, 4
                chart%hn(:, k) = chart%hn(:, k) + chart%hn(:, near(i)) &
                    *lagrange(chart%sgrid(near), i, chart%sgrid(k))
            end do
        end do
        do k = 2, ns
            chart%hi(:, k) = iotas(k)*chart%hn(:, k)
        end do
        do r = 1, 2*chart%nm
            chart%hn(r, 1) = axis(chart%sgrid(2:4), chart%hn(r, 2:4))
            chart%hi(r, 1) = axis(chart%sgrid(2:4), chart%hi(r, 2:4))
            call spline_moments(chart%sgrid, chart%hn(r, :), chart%mn(r, :))
            call spline_moments(chart%sgrid, chart%hi(r, :), chart%mi(r, :))
        end do
        status = 0
        if (.not. all(ieee_is_finite(chart%hn))) status = 1
    end subroutine sfl_flux_init

    pure real(dp) function lagrange(x, i, x0)
        ! The i-th Lagrange basis polynomial of the nodes x at x0.
        real(dp), intent(in) :: x(:), x0
        integer, intent(in) :: i
        integer :: j
        lagrange = 1
        do j = 1, size(x)
            if (j /= i) lagrange = lagrange*(x0 - x(j))/(x(i) - x(j))
        end do
    end function lagrange

    pure real(dp) function axis(x, y)
        ! Quadratic through three points, at x = 0.
        real(dp), intent(in) :: x(3), y(3)
        axis = y(1)*x(2)*x(3)/((x(1) - x(2))*(x(1) - x(3))) &
            + y(2)*x(1)*x(3)/((x(2) - x(1))*(x(2) - x(3))) &
            + y(3)*x(1)*x(2)/((x(3) - x(1))*(x(3) - x(2)))
    end function axis

    subroutine surface(chart, rho, th, ze, ca, sb, surf, iota, dropped, largest, status)
        ! Fourier coefficients nu = sum ca cos(m theta + n zeta) + sb sin(...)
        ! on one surface, (S3.17) for Boozer and (S3.19)-(S3.20) for Hamada, there with the number
        ! and the largest source of the dropped resonant harmonics.
        type(sfl_flux_t), intent(in) :: chart
        real(dp), intent(in) :: rho, th(:), ze(:)
        real(dp), intent(out) :: ca(:), sb(:), surf(2), iota, largest
        integer, intent(out) :: dropped, status
        type(flux_point_t) :: e
        real(dp), dimension(size(th)) :: bt, bz, jac, lt, lz, lam, f, g
        real(dp) :: ci, cg, den, cc, ss, ac, as, bc, bs, kk
        integer :: i, h, npt, mp, kp, np
        status = 1; dropped = 0; largest = 0
        ca = 0; sb = 0
        npt = size(th)
        do i = 1, npt
            call chart%source%evaluate(rho, th(i), ze(i), e)
            call flux_covariant(e%xu(1, 1), e%xu(2, 1), e%xu(3, 1), e%xu(1, 2), &
                e%xu(2, 2), e%xu(3, 2), e%xu(1, 3), e%xu(2, 3), e%xu(3, 3), e%psi1, &
                e%iota, e%lam(1), e%lam(2), jac(i), bt(i), bz(i))
            lt(i) = e%lam(1); lz(i) = e%lam(2); lam(i) = e%lam0(1)
        end do
        iota = e%iota
        if (chart%kind == SFL_PEST) then
            ! theta* = theta + lambda: nu = 0.
            ca = 0; sb = 0; surf = 0
        else if (chart%kind == SFL_BOOZER) then
            ci = sum(bt)/npt; cg = sum(bz)/npt
            surf = [ci, cg]
            den = cg + iota*ci
            if (abs(den) <= tiny(den)) return
            f = (bt - ci*(1 + lt))/den
            g = (bz - cg - ci*lz)/den
            do h = 1, chart%nm
                call project(f, th, ze, chart%m(h), chart%n(h), ac, as)
                call project(g, th, ze, chart%m(h), chart%n(h), bc, bs)
                kk = real(chart%m(h), dp)**2 + real(chart%n(h), dp)**2
                sb(h) = (chart%m(h)*ac + chart%n(h)*bc)/kk
                ca(h) = -(chart%m(h)*as + chart%n(h)*bs)/kk
            end do
        else
            surf = [sum(jac)/npt, 0.0_dp]
            g = jac/surf(1) - (1 + lt)
            ! In PEST angles nu is not band-limited like in the source angles:
            ! every harmonic the grid resolves is kept.
            f = 0
            do mp = 0, chart%ntheta/2 - 1
                do kp = -(chart%nzeta/2 - 1), chart%nzeta/2 - 1
                    if (mp == 0 .and. kp <= 0) cycle
                    np = kp*chart%nfp
                    call project(g, th + lam, ze, mp, np, cc, ss)
                    kk = mp*iota + np
                    if (abs(kk) < 1e-10_dp*max(1, mp)) then
                        dropped = dropped + 1
                        largest = max(largest, hypot(cc, ss))
                        cycle
                    end if
                    f = f - ss/kk*cos(mp*(th + lam) + np*ze) &
                        + cc/kk*sin(mp*(th + lam) + np*ze)
                end do
            end do
            do h = 1, chart%nm
                call project(f, th, ze, chart%m(h), chart%n(h), ca(h), sb(h))
            end do
        end if
        if (all(ieee_is_finite(ca)) .and. all(ieee_is_finite(sb))) status = 0
    end subroutine surface

    pure subroutine project(f, th, ze, m, n, c, s)
        ! Cosine and sine coefficients of a half-plane harmonic on the grid.
        real(dp), intent(in) :: f(:), th(:), ze(:)
        integer, intent(in) :: m, n
        real(dp), intent(out) :: c, s
        c = 2*sum(f*cos(m*th + n*ze))/size(f)
        s = 2*sum(f*sin(m*th + n*ze))/size(f)
    end subroutine project

    subroutine sfl_evaluate(self, rho, theta, zeta, point)
        class(sfl_flux_t), intent(in) :: self
        real(dp), intent(in) :: rho, theta, zeta
        type(flux_point_t), intent(out) :: point
        type(flux_point_t) :: e
        real(dp) :: th, ze, nj(10), pj(9)
        call angle_jets(self, rho, theta, zeta, th, ze, e, pj, nj)
        call flux_angle_change(e%xu(:, 1), e%xu(:, 2), e%xu(:, 3), e%xuu(:, 1, 1), &
            e%xuu(:, 1, 2), e%xuu(:, 2, 2), e%xuu(:, 1, 3), e%xuu(:, 2, 3), &
            e%xuu(:, 3, 3), pj(1), pj(2), pj(3), pj(4), pj(5), pj(6), pj(7), pj(8), &
            pj(9), nj(2), nj(3), nj(4), nj(5), nj(6), nj(8), nj(7), nj(9), nj(10), &
            point%xu(:, 1), point%xu(:, 2), point%xu(:, 3), point%xuu(:, 1, 1), &
            point%xuu(:, 1, 2), point%xuu(:, 2, 2), point%xuu(:, 1, 3), &
            point%xuu(:, 2, 3), point%xuu(:, 3, 3))
        point%xuu(:, 2, 1) = point%xuu(:, 1, 2)
        point%xuu(:, 3, 1) = point%xuu(:, 1, 3)
        point%xuu(:, 3, 2) = point%xuu(:, 2, 3)
        point%x = e%x
        point%psi1 = e%psi1; point%psi2 = e%psi2
        point%iota = e%iota; point%iota1 = e%iota1
        point%p = e%p; point%pp = e%pp; point%density = e%density
        point%conductivity = e%conductivity
        point%rotation = e%rotation
    end subroutine sfl_evaluate

    subroutine angle_jets(self, rho, theta, zeta, th, ze, e, pj, nj)
        ! Source angles (th, ze) of the point (rho, theta', zeta'), the source data e there
        ! and the jets of p = theta' - theta and nu = zeta' - zeta: nj in the order (f, f_r, f_t,
        ! f_z, f_rr, f_rt, f_rz, f_tt, f_tz, f_zz), pj in that of the leaf, the first
        ! derivatives, then f_11, f_12, f_22, f_13, f_23, f_33.
        class(sfl_flux_t), intent(in) :: self
        real(dp), intent(in) :: rho, theta, zeta
        real(dp), intent(out) :: th, ze, pj(9), nj(10)
        type(flux_point_t), intent(out) :: e
        real(dp), dimension(2*self%nm) :: v, d1, d2, g0n, g1n, g2n, g0i, g1i, g2i
        real(dp) :: c(self%nm), sn(self%nm), ij(10), s
        s = rho**2
        call radial_spline(self%sgrid, self%hn, self%mn, s, v, d1, d2)
        call radial_jets(self, rho, v, d1, d2, g0n, g1n, g2n)
        call radial_spline(self%sgrid, self%hi, self%mi, s, v, d1, d2)
        call radial_jets(self, rho, v, d1, d2, g0i, g1i, g2i)
        call newton(self, rho, theta, zeta, g0n, g0i, th, ze)
        call self%source%evaluate(rho, th, ze, e)
        call phases(self, th, ze, c, sn)
        nj = fourier_jet(self, g0n, g1n, g2n, c, sn)
        ij = fourier_jet(self, g0i, g1i, g2i, c, sn)
        pj = [e%lam0(2) + ij(2), e%lam(1) + ij(3), e%lam(2) + ij(4), &
            e%lam0(3) + ij(5), e%lam(3) + ij(6), e%lam(4) + ij(8), &
            e%lam(6) + ij(7), e%lam(5) + ij(9), e%lam(7) + ij(10)]
    end subroutine angle_jets

    subroutine sfl_flux_pullback(self, at, slope)
        ! Turns the derivatives slope of a number in the data of this chart at the points at
        ! into those in the data of the source chart, and at into the source angles. The change
        ! of angles stays that of self, so harmonics in the new angles are a fixed basis.
        ! In these angles a change of lambda and iota has the stream function
        ! delta lambda + nu delta iota.
        class(sfl_flux_t), intent(in) :: self
        real(dp), intent(inout) :: at(:, :)
        type(flux_point_t), intent(inout) :: slope(:)
        type(flux_point_t) :: e, new
        real(dp) :: t(9, 9), one(9, 9), f(9), th, ze, pj(9), nj(10)
        integer, parameter :: u(9) = [1, 2, 3, 1, 1, 2, 1, 2, 3], v(9) = [0, 0, 0, 1, 2, 2, 3, 3, 3]
        integer :: i, j, k
        one = 0
        do i = 1, 9
            one(i, i) = 1
        end do
        !$omp parallel do default(shared) private(e, new, t, f, th, ze, pj, nj, i, j)
        do k = 1, size(slope)
            call angle_jets(self, at(1, k), at(2, k), at(3, k), th, ze, e, pj, nj)
            ! t: matrix of the leaf, which is linear in the jet of the function
            call flux_angle_change(one(:, 1), one(:, 2), one(:, 3), one(:, 4), one(:, 5), &
                one(:, 6), one(:, 7), one(:, 8), one(:, 9), pj(1), pj(2), pj(3), pj(4), pj(5), &
                pj(6), pj(7), pj(8), pj(9), nj(2), nj(3), nj(4), nj(5), nj(6), nj(8), nj(7), &
                nj(9), nj(10), t(:, 1), t(:, 2), t(:, 3), t(:, 4), t(:, 5), t(:, 6), t(:, 7), &
                t(:, 8), t(:, 9))
            new = slope(k); new%xu = 0; new%xuu = 0
            do i = 1, 3
                f = matmul(t, [slope(k)%xu(i, :), (slope(k)%xuu(i, u(j), v(j)), j=4, 9)])
                new%xu(i, :) = f(:3)
                do j = 4, 9
                    new%xuu(i, u(j), v(j)) = f(j)
                end do
            end do
            associate (l => slope(k)%lam)
                f = matmul(t, [0.0_dp, l(1), l(2), 0.0_dp, l(3), l(4), l(6), l(5), l(7)])
            end associate
            new%lam = [f(2), f(3), f(5), f(6), f(8), f(7), f(9)]
            new%iota = new%iota + dot_product(new%lam, nj([3, 4, 6, 8, 9, 7, 10]))
            new%iota1 = new%iota1 + new%lam(3)*nj(3) + new%lam(6)*nj(4)
            slope(k) = new
            at(2:3, k) = [th, ze]
        end do
        !$omp end parallel do
    end subroutine sfl_flux_pullback

    subroutine sfl_flux_angles(self, rho, theta, zeta, th, ze)
        ! Source angles (th, ze) of the point (rho, theta', zeta').
        class(sfl_flux_t), intent(in) :: self
        real(dp), intent(in) :: rho, theta, zeta
        real(dp), intent(out) :: th, ze
        real(dp), dimension(2*self%nm) :: v, d1, d2, g0n, g1n, g2n, g0i, g1i, g2i
        call radial_spline(self%sgrid, self%hn, self%mn, rho**2, v, d1, d2)
        call radial_jets(self, rho, v, d1, d2, g0n, g1n, g2n)
        call radial_spline(self%sgrid, self%hi, self%mi, rho**2, v, d1, d2)
        call radial_jets(self, rho, v, d1, d2, g0i, g1i, g2i)
        call newton(self, rho, theta, zeta, g0n, g0i, th, ze)
    end subroutine sfl_flux_angles

    subroutine newton(self, rho, theta, zeta, g0n, g0i, th, ze)
        ! theta + lambda + iota nu = theta', zeta + nu = zeta' for (theta, zeta).
        class(sfl_flux_t), intent(in) :: self
        real(dp), intent(in) :: rho, theta, zeta, g0n(:), g0i(:)
        real(dp), intent(out) :: th, ze
        type(flux_point_t) :: e
        real(dp) :: c(self%nm), sn(self%nm), nj(3), ij(3), r1, r2, a11, a12, a21, a22, det, dth, dze
        integer :: it
        th = theta; ze = zeta
        do it = 1, 50
            call self%source%evaluate(rho, th, ze, e)
            call phases(self, th, ze, c, sn)
            nj = fourier_angles(self, g0n, c, sn)
            ij = fourier_angles(self, g0i, c, sn)
            r1 = th + e%lam0(1) + ij(1) - theta
            r2 = ze + nj(1) - zeta
            a11 = 1 + e%lam(1) + ij(2); a12 = e%lam(2) + ij(3)
            a21 = nj(2); a22 = 1 + nj(3)
            det = a11*a22 - a12*a21
            dth = (a22*r1 - a12*r2)/det
            dze = (a11*r2 - a21*r1)/det
            th = th - dth; ze = ze - dze
            if (abs(dth) + abs(dze) < 1e-13_dp) exit
        end do
    end subroutine newton

    pure subroutine radial_jets(self, rho, v, d1, d2, g0, g1, g2)
        ! G(rho) = rho^parity h(rho^2) and its rho derivatives.
        class(sfl_flux_t), intent(in) :: self
        real(dp), intent(in) :: rho, v(:), d1(:), d2(:)
        real(dp), intent(out) :: g0(:), g1(:), g2(:)
        real(dp) :: pm(size(v)), p1(size(v)), s
        s = rho**2
        pm = rho**self%parity
        p1 = self%parity
        g0 = pm*v
        g1 = p1*v + pm*d1*2*rho
        g2 = 4*rho*p1*d1 + pm*(4*s*d2 + 2*d1)
    end subroutine radial_jets

    pure subroutine phases(self, th, ze, c, sn)
        ! cos and sin of m th + n ze for every harmonic, from powers of
        ! exp(i th) and exp(i ze).
        class(sfl_flux_t), intent(in) :: self
        real(dp), intent(in) :: th, ze
        real(dp), intent(out) :: c(:), sn(:)
        complex(dp) :: et(0:maxval(abs(self%m))), ez(0:maxval(abs(self%n))), e
        integer :: k
        et(0) = 1; ez(0) = 1
        do k = 1, ubound(et, 1)
            et(k) = et(k - 1)*cmplx(cos(th), sin(th), dp)
        end do
        do k = 1, ubound(ez, 1)
            ez(k) = ez(k - 1)*cmplx(cos(ze), sin(ze), dp)
        end do
        do k = 1, self%nm
            e = merge(et(abs(self%m(k))), conjg(et(abs(self%m(k)))), self%m(k) >= 0) &
                *merge(ez(abs(self%n(k))), conjg(ez(abs(self%n(k)))), self%n(k) >= 0)
            c(k) = real(e); sn(k) = aimag(e)
        end do
    end subroutine phases

    pure function fourier_angles(self, g0, c, sn) result(j)
        ! (f, f_t, f_z) of the series with radial coefficients g0.
        class(sfl_flux_t), intent(in) :: self
        real(dp), intent(in) :: g0(:), c(:), sn(:)
        real(dp) :: j(3), u
        integer :: h, k
        k = self%nm
        j = 0
        do h = 1, k
            u = g0(k + h)*c(h) - g0(h)*sn(h)
            j(1) = j(1) + g0(h)*c(h) + g0(k + h)*sn(h)
            j(2) = j(2) + self%m(h)*u
            j(3) = j(3) + self%n(h)*u
        end do
    end function fourier_angles

    pure function fourier_jet(self, g0, g1, g2, c, sn) result(j)
        ! Jet (f, f_r, f_t, f_z, f_rr, f_rt, f_rz, f_tt, f_tz, f_zz) of the
        ! series with radial coefficient jets g0, g1, g2.
        class(sfl_flux_t), intent(in) :: self
        real(dp), intent(in) :: g0(:), g1(:), g2(:), c(:), sn(:)
        real(dp) :: j(10), m, n, t, u
        integer :: h, k
        k = self%nm
        j = 0
        j([1, 3, 4]) = fourier_angles(self, g0, c, sn)
        do h = 1, k
            m = self%m(h); n = self%n(h)
            t = g0(h)*c(h) + g0(k + h)*sn(h)
            u = g1(k + h)*c(h) - g1(h)*sn(h)
            j(2) = j(2) + g1(h)*c(h) + g1(k + h)*sn(h)
            j(5) = j(5) + g2(h)*c(h) + g2(k + h)*sn(h)
            j(6) = j(6) + m*u
            j(7) = j(7) + n*u
            j(8) = j(8) - m*m*t
            j(9) = j(9) - m*n*t
            j(10) = j(10) - n*n*t
        end do
    end function fourier_jet
end module milca_flux_sfl
