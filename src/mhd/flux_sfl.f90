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
    public :: sfl_flux_t, sfl_flux_init, sfl_flux_angles, SFL_BOOZER, SFL_HAMADA, &
        SFL_PEST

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
        integer :: k, mm, kk, at, npt, i, j, r, before, near(4)
        real(dp) :: rho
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
        do k = 2, ns
            rho = sqrt(chart%sgrid(k))
            before = chart%nres
            call surface(chart, rho, th, ze, rowa, rowb, chart%surf(:, k), &
                iotas(k), status)
            if (status /= 0) return
            missing(k) = chart%nres > before
            chart%hn(1:chart%nm, k) = rowa/rho**chart%parity(1:chart%nm)
            chart%hn(chart%nm + 1:, k) = rowb/rho**chart%parity(1:chart%nm)
        end do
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

    subroutine surface(chart, rho, th, ze, ca, sb, surf, iota, status)
        ! Fourier coefficients nu = sum ca cos(m theta + n zeta) + sb sin(...)
        ! on one surface, (S3.17) for Boozer and (S3.19)-(S3.20) for Hamada.
        type(sfl_flux_t), intent(inout) :: chart
        real(dp), intent(in) :: rho, th(:), ze(:)
        real(dp), intent(out) :: ca(:), sb(:), surf(2), iota
        integer, intent(out) :: status
        type(flux_point_t) :: e
        real(dp), dimension(size(th)) :: bt, bz, jac, lt, lz, lam, f, g
        real(dp) :: ci, cg, den, cc, ss, ac, as, bc, bs, kk
        integer :: i, h, npt, mp, kp, np
        status = 1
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
                        chart%nres = chart%nres + 1
                        chart%fres = max(chart%fres, hypot(cc, ss))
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
        real(dp), dimension(2*self%nm) :: v, d1, d2, g0n, g1n, g2n, g0i, g1i, g2i
        real(dp) :: th, ze, nj(10), ij(10), pj(9), s
        s = rho**2
        call radial_spline(self%sgrid, self%hn, self%mn, s, v, d1, d2)
        call radial_jets(self, rho, v, d1, d2, g0n, g1n, g2n)
        call radial_spline(self%sgrid, self%hi, self%mi, s, v, d1, d2)
        call radial_jets(self, rho, v, d1, d2, g0i, g1i, g2i)
        call newton(self, rho, theta, zeta, g0n, g1n, g2n, g0i, g1i, g2i, th, ze)
        call self%source%evaluate(rho, th, ze, e)
        nj = fourier_jet(self, g0n, g1n, g2n, th, ze)
        ij = fourier_jet(self, g0i, g1i, g2i, th, ze)
        ! Jet order (f, f_r, f_t, f_z, f_rr, f_rt, f_rz, f_tt, f_tz, f_zz);
        ! the leaf takes first derivatives, then f_11, f_12, f_22, f_13, f_23,
        ! f_33.
        pj = [e%lam0(2) + ij(2), e%lam(1) + ij(3), e%lam(2) + ij(4), &
            e%lam0(3) + ij(5), e%lam(3) + ij(6), e%lam(4) + ij(8), &
            e%lam(6) + ij(7), e%lam(5) + ij(9), e%lam(7) + ij(10)]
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
    end subroutine sfl_evaluate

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
        call newton(self, rho, theta, zeta, g0n, g1n, g2n, g0i, g1i, g2i, th, ze)
    end subroutine sfl_flux_angles

    subroutine newton(self, rho, theta, zeta, g0n, g1n, g2n, g0i, g1i, g2i, th, ze)
        ! theta + lambda + iota nu = theta', zeta + nu = zeta' for (theta, zeta).
        class(sfl_flux_t), intent(in) :: self
        real(dp), intent(in) :: rho, theta, zeta, g0n(:), g1n(:), g2n(:), g0i(:), &
            g1i(:), g2i(:)
        real(dp), intent(out) :: th, ze
        type(flux_point_t) :: e
        real(dp) :: nj(10), ij(10), r1, r2, a11, a12, a21, a22, det, dth, dze
        integer :: it
        th = theta; ze = zeta
        do it = 1, 50
            call self%source%evaluate(rho, th, ze, e)
            nj = fourier_jet(self, g0n, g1n, g2n, th, ze)
            ij = fourier_jet(self, g0i, g1i, g2i, th, ze)
            r1 = th + e%lam0(1) + ij(1) - theta
            r2 = ze + nj(1) - zeta
            a11 = 1 + e%lam(1) + ij(3); a12 = e%lam(2) + ij(4)
            a21 = nj(3); a22 = 1 + nj(4)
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

    pure function fourier_jet(self, g0, g1, g2, th, ze) result(j)
        ! Jet (f, f_r, f_t, f_z, f_rr, f_rt, f_rz, f_tt, f_tz, f_zz) of the
        ! series with radial coefficient jets g0, g1, g2.
        class(sfl_flux_t), intent(in) :: self
        real(dp), intent(in) :: g0(:), g1(:), g2(:), th, ze
        real(dp) :: j(10)
        real(dp), dimension(self%nm) :: c, sn, m, n, a0, a1, a2, b0, b1, b2, t0, &
            t1, t2, u0, u1
        integer :: k
        k = self%nm
        m = self%m; n = self%n
        c = cos(m*th + n*ze); sn = sin(m*th + n*ze)
        a0 = g0(1:k); a1 = g1(1:k); a2 = g2(1:k)
        b0 = g0(k + 1:); b1 = g1(k + 1:); b2 = g2(k + 1:)
        t0 = a0*c + b0*sn; t1 = a1*c + b1*sn; t2 = a2*c + b2*sn
        u0 = b0*c - a0*sn; u1 = b1*c - a1*sn
        j = [sum(t0), sum(t1), sum(m*u0), sum(n*u0), sum(t2), sum(m*u1), &
            sum(n*u1), -sum(m*m*t0), -sum(m*n*t0), -sum(n*n*t0)]
    end function fourier_jet
end module milca_flux_sfl
