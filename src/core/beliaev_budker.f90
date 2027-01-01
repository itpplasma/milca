! Relativistic test-particle collision coefficients (bb_test of
! docs/collisions.md): with the Beliaev-Budker kernel U of
! milca_beliaev_budker_leaves and a background f',
!   C(f) = Gamma d/du_i (D^ij d f/du_j - A^i f),
!   D^ij = (1/2) int U^ij f' d^3u',  A^i = (1/2) int U^ij d f'/du'_j d^3u',
! per Gamma n for a Juttner background of temperature theta = kT/(m c^2),
! u = p/(m c). Where the Juttner weight at u is not negligible, the integral
! is centred on u, so that the 1/|u - u'| singularity of the kernel is
! integrated in spherical coordinates around it; otherwise it is centred on
! the background, which is then smooth and far from the singular point.
!
! juttner_frequencies gives the same coefficients on many momenta from two
! integrals along p, juttner_exchange what a perturbation of an odd
! Legendre degree exchanges with the background, for the first one momentum.
module milca_beliaev_budker
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_beliaev_budker_leaves, only: bb_kernel, juttner_leaf, &
        juttner_exchange_leaf
    use fortnum_quadrature, only: gauss_legendre
    implicit none
    private

    public :: juttner_bb_coefficients, juttner_frequencies, juttner_exchange

    real(dp), parameter :: pi = acos(-1.0_dp)
    !> Juttner tail cut: exp(-(gamma - 1)/theta) below exp(-TAIL).
    real(dp), parameter :: TAIL = 60

contains

    !> D(3,3) and A(3) per Gamma n at test momentum u for a Juttner
    !> background of temperature theta, with n quadrature points per
    !> dimension.
    subroutine juttner_bb_coefficients(u, theta, n, d, a)
        real(dp), intent(in) :: u(3), theta
        integer, intent(in) :: n
        real(dp), intent(out) :: d(3, 3), a(3)
        real(dp) :: norm, gu
        gu = sqrt(1 + dot_product(u, u))
        norm = juttner_norm(theta, n)
        if ((gu - 1)/theta < TAIL) then
            call centred_on_test(u, theta, n, d, a)
        else
            call centred_on_background(u, theta, n, d, a)
        end if
        d = d/norm
        a = a/norm
    end subroutine juttner_bb_coefficients

    !> Friction nus, dp/dt = -nus p, and deflection nud, nud/2 d/dxi (1 - xi^2) d/dxi, per
    !> Gamma n at increasing momenta p, norm: integral of p^2 exp(-(gamma - 1)/theta) dp.
    !> The energy diffusion nus gamma theta follows from detailed balance.
    subroutine juttner_frequencies(theta, p, nus, nud, norm)
        real(dp), intent(in) :: theta, p(:)
        real(dp), intent(out) :: nus(:), nud(:), norm
        integer, parameter :: n = 12
        real(dp) :: x(n), w(n), psi0, psi1, from, to, top, step, s(n), e(n)
        integer :: i, m, pieces
        call gauss_legendre(n, x, w)
        x = (1 + x)/2; w = w/2
        top = sqrt((1 + TAIL*theta)**2 - 1)
        norm = juttner_norm(theta, 16)/(4*pi)
        psi0 = 0; psi1 = 0; from = 0
        do i = 1, size(p)
            to = min(p(i), top)
            pieces = 1 + int((to - from)*2/sqrt(theta))
            step = (to - from)/pieces
            do m = 1, pieces
                s = from + (m - 1 + x)*step
                e = exp(-s**2/((1 + sqrt(1 + s**2))*theta))
                psi1 = psi1 + step*sum(w*e)
                psi0 = psi0 + step*sum(w*e/sqrt(1 + s**2))
            end do
            from = to
            call juttner_leaf(p(i), theta, psi0, psi1, norm, nus(i), nud(i))
        end do
    end subroutine juttner_frequencies

    !> Integral over the angle between u and u' of grad(P_l(xi) a(|u|)) . U . grad'(P_l(xi') c(|u'|)),
    !> averaged over the common rotation of both: coefficients of a' c', a' c/p', a/p c' and
    !> a c/(p p'), for the momenta p and q and the Legendre degrees l = 1, 3, ...
    pure subroutine juttner_exchange(p, q, part)
        real(dp), intent(in) :: p, q
        real(dp), intent(out) :: part(:, :)
        integer, parameter :: n = 24
        real(dp) :: x(n), w(n), delta, span, r, k(5), c, v(-1:2*size(part, 2) - 1), d1(-1:2*size(part, &
            2) - 1), d2(-1:2*size(part, 2) - 1)
        integer :: m, l, i
        call gauss_legendre(n, x, w)
        part = 0
        v(-1) = 0; d1(-1:0) = 0; d2(-1:0) = 0; v(0) = 1
        ! |u - u'|^2 = (p - q)^2 + p q r^2 with r^2 = 2 (1 - c): r = delta sinh removes the peak
        delta = max(abs(p - q)/sqrt(p*q), 1.0e-3_dp)
        span = asinh(2/delta)
        do m = 1, n
            r = delta*sinh(span*(1 + x(m))/2)
            call juttner_exchange_leaf(p, q, r**2, k(1), k(2), k(3), k(4), k(5))
            c = 1 - r**2/2
            do l = 1, ubound(v, 1)
                v(l) = ((2*l - 1)*c*v(l - 1) - (l - 1)*v(l - 2))/l
                d1(l) = d1(l - 2) + (2*l - 1)*v(l - 1)
                d2(l) = d2(l - 2) + (2*l - 1)*d1(l - 1)
            end do
            do i = 1, size(part, 2)
                l = 2*i - 1
                part(:, i) = part(:, i) + w(m)*span*sqrt(delta**2 + r**2)*r/(2*l + 1) &
                    *[v(l)*k(1), d1(l)*k(2), d1(l)*k(3), d1(l)*k(4) + d2(l)*k(5)]
            end do
        end do
    end subroutine juttner_exchange

    ! int exp(-(gamma - 1)/theta) d^3u, kinetic energy theta t^2
    real(dp) function juttner_norm(theta, n) result(norm)
        real(dp), intent(in) :: theta
        integer, intent(in) :: n
        real(dp) :: x(4*n), w(4*n), t, g, p
        integer :: i
        call gauss_legendre(4*n, x, w)
        norm = 0
        do i = 1, 4*n
            t = sqrt(TAIL)*(x(i) + 1)/2
            g = 1 + theta*t**2
            p = sqrt(g**2 - 1)
            ! d^3u = 4 pi p^2 dp, p dp = g dg, dg = 2 theta t dt
            norm = norm + w(i)*sqrt(TAIL)/2*4*pi*p*g*2*theta*t*exp(-t**2)
        end do
    end function juttner_norm

    ! the integrand at background momentum v: U f' and U grad' f'
    subroutine accumulate(u, v, theta, weight, d, a)
        real(dp), intent(in) :: u(3), v(3), theta, weight
        real(dp), intent(inout) :: d(3, 3), a(3)
        real(dp) :: k(6), m(3, 3), gv, f, grad(3)
        gv = sqrt(1 + dot_product(v, v))
        f = exp(-(gv - 1)/theta)
        if (f == 0) return
        call bb_kernel(u(1), u(2), u(3), v(1), v(2), v(3), k(1), k(2), k(3), k(4), k(5), k(6))
        m = reshape([k(1), k(2), k(4), k(2), k(3), k(5), k(4), k(5), k(6)], [3, 3])
        grad = -v/(gv*theta)*f
        d = d + weight*m*f/2
        a = a + weight*matmul(m, grad)/2
    end subroutine accumulate

    subroutine centred_on_test(u, theta, n, d, a)
        real(dp), intent(in) :: u(3), theta
        integer, intent(in) :: n
        real(dp), intent(out) :: d(3, 3), a(3)
        real(dp) :: x(2*n), w(2*n), xa(n), wa(n), rho, rmax, c, s, phi, dir(3)
        integer :: i, j, l
        call gauss_legendre(2*n, x, w)
        call gauss_legendre(n, xa, wa)
        rmax = norm2(u) + sqrt((1 + TAIL*theta)**2 - 1)
        d = 0
        a = 0
        do i = 1, 2*n
            rho = rmax*(x(i) + 1)/2
            do j = 1, n
                c = xa(j)
                s = sqrt(1 - c**2)
                do l = 1, n
                    phi = pi*(xa(l) + 1)
                    dir = [s*cos(phi), s*sin(phi), c]
                    call accumulate(u, u + rho*dir, theta, &
                        w(i)*rmax/2*rho**2*wa(j)*wa(l)*pi, d, a)
                end do
            end do
        end do
    end subroutine centred_on_test

    subroutine centred_on_background(u, theta, n, d, a)
        real(dp), intent(in) :: u(3), theta
        integer, intent(in) :: n
        real(dp), intent(out) :: d(3, 3), a(3)
        real(dp) :: x(2*n), w(2*n), xa(n), wa(n), t, g, p, c, s, phi, jac
        integer :: i, j, l
        call gauss_legendre(2*n, x, w)
        call gauss_legendre(n, xa, wa)
        d = 0
        a = 0
        do i = 1, 2*n
            t = sqrt(TAIL)*(x(i) + 1)/2
            g = 1 + theta*t**2
            p = sqrt(g**2 - 1)
            ! p^2 dp = p g dg = p g 2 theta t dt
            jac = sqrt(TAIL)/2*p*g*2*theta*t
            do j = 1, n
                c = xa(j)
                s = sqrt(1 - c**2)
                do l = 1, n
                    phi = pi*(xa(l) + 1)
                    call accumulate(u, p*[s*cos(phi), s*sin(phi), c], theta, &
                        w(i)*jac*wa(j)*wa(l)*pi, d, a)
                end do
            end do
        end do
    end subroutine centred_on_background

end module milca_beliaev_budker
