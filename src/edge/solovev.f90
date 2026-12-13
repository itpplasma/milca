!> Solov'ev tokamak equilibria with X-points (docs/edge-divertor.md).
!>
!> Psi = psi0 psi(R/r0, Z/r0) with the twelve homogeneous solutions and the
!> particular solution of Cerfon and Freidberg (2010), so that
!> Delta* psi = (1 - A) x^2 + A, mu0 dp/dPsi = -(1 - A) psi0/r0^4 and
!> F^2 = (r0 b0)^2 - 2 A psi0 Psi/r0^2 (sign of F that of b0). The
!> coefficients follow from linear shape conditions: the boundary psi = 0
!> passes the outer and inner equatorial points (1 +- eps, 0) with vertical
!> tangent and the curvatures of Cerfon and Freidberg (2010), Eq. (11), and
!> through the X-points, where grad psi = 0. A single null has the smooth
!> upper point (1 - delta eps, kappa eps); a double null has a second X-point
!> on psi = psi_up (0: connected, otherwise disconnected). Circular coils
!> add their vacuum flux mu0 I r0 g (milca_edge_loop_leaves) to Psi.
module milca_edge_solovev
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_linalg, only: dense_solve
    use milca_edge_field, only: edge_field_t, FIELD_OK, FIELD_OUTSIDE
    use milca_cerfon_freidberg_leaves, only: cerfon_freidberg_jet12
    use milca_edge_divertor_leaves, only: solovev_cart
    use milca_edge_loop_leaves, only: loop_jet
    implicit none
    private
    public :: edge_solovev_t, solovev_fit, solovev_jet, solovev_null, solovev_q, &
        solovev_psin

    integer, parameter, public :: SOLOVEV_SN = 1, SOLOVEV_DN = 2
    integer, parameter, public :: SOLOVEV_OK = 0, SOLOVEV_SINGULAR = 1, SOLOVEV_NO_ROOT = 2
    real(dp), parameter :: pi = acos(-1.0_dp)

    !> r0 [m], b0 [T] at r0, psi0 [Wb/rad], A and the coefficients c; axis
    !> and primary X-point in (R, Z) [m] and the normalised flux there.
    !> coil(:, k) = (R/r0, Z/r0, mu0 I r0/psi0) of circular coil k, so that
    !> the coil currents scale with psi0.
    type, extends(edge_field_t) :: edge_solovev_t
        real(dp) :: r0 = 1.65_dp, b0 = 2.5_dp, psi0 = 1, a = 0
        real(dp) :: c(12) = 0
        real(dp), allocatable :: coil(:, :)
        real(dp) :: axis(2) = 0, xpoint(2) = 0, psi_axis = 0, psi_x = 0
    contains
        procedure :: eval => solovev_eval
    end type
contains

    !> Dimensionless jet (psi, psi_x, psi_y, psi_xx, psi_xy, psi_yy) at
    !> (x, y) = (R, Z)/r0.
    pure subroutine solovev_jet(sv, p, jet)
        type(edge_solovev_t), intent(in) :: sv
        real(dp), intent(in) :: p(2)
        real(dp), intent(out) :: jet(6)
        call cerfon_freidberg_jet12(p(1), p(2), sv%a, sv%c(1), sv%c(2), sv%c(3), sv%c(4), &
            sv%c(5), sv%c(6), sv%c(7), sv%c(8), sv%c(9), sv%c(10), sv%c(11), sv%c(12), &
            jet(1), jet(2), jet(3), jet(4), jet(5), jet(6))
        if (.not. allocated(sv%coil)) return
        block
            real(dp) :: g(6)
            integer :: k
            do k = 1, size(sv%coil, 2)
                call loop_jet(p(1), p(2), sv%coil(1, k), sv%coil(2, k), g(1), g(2), g(3), &
                    g(4), g(5), g(6))
                jet = jet + sv%coil(3, k)*g
            end do
        end block
    end subroutine solovev_jet

    subroutine solovev_eval(self, x, b, status, jac)
        class(edge_solovev_t), intent(in) :: self
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: b(3)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: jac(3, 3)
        real(dp) :: jet(6), r, s, j(9), f0, g
        r = hypot(x(1), x(2))
        b = 0
        status = FIELD_OUTSIDE
        if (.not. r > 0) return
        call solovev_jet(self, [r, x(3)]/self%r0, jet)
        s = self%psi0
        f0 = (self%r0*self%b0)**2
        g = -2*self%a*self%psi0/self%r0**2
        if (f0 + g*s*jet(1) <= 0) return
        call solovev_cart(x(1), x(2), s*jet(1), s*jet(2)/self%r0, s*jet(3)/self%r0, &
            s*jet(4)/self%r0**2, s*jet(5)/self%r0**2, s*jet(6)/self%r0**2, f0, g, &
            sign(1.0_dp, self%b0), b(1), b(2), b(3), j(1), j(2), j(3), j(4), j(5), j(6), &
            j(7), j(8), j(9))
        if (present(jac)) jac = transpose(reshape(j, [3, 3]))
        status = FIELD_OK
    end subroutine solovev_eval

    !> Coefficients for the shape (eps, kappa, delta) and the X-points (x, y)
    !> in units of r0: kind SOLOVEV_SN with xl the lower X-point, SOLOVEV_DN
    !> with xl and the upper X-point xu on psi = psi_up. Also locates the axis
    !> and sets psi_axis and psi_x = 0.
    subroutine solovev_fit(sv, kind, eps, kappa, delta, xl, xu, psi_up, status)
        type(edge_solovev_t), intent(inout) :: sv
        integer, intent(in) :: kind
        real(dp), intent(in) :: eps, kappa, delta, xl(2), xu(2), psi_up
        integer, intent(out) :: status
        real(dp) :: m(12, 12), rhs(12), res(12), n1, n2, n3, alpha, jet(6), ax(2)
        integer :: j, st
        type(edge_solovev_t) :: t
        status = SOLOVEV_SINGULAR
        alpha = asin(delta)
        n1 = -(1 + alpha)**2/(eps*kappa**2)
        n2 = (1 - alpha)**2/(eps*kappa**2)
        n3 = -kappa/(eps*cos(alpha)**2)
        t = sv
        t%c = 0
        call conditions(t, rhs)
        do j = 1, 12
            t%c = 0
            t%c(j) = 1
            call conditions(t, res)
            m(:, j) = res - rhs
        end do
        call dense_solve(m, -rhs, sv%c, st)
        if (st /= 0) return
        sv%periods = 0
        sv%xpoint = xl*sv%r0
        sv%psi_x = 0
        status = SOLOVEV_NO_ROOT
        call solovev_null(sv, [1.0_dp, 0.0_dp], ax, st)
        if (st /= SOLOVEV_OK) return
        call solovev_jet(sv, ax, jet)
        if (.not. (jet(1) < 0 .and. jet(4)*jet(6) - jet(5)**2 > 0)) return
        sv%axis = ax*sv%r0
        sv%psi_axis = jet(1)
        status = SOLOVEV_OK
    contains
        subroutine conditions(s, f)
            type(edge_solovev_t), intent(in) :: s
            real(dp), intent(out) :: f(12)
            real(dp) :: o(6), i(6), p(6), q(6)
            call solovev_jet(s, [1 + eps, 0.0_dp], o)
            call solovev_jet(s, [1 - eps, 0.0_dp], i)
            call solovev_jet(s, xl, q)
            f(1:9) = [o(1), o(3), o(6) + n1*o(2), i(1), i(3), i(6) + n2*i(2), q(1), q(2), q(3)]
            if (kind == SOLOVEV_SN) then
                call solovev_jet(s, [1 - delta*eps, kappa*eps], p)
                f(10:12) = [p(1), p(2), p(4) + n3*p(3)]
            else
                call solovev_jet(s, xu, p)
                f(10:12) = [p(1) - psi_up, p(2), p(3)]
            end if
        end subroutine conditions
    end subroutine solovev_fit

    !> Newton for grad psi = 0 from the guess p (units of r0).
    subroutine solovev_null(sv, guess, p, status)
        type(edge_solovev_t), intent(in) :: sv
        real(dp), intent(in) :: guess(2)
        real(dp), intent(out) :: p(2)
        integer, intent(out) :: status
        real(dp) :: jet(6), det, d(2)
        integer :: it
        p = guess
        status = SOLOVEV_NO_ROOT
        do it = 1, 100
            call solovev_jet(sv, p, jet)
            det = jet(4)*jet(6) - jet(5)**2
            if (det == 0) return
            d = [jet(6)*jet(2) - jet(5)*jet(3), -jet(5)*jet(2) + jet(4)*jet(3)]/det
            p = p - d
            if (norm2(d) < 1e-14_dp) then
                status = SOLOVEV_OK
                return
            end if
        end do
    end subroutine solovev_null

    !> Normalised flux (psi - psi_axis)/(psi_x - psi_axis) at (R, Z) [m].
    pure real(dp) function solovev_psin(sv, rz) result(psin)
        type(edge_solovev_t), intent(in) :: sv
        real(dp), intent(in) :: rz(2)
        real(dp) :: jet(6)
        call solovev_jet(sv, rz/sv%r0, jet)
        psin = (jet(1) - sv%psi_axis)/(sv%psi_x - sv%psi_axis)
    end function solovev_psin

    !> Safety factor on the surface psin from the contour integral
    !> q = (|F|/2 pi) oint rho dtheta/(R dPsi/drho) over the polar angle
    !> theta about the axis, nth trapezoidal points.
    subroutine solovev_q(sv, psin, nth, q, status)
        type(edge_solovev_t), intent(in) :: sv
        real(dp), intent(in) :: psin
        integer, intent(in) :: nth
        real(dp), intent(out) :: q
        integer, intent(out) :: status
        real(dp) :: th, rho, lo, hi, jet(6), dpsi, f, d(2), p(2), mid
        integer :: k, it
        status = SOLOVEV_NO_ROOT
        q = 0
        do k = 0, nth - 1
            th = 2*pi*k/nth
            d = [cos(th), sin(th)]
            lo = 0
            hi = 0.01_dp*sv%r0
            do it = 1, 400
                if (solovev_psin(sv, sv%axis + hi*d) >= psin) exit
                lo = hi
                hi = hi + 0.01_dp*sv%r0
            end do
            if (it > 400) return
            do it = 1, 200
                mid = (lo + hi)/2
                if (solovev_psin(sv, sv%axis + mid*d) < psin) then
                    lo = mid
                else
                    hi = mid
                end if
                if (hi - lo < 1e-15_dp*sv%r0) exit
            end do
            rho = (lo + hi)/2
            p = (sv%axis + rho*d)/sv%r0
            call solovev_jet(sv, p, jet)
            dpsi = sv%psi0*(jet(2)*d(1) + jet(3)*d(2))/sv%r0
            q = q + rho/(p(1)*sv%r0*dpsi)
        end do
        call solovev_jet(sv, p, jet)
        f = sqrt((sv%r0*sv%b0)**2 - 2*sv%a*sv%psi0**2*jet(1)/sv%r0**2)
        q = f*q/nth
        status = SOLOVEV_OK
    end subroutine solovev_q
end module milca_edge_solovev
