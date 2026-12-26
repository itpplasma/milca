module pinch_with_jump
    !! Radial force balance of a screw pinch of length 2 pi R0 (mu0 = 1), radius 1 and toroidal
    !! flux pi s, whose iota and pressure jump at s = star. With u = r^2, B_theta = iota r B_z/R0
    !! and T = p + B^2/2,
    !!     du/ds = 1/B_z,   dT/ds = -iota^2 B_z/(2 R0^2),   B_z^2 (1 + iota^2 u/R0^2) = 2 (T - p),
    !! u and T continuous. Independent of the energy of the spline-Fourier map.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: pinch_t
    type :: pinch_t
        real(dp) :: major, star, iota(2), pressure(2), jump(2)
        ! at the jump: radius, and K_phi, K_theta in units of 1/mu0
        real(dp) :: radius = 0, current(2) = 0
        real(dp) :: start = 0
    contains
        procedure :: solve, edge, field, slope, response
        procedure, private :: linear
    end type pinch_t
contains
    subroutine solve(self)
        !! T(0) from u(1) = 1 by the secant method.
        class(pinch_t), intent(inout) :: self
        real(dp) :: t(3), f(2)
        integer :: i
        t(1:2) = self%pressure(1) + [0.5_dp, 0.55_dp]
        f(1) = self%edge(t(1)); f(2) = self%edge(t(2))
        do i = 1, 12
            if (abs(f(2) - f(1)) <= epsilon(1.0_dp)) exit
            t(3) = t(2) - f(2)*(t(2) - t(1))/(f(2) - f(1))
            t(1:2) = t(2:3); f(1) = f(2); f(2) = self%edge(t(2))
        end do
        self%start = t(2)
    end subroutine solve

    real(dp) function edge(self, start)
        !! u(1) - 1 by the classical Runge-Kutta method.
        class(pinch_t), intent(inout) :: self
        real(dp), intent(in) :: start
        integer, parameter :: steps = 400
        real(dp) :: y(2), k1(2), k2(2), k3(2), k4(2), h, s, inner(2), outer(2)
        integer :: side, j
        y = [0.0_dp, start]
        h = self%star/steps
        do side = 0, 1
            if (side == 1) then
                self%radius = sqrt(y(1))
                inner = self%field(self%star, y, 0); outer = self%field(self%star, y, 1)
                ! K = e_r x [[B]], where e_r x e_theta = -e_phi in (R, phi, Z)
                self%current = [inner(2) - outer(2), outer(1) - inner(1)]
                h = (1 - self%star)/steps
            end if
            do j = 1, steps
                s = side*self%star + (j - 1)*h
                k1 = self%slope(s, y, side)
                k2 = self%slope(s + h/2, y + h/2*k1, side)
                k3 = self%slope(s + h/2, y + h/2*k2, side)
                k4 = self%slope(s + h, y + h*k3, side)
                y = y + h/6*(k1 + 2*k2 + 2*k3 + k4)
            end do
        end do
        edge = y(1) - 1
    end function edge

    pure function field(self, s, y, side) result(b)
        !! B_z and B_theta inside (side = 0) or outside the jump.
        class(pinch_t), intent(in) :: self
        real(dp), intent(in) :: s, y(2)
        integer, intent(in) :: side
        real(dp) :: b(2), iota, p
        iota = self%iota(1) + self%iota(2)*s + side*self%jump(1)
        p = self%pressure(1) + self%pressure(2)*s + side*self%jump(2)
        b(1) = sqrt(2*(y(2) - p)/(1 + iota**2*y(1)/self%major**2))
        b(2) = iota*sqrt(y(1))*b(1)/self%major
    end function field

    pure function slope(self, s, y, side) result(d)
        class(pinch_t), intent(in) :: self
        real(dp), intent(in) :: s, y(2)
        integer, intent(in) :: side
        real(dp) :: d(2), b(2), iota
        b = self%field(s, y, side)
        iota = self%iota(1) + self%iota(2)*s + side*self%jump(1)
        d = [1/b(1), -iota**2*b(1)/(2*self%major**2)]
    end function slope

    subroutine response(self, m, n, s, xi, sheet)
        !! Marginal ideal displacement xi(r) cos(m theta - n phi) for xi = 1 at the boundary,
        !! with F = m B_theta/r - n B_z/R0 /= 0 on both sides, Pi the Eulerian perturbation of
        !! p + B^2/2 and k0^2 = (m/r)^2 + (n/R0)^2:
        !!     (r xi)' = 2 m B_theta/(r F) xi - r k0^2 Pi/F^2,
        !!     Pi' = -F^2 xi - 2 m B_theta/(r^2 F) Pi + 2 B_theta/r (B_theta' + B_theta/r) xi,
        !! from the linearised force balance with div xi = 0. xi and Pi - xi B_theta^2/r are
        !! continuous. s: increasing labels where xi is returned, sheet: xi at the jump.
        class(pinch_t), intent(in) :: self
        integer, intent(in) :: m, n
        real(dp), intent(in) :: s(:)
        real(dp), intent(out) :: xi(:), sheet
        integer, parameter :: steps = 4000
        real(dp) :: y(4), t, h, first, last, r, b(2), f
        integer :: side, j, k, parts
        k = 1
        t = 1.0e-3_dp
        ! regular on the axis: xi = r^(m - 1)
        y(1:2) = [self%star*t**2/sqrt(2*(self%start - self%pressure(1))), self%start]
        r = sqrt(y(1)); b = self%field(self%star*t**2, y(1:2), 0)
        f = m*b(2)/r - n*b(1)/self%major
        y(3) = r**(m - 1)
        y(4) = f**2/(r*(m**2/r**2 + (n/self%major)**2))*(2*m*b(2)/(r*f) - m)*y(3)
        do side = 0, 1
            if (side == 1) then
                sheet = y(3)
                r = sqrt(y(1))
                b = self%field(self%star, y(1:2), 1)**2 - self%field(self%star, y(1:2), 0)**2
                y(4) = y(4) + y(3)*b(2)/r
                t = 0
            end if
            ! s = star t^2 inside, star + (1 - star) t^2 outside: fine at the axis and at the
            ! outer side of the sheet
            do while (t < 1)
                last = 1
                if (k <= size(s)) last = min(last, sqrt(max(0.0_dp, &
                    merge(s(k)/self%star, (s(k) - self%star)/(1 - self%star), side == 0))))
                first = t
                parts = max(1, ceiling(steps*(last - first)))
                h = (last - first)/parts
                do j = 1, parts
                    y = runge_kutta(first + (j - 1)*h, y)
                end do
                t = last
                if (last < 1) then
                    xi(k) = y(3); k = k + 1
                end if
            end do
        end do
        xi = xi/y(3); sheet = sheet/y(3)
    contains
        function runge_kutta(at, y0) result(y1)
            real(dp), intent(in) :: at, y0(4)
            real(dp) :: y1(4), d(4, 4)
            d(:, 1) = self%linear(m, n, side, at, y0)
            d(:, 2) = self%linear(m, n, side, at + h/2, y0 + h/2*d(:, 1))
            d(:, 3) = self%linear(m, n, side, at + h/2, y0 + h/2*d(:, 2))
            d(:, 4) = self%linear(m, n, side, at + h, y0 + h*d(:, 3))
            y1 = y0 + h/6*(d(:, 1) + 2*d(:, 2) + 2*d(:, 3) + d(:, 4))
        end function runge_kutta
    end subroutine response

    pure function linear(self, m, n, side, t, y) result(d)
        class(pinch_t), intent(in) :: self
        integer, intent(in) :: m, n, side
        real(dp), intent(in) :: t, y(4)
        real(dp) :: d(4), b(2), db(2), s, ds, r, dr, iota, f, k0
        if (side == 0) then
            s = self%star*t**2; ds = 2*self%star*t
        else
            s = self%star + (1 - self%star)*t**2; ds = 2*(1 - self%star)*t
        end if
        b = self%field(s, y(1:2), side)
        d(1:2) = self%slope(s, y(1:2), side)
        iota = self%iota(1) + self%iota(2)*s + side*self%jump(1)
        r = sqrt(y(1)); dr = d(1)/(2*r)
        ! derivatives of B_z^2 (1 + iota^2 u/R0^2) = 2 (T - p) and of B_theta = iota r B_z/R0
        db(1) = (2*(d(2) - self%pressure(2)) - b(1)**2*(2*iota*self%iota(2)*y(1) + iota**2*d(1)) &
            /self%major**2)/(2*b(1)*(1 + iota**2*y(1)/self%major**2))/dr
        db(2) = ((self%iota(2)*r*b(1) + iota*dr*b(1))/dr + iota*r*db(1))/self%major
        f = m*b(2)/r - n*b(1)/self%major
        k0 = m**2/r**2 + (n/self%major)**2
        d(3) = dr*((2*m*b(2)/(r*f) - 1)*y(3)/r - k0*y(4)/f**2)
        d(4) = dr*(-f**2*y(3) - 2*m*b(2)/(r**2*f)*y(4) + 2*b(2)/r*(db(2) + b(2)/r)*y(3))
        d = d*ds
    end function linear
end module pinch_with_jump
