module pinch_with_shell
    !! A screw pinch of pinch_with_jump whose layer between the labels s1 and s2 is a Taylor
    !! state curl B = mu B at the fluxes and the helicity of the profiles, and its linear
    !! response to a displacement of the wall. In the layer, with b_r = i beta,
    !!     (r B_theta)' = mu r B_z,             B_z' = -mu B_theta,
    !!     (r beta)' = -(m b_theta + k r b_z),  (r b_theta)' = mu r b_z - m beta,
    !!     b_z' = -k beta - mu b_theta,         k = -n/R0.
    !! At its faces beta = F xi, and xi and Pi - xi B_theta^2/r are continuous, Pi = B.b inside.
    !! The layer has no singularity at F = 0. Independent of the spline-Fourier map.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use pinch_with_jump, only: pinch_t
    implicit none
    private
    public :: shell_t
    real(dp), parameter :: pi = acos(-1.0_dp)
    integer, parameter :: steps = 2000
    type :: shell_t
        type(pinch_t) :: inner, outer
        real(dp) :: s(2), pressure = 0, poloidal = 0, helicity = 0
        real(dp) :: mu = 0, angle = 0, start = 0
        ! u = r^2 and T at the faces, (r, B_theta, B_z, chi, H) of the layer at its faces
        real(dp) :: face(2, 2) = 0, layer(5, 2) = 0
    contains
        procedure :: solve, response
        procedure, private :: misfit
    end type shell_t
contains
    subroutine solve(self, major, iota, pressure, s)
        class(shell_t), intent(out) :: self
        real(dp), intent(in) :: major, iota(2), pressure(2), s(2)
        real(dp) :: x(3), f(3), jac(3, 3), moved(3), at, b(2), last(2)
        integer :: i, j, pivot(3), info
        interface
            subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
                import :: dp
                integer, intent(in) :: n, nrhs, lda, ldb
                real(dp), intent(inout) :: a(lda, *), b(ldb, *)
                integer, intent(out) :: ipiv(*), info
            end subroutine dgesv
        end interface
        self%s = s
        self%inner = pinch_t(major, s(1), iota, pressure, [0.0_dp, 0.0_dp])
        self%outer = pinch_t(major, s(2), iota, pressure, [0.0_dp, 0.0_dp])
        call self%inner%solve()
        self%pressure = pressure(1) + pressure(2)*sum(s)/2
        self%poloidal = pi*(iota(1)*(s(2) - s(1)) + iota(2)*(s(2)**2 - s(1)**2)/2)
        ! pi^2 int iota (2 s - s1 - s2) ds
        self%helicity = pi**2*iota(2)*(s(2) - s(1))**3/6
        at = sum(s)/2
        last = [self%inner%radius**2, self%inner%start]
        b = self%inner%field(s(1), last, 0)
        x = [self%inner%start, atan2(b(2), b(1)), 0.0_dp]
        do i = 1, 20
            f = self%misfit(x)
            do j = 1, 3
                moved = x; moved(j) = moved(j) + 1.0e-6_dp
                jac(:, j) = (self%misfit(moved) - f)/1.0e-6_dp
            end do
            call dgesv(3, 1, jac, 3, pivot, f, 3, info)
            x = x - f
            if (maxval(abs(f)) < 1.0e-13_dp) exit
        end do
        f = self%misfit(x)
    end subroutine solve

    function misfit(self, x) result(f)
        !! Of the poloidal flux, the helicity and the radius of the wall for the total pressure on
        !! the axis, the angle of the field at the inner face and mu.
        class(shell_t), intent(inout) :: self
        real(dp), intent(in) :: x(3)
        real(dp) :: f(3), y(2), z(5), size
        self%start = x(1); self%angle = x(2); self%mu = x(3)
        y = [0.0_dp, x(1)]
        call advance(self%inner, 0, 0.0_dp, self%s(1), y)
        self%face(:, 1) = y
        size = sqrt(2*(y(2) - self%pressure))
        z = [sqrt(y(1)), size*sin(x(2)), size*cos(x(2)), 0.0_dp, 0.0_dp]
        self%layer(:, 1) = z
        call through(self, z)
        self%layer(:, 2) = z
        y = [z(1)**2, (z(2)**2 + z(3)**2)/2 + self%pressure]
        self%face(:, 2) = y
        call advance(self%outer, 1, self%s(2), 1.0_dp, y)
        f = [z(4) - self%poloidal, z(5) - self%helicity, y(1) - 1]
    end function misfit

    subroutine advance(pinch, side, first, last, y)
        type(pinch_t), intent(in) :: pinch
        integer, intent(in) :: side
        real(dp), intent(in) :: first, last
        real(dp), intent(inout) :: y(2)
        real(dp) :: h, s, k(2, 4)
        integer :: i
        h = (last - first)/steps
        do i = 1, steps
            s = first + (i - 1)*h
            k(:, 1) = pinch%slope(s, y, side)
            k(:, 2) = pinch%slope(s + h/2, y + h/2*k(:, 1), side)
            k(:, 3) = pinch%slope(s + h/2, y + h/2*k(:, 2), side)
            k(:, 4) = pinch%slope(s + h, y + h*k(:, 3), side)
            y = y + h/6*(k(:, 1) + 2*k(:, 2) + 2*k(:, 3) + k(:, 4))
        end do
    end subroutine advance

    subroutine through(self, z, b, m, k)
        !! The layer from its inner to its outer face over the toroidal flux, with the
        !! perturbation b = (beta, b_theta, b_z).
        type(shell_t), intent(in) :: self
        real(dp), intent(inout) :: z(5)
        real(dp), intent(inout), optional :: b(3)
        integer, intent(in), optional :: m
        real(dp), intent(in), optional :: k
        real(dp) :: y(8), d(8, 4), h
        integer :: i
        y = 0; y(:5) = z
        if (present(b)) y(6:8) = b
        h = pi*(self%s(2) - self%s(1))/steps
        do i = 1, steps
            d(:, 1) = slope((i - 1)*h, y)
            d(:, 2) = slope((i - 0.5_dp)*h, y + h/2*d(:, 1))
            d(:, 3) = slope((i - 0.5_dp)*h, y + h/2*d(:, 2))
            d(:, 4) = slope(i*h, y + h*d(:, 3))
            y = y + h/6*(d(:, 1) + 2*d(:, 2) + 2*d(:, 3) + d(:, 4))
        end do
        z = y(:5)
        if (present(b)) b = y(6:8)
    contains
        function slope(flux, y) result(d)
            real(dp), intent(in) :: flux, y(8)
            real(dp) :: d(8)
            associate (r => y(1), bt => y(2), bz => y(3), mu => self%mu)
                d(1) = 1
                d(2) = mu*bz - bt/r
                d(3) = -mu*bt
                d(4) = 2*pi*self%inner%major*bt
                ! Phi dchi - chi dPhi
                d(5) = flux*d(4) - y(4)*2*pi*r*bz
                d(6:8) = 0
                if (present(m)) then
                    d(6) = -(m*y(7)/r + k*y(8)) - y(6)/r
                    d(7) = mu*y(8) - m*y(6)/r - y(7)/r
                    d(8) = -k*y(6) - mu*y(7)
                end if
                d = d/(2*pi*r*bz)
            end associate
        end function slope
    end subroutine through

    subroutine response(self, m, n, s, xi, reconnected)
        !! xi at the increasing labels s outside the layer for xi = 1 at the wall, and
        !! r b_r/(i m), the helical flux, in the middle of the flux of the layer.
        class(shell_t), intent(in) :: self
        integer, intent(in) :: m, n
        real(dp), intent(in) :: s(:)
        real(dp), intent(out) :: xi(:), reconnected
        real(dp) :: y(4), z(5), half(5), bh(3), b(3), bi(2), f, r, k, t, last
        type(shell_t) :: part
        integer :: i, side
        k = -n/self%inner%major
        t = 1.0e-3_dp
        y(1:2) = [self%s(1)*t**2/sqrt(2*(self%start - self%inner%pressure(1))), self%start]
        r = sqrt(y(1)); bi = self%inner%field(self%s(1)*t**2, y(1:2), 0)
        f = m*bi(2)/r + k*bi(1)
        y(3) = r**(m - 1)
        y(4) = f**2/(r*(m**2/r**2 + k**2))*(2*m*bi(2)/(r*f) - m)*y(3)
        i = 1
        do side = 0, 1
            do
                last = 1
                if (i <= size(s)) last = min(last, sqrt(max(0.0_dp, merge(s(i)/self%s(1), &
                    (s(i) - self%s(2))/(1 - self%s(2)), side == 0))))
                call along(side, t, last, y)
                t = last
                if (.not. t < 1) exit
                xi(i) = y(3); i = i + 1
            end do
            if (side == 1) exit
            z = self%layer(:, 1); r = z(1)
            bi = self%inner%field(self%s(1), self%face(:, 1), 0)
            f = m*z(2)/r + k*z(3)
            b(1) = f*y(3)
            ! m b_z/r - k b_theta = mu beta, B_theta b_theta + B_z b_z = Pi
            last = y(4) - y(3)*(bi(2)**2 - z(2)**2)/r
            b(2) = (m/r*last - z(3)*self%mu*b(1))/f
            b(3) = (z(2)*self%mu*b(1) + k*last)/f
            part = self; part%s(2) = sum(self%s)/2
            half = z; bh = b
            call through(part, half, bh, m, k)
            reconnected = half(1)*bh(1)/m
            call through(self, z, b, m, k)
            r = z(1)
            bi = self%outer%field(self%s(2), self%face(:, 2), 1)
            y(1:2) = self%face(:, 2)
            y(3) = b(1)/(m*z(2)/r + k*z(3))
            y(4) = z(2)*b(2) + z(3)*b(3) + y(3)*(bi(2)**2 - z(2)**2)/r
            t = 0
        end do
        xi = xi/y(3); reconnected = reconnected/y(3)
    contains
        subroutine along(side, first, last, y)
            integer, intent(in) :: side
            real(dp), intent(in) :: first, last
            real(dp), intent(inout) :: y(4)
            real(dp) :: h, a, d(4, 4)
            integer :: j, parts
            parts = max(1, ceiling(4000*(last - first)))
            h = (last - first)/parts
            associate (p => self%inner, q => self%outer)
                do j = 1, parts
                    a = first + (j - 1)*h
                    if (side == 0) then
                        d(:, 1) = p%linear(m, n, side, a, y)
                        d(:, 2) = p%linear(m, n, side, a + h/2, y + h/2*d(:, 1))
                        d(:, 3) = p%linear(m, n, side, a + h/2, y + h/2*d(:, 2))
                        d(:, 4) = p%linear(m, n, side, a + h, y + h*d(:, 3))
                    else
                        d(:, 1) = q%linear(m, n, side, a, y)
                        d(:, 2) = q%linear(m, n, side, a + h/2, y + h/2*d(:, 1))
                        d(:, 3) = q%linear(m, n, side, a + h/2, y + h/2*d(:, 2))
                        d(:, 4) = q%linear(m, n, side, a + h, y + h*d(:, 3))
                    end if
                    y = y + h/6*(d(:, 1) + 2*d(:, 2) + 2*d(:, 3) + d(:, 4))
                end do
            end associate
        end subroutine along
    end subroutine response
end module pinch_with_shell
