module milca_gk_miller
    !! Field line of a local tokamak equilibrium (docs/gyrokinetics.md, "Local tokamak equilibrium"). The surfaces near r, lengths in units of a, are
    !!   R = R0(r) + r cos(theta + asin(delta) sin(theta)),   Z = kappa r sin(theta)
    !! with R0' = shift, s_kappa = r kappa'/kappa, s_delta = r delta'. With psi the poloidal flux,
    !! alpha = phi - nu, B = grad psi x grad alpha, u the normal and l the poloidal arc length,
    !! K the curvature of the surface in the poloidal plane and h = |grad psi|, the equation of Grad
    !! and Shafranov gives along the surface
    !!   d nu/dl = I/(R h),
    !!   d/dl (d nu/d psi) = I/(R h) (I'/I + (I I' + mu_0 R^2 p')/h^2 + 2 K/h - 2 R_u/(R h)),    (1)
    !!   d(B^2/2 + mu_0 p)/du = h (R_u h/R - K h)/R^2 - B^2 R_u/R,                               (2)
    !! where I and I' follow from q and q'. Reference field: B_unit = (q/r) dpsi/dr.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: gk_miller_t, gk_miller_line

    type :: gk_miller_t
        real(dp) :: r = 0.5_dp, major = 3, q = 2, shear = 1
        real(dp) :: shift = 0, kappa = 1, s_kappa = 0, delta = 0, s_delta = 0
        real(dp) :: pressure = 0 !! -mu_0 dp/dr
    end type gk_miller_t
contains
    subroutine gk_miller_line(m, turns, n, dl, line, unit_field)
        !! n points in equal steps dl of the arc length over a number of poloidal turns, centred at
        !! theta = 0. line(:, i) as field_line of milca_itg_lines: B, |grad x|^2, |grad y|^2,
        !! grad x.grad y, curvature and grad-B drift for grad y and for grad x, x = r and
        !! B = B_unit grad y x grad x. unit_field: B_unit R0/I
        type(gk_miller_t), intent(in) :: m
        real(dp), intent(in) :: turns
        integer, intent(in) :: n
        real(dp), intent(out) :: dl, line(:, :), unit_field
        real(dp), parameter :: pi = acos(-1.0_dp)
        integer, parameter :: fine = 4000 !! per turn
        real(dp), allocatable :: arc(:), twist(:) !! length and d nu/dpsi from theta = 0
        real(dp) :: f(7), g(7), next(7), total(4), flux, current, dcurrent, theta, at, part
        integer :: i, j, half
        total = 0
        do i = 1, fine
            call surface(2*pi*i/fine, f)
            total = total + 2*pi/fine*f(2)/(f(1)*f(3)) &
                *[1.0_dp, 1/f(3)**2, 2*(f(4) - f(5)/f(1))/f(3), (f(1)/f(3))**2]
        end do
        flux = m%r/m%q ! dpsi/dr
        current = 2*pi*m%q*flux/total(1)
        dcurrent = (2*pi*m%q*m%shear/(m%r*flux) - current*total(3)/flux**2 &
            + current*m%pressure*total(4)/flux**4)/(total(1)/flux + current**2*total(2)/flux**3)
        unit_field = m%major/current
        half = int(fine*turns/2)
        allocate (arc(0:half + 1), twist(0:half + 1))
        arc(0) = 0; twist(0) = 0
        call surface(0.0_dp, f)
        do i = 1, half + 1
            ! Simpson
            call surface(2*pi*(i - 0.5_dp)/fine, g)
            call surface(2*pi*i/fine, next)
            arc(i) = arc(i - 1) + 2*pi/fine*(length(f) + 4*length(g) + length(next))/6
            twist(i) = twist(i - 1) + 2*pi/fine*(rate(f) + 4*rate(g) + rate(next))/6
            f = next
        end do
        dl = 2*(arc(half) + (fine*turns/2 - half)*(arc(half + 1) - arc(half)))/n
        j = 0
        do i = 1, n
            at = (i - (n + 1)/2.0_dp)*dl
            j = 0
            do while (arc(j + 1) < abs(at))
                j = j + 1
            end do
            part = (abs(at) - arc(j))/(arc(j + 1) - arc(j))
            theta = sign(1.0_dp, at)*2*pi*(j + part)/fine
            call surface(theta, f)
            call fields(f, sign(1.0_dp, at)*(twist(j) + part*(twist(j + 1) - twist(j))), line(:, i))
        end do
    contains
        subroutine surface(t, f)
            !! R, dl/dtheta, |grad r|, K, R_u, d|grad r|/dl and R_l
            real(dp), intent(in) :: t
            real(dp), intent(out) :: f(7)
            real(dp) :: x, c, s, a, rt, zt, rtt, ztt, rr, zr, rrt, zrt, jac, bend
            bend = asin(m%delta)
            a = t + bend*sin(t); c = cos(a); s = sin(a); x = 1 + bend*cos(t)
            rt = -m%r*s*x; zt = m%kappa*m%r*cos(t)
            rtt = -m%r*(c*x**2 - s*bend*sin(t)); ztt = -m%kappa*m%r*sin(t)
            rr = m%shift + c - s*sin(t)*m%s_delta/cos(bend)
            zr = m%kappa*(1 + m%s_kappa)*sin(t)
            rrt = -s*x - (c*x*sin(t) + s*cos(t))*m%s_delta/cos(bend)
            zrt = m%kappa*(1 + m%s_kappa)*cos(t)
            jac = rr*zt - zr*rt
            f(1) = m%major + m%r*c
            f(2) = hypot(rt, zt)
            f(3) = f(2)/jac
            f(4) = (rt*ztt - zt*rtt)/f(2)**3
            f(5) = zt/f(2)
            f(6) = (rt*rtt + zt*ztt)/(f(2)**2*jac) &
                - (rrt*zt + rr*ztt - zrt*rt - zr*rtt)/jac**2
            f(7) = rt/f(2)
        end subroutine surface

        pure real(dp) function length(f)
            !! Along the field per theta, B/B_p
            real(dp), intent(in) :: f(:)
            length = f(2)*sqrt(1 + (current/(flux*f(3)))**2)
        end function length

        pure real(dp) function rate(f)
            !! d(d nu/dpsi)/dtheta of (1)
            real(dp), intent(in) :: f(:)
            associate (h => flux*f(3))
                rate = f(2)/(f(1)*h)*(dcurrent + (current**2*dcurrent - current*m%pressure*f(1)**2/flux)/h**2 &
                    + 2*current*(f(4) - f(5)/f(1))/h)
            end associate
        end function rate

        pure subroutine fields(f, twist, now)
            !! Vectors have components along the normal, phi and the poloidal arc
            real(dp), intent(in) :: f(:), twist
            real(dp), intent(out) :: now(:)
            real(dp) :: h, bp, bt, b2, y(3), x(3), grad(3), drift(3), steep(3), slip(3)
            h = flux*f(3)
            bp = h/f(1); bt = current/f(1); b2 = bp**2 + bt**2
            x = [f(3), 0.0_dp, 0.0_dp]
            y = -flux*[-twist*h, 1/f(1), -bt/(f(1)*bp)] ! -(r/q) grad alpha
            ! grad(B^2/2 + mu_0 p)
            grad = [h*(f(5)*h/f(1) - f(4)*h)/f(1)**2 - b2*f(5)/f(1), 0.0_dp, &
                h*flux*f(6)/f(1)**2 - b2*f(7)/f(1)]
            ! B x grad(B^2/2)/B^4
            drift = [bt*grad(3), bp*grad(1), -bt*grad(1)]/b2**2
            ! Without the pressure for the drift of grad B
            steep = grad + [m%pressure*f(3), 0.0_dp, 0.0_dp]
            slip = [bt*steep(3), bp*steep(1), -bt*steep(1)]/b2**2
            now = [sqrt(b2), sum(x**2), sum(y**2), sum(x*y), sum(drift*y), sum(slip*y), &
                sum(drift*x), sum(slip*x)]
        end subroutine fields
    end subroutine gk_miller_line
end module milca_gk_miller
