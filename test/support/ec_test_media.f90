module ec_test_media
    ! Media with closed solutions: a slab in Cartesian coordinates, and a torus of circular section
    ! with a helical axis, once as a flux chart and once directly in Cartesian coordinates.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_ec_waves, only: ec_medium_t, ec_point_t
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t
    implicit none
    !> n = rise x/length, B = b0 (sin(tilt) y + cos(tilt) z)(1 + slope x) between left and right
    type, extends(ec_medium_t) :: slab_t
        real(dp) :: base = 0, rise = 0, b0 = 1, slope = 0, tilt = 0, warm = 1.0e3_dp
        real(dp) :: left = 0, right = 1, warmer = 0 !! T_e = warm + warmer x
    contains
        procedure :: evaluate => slab_evaluate
    end type slab_t
    !> major ln(R/major) = minor rho cos(theta) + helix cos(n phi), Z = minor rho sin(theta)
    !> + helix sin(n phi), so that J = minor^2 rho R^2/major and B_phi = 2 flux major/(minor^2 R)
    type, extends(flux_equilibrium_t) :: tube_t
        real(dp) :: major = 5.5_dp, minor = 0.5_dp, helix = 0.4_dp, iota = 0.9_dp, flux = 0.3125_dp
        integer :: n = 5
    contains
        procedure :: evaluate => tube_evaluate
    end type tube_t
    type, extends(ec_medium_t) :: cartesian_t
        type(tube_t) :: tube
        real(dp) :: field = 1, n0 = 0, t0 = 0
    contains
        procedure :: evaluate => cartesian_evaluate
    end type cartesian_t
contains
    subroutine slab_evaluate(self, y, point)
        class(slab_t), intent(in) :: self
        real(dp), intent(in) :: y(3)
        type(ec_point_t), intent(out) :: point
        real(dp) :: direction(3)
        direction = [0.0_dp, sin(self%tilt), cos(self%tilt)]
        point%xy = reshape([1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
        point%x = y; point%rho = y(1)
        point%b = self%b0*(1 + self%slope*y(1))*direction
        point%by(:, 1) = self%b0*self%slope*direction
        point%density = self%base + self%rise*y(1); point%ny(1) = self%rise
        point%temperature = self%warm + self%warmer*y(1); point%ty(1) = self%warmer
        point%inside = y(1) >= self%left .and. y(1) <= self%right
    end subroutine slab_evaluate

    subroutine tube_evaluate(self, rho, theta, zeta, point)
        class(tube_t), intent(in) :: self
        real(dp), intent(in) :: rho, theta, zeta
        type(flux_point_t), intent(out) :: point
        real(dp) :: r(0:2, 0:2, 0:2), z(0:2, 0:2, 0:2), l(0:2, 0:2, 0:2), a, h, n, r0
        integer :: i, j, k(3)
        a = self%minor; h = self%helix; n = self%n
        l = 0; z = 0
        ! Derivatives r(i, j, k) in rho, theta, zeta, first of ln R
        l(1, 0, 0) = a*cos(theta); l(0, 1, 0) = -a*rho*sin(theta); l(0, 0, 1) = -h*n*sin(n*zeta)
        l(1, 1, 0) = -a*sin(theta); l(0, 2, 0) = -a*rho*cos(theta); l(0, 0, 2) = -h*n**2*cos(n*zeta)
        l = l/self%major
        r0 = self%major*exp((a*rho*cos(theta) + h*cos(n*zeta))/self%major)
        r = r0*l
        r(2, 0, 0) = r0*l(1, 0, 0)**2; r(0, 0, 0) = r0
        r(0, 2, 0) = r(0, 2, 0) + r0*l(0, 1, 0)**2; r(0, 0, 2) = r(0, 0, 2) + r0*l(0, 0, 1)**2
        r(1, 1, 0) = r(1, 1, 0) + r0*l(1, 0, 0)*l(0, 1, 0)
        r(1, 0, 1) = r0*l(1, 0, 0)*l(0, 0, 1); r(0, 1, 1) = r0*l(0, 1, 0)*l(0, 0, 1)
        z(0, 0, 0) = a*rho*sin(theta) + h*sin(n*zeta)
        z(1, 0, 0) = a*sin(theta); z(0, 1, 0) = a*rho*cos(theta); z(0, 0, 1) = h*n*cos(n*zeta)
        z(1, 1, 0) = a*cos(theta); z(0, 2, 0) = -a*rho*sin(theta); z(0, 0, 2) = -h*n**2*sin(n*zeta)
        point%x = turned(r(0, 0, 0), 0.0_dp, z(0, 0, 0))
        do i = 1, 3
            k = 0; k(i) = 1
            point%xu(:, i) = turned(r(k(1), k(2), k(3)), merge(r(0, 0, 0), 0.0_dp, i == 3), &
                z(k(1), k(2), k(3)))
            do j = 1, 3
                k = 0; k(i) = 1; k(j) = k(j) + 1
                point%xuu(:, i, j) = turned(r(k(1), k(2), k(3)) &
                    - merge(r(0, 0, 0), 0.0_dp, i == 3 .and. j == 3), &
                    merge(first(j), 0.0_dp, i == 3) + merge(first(i), 0.0_dp, j == 3), &
                    z(k(1), k(2), k(3)))
            end do
        end do
        point%psi1 = 2*rho*self%flux; point%psi2 = 2*self%flux; point%iota = self%iota
    contains
        real(dp) function first(m)
            integer, intent(in) :: m
            integer :: l(3)
            l = 0; l(m) = 1
            first = r(l(1), l(2), l(3))
        end function first
        function turned(cr, cp, cz) result(v)
            real(dp), intent(in) :: cr, cp, cz
            real(dp) :: v(3)
            v = [cr*cos(zeta) - cp*sin(zeta), cr*sin(zeta) + cp*cos(zeta), cz]
        end function turned
    end subroutine tube_evaluate

    function tube_field(tube, x, rho) result(b)
        ! B = 2 flux major (x_zeta + iota x_theta)/(minor R)^2 from the position
        type(tube_t), intent(in) :: tube
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: rho
        real(dp) :: b(3), r, phi, u, v, br, bz, f
        r = hypot(x(1), x(2)); phi = atan2(x(2), x(1))
        u = tube%major*log(r/tube%major) - tube%helix*cos(tube%n*phi)
        v = x(3) - tube%helix*sin(tube%n*phi)
        rho = hypot(u, v)/tube%minor
        br = -r/tube%major*(tube%helix*tube%n*sin(tube%n*phi) + tube%iota*v)
        bz = tube%helix*tube%n*cos(tube%n*phi) + tube%iota*u
        f = 2*tube%flux*tube%major/(tube%minor*r)**2
        b = f*[br*x(1)/r - x(2), br*x(2)/r + x(1), bz]
    end function tube_field

    subroutine cartesian_evaluate(self, y, point)
        class(cartesian_t), intent(in) :: self
        real(dp), intent(in) :: y(3)
        type(ec_point_t), intent(out) :: point
        real(dp), parameter :: h = 1.0e-5_dp
        real(dp) :: up, down, e(3)
        integer :: i
        point%xy = reshape([1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
        point%x = y
        point%b = self%field*tube_field(self%tube, y, point%rho)
        point%inside = point%rho <= 1
        if (.not. point%inside) return
        do i = 1, 3
            e = 0; e(i) = h
            point%by(:, i) = self%field*(tube_field(self%tube, y + e, up) &
                - tube_field(self%tube, y - e, down))/(2*h)
            point%ny(i) = -0.6_dp*self%n0*(up**2 - down**2)/(2*h)
            point%ty(i) = -self%t0*(up**2 - down**2)/(2*h)
        end do
        point%density = self%n0*(1 - 0.6_dp*point%rho**2)
        point%temperature = max(self%t0*(1 - point%rho**2), 1.0_dp)
    end subroutine cartesian_evaluate
end module ec_test_media
