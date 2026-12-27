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
        real(dp) :: left = 0, right = 1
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
        point%temperature = self%warm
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
        end do
        point%density = self%n0*(1 - 0.6_dp*point%rho**2)
        point%temperature = max(self%t0*(1 - point%rho**2), 1.0_dp)
    end subroutine cartesian_evaluate
end module ec_test_media

program test_ec_waves
    ! Limits, conservation laws and derivatives of docs/electron-cyclotron-waves.md
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_special_dnestrovskii, only: dnestrovskii
    use milca_flux_chart, only: flux_point_t
    use milca_shkarofsky, only: shkarofsky, SHKAROFSKY_TOP
    use milca_ec_waves
    use milca_ec_deposition
    use milca_profile_geometry, only: shell_volumes
    use ec_test_media
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), light = 299792458.0_dp
    ! X = 1 and Y = 1 at the frequency of the slab tests
    real(dp), parameter :: frequency = 100.0e9_dp, charge = 1.602176634e-19_dp
    real(dp), parameter :: mass = EC_REST_ENERGY*charge/light**2
    real(dp), parameter :: resonant = 2*pi*frequency*mass/charge
    real(dp), parameter :: critical = 8.8541878188e-12_dp*mass*(2*pi*frequency/charge)**2
    character(32) :: name
    call get_command_argument(1, name)
    select case (name)
    case ('functions'); call check_functions()
    case ('vacuum'); call check_vacuum()
    case ('slab'); call check_slab()
    case ('cutoff'); call check_cutoff()
    case ('snell'); call check_snell()
    case ('absorption'); call check_absorption()
    case ('depth'); call check_depth()
    case ('angle'); call check_angle()
    case ('relativistic'); call check_relativistic()
    case ('derivative'); call check_derivative()
    case ('torus'); call check_torus()
    case default; error stop 'unknown case'
    end select
    print '(3a)', 'ec_waves ', trim(name), ': PASS'
contains
    subroutine require(value, expected, tolerance, text)
        real(dp), intent(in) :: value, expected, tolerance
        character(*), intent(in) :: text
        print '(a, 2es16.8, a, es9.2)', text//': ', value, expected, '  tolerance', tolerance
        if (.not. abs(value - expected) <= tolerance) error stop 'failed'
    end subroutine require

    subroutine check_functions()
        ! Against the definition, integrated along real t, and against F_(5/2), F_(7/2) at a = 0
        real(dp), parameter :: z(5) = [-60.0_dp, -4.0_dp, -0.3_dp, 2.0_dp, 45.0_dp]
        real(dp), parameter :: a(4) = [1.0e-3_dp, 0.4_dp, 1.5_dp, 12.0_dp]
        complex(dp) :: f(0:SHKAROFSKY_TOP), value, slope, up(0:SHKAROFSKY_TOP), &
            down(0:SHKAROFSKY_TOP)
        integer :: i, j, k, status
        do i = 1, size(z)
            do j = 1, size(a)
                call shkarofsky(z(i), a(j), f)
                do k = 3, 6
                    value = integral(k + 0.5_dp, z(i), a(j))
                    call require(abs(f(k) - value), 0.0_dp, 3.0e-5_dp, 'definition')
                end do
            end do
            call shkarofsky(z(i), 0.0_dp, f)
            do k = 2, 3
                call dnestrovskii(2*k + 1, z(i), value, slope, status)
                call require(real(f(k)), real(value), 2.0e-6_dp, 'Dnestrovskii, real')
                if (abs(z(i)) < 30) &
                    call require(aimag(f(k)), aimag(value), 2.0e-6_dp, 'Dnestrovskii, imaginary')
            end do
        end do
        call shkarofsky(-2.0_dp, 0.7_dp, f)
        call shkarofsky(-2.0_dp, 0.7_dp + 1.0e-5_dp, up)
        call shkarofsky(-2.0_dp, 0.7_dp - 1.0e-5_dp, down)
        call require(abs((up(3) - down(3))/2.0e-5_dp - (f(2) - 2*f(3) + f(4))), 0.0_dp, 1.0e-8_dp, &
            'derivative in a')
    end subroutine check_functions

    complex(dp) function integral(q, z, a) result(total)
        ! Simpson's rule up to t = 200
        real(dp), intent(in) :: q, z, a
        integer, parameter :: n = 400000
        complex(dp) :: p, e
        real(dp) :: t, h, w
        integer :: i
        total = 0; h = 200.0_dp/n
        do i = 0, n
            t = i*h; w = merge(1, merge(4, 2, mod(i, 2) == 1), i == 0 .or. i == n)
            p = cmplx(1.0_dp, -t, dp)
            e = exp(cmplx(0.0_dp, z*t, dp) - a*t**2/p)
            total = total + w*e*p**(-q)
        end do
        total = -(0, 1)*total*h/3
    end function integral

    type(slab_t) function slab(x, y) result(medium)
        ! Constant X = x and Y = y
        real(dp), intent(in) :: x, y
        medium%base = x*critical; medium%b0 = y*resonant
    end function slab

    subroutine start(medium, wave, x0, angle, elevation, y0, n0)
        ! N on the dispersion relation at x0 in the direction of the angle to x towards y and the
        ! elevation towards z
        type(slab_t), intent(in) :: medium
        type(ec_wave_t), intent(in) :: wave
        real(dp), intent(in) :: x0, angle, elevation
        real(dp), intent(out) :: y0(3), n0(3)
        type(ec_point_t) :: point
        real(dp) :: e(3), y(3), d, g(3), h(3), hx, x
        integer :: it
        y0 = [x0, 0.0_dp, 0.0_dp]
        call medium%evaluate(y0, point)
        y = point%b/resonant; x = point%density/critical
        e = [cos(elevation)*cos(angle), cos(elevation)*sin(angle), sin(elevation)]
        n0 = e
        do it = 1, 50
            call ec_dispersion(wave%mode, n0, y, x, d, g, h, hx)
            n0 = n0 - e*d/dot_product(g, e)
        end do
    end subroutine start

    subroutine check_vacuum()
        ! X = 0: a straight ray with N = 1 for both modes
        type(slab_t) :: medium
        type(ec_wave_t) :: wave
        type(ec_ray_t) :: ray
        real(dp) :: n0(3), x(3)
        integer :: mode, last
        medium = slab(0.0_dp, 0.7_dp); medium%slope = 0.5_dp; medium%tilt = 0.4_dp
        n0 = [0.6_dp, 0.48_dp, 0.64_dp]
        do mode = 1, 2
            wave = ec_wave_t(frequency, mode)
            call ec_trace(medium, wave, [0.0_dp, 0.0_dp, 0.0_dp], n0, ray)
            last = size(ray%t)
            if (ray%status /= EC_OK) error stop 'vacuum ray'
            x = ray%z(1:3, last)
            call require(norm2(x - n0*dot_product(x, n0)), 0.0_dp, 1.0e-13_dp, &
                'distance from the line')
            call require(norm2(x), 2*ray%t(last), 1.0e-13_dp, 'length')
            call require(ray%z(7, last), 0.0_dp, 0.0_dp, 'optical depth')
        end do
    end subroutine check_vacuum

    subroutine check_slab()
        ! O mode across B with X = x/L: a parabola with the turning point at L cos^2(alpha) that
        ! returns after 2 L sin(2 alpha)
        type(slab_t) :: medium
        type(ec_wave_t) :: wave
        type(ec_ray_t) :: ray
        real(dp), parameter :: length = 0.8_dp, alpha = 0.7_dp
        real(dp) :: t
        integer :: i, last
        medium = slab(0.0_dp, 0.7_dp); medium%rise = critical/length
        medium%left = -1
        medium%right = 2
        wave = ec_wave_t(frequency, EC_O_MODE, absorption=.false.)
        call ec_trace(medium, wave, [0.0_dp, 0.0_dp, 0.0_dp], [cos(alpha), sin(alpha), 0.0_dp], ray)
        last = size(ray%t)
        do i = 1, last
            t = ray%t(i)
            if (t > 2*length*cos(alpha)) exit
            if (abs(ray%z(1, i) - (2*cos(alpha)*t - t**2/length)) > 1.0e-6_dp) &
                error stop 'parabola x'
            if (abs(ray%z(2, i) - 2*sin(alpha)*t) > 1.0e-10_dp) error stop 'parabola y'
        end do
        i = maxloc(ray%z(1, :), 1)
        call require(ray%z(1, i) + length*ray%z(4, i)**2, length*cos(alpha)**2, 1.0e-6_dp, &
            'turning point')
        call require(ray%hamiltonian, 0.0_dp, 1.0e-6_dp, 'Hamiltonian')
        i = minloc(abs(ray%t - 2*length*cos(alpha)), 1)
        t = ray%t(i) - 2*length*cos(alpha)
        call require(ray%z(2, i) - 2*sin(alpha)*t, 2*length*sin(2*alpha), 1.0e-6_dp, 'return')
    end subroutine check_slab

    subroutine check_cutoff()
        ! Perpendicular incidence: O at X = 1, X at X = 1 - Y from low density and Y < 1
        type(slab_t) :: medium
        type(ec_wave_t) :: wave
        type(ec_ray_t) :: ray
        real(dp), parameter :: y = 0.4_dp
        real(dp) :: y0(3), n0(3), other(3), found
        integer :: mode, i, status
        type(ec_point_t) :: point
        medium = slab(0.0_dp, y); medium%rise = critical; medium%left = -1; medium%right = 2
        do mode = 1, 2
            wave = ec_wave_t(frequency, mode, tolerance=1.0e-9_dp, absorption=.false.)
            call start(medium, wave, 0.01_dp, 0.0_dp, 0.0_dp, y0, n0)
            call ec_trace(medium, wave, y0, n0, ray)
            ! The turning point: N_x^2 = 0, extrapolated linearly in N_x^2
            i = maxloc(ray%z(1, :), 1)
            found = ray%z(1, i) + ray%z(4, i)**2*merge(1.0_dp, y/2, mode == 1)
            call require(found, merge(1.0_dp, 1 - y, mode == 1), 2.0e-5_dp, 'cut-off')
        end do
        ! A denser plasma behind a jump reflects
        medium%base = 0.61_dp*critical; medium%rise = 0
        call medium%evaluate([0.5_dp, 0.0_dp, 0.0_dp], point)
        wave%mode = EC_X_MODE
        call ec_refract(wave, point, [1.0_dp, 0.0_dp, 0.0_dp], [1.0_dp, 0.0_dp, 0.0_dp], other, &
            status)
        if (status /= EC_REFLECTED) error stop 'X mode behind its cut-off'
        medium%base = 0.59_dp*critical
        call medium%evaluate([0.5_dp, 0.0_dp, 0.0_dp], point)
        call ec_refract(wave, point, [1.0_dp, 0.0_dp, 0.0_dp], [1.0_dp, 0.0_dp, 0.0_dp], other, &
            status)
        if (status /= EC_OK) error stop 'X mode before its cut-off'
        ! N^2 = 1 - X (1 - X)/(1 - X - Y^2)
        call require(other(1)**2, 1 - 0.59_dp*0.41_dp/(0.41_dp - y**2), 1.0e-6_dp, 'X mode index')
    end subroutine check_cutoff

    subroutine check_snell()
        ! A ramp and a jump of density give the same index, and the tangential index is kept
        type(slab_t) :: medium
        type(ec_wave_t) :: wave
        type(ec_ray_t) :: ray
        type(ec_point_t) :: point
        real(dp) :: n0(3), inside(3)
        integer :: mode, last, status
        n0 = [0.8_dp, 0.36_dp, 0.48_dp]
        do mode = 1, 2
            wave = ec_wave_t(frequency, mode, tolerance=1.0e-9_dp, absorption=.false.)
            medium = slab(0.0_dp, 0.5_dp); medium%rise = 0.3_dp*critical; medium%tilt = 0.9_dp
            call ec_trace(medium, wave, [0.0_dp, 0.0_dp, 0.0_dp], n0, ray)
            last = size(ray%t)
            call medium%evaluate(ray%z(1:3, last), point)
            call ec_refract(wave, point, [1.0_dp, 0.0_dp, 0.0_dp], n0, inside, status)
            if (status /= EC_OK .or. ray%status /= EC_OK) error stop 'refraction'
            call require(ray%z(4, last), inside(1), 2.0e-7_dp, 'normal index')
            call require(norm2(ray%z(5:6, last) - n0(2:3)), 0.0_dp, 1.0e-12_dp, 'tangential index')
            call require(ray%hamiltonian, 0.0_dp, 1.0e-7_dp, 'Hamiltonian')
        end do
    end subroutine check_snell

    subroutine check_absorption()
        ! Against alpha = k e* . eps_a . e/|S| with the cold polarisation e, the exact Bessel
        ! functions and K_2 and another quadrature, in a plasma so thin that hot corrections to e
        ! vanish
        real(dp), parameter :: x = 1.0e-4_dp
        integer, parameter :: harmonic(4) = [1, 2, 2, 3], modes(4) = [1, 1, 2, 2]
        real(dp), parameter :: detune(4) = [0.96_dp, 0.95_dp, 0.95_dp, 0.93_dp]
        real(dp) :: y, npar, nperp, mu, rate, index, d, g(3), h(3), hx, expected, n(3)
        integer :: i, j
        do i = 1, 4
            do j = 1, 3
                npar = 0; mu = merge(500.0_dp, 100.0_dp/(3*j - 5), j == 1)
                y = (1/detune(i))/harmonic(i)
                nperp = sqrt(1 - npar**2 - x)
                n = [nperp, 0.0_dp, npar]
                call ec_dispersion(modes(i), n, [0.0_dp, 0.0_dp, y], x, d, g, h, hx)
                n(1) = sqrt(nperp**2 - d)
                call ec_dispersion(modes(i), n, [0.0_dp, 0.0_dp, y], x, d, g, h, hx)
                call ec_absorption(x, y, npar, n(1), mu, rate, index)
                expected = classical(harmonic(i), x, y, n, mu)
                ! alpha ds/dt = 2 rate with ds/dt = |dD/dN|
                call require(2*rate/norm2(g)/expected, 1.0_dp, 4.0e-3_dp, 'absorption coefficient')
            end do
        end do
    end subroutine check_absorption

    real(dp) function classical(harmonic, x, y, n, mu) result(alpha)
        integer, intent(in) :: harmonic
        real(dp), intent(in) :: x, y, n(3), mu
        complex(dp) :: e(3), m(3, 3), cofactor(3, 3)
        real(dp) :: s(3), a(6)
        integer :: i, j, k
        m = 0
        do i = 1, 3
            do j = 1, 3
                m(i, j) = n(i)*n(j)
            end do
            m(i, i) = m(i, i) - sum(n**2)
        end do
        m(1, 1) = m(1, 1) + 1 - x/(1 - y**2); m(2, 2) = m(2, 2) + 1 - x/(1 - y**2)
        m(3, 3) = m(3, 3) + 1 - x
        m(1, 2) = m(1, 2) + (0, 1)*x*y/(1 - y**2); m(2, 1) = m(2, 1) - (0, 1)*x*y/(1 - y**2)
        ! The null vector is any row of the cofactors
        do i = 1, 3
            j = mod(i, 3) + 1; k = mod(j, 3) + 1
            cofactor(i, :) = [m(j, 2)*m(k, 3) - m(j, 3)*m(k, 2), m(j, 3)*m(k, 1) - m(j, 1)*m(k, &
                3), &
                m(j, 1)*m(k, 2) - m(j, 2)*m(k, 1)]
        end do
        i = maxloc([(sum(abs(cofactor(i, :))), i=1, 3)], 1)
        e = cofactor(i, :)/norm2(abs(cofactor(i, :)))
        s = n - real(conjg(e)*sum(n*e))
        a = resonant_part(harmonic, x, y, n(3), n(1), mu)
        alpha = a(1)*abs(e(1))**2 + a(2)*abs(e(2))**2 + a(3)*abs(e(3))**2 &
            - 2*a(4)*aimag(conjg(e(1))*e(2)) + 2*a(5)*real(conjg(e(1))*e(3)) &
            - 2*a(6)*aimag(conjg(e(2))*e(3))
        alpha = alpha/norm2(s)
    end function classical

    function resonant_part(harmonic, x, y, npar, nperp, mu) result(a)
        ! Anti-Hermitian tensor of a Maxwell-Juettner distribution with exact Bessel functions as
        ! xx, yy, zz, -i xy, xz, -i yz
        integer, intent(in) :: harmonic
        real(dp), intent(in) :: x, y, npar, nperp, mu
        real(dp) :: a(6), r, u, u2, b, gam, k2, p(3)
        integer, parameter :: steps = 20000
        integer :: i
        a = 0
        r = (harmonic*y)**2 + npar**2 - 1
        if (r <= 0) return
        r = sqrt(r)
        call bessel_k2(mu, k2)
        do i = 1, steps - 1
            u = (harmonic*y*npar - r*cos(pi*i/steps))/(1 - npar**2)
            gam = harmonic*y + npar*u
            u2 = sqrt(max(gam**2 - 1 - u**2, 0.0_dp))
            b = nperp*u2/y
            p = [harmonic*y/nperp*bessel_jn(harmonic, b), &
                -u2*(bessel_jn(harmonic - 1, b) - bessel_jn(harmonic + 1, b))/2, &
                u*bessel_jn(harmonic, b)]
            a = a + [p**2, p(1)*p(2), p(1)*p(3), -p(2)*p(3)] &
                *exp(-mu*(gam - 1))*sin(pi*i/steps)
        end do
        ! 2 pi^2 X mu f du_par with f = mu exp(-mu gamma)/(4 pi K_2)
        a = a*2*pi**2*x*mu*mu/(4*pi*k2)*r/(1 - npar**2)*pi/steps
    end function resonant_part

    subroutine bessel_k2(mu, value)
        ! K_2(mu) exp(mu) = int_0^inf exp(-mu (cosh t - 1)) cosh 2t dt
        real(dp), intent(in) :: mu
        real(dp), intent(out) :: value
        integer :: i
        value = 0.5_dp
        do i = 1, 4000
            value = value + exp(-mu*(cosh(i*1.0e-3_dp) - 1))*cosh(i*2.0e-3_dp)
        end do
        value = value*1.0e-3_dp
    end subroutine bessel_k2

    subroutine check_depth()
        ! Slab with B = B0 (1 + x/L) across the ray in the limits of low density and temperature:
        !   tau_O1 = pi/2 k L X sqrt(1 - X)/mu,   tau_X2 = 2 pi k L X/mu,
        !   tau_O2 = 2 pi k L X (1 - X)^(3/2)/mu^2
        type(slab_t) :: medium
        type(ec_wave_t) :: wave
        type(ec_ray_t) :: ray
        real(dp), parameter :: length = 1.0_dp
        real(dp) :: y0(3), n0(3), k, mu, expected, tau(3), x
        integer :: i, j, last
        k = 2*pi*frequency/light
        do i = 1, 3
            do j = 1, 2
                x = merge(0.3_dp, 1.0e-3_dp, i /= 2)
                medium = slab(x, merge(1.0_dp, 0.5_dp, i == 1)); medium%slope = 1/length
                medium%warm = 200.0_dp*j; medium%length = length; medium%hottest = medium%warm
                medium%left = -0.05_dp; medium%right = 0.2_dp
                mu = EC_REST_ENERGY/medium%warm
                wave = ec_wave_t(frequency, merge(EC_X_MODE, EC_O_MODE, i == 2))
                call start(medium, wave, -0.05_dp, 0.0_dp, 0.0_dp, y0, n0)
                call ec_trace(medium, wave, y0, n0, ray)
                last = size(ray%t)
                select case (i)
                case (1); expected = pi/2*k*length*x*sqrt(1 - x)/mu
                case (2); expected = 2*pi*k*length*x/mu
                case (3); expected = 2*pi*k*length*x*(1 - x)**1.5_dp/mu**2
                end select
                tau(j) = ray%z(7, last)/expected
                print '(a, i0, a, f8.1, 2es14.6, f10.5)', 'case ', i, ' T ', medium%warm, &
                    ray%z(7, last), expected, tau(j)
            end do
            ! The corrections are linear in the temperature
            call require(2*tau(1) - tau(2), 1.0_dp, 1.0e-3_dp, 'optical depth in the cold limit')
            call require(tau(1), 1.0_dp, 1.0e-2_dp, 'optical depth at 200 eV')
        end do
    end subroutine check_depth

    subroutine check_angle()
        ! Oblique waves in a dense plasma against the root of the determinant by Newton's method.
        ! The Hermitian part comes from the definition of F_q, the anti-Hermitian part from exact
        ! Bessel functions. At the first harmonic the resonant plasma screens the field that turns
        ! with the electrons.
        integer, parameter :: modes(4) = [1, 1, 2, 1]
        real(dp), parameter :: field(4) = [1.02_dp, 0.95_dp, 0.51_dp, 0.51_dp]
        real(dp), parameter :: npar(4) = [0.15_dp, 0.4_dp, 0.3_dp, 0.3_dp]
        real(dp) :: x, y, mu, rate, index, d, g(3), h(3), hx, n(3)
        complex(dp) :: q, e(6), step, p1
        integer :: i, it
        do i = 1, 4
            x = 0.4_dp; mu = 200; y = field(i)
            n = [sqrt(1 - x - npar(i)**2), 0.0_dp, npar(i)]
            do it = 1, 40
                call ec_dispersion(modes(i), n, [0.0_dp, 0.0_dp, y], x, d, g, h, hx)
                n(1) = n(1) - d/g(1)
            end do
            call ec_absorption(x, y, npar(i), n(1), mu, rate, index)
            e = tensor(x, y, npar(i), n(1), mu)
            q = n(1)**2
            do it = 1, 40
                p1 = (determinant(q + 1.0e-6_dp, e, npar(i), n(1)) &
                    - determinant(q - 1.0e-6_dp, e, npar(i), n(1)))/2.0e-6_dp
                step = determinant(q, e, npar(i), n(1))/p1; q = q - step
            end do
            print '(a, 5es13.5)', 'N_perp^2 ', q, index, rate, n(1)**2
            call require(rate, aimag(q), 1.0e-3_dp*aimag(q), 'absorption at an angle')
            call require(index, real(q), 1.0e-4_dp, 'index at an angle')
        end do
    end subroutine check_angle

    function tensor(x, y, npar, nperp, mu) result(e)
        ! xx, yy, zz, -i xy, xz, -i yz of a weakly relativistic Maxwellian for any Larmor radius:
        ! integral over t with the factor 1/p = 1/(1 - i t) in the temperature. The mean of J_n^2 is
        ! W = exp(-l) I_n(l), l = N_perp^2/(Y^2 mu p), and Bessel's equation gives the others from
        ! D = l dW/dl and D2 = l dD/dl.
        real(dp), intent(in) :: x, y, npar, nperp, mu
        real(dp), parameter :: step = 5.0e-4_dp
        complex(dp) :: e(6), p, w, d, d2, l, tw, part(6), total(6), one, two
        real(dp) :: c(0:12), t, a, weight
        integer :: n, m, k, j, i
        e = [1.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp]
        a = mu*npar**2/2
        do n = -3, 3
            m = abs(n)
            c = 0
            do k = m, 12
                do j = 0, (k - m)/2 ! series of I_m times that of exp(-l)
                    c(k) = c(k) + (-1)**(k - m)/(2.0_dp**(m + 2*j)*gamma(j + 1.0_dp) &
                        *gamma(m + j + 1.0_dp)*gamma(k - m - 2*j + 1.0_dp))
                end do
            end do
            total = 0
            do i = 0, 400000
                t = i*step; weight = merge(1, merge(4, 2, mod(i, 2) == 1), i == 0 .or. i == 400000)
                p = cmplx(1.0_dp, -t, dp)
                l = nperp**2/(y**2*mu*p)
                w = 0; d = 0; d2 = 0
                do k = 12, m, -1
                    w = w*l + c(k); d = d*l + k*c(k); d2 = d2*l + k**2*c(k)
                end do
                w = w*l**m; d = d*l**m; d2 = d2*l**m
                tw = l/2*(w + d)
                one = npar*(1 - 1/p); two = 1/(mu*p) + npar**2*(1 - 1/p)**2
                part = [(n*y/nperp)**2*w, (2*y/nperp)**2*(d2/2 - m**2/4.0_dp*w + tw), two*w, &
                    -n*(y/nperp)**2*d, n*y/nperp*one*w, y/nperp*one*d]
                total = total + weight*part*exp((0, 1)*mu*(1 - n*y)*t - a*t**2/p)/(p*sqrt(p))
            end do
            total = -(0, 1)*total*step/3
            e = e - mu**2*x*real(total)
            if (n > 0) e = e + (0, 1)*resonant_part(n, x, y, npar, nperp, mu)
        end do
    end function tensor

    complex(dp) function determinant(q, e, npar, nperp)
        complex(dp), intent(in) :: q, e(6)
        real(dp), intent(in) :: npar, nperp
        complex(dp) :: m(3, 3), s
        s = sqrt(q)
        m(1, :) = [e(1) - npar**2, (0, 1)*e(4), s*npar + e(5)*s/nperp]
        m(2, :) = [-(0, 1)*e(4), e(2) - npar**2 - q, (0, 1)*e(6)*s/nperp]
        m(3, :) = [m(1, 3), -m(2, 3), e(3) - q]
        determinant = m(1, 1)*(m(2, 2)*m(3, 3) - m(2, 3)*m(3, 2)) - m(1, 2)*(m(2, 1)*m(3, 3) &
            - m(2, 3)*m(3, 1)) + m(1, 3)*(m(2, 1)*m(3, 2) - m(2, 2)*m(3, 1))
    end function determinant

    subroutine check_relativistic()
        ! N_perp^2 of the exact relativistic dispersion relation from Trubnikov's integral, output
        ! of benchmarks/electron-cyclotron-waves/trubnikov.py: mode, X, Y, N_par, T_e [keV], Re, Im
        real(dp), parameter :: table(7, 14) = reshape([ &
            1.0_dp, 0.3085_dp, 0.505_dp, 0.264_dp, 0.5_dp, 0.641250_dp, 1.03507e-3_dp, &
            1.0_dp, 0.3085_dp, 0.505_dp, 0.264_dp, 2.0_dp, 0.641420_dp, 2.33506e-3_dp, &
            1.0_dp, 0.3085_dp, 0.505_dp, 0.264_dp, 5.0_dp, 0.642806_dp, 3.19662e-3_dp, &
            1.0_dp, 0.3085_dp, 0.515_dp, 0.264_dp, 5.0_dp, 0.644173_dp, 3.56185e-3_dp, &
            1.0_dp, 0.3085_dp, 0.505_dp, 0.264_dp, 10.0_dp, 0.645245_dp, 3.85366e-3_dp, &
            2.0_dp, 0.0123_dp, 0.507_dp, 0.250_dp, 0.4_dp, 0.921825_dp, 8.78467e-4_dp, &
            2.0_dp, 0.0123_dp, 0.509_dp, 0.250_dp, 0.4_dp, 0.921476_dp, 3.72866e-4_dp, &
            2.0_dp, 0.0098_dp, 0.4995_dp, 0.240_dp, 0.17_dp, 0.928098_dp, 1.67618e-3_dp, &
            2.0_dp, 0.0098_dp, 0.5015_dp, 0.245_dp, 0.17_dp, 0.926796_dp, 1.53433e-3_dp, &
            2.0_dp, 0.1500_dp, 0.505_dp, 0.264_dp, 5.0_dp, 0.684872_dp, 1.06392e-1_dp, &
            2.0_dp, 0.1500_dp, 0.520_dp, 0.264_dp, 10.0_dp, 0.722384_dp, 1.23421e-1_dp, &
            1.0_dp, 0.2000_dp, 0.970_dp, 0.300_dp, 5.0_dp, 0.713182_dp, 1.16048e-2_dp, &
            1.0_dp, 0.2000_dp, 0.970_dp, 0.300_dp, 20.0_dp, 0.710657_dp, 9.07784e-3_dp, &
            1.0_dp, 0.2000_dp, 0.920_dp, 0.400_dp, 20.0_dp, 0.658497_dp, 1.22093e-3_dp], [7, 14])
        real(dp) :: n(3), d, g(3), h(3), hx, rate, index
        integer :: i, it
        do i = 1, size(table, 2)
            associate (c => table(:, i))
                n = [sqrt(1 - c(2) - c(4)**2), 0.0_dp, c(4)]
                do it = 1, 40
                    call ec_dispersion(nint(c(1)), n, [0.0_dp, 0.0_dp, c(3)], c(2), d, g, h, hx)
                    n(1) = n(1) - d/g(1)
                end do
                call ec_absorption(c(2), c(3), c(4), n(1), EC_REST_ENERGY/(1.0e3_dp*c(5)), rate, &
                    index)
                ! Terms of the order T_e/(m c^2) are missing in the Hermitian part of the tensor
                call require(rate/c(7), 1.0_dp, max(0.01_dp, 0.005_dp*c(5)), &
                    'relativistic absorption')
                call require(index, c(6), 1.0e-4_dp*max(8.0_dp, c(5)**1.2_dp), 'relativistic index')
            end associate
        end do
    end subroutine check_relativistic

    subroutine check_derivative()
        ! Absorption and ray derivatives against central differences
        real(dp) :: tangent(5, 5), drate(5), rate, index, base(5), up(5), high, low, h
        type(slab_t) :: medium
        type(ec_wave_t) :: wave, moved
        type(ec_ray_t) :: ray, b
        real(dp), allocatable :: dz(:, :)
        real(dp) :: y0(3), n0(3), dz0(EC_STATE, 5), dscale(EC_SCALES, 5), z(EC_STATE, 2)
        integer :: i, k, s, mode
        base = [0.35_dp, 0.51_dp, 0.3_dp, 0.75_dp, 120.0_dp]
        tangent = 0
        do i = 1, 5
            tangent(i, i) = 1
        end do
        call ec_absorption(base(1), base(2), base(3), base(4), base(5), rate, index, tangent, drate)
        do i = 1, 5
            h = 1.0e-5_dp*base(i); up = 0; up(i) = h
            call ec_absorption(base(1) + up(1), base(2) + up(2), base(3) + up(3), base(4) + up(4), &
                base(5) + up(5), high, index)
            call ec_absorption(base(1) - up(1), base(2) - up(2), base(3) - up(3), base(4) - up(4), &
                base(5) - up(5), low, index)
            call require(drate(i)*base(i)/rate, (high - low)/(2*h)*base(i)/rate, 1.0e-6_dp, &
                'derivative of the absorption')
        end do
        do mode = 1, 2
            wave = ec_wave_t(frequency, mode, tolerance=1.0e-10_dp)
            medium = ramp(mode)
            call start(medium, wave, 0.1_dp, 0.3_dp, 0.2_dp, y0, n0)
            call ec_trace(medium, wave, y0, n0, ray)
            dz0 = 0; dscale = 0
            dz0(4:6, 1) = [0.3_dp, -0.2_dp, 0.5_dp]
            do k = 1, 4
                dscale(k, k + 1) = 1
            end do
            call ec_trace_tangent(medium, wave, ray, dz0, dscale, dz)
            do k = 1, 5
                do s = 1, 2
                    h = 1.0e-5_dp*(3 - 2*s)
                    moved = wave; medium = ramp(mode)
                    if (k == 2) moved%frequency = wave%frequency*exp(h)
                    if (k == 3) medium%base = medium%base*exp(h)
                    if (k == 3) medium%rise = medium%rise*exp(h)
                    if (k == 4) medium%warm = medium%warm*exp(h)
                    if (k == 5) medium%b0 = medium%b0*exp(h)
                    call ec_trace(medium, moved, y0, n0 + merge(h, 0.0_dp, k == 1)*dz0(4:6, 1), b)
                    z(:, s) = b%z(:, size(b%t))
                end do
                call require(dz(7, k), (z(7, 1) - z(7, 2))/2.0e-5_dp, &
                    1.0e-5_dp*ray%z(7, size(ray%t)), 'derivative of the optical depth')
                call require(dz(8, k), (z(8, 1) - z(8, 2))/2.0e-5_dp, 1.0e-6_dp, &
                    'derivative of int rho dP')
            end do
        end do
    end subroutine check_derivative

    type(slab_t) function ramp(mode) result(medium)
        integer, intent(in) :: mode
        medium = slab(0.05_dp, merge(0.96_dp, 0.49_dp, mode == 1)); medium%rise = 0.3_dp*critical
        medium%slope = 0.2_dp; medium%tilt = 0.3_dp; medium%warm = 1000
    end function ramp

    subroutine check_torus()
        ! Flux coordinates against Cartesian ones, power balance, angular momentum, derivatives
        type(tube_t), target :: tube
        type(cartesian_t) :: direct
        type(ec_flux_medium_t) :: medium
        type(ec_beam_t) :: beam, moved
        type(ec_result_t) :: result, one, two
        type(ec_ray_t) :: ray
        type(ec_point_t) :: point
        real(dp), parameter :: field = 1.0_dp, n0 = 6.0e19_dp, t0 = 30
        real(dp) :: s(41), edges(41), z0(EC_STATE), volume(40), x(3), before, after, h, e(3)
        real(dp) :: gradient(EC_OUTPUTS), n1, t1
        integer :: i, k, status, last, m
        s = [(i/40.0_dp, i=0, 40)]; edges = s
        call ec_flux_medium(tube, field, tube%n, s, n0*(1 - 0.6_dp*s), max(t0*(1 - s), 1.0_dp), &
            medium, status)
        if (status /= 0) error stop 'medium'
        beam%wave = ec_wave_t(140.0e9_dp, EC_X_MODE, tolerance=1.0e-9_dp)
        beam%position = [6.6_dp, 0.0_dp, 0.05_dp]; beam%direction = [-1.0_dp, 0.25_dp, 0.02_dp]
        call ec_enter(medium, beam%wave, beam%position, beam%direction/norm2(beam%direction), z0, &
            status)
        if (status /= EC_OK) error stop 'entry'
        call medium%evaluate(z0(1:3), point)
        call require(norm2(cross3(point%x - beam%position, beam%direction)), 0.0_dp, 1.0e-12_dp, &
            'entry on the line')
        call ec_heat(medium, beam, edges, result, gradient=.true.)
        if (result%status /= EC_OK) error stop 'ray in the torus'
        call require(sum(result%power), result%absorbed, 1.0e-13_dp, 'power balance')
        call require(sum(result%power*(edges(2:) + edges(:40))/2)/result%absorbed, result%mean, &
            2.0e-3_dp, 'mean label of the profile')
        call require(result%hamiltonian, 0.0_dp, 1.0e-7_dp, 'Hamiltonian')
        ! The same ray in Cartesian coordinates
        direct%tube = tube; direct%field = field; direct%n0 = n0; direct%t0 = t0
        direct%length = medium%length; direct%hottest = medium%hottest
        x = point%x + 1.0e-12_dp*beam%direction
        call ec_trace(direct, beam%wave, x, z0(4:6), ray)
        last = size(ray%t)
        call require(result%depth, ray%z(7, last), 1.0e-6_dp*ray%z(7, last), 'optical depth')
        call require(result%mean*result%absorbed, ray%z(8, last), 1.0e-7_dp, 'int rho dP')
        ! int J = 4 pi^2 a^2 R0 I_0(2 h/R0) I_1(c)/c with c = 2 a/R0
        volume = shell_volumes(tube, tube%n, edges)
        call require(sum(volume), 4*pi**2*tube%major*tube%minor**2*series(0, &
            2*tube%helix/tube%major) &
            *series(1, 2*tube%minor/tube%major), 1.0e-9_dp, 'volume')
        ! One of five field periods against the whole torus
        call require(norm2(shell_volumes(tube, 1, edges) - volume), 0.0_dp, 1.0e-9_dp, &
            'field period')
        ! B = B0 R0/R (1 + (iota rho a/R0)^2/2 + ...) next to the helical axis at R = R0 exp(h/R0)
        call medium%evaluate([0.0_dp, 0.0_dp, 0.0_dp], point)
        call require(ec_axis_field(medium), norm2(point%b), 1.0e-6_dp, 'field on the axis')
        ! Derivatives with respect to the launcher and the scales
        do k = 1, EC_PARAMETERS
            h = 1.0e-5_dp
            do m = 1, 2
                moved = beam; n1 = n0; t1 = t0
                h = -h
                e = 0
                if (k <= 6) e(modulo(k - 1, 3) + 1) = h
                if (k <= 3) moved%position = beam%position + e
                if (k > 3 .and. k <= 6) moved%direction = beam%direction + cross3(e, beam%direction)
                if (k == 7) moved%wave%frequency = beam%wave%frequency*exp(h)
                if (k == 8) n1 = n0*exp(h)
                if (k == 9) t1 = t0*exp(h)
                call ec_flux_medium(tube, field*merge(exp(h), 1.0_dp, k == 10), tube%n, s, &
                    n1*(1 - 0.6_dp*s), &
                    max(t1*(1 - s), 1.0_dp), medium, status)
                if (m == 1) then
                    call ec_heat(medium, moved, edges, one)
                else
                    call ec_heat(medium, moved, edges, two)
                end if
            end do
            h = 1.0e-5_dp
            gradient = (outputs(two) - outputs(one))/(2*h)
            do i = 1, EC_OUTPUTS
                call require(result%derivative(i, k), gradient(i), &
                    2.0e-5_dp*max(1.0_dp, abs(gradient(i))), 'derivative')
            end do
        end do
        ! Axisymmetry: R N_phi is conserved. A bundle of rays keeps the power balance
        tube%helix = 0
        call ec_flux_medium(tube, field, 1, s, n0*(1 - 0.6_dp*s), max(t0*(1 - s), 1.0_dp), &
            medium, status)
        beam%radius = 0.03_dp; beam%focus = 1; beam%rings = 3; beam%spokes = 6
        beam%position = [6.4_dp, 0.0_dp, 0.05_dp]; beam%direction = [-1.0_dp, 0.25_dp, 0.02_dp]
        call ec_heat(medium, beam, edges, result)
        call require(sum(result%power), result%absorbed, 1.0e-13_dp, 'power balance of a beam')
        associate (z => result%axis%z)
            last = size(z, 2) - 1
            call medium%evaluate(z(1:3, 1), point)
            before = point%x(1)*z(5, 1) - point%x(2)*z(4, 1)
            call medium%evaluate(z(1:3, last), point)
            after = point%x(1)*z(5, last) - point%x(2)*z(4, last)
            call require(after, before, 1.0e-7_dp, 'toroidal angular momentum')
            print '(a, 3f10.5)', 'absorbed, mean, width ', result%absorbed, result%mean, &
                result%width
        end associate
    end subroutine check_torus

    real(dp) function series(order, x)
        ! I_order(x)/x^order for small x
        integer, intent(in) :: order
        real(dp), intent(in) :: x
        series = (1 + x**2/4/(1 + order)*(1 + x**2/8/(2 + order)*(1 + x**2/12/(3 + &
            order))))/2.0_dp**order
    end function series

    function outputs(r) result(v)
        type(ec_result_t), intent(in) :: r
        real(dp) :: v(EC_OUTPUTS)
        v = [r%absorbed, r%mean*r%absorbed, (r%width**2 + r%mean**2)*r%absorbed, r%depth]
    end function outputs

    pure function cross3(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function cross3
end program test_ec_waves
