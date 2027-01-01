module ec_bernstein_cases
    ! Electron Bernstein waves (docs/cyclotron-wave-conversion.md): dispersion relation against its
    ! integral over the time, rays against a quadrature across a slab, conserved quantities, and the
    ! start at the cut-off against full waves.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_ec_bernstein
    use milca_ec_waves, only: ec_wave_t, ec_ray_t, ec_trace, ec_refract, ec_point_t, EC_O_MODE, &
        EC_OK, EC_REST_ENERGY
    use milca_ec_deposition, only: ec_flux_medium_t, ec_flux_medium, ec_deposit
    use milca_ec_slab, only: ec_slab_t, ec_slab, ec_slab_conversion, ec_cold_tensor, EC_SLAB_OK
    use milca_ec_warm_slab, only: ec_warm_t, ec_warm_scatter, ec_warm_coefficient
    use ec_test_media
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), light = 299792458.0_dp, frequency = 28.0e9_dp
    real(dp), parameter :: k0 = 2*pi*frequency/light
    ! Field of the resonance [T], omega m/e, and density of the cut-off [m^-3], epsilon_0 m omega^2/e^2
    real(dp), parameter :: resonant = 2*pi*frequency*EC_REST_ENERGY/light**2
    real(dp), parameter :: critical = 8.8541878188e-12_dp*resonant*2*pi*frequency/1.602176634e-19_dp
contains
    subroutine require(value, expected, tolerance, name)
        real(dp), intent(in) :: value, expected, tolerance
        character(*), intent(in) :: name
        print '(a, 2es16.8, a, es9.2)', name//':', value, expected, '  tolerance', tolerance
        if (.not. abs(value - expected) <= tolerance) error stop 'ec_bernstein: FAIL'
    end subroutine require

    complex(dp) function gordeyev(perp2, par, x, y, u) result(d)
        ! D = N^2 + (2X/u) (1 + i int_0^inf exp(i t - N_par^2 u t^2/4 - b (1 - cos Y t)) dt), the
        ! response of free electrons along their orbits, by the trapezoidal rule with end correction
        real(dp), intent(in) :: perp2, par, x, y, u
        real(dp) :: h, t, last, b
        complex(dp) :: s
        integer :: i, n
        b = perp2*u/(2*y**2); last = sqrt(160/(par**2*u))
        n = 400000; h = last/n
        s = 0.5_dp
        do i = 1, n
            t = i*h
            s = s + exp((0, 1)*t - par**2*u*t**2/4 - b*(1 - cos(y*t)))
        end do
        ! Euler-Maclaurin: -h^2/12 times -f'(0) = i
        s = s*h + (0, 1)*h**2/12
        d = perp2 + par**2 + 2*x/u*(1 + (0, 1)*s)
    end function gordeyev

    subroutine check_dispersion()
        real(dp), parameter :: y(4) = [0.85_dp, 0.97_dp, 0.6_dp, 0.52_dp]
        real(dp), parameter :: perp(4) = [3.0_dp, 20.0_dp, 45.0_dp, 30.0_dp]
        real(dp), parameter :: u = 2.0e-3_dp, par = 0.6_dp, x = 1.7_dp
        real(dp) :: n2, a, scale, error(2)
        complex(dp) :: d, g(5), e
        integer :: i
        do i = 1, 4
            call bernstein_dispersion(perp(i)**2, par, x, y(i), u, d, g)
            e = gordeyev(perp(i)**2, par, x, y(i), u)
            print '(a, f6.2, 2(2x, 2es18.9))', 'N_perp, D, integral', perp(i), d, e
            scale = 2*x/u
            call require(abs(d - e)/scale, 0.0_dp, 1.0e-8_dp, 'dispersion')
        end do
        ! First order in b of the warm slab, D - N^2 - ... = N_perp^2 (eps_xx - 1 + a N_perp^2)
        do i = 1, 2
            n2 = 4.0_dp/i; a = ec_warm_coefficient(x, 0.8_dp, 2/u)
            call bernstein_dispersion(n2, 1.0e-4_dp, x, 0.8_dp, u, d, g)
            error(i) = real(d) - n2*(1 - x/(1 - 0.8_dp**2) + a*n2)
        end do
        print '(a, 2es12.4)', 'second order in b', error
        call require(error(1)/error(2), 8.0_dp, 0.2_dp, 'order of the neglected term')
    end subroutine check_dispersion

    subroutine check_derivative()
        real(dp) :: v(5), h
        complex(dp) :: d, g(5), up, down, none(5)
        integer :: i
        v = [400.0_dp, 0.55_dp, 1.4_dp, 0.93_dp, 3.0e-3_dp]
        call bernstein_dispersion(v(1), v(2), v(3), v(4), v(5), d, g)
        do i = 1, 5
            h = 1.0e-5_dp*v(i)
            v(i) = v(i) + h
            call bernstein_dispersion(v(1), v(2), v(3), v(4), v(5), up, none)
            v(i) = v(i) - 2*h
            call bernstein_dispersion(v(1), v(2), v(3), v(4), v(5), down, none)
            v(i) = v(i) + h
            up = (up - down)/(2*h)
            print '(a, i2, 4es14.5)', 'derivative', i, g(i), up
            call require(abs(g(i) - up)/abs(up), 0.0_dp, 1.0e-7_dp, 'derivative')
        end do
    end subroutine check_derivative

    subroutine check_slab()
        ! Across a slab the index along it is constant and N_perp is the local root. Its optical
        ! depth is the integral of 2 k Im(D)/(dD/dN_x), here for a wave into a rising field
        type(slab_t) :: medium
        type(ec_wave_t) :: wave
        type(ec_ray_t) :: ray
        real(dp) :: x, perp, u, n(3), tau, h, x0, x1, error
        real(dp), parameter :: ny = 0.1_dp, nz = 0.55_dp
        complex(dp) :: d, g(5)
        integer :: i, last
        integer, parameter :: m = 4000
        medium%b0 = 0.88_dp*resonant; medium%slope = 2.0_dp; medium%rise = 12*critical
        medium%base = 0.5_dp*critical; medium%warm = 800; medium%warmer = 3000
        medium%length = 0.3_dp; medium%right = 0.2_dp
        wave%frequency = frequency; wave%tolerance = 1.0e-9_dp
        call at(0.01_dp)
        n = [-sqrt(perp**2 - ny**2), ny, nz]
        call bernstein_trace(medium, wave, [0.01_dp, 0.0_dp, 0.0_dp], n, ray)
        last = size(ray%t)
        call require(real(ray%status, dp), real(EC_OK, dp), 0.0_dp, 'status')
        call require(ray%hamiltonian, 0.0_dp, 1.0e-7_dp, 'D along the ray')
        call require(maxval(abs(ray%z(6, :) - nz)) + maxval(abs(ray%z(5, :) - ny)), 0.0_dp, &
            1.0e-10_dp, 'index along the slab')
        ! Where the optical depth is between 0.1 and 5
        i = count(ray%z(7, :) < 5); x1 = ray%z(1, i); x0 = ray%z(1, 1)
        h = (x1 - x0)/m; tau = 0; error = 0
        call at(x1)
        error = abs(norm2(ray%z(4:5, i)) - perp)/perp
        do last = 0, m
            call at(x0 + last*h)
            tau = tau + merge(1, merge(4, 2, modulo(last, 2) == 1), last == 0 .or. last == m)*h/3 &
                *2*k0*aimag(d)/(2*real(g(1))*sqrt(perp**2 - ny**2))
        end do
        print '(a, 3f12.6)', 'end, optical depth', x1, ray%z(7, i), tau
        call require(error, 0.0_dp, 1.0e-6_dp, 'N across the field')
        call require(ray%z(7, i)/tau, 1.0_dp, 1.0e-5_dp, 'optical depth')
    contains
        subroutine at(position)
            real(dp), intent(in) :: position
            real(dp) :: y
            x = (medium%base + medium%rise*position)/critical
            y = medium%b0*(1 + medium%slope*position)/resonant
            u = 2*(medium%warm + medium%warmer*position)/EC_REST_ENERGY
            perp = bernstein_index(nz, x, y, u)
            call bernstein_dispersion(perp**2, nz, x, y, u, d, g)
        end subroutine at
    end subroutine check_slab

    subroutine check_torus()
        ! Axisymmetric torus as a flux chart: R N_phi is constant, and the shells hold the power
        type(tube_t), target :: tube
        type(ec_flux_medium_t) :: medium
        type(ec_wave_t) :: wave
        type(ec_ray_t) :: ray, cold
        type(ec_point_t) :: p
        real(dp) :: s(11), edges(21), share(20), y0(3), n0(3), c, depth, length, spread, first, now
        real(dp) :: d(3), normal(3), n_in(3)
        integer :: i, status
        tube%helix = 0; tube%iota = 0.6_dp
        s = [((i - 1)/10.0_dp, i=1, 11)]
        edges = [((i - 1)/20.0_dp, i=1, 21)]
        call ec_flux_medium(tube, 0.95_dp*resonant/(2*tube%flux/(tube%minor**2)), 1, s, &
            3*critical*(1 - s) + 0.02_dp*critical, 1500*(1 - s) + 30, medium, status)
        if (status /= 0) error stop 'medium'
        wave%frequency = frequency; wave%tolerance = 1.0e-8_dp
        call medium%evaluate([1.0_dp, 0.0_dp, 0.0_dp], p)
        ! The cut-off lies at rho = 0.82, at the optimal angle to B there
        normal = [-1.0_dp, 0.0_dp, 0.0_dp]
        d = [0.0_dp, 0.685_dp, 0.03_dp]; d(1) = -sqrt(1 - sum(d**2))
        call ec_refract(wave, p, normal, d, n_in, status)
        if (status /= EC_OK) error stop 'refraction'
        call ec_trace(medium, wave, [1.0_dp, 0.0_dp, 0.0_dp], n_in, cold)
        call bernstein_launch(medium, wave, cold, c, depth, length, y0, n0, status)
        print '(a, i3, 3f10.5, 2(3f9.4, 2x))', 'start', status, c, depth, length, y0, n0
        if (status /= 0) error stop 'start'
        call bernstein_trace(medium, wave, y0, n0, ray)
        call require(real(ray%status, dp), real(EC_OK, dp), 0.0_dp, 'status')
        spread = 0; first = 0
        do i = 1, size(ray%t)
            call medium%evaluate(ray%z(1:3, i), p)
            now = p%x(1)*ray%z(5, i) - p%x(2)*ray%z(4, i)
            if (i == 1) first = now
            spread = max(spread, abs(now/first - 1))
        end do
        call require(spread, 0.0_dp, 1.0e-6_dp, 'R N_phi')
        call require(ray%hamiltonian, 0.0_dp, 1.0e-6_dp, 'D along the ray')
        call ec_deposit(ray, edges, share)
        i = size(ray%t)
        print '(a, 3f10.5)', 'optical depth, mean rho, length', ray%z(7, i), ray%z(8, i), ray%t(i)
        call require(sum(share), 1 - exp(-ray%z(7, i)), 1.0e-12_dp, 'power in the shells')
        call require(merge(1.0_dp, 0.0_dp, ray%z(7, i) > 20), 1.0_dp, 0.0_dp, 'absorbed')
        ! The electrostatic ray may start twice as far behind the resonance
        now = ray%z(8, i)
        call bernstein_launch(medium, wave, cold, c, depth, length, y0, n0, status, margin=0.1_dp)
        if (status /= 0) error stop 'start'
        call bernstein_trace(medium, wave, y0, n0, ray)
        call require(ray%z(8, size(ray%t)), now, 0.01_dp, 'mean rho for another start')
    end subroutine check_torus

    subroutine check_launch()
        ! An O mode ray in a slab converts what the full wave of the same slab does
        type(slab_t) :: medium
        type(ec_wave_t) :: wave
        type(ec_ray_t) :: ray
        type(ec_point_t) :: p
        type(ec_slab_t) :: slab
        real(dp), parameter :: kl(3) = [8.0_dp, 19.9_dp, 20.1_dp], y = 0.85_dp
        real(dp) :: nz, n(3), d(3), c(3), t, r(2), depth, length, y0(3), n0(3), x, last
        integer :: i, k, status
        wave%frequency = frequency
        medium%b0 = y*resonant; medium%right = 1; medium%warm = 50
        last = 0
        do i = 1, 3
            medium%rise = critical*k0/kl(i); medium%length = kl(i)/k0
            nz = sqrt(y/(1 + y)) + 0.06_dp
            d = [sqrt(1 - nz**2 - 0.05_dp**2), 0.05_dp, nz]
            call medium%evaluate([0.0_dp, 0.0_dp, 0.0_dp], p)
            call ec_refract(wave, p, [1.0_dp, 0.0_dp, 0.0_dp], d, n, status)
            call ec_trace(medium, wave, [0.0_dp, 0.0_dp, 0.0_dp], n, ray)
            call bernstein_launch(medium, wave, ray, c(i), depth, length, y0, n0, status)
            if (status /= 0) error stop 'start'
            x = (1 + y)*kl(i) + 15
            call ec_slab([(x*k/3, k=0, 3)], [(x*k/(3*kl(i)), k=0, 3)], &
                spread([0.0_dp, 0.0_dp, y], 2, 4), slab, status)
            call ec_slab_conversion(slab, 0.05_dp, nz, EC_O_MODE, t, r, status)
            if (status /= EC_SLAB_OK) error stop 'full wave'
            print '(a, 4f12.6)', 'k_0 L, converted, full wave, X at the start', length, c(i), t, &
                y0(1)*k0/kl(i)
            call require(length, kl(i), 1.0e-4_dp*kl(i), 'scale length')
            call require(c(i), t, merge(1.0e-5_dp, 0.015_dp, kl(i) < BERNSTEIN_SHORT), 'converted')
            call require(y0(1)*k0/kl(i), 1.05_dp*(1 - y**2), 1.0e-4_dp, 'start')
            call require(norm2(n0(2:3) - d(2:3)), 0.0_dp, 1.0e-6_dp, 'index along the layer')
            call require(merge(1.0_dp, 0.0_dp, n0(1) < 0), 1.0_dp, 0.0_dp, 'backward wave')
        end do
    end subroutine check_launch

    subroutine check_full()
        ! Behind the upper hybrid resonance the phase of E_x of the full wave in the warm slab runs
        ! backwards as the integral of the local root of det(N N - N^2 + eps) = 0 in that medium.
        ! The electrostatic root differs from it by the order of b, which the slab neglects, and by
        ! eps_xy^2/(eps_xx N^2), which the electrostatic wave neglects and which falls as 1/mu
        type(ec_slab_t) :: slab
        type(ec_warm_t) :: warm
        real(dp), parameter :: length = 40.0_dp, y = 0.85_dp, mu(2) = [20000.0_dp, 80000.0_dp]
        real(dp) :: nz, x, s, h, phase, exact, electrostatic, perp, n, b, other, bound
        complex(dp) :: step
        integer :: i, j, k, status
        x = (1 + y)*length + 15; nz = sqrt(y/(1 + y))
        call ec_slab([(x*k/3, k=0, 3)], [(x*k/(3*length), k=0, 3)], &
            spread([0.0_dp, 0.0_dp, y], 2, 4), slab, status)
        do j = 1, 2
            call ec_warm_scatter(slab, 0.0_dp, nz, mu(j), 8.0_dp, 0.05_dp, warm, status)
            if (status /= EC_SLAB_OK) error stop 'full wave'
            phase = 0; exact = 0; electrostatic = 0; b = 0; bound = 0
            do i = 1, size(warm%x) - 1
                s = (warm%x(i) + warm%x(i + 1))/(2*length); h = warm%x(i + 1) - warm%x(i)
                if (s < 1.03_dp*(1 - y**2) .or. s > 1.08_dp*(1 - y**2)) cycle
                perp = bernstein_index(nz, s, y, 2/mu(j))
                n = medium_root(perp, s, mu(j))
                step = warm%e(1, i + 1, 1)/warm%e(1, i, 1)
                phase = phase - atan2(aimag(step), real(step))
                exact = exact + n*h; electrostatic = electrostatic + perp*h
                b = max(b, perp**2/(mu(j)*y**2))
                other = (s*y/(1 - y**2))**2/(abs(1 - s/(1 - y**2))*n**2)
                bound = max(bound, other)
            end do
            print '(a, f9.0, 5f12.5)', 'mu, phase, root of the slab, electrostatic, b, other', mu(j), &
                phase, exact, electrostatic, b, bound
            ! The interval starts and ends with a phase of the weaker waves, below a radian
            call require(phase/exact, 1.0_dp, 1/exact, 'full wave')
            call require(electrostatic/exact, 1.0_dp, b + bound, 'electrostatic')
        end do
    contains
        real(dp) function medium_root(guess, s, mu) result(n)
            real(dp), intent(in) :: guess, s, mu
            real(dp) :: f, up, down, h
            integer :: it
            n = guess
            do it = 1, 50
                h = 1.0e-5_dp*n
                f = determinant(n, s, mu); up = determinant(n + h, s, mu); down = determinant(n - h, s, mu)
                h = f*2*h/(up - down); n = n - h
                if (abs(h) < 1.0e-10_dp*n) exit
            end do
        end function medium_root

        real(dp) function determinant(nx, s, mu) result(f)
            real(dp), intent(in) :: nx, s, mu
            complex(dp) :: w(3, 3)
            real(dp) :: v(3)
            integer :: m
            v = [nx, 0.0_dp, nz]
            w = ec_cold_tensor(cmplx(s, 0, dp), cmplx([0.0_dp, 0.0_dp, y], 0, dp), 0.0_dp)
            w(1, 1) = w(1, 1) + ec_warm_coefficient(s, y, mu)*nx**2
            do m = 1, 3
                w(:, m) = w(:, m) + v*v(m); w(m, m) = w(m, m) - sum(v**2)
            end do
            f = real(w(1, 1)*(w(2, 2)*w(3, 3) - w(2, 3)*w(3, 2)) - w(1, 2)*(w(2, 1)*w(3, 3) &
                - w(2, 3)*w(3, 1)) + w(1, 3)*(w(2, 1)*w(3, 2) - w(2, 2)*w(3, 1)))
        end function determinant
    end subroutine check_full
end module ec_bernstein_cases

program test_ec_bernstein
    use ec_bernstein_cases
    implicit none
    character(32) :: name
    call get_command_argument(1, name)
    select case (name)
    case ('dispersion'); call check_dispersion()
    case ('derivative'); call check_derivative()
    case ('slab'); call check_slab()
    case ('torus'); call check_torus()
    case ('launch'); call check_launch()
    case ('full'); call check_full()
    case default; error stop 'test_ec_bernstein: unknown case'
    end select
    print '(a)', 'ec_bernstein '//trim(name)//': PASS'
end program test_ec_bernstein
