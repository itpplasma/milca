program test_current_drive
    ! Response of the electron current to single electrons (docs/electron-cyclotron-current.md)
    ! against published conductivities, the kinetic solution of milca_runaway_kinetics and exact
    ! balances
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_current_drive
    use milca_runaway_kinetics
    use ec_test_media, only: tube_t, tube_field
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), rest = 510998.95_dp
    character(32) :: name
    call get_command_argument(1, name)
    select case (name)
    case ('conductivity'); call conductivity()
    case ('balance'); call balance()
    case ('trapped'); call trapped()
    case ('electrons'); call electrons()
    case ('basis'); call basis()
    case ('unit'); call unit()
    case default; error stop 'unknown case'
    end select
    print '(3a)', 'current_drive ', trim(name), ': PASS'
contains
    subroutine close_to(value, reference, tolerance, text)
        real(dp), intent(in) :: value, reference, tolerance
        character(*), intent(in) :: text
        print '(a, 2es15.6, 2es10.2)', text, value, reference, value/reference - 1, tolerance
        if (.not. abs(value/reference - 1) < tolerance) error stop 'failed'
    end subroutine close_to

    subroutine wells(kind, b, weight)
        !! Field along a surface: uniform, a tokamak of inverse aspect ratio 0.2, several wells
        integer, intent(in) :: kind
        real(dp), intent(out) :: b(:), weight(:)
        real(dp) :: angle(size(b))
        integer :: i
        angle = [(2*pi*(i - 1)/size(b), i=1, size(b))]
        select case (kind)
        case (0); b = 1
        case (1); b = 1/(1 + 0.2_dp*cos(angle))
        case default
            b = 1 + 0.1_dp*cos(angle) + 0.07_dp*cos(5*angle) + 0.03_dp*sin(3*angle)
        end select
        weight = 1/b**2
    end subroutine wells

    subroutine conductivity()
        !! Braams and Karney, Phys. Fluids B 1, 1355 (1989), table I, all printed digits
        real(dp), parameter :: theta(6) = [0.01_dp, 0.02_dp, 0.05_dp, 0.1_dp, 0.5_dp, 1.0_dp]
        real(dp), parameter :: z(3) = [1.0_dp, 2.0_dp, 10.0_dp]
        real(dp), parameter :: table(6, 3) = reshape([ &
            7.27359_dp, 7.12772_dp, 6.73805_dp, 6.20946_dp, 4.13733_dp, 3.13472_dp, &
            8.53281_dp, 8.32655_dp, 7.78445_dp, 7.06892_dp, 4.47244_dp, 3.32611_dp, &
            10.95869_dp, 10.61952_dp, 9.75405_dp, 8.66306_dp, 5.11377_dp, 3.72206_dp], [6, 3])
        type(drive_response_t) :: response
        logical :: hot
        integer :: i, j
        do j = 1, 3
            do i = 1, 6
                ! Error from doubling the elements: 3e-6 up to 25 keV with 24, 2e-5 above with 48
                hot = theta(i) > 0.06_dp
                call drive_response([1.0_dp], [1.0_dp], theta(i), z(j), merge(48, 24, hot), 1, 1, &
                    response)
                if (response%status /= 0) error stop 'no solution'
                call close_to(response%conductivity/theta(i)**1.5_dp*z(j), table(i, j), &
                    merge(4.0e-5_dp, 5.0e-6_dp, hot), 'conductivity')
            end do
        end do
    end subroutine conductivity

    subroutine balance()
        !! The momentum of a kick goes to the ions: without trapped electrons
        !! Z int exp(-(gamma - 1)/theta) gamma g dp = 3 theta int exp(-(gamma - 1)/theta) p^2 dp
        integer, parameter :: n = 4000
        type(drive_response_t) :: response
        real(dp) :: theta, z, p, f, g, slope(2), left, right
        integer :: i, k
        do k = 1, 3
            theta = 10.0_dp**(-k); z = 3.5_dp - k
            call drive_response([1.0_dp], [1.0_dp], theta, z, 24, 1, 1, response)
            left = 0; right = 0
            do i = 1, n
                p = response%top*(i - 0.5_dp)/n
                f = exp(-p**2/((1 + sqrt(1 + p**2))*theta))
                call response%value(p, 0.0_dp, g, slope(1), slope(2))
                left = left + z*f*sqrt(1 + p**2)*g
                right = right + 3*theta*f*p**2
            end do
            call close_to(left, right, 2.0e-6_dp, 'momentum to the ions')
        end do
    end subroutine balance

    subroutine reference(kind, theta, z, refine, field, surface, grid, rates, current)
        !! Steady distribution in a weak field E from the finite elements in momentum and pitch
        integer, intent(in) :: kind, refine
        real(dp), intent(in) :: theta, z, field
        type(runaway_surface_t), intent(out) :: surface
        type(runaway_kinetics_t), intent(out) :: grid
        type(runaway_rates_t), intent(out) :: rates
        real(dp), intent(out) :: current
        type(kinetic_medium_t) :: medium
        real(dp) :: b(64), weight(64)
        call wells(kind, b, weight)
        call runaway_surface(b, weight, 0.3_dp, refine, surface)
        call kinetics_build(surface, theta*rest, theta*rest, sqrt((1 + 40*theta)**2 - 1), refine, &
            grid)
        medium%theta = theta; medium%zeff = z; medium%ne = 1
        medium%lam0 = 1.0e6_dp; medium%lamc = 1.0e6_dp
        call kinetics_rates(grid, medium, field, rates)
        ! <j.B>/<E.B> for E = field along B
        current = rates%current*surface%b1**2/(field*surface%b2)*surface%b2/surface%b1**2
    end subroutine reference

    subroutine trapped()
        !! Conductivity with trapped electrons against the finite elements in momentum and pitch
        type(runaway_surface_t) :: surface
        type(runaway_kinetics_t) :: grid
        type(runaway_rates_t) :: rates
        type(drive_response_t) :: response
        real(dp) :: b(64), weight(64), current, theta
        integer :: kind, m
        do kind = 0, 2
            do m = 1, 2
                theta = merge(0.01_dp, 0.05_dp, m == 1)
                call wells(kind, b, weight)
                call drive_response(b, weight, theta, 1.5_dp, 24, 5, 1, response)
                call reference(kind, theta, 1.5_dp, 2, 1.0e-4_dp/theta, surface, grid, rates, current)
                call close_to(response%conductivity, current, 2.0e-3_dp, 'conductivity')
            end do
        end do
    end subroutine trapped

    subroutine electrons()
        !! g of single electrons against the same finite elements
        type(runaway_surface_t) :: surface
        type(runaway_kinetics_t) :: grid
        type(runaway_rates_t) :: rates
        type(drive_response_t) :: response
        real(dp), parameter :: theta = 0.01_dp, field = 1.0e-3_dp
        real(dp) :: b(64), weight(64), current, g, slope(2), lambda, e0, worst, largest
        real(dp), allocatable :: maxwell(:), up(:), m(:)
        integer :: i, j, n, k, kind
        do kind = 1, 2
            call wells(kind, b, weight)
            call reference(kind, theta, 1.5_dp, 2, field, surface, grid, rates, current)
            maxwell = kinetics_maxwell(grid, theta)
            n = surface%n; e0 = field*surface%b1/surface%b2
            call drive_response(b, weight, theta, 1.5_dp, 24, 5, 1, response)
            worst = 0
            do i = 1, ubound(grid%p, 1)
                if (grid%p(i) < 2*sqrt(theta) .or. grid%p(i) > 6*sqrt(theta)) cycle
                call response%value(grid%p(i), 0.0_dp, largest, slope(1), slope(2))
                up = rates%f((i - 1)*n + 1:i*n); m = maxwell((i - 1)*n + 1:i*n)
                do j = 1, n
                    if (surface%xi(j) <= surface%trapping) cycle
                    k = minloc(abs(surface%xi + surface%xi(j)), 1)
                    lambda = (1 - surface%xi(j)**2)/minval(surface%b)
                    call response%value(grid%p(i), lambda, g, slope(1), slope(2))
                    worst = max(worst, abs(theta*(up(j) - up(k))/(2*m(j)*e0) - g)/largest)
                end do
            end do
            print '(a, i3, es12.3)', 'largest deviation over g of xi = 1', kind, worst
            if (.not. worst < 5.0e-3_dp) error stop 'response of single electrons'
        end do
    end subroutine electrons

    subroutine basis()
        !! Value and derivatives with the standard basis against a finer one, and the Legendre
        !! degrees of the collisions with the perturbed electrons: conductivity at inverse aspect
        !! ratio 0.2 with 1 to 5 of them 1.76539, 1.79470, 1.79564, 1.79624, 1.79648 e-3, so that
        !! 3 leave about 7e-4 of it
        type(drive_response_t) :: fine, more, response
        real(dp) :: b(64), weight(64), g(3, 2)
        integer :: kind, i
        do kind = 1, 2
            call wells(kind, b, weight)
            call drive_response(b, weight, 0.01_dp, 1.5_dp, 36, 7, 3, fine)
            call drive_response(b, weight, 0.01_dp, 1.5_dp, 24, 5, 5, more)
            call drive_response(b, weight, 0.01_dp, 1.5_dp, 24, 5, 3, response)
            call close_to(response%conductivity, fine%conductivity, 1.0e-5_dp, 'conductivity')
            call close_to(response%conductivity, more%conductivity, 1.0e-3_dp, 'degrees')
            call fine%value(0.4_dp, 0.5_dp, g(1, 1), g(2, 1), g(3, 1))
            call response%value(0.4_dp, 0.5_dp, g(1, 2), g(2, 2), g(3, 2))
            do i = 1, 3
                call close_to(g(i, 2), g(i, 1), 3.0e-3_dp, 'value and derivatives')
            end do
        end do
    end subroutine basis

    subroutine unit()
        !! Ampere per W of a unit kick in the torus of ec_test_media, whose surfaces have
        !! R^2 dtheta dphi as the element of volume and the toroidal flux 2 pi flux rho^2:
        !! dI/dP = Phi' <j.B>/(V' <B^2>), with the collision frequency from the radius of the electron
        integer, parameter :: n = 200
        real(dp), parameter :: density = 5.0e19_dp, temperature = 4.0e3_dp, rho(4) = [0.3_dp, 0.5_dp, &
            0.8_dp, 1.0_dp], electron_radius = 2.8179403e-15_dp, light = 2.99792458e8_dp
        real(dp), parameter :: rigidity = 1.7045090e-3_dp !! m c/e [T m]
        type(tube_t) :: tube
        type(drive_profile_t) :: drive
        real(dp) :: field, theta, phi, r, z, b(3), label, volume, square, top, frequency, expected
        integer :: i, j, k, m
        frequency = 4*pi*electron_radius**2*light*density*(31.3_dp - log(sqrt(density)/temperature))
        do m = -1, 1, 2
            field = 2.0_dp*m
            call drive_profile(tube, field, tube%n, rho, [(density, k=1, 4)], [(temperature, k=1, 4)], &
                [(1.5_dp, k=1, 4)], drive)
            if (drive%status /= 0) error stop 'no solution'
            do k = 1, 4
                volume = 0; square = 0; top = 0
                do j = 1, n
                    do i = 1, n
                        theta = 2*pi*i/n; phi = 2*pi*j/(n*tube%n)
                        r = tube%major*exp((tube%minor*rho(k)*cos(theta) + tube%helix*cos(tube%n*phi)) &
                            /tube%major)
                        z = tube%minor*rho(k)*sin(theta) + tube%helix*sin(tube%n*phi)
                        b = field*tube_field(tube, [r*cos(phi), r*sin(phi), z], label)
                        volume = volume + r**2; square = square + r**2*sum(b**2)
                        top = max(top, norm2(b))
                    end do
                end do
                square = square/volume; volume = volume*(2*pi/n)**2*tube%minor**2*rho(k)/tube%major
                ! Electrons carry the current against their direction. rho, theta, phi are left-handed in
                ! this torus, so that the field of the chart is against phi for field > 0
                expected = 4*pi*tube%flux*field*rho(k)/volume*top/square/(rigidity*frequency)
                call close_to(drive%surface(k)%unit, expected, 1.0e-6_dp, 'current per unit kick')
            end do
        end do
    end subroutine unit
end program test_current_drive
