module ec_slab_cases
    ! Exact solutions, conservation and limits of the conversion of docs/electron-cyclotron-waves.md
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_ec_waves, only: EC_O_MODE, EC_X_MODE
    use milca_ec_slab
    use milca_ec_warm_slab
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    complex(dp), parameter :: i1 = (0.0_dp, 1.0_dp)
contains
    subroutine require(value, expected, tolerance, text)
        real(dp), intent(in) :: value, expected, tolerance
        character(*), intent(in) :: text
        print '(a, 2es16.8, a, es9.2)', text//': ', value, expected, '  tolerance', tolerance
        if (.not. abs(value - expected) <= tolerance) error stop 'failed'
    end subroutine require

    type(ec_slab_t) function ramp(length, field, depth) result(slab)
        ! X = x/length in a uniform field
        real(dp), intent(in) :: length, field(3), depth
        real(dp) :: x(4)
        integer :: k, status
        x = [(depth*k/3, k=0, 3)]
        call ec_slab(x, x/length, spread(field, 2, 4), slab, status)
        if (status /= EC_SLAB_OK) error stop 'slab'
    end function ramp

    subroutine check_fresnel()
        ! A jump to X = 0.4 without a magnetic field, both polarisations
        type(ec_slab_t) :: slab
        complex(dp) :: s(2, 2)
        real(dp), parameter :: x(4) = [0.0_dp, 1.0_dp, 2.0_dp, 3.0_dp], ny = 0.3_dp, nz = 0.4_dp
        real(dp) :: outside, inside
        integer :: status
        call ec_slab(x, spread(0.4_dp, 1, 4), reshape(spread(0.0_dp, 1, 12), [3, 4]), slab, status)
        call ec_slab_scatter(slab, ny, nz, s, status)
        outside = sqrt(1 - ny**2 - nz**2); inside = sqrt(0.6_dp - ny**2 - nz**2)
        call require(abs(s(1, 1)), (outside - inside)/(outside + inside), 1.0e-7_dp, 'along')
        call require(abs(s(2, 2)), abs(0.6_dp*outside - inside)/(0.6_dp*outside + inside), &
            1.0e-7_dp, 'in the plane')
        call require(abs(s(1, 2)) + abs(s(2, 1)), 0.0_dp, 1.0e-12_dp, 'no mixing')
    end subroutine check_fresnel

    subroutine check_airy()
        ! X = x/L without a magnetic field and E along the layer: E = Ai((x - x0)/L^(1/3)) with the
        ! turning point x0 = L (1 - N_z^2), so that S = (i N_x E - E')/(i N_x E + E') at x = 0
        type(ec_slab_t) :: slab
        complex(dp) :: s(2, 2), expected
        real(dp), parameter :: length = 7.0_dp, nz = 0.5_dp
        real(dp) :: nx, ai, slope, c
        integer :: status
        slab = ramp(length, [0.0_dp, 0.0_dp, 0.0_dp], 25.0_dp)
        call ec_slab_scatter(slab, 0.0_dp, nz, s, status)
        nx = sqrt(1 - nz**2); c = length**(-1/3.0_dp)
        call airy(-c*length*nx**2, ai, slope)
        expected = (i1*nx*ai - c*slope)/(i1*nx*ai + c*slope)
        call require(abs(s(1, 1) - expected), 0.0_dp, 1.0e-7_dp, 'phase and amplitude')
    end subroutine check_airy

    subroutine airy(x, ai, slope)
        ! Power series
        real(dp), intent(in) :: x
        real(dp), intent(out) :: ai, slope
        real(dp) :: f, g, df, dg, t, u
        integer :: k
        f = 1; g = x; df = 0; dg = 1; t = 1; u = x
        do k = 1, 60
            df = df + t*x**2/(3*k - 1)
            t = t*x**3/((3*k - 1)*(3*k)); f = f + t
            dg = dg + u*x**2/(3*k)
            u = u*x**3/((3*k)*(3*k + 1)); g = g + u
        end do
        ai = f/(3**(2/3.0_dp)*gamma(2/3.0_dp)) - g/(3**(1/3.0_dp)*gamma(1/3.0_dp))
        slope = df/(3**(2/3.0_dp)*gamma(2/3.0_dp)) - dg/(3**(1/3.0_dp)*gamma(1/3.0_dp))
    end subroutine airy

    subroutine check_budden()
        ! The density that gives the X mode across B the index N^2 = 1 + beta/z. A wave from the
        ! side of the cut-off has the reflection (1 - exp(-pi beta))^2 and the transmission
        ! exp(-pi beta), and the resonance absorbs the rest. Cut off at |z| = z1, where the index
        ! differs from 1 by beta/z1.
        real(dp), parameter :: beta(2) = [0.2_dp, 0.5_dp], y = 0.6_dp, far(2) = [40.0_dp, 80.0_dp]
        integer, parameter :: n = 4001
        type(ec_slab_t) :: slab
        real(dp) :: x(n), density(n), m, z, r(2), t
        complex(dp) :: s(2, 2)
        integer :: i, j, k, status
        do j = 1, 2
            do i = 1, 2
                do k = 1, n
                    x(k) = 2*far(i)*(k - 1)/(n - 1)
                    ! Zero of z between two nodes
                    z = x(k) - far(i) - 0.5_dp*far(i)/(n - 1)
                    m = -beta(j)/z
                    ! X^2 - (1 + m) X + m (1 - Y^2) = 0, the root that is 1 - Y^2 at z = 0
                    density(k) = (1 + m - sign(1.0_dp, m)*sqrt((1 + m)**2 - 4*m*(1 - y**2)))/2
                end do
                call ec_slab(x, density, spread([0.0_dp, 0.0_dp, y], 2, n), slab, status)
                call ec_slab_scatter(slab, 0.0_dp, 0.0_dp, s, status)
                if (status /= EC_SLAB_OK) error stop 'Budden'
                r(i) = abs(s(1, 1))**2
            end do
            t = (1 - exp(-pi*beta(j)))**2
            print '(a, f5.2, 3f12.7)', 'beta, |S|^2 at two distances, Budden', beta(j), r, t
            call require(r(2), t, 2*sqrt(t)*beta(j)/(2*far(2)), 'reflection')
        end do
    end subroutine check_budden

    subroutine check_mjolhus()
        ! The conversion of the O mode tends to the formula of Mjolhus for a long gradient, at the
        ! optimal angle and beside it in both directions
        real(dp), parameter :: y = 0.7_dp, length(3) = [20.0_dp, 60.0_dp, 180.0_dp]
        real(dp) :: best, t, r(2), offset, ny, nz, formula, error(3)
        type(ec_slab_t) :: slab
        integer :: i, j, status
        best = sqrt(y/(1 + y))
        error = 0
        do i = 1, 3
            slab = ramp(length(i), [0.0_dp, 0.0_dp, y], (1 + y)*length(i) + 15)
            ! An exponent of 0.7 at each length
            offset = sqrt(0.7_dp/(pi*length(i)*sqrt(y/2)))
            do j = 1, 4
                ny = merge(offset*merge(1, -1, j == 3), 0.0_dp, j >= 3)
                nz = best + merge(offset/sqrt(2*(1 + y))*merge(1, -1, j == 1), 0.0_dp, j < 3)
                call ec_slab_conversion(slab, ny, nz, EC_O_MODE, t, r, status)
                if (status /= EC_SLAB_OK) error stop 'conversion'
                formula = ec_mjolhus(length(i), y, ny, nz)
                print '(a, f7.1, 2f8.4, 4f10.6)', 'k0 L, N_y, N_z, full, formula, O, X', &
                    length(i), ny, nz, t, formula, r
                error(i) = max(error(i), abs(t - formula))
            end do
            call ec_slab_conversion(slab, 0.0_dp, best, EC_O_MODE, t, r, status)
            print '(a, 2f10.6)', 'optimal angle', t
            error(i) = max(error(i), 1 - t)
        end do
        print '(a, 3f10.6)', 'largest difference', error
        ! The next order falls at least as 1/sqrt(k0 L)
        call require(error(2)/error(1), 0.0_dp, 0.65_dp, 'decrease')
        call require(error(3)/error(2), 0.0_dp, 0.65_dp, 'decrease')
        call require(error(3), 0.0_dp, 0.02_dp, 'long gradient')
    end subroutine check_mjolhus

    subroutine check_beam()
        ! For a long gradient and a wide beam the mean of the formula of Mjolhus over the spectrum
        ! exp(-(w q)^2/2) is known: the product of (1 + 2 c/w^2)^(-1/2) with the curvatures c of its
        ! exponent, which in the plane of incidence contain (dN_z/dq)^2 = 1 - N_z^2
        type(ec_slab_t) :: slab
        real(dp), parameter :: y = 0.7_dp, length = 180.0_dp, waist = 60.0_dp
        real(dp) :: best, t, r(2), c(2), expected
        integer :: status
        best = sqrt(y/(1 + y))
        slab = ramp(length, [0.0_dp, 0.0_dp, y], (1 + y)*length + 15)
        call ec_slab_beam(slab, 0.0_dp, best, [waist, waist], EC_O_MODE, t, r, status)
        if (status /= EC_SLAB_OK) error stop 'beam'
        c = pi*length*sqrt(y/2)*[1.0_dp, 2*(1 + y)*(1 - best**2)]
        expected = product(1/sqrt(1 + 2*c/waist**2))
        ! The plane waves differ by 0.005 from the formula, and the polarisation is that of the
        ! centre
        call require(t, expected, 0.005_dp, 'beam')
        call require(ec_mjolhus(length, y, 0.0_dp, best, waist), expected, 1.0e-14_dp, 'closed mean')
        call ec_slab_beam(slab, 0.04_dp, best + 0.02_dp, [waist, waist], EC_O_MODE, t, r, status)
        call require(t, ec_mjolhus(length, y, 0.04_dp, best + 0.02_dp, waist), 0.01_dp, 'beside it')
        call ec_slab_beam(slab, 0.05_dp, best, [0.0_dp, 0.0_dp], EC_O_MODE, t, r, status)
        call ec_slab_conversion(slab, 0.05_dp, best, EC_O_MODE, expected, r, status)
        call require(t, expected, 1.0e-12_dp, 'plane wave')
    end subroutine check_beam

    subroutine check_wkb()
        ! Geometric optics: an O mode with E along B, N_x^2 = 1 - X - N_y^2, loses to weak
        ! collisions 2 int (nu/omega) X/N_x dx on its way to the cut-off and back, and nothing
        ! else for a field out of the plane of incidence
        type(ec_slab_t) :: slab
        real(dp), parameter :: length = 50.0_dp, y = 0.7_dp, rate = 1.0e-3_dp, ny(2) = [0.0_dp, 0.5_dp]
        real(dp) :: t, r(2), expected
        integer :: i, status
        slab = ramp(length, [0.0_dp, 0.0_dp, y], (1 + y)*length + 15)
        slab%damping = rate
        do i = 1, 2
            call ec_slab_conversion(slab, ny(i), 0.0_dp, EC_O_MODE, t, r, status)
            if (status /= EC_SLAB_OK) error stop 'wkb'
            expected = 1 - exp(-8*rate*length*(1 - ny(i)**2)**1.5_dp/3)
            ! Next orders: the step of the gradient at the edge reflects (1/(4 k0 L))^2 of the
            ! power and its interference 1/(2 k0 L) of the loss
            call require(t, expected, expected/(2*length), 'loss along the ray')
        end do
    end subroutine check_wkb

    subroutine check_rough()
        ! Slopes of deviation s multiply the formula of Mjolhus by (1 + 2 c (1 - N_z^2) s^2)^(-1/2)
        ! for a long gradient and small tilts, c = pi k0 L sqrt(Y/2): N_y = nx sin(angle)
        type(ec_slab_t) :: slab
        real(dp), parameter :: y = 0.7_dp, length = 180.0_dp, slope = 0.05_dp
        real(dp) :: best, t, r(2), expected
        integer :: status
        best = sqrt(y/(1 + y))
        slab = ramp(length, [0.0_dp, 0.0_dp, y], (1 + y)*length + 15)
        call ec_slab_rough(slab, 0.0_dp, best, [0.0_dp, 0.0_dp], slope, EC_O_MODE, t, r, status)
        if (status /= EC_SLAB_OK) error stop 'rough'
        expected = 1/sqrt(1 + 2*pi*length*sqrt(y/2)*(1 - best**2)*slope**2)
        ! sin against tan changes the exponent by 3 slope^2/2 of itself, the plane waves by 0.005
        call require(t, expected, 0.005_dp + 1.5_dp*slope**2, 'rough')
        call require(t + sum(r), 1.0_dp, 1.0e-8_dp, 'power')
    end subroutine check_rough

    subroutine check_reciprocity()
        ! Onsager: the layer with the field and the tangential index reversed has the transposed
        ! matrix in waves that are the time reversed ones, here for a field inclined to the layer
        ! and with shear, and the reflected power never exceeds the incident one
        type(ec_slab_t) :: slab, turned
        real(dp), parameter :: x(5) = [0.0_dp, 3.0_dp, 8.0_dp, 14.0_dp, 30.0_dp]
        real(dp), parameter :: density(5) = [0.0_dp, 0.2_dp, 0.75_dp, 1.5_dp, 3.5_dp]
        real(dp) :: field(3, 5)
        complex(dp) :: s(2, 2), t(2, 2)
        integer :: k, status
        do k = 1, 5
            field(:, k) = 0.55_dp*[0.1_dp, sin(0.02_dp*x(k)), cos(0.02_dp*x(k))]
        end do
        call ec_slab(x, density, field, slab, status)
        call ec_slab(x, density, -field, turned, status)
        call ec_slab_scatter(slab, 0.2_dp, 0.5_dp, s, status)
        if (status /= EC_SLAB_OK) error stop 'slab'
        call ec_slab_scatter(turned, -0.2_dp, -0.5_dp, t, status)
        print '(a, 8f9.5)', 'S        ', s
        print '(a, 8f9.5)', 'reversed ', t
        call require(abs(abs(s(1, 2)) - abs(t(2, 1))) + abs(abs(s(2, 1)) - abs(t(1, 2))), 0.0_dp, &
            1.0e-7_dp, 'transposed')
        call require(abs(s(1, 1) - t(1, 1)) + abs(s(2, 2) - t(2, 2)), 0.0_dp, 1.0e-7_dp, 'diagonal')
        ! The direct test fails without the reversal of the field
        call ec_slab_scatter(slab, -0.2_dp, -0.5_dp, t, status)
        if (abs(s(1, 1) - t(1, 1)) < 1.0e-3_dp) error stop 'no gyrotropy in the test'
        call require(maxval(sum(abs(s)**2, 1)), 0.5_dp, 0.5_dp, 'passive')
    end subroutine check_reciprocity

    subroutine check_collisions()
        ! Weak collisions on the real axis give the same absorption as the path around the
        ! resonance, to first order in their frequency
        type(ec_slab_t) :: slab
        real(dp), parameter :: y = 0.85_dp, length = 5.0_dp
        real(dp) :: best, t0, t(2), r(2)
        integer :: k, status
        best = sqrt(y/(1 + y))
        slab = ramp(length, [0.0_dp, 0.0_dp, y], (1 + y)*length + 12)
        call ec_slab_conversion(slab, 0.1_dp, best, EC_O_MODE, t0, r, status)
        do k = 1, 2
            slab%damping = 1.0e-3_dp/2**(k - 1)
            call ec_slab_conversion(slab, 0.1_dp, best, EC_O_MODE, t(k), r, status)
        end do
        print '(a, 3f12.8)', 'conversion without and with collisions', t0, t
        call require(2*t(2) - t(1), t0, 2.0e-5_dp, 'limit without collisions')
    end subroutine check_collisions

    subroutine check_warm()
        ! The Bernstein wave of a warm plasma carries what the resonance of the cold plasma absorbs.
        ! The difference falls with the temperature, the power balance holds, and neither the mesh
        ! nor the absorber matters.
        type(ec_slab_t) :: slab
        type(ec_warm_t) :: w, fine, other
        real(dp), parameter :: y = 0.85_dp, length = 5.0_dp, mu(3) = [500.0_dp, 2000.0_dp, 8000.0_dp]
        real(dp) :: best, cold(2), warm(2, 3)
        complex(dp) :: s(2, 2)
        integer :: k, status
        best = sqrt(y/(1 + y))
        slab = ramp(length, [0.0_dp, 0.0_dp, y], (1 + y)*length + 12)
        call ec_slab_scatter(slab, 0.1_dp, best + 0.05_dp, s, status)
        cold = 1 - sum(abs(s)**2, 1)
        do k = 1, 3
            call ec_warm_scatter(slab, 0.1_dp, best + 0.05_dp, mu(k), 4.0_dp, 0.05_dp, w, status)
            if (status /= EC_SLAB_OK) error stop 'warm'
            warm(:, k) = 1 - sum(abs(w%s)**2, 1)
            print '(a, f8.1, i7, 6f12.8)', 'mu, nodes, converted, Bernstein', mu(k), w%nodes, &
                warm(:, k), w%bernstein, cold
            call require(maxval(abs(warm(:, k) - w%bernstein)), 0.0_dp, 1.0e-6_dp, 'power')
            ! The thermal term is of the order 1/mu, and so is its effect
            call require(maxval(abs(warm(:, k) - cold)), 0.0_dp, 1/mu(k), 'cold limit')
            if (k > 1) cycle
            call ec_warm_scatter(slab, 0.1_dp, best + 0.05_dp, mu(k), 6.0_dp, 0.05_dp, fine, status)
            call require(maxval(abs(fine%s - w%s)), 0.0_dp, 1.0e-5_dp, 'mesh')
            call ec_warm_scatter(slab, 0.1_dp, best + 0.05_dp, mu(k), 4.0_dp, 0.1_dp, other, status)
            call require(maxval(abs(other%s - w%s)), 0.0_dp, 2.0e-3_dp, 'absorber')
        end do
        print '(a, 3es12.4)', 'difference to the cold plasma', maxval(abs(warm - spread(cold, 2, &
            3)), 1)
    end subroutine check_warm
end module ec_slab_cases

program test_ec_slab
    use ec_slab_cases
    implicit none
    character(32) :: name
    call get_command_argument(1, name)
    select case (name)
    case ('fresnel'); call check_fresnel()
    case ('airy'); call check_airy()
    case ('budden'); call check_budden()
    case ('mjolhus'); call check_mjolhus()
    case ('beam'); call check_beam()
    case ('wkb'); call check_wkb()
    case ('rough'); call check_rough()
    case ('reciprocity'); call check_reciprocity()
    case ('collisions'); call check_collisions()
    case ('warm'); call check_warm()
    case default; error stop 'unknown case'
    end select
    print '(3a)', 'ec_slab ', trim(name), ': PASS'
end program test_ec_slab
