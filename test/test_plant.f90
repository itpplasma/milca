module plant_cases
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_coils_3d, only: coil_mu0
    use milca_plant_leaves, only: pulse_flux
    use milca_power_plant
    use milca_pulse_length
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
contains
    subroutine check(ok, text)
        logical, intent(in) :: ok
        character(*), intent(in) :: text
        if (ok) return
        print '(a)', 'FAIL '//text
        error stop 1
    end subroutine check

    !> Plant of round numbers, added up by hand
    subroutine balance
        type(plant_t) :: p
        type(plant_balance_t) :: b, up, down
        real(dp) :: h, slope(plant_inputs)
        integer :: i, status
        p = plant_t(p_neutron=800.0_dp, p_charged=200.0_dp, heating=40.0_dp, plug=100.0_dp, multiplication=1.2_dp, &
            pump_share=0.05_dp, pump_efficiency=0.8_dp, efficiency=0.4_dp, cold_load=0.06_dp, &
            cold_temperature=4.0_dp, carnot_share=0.2_dp, base=30.0_dp)
        call power_plant(p, b, status)
        call check(status == 0, 'status')
        ! 1200 MW in the coolant and 60 MW of its pumps. 75 MW for the pumps, 0.06*74/0.2 = 22.2 MW
        ! for the refrigerator
        call check(abs(b%thermal - 1260) < 1e-10_dp, 'heat')
        call check(abs(b%gross - 504) < 1e-10_dp, 'gross power')
        call check(abs(b%pumps - 75) < 1e-10_dp, 'pumps')
        call check(abs(b%refrigerator - 22.2_dp) < 1e-10_dp, 'refrigerator')
        call check(abs(b%net - (504 - 100 - 75 - 22.2_dp - 30)) < 1e-10_dp, 'net power')
        do i = 1, plant_inputs
            call power_plant(moved(i, 1), up, status)
            call power_plant(moved(i, -1), down, status)
            slope(i) = (up%net - down%net)/(2*h)
            print '(i3, 2es16.8)', i, b%dnet(i), slope(i)
            call check(abs(b%dnet(i) - slope(i)) < 1e-6_dp*(1 + abs(slope(i))), 'derivative')
        end do
        p%efficiency = 1.2_dp
        call power_plant(p, b, status)
        call check(status /= 0, 'efficiency above one')
    contains
        type(plant_t) function moved(k, sign)
            integer, intent(in) :: k, sign
            moved = p
            h = 1e-4_dp
            select case (k)
            case (1); moved%p_neutron = p%p_neutron + sign*h
            case (2); moved%p_charged = p%p_charged + sign*h
            case (3); moved%heating = p%heating + sign*h
            case (4); moved%plug = p%plug + sign*h
            case (5); moved%multiplication = p%multiplication + sign*h
            case (6); moved%pump_share = p%pump_share + sign*h
            case (7); moved%pump_efficiency = p%pump_efficiency + sign*h
            case (8); moved%efficiency = p%efficiency + sign*h
            case (9); moved%cold_load = p%cold_load + sign*h
            case (10); moved%carnot_share = p%carnot_share + sign*h
            case (11); moved%base = p%base + sign*h
            end select
        end function moved
    end subroutine balance

    !> Inductance of a perfectly conducting elliptic ring and the flux of a vertical field through it,
    !! from n coaxial circles that carry the surface current
    subroutine ring
        integer, parameter :: n = 300
        real(dp) :: l, flux, outer, ramp, vertical, eps, kappa, field, worst(2)
        real(dp), parameter :: shapes(2, 7) = reshape([0.1_dp, 1.0_dp, 0.1_dp, 2.2_dp, 0.2_dp, 1.5_dp, &
            0.32_dp, 1.0_dp, 0.32_dp, 1.85_dp, 0.5_dp, 1.0_dp, 0.5_dp, 2.2_dp], [2, 7])
        integer :: i
        worst = 0
        do i = 1, 7
            eps = shapes(1, i); kappa = shapes(2, i)
            call circles(n, eps, kappa, l, flux)
            call pulse_flux(3.0_dp, eps, kappa, 1.0e6_dp, 0.0_dp, 0.0_dp, 0.0_dp, coil_mu0, pi, outer, ramp, vertical)
            field = coil_mu0*1e6_dp/(4*pi*3)*(log(8/eps/sqrt((1 + kappa**2)/2)) - 1.5_dp)
            vertical = vertical/(field*pi*9)
            print '(2f6.2, 4f11.6)', eps, kappa, outer/(3*coil_mu0), l, vertical, flux
            worst = max(worst, abs([outer/(3*coil_mu0*l), vertical/flux] - 1))
            call check(abs(ramp/(outer*1e6_dp) - 1) < 1e-12_dp, 'flux without internal and resistive part')
        end do
        print '(a, 2f8.4)', 'largest deviations', worst
        ! The fit has errors of 1 %. The circles are exact to 1e-4 at this number
        call check(all(worst < 0.015_dp), 'fit of Hirshman and Neilson')
    end subroutine ring

    !> Inductance over mu0 R and flux over that of the field through a circle of radius R
    subroutine circles(n, eps, kappa, l, flux)
        integer, intent(in) :: n
        real(dp), intent(in) :: eps, kappa
        real(dp), intent(out) :: l, flux
        real(dp) :: r(n), z(n), s, t, a(n, n), b(n, 1), m, k
        integer :: i, j, pivot(n), info
        interface
            subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
                import :: dp
                integer, intent(in) :: n, nrhs, lda, ldb
                real(dp), intent(inout) :: a(lda, *), b(ldb, *)
                integer, intent(out) :: ipiv(*), info
            end subroutine dgesv
        end interface
        do i = 1, n
            t = 2*pi*(i - 0.5_dp)/n
            r(i) = 1 + eps*cos(t); z(i) = kappa*eps*sin(t)
        end do
        do i = 1, n
            do j = 1, n
                if (i == j) then
                    t = 2*pi*(i - 0.5_dp)/n
                    s = 2*pi/n*hypot(eps*sin(t), kappa*eps*cos(t))
                    a(i, i) = r(i)*(log(8*r(i)/(s/(2*pi))) - 2)
                else
                    m = 4*r(i)*r(j)/((r(i) + r(j))**2 + (z(i) - z(j))**2); k = sqrt(m)
                    a(i, j) = sqrt(r(i)*r(j))*((2/k - k)*elliptic(m, 1) - 2/k*elliptic(m, 2))
                end if
            end do
        end do
        b = 1
        call dgesv(n, 1, a, n, pivot, b, n, info)
        call check(info == 0, 'circles')
        l = 1/sum(b); flux = sum(b(:, 1)*r**2)/sum(b)
    end subroutine circles

    !> Complete elliptic integral of the parameter m, first or second kind, by the arithmetic-geometric
    !! mean
    real(dp) function elliptic(m, kind_)
        real(dp), intent(in) :: m
        integer, intent(in) :: kind_
        real(dp) :: a, g, c, total, next
        integer :: i
        a = 1; g = sqrt(1 - m); total = m/2
        do i = 0, 20
            c = (a - g)/2
            next = (a + g)/2; g = sqrt(a*g); a = next
            total = total + 2.0_dp**i*c**2
            if (c < 1e-16_dp) exit
        end do
        elliptic = pi/(2*a)
        if (kind_ == 2) elliptic = elliptic*(1 - total)
    end function elliptic

    !> Length of a pulse by hand, derivatives
    subroutine pulse
        type(plasma_pulse_t) :: p, up, down
        real(dp) :: x(9), y(9), h, slope
        integer :: i
        x = [6.2_dp, 0.32_dp, 1.7_dp, 1.5e7_dp, 0.85_dp, 0.45_dp, 0.65_dp, 230.0_dp, 0.075_dp]
        call at(x, p)
        ! mu0 R I (l_i/2 + C_E) = 102.26 Wb beside the external flux
        call check(abs(p%ramp - p%inductance*x(4) - 102.258_dp) < 1e-2_dp, 'flux of the ramp')
        call check(abs(p%length - (230 + p%vertical - p%ramp - 20)/0.075_dp) < 1e-9_dp, 'length')
        do i = 1, 9
            h = 1e-6_dp*x(i); y = x
            y(i) = x(i) + h; call at(y, up)
            y(i) = x(i) - h; call at(y, down)
            slope = (up%length - down%length)/(2*h)
            print '(i3, 2es16.8)', i, p%slope(i), slope
            call check(abs(p%slope(i)/slope - 1) < 1e-6_dp, 'derivative of the length')
        end do
    contains
        subroutine at(v, q)
            real(dp), intent(in) :: v(9)
            type(plasma_pulse_t), intent(out) :: q
            call pulse_length(v(1), v(2), v(3), v(4), v(5), v(6), v(7), v(8), 20.0_dp, v(9), q)
        end subroutine at
    end subroutine pulse

    !> Uniform plasma in a thin torus: resistance of a wire with Spitzer's conductivity. Hydrogen with
    !! 1 keV and 1e20 m^-3: 2.8e-8 ohm m (NRL formulary, parallel)
    subroutine voltage
        real(dp) :: v, resistivity, previous, reduced(3), x(12), d(12), h, up, down, error
        real(dp), parameter :: eps(3) = [0.03_dp, 0.2_dp, 0.4_dp]
        type(loop_plasma_t) :: slope
        integer :: i, status
        call loop_voltage(loop_plasma_t(1.0e7_dp, 1.0_dp, 1.0_dp, 1.0e6_dp, 1.0e3_dp, 1.0e20_dp, [1.0_dp, 1.0_dp], &
            [1.0e3_dp, 1.0e20_dp], 1.0_dp, 1.0_dp), v, status, slope)
        call check(status == 4, 'no slope in zeff at 1')
        resistivity = v*pi/(2*pi*1.0e7_dp*1.0e6_dp)
        ! NRL: eta = 1.03e-4 Z lnL/2 T^-1.5 along the field, lnL = 24 - ln(sqrt(n [cm^-3])/T)
        previous = 1.03e-4_dp/1.96_dp*(24 - log(sqrt(1.0e14_dp)/1.0e3_dp))/1.0e3_dp**1.5_dp
        print '(a, 2es12.4)', 'resistivity', resistivity, previous
        call check(abs(resistivity/previous - 1) < 0.1_dp, 'Spitzer')
        ! Trapped electrons carry no current: the voltage grows with the inverse aspect ratio, and
        ! falls with the temperature as T^-3/2
        do i = 1, 3
            call loop_voltage(loop_plasma_t(6.0_dp, 6*eps(i), 1.0_dp, 1.0e6_dp*(6*eps(i))**2, 2.0e4_dp, 1.0e20_dp, &
                [1.0_dp, 1.0_dp], [2.0e4_dp, 1.0e20_dp], 1.5_dp, 3.0_dp), reduced(i), status)
        end do
        print '(a, 3f9.5)', 'voltage at equal current density', reduced
        call check(reduced(2) > 1.2_dp*reduced(1) .and. reduced(3) > 1.1_dp*reduced(2), 'trapped electrons')
        ! Derivatives in all inputs of a plasma with profiles against differences
        x = [9.0_dp, 2.9_dp, 1.65_dp, 1.0e7_dp, 2.5e4_dp, 1.0e20_dp, 1.5_dp, 1.2_dp, 4.0e3_dp, 6.0e19_dp, 1.8_dp, 3.5_dp]
        call loop_voltage(plasma(x), v, status, slope, error)
        d = [slope%r, slope%a, slope%kappa, slope%current, slope%temperature, slope%density, slope%peaking, slope%edge, &
            slope%zeff, slope%q_edge]
        do i = 1, 12
            h = 1.0e-5_dp*x(i)
            x(i) = x(i) + h
            call loop_voltage(plasma(x), up, status)
            x(i) = x(i) - 2*h
            call loop_voltage(plasma(x), down, status)
            x(i) = x(i) + h
            print '(a, i3, 2es16.8)', 'derivative of the voltage', i, d(i), (up - down)/(2*h)
            call check(abs(d(i) - (up - down)/(2*h)) < 1.0e-7_dp*v/x(i), 'derivative of the voltage')
        end do
        ! Mean of 1/sqrt(1 - eps^2) over the ellipse: eps^2/4 at the edge with equal weight, less with the
        ! conductivity that falls outward
        print '(a, f8.5)', 'error of the voltage by the model', error
        call check(error > 0.03_dp .and. error < hypot(0.03_dp, (2.9_dp/9)**2/3), 'error of the voltage')
        x(11) = 0.9_dp
        call loop_voltage(plasma(x), v, status)
        call check(status == 1, 'effective charge below 1')
    contains
        type(loop_plasma_t) function plasma(y)
            real(dp), intent(in) :: y(12)
            plasma = loop_plasma_t(y(1), y(2), y(3), y(4), y(5), y(6), y(7:8), y(9:10), y(11), y(12))
        end function plasma
    end subroutine voltage

    !> Medians of the Monte Carlo study of the literature, interest 7 %, Table 1 and Figure 2 of its
    !! authors. Medians of sums and sums of medians agree within a few per cent
    subroutine cost
        real(dp) :: c, spread, published(2), ours(2), balance_, rate, r, t, z, volume
        integer :: i, j
        call capital_cost(1000.0_dp, 1, c, spread)
        call check(abs(c/11373 - 1) < 1e-3_dp .and. abs(spread - 0.443_dp) < 1e-12_dp, 'first plant')
        ours(1) = electricity_cost(c, 0.07_dp, 8.0_dp, 30.0_dp, 0.75_dp, exp(4.481_dp), 9.990_dp + 0.125_dp)
        call capital_cost(1000.0_dp, 2, c, spread)
        ours(2) = electricity_cost(c, 0.07_dp, 6.0_dp, 30.0_dp, 0.75_dp, 100.59_dp, 14.858_dp + 0.115_dp)
        published = [206.7_dp, 114.6_dp]
        print '(a, 2f8.1, a, 2f8.1)', 'cost of electricity', ours, ' published', published
        call check(all(abs(ours/published - 1) < 0.04_dp), 'cost of electricity')
        ! Without operation the payments return the debt after the life of the plant
        rate = electricity_cost(5000.0_dp, 0.05_dp, 0.0_dp, 40.0_dp, 1.0_dp, 0.0_dp, 0.0_dp)*8.76_dp
        balance_ = 5000
        do i = 1, 40
            balance_ = 1.05_dp*balance_ - rate
        end do
        call check(abs(balance_) < 1e-7_dp, 'annuity')
        ! Shell between two shifted ellipses by summation over rings
        volume = 0
        do i = 1, 2000
            r = 2 + 8*(i - 0.5_dp)/2000
            do j = 1, 2000
                z = 6*(j - 0.5_dp)/2000
                t = ((r - 6.5_dp)/3.5_dp)**2 + (z/5)**2
                if (t < 1 .and. ((r - 6)/2)**2 + (z/4)**2 > 1) volume = volume + 2*2*pi*r*(8*6/2000.0_dp**2)
            end do
        end do
        print '(a, 2f10.3)', 'shell', shell_volume(6.0_dp, 2.0_dp, 4.0_dp, 1.0_dp, 2.0_dp, 1.0_dp), volume
        call check(abs(shell_volume(6.0_dp, 2.0_dp, 4.0_dp, 1.0_dp, 2.0_dp, 1.0_dp)/volume - 1) < 1e-4_dp, 'shell')
    end subroutine cost
end module plant_cases

program test_plant
    use plant_cases
    implicit none
    character(16) :: which
    call get_command_argument(1, which)
    select case (which)
    case ('balance'); call balance
    case ('ring'); call ring
    case ('pulse'); call pulse
    case ('voltage'); call voltage
    case ('cost'); call cost
    case default; error stop 'case'
    end select
end program test_plant
