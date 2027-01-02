module fusion_factors
    !! S factors for the average. Internal procedures of the program would need trampolines as arguments.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_fusion_channels, only: channels, channel_product
    implicit none
    !> Bosch and Hale (1992), Table IV: B_G [keV^1/2]
    real(dp), parameter :: gamow(channels) = [34.3827_dp, 31.3970_dp, 31.3970_dp, 68.7508_dp]
    integer :: channel
contains
    !> S factor [keV b] of the present channel
    real(dp) function s_factor(e)
        real(dp), intent(in) :: e
        real(dp) :: product, slope
        s_factor = 0
        ! No weight in the average, and the exponential leaves the range of numbers
        if (gamow(channel)/sqrt(e) > 600) return
        call channel_product(channel, e, product, slope)
        s_factor = 1.0e-3_dp*product*exp(gamow(channel)/sqrt(e))
    end function s_factor

    real(dp) function unity(e)
        real(dp), intent(in) :: e
        unity = merge(1.0_dp, 0.0_dp, e > 0)
    end function unity
end module fusion_factors

program test_fusion_rates
    !! Cross sections and reactivities of Bosch and Hale against the closed form at low temperature,
    !! a newer evaluation with its errors and the measured S factors
    !! (benchmarks/fusion-rates/README.md): test_fusion_rates SOURCE_DIR
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fusion_factors, only: channel, gamow, s_factor, unity
    use milca_fusion_channels, only: channels, channel_name, channel_product
    use milca_fusion_reactivity, only: maxwellian_reactivity
    use milca_fusion_reactivity_leaves, only: channel_rates, channel_rates_jvp
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), light = 2.99792458e10_dp, barn = 1.0e-24_dp
    !> Bosch and Hale (1992), Table VII: reduced mass [keV]
    real(dp), parameter :: mass(channels) = [1124656.0_dp, 937814.0_dp, 937814.0_dp, 1124572.0_dp]
    !> Their largest deviations from their own R matrix: cross section, reactivity
    real(dp), parameter :: section_error = 0.025_dp
    real(dp), parameter :: fit_error(channels) = [0.0025_dp, 0.003_dp, 0.0035_dp, 0.025_dp]
    character(256) :: root
    logical :: failed = .false.

    call get_command_argument(1, root)
    call constant_factor()
    call low_temperature()
    call evaluation()
    call experiments()
    if (failed) error stop 1

contains

    subroutine require(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (.not. ok) print '(a)', 'FAILED: '//what
        failed = failed .or. .not. ok
    end subroutine require

    real(dp) function peak(k, t) result(rate)
        !! Average of exp(-B/sqrt(E))/E [cm^3/s keV^-1 b^-1] without the series in 1/tau
        integer, intent(in) :: k
        real(dp), intent(in) :: t
        real(dp) :: tau
        tau = height(k, t)
        rate = light*barn*sqrt(8/(pi*mass(k)))*t**(-1.5_dp)*(tau*t/3)*sqrt(4*pi/tau)*exp(-tau)
    end function peak

    elemental real(dp) function height(k, t) result(tau)
        integer, intent(in) :: k
        real(dp), intent(in) :: t
        tau = 3*(gamow(k)**2/(4*t))**(1.0_dp/3)
    end function height

    subroutine constant_factor()
        ! Laplace's method for int exp(-tau/3 (x + 2/sqrt(x))) dx about x = 1. The first term left
        ! out bounds the error of the order of the series
        real(dp), parameter :: c(0:5) = [1.0_dp, 5.0_dp/12, -35.0_dp/288, 665.0_dp/10368, &
            9625.0_dp/497664, -1856855.0_dp/5971968]
        real(dp), parameter :: temperature(3) = [0.1_dp, 0.3_dp, 1.0_dp]
        real(dp) :: tau, average, exact, none(0), left(2)
        integer :: i, j, k
        do k = 1, channels
            do i = 1, size(temperature)
                tau = height(k, temperature(i))
                average = maxwellian_reactivity(temperature(i), gamow(k), mass(k), unity, 1.0e5_dp, &
                    none, 0.05_dp)
                exact = peak(k, temperature(i))*sum([(c(j)*tau**(-j), j=0, 4)])
                print '(a, f5.1, f7.2, 2es16.8, es9.1)', 'constant S '//channel_name(k), &
                    temperature(i), tau, average, exact, average/exact - 1
                call require(abs(average/exact - 1) < 1.5_dp*abs(c(5))/tau**5 + 1.0e-11_dp, &
                    'average with a constant S factor')
            end do
            do i = 1, 2
                tau = height(k, temperature(i))
                average = maxwellian_reactivity(temperature(i), gamow(k), mass(k), unity, 1.0e5_dp, &
                    none, 0.05_dp)
                left(i) = abs(average/(peak(k, temperature(i))*(c(0) + c(1)/tau)) - 1)
            end do
            ! The rest of the two-term series falls with tau^-2, that is with T^(2/3)
            call require(abs(log(left(2)/left(1))/log(3.0_dp) - 2.0_dp/3) < 0.03_dp, 'order in 1/tau')
        end do
    end subroutine constant_factor

    subroutine low_temperature()
        ! Logarithmic slope of the fitted reactivity at the lower end of its range against the peak
        ! with the tangent S(0) + S' E of the S factor there, which adds S' (E_0 + 35/36 T) to
        ! S(0) (1 + 5/(12 tau))
        real(dp), parameter :: lowest(channels) = [0.2_dp, 0.2_dp, 0.2_dp, 0.5_dp]
        real(dp) :: r(channels), dr(channels), product, slope, s, ds, tau, t, e0, sum_, expected, fitted
        integer :: k
        do k = 1, channels
            t = lowest(k); tau = height(k, t); e0 = tau*t/3
            call channel_product(k, e0, product, slope)
            s = 1.0e-3_dp*product*exp(gamow(k)/sqrt(e0))
            ds = s*(slope/product - gamow(k)/(2*e0**1.5_dp))
            s = s - e0*ds
            sum_ = s*(1 + 5/(12*tau)) + ds*(e0 + 35*t/36)
            expected = tau/3 - 2.0_dp/3 + (s*5/(36*tau) + ds*(2*e0/3 + 35*t/36))/sum_
            call channel_rates(t, r(1), r(2), r(3), r(4))
            call channel_rates_jvp(t, 1.0_dp, dr(1), dr(2), dr(3), dr(4))
            fitted = t*dr(k)/r(k)
            print '(a, f5.1, 2f10.4, 2es10.2)', 'slope and value at '//channel_name(k), t, fitted, &
                expected, fitted/expected - 1, 1.0e6_dp*r(k)/(peak(k, t)*sum_) - 1
            ! An error that changes by its full size over a factor of two in the temperature
            call require(abs(fitted - expected) < (fit_error(k) + section_error)/log(2.0_dp), &
                'slope at low temperature')
            call require(abs(1.0e6_dp*r(k)/(peak(k, t)*sum_) - 1) < fit_error(k) + section_error, &
                'reactivity at low temperature')
        end do
    end subroutine low_temperature

    subroutine evaluation()
        ! Largest differences [%] of fit and average from the newer evaluation, 1 to 90 keV,
        ! measured with this test. They may only shrink
        real(dp), parameter :: known(2, channels) = reshape([3.0_dp, 3.3_dp, 5.4_dp, 5.8_dp, 6.8_dp, &
            6.8_dp, 7.6_dp, 6.7_dp], [2, channels])
        real(dp), parameter :: joint(2) = [530.0_dp, 900.0_dp]
        character(128) :: line
        real(dp) :: v(3), r(channels), average, largest(2, channels), at(2, channels), d(2), near(2)
        integer :: unit, status, k
        largest = 0; at = 0
        open (newunit=unit, file=trim(root)//'/benchmarks/fusion-rates/rates.csv', status='old', &
            action='read')
        read (unit, '(a)') line
        print '(a)', 'channel, T [keV], fit and average over the evaluation - 1 [%], its error [%]'
        do
            read (unit, '(a)', iostat=status) line
            if (status /= 0) exit
            k = findloc(channel_name, line(:index(line, ',') - 1), 1)
            read (line(index(line, ',') + 1:), *) v
            if (v(1) < 1 .or. v(1) > 90) cycle
            channel = k
            average = maxwellian_reactivity(v(1), gamow(k), mass(k), s_factor, 4700.0_dp, joint, 0.05_dp)
            call channel_rates(v(1), r(1), r(2), r(3), r(4))
            d = 100*([1.0e6_dp*r(k), average]/v(2) - 1)
            print '(a, f8.3, 2f8.2, f7.2)', channel_name(k), v(1), d, 100*(v(3) - 1)
            where (abs(d) > abs(largest(:, k)))
                largest(:, k) = d; at(:, k) = v(1)
            end where
            ! Where a plasma of D and T burns both evaluations agree within their errors
            near = 100*([fit_error(k), section_error] + section_error + 2*(v(3) - 1))
            if (v(1) >= 8 .and. v(1) <= 12) call require(all(abs(d) < near), 'evaluation near 10 keV')
        end do
        close (unit)
        do k = 1, channels
            print '(a, 2(f8.2, f8.1))', 'largest '//channel_name(k), largest(1, k), at(1, k), &
                largest(2, k), at(2, k)
            call require(all(abs(largest(:, k)) < known(:, k)), 'largest difference')
        end do
    end subroutine evaluation

    subroutine experiments()
        ! Mean of ln(S of the fit/S measured) of each experiment. Its error: scale of the experiment,
        ! scale of the energy times the slope, scatter of the points
        integer, parameter :: most = 400
        !> Energy by which electrons lower the barrier at most [keV]: atomic limit of hydrogen, fit to
        !! the data of helium-3
        real(dp), parameter :: screening(channels) = [0.027_dp, 0.027_dp, 0.027_dp, 0.219_dp]
        character(160) :: line
        character(24) :: name(most), experiment
        integer :: of(most), unit, status, n, k, i, comma, first, last, m
        real(dp) :: v(5), e(most), ratio(most), steep(most), scale(most), energy(most), product, slope, &
            s, mean, scatter, error, weight, total, chi, sets, err
        n = 0
        open (newunit=unit, file=trim(root)//'/benchmarks/fusion-rates/measured.csv', status='old', &
            action='read')
        read (unit, '(a)') line
        do
            read (unit, '(a)', iostat=status) line
            if (status /= 0) exit
            comma = index(line, ',')
            k = findloc(channel_name, line(:comma - 1), 1)
            line = line(comma + 1:); comma = index(line, ',')
            experiment = line(:comma - 1)
            read (line(comma + 1:), *) v
            ! Screening below 2 %
            if (gamow(k)*screening(k)/(2*v(1)**1.5_dp) > 0.02_dp) cycle
            n = n + 1
            name(n) = experiment; of(n) = k; e(n) = v(1); scale(n) = v(4)/100; energy(n) = v(5)/100
            call channel_product(k, v(1), product, slope)
            s = 1.0e-3_dp*product*exp(gamow(k)/sqrt(v(1)))
            ratio(n) = log(s/v(2))
            steep(n) = v(1)*slope/product - gamow(k)/(2*sqrt(v(1)))
        end do
        close (unit)
        print '(a)', 'channel, experiment, points, energies [keV], fit/measured - 1, scatter, error [%]'
        first = 1
        do k = 1, channels
            weight = 0; total = 0; chi = 0; sets = 0
            do while (first <= n)
                if (of(first) /= k) exit
                last = first
                do i = first, n
                    if (of(i) /= k .or. name(i) /= name(first)) exit
                    last = i
                end do
                m = last - first + 1
                mean = sum(ratio(first:last))/m
                scatter = sqrt(sum((ratio(first:last) - mean)**2)/(m - 1))
                error = sqrt(scale(first)**2 + (energy(first)*sum(steep(first:last))/m)**2 &
                    + scatter**2/m)
                print '(3a, i3, 2f7.1, 3f8.2)', channel_name(k), ' ', name(first), m, e(first), e(last), &
                    100*[mean, scatter, error]
                call require(abs(mean) < 3*error, 'measured S factors of '//name(first))
                first = last + 1
                ! Measured relative to Jarmie 1984, so it has no scale of its own to average
                if (name(last) == 'Brown 1987') cycle
                weight = weight + 1/error**2; total = total + mean/error**2
                chi = chi + (mean/error)**2; sets = sets + 1
            end do
            mean = total/weight; chi = chi - mean**2*weight
            err = sqrt(max(1.0_dp, chi/(sets - 1))/weight)
            print '(a, f8.2, a, f6.2, a, f6.2)', 'mean '//channel_name(k), 100*mean, ' +-', 100*err, &
                ', chi^2 per degree of freedom', chi/(sets - 1)
            call require(abs(mean) < section_error + 2*err, 'mean of the experiments')
        end do
    end subroutine experiments
end program test_fusion_rates
