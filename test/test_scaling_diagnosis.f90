program test_scaling_diagnosis
    !! Warnings about scaling laws: distributions against printed tables, distances against ratios of
    !! determinants, dimensionless numbers against a plasma with given temperature, cases built for each
    !! warning, good cases that stay silent, and the rate of false alarms on synthetic devices.
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use fortnum_rng, only: rng_t, rng_seed, rng_normal
    use fortnum_status, only: fortnum_status_t
    use milca_scaling_diagnosis
    use milca_scaling_posterior, only: scaling_posterior_t, hierarchy_level_t, scaling_prior_t, POSTERIOR_OK
    implicit none
    logical :: failed = .false.

    call tables()
    call distances()
    call numbers()
    call paradox()
    call posterior()
    call hole()
    call disagreement()
    call rates()
    if (failed) error stop 1

contains

    subroutine check(name, error, limit)
        character(*), intent(in) :: name
        real(dp), intent(in) :: error, limit
        print '(a58, 2es10.2)', name, error, limit
        failed = failed .or. .not. error < limit
    end subroutine check

    subroutine require(name, good)
        character(*), intent(in) :: name
        logical, intent(in) :: good
        call check(name, merge(0.0_dp, 1.0_dp, good), 0.5_dp)
    end subroutine require

    subroutine tables()
        ! Abramowitz and Stegun, tables 26.10 (t) and 26.9 (F). Exact limits for 13 of 16 from the zeros of
        ! the binomial sums, here summed. 3.33 is rounded by up to 0.005, which is 2e-4 of the probability
        real(dp) :: q, tail
        integer :: j
        call check('t, 5 %, 1 degree of freedom: 12.706', abs(student_quantile(0.05_dp, 1.0_dp) - 12.706_dp), 6e-4_dp)
        call check('t, 5 %, 10: 2.228', abs(student_quantile(0.05_dp, 10.0_dp) - 2.228_dp), 6e-4_dp)
        call check('t, 1 %, 30: 2.750', abs(student_quantile(0.01_dp, 30.0_dp) - 2.750_dp), 6e-4_dp)
        call check('F, 5 %, 5 and 10: 3.33', abs(fisher_tail(3.33_dp, 5.0_dp, 10.0_dp) - 0.05_dp), 2e-4_dp)
        call check('F, 1 %, 8 and 4: 14.80', abs(fisher_tail(14.80_dp, 8.0_dp, 4.0_dp) - 0.01_dp), 1e-5_dp)
        q = binomial_limit(13, 16, .true.); tail = 0
        do j = 13, 16
            tail = tail + choose(16, j)*q**j*(1 - q)**(16 - j)
        end do
        call check('13 of 16, lower limit', abs(tail - 0.025_dp), 1e-12_dp)
        q = binomial_limit(13, 16, .false.); tail = 0
        do j = 0, 13
            tail = tail + choose(16, j)*q**j*(1 - q)**(16 - j)
        end do
        call check('13 of 16, upper limit', abs(tail - 0.025_dp), 1e-12_dp)
        call check('largest difference, 3 devices', &
            abs(calibration_distance([0.1_dp, 0.2_dp, 0.9_dp]) - (2/3.0_dp - 0.2_dp)), 1e-14_dp)
    end subroutine tables

    pure real(dp) function choose(n, k) result(c)
        integer, intent(in) :: n, k
        integer :: i
        c = 1
        do i = 1, k
            c = c*(n - k + i)/i
        end do
    end function choose

    subroutine distances()
        ! T^2/(devices - 1) + 1 is the ratio of the determinants of the sums of squares with and without the
        ! point. The same with one input less gives the distance at given others
        integer, parameter :: devices = 9, p = 3
        type(rng_t) :: generator
        type(fortnum_status_t) :: status
        type(distance_t) :: d
        real(dp) :: mean(devices, p), all(devices + 1, p), x(2*devices, p), point(p), shift(p), with, without, rest
        integer :: at(2*devices), k, j
        integer, allocatable :: others(:)
        call rng_seed(generator, 5_int64, status)
        do j = 1, p
            do k = 1, devices
                call rng_normal(generator, mean(k, j))
            end do
            call rng_normal(generator, point(j))
        end do
        mean(:, 2) = mean(:, 2) + 2*mean(:, 1); point(2) = point(2) + 1
        do k = 1, devices
            call rng_normal(generator, shift(1))
            x(k, :) = mean(k, :) + shift(1); x(devices + k, :) = mean(k, :) - shift(1); at([k, devices + k]) = k
        end do
        call find_distance(x, at, point, d)
        all(:devices, :) = mean; all(devices + 1, :) = point
        with = determinant(scatter(all)); without = determinant(scatter(mean))
        call check('distance against determinants', abs((with/without - 1)*(devices - 1)/d%square - 1), 1e-12_dp)
        do j = 1, p
            others = pack([(k, k=1, p)], [(k, k=1, p)] /= j)
            rest = without/determinant(scatter(mean(:, others)))
            call check('distance at given others', abs((with/determinant(scatter(all(:, others)))/rest - 1) &
                *(devices - p)/d%given(j)**2 - 1), 1e-11_dp)
            rest = sum((mean(:, j) - sum(mean(:, j))/devices)**2)
            call check('distance alone', abs((sum((all(:, j) - sum(all(:, j))/(devices + 1))**2)/rest - 1)*(devices - 1) &
                /d%alone(j)**2 - 1), 1e-12_dp)
        end do
    end subroutine distances

    pure function scatter(x) result(s)
        real(dp), intent(in) :: x(:, :)
        real(dp) :: s(size(x, 2), size(x, 2)), c(size(x, 1), size(x, 2))
        c = x - spread(sum(x, 1)/size(x, 1), 1, size(x, 1))
        s = matmul(transpose(c), c)
    end function scatter

    pure real(dp) function determinant(a) result(d)
        real(dp), intent(in) :: a(:, :)
        if (size(a, 1) == 2) then
            d = a(1, 1)*a(2, 2) - a(1, 2)*a(2, 1)
        else
            d = a(1, 1)*(a(2, 2)*a(3, 3) - a(2, 3)*a(3, 2)) - a(1, 2)*(a(2, 1)*a(3, 3) - a(2, 3)*a(3, 1)) &
                + a(1, 3)*(a(2, 1)*a(3, 2) - a(2, 2)*a(3, 1))
        end if
    end function determinant

    subroutine numbers()
        ! Two plasmas with chosen n, T, B, R and shape. Their P and I follow from tau and q
        character(12), parameter :: role(9) = [character(12) :: 'current', 'field', 'density', 'power', 'size', '', &
            'elongation', 'aspect', 'mass']
        real(dp), allocatable :: matrix(:, :)
        character(32), allocatable :: label(:)
        real(dp) :: v(10, 2), direct(8, 2), n, t, b, r, eps, kappa, q, m, tau
        real(dp) :: rounding(10), printed(3), last(3)
        logical :: valid
        integer :: k
        do k = 1, 2
            n = 3.0_dp*k; t = 2.0_dp + k**2; b = 2.5_dp/k; r = 1.3_dp*k; eps = 0.2_dp + 0.1_dp*k; kappa = 1.2_dp*k
            q = 2 + 1.5_dp*k; m = k; tau = 0.1_dp*k**3
            v(:, k) = log([eps**2*kappa*r*b/q, b, n, n*t*r*(eps*r)**2*kappa/tau, r, 1.4_dp, kappa, eps, m, tau])
            direct(:, k) = log([sqrt(m*t)/(b*eps*r), n*t/b**2, n*q*r/(t**2*eps**1.5_dp), q, 1.4_dp, kappa, eps, m])
        end do
        call dimensionless_map(role, [character(6) :: 'I', 'B', 'n', 'P', 'R', 'delta', 'kappa', 'eps', 'M'], matrix, &
            label, valid)
        call require('dimensionless numbers: known roles', valid .and. size(label) == 8)
        call check('ratios of the dimensionless numbers', &
            maxval(abs(matmul(matrix, v(:, 2) - v(:, 1)) - (direct(:, 2) - direct(:, 1)))), 1e-12_dp)
        ! Four dimensional numbers fewer by one: size at fixed rho_*, beta, nu_*, q changes nothing
        v(:, 2) = v(:, 1)
        v([1, 2, 3, 4, 5], 2) = v([1, 2, 3, 4, 5], 1) + [-0.25_dp, -1.25_dp, -2.0_dp, -0.75_dp, 1.0_dp]
        v(10, 2) = v(10, 1) + 1.25_dp
        call check('same numbers in a larger plasma', maxval(abs(matmul(matrix, v(:, 2) - v(:, 1)))), 1e-12_dp)
        ! SPARC in H-mode at 12.2 and 8 T, 10.1017/S0022377820001257, table 2, same shape and q. Loss power from
        ! P_sep B/R. Printed ratios of rho_*, beta, nu_*. Half of the last digit of every number taken together
        v(:, 1) = log([8.7_dp, 12.2_dp, 3.1_dp, 191*1.85_dp/12.2_dp, 1.85_dp, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, 0.77_dp])
        v(:, 2) = log([5.7_dp, 8.0_dp, 1.5_dp, 53*1.85_dp/8, 1.85_dp, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, 0.65_dp])
        rounding = [0.05_dp/8.7_dp + 0.05_dp/5.7_dp, 0.05_dp/12.2_dp + 0.05_dp/8, 0.05_dp/3.1_dp + 0.05_dp/1.5_dp, &
            0.5_dp/191 + 0.5_dp/53, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.005_dp/0.77_dp + 0.005_dp/0.65_dp]
        printed = log([0.0036_dp/0.0027_dp, 0.010_dp/0.012_dp, 0.024_dp/0.029_dp])
        last = [0.05_dp/3.6_dp + 0.05_dp/2.7_dp, 0.5_dp/10 + 0.5_dp/12, 0.5_dp/24 + 0.5_dp/29]
        do k = 1, 3
            call check('ratio in SPARC of '//trim(label(k)), abs(dot_product(matrix(k, :), v(:, 2) - v(:, 1)) - printed(k)), &
                last(k) + dot_product(abs(matrix(k, :)), rounding))
        end do
        call check('ratio in SPARC of q', abs(dot_product(matrix(4, :), v(:, 2) - v(:, 1))), &
            0.01_dp/3.05_dp + dot_product(abs(matrix(4, :)), rounding))
        call dimensionless_map(role(2:), [character(6) :: 'B', 'n', 'P', 'R', 'delta', 'kappa', 'eps', 'M'], matrix, &
            label, valid)
        call require('dimensionless numbers: current missing', .not. valid)
    end subroutine numbers

    subroutine devices_with(devices, rows, between, inside, noise, generator, x, y, at)
        ! One input, 3 units wide between the devices and 1 inside. Exponents between and inside
        integer, intent(in) :: devices, rows
        real(dp), intent(in) :: between, inside, noise
        type(rng_t), intent(inout) :: generator
        real(dp), allocatable, intent(out) :: x(:, :), y(:)
        integer, allocatable, intent(out) :: at(:)
        real(dp) :: mean, level, v, slope
        integer :: g, k, n
        allocate (x(devices*rows, 1), y(devices*rows), at(devices*rows)); n = 0
        do g = 1, devices
            call rng_normal(generator, mean); call rng_normal(generator, level); call rng_normal(generator, slope)
            mean = 3*mean; slope = inside + noise*slope
            do k = 1, rows
                n = n + 1; at(n) = g
                call rng_normal(generator, v); x(n, 1) = mean + v
                y(n) = between*mean + noise*level + slope*v
                call rng_normal(generator, v); y(n) = y(n) + noise*v
            end do
        end do
    end subroutine devices_with

    subroutine paradox()
        type(rng_t) :: generator
        type(fortnum_status_t) :: status
        type(trend_t), allocatable :: trend(:)
        real(dp), allocatable :: x(:, :), y(:), wide(:, :)
        integer, allocatable :: at(:)
        logical :: good
        call rng_seed(generator, 11_int64, status)
        call devices_with(10, 12, 0.7_dp, -0.7_dp, 0.1_dp, generator, x, y, at)
        call find_trends(x, y, at, trend, good)
        call require('opposite signs: warning', trend(1)%verdict == TREND_SIGN .and. trend(1)%all > 0)
        call check('opposite signs: between', abs(trend(1)%between - 0.7_dp), 4*trend(1)%between_error)
        call check('opposite signs: inside', abs(trend(1)%inside + 0.7_dp), 4*trend(1)%inside_error)
        call devices_with(10, 12, 0.7_dp, 0.2_dp, 0.1_dp, generator, x, y, at)
        call find_trends(x, y, at, trend, good)
        call require('same sign, other size: warning', trend(1)%verdict == TREND_SIZE)
        call devices_with(10, 12, 0.7_dp, 0.7_dp, 0.1_dp, generator, x, y, at)
        call find_trends(x, y, at, trend, good)
        call require('equal exponents: silent', trend(1)%verdict == TREND_AGREES)
        ! An input that is constant in every device says nothing about changes inside
        allocate (wide(size(y), 2)); wide(:, 1) = x(:, 1); wide(:, 2) = at*(11 - at)*0.1_dp + 0.3_dp*modulo(at, 3)
        call find_trends(wide, y, at, trend, good)
        call require('constant inside: open', good .and. trend(2)%verdict == TREND_OPEN .and. trend(2)%inside_error < 0)
        ! Only one device varies its input: no error for a new device
        where (at > 1) x(:, 1) = 1.1_dp*at
        call find_trends(x, y, at, trend, good)
        call require('one device varies: open', good .and. trend(1)%verdict == TREND_OPEN)
        call blind()
        call five_devices()
    end subroutine paradox

    subroutine five_devices()
        ! Five devices with three rows each. References from lm of R 4 over all rows, without each device, and over the means
        real(dp), parameter :: x(15, 1) = reshape([real(dp) :: 1, 2, 3, 2, 3, 5, 4, 5, 6, 3, 6, 7, 6, 8, 9], [15, 1])
        real(dp), parameter :: y(15) = [2.0_dp, 2.5_dp, 1.5_dp, 3.0_dp, 2.0_dp, 2.5_dp, 5.0_dp, 4.0_dp, 4.5_dp, 3.5_dp, 3.0_dp, 2.0_dp, &
            6.0_dp, 5.0_dp, 6.5_dp]
        type(trend_t), allocatable :: trend(:)
        logical :: good
        integer :: k
        call find_trends(x, y, [((k + 2)/3, k=1, 15)], trend, good)
        call check('five devices: all rows', abs(trend(1)%all - 0.4224137931_dp), 1e-8_dp)
        call check('five devices: its error', abs(trend(1)%all_error - 0.2542219275_dp), 1e-8_dp)
        call check('five devices: between', abs(trend(1)%between - 0.6626506024_dp), 1e-8_dp)
        call check('five devices: its error', abs(trend(1)%between_error - 0.1917392061_dp), 1e-8_dp)
    end subroutine five_devices

    subroutine blind()
        ! Three inputs of ten devices, exponents equal between and inside: an agreement may only be reported where
        ! a difference as large as the exponent would have given a warning
        type(rng_t) :: generator
        type(fortnum_status_t) :: status
        type(trend_t), allocatable :: trend(:)
        real(dp), allocatable :: x(:, :), y(:), wide(:, :), part(:)
        integer, allocatable :: at(:)
        logical :: good
        integer :: k, j, agreed, unseen
        call rng_seed(generator, 31_int64, status); agreed = 0; unseen = 0
        do k = 1, 40
            allocate (wide(100, 3), part(100)); part = 0
            do j = 1, 3
                call devices_with(10, 10, 0.5_dp, 0.5_dp, 0.3_dp, generator, x, y, at)
                wide(:, j) = x(:, 1); part = part + y
            end do
            call find_trends(wide, part, at, trend, good)
            agreed = agreed + count(trend%verdict == TREND_AGREES)
            unseen = unseen + count(trend%verdict == TREND_AGREES &
                .and. trend%visible > max(abs(trend%between), abs(trend%inside)))
            deallocate (wide, part)
        end do
        call require('agreement is found', agreed > 0)
        call require('no agreement where a difference is invisible', unseen == 0)
    end subroutine blind

    subroutine posterior()
        ! With the means of the devices as a second input its exponent is the difference between - inside
        ! (Mundlak 1978). With wide priors and equal numbers of rows the posterior has the mean of the two
        ! least-squares estimates, up to the scatter of the draws
        integer, parameter :: draws = 4000
        type(rng_t) :: generator
        type(fortnum_status_t) :: status
        type(trend_t), allocatable :: trend(:)
        type(scaling_posterior_t) :: fit
        real(dp), allocatable :: x(:, :), y(:), both(:, :), mean(:, :), b(:, :)
        integer, allocatable :: at(:)
        real(dp) :: centre, width, error
        logical :: good
        call rng_seed(generator, 21_int64, status)
        call devices_with(12, 10, 0.7_dp, -0.4_dp, 0.3_dp, generator, x, y, at)
        call find_trends(x, y, at, trend, good)
        call device_means(x, at, mean)
        allocate (both(size(y), 2)); both(:, 1) = x(:, 1); both(:, 2) = mean(at, 1)
        call fit%setup(both, y, [hierarchy_level_t(at, .true.)], [integer ::], both(:0, :), y(:0), &
            scaling_prior_t(level=100.0_dp, exponent=100.0_dp, group=10.0_dp, slope=10.0_dp, row=10.0_dp), .false.)
        call fit%approximate(draws, 1_int64)
        call require('posterior: reliable', fit%status == POSTERIOR_OK)
        b = fit%coefficients()
        centre = sum(b(3, :))/draws; width = sqrt(sum((b(3, :) - centre)**2)/draws)
        error = sqrt(trend(1)%between_error**2 + trend(1)%inside_error**2)
        call check('difference between - inside against the posterior', &
            abs(centre - (trend(1)%between - trend(1)%inside)), 4*width/sqrt(real(draws, dp)))
        ! The posterior knows that the variances are estimated from 12 devices. Student's distribution with
        ! 9 degrees of freedom, for the density constant in the standard deviations, is wider by 1.13
        call check('its error, posterior over restricted likelihood - 1', abs(width/error - 1.15_dp), 0.15_dp)
    end subroutine posterior

    subroutine hole()
        ! Small and large devices, a point between them, inside of every range and close to the mean
        type(distance_t) :: d
        real(dp) :: x(36, 2)
        integer :: at(36), k, g
        do k = 1, 36
            g = 1 + (k - 1)/3; at(k) = g
            x(k, 1) = merge(0.0_dp, 4.0_dp, g <= 6) + 0.11_dp*modulo(5*g, 7) + 0.01_dp*modulo(k, 3)
            x(k, 2) = 0.3_dp*modulo(3*g, 7) + 0.02_dp*modulo(2*k, 3)
        end do
        call find_distance(x, at, [2.3_dp, 0.9_dp], d)
        call require('hole: not far', d%tail > 0.5_dp .and. d%low(1) > -huge(1.0_dp) .and. d%high(1) < huge(1.0_dp))
        call require('hole: no device near', d%nearest_tail < 1.5_dp/13)
        call require('hole: names the input', abs(d%step(1)) > 3*abs(d%step(2)))
        call find_distance(x, at, [0.3_dp, 0.9_dp], d)
        call require('among the small devices: silent', d%nearest_tail > 0.3_dp .and. d%tail > 0.1_dp)
        call find_distance(x, at, [0.3_dp, 9.0_dp], d)
        call require('far: warning', d%tail < 1e-4_dp .and. d%alone_tail(2) < 1e-4_dp .and. d%alone_tail(1) > 0.1_dp)
        call require('far: above all rows', .not. d%high(2) < huge(1.0_dp) .and. d%high(1) < huge(1.0_dp))
        ! Two inputs that rise together in all devices, each of them in its range at the point
        x(:, 2) = x(:, 1) + 0.1_dp*x(:, 2)
        call find_distance(x, at, [0.5_dp, 4.0_dp], d)
        call require('unusual combination: warning', d%tail < 1e-4_dp .and. minval(d%alone_tail) > 0.2_dp &
            .and. maxval(d%given_tail) < 1e-4_dp)
    end subroutine hole

    subroutine disagreement()
        real(dp) :: x(40), y(40)
        real(dp), allocatable :: slope(:), error(:)
        integer, allocatable :: points(:)
        integer :: at(40), group(40), k
        do k = 1, 40
            at(k) = 1 + (k - 1)/20; group(k) = k/2; x(k) = modulo(7*(k/2), 11)
            y(k) = merge(0.5_dp, -0.3_dp, at(k) == 1)*x(k) + 0.1_dp*modulo(k, 3)
        end do
        call device_slopes(x, y, at, group, slope, error, points)
        call check('slope in device 1', abs(slope(1) - 0.5_dp), 4*error(1))
        call check('slope in device 2', abs(slope(2) + 0.3_dp), 4*error(2))
        call require('one point per discharge', all(points == [11, 11]))
        call require('devices disagree: warning', slopes_disagree(slope, error, points))
        call require('same sign: silent', .not. slopes_disagree(abs(slope), error, points))
    end subroutine disagreement

    subroutine rates()
        ! Synthetic devices with equal exponents. Each rate has to stay below its level within three errors
        ! of the number of cases, and a true difference of ten errors has to be found
        integer, parameter :: cases = 1000, devices = 12
        type(rng_t) :: generator
        type(fortnum_status_t) :: status
        type(trend_t), allocatable :: trend(:)
        type(distance_t) :: d
        real(dp), allocatable :: x(:, :), y(:)
        real(dp) :: point(1), error
        integer, allocatable :: at(:)
        integer :: k, far, alone, lonely, conflict, found
        logical :: good
        call rng_seed(generator, 7_int64, status); far = 0; alone = 0; lonely = 0; conflict = 0; found = 0
        do k = 1, cases
            call devices_with(devices, 6, 0.5_dp, 0.5_dp, 0.3_dp, generator, x, y, at)
            call find_trends(x, y, at, trend, good)
            if (trend(1)%verdict > TREND_OPEN) conflict = conflict + 1
            ! A new device of the same kind
            call rng_normal(generator, point(1)); point = 3*point
            call find_distance(x, at, point, d)
            if (d%tail < FALSE_ALARM) far = far + 1
            if (d%nearest_tail < 1.5_dp/(devices + 1)) lonely = lonely + 1
            if (modulo(k, 10) /= 0) cycle
            call devices_with(devices, 6, 0.5_dp, -0.7_dp, 0.3_dp, generator, x, y, at)
            call find_trends(x, y, at, trend, good)
            if (trend(1)%verdict > TREND_OPEN) found = found + 1
        end do
        error = sqrt(0.05_dp*0.95_dp/cases)
        call check('rate of false conflicts', real(conflict, dp)/cases, 0.05_dp + 3*error)
        call check('rate of false far points', abs(real(far, dp)/cases - 0.05_dp), 3*error)
        call check('rate of false lonely points', abs(real(lonely, dp)/cases - 1.0_dp/(devices + 1)), &
            3*sqrt(1.0_dp/(devices + 1)/cases))
        call check('true conflicts missed', 1 - 10*real(found, dp)/cases, 0.05_dp)
    end subroutine rates
end program test_scaling_diagnosis
