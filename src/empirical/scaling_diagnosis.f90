module milca_scaling_diagnosis
    !! Warnings about fits over several devices (docs/scaling-laws.md). All quantities are logarithms,
    !! x(row, input), and at(row) is the device of a row, 1 to the number of devices.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_cholesky, only: cholesky_factorization_t
    use fortnum_status, only: fortnum_status_t, FORTNUM_OK
    use milca_scaling_law, only: scaling_law_t, LAW_OK
    implicit none
    private
    public :: trend_t, distance_t, find_trends, device_slopes, slopes_disagree, find_distance, &
        dimensionless_map, device_means, student_tail, student_quantile, fisher_tail, binomial_limit, &
        calibration_distance, calibration_limit
    integer, parameter, public :: TREND_AGREES = 0, TREND_OPEN = 1, TREND_SIZE = 2, TREND_SIGN = 3
    real(dp), parameter, public :: FALSE_ALARM = 0.05_dp
        !! Share of good data that raise a warning

    type :: trend_t
        !! Exponent of one input. An error of -1: not determined
        real(dp) :: all = 0, all_error = -1
            !! Least squares over all rows, error from leaving out each device
        real(dp) :: between = 0, between_error = -1
            !! Least squares over the means of the devices
        real(dp) :: inside = 0, inside_error = -1
            !! From the changes inside the devices
        real(dp) :: scatter = 0
            !! Standard deviation of the exponent inside between the devices
        real(dp) :: tail = 1, visible = huge(1.0_dp)
            !! Probability of the difference between - inside without a true one, and the smallest
            !! difference that gives a warning
        integer :: verdict = TREND_OPEN
    end type trend_t

    type :: distance_t
        real(dp) :: square = 0, tail = 1
            !! Hotelling's T^2 of the point against the devices, probability of a larger one
        real(dp), allocatable :: alone(:), alone_tail(:), given(:), given_tail(:)
            !! Distance per input in standard deviations between devices, and its probability.
            !! given: from the value expected at the other inputs
        real(dp), allocatable :: low(:), high(:)
            !! Nearest values of any row below and above. +-huge: outside of the data
        real(dp) :: nearest = 0, nearest_tail = 1
            !! Distance to the nearest row, and its rank among those of the devices
        integer :: row = 0
        real(dp), allocatable :: step(:)
            !! Point minus this row in standard deviations
        logical :: joint = .false.
            !! Enough devices for square and given
    end type distance_t

contains

    subroutine device_means(x, at, mean)
        !! mean(device, input)
        real(dp), intent(in) :: x(:, :)
        integer, intent(in) :: at(:)
        real(dp), allocatable, intent(out) :: mean(:, :)
        integer :: k, rows(maxval(at))
        allocate (mean(maxval(at), size(x, 2)))
        mean = 0; rows = 0
        do k = 1, size(at)
            mean(at(k), :) = mean(at(k), :) + x(k, :); rows(at(k)) = rows(at(k)) + 1
        end do
        do k = 1, size(x, 2)
            mean(:, k) = mean(:, k)/rows
        end do
    end subroutine device_means

    subroutine invert(a, inverse, good)
        ! Symmetric positive definite, refused if a column depends on the others within 1e-10
        real(dp), intent(in) :: a(:, :)
        real(dp), intent(out) :: inverse(:, :)
        logical, intent(out) :: good
        type(cholesky_factorization_t) :: factor
        type(fortnum_status_t) :: status
        real(dp) :: scaled(size(a, 1), size(a, 1)), d(size(a, 1))
        integer :: i, j
        inverse = 0; good = .false.
        do i = 1, size(d)
            if (.not. a(i, i) > 0) return
            d(i) = 1/sqrt(a(i, i))
        end do
        do j = 1, size(d)
            scaled(:, j) = d*a(:, j)*d(j)
        end do
        call factor%factorize(scaled, status)
        if (status%code /= FORTNUM_OK) return
        do i = 1, size(d)
            if (.not. factor%lower(i, i) > 1e-5_dp) return
            inverse(i, i) = 1
        end do
        call factor%solve(inverse, status)
        do j = 1, size(d)
            inverse(:, j) = d*inverse(:, j)*d(j)
        end do
        good = .true.
    end subroutine invert

    subroutine least_squares(product_, b, inverse, rest, good)
        ! From the sums of products of (x, y) about their means: slopes, inverse of the matrix of x
        ! and sum of the squared residuals
        real(dp), intent(in) :: product_(:, :)
        real(dp), intent(out) :: b(:), inverse(:, :), rest
        logical, intent(out) :: good
        integer :: p
        p = size(b); rest = 0; b = 0
        call invert(product_(:p, :p), inverse, good)
        if (.not. good) return
        b = matmul(inverse, product_(:p, p + 1))
        rest = max(product_(p + 1, p + 1) - dot_product(b, product_(:p, p + 1)), 0.0_dp)
    end subroutine least_squares

    pure function centred(rows, sums, squares) result(c)
        integer, intent(in) :: rows
        real(dp), intent(in) :: sums(:), squares(:, :)
        real(dp) :: c(size(sums), size(sums))
        integer :: j
        do j = 1, size(sums)
            c(:, j) = squares(:, j) - sums*sums(j)/rows
        end do
    end function centred

    subroutine find_trends(x, y, at, trend, good)
        !! Exponents of all inputs together over all rows, between and inside the devices, with the
        !! probability of their difference. The level of a warning is shared by the inputs.
        real(dp), intent(in) :: x(:, :), y(:)
        integer, intent(in) :: at(:)
        type(trend_t), allocatable, intent(out) :: trend(:)
        logical, intent(out) :: good
        type(scaling_law_t) :: law
        real(dp), allocatable :: mean(:, :), zy(:, :), sums(:, :), squares(:, :, :), inner(:, :, :)
        real(dp) :: b(size(x, 2)), inverse(size(x, 2), size(x, 2)), rest, origin(size(x, 2) + 1)
        real(dp) :: middle(size(x, 2) + 1), information(size(x, 2), size(x, 2)), part(size(x, 2))
        real(dp) :: left(size(x, 2), maxval(at)), total(size(x, 2) + 1, size(x, 2) + 1), total_sum(size(x, 2) + 1)
        real(dp) :: freedom(size(x, 2), 2), share, error, nu
        integer, allocatable :: used(:)
        integer :: n, p, g, j, k, devices, rows(maxval(at))
        logical :: fine
        n = size(y); p = size(x, 2); devices = maxval(at); good = .false.
        allocate (trend(p)); freedom = 0
        rows = [(count(at == g), g=1, devices)]
        if (size(x, 1) /= n .or. size(at) /= n .or. minval(at) < 1 .or. any(rows < 1) .or. devices < 2) return
        origin = [sum(x, 1)/n, sum(y)/n]
        allocate (zy(n, p + 1), sums(p + 1, devices), squares(p + 1, p + 1, devices), inner(p + 1, p + 1, devices))
        do j = 1, p
            zy(:, j) = x(:, j) - origin(j)
        end do
        zy(:, p + 1) = y - origin(p + 1)
        sums = 0; squares = 0
        do k = 1, n
            g = at(k); sums(:, g) = sums(:, g) + zy(k, :)
            do j = 1, p + 1
                squares(:, j, g) = squares(:, j, g) + zy(k, :)*zy(k, j)
            end do
        end do

        ! All rows, and again without each device
        call least_squares(centred(n, sum(sums, 2), sum(squares, 3)), b, inverse, rest, good)
        if (.not. good) return
        trend%all = b; fine = devices > 2
        do g = 1, devices
            if (.not. fine) exit
            total = sum(squares, 3) - squares(:, :, g); total_sum = sum(sums, 2) - sums(:, g)
            call least_squares(centred(n - rows(g), total_sum, total), left(:, g), inverse, rest, fine)
        end do
        if (fine) then
            do j = 1, p
                trend(j)%all_error = sqrt((devices - 1.0_dp)/devices*sum((left(j, :) - sum(left(j, :))/devices)**2))
            end do
        end if

        ! Means of the devices
        call device_means(zy, at, mean)
        if (devices > p + 1) then
            middle = sum(mean, 1); total = matmul(transpose(mean), mean)
            call least_squares(centred(devices, middle, total), b, inverse, rest, fine)
            if (fine) then
                trend%between = b; freedom(:, 1) = devices - p - 1
                do j = 1, p
                    trend(j)%between_error = sqrt(inverse(j, j)*rest/(devices - p - 1))
                end do
            end if
        end if

        ! Changes inside the devices. Inputs constant in every device have none
        do k = 1, n
            zy(k, :p) = zy(k, :p) - mean(at(k), :p)
        end do
        used = pack([(j, j=1, p)], [(sum(zy(:, j)**2) > 1e-12_dp*sum(x(:, j)**2 + 1), j=1, p)])
        if (size(used) > 0) then
            call law%fit(zy(:, used), y, at, zy(:0, used), y(:0))
            if (law%status == LAW_OK) then
                do k = 1, size(used)
                    j = used(k)
                    trend(j)%inside = law%b(k + 1); trend(j)%scatter = law%sigma_device(k + 1)
                    trend(j)%inside_error = sqrt(max(law%covariance(k + 1, k + 1), 0.0_dp))
                end do
                ! Part of each device in the variance. Equal parts of m devices give m - 1 degrees of freedom
                left = 0; inner = 0
                do g = 1, devices
                    call information_inside(squares(:, :, g) - centred_part(sums(:, g), rows(g)), used, law, &
                        information(:size(used), :size(used)))
                    do k = 1, size(used)
                        part(:size(used)) = law%covariance(2:, k + 1)
                        left(k, g) = dot_product(part(:size(used)), &
                            matmul(information(:size(used), :size(used)), part(:size(used))))
                    end do
                end do
                do k = 1, size(used)
                    share = sum(left(k, :))
                    if (share > 0) freedom(used(k), 2) = share**2/sum(left(k, :)**2) - 1
                end do
            end if
        end if

        do j = 1, p
            associate (t => trend(j))
                if (t%between_error < 0 .or. t%inside_error < 0 .or. minval(freedom(j, :)) < 1) cycle
                error = sqrt(t%between_error**2 + t%inside_error**2)
                ! The smaller number never warns too often. That of Welch does with 2 degrees of freedom between
                nu = minval(freedom(j, :))
                t%tail = student_tail((t%between - t%inside)/max(error, tiny(error)), nu)
                t%visible = error*student_quantile(FALSE_ALARM/p, nu)
                if (t%tail < FALSE_ALARM/p) then
                    t%verdict = merge(TREND_SIGN, TREND_SIZE, t%between*t%inside < 0)
                else if (t%visible < max(abs(t%between), abs(t%inside))) then
                    t%verdict = TREND_AGREES
                end if
            end associate
        end do
    end subroutine find_trends

    pure function centred_part(sums, rows) result(c)
        real(dp), intent(in) :: sums(:)
        integer, intent(in) :: rows
        real(dp) :: c(size(sums), size(sums))
        integer :: j
        do j = 1, size(sums)
            c(:, j) = sums*sums(j)/rows
        end do
    end function centred_part

    subroutine information_inside(s, used, law, information)
        ! Inverse variance of the exponents from one device with the sums of squares s:
        ! (S - S l (1 + l S l)^-1 l S)/sigma^2 with l = ratio of the scatter of exponents to that of rows
        real(dp), intent(in) :: s(:, :)
        integer, intent(in) :: used(:)
        type(scaling_law_t), intent(in) :: law
        real(dp), intent(out) :: information(:, :)
        real(dp) :: k(size(used), size(used)), inverse(size(used), size(used)), ls(size(used), size(used))
        real(dp) :: l(size(used))
        logical :: good
        integer :: i
        l = law%sigma_device(2:)/law%sigma_row
        do i = 1, size(used)
            ls(:, i) = l*s(used, used(i))
        end do
        do i = 1, size(used)
            k(:, i) = ls(:, i)*l(i); k(i, i) = k(i, i) + 1
        end do
        call invert(k, inverse, good)
        information = (s(used, used) - matmul(transpose(ls), matmul(inverse, ls)))/law%sigma_row**2
    end subroutine information_inside

    subroutine device_slopes(x, y, at, group, slope, error, points)
        !! Slope of y in one input inside each device from the means of its groups (discharges) of rows.
        !! error < 0: less than four groups or no variation of the input
        real(dp), intent(in) :: x(:), y(:)
        integer, intent(in) :: at(:), group(:)
            !! group: any number, equal for the rows of one discharge
        real(dp), allocatable, intent(out) :: slope(:), error(:)
        integer, allocatable, intent(out) :: points(:)
        real(dp), allocatable :: mean(:, :), a(:), b(:)
        integer :: number(size(at)), owner(size(at)), g, k, n
        allocate (slope(maxval(at)), error(maxval(at)), points(maxval(at)))
        slope = 0; error = -1; n = 0
        do k = 1, size(at)
            do g = n, 1, -1
                if (group(owner(g)) == group(k) .and. at(owner(g)) == at(k)) exit
            end do
            if (g == 0) then
                n = n + 1; g = n; owner(n) = k
            end if
            number(k) = g
        end do
        call device_means(reshape([x, y], [size(x), 2]), number, mean)
        do g = 1, size(slope)
            a = pack(mean(:, 1), at(owner(:n)) == g); b = pack(mean(:, 2), at(owner(:n)) == g)
            points(g) = size(a)
            if (points(g) < 4) cycle
            a = a - sum(a)/points(g); b = b - sum(b)/points(g)
            if (.not. sum(a**2) > 1e-12_dp*points(g)) cycle
            slope(g) = dot_product(a, b)/sum(a**2)
            error(g) = sqrt(sum((b - slope(g)*a)**2)/(points(g) - 2)/sum(a**2))
        end do
    end subroutine device_slopes

    logical function slopes_disagree(slope, error, points)
        !! Two devices have slopes of opposite sign, each beyond the limit shared by the devices
        real(dp), intent(in) :: slope(:), error(:)
        integer, intent(in) :: points(:)
        real(dp) :: limit
        integer :: g
        logical :: up, down
        up = .false.; down = .false.
        do g = 1, size(slope)
            if (error(g) < 0) cycle
            limit = error(g)*student_quantile(FALSE_ALARM/count(error >= 0), points(g) - 2.0_dp)
            up = up .or. slope(g) > limit; down = down .or. slope(g) < -limit
        end do
        slopes_disagree = up .and. down
    end function slopes_disagree

    subroutine find_distance(x, at, point, d)
        !! How far a point lies from the devices. A device counts once, by its mean
        real(dp), intent(in) :: x(:, :), point(:)
        integer, intent(in) :: at(:)
        type(distance_t), intent(out) :: d
        real(dp), allocatable :: mean(:, :), s(:, :), inverse(:, :), away(:), solved(:)
        real(dp) :: centre(size(point)), sigma(size(point)), all_sigma(size(point)), near, other, rest
        integer, allocatable :: used(:)
        integer :: p, g, j, k, m, devices, closer
        p = size(point); devices = maxval(at)
        allocate (d%alone(p), d%alone_tail(p), d%given(p), d%given_tail(p), d%low(p), d%high(p), d%step(p))
        d%given = 0; d%given_tail = 1
        call device_means(x, at, mean)
        centre = sum(mean, 1)/devices
        do j = 1, p
            sigma(j) = sqrt(sum((mean(:, j) - centre(j))**2)/(devices - 1))
            ! Equal in all devices: every other value is outside
            sigma(j) = max(sigma(j), 1e-6_dp)
            d%alone(j) = (point(j) - centre(j))/(sigma(j)*sqrt(1 + 1.0_dp/devices))
            d%alone_tail(j) = student_tail(d%alone(j), devices - 1.0_dp)
            d%low(j) = maxval(x(:, j), mask=x(:, j) <= point(j))
            d%high(j) = minval(x(:, j), mask=x(:, j) >= point(j))
            all_sigma(j) = sqrt(sigma(j)**2*(devices - 1)/devices + (point(j) - centre(j))**2/(devices + 1))
        end do

        used = pack([(j, j=1, p)], sigma > 1e-6_dp); m = size(used)
        if (devices > m + 1 .and. m > 0) then
            allocate (s(m, m), inverse(m, m)); away = point(used) - centre(used)
            do j = 1, m
                do k = 1, m
                    s(k, j) = sum((mean(:, used(k)) - centre(used(k)))*(mean(:, used(j)) - centre(used(j)))) &
                        /(devices - 1)
                end do
            end do
            call invert(s, inverse, d%joint)
        end if
        if (d%joint) then
            solved = matmul(inverse, away); d%square = dot_product(away, solved)
            d%tail = fisher_tail(d%square*devices/(devices + 1)*(devices - m)/(m*(devices - 1.0_dp)), &
                real(m, dp), real(devices - m, dp))
            d%square = d%square*devices/(devices + 1)
            do j = 1, m
                ! Value of this input from a regression on the others over the means of the devices
                rest = dot_product(away, solved) - solved(j)**2/inverse(j, j)
                d%given(used(j)) = solved(j)/inverse(j, j)/sqrt((devices - 1.0_dp)/(devices - m)/inverse(j, j) &
                    *(1 + 1.0_dp/devices + rest/(devices - 1)))
                d%given_tail(used(j)) = student_tail(d%given(used(j)), real(devices - m, dp))
            end do
        end if

        ! The point is as one more device. Without a true gap each has the same chance to be the loneliest
        d%nearest = huge(near)
        do k = 1, size(x, 1)
            other = norm2((point - x(k, :))/all_sigma)
            if (other < d%nearest) then
                d%nearest = other; d%row = k
            end if
        end do
        d%step = (point - x(d%row, :))/all_sigma
        closer = 0
        do g = 1, devices
            near = norm2((mean(g, :) - point)/all_sigma)
            do k = 1, size(x, 1)
                if (at(k) /= g) near = min(near, norm2((mean(g, :) - x(k, :))/all_sigma))
            end do
            if (near >= d%nearest) closer = closer + 1
        end do
        d%nearest_tail = (1.0_dp + closer)/(devices + 1)
    end subroutine find_distance

    pure subroutine dimensionless_map(role, name, matrix, label, valid)
        !! ln of (rho_*, beta, nu_*, q) up to constants, then the dimensionless inputs, as
        !! matrix . (ln of the inputs, ln of the confinement time). The temperature follows from
        !! P tau = 3 n T V, V ~ size^3 aspect^2 elongation, and q from the current of a cylinder.
        character(*), intent(in) :: role(:), name(:)
            !! Roles of similarity_constraint, and aspect, elongation, mass
        real(dp), allocatable, intent(out) :: matrix(:, :)
        character(32), allocatable, intent(out) :: label(:)
        logical, intent(out) :: valid
        real(dp), dimension(size(role) + 1) :: current, field, density, power, major, aspect, elongation, &
            mass, temperature
        integer :: k, j, p
        p = size(role)
        current = unit('current'); field = unit('field'); density = unit('density'); power = unit('power')
        major = unit('size'); aspect = unit('aspect'); elongation = unit('elongation'); mass = unit('mass')
        valid = all(nint([sum(current), sum(field), sum(density), sum(power), sum(major)]) == 1)
        k = 4 + count(role /= 'current' .and. role /= 'field' .and. role /= 'density' .and. role /= 'power' &
            .and. role /= 'size')
        allocate (matrix(k, p + 1), label(k))
        matrix = 0; label = ''
        if (.not. valid) return
        temperature = power - density - 3*major - 2*aspect - elongation; temperature(p + 1) = 1
        label(:4) = [character(32) :: 'rho_*', 'beta', 'nu_*', 'q']
        matrix(4, :) = 2*aspect + major + field + elongation - current
        matrix(1, :) = 0.5_dp*(temperature + mass) - field - major - aspect
        matrix(2, :) = density + temperature - 2*field
        matrix(3, :) = density - 2*temperature + matrix(4, :) + major - 1.5_dp*aspect
        k = 4
        do j = 1, p
            if (any(role(j) == [character(10) :: 'current', 'field', 'density', 'power', 'size'])) cycle
            k = k + 1; matrix(k, j) = 1; label(k) = name(j)
        end do
    contains
        pure function unit(wanted) result(v)
            character(*), intent(in) :: wanted
            real(dp) :: v(size(role) + 1)
            v = 0
            v(:size(role)) = merge(1.0_dp, 0.0_dp, role == wanted)
        end function unit
    end subroutine dimensionless_map

    pure real(dp) function beta_ratio(x, y, a, b) result(f)
        ! Regularised incomplete beta function I_x(a, b), y = 1 - x, by the continued fraction
        ! 26.5.8 of Abramowitz and Stegun with the method of Lentz
        real(dp), intent(in) :: x, y, a, b
        real(dp) :: front, c, d, term, u, v, p, q
        integer :: m
        f = merge(0.0_dp, 1.0_dp, x <= 0)
        if (x <= 0 .or. y <= 0) return
        u = x; v = y; p = a; q = b
        if (x > (a + 1)/(a + b + 2)) then
            u = y; v = x; p = b; q = a
        end if
        front = exp(log_gamma(p + q) - log_gamma(p) - log_gamma(q) + p*log(u) + q*log(v))/p
        c = 1; d = 1/(1 - (p + q)*u/(p + 1)); f = d
        do m = 1, 2000
            term = m*(q - m)*u/((p + 2*m - 1)*(p + 2*m))
            d = 1/(1 + term*d); c = 1 + term/c; f = f*c*d
            term = -(p + m)*(p + q + m)*u/((p + 2*m)*(p + 2*m + 1))
            d = 1/(1 + term*d); c = 1 + term/c; f = f*c*d
            if (abs(c*d - 1) < 1e-15_dp) exit
        end do
        f = front*f
        if (x > (a + 1)/(a + b + 2)) f = 1 - f
    end function beta_ratio

    pure real(dp) function student_tail(t, nu) result(q)
        !! Probability of a larger |t| of Student's distribution
        real(dp), intent(in) :: t, nu
        q = beta_ratio(nu/(nu + t**2), t**2/(nu + t**2), nu/2, 0.5_dp)
    end function student_tail

    pure real(dp) function fisher_tail(f, a, b) result(q)
        !! Probability of a larger ratio of variances with a and b degrees of freedom
        real(dp), intent(in) :: f, a, b
        q = beta_ratio(b/(b + a*f), a*f/(b + a*f), b/2, a/2)
    end function fisher_tail

    pure real(dp) function student_quantile(q, nu) result(t)
        !! |t| that is exceeded with the probability q
        real(dp), intent(in) :: q, nu
        real(dp) :: low, high
        integer :: i
        low = -30; high = 60
        do i = 1, 60
            t = 0.5_dp*(low + high)
            if (student_tail(exp(t), nu) > q) then
                low = t
            else
                high = t
            end if
        end do
        t = exp(t)
    end function student_quantile

    pure real(dp) function binomial_limit(hits, n, lower) result(q)
        !! Exact limits of a probability at 95 % from hits of n (Clopper and Pearson 1934)
        integer, intent(in) :: hits, n
        logical, intent(in) :: lower
        real(dp) :: low, high, tail
        integer :: i
        q = merge(0.0_dp, 1.0_dp, lower)
        if (hits == merge(0, n, lower)) return
        low = 0; high = 1
        do i = 1, 60
            ! Probability of at least hits successes: I_q(hits, n - hits + 1)
            q = 0.5_dp*(low + high)
            if (lower) then
                tail = beta_ratio(q, 1 - q, real(hits, dp), n - hits + 1.0_dp)
            else
                tail = beta_ratio(1 - q, q, real(n - hits, dp), hits + 1.0_dp)
            end if
            if ((tail > 0.025_dp) .eqv. lower) then
                high = q
            else
                low = q
            end if
        end do
    end function binomial_limit

    pure real(dp) function calibration_distance(position) result(d)
        !! Largest difference between the share of devices below a quantile and the stated one
        real(dp), intent(in) :: position(:)
            !! Quantile of each measured value in its own prediction
        real(dp) :: n
        integer :: k
        n = size(position); d = 0
        do k = 1, size(position)
            d = max(d, count(position <= position(k))/n - position(k), position(k) - count(position < position(k))/n)
        end do
    end function calibration_distance

    pure real(dp) function calibration_limit(n) result(d)
        !! Exceeded by correct predictions of n devices in 5 % of the cases (Stephens 1970)
        integer, intent(in) :: n
        d = 1.358_dp/(sqrt(real(n, dp)) + 0.12_dp + 0.11_dp/sqrt(real(n, dp)))
    end function calibration_limit
end module milca_scaling_diagnosis
