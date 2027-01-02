!! Edge barrier and core as two terms of the confinement time of tokamaks (protocol.md, section 2).
!!
!! Usage: two_terms groups.csv
!! Laws: one term; two terms with equal priors; two terms, the first with the exponents and the height of the
!! barrier law that MILCA calculates (transport_mean.f90). Deviations of devices with own exponents, of
!! configurations, discharges and rows as in the engine, but no classes.
program two_terms
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use milca_two_term_law, only: two_term_t
    use milca_scaling_posterior, only: hierarchy_level_t, scaling_prior_t
    use scaling_table, only: read_table, number_of, split
    implicit none
    integer, parameter :: p = 9, laws = 3, chains = 4, draws = 4000
    character(8), parameter :: names(p + 1) = [character(8) :: 'IP', 'BT', 'NEL', 'PLTH', 'RGEO', 'DELTA1', 'KAPPAA', &
        'EPS', 'MEFF', 'TAUTH']
    character(12), parameter :: title(laws) = [character(12) :: 'one term', 'equal priors', 'barrier law']
    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4e-7_dp*pi
    real(dp), parameter :: iter(p) = [15.0_dp, 5.3_dp, 10.3_dp, 87.0_dp, 6.2_dp, 1.48_dp, 1.7_dp, 0.32_dp, 2.5_dp]
    character(1024) :: source
    character(4096), allocatable :: lines(:)
    character(32), allocatable :: cell(:), device_name(:)
    real(dp), allocatable :: v(:, :), x(:, :), y(:), score(:, :), at(:, :), residual(:, :), check(:, :, :)
    integer, allocatable :: device(:), configuration(:), shot(:), rows(:)
    integer :: n, d, law, k, place
    logical, allocatable :: good(:, :)
    type(two_term_t) :: fit
    call get_command_argument(1, source)
    call read_table(source, names, lines, v); n = size(v, 2)
    x = transpose(log(abs(v(:p, :)))); y = log(v(p + 1, :))
    device = number_of('DEVICE', lines); configuration = number_of('TOK', lines); shot = number_of('DISCHARGE', lines)
    allocate (device_name(maxval(device)), score(maxval(device), laws), good(maxval(device), laws), residual(maxval(device), laws), &
        check(3, maxval(device), laws))
    cell = split(lines(1)); place = findloc(cell, 'DEVICE', 1)
    do k = 1, n
        cell = split(lines(k + 1)); device_name(device(k)) = cell(place)
    end do
    allocate (at(1, p)); at(1, :) = log(iter)
    do law = 1, laws
        call fitted(law, [(k, k=1, n)], fit)
        call report(law, fit)
    end do
    ! A law whose sampler fails for all rows gives no predictions
    good = .false.; score = 0; residual = 0; check = 0
    do law = 1, laws, 2
        !$omp parallel do private(fit, rows, k) schedule(dynamic)
        do d = 1, maxval(device)
            rows = pack([(k, k=1, n)], device /= d)
            call fitted(law, rows, fit)
            good(d, law) = fit%good
            if (.not. allocated(fit%theta)) cycle
            call left_out(fit, pack([(k, k=1, n)], device == d), score(d, law), residual(d, law))
            check(:, d, law) = [real(fit%divergent, dp), maxval(fit%rhat), min(minval(fit%bulk), minval(fit%tail))]
            if (maxval(fit%rhat) > 1.01_dp) call each_chain(law, d, fit, pack([(k, k=1, n)], device == d))
        end do
        !$omp end parallel do
    end do
    print '(/, a)', '| Device | one term: ln measured/median | ln density | reliable '// &
        '| barrier law: ln measured/median | ln density | reliable |'
    print '(a)', '|---|---|---|---|---|---|---|'
    do d = 1, maxval(device)
        print '(3a, 2(f7.3, " | ", f7.3, " | ", l1, " | "))', '| ', trim(device_name(d)), ' | ', &
            (residual(d, law), score(d, law), good(d, law), law=1, laws, 2)
    end do
    print '(a)', '| Device | one term: divergent steps | R-hat | effective draws | barrier law: the same | | |'
    do d = 1, maxval(device)
        print '(3a, 2(f6.0, " | ", f7.4, " | ", f7.0, " | "))', '| ', trim(device_name(d)), ' | ', (check(:, d, law), law=1, laws, 2)
    end do
    associate (gain => score(:, 3) - score(:, 1), m => maxval(device))
        print '(a, 2f8.3)', 'mean ln density ', sum(score(:, 1))/m, sum(score(:, 3))/m
        print '(a, f8.3, a, f7.3)', 'gain of the second ', sum(gain)/m, ' +- ', sqrt(sum((gain - sum(gain)/m)**2)/(m*(m - 1.0_dp)))
    end associate
contains
    subroutine fitted(law, rows, fit)
        integer, intent(in) :: law, rows(:)
        type(two_term_t), intent(out) :: fit
        type(hierarchy_level_t) :: level(2)
        real(dp) :: mean(2*(p + 1)), width(2*(p + 1)), m
        real(dp), allocatable :: start(:)
        level(1)%at = counted(device(rows)); level(1)%slopes = .true.; level(2)%at = counted(configuration(rows))
        m = sum(y(rows))/size(rows)
        mean = 0; width = 2; mean([1, p + 2]) = m; width([1, p + 2]) = 1
        select case (law)
        case (1)
            mean(p + 2) = m - 40; width(p + 2:) = 0
        case (2)
            mean([1, p + 2]) = m - log(2.0_dp)
        case (3)
            ! Pressure of the barrier times the volume over the power. Errors: 0.5 of ln of the height, 0.2 per exponent
            mean(1) = sum(barrier(x(rows, :)))/size(rows); width(1) = 0.5_dp; width(2:p + 1) = 0.2_dp
            mean(2:p + 1) = [0.4_dp, 1.6_dp, 0.0_dp, -1.0_dp, 2.6_dp, 0.0_dp, 1.0_dp + 1.2_dp*elongated(rows), 1.6_dp, 0.0_dp]
        end select
        call fit%setup(x(rows, :), y(rows), level, shot(rows), scaling_prior_t(), mean, width)
        if (.not. fit%good) return
        allocate (start(fit%parameters)); start = 0; start(:fit%scales) = log(0.1_dp)
        if (law == 2) start(fit%scales + 2:fit%scales + p + 1) = 0.2_dp
        call fit%sample(start, chains, draws, int(100*law + size(rows), int64))
    end subroutine fitted

    pure function barrier(x) result(ln_tau)
        ! beta_N = 8.12 width^(3/4), width = 0.076 beta_p^(1/2)
        real(dp), intent(in) :: x(:, :)
        real(dp) :: ln_tau(size(x, 1)), a(size(x, 1)), bp(size(x, 1)), pressure(size(x, 1))
        a = exp(x(:, 8) + x(:, 5))
        bp = mu0*exp(x(:, 1))*1e6_dp/(2*pi*a*sqrt((1 + exp(2*x(:, 7)))/2))
        pressure = (8.12_dp*0.076_dp**0.75_dp*exp(x(:, 1) + x(:, 2))/(100*a)*bp**(-0.75_dp))**1.6_dp/(2*mu0)
        ln_tau = log(1.5_dp*pressure*2*pi**2*a**2*exp(x(:, 5) + x(:, 7) - x(:, 4))/1e6_dp)
    end function barrier

    real(dp) function elongated(rows) result(share)
        integer, intent(in) :: rows(:)
        share = sum(exp(2*x(rows, 7))/(1 + exp(2*x(rows, 7))))/size(rows)
    end function elongated

    pure function counted(group) result(number)
        ! Groups without rows vanish
        integer, intent(in) :: group(:)
        integer :: number(size(group)), k
        logical :: there(maxval(group))
        there = .false.; there(group) = .true.
        number = [(count(there(:group(k))), k=1, size(group))]
    end function counted

    subroutine curves(fit, x, ln_sum, share)
        ! ln tau and the share of the first term for each row and draw
        type(two_term_t), intent(in) :: fit
        real(dp), intent(in) :: x(:, :)
        real(dp), allocatable, intent(out) :: ln_sum(:, :), share(:, :)
        real(dp), allocatable :: b(:, :), a(:, :), c(:, :), z(:, :)
        b = fit%coefficients(); z = x - spread(fit%middle, 1, size(x, 1))
        a = matmul(z, b(2:p + 1, :)) + spread(b(1, :), 1, size(x, 1))
        c = matmul(z, b(p + 3:, :)) + spread(b(p + 2, :), 1, size(x, 1))
        ln_sum = log(exp(a) + exp(c)); share = 1/(1 + exp(c - a))
    end subroutine curves

    subroutine left_out(fit, rows, density, distance)
        ! ln of the density of the mean of ln tau of a device left out, and its distance from the median
        type(two_term_t), intent(in) :: fit
        integer, intent(in) :: rows(:)
        real(dp), intent(out) :: density, distance
        real(dp), allocatable :: f(:, :), share(:, :), r(:), variance(:)
        integer :: c
        call curves(fit, x(rows, :), f, share)
        r = sum(spread(y(rows), 2, size(f, 2)) - f, 1)/size(rows)
        variance = exp(2*fit%theta(1, :)) + exp(2*fit%theta(fit%scales - 1, :))/size(rows) &
            + exp(2*fit%theta(fit%scales - 2, :))*sum([(count(configuration(rows) == c)**2, c=1, maxval(configuration))]) &
                /real(size(rows), dp)**2
        density = log(sum(exp(-0.5_dp*r**2/variance)/sqrt(2*pi*variance))/size(r)); distance = quantile(r, 0.5_dp)
    end subroutine left_out

    subroutine each_chain(law, d, fit, rows)
        ! Chains in different maxima: what each of them says about the device left out
        integer, intent(in) :: law, d, rows(:)
        type(two_term_t), intent(in) :: fit
        type(two_term_t) :: one
        real(dp), allocatable :: f(:, :), share(:, :), gradient(:)
        real(dp) :: density, distance, middle, largest
        integer :: c, i, kept
        logical :: fine
        kept = size(fit%theta, 2)/chains; allocate (gradient(fit%parameters))
        do c = 1, chains
            one = fit; one%theta = fit%theta(:, (c - 1)*kept + 1:c*kept); middle = 0; largest = -huge(largest)
            do i = 1, kept
                call one%density(one%theta(:, i), density, gradient, fine)
                middle = middle + density/kept; largest = max(largest, density)
            end do
            call curves(one, x, f, share)
            call left_out(one, rows, density, distance)
            !$omp critical
            print '(4a, i0, a, 2f11.2, a, f6.3, 2(a, f7.3))', trim(title(law)), ' without ', trim(device_name(d)), ', chain ', c, &
                ': ln density, mean and largest', middle, largest, ', share of the first term ', sum(share)/size(share), &
                ', ln measured/median ', distance, ', ln density of the device ', density
            !$omp end critical
        end do
    end subroutine each_chain

    subroutine report(law, fit)
        integer, intent(in) :: law
        type(two_term_t), intent(in) :: fit
        real(dp), allocatable :: b(:, :), f(:, :), share(:, :), prediction(:)
        integer :: i, j, term
        print '(/, 2a)', 'Law: ', trim(title(law))
        if (.not. allocated(fit%theta)) print '(a)', 'no maximum or no start of the sampler'
        if (.not. allocated(fit%theta)) return
        print '(a, i0, a, f7.3, a, f8.0, a, l2)', 'divergent steps ', fit%divergent, ', largest R-hat ', maxval(fit%rhat), &
            ', least effective number ', min(minval(fit%bulk), minval(fit%tail)), ', reliable', fit%good
        b = fit%coefficients()
        print '(a)', '| Term | exponent | prior | 2.5 % | 16 % | 50 % | 84 % | 97.5 % | width over that of the prior |'
        print '(a)', '|---|---|---|---|---|---|---|---|---|'
        do term = 1, merge(1, 2, law == 1)
            do j = 1, p + 1
                i = j + (term - 1)*(p + 1)
                print '(a, i0, 3a, f6.2, a, f4.2, 5(" | ", f7.3), " | ", f5.2, " |")', '| ', term, ' | ', &
                    merge('constant', names(max(1, j - 1)), j == 1), ' | ', fit%mean(i), ' +- ', fit%width(i), &
                    quantile(b(i, :), 0.025_dp), quantile(b(i, :), 0.16_dp), quantile(b(i, :), 0.5_dp), &
                    quantile(b(i, :), 0.84_dp), quantile(b(i, :), 0.975_dp), &
                    (quantile(b(i, :), 0.84_dp) - quantile(b(i, :), 0.16_dp))/(2*fit%width(i))
            end do
        end do
        call curves(fit, x, f, share)
        do d = 1, maxval(device)
            print '(3a, 3f7.3)', 'share of the first term, ', trim(device_name(d)), ', 16, 50, 84 %: ', &
                (quantile(sum(share(pack([(k, k=1, n)], device == d), :), 1)/count(device == d), &
                merge(0.16_dp, merge(0.5_dp, 0.84_dp, j == 2), j == 1)), j=1, 3)
        end do
        call curves(fit, at, f, share)
        print '(a, 3f7.3)', 'share of the first term, ITER, 16, 50, 84 %: ', quantile(share(1, :), 0.16_dp), &
            quantile(share(1, :), 0.5_dp), quantile(share(1, :), 0.84_dp)
        prediction = f(1, :) + exp(fit%theta(1, :))*[(normal_at(k, size(f, 2)), k=1, size(f, 2))]
        print '(a, 5f8.3)', 'ITER, new device, s, 2.5, 16, 50, 84, 97.5 %: ', exp([quantile(prediction, 0.025_dp), &
            quantile(prediction, 0.16_dp), quantile(prediction, 0.5_dp), &
            quantile(prediction, 0.84_dp), quantile(prediction, 0.975_dp)])
    end subroutine report

    pure real(dp) function normal_at(k, n) result(z)
        ! Normal numbers from the golden sequence, uncorrelated with the chains
        integer, intent(in) :: k, n
        real(dp) :: u, high, low, middle
        integer :: i
        u = modulo(k*0.6180339887498949_dp + 0.5_dp/n, 1.0_dp); low = -9; high = 9
        do i = 1, 50
            middle = 0.5_dp*(low + high)
            if (0.5_dp*erfc(-middle/sqrt(2.0_dp)) < u) then
                low = middle
            else
                high = middle
            end if
        end do
        z = middle
    end function normal_at

    pure real(dp) function quantile(v, q)
        real(dp), intent(in) :: v(:), q
        real(dp) :: low, high
        integer :: i
        low = minval(v); high = maxval(v)
        do i = 1, 50
            quantile = 0.5_dp*(low + high)
            if (count(v <= quantile) < q*size(v)) then
                low = quantile
            else
                high = quantile
            end if
        end do
    end function quantile
end program two_terms
