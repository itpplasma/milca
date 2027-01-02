program test_scaling_posterior
    !! Posterior of power laws against the normal density of all rows with the covariance written out,
    !! quadrature in one dimension, the restricted likelihood, the known bias of a plain fit to inputs with
    !! errors, and samples of known correlation.
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use fortnum_cholesky, only: cholesky_factorization_t
    use fortnum_rng, only: rng_t, rng_seed, rng_normal
    use fortnum_status, only: fortnum_status_t
    use milca_posterior_checks, only: split_rhat, effective_size, mixture_log_density, mixture_cdf, &
        mixture_quantile
    use milca_scaling_law, only: scaling_law_t
    use milca_scaling_posterior, only: scaling_posterior_t, hierarchy_level_t, scaling_prior_t, &
        sampling_t, POSTERIOR_OK, POSTERIOR_INVALID
    implicit none
    logical :: failed = .false.
    real(dp), parameter :: ln_2pi = log(2*acos(-1.0_dp))
    integer, parameter :: n = 36
    type(rng_t) :: generator
    type(fortnum_status_t) :: info
    real(dp) :: x(n, 2), y(n), errors(3, 3, 1)
    integer :: class(n), device(n), discharge(n), k
    type(hierarchy_level_t) :: levels(2)

    call rng_seed(generator, 20270101_int64, info)
    do k = 1, n
        device(k) = 1 + (k - 1)/6; class(k) = 1 + (device(k) - 1)/3; discharge(k) = (k + 1)/2
        if (k > 24) discharge(k) = (k + 2)/3 + 100
        x(k, :) = [normal() + 0.5_dp*device(k), normal()]
    end do
    do k = 1, n
        y(k) = 1 + 0.7_dp*x(k, 1) - 0.4_dp*x(k, 2) + 0.2_dp*sin(3.0_dp*device(k)) &
            + 0.1_dp*sin(5.0_dp*discharge(k)) + 0.1_dp*normal()
    end do
    levels(1) = hierarchy_level_t(class); levels(2) = hierarchy_level_t(device, .true.)
    errors(:, :, 1) = reshape([0.04_dp, 0.0_dp, -0.03_dp, 0.0_dp, 0.0_dp, 0.0_dp, -0.03_dp, 0.0_dp, 0.05_dp], [3, 3])
    call written_out()
    call identities(.false.)
    call identities(.true.)
    call quadrature()
    call far_tail()
    call restricted()
    call attenuation()
    call new_device()
    call mean_of_rows()
    call two_samplers(.false.)
    call two_samplers(.true.)
    call chains()
    call refused()
    if (failed) error stop 1

contains

    subroutine check(name, error, limit)
        character(*), intent(in) :: name
        real(dp), intent(in) :: error, limit
        print '(a52, 2es10.2)', name, error, limit
        failed = failed .or. .not. error < limit
    end subroutine check

    real(dp) function normal()
        call rng_normal(generator, normal)
    end function normal

    real(dp) function half_t(s, scale)
        ! ln density of ln s, 3 degrees of freedom: 4/(sqrt(3) pi) (1 + r^2/3)^-2
        real(dp), intent(in) :: s, scale
        half_t = log(4/(sqrt(3.0_dp)*acos(-1.0_dp)*scale)) - 2*log(1 + (s/scale)**2/3) + log(s)
    end function half_t

    real(dp) function density_of(v, r) result(f)
        ! ln of the normal density of r with the covariance v
        real(dp), intent(in) :: v(:, :), r(:)
        type(cholesky_factorization_t) :: chol
        real(dp) :: solved(size(r)), ln_det
        call chol%factorize(v, info)
        solved = r
        call chol%solve(solved, info); call chol%log_determinant(ln_det, info)
        f = -0.5_dp*(dot_product(r, solved) + ln_det + size(r)*ln_2pi)
    end function density_of

    subroutine written_out()
        ! All parameters except the standard deviations s in the covariance of the rows. The constraint
        ! b_2 + 2 b_3 = 0.5 leaves b = (0, 0.1, 0.2) + (u_1, (2 u_2, -u_2)/sqrt(5)) at equal
        ! prior width.
        type(scaling_posterior_t) :: fit
        type(scaling_prior_t) :: prior
        real(dp), parameter :: s(6) = [0.3_dp, 0.25_dp, 0.15_dp, 0.2_dp, 0.12_dp, 0.17_dp]
        real(dp) :: v(n, n), r(n, 3), f, g(6), reference
        integer :: i, j
        logical :: good
        call fit%setup(x, y, levels, discharge, reshape([1.0_dp, 2.0_dp], [1, 2]), [0.5_dp], prior, .false.)
        call check('written out: status', real(fit%status, dp), 0.5_dp)
        call check('written out: parameters', abs(fit%parameters - (6 + 2 + 2 + 18.0_dp)), 0.5_dp)
        r(:, 1) = 1
        do i = 1, n
            r(i, 2:) = x(i, :) - sum(x, 1, spread(device == device(i), 2, 2))/6
        end do
        associate (z => x - spread(sum(x, 1)/n, 1, n))
            do j = 1, n
                do i = 1, n
                    v(i, j) = prior%level**2 + prior%exponent**2*(2*z(i, 1) - z(i, 2))*(2*z(j, 1) - z(j, 2))/5
                    if (class(i) == class(j)) v(i, j) = v(i, j) + s(1)**2
                    if (device(i) == device(j)) v(i, j) = v(i, j) + sum(s(2:4)**2*r(i, :)*r(j, :))
                    if (discharge(i) == discharge(j)) v(i, j) = v(i, j) + s(6)**2
                    if (i == j) v(i, j) = v(i, j) + s(5)**2
                end do
            end do
            reference = density_of(v, y - 0.1_dp*z(:, 1) - 0.2_dp*z(:, 2))
        end associate
        do i = 1, 6
            reference = reference + half_t(s(i), 0.5_dp)
        end do
        call fit%marginal(log(s), f, g, good)
        call check('written out: ln density', abs(f - reference), 1e-9_dp)
    end subroutine written_out

    subroutine identities(student)
        ! Gradients against central differences, error h^2 |f'''|/6 + 1e-16 |f|/h. For normal errors the
        ! joint density at any point is the marginal one times the conditional normal density.
        logical, intent(in) :: student
        type(scaling_posterior_t) :: fit
        type(scaling_prior_t) :: prior
        type(cholesky_factorization_t) :: factor
        real(dp), parameter :: h = 1e-5_dp
        real(dp), allocatable :: theta(:), g(:), dummy(:), mean(:), difference(:), rest(:)
        real(dp) :: f, up, down, expected
        character(9) :: name
        integer :: i, pass, d
        logical :: good
        name = merge('student: ', 'normal:  ', student)
        do pass = 1, 2
            if (pass == 1) then
                call fit%setup(x, y, levels, discharge, x(:0, :), y(:0), prior, student)
            else
                call fit%setup(x, y, levels, discharge, x(:0, :), y(:0), prior, student, errors)
            end if
            theta = [(-1 + 0.3_dp*normal(), i=1, fit%scales), (0.5_dp*normal(), i=fit%scales + 1, fit%parameters)]
            if (student) theta(fit%scales) = 1
            g = theta; dummy = theta; difference = theta
            call fit%joint(theta, f, g)
            do i = 1, size(theta)
                theta(i) = theta(i) + h; call fit%joint(theta, up, dummy)
                theta(i) = theta(i) - 2*h; call fit%joint(theta, down, dummy)
                theta(i) = theta(i) + h; difference(i) = (up - down)/(2*h)
            end do
            call check(name//'gradient of the joint density', &
                maxval(abs(difference - g))/maxval(abs(g)), 1e-6_dp)
            if (student) cycle
            if (pass == 2) cycle
            associate (t => theta(:fit%scales), u => theta(fit%scales + 1:))
                dummy = t; difference = t; g = t
                call fit%marginal(t, expected, g, good, mean, factor)
                rest = matmul(transpose(factor%lower), u - mean)
                do i = 1, size(u)
                    expected = expected + log(factor%lower(i, i))
                end do
                expected = expected - 0.5_dp*(sum(rest**2) + size(u)*ln_2pi)
                call check(name//'joint = marginal x conditional', abs(f - expected), 1e-9_dp)
                do i = 1, size(t)
                    t(i) = t(i) + h; call fit%marginal(t, up, dummy, good)
                    t(i) = t(i) - 2*h; call fit%marginal(t, down, dummy, good)
                    t(i) = t(i) + h; difference(i) = (up - down)/(2*h)
                end do
            end associate
            call check(name//'gradient of the marginal density', &
                maxval(abs(difference - g))/maxval(abs(g)), 1e-6_dp)
        end do
        if (.not. student) return
        ! Many degrees of freedom nu: normal errors plus a term a/nu, removed with two values. Rounding of
        ! ln Gamma(nu/2) leaves 24 discharges times 1e-16 times 7e7.
        call fit%setup(x, y, levels, discharge, x(:0, :), y(:0), prior, .true.)
        d = fit%scales; up = 0
        do i = 6, 7
            theta(d) = log(10.0_dp**i - 1); g = theta
            call fit%joint(theta, f, g)
            up = up + merge(10, -1, i == 7)*(f + 0.5_dp*((theta(d) - 2)**2 + ln_2pi))/9
        end do
        call fit%setup(x, y, levels, discharge, x(:0, :), y(:0), prior, .false.)
        g = g(2:)
        call fit%joint([theta(:d - 1), theta(d + 1:)], f, g)
        call check('student: limit of normal errors', abs(f - up), 1e-5_dp)
    end subroutine identities

    subroutine quadrature()
        ! A mean m ~ N(0, 25) and the scatter s of 12 values: the integral over m is known, that over
        ! ln s is done by the trapezoidal rule, which converges exponentially
        integer, parameter :: points = 4000, values = 12
        type(scaling_posterior_t) :: fit
        type(scaling_prior_t) :: prior
        real(dp) :: none(values, 0), t, s2, v, f(-points:points), m(-points:points), total, mean_s, mean_m, data(values)
        real(dp) :: predicted, deviation
        real(dp), allocatable :: mean(:), variance(:)
        integer :: i
        type(hierarchy_level_t) :: no_level(0)
        data = y(:values)
        do i = -points, points
            t = i*12.0_dp/points; s2 = exp(2*t); v = 1/(values/s2 + 1/25.0_dp)
            m(i) = v*sum(data)/s2
            f(i) = half_t(exp(t), 0.5_dp) - 0.5_dp*(sum(data**2)/s2 - m(i)**2/v &
                + values*(log(s2) + ln_2pi) + log(25/v))
        end do
        total = sum(exp(f))*12/points
        mean_s = sum(exp(f)*[(exp(i*12.0_dp/points), i=-points, points)])*12/points/total
        mean_m = sum(exp(f)*m)*12/points/total
        call fit%setup(none, data, no_level, [integer ::], none(:0, :), y(:0), prior, .false.)
        call fit%approximate(4000, 5_int64)
        call check('quadrature: status', real(fit%status, dp), 0.5_dp)
        call check('quadrature: ln evidence over its error', &
            abs(fit%log_evidence - log(total))/fit%log_evidence_error, 4.0_dp)
        call check('quadrature: error of ln evidence', fit%log_evidence_error, 0.02_dp)
        call spread_of(exp(fit%theta(1, :)), predicted, deviation)
        call check('quadrature: mean scatter', abs(predicted - mean_s), 4*deviation/sqrt(2000.0_dp))
        call spread_of(5*fit%theta(2, :), predicted, deviation)
        call check('quadrature: mean', abs(predicted - mean_m), 4*deviation/sqrt(2000.0_dp))
        call fit%sample(sampling_t(seed=3))
        call check('quadrature: sampler, status', real(fit%status, dp), 0.5_dp)
        call spread_of(exp(fit%theta(1, :)), predicted, deviation)
        call check('quadrature: sampler, mean scatter', abs(predicted - mean_s), &
            4*deviation/sqrt(fit%bulk(1)))
        call fit%predict([real(dp) ::], [integer ::], 0, 1_int64, mean, variance)
        call spread_of(mean, predicted, deviation)
        call check('quadrature: sampler, mean', abs(predicted - mean_m), 4*deviation/sqrt(fit%bulk(2)))
    end subroutine quadrature

    subroutine far_tail()
        ! Six rows of two devices leave level and slope between the devices to their priors. Of many draws some have
        ! standard deviations for which the matrix has no factor in double precision. Reference: trapezoidal rule
        integer, parameter :: rows = 6, points = 48
        type(scaling_posterior_t) :: fit
        type(scaling_prior_t) :: prior
        type(hierarchy_level_t) :: device(1)
        real(dp) :: inputs(rows, 1), values(rows), t(3), f, g(3), sum_f, low, high
        integer :: i, j, k
        logical :: good
        inputs(:, 1) = [0.0_dp, 0.3_dp, 0.7_dp, 1.0_dp, 1.4_dp, 1.9_dp]
        values = [0.1_dp, 0.35_dp, 0.6_dp, 1.3_dp, 1.5_dp, 2.1_dp]
        device(1)%at = [1, 1, 1, 2, 2, 2]; device(1)%slopes = .true.; device(1)%only = [1]
        call fit%setup(inputs, values, device, [integer ::], inputs(:0, :), values(:0), prior, .false.)
        low = -12; high = 6; sum_f = 0
        do i = 0, points
            do j = 0, points
                do k = 0, points
                    t = low + (high - low)*[i, j, k]/points
                    call fit%marginal(t, f, g, good)
                    if (good) sum_f = sum_f + exp(f)
                end do
            end do
        end do
        sum_f = log(sum_f*((high - low)/points)**3)
        call fit%approximate(200000, 1_int64)
        call check('far tail: status', real(fit%status, dp), 0.5_dp)
        call check('far tail: ln evidence over its error', abs(fit%log_evidence - sum_f)/fit%log_evidence_error, 4.0_dp)
    end subroutine far_tail

    subroutine spread_of(v, mean, deviation)
        real(dp), intent(in) :: v(:)
        real(dp), intent(out) :: mean, deviation
        mean = sum(v)/size(v); deviation = sqrt(sum((v - mean)**2)/(size(v) - 1))
    end subroutine spread_of

    subroutine restricted()
        ! Wide priors: the density per ln s is then the restricted likelihood times a constant times s, so
        ! its gradient is 1 at the fit of milca_scaling_law, and the mean of b is the same
        type(scaling_law_t) :: law
        type(scaling_posterior_t) :: fit
        type(scaling_prior_t) :: prior
        real(dp) :: value(n), f, g(4)
        real(dp), allocatable :: mean(:)
        logical :: good
        integer :: i
        value = y
        do i = 1, n
            value(i) = y(i) + (0.5_dp*x(i, 1) + x(i, 2))*cos(2.0_dp*device(i))
        end do
        call law%fit(x, value, device, x(:0, :), y(:0))
        prior%level = 1e4_dp; prior%exponent = 1e4_dp; prior%group = 1e6_dp; prior%slope = 1e6_dp
        prior%row = 1e6_dp
        call fit%setup(x, value, levels(2:), [integer ::], x(:0, :), y(:0), prior, .false.)
        call fit%marginal(log([law%sigma_device, law%sigma_row]), f, g, good, mean)
        call check('restricted likelihood: scatter found', 0.05_dp/minval(law%sigma_device), 1.0_dp)
        call check('restricted likelihood: gradient', maxval(abs(g - 1)), 1e-4_dp)
        call check('restricted likelihood: exponents', &
            maxval(abs(fit%center + matmul(fit%map, mean(:3)) - law%b)), 1e-6_dp)
    end subroutine restricted

    subroutine attenuation()
        ! y = 2 - 0.6 x + 0.1 noise with x of variance 1, measured with the errors u of x (variance
        ! 0.25) and -u + w of y, as tau = W/P. A plain fit gives (-0.6 - 0.25)/1.25 = -0.68.
        integer, parameter :: rows = 4000
        type(scaling_posterior_t) :: fit
        type(scaling_prior_t) :: prior
        real(dp) :: a(rows, 1), b(rows), u, w, true, slope, plain, deviation, s(2, 2, 1)
        type(hierarchy_level_t) :: no_level(0)
        integer :: i
        do i = 1, rows
            true = normal(); u = 0.5_dp*normal(); w = 0.2_dp*normal()
            a(i, 1) = true + u; b(i) = 2 - 0.6_dp*true + 0.1_dp*normal() + w - u
        end do
        s(:, :, 1) = reshape([0.25_dp, -0.25_dp, -0.25_dp, 0.29_dp], [2, 2])
        slope = sum((a(:, 1) - sum(a)/rows)*(b - sum(b)/rows))/sum((a(:, 1) - sum(a)/rows)**2)
        call fit%setup(a, b, no_level, [integer ::], a(:0, :), b(:0), prior, .false.)
        call fit%approximate(1000, 1_int64)
        associate (e => fit%coefficients())
            call spread_of(e(2, :), plain, deviation)
        end associate
        call check('errors of x: plain fit', abs(plain - slope), 4*deviation/sqrt(500.0_dp))
        call check('errors of x: known bias', abs(plain + 0.68_dp), 4*deviation)
        call fit%setup(a, b, no_level, [integer ::], a(:0, :), b(:0), prior, .false., s)
        call fit%approximate(1000, 1_int64)
        call check('errors of x: status', real(fit%status, dp), 0.5_dp)
        associate (e => fit%coefficients())
            call spread_of(e(2, :), plain, deviation)
        end associate
        call check('errors of x: exponent', abs(plain + 0.6_dp), 4*deviation)
        call check('errors of x: shift resolved', 8*deviation, 0.08_dp)
        call spread_of(exp(fit%theta(1, :)), plain, deviation)
        call check('errors of x: scatter', abs(plain - 0.1_dp), 4*deviation)
    end subroutine attenuation

    subroutine new_device()
        ! The draws without the last three devices, weighted with their rows, against a fit to all rows
        type(scaling_posterior_t) :: old, all, new
        type(scaling_prior_t) :: prior
        type(hierarchy_level_t) :: part(1)
        real(dp), allocatable :: weight(:), b(:, :), c(:, :), mean(:), variance(:), theta(:, :)
        real(dp) :: khat, value, deviation, size_of, y_new
        integer :: i, k, first
        logical :: good
        first = 18
        part(1) = hierarchy_level_t(device(:first))
        call old%setup(x(:first, :), y(:first), part, [integer ::], x(:0, :), y(:0), prior, .false.)
        call old%approximate(8000, 11_int64)
        part(1) = hierarchy_level_t(device)
        call all%setup(x, y, part, [integer ::], x(:0, :), y(:0), prior, .false., mean=old%mean)
        call all%approximate(8000, 12_int64)
        part(1) = hierarchy_level_t(device(first + 1:) - 3)
        call new%setup(x(first + 1:, :), y(first + 1:), part, [integer ::], x(:0, :), y(:0), prior, &
            .false., mean=old%mean)
        call old%update(new, weight, khat, good)
        call check('new device: weights found', merge(0.0_dp, 1.0_dp, good), 0.5_dp)
        call check('new device: tail of the weights', khat, 0.7_dp)
        call check('new device: density of its rows', weights_error(old, weight, x(first + 1:, :), y(first + 1:), &
            device(first + 1:)), 1e-9_dp)
        b = old%coefficients(); c = all%coefficients(); size_of = 1/sum(weight**2)
        do i = 1, 3
            call spread_of(c(i, :), value, deviation)
            call check('new device: coefficient', abs(sum(weight*b(i, :)) - value), &
                4*deviation*sqrt(1/size_of + 1/4000.0_dp))
        end do
        call spread_of(c(1, :), value, deviation)
        call check('new device: weights matter', &
            10*abs(sum(weight*b(1, :)) - value)/abs(sum(b(1, :))/size(b, 2) - value), 1.0_dp)
        ! The distribution of a new device against draws of its level
        call all%predict(x(1, :), [0], 0, 1_int64, mean, variance)
        allocate (theta, source=all%theta); k = 0; y_new = mixture_quantile(mean, variance, 0.9_dp)
        do i = 1, size(mean)
            value = dot_product([1.0_dp, x(1, :) - all%mean], c(:, i)) + exp(theta(1, i))*normal()
            if (value < y_new) k = k + 1
        end do
        call check('new device: 90 % quantile', abs(k/real(size(mean), dp) - 0.9_dp), &
            4*sqrt(0.09_dp/size(mean)))
    end subroutine new_device

    subroutine mean_of_rows()
        ! Scatter of the mean of 12 rows of 3 discharges, 0.1 per row and 0.2 per discharge:
        ! 0.01/12 + 0.04/3, for Student errors with nu = 9 times the mean nu/(nu - 2) of the weights
        type(scaling_posterior_t) :: fit
        real(dp), allocatable :: mean(:), with(:), without(:)
        real(dp) :: value, deviation
        integer :: i
        logical :: student
        do i = 1, 2
            student = i == 2
            call fit%setup(x, y, levels(2:), discharge, x(:0, :), y(:0), scaling_prior_t(), student)
            if (allocated(fit%theta)) deallocate (fit%theta)
            allocate (fit%theta(fit%parameters, 20000), source=0.0_dp)
            fit%theta(fit%scale_index(0, 1), :) = log(0.1_dp); fit%theta(fit%scale_index(0, 2), :) = log(0.2_dp)
            if (student) fit%theta(fit%scale_index(0, 3), :) = log(8.0_dp)
            call fit%predict(x(1, :), [0], 0, 1_int64, mean, without)
            deallocate (mean)
            call fit%predict(x(1, :), [0], 12, 1_int64, mean, with, 3)
            call spread_of(with - without, value, deviation)
            deallocate (mean, with, without)
            call check(trim(merge('Student', 'normal ', student))//': variance of a mean of rows', &
                abs(value/(0.01_dp/12 + 0.04_dp/3) - merge(9.0_dp/7, 1.0_dp, student)), &
                merge(4*deviation/sqrt(20000.0_dp)/(0.01_dp/12 + 0.04_dp/3), 1e-10_dp, student))
        end do
    end subroutine mean_of_rows

    real(dp) function weights_error(old, weight, x_new, y_new, group) result(error)
        ! Ratios of the weights of the first draws against the normal density of the new rows with the
        ! covariance written out. Weights above the median can be smoothed and are not compared.
        type(scaling_posterior_t), intent(in) :: old
        real(dp), intent(in) :: weight(:), x_new(:, :), y_new(:)
        integer, intent(in) :: group(:)
        real(dp) :: v(size(y_new), size(y_new)), r(size(y_new)), b(3, size(weight)), difference, low, high
        integer :: k, i, j
        b = old%coefficients(); low = huge(low); high = -huge(high)
        do k = 1, 400
            if (count(weight < weight(k)) > size(weight)/2 .or. weight(k) < 1e-200_dp) cycle
            do j = 1, size(r)
                do i = 1, size(r)
                    v(i, j) = merge(exp(2*old%theta(1, k)), 0.0_dp, group(i) == group(j)) &
                        + merge(exp(2*old%theta(2, k)), 0.0_dp, i == j)
                end do
                r(j) = y_new(j) - b(1, k) - dot_product(x_new(j, :) - old%mean, b(2:, k))
            end do
            difference = log(weight(k)) - density_of(v, r)
            low = min(low, difference); high = max(high, difference)
        end do
        error = high - low
    end function weights_error

    subroutine two_samplers(student)
        ! All parameters sampled, or only the standard deviations and the others drawn from their normal
        ! distribution. For Student errors the latter at weights of the discharges that are drawn as well
        logical, intent(in) :: student
        type(scaling_posterior_t) :: fit(2)
        type(scaling_prior_t) :: prior
        real(dp) :: mean(2), deviation(2), worst, bulk, tail, independent
        character(:), allocatable :: name
        integer :: i, k
        name = merge('two samplers, Student: ', 'two samplers:          ', student)
        ! About 2.6 degrees of freedom, far from normal errors
        if (student) prior%student = [0.5_dp, 0.5_dp]
        do i = 1, 2
            call fit(i)%setup(x, y, levels, discharge, x(:0, :), y(:0), prior, student)
            call fit(i)%sample(sampling_t(draws=merge(4000, 2000, student), seed=int(20 + i, int64), &
                accept=0.99_dp, explicit=i == 1))
            if (student) print '(a, 3f10.4, 2i8)', name, maxval(fit(i)%rhat), minval(fit(i)%bulk), minval(fit(i)%tail), &
                fit(i)%divergent, fit(i)%evaluations
            call check(name//'status', real(fit(i)%status, dp), 0.5_dp)
        end do
        worst = 0
        do k = 1, fit(1)%parameters
            do i = 1, 2
                call spread_of(fit(i)%theta(k, :), mean(i), deviation(i))
                call effective_size(reshape(fit(i)%theta(k, :), [size(fit(i)%theta, 2)/4, 4]), bulk, tail, independent)
                deviation(i) = deviation(i)/sqrt(independent)
            end do
            worst = max(worst, abs(mean(1) - mean(2))/norm2(deviation))
        end do
        ! Largest of 28 normal numbers, exceeded in 1 of 1000 runs
        call check(name//'difference/error', worst, 4.1_dp)
    end subroutine two_samplers

    subroutine chains()
        ! Autoregressive samples of correlation r hold n (1 - r)/(1 + r) independent ones
        integer, parameter :: draws = 20000
        real(dp) :: v(draws, 4), r, bulk, tail
        integer :: i, j
        r = 0.6_dp
        do j = 1, 4
            v(1, j) = normal()
            do i = 2, draws
                v(i, j) = r*v(i - 1, j) + sqrt(1 - r**2)*normal()
            end do
        end do
        call effective_size(v, bulk, tail)
        call check('chains: effective size', abs(bulk*(1 + r)/(1 - r)/(4*draws) - 1), 0.1_dp)
        call check('chains: R-hat of equal chains', split_rhat(v) - 1, 1e-3_dp)
        ! One chain displaced by one deviation: between variance 1/4 + 1/28
        v(:, 1) = v(:, 1) + 1
        call check('chains: R-hat of a displaced chain', 1.05_dp/split_rhat(v), 1.0_dp)
        v(:, 1) = (v(:, 1) - 1)*3
        call check('chains: R-hat of a wider chain', 1.05_dp/split_rhat(v), 1.0_dp)
        call check('mixture: density', abs(mixture_log_density([0.0_dp, 2.0_dp], [1.0_dp, 4.0_dp], 1.0_dp) &
            - log(0.5_dp*(0.24197072451914337_dp + 0.17603266338214976_dp))), 1e-14_dp)
        call check('mixture: quantile', &
            abs(mixture_quantile([1.0_dp, 1.0_dp], [4.0_dp, 4.0_dp], 0.975_dp) - 4.919927969080108_dp), 1e-12_dp)
        call check('mixture: distribution', abs(mixture_cdf([0.0_dp], [1.0_dp], 1.0_dp) - 0.8413447460685429_dp), &
            1e-14_dp)
    end subroutine chains

    subroutine refused()
        ! A constraint given twice and a table of another length
        type(scaling_posterior_t) :: fit
        type(scaling_prior_t) :: prior
        call fit%setup(x, y, levels, discharge, reshape([1, 2, 2, 4]*1.0_dp, [2, 2]), [1.0_dp, 2.0_dp], prior, .false.)
        call check('dependent constraint refused', real(abs(fit%status - POSTERIOR_INVALID), dp), 0.5_dp)
        call fit%setup(x, y(2:), levels, discharge, x(:0, :), y(:0), prior, .false.)
        call check('short table refused', real(abs(fit%status - POSTERIOR_INVALID), dp), 0.5_dp)
    end subroutine refused
end program test_scaling_posterior
