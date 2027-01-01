program test_smooth_discrepancy
    !! Discrepancy of a calculation (docs/scaling-laws.md#calculated-mean-with-a-discrepancy): the features
    !! against the kernel, the posterior against Gaussian process regression with the full covariance matrix
    !! of all rows, and a known bias of a calculation found again.
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use fortnum_cholesky, only: cholesky_factorization_t
    use fortnum_rng, only: rng_t, rng_seed, rng_normal, rng_uniform
    use fortnum_status, only: fortnum_status_t
    use milca_posterior_checks, only: mixture_quantile
    use milca_scaling_posterior, only: scaling_posterior_t, hierarchy_level_t, scaling_prior_t, POSTERIOR_OK
    use milca_smooth_discrepancy, only: smooth_discrepancy_t
    implicit none
    integer, parameter :: n = 120, devices = 8
    real(dp), parameter :: length(2) = [1.0_dp, 1.5_dp], amplitude = 0.3_dp
    type(rng_t) :: generator
    type(fortnum_status_t) :: info
    type(smooth_discrepancy_t) :: process
    real(dp) :: x(n, 2), y(n), u(devices), worst, rest
    real(dp), allocatable :: phi(:, :), one(:)
    integer :: device(n), k, failures = 0
    call rng_seed(generator, 20270101_int64, info)
    do k = 1, devices
        u(k) = 0.1_dp*normal()
    end do
    do k = 1, n
        device(k) = 1 + mod(k - 1, devices)
        x(k, :) = [-2 + 4*(device(k) - 0.5_dp)/devices + 0.3_dp*normal(), 0.8_dp*normal()]
        ! The calculation is zero, the truth a smooth bias, a level per device and scatter
        y(k) = bias(x(k, :)) + u(device(k)) + 0.03_dp*normal()
    end do
    call process%setup(x, length, 1e-10_dp, n)
    allocate (phi(n, size(process%points, 2)), one(size(process%points, 2)))
    worst = 0
    do k = 1, n
        call process%features(x(k, :), phi(k, :), rest); worst = max(worst, rest)
    end do
    call check('fewer features than rows', real(size(one), dp)/n, 0.8_dp)
    call check('variance left at the data', worst, 1.1e-10_dp)
    worst = 0
    do k = 1, n
        worst = max(worst, maxval(abs(matmul(phi, phi(k, :)) - kernel(x(k, :)))))
    end do
    ! |k - phi phi'| is at most the variance left
    call check('features give the kernel', worst, 1.1e-10_dp)
    call process%features([30.0_dp, 0.0_dp], one, rest)
    call check('far away: features and lost variance', maxval(abs(one)) + 1 - rest, 1e-15_dp)
    call regression()
    call recovery()
    if (failures > 0) error stop 1
contains
    subroutine check(name, error, limit)
        character(*), intent(in) :: name
        real(dp), intent(in) :: error, limit
        print '(a52, 2es10.2)', name, error, limit
        if (.not. error <= limit) failures = failures + 1
    end subroutine check

    real(dp) function normal()
        call rng_normal(generator, normal)
    end function normal

    pure real(dp) function bias(x)
        real(dp), intent(in) :: x(2)
        bias = 0.25_dp*sin(1.2_dp*x(1)) + 0.1_dp*x(2)*exp(-x(1)**2/4)
    end function bias

    pure function kernel(p) result(k)
        real(dp), intent(in) :: p(2)
        real(dp) :: k(n)
        k = exp(-0.5_dp*((x(:, 1) - p(1))/length(1))**2 - 0.5_dp*((x(:, 2) - p(2))/length(2))**2)
    end function kernel

    subroutine fit_to(fit)
        type(scaling_posterior_t), intent(out) :: fit
        type(scaling_prior_t) :: prior
        type(hierarchy_level_t) :: level(1)
        level(1)%at = device
        prior%widths = spread(amplitude, 1, size(phi, 2))
        call fit%setup(phi, y, level, [integer ::], phi(:0, :), y(:0), prior, .false.)
    end subroutine fit_to

    subroutine regression()
        ! At fixed standard deviations: mean and variance at new points from the covariance of all rows. The
        ! level has the prior 0 +- 5 at the mean of the features
        type(scaling_posterior_t) :: fit
        type(cholesky_factorization_t) :: factor, precision
        real(dp) :: v(n, n), c(n), solved(n), p(2), f, g(2), reference(2), found(2), error(2), middle(size(phi, 2))
        real(dp), allocatable :: m(:), row(:), part(:)
        integer :: i, j
        logical :: good
        call fit_to(fit)
        call fit%marginal(log([0.1_dp, 0.03_dp]), f, g, good, m, precision)
        middle = sum(phi, 1)/n
        do j = 1, n
            v(:, j) = 25 + amplitude**2*matmul(phi - spread(middle, 1, n), phi(j, :) - middle)
            do i = 1, n
                if (device(i) == device(j)) v(i, j) = v(i, j) + 0.01_dp
            end do
            v(j, j) = v(j, j) + 9e-4_dp
        end do
        call factor%factorize(v, info); error = 0
        do i = 1, 5
            p = [-2.5_dp + i, 0.3_dp*i]
            call process%features(p, one, rest)
            c = 25 + amplitude**2*matmul(phi - spread(middle, 1, n), one - middle)
            solved = c; call factor%solve(solved, info)
            reference = [dot_product(solved, y), 25 + amplitude**2*sum((one - middle)**2) - dot_product(solved, c)]
            row = [fit%map(1, 1), one - middle]; row(2:) = row(2:)*amplitude
            row = [row, spread(0.0_dp, 1, size(m) - size(row))]; part = row
            call precision%solve(part, info)
            found = [dot_product(row, m), dot_product(row, part)]
            error = max(error, abs(found - reference))
        end do
        ! The covariance matrix has the condition number 25 n/9e-4 = 3e6
        call check('mean against regression with all rows', error(1), 1e-8_dp)
        call check('variance against regression with all rows', error(2), 1e-8_dp)
    end subroutine regression

    subroutine recovery()
        ! The bias of the calculation inside the data within its error, and no statement far away
        type(scaling_posterior_t) :: fit
        real(dp), allocatable :: mean(:), variance(:)
        real(dp) :: chi, low, high, p(2), largest
        integer :: i
        call fit_to(fit)
        call fit%approximate(2000, 1_int64)
        call check('recovery: status', real(abs(fit%status - POSTERIOR_OK), dp), 0.5_dp)
        chi = 0; largest = 0
        do i = 1, 8
            p = [-2 + 4*(i - 0.5_dp)/8, 0.0_dp]
            call process%features(p, one, rest)
            call fit%predict(one, [0], 0, 1_int64, mean, variance)
            ! Without the level of a new device
            variance = variance - exp(2*fit%theta(fit%scale_index(1, 1), :)) + 1e-12_dp
            low = mixture_quantile(mean, variance, 0.1587_dp); high = mixture_quantile(mean, variance, 0.8413_dp)
            chi = chi + ((bias(p) - mixture_quantile(mean, variance, 0.5_dp))/(0.5_dp*(high - low)))**2/8
            largest = max(largest, 0.5_dp*(high - low))
        end do
        ! The common level of eight devices shifts all points together: chi^2 with one degree, 99.9 %
        call check('recovery: bias over its error, mean square', chi, 10.8_dp)
        ! Errors below the bias of 0.25, or the check above would be empty
        call check('recovery: largest error', largest, 0.1_dp)
    end subroutine recovery
end program test_smooth_discrepancy
