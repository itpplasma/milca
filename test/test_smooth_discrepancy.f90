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
    call other_program()
    call all_levels()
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

    subroutine other_program()
        ! GaussianProcessRegressor of scikit-learn 1.10.0 on twelve rows of four devices. Kernel 25 + s^2 k(x, y) + 0.01 for
        ! equal devices, alpha = 9e-4. Its variances of a new device less the 0.01 of the level
        integer, parameter :: rows = 12
        real(dp), parameter :: size_of(2) = [0.3_dp, 0.1_dp], at(2, 3) = reshape([-1.4_dp, 0.2_dp, 0.3_dp, -0.1_dp, &
            4.0_dp, 0.5_dp], [2, 3])
        real(dp), parameter :: likelihood(2) = [-25.2723425464_dp, -76.9323317559_dp]
        real(dp), parameter :: means(3, 2) = reshape([-0.017075338091_dp, -0.000659712295_dp, -0.018119335204_dp, &
            0.037490978159_dp, 0.006648352609_dp, 0.090341691380_dp], [3, 2])
        real(dp), parameter :: variances(3, 2) = reshape([0.003754794582_dp, 0.003769846678_dp, 0.080134658067_dp, &
            0.002985624006_dp, 0.002978970488_dp, 0.011984254701_dp], [3, 2])
        type(smooth_discrepancy_t) :: few
        type(scaling_posterior_t) :: fit
        type(scaling_prior_t) :: prior
        type(hierarchy_level_t) :: level(1)
        type(cholesky_factorization_t) :: precision
        real(dp) :: points(rows, 2), values(rows), f(2), g(2), error(2)
        real(dp), allocatable :: m(:), row(:), part(:), given(:, :), zero(:)
        integer :: i, j
        logical :: good
        do i = 1, rows
            points(i, :) = [0.5_dp*i - 3.25_dp, 0.1_dp*mod(7*i, 11) - 0.5_dp]; values(i) = 0.05_dp*mod(5*i, 13) - 0.3_dp
        end do
        level(1)%at = [(1 + mod(i, 4), i = 1, rows)]
        call few%setup(points, length, 1e-14_dp, rows)
        allocate (given(rows, size(few%points, 2)), part(size(few%points, 2))); error = 0
        do i = 1, rows
            call few%features(points(i, :), given(i, :), rest)
        end do
        zero = spread(0.0_dp, 1, size(given, 2))
        do j = 1, 2
            prior%widths = spread(size_of(j), 1, size(given, 2))
            call fit%setup(given, values, level, [integer ::], given(:0, :), values(:0), prior, .false., mean=zero)
            call fit%marginal(log([0.1_dp, 0.03_dp]), f(j), g, good, m, precision)
            do i = 1, 3
                deallocate (part); allocate (part(size(given, 2)))
                call few%features(at(:, i), part, rest)
                row = [fit%map(1, 1), size_of(j)*part, spread(0.0_dp, 1, size(m) - size(part) - 1)]; part = row
                call precision%solve(part, info)
                ! The variance that the features leave is part of the process
                error = max(error, abs([dot_product(row, m) - means(i, j), &
                    dot_product(row, part) + size_of(j)**2*rest - variances(i, j)]))
            end do
        end do
        ! Both densities hold the same prior of the standard deviations
        call check('marginal likelihood against scikit-learn', abs(f(1) - f(2) - likelihood(1) + likelihood(2)), 1e-8_dp)
        call check('mean against scikit-learn', error(1), 1e-9_dp)
        call check('variance against scikit-learn', error(2), 1e-9_dp)
    end subroutine other_program

    subroutine all_levels()
        ! 240 rows of six devices in two classes, with two exponents that differ between devices, one common exponent and
        ! discharges of one to five rows. Reference: multivariate_normal of SciPy 1.18.1 with the covariance of all rows,
        !   25 + 1.5^2 x1 x1' + 0.3^2 k(x, x') + 0.3^2 (same class) + 0.05^2 (same row)
        !   + (same device) (0.1^2 + 0.2^2 c1 c1' + 0.15^2 c2 c2' + 0.07^2 (same discharge)),  c = x - mean of the device
        integer, parameter :: rows = 240
        real(dp), parameter :: reference = 286.7640781407_dp, scales(6) = [0.3_dp, 0.1_dp, 0.2_dp, 0.15_dp, 0.05_dp, 0.07_dp]
        real(dp), parameter :: step = 1e-2_dp
        type(smooth_discrepancy_t) :: all
        type(scaling_posterior_t) :: fit
        type(scaling_prior_t) :: prior
        type(hierarchy_level_t) :: level(2)
        real(dp) :: points(rows, 2), values(rows), f, g(6), up(4), other(6), t(6), expected
        real(dp), allocatable :: design(:, :), zero(:)
        integer :: i, j, part(rows)
        logical :: good
        part = [(1 + mod(i, 6), i=1, rows)]
        do i = 1, rows
            points(i, :) = [sin(0.7_dp*i) + 0.5_dp*part(i), cos(1.3_dp*i)]
            values(i) = 0.3_dp*sin(2.1_dp*i) + 0.1_dp*part(i) + 0.2_dp*points(i, 1)
        end do
        call all%setup(points, length, 1e-13_dp, rows)
        allocate (design(rows, 2 + size(all%points, 2)))
        do i = 1, rows
            design(i, :2) = points(i, :); call all%features(points(i, :), design(i, 3:), rest)
        end do
        level(1)%at = 1 + mod(part, 2); level(2)%at = part; level(2)%slopes = .true.; level(2)%only = [1, 2]
        prior%widths = [1.5_dp, 0.0_dp, spread(0.3_dp, 1, size(design, 2) - 2)]
        zero = spread(0.0_dp, 1, size(design, 2))
        call fit%setup(design, values, level, int(sqrt(real([(i, i=1, rows)], dp))), design(:0, :), values(:0), prior, .false., &
            mean=zero)
        t = log(scales)
        call fit%marginal(t, f, g, good)
        ! Half-t density with 3 degrees of freedom of the standard deviations, times the standard deviation for its ln
        expected = reference + sum(t + log(4/(sqrt(3.0_dp)*acos(-1.0_dp)*0.5_dp)) - 2*log(1 + (scales/0.5_dp)**2/3))
        call check('240 rows, all levels: marginal likelihood', abs(f - expected), 1e-8_dp)
        do i = 1, 6
            do j = 1, 4
                other = t; other(i) = other(i) + step*merge(j - 3, j - 2, j < 3)
                call fit%marginal(other, up(j), g, good)
            end do
            call fit%marginal(t, f, g, good)
            up(1) = (8*(up(3) - up(2)) - (up(4) - up(1)))/(12*step)
            worst = merge(0.0_dp, worst, i == 1); worst = max(worst, abs(up(1) - g(i)))
        end do
        call check('240 rows, all levels: gradient', worst, 1e-4_dp)
    end subroutine all_levels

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
