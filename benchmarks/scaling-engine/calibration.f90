!! Simulation-based calibration (Talts et al. 2018, arXiv:1804.06788) of milca_scaling_posterior:
!! parameters are drawn from the prior and data from the model, written out here row by row. The rank of
!! the true value among the draws of its posterior is then uniform, and intervals for a new device
!! cover as often as stated, if density, sampler and prediction are right.
!!
!! Usage: calibration CASES {normal|student|errors} SEED ROWS, ROWS: an even number of rows per device
program calibration
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use fortnum_rng, only: rng_t, rng_seed, rng_normal, rng_uniform
    use fortnum_status, only: fortnum_status_t
    use milca_posterior_checks, only: mixture_cdf
    use milca_scaling_posterior, only: scaling_posterior_t, hierarchy_level_t, scaling_prior_t, sampling_t, &
        POSTERIOR_OK
    implicit none
    integer, parameter :: devices = 12, bins = 20, tested = 9
    character(18), parameter :: names(tested + 1) = [character(18) :: 'value', 'exponent 1', 'exponent 2', &
        's class', 's device', 's exponent 1', 's exponent 2', 's rows', 's discharges', 'new device']
    type(scaling_posterior_t) :: fit
    type(scaling_prior_t) :: prior
    type(hierarchy_level_t) :: level(2)
    type(rng_t) :: generator
    type(fortnum_status_t) :: info
    character(32) :: argument, kind
    real(dp) :: b(3), s(6), u_class(3), u(devices, 3), centre(2), weight, shift, truth(tested), new(2)
    real(dp) :: covariance(3, 3, 1), nu, target, position
    real(dp), allocatable :: mean(:), variance(:), drawn(:, :), coefficient(:, :)
    integer :: cases, r, k, g, histogram(bins, tested + 1), covered(2, tested + 1), failed, sampled, i, seed, per, n
    real(dp), allocatable :: x(:, :), y(:), observed(:, :)
    integer, allocatable :: discharge(:)
    call get_command_argument(1, argument); read (argument, *) cases
    call get_command_argument(2, kind)
    call get_command_argument(3, argument); read (argument, *) seed
    call get_command_argument(4, argument); read (argument, *) per
    n = devices*per; allocate (x(n, 2), y(n), observed(n, 2), discharge(n))
    call rng_seed(generator, int(seed, int64), info)
    histogram = 0; covered = 0; failed = 0; sampled = 0
    ! Small means keep the prior of the exponents from producing values no fit could miss
    prior%level = 1; prior%exponent = 1
    allocate (level(1)%at(n), level(2)%at(n)); level(2)%slopes = .true.
    do k = 1, n
        g = (k - 1)/per + 1; level(2)%at(k) = g; level(1)%at(k) = (g - 1)/4 + 1; discharge(k) = (k + 1)/2
    end do
    covariance(:, :, 1) = reshape([0.09_dp, 0.0_dp, -0.09_dp, 0.0_dp, 0.0_dp, 0.0_dp, -0.09_dp, 0.0_dp, 0.1_dp], [3, 3])
    do r = 1, cases
        do g = 1, devices
            centre = [normal(), 0.5_dp*normal()]
            do k = (g - 1)*per + 1, g*per
                x(k, :) = centre + [0.8_dp*normal(), 0.5_dp*normal()]
            end do
        end do
        b = [normal(), normal(), normal()]
        do k = 1, 6
            s(k) = 0.5_dp*half_t()
        end do
        do k = 1, 3
            u_class(k) = s(1)*normal()
        end do
        do g = 1, devices
            u(g, :) = [s(2)*normal(), s(3)*normal(), s(4)*normal()]
        end do
        nu = 1 + exp(2 + normal()); observed = x
        ! b_1 of the fit is the value at the mean of the inputs it sees
        do k = 1, n
            if (modulo(k, 2) == 1) then
                weight = 1; if (kind == 'student') weight = sqrt(nu/chi_squared(nu))
                shift = s(6)*normal()
            end if
            g = level(2)%at(k); i = (g - 1)*per
            if (kind == 'errors') then
                observed(k, 1) = x(k, 1) + 0.3_dp*normal()
            end if
            y(k) = b(1) + dot_product(b(2:), x(k, :)) + u_class(level(1)%at(k)) + u(g, 1) &
                + dot_product(u(g, 2:), x(k, :) - sum(x(i + 1:i + per, :), 1)/per) + weight*(shift + s(5)*normal())
            if (kind == 'errors') y(k) = y(k) - (observed(k, 1) - x(k, 1)) + 0.1_dp*normal()
        end do
        if (kind == 'errors') then
            call fit%setup(observed, y, level, discharge, x(:0, :), y(:0), prior, .false., covariance, mean=[0.0_dp, 0.0_dp])
        else
            call fit%setup(x, y, level, discharge, x(:0, :), y(:0), prior, kind == 'student', mean=[0.0_dp, 0.0_dp])
        end if
        if (kind /= 'student') call fit%approximate(4000, int(r, int64))
        if (fit%status /= POSTERIOR_OK .or. kind == 'student') then
            sampled = sampled + 1; call fit%sample(sampling_t(draws=merge(4000, 1000, kind == 'student'), seed=int(r, int64), accept=0.98_dp))
        end if
        if (fit%status /= POSTERIOR_OK) then
            failed = failed + 1; cycle
        end if
        truth = [b, s]; coefficient = fit%coefficients()
        allocate (drawn(size(coefficient, 2), tested))
        drawn(:, :3) = transpose(coefficient)
        drawn(:, 4:) = transpose(exp(fit%theta(:6, :)))
        do k = 1, tested
            call score(count(drawn(:, k) < truth(k))/real(size(drawn, 1), dp), k)
        end do
        new = [normal(), normal()]
        target = b(1) + dot_product(b(2:), new) + u_class(2) + s(2)*normal()
        call fit%predict(new, [2, 0], 0, 1_int64, mean, variance)
        position = mixture_cdf(mean, variance, target); call score(position, tested + 1)
        deallocate (drawn)
    end do
    print '(5(a, i0))', trim(kind)//': ', cases, ' cases of 12 devices with ', per, ' rows, ', sampled, &
        ' by the No-U-Turn sampler, ', failed, ' without a reliable result'
    print '(a, /, a)', '| Parameter | chi^2 of 20 bins (19 +- 6.2) | inside 68 % | inside 95 % |', '|---|---|---|---|'
    r = cases - failed
    do k = 1, tested + 1
        print '(a, f6.1, 2(a, f6.3, a, f5.3), a)', '| '//trim(names(k))//' | ', &
            sum((histogram(:, k) - r/real(bins, dp))**2)/(r/real(bins, dp)), ' | ', covered(1, k)/real(r, dp), ' +- ', &
            sqrt(0.6827_dp*0.3173_dp/r), ' | ', covered(2, k)/real(r, dp), ' +- ', sqrt(0.95_dp*0.05_dp/r), ' |'
    end do

contains

    subroutine score(position, k)
        real(dp), intent(in) :: position
        integer, intent(in) :: k
        integer :: bin
        bin = min(bins, 1 + int(bins*position)); histogram(bin, k) = histogram(bin, k) + 1
        covered(:, k) = covered(:, k) + merge(1, 0, abs(position - 0.5_dp) < [0.34135_dp, 0.475_dp])
    end subroutine score

    real(dp) function normal()
        call rng_normal(generator, normal)
    end function normal

    real(dp) function chi_squared(degrees) result(c)
        ! Gamma distribution of shape degrees/2 by rejection from the exponential one of equal mean
        real(dp), intent(in) :: degrees
        real(dp) :: a, w
        a = degrees/2
        if (a < 1) then
            ! Gamma(a) = Gamma(a + 1) U^(1/a)
            call rng_uniform(generator, w); c = gamma_above_one(a + 1)*max(w, tiny(w))**(1/a)*2; return
        end if
        c = 2*gamma_above_one(a)
    end function chi_squared

    real(dp) function gamma_above_one(a) result(c)
        real(dp), intent(in) :: a
        real(dp) :: v, w
        do
            call rng_uniform(generator, v); call rng_uniform(generator, w)
            c = -a*log(1 - v)
            ! Density ratio c^(a-1) exp(-c (1 - 1/a)), largest at c = a
            if (log(max(w, tiny(w))) < (a - 1)*(log(c/a) + 1 - c/a)) exit
        end do
    end function gamma_above_one

    real(dp) function half_t()
        half_t = abs(normal())/sqrt((normal()**2 + normal()**2 + normal()**2)/3)
    end function half_t
end program calibration
