program test_next_measurement
    ! Value of a measurement against the linear Gaussian estimate of the budget and against
    ! closed forms for an event, the strongly nonlinear case
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use fortnum_rng, only: rng_t, rng_seed, rng_normal
    use fortnum_status, only: fortnum_status_t
    use milca_model_budget, only: model_budget_t
    use milca_next_measurement, only: expected_after, price_of
    implicit none
    integer, parameter :: samples = 4000
    real(dp), parameter :: pi = acos(-1.0_dp)
    character(256) :: root
    logical :: failed = .false.
    real(dp) :: z(3, samples)
    type(rng_t) :: random
    type(fortnum_status_t) :: status
    integer :: i, k
    call get_command_argument(1, root)
    call rng_seed(random, 3_int64, status)
    do i = 1, samples
        do k = 1, 3
            call rng_normal(random, z(k, i))
        end do
    end do
    call linear()
    call event()
    call window()
    call price()
    if (failed) error stop 1
contains
    subroutine check(name, value, expected, tolerance)
        character(*), intent(in) :: name
        real(dp), intent(in) :: value, expected, tolerance
        logical :: ok
        ok = abs(value - expected) <= tolerance
        print '(a, 2es22.14, l2)', name, value, expected, ok
        failed = failed .or. .not. ok
    end subroutine check

    subroutine linear()
        ! y = 0.3 a + 0.1 b, m = 0.3 a + 0.2 c in another device with the common error a
        type(model_budget_t) :: b
        real(dp) :: power(5, 5), after, exact
        power = 0
        power(4, 1:2) = 1; power(5, [1, 3]) = 1
        call b%init(power, [0.3_dp, 0.1_dp, 0.2_dp, 0.0_dp, 0.0_dp])
        call b%measure(5, 0.05_dp)
        exact = sqrt(0.09_dp + 0.01_dp - 0.09_dp**2/(0.09_dp + 0.04_dp + 0.0025_dp))
        call check('budget', b%sigma(4), exact, 1.0e-14_dp)
        call expected_after(0.3_dp*z(1, :) + 0.1_dp*z(2, :), 0.3_dp*z(1, :), &
            hypot(0.2_dp, 0.05_dp), after)
        ! Five standard errors of a standard deviation from samples
        call check('linear', after, exact, 5*exact/sqrt(2.0_dp*samples))
    end subroutine linear

    subroutine event()
        ! y = 1 for a > 0, a measured with an error as large as its own: the expectation p of y
        ! after it has E p^2 = 1/4 + asin(1/2)/(2 pi) = 1/3, so E p(1 - p) = 1/6. Exactly known,
        ! nothing is left. A measurement of something else leaves 1/4.
        real(dp) :: after, y(samples), belief(samples)
        y = merge(1.0_dp, 0.0_dp, z(1, :) > 0)
        call expected_after(y, z(1, :), 1.0_dp, after, belief)
        call check('event', after**2, 1/6.0_dp, 5*0.25_dp/sqrt(real(samples, dp)))
        call check('belief', sum(belief**2)/samples, 1/3.0_dp, 5*0.5_dp/sqrt(real(samples, dp)))
        call expected_after(y, z(2, :), 1.0_dp, after)
        call check('unrelated', after**2, 0.25_dp, 0.01_dp)
        call expected_after(y, z(1, :), 0.01_dp, after)
        if (after**2 > 0.01_dp) call check('exact', after**2, 0.0_dp, 0.01_dp)
    end subroutine event

    subroutine window()
        ! y = 1 for |a| < 0.6744898, half of all cases: m does not correlate with y, and a
        ! linear estimate sees no gain. With a exactly known nothing is left.
        real(dp) :: after, y(samples)
        y = merge(1.0_dp, 0.0_dp, abs(z(1, :)) < 0.674489750196082_dp)
        call expected_after(y, z(1, :), 0.02_dp, after)
        call check('window', after**2, 0.0_dp, 0.02_dp)
        ! Too precise for the number of samples: nothing may be claimed to be learned
        call expected_after(y, 1.0e6_dp*z(1, :), 1.0e-6_dp, after)
        call check('unresolved', after**2, 0.25_dp, 1.0e-3_dp)
    end subroutine window

    subroutine price()
        ! 80 days of 650 EUR and 1 MEUR
        character(:), allocatable :: message
        real(dp) :: cost, months
        message = ''
        call price_of(trim(root)//'/knowledge', 'experiment days', cost, months, message)
        call check('price', cost, 1.052_dp, 1.0e-12_dp)
        call check('months', months, 18.0_dp, 0.0_dp)
        call price_of(trim(root)//'/knowledge', 'tea leaves', cost, months, message)
        if (message == '') call check('unknown evidence', 1.0_dp, 0.0_dp, 0.0_dp)
    end subroutine price
end program test_next_measurement
