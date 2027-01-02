!> Derivative of a time average from independent runs (milca_mean_derivative).
!! (1) AR(1) process x' = a x + noise: <x^2> = 1/(1 - a^2), d<x^2>/da = 2 a/(1 - a^2)^2. Over many ensembles the
!!     error of the slope over its stated standard error has mean 0 and the variance n/(n - 2) of Student's t
!!     with n degrees of freedom. Correlated samples and the curvature in a enter here.
!! (2) Lorenz equations at sigma = 10, r = 28, b = 8/3: d<z>/dr = 1.01 +- 0.04 (3 standard errors) by
!!     regression in Q. Wang, arXiv:1202.5229. Its tangent grows as exp(0.9 t).
!! (3) A cubic at five equidistant values: exact slope and the known weights (1, -8, 0, 8, -1)/12 of the derivative.
program test_mean_derivative
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_mean_derivative, only: mean_derivative
    implicit none
    logical :: bad = .false.
    integer :: m, seeds
    call random_seed(size=seeds)
    call random_seed(put=[(31 + 7*m, m=1, seeds)])
    call process()
    call lorenz()
    call cubic()
    call refusals()
    if (bad) error stop 'FAIL: derivative of the mean'
    print '(a)', 'All tests passed!'
contains
    subroutine process()
        integer, parameter :: ensembles = 400, steps = 4000, runs = 20
        real(dp), parameter :: a0 = 0.6_dp, exact = 2*a0/(1 - a0**2)**2
        real(dp) :: a(runs), y(runs), pull(ensembles), value(2), slope(2), truncation, mean, variance, expected
        integer :: i, n, freedom, st
        a = a0 + 0.02_dp*[(mod(i, 5) - 2, i=0, runs - 1)]
        do n = 1, ensembles
            y = [(mean_square(a(i), steps), i=1, runs)]
            call mean_derivative(a, y, a0, value, slope, truncation, freedom, st)
            if (st /= 0 .or. freedom /= 15) error stop 'FAIL: status'
            pull(n) = (slope(1) - exact)/slope(2)
        end do
        mean = sum(pull)/ensembles; variance = sum((pull - mean)**2)/(ensembles - 1)
        expected = real(freedom, dp)/(freedom - 2)
        print '(a, 2f8.4, a, f8.4, a, 2f8.4)', 'AR(1): last slope', slope, '  exact', exact, '  pull: mean, variance', mean, variance
        ! four standard errors of mean and variance, the latter with the kurtosis 3 + 6/(n - 4) of Student's t
        if (abs(mean) > 4*sqrt(expected/ensembles)) bad = .true.
        if (abs(variance/expected - 1) > 4*sqrt((2 + 6.0_dp/(freedom - 4))/ensembles)) bad = .true.
    end subroutine process

    !> Mean of x^2 from a stationary start.
    real(dp) function mean_square(a, steps) result(r)
        real(dp), intent(in) :: a
        integer, intent(in) :: steps
        real(dp) :: x, u(2)
        integer :: i
        r = 0; x = 0
        do i = 0, steps
            call random_number(u)
            u(1) = sqrt(-2*log(1 - u(1)))*cos(2*acos(-1.0_dp)*u(2))
            x = merge(u(1)/sqrt(1 - a**2), a*x + u(1), i == 0)
            if (i > 0) r = r + x**2/steps
        end do
    end function mean_square

    subroutine lorenz()
        integer, parameter :: runs = 40
        real(dp) :: r(runs), z(runs), start(3, runs), value(2), slope(2), truncation
        integer :: i, freedom, st
        r = 28 + [(mod(i, 5) - 2, i=0, runs - 1)]
        call random_number(start)
        !$omp parallel do
        do i = 1, runs
            z(i) = mean_z(r(i), start(:, i) + [1.0_dp, 1.0_dp, 20.0_dp])
        end do
        call mean_derivative(r, z, 28.0_dp, value, slope, truncation, freedom, st)
        print '(a, 2f9.5, a, 2f8.4, a, f8.4)', 'Lorenz: <z>', value, '  d<z>/dr', slope, '  truncation', truncation
        if (st /= 0) bad = .true.
        if (slope(2) > 0.01_dp) bad = .true.
        if (abs(slope(1) - 1.01_dp) > 0.04_dp + 3*slope(2)) bad = .true.
    end subroutine lorenz

    real(dp) function mean_z(r, start) result(mean)
        real(dp), intent(in) :: r, start(3)
        real(dp), parameter :: dt = 0.01_dp
        integer, parameter :: steps = 200000, skip = 5000
        real(dp) :: u(3), k(3, 4)
        integer :: i
        u = start; mean = 0
        do i = 1, steps + skip
            k(:, 1) = rate(u, r); k(:, 2) = rate(u + dt/2*k(:, 1), r)
            k(:, 3) = rate(u + dt/2*k(:, 2), r); k(:, 4) = rate(u + dt*k(:, 3), r)
            u = u + dt/6*(k(:, 1) + 2*k(:, 2) + 2*k(:, 3) + k(:, 4))
            if (i > skip) mean = mean + u(3)/steps
        end do
    end function mean_z

    pure function rate(u, r) result(d)
        real(dp), intent(in) :: u(3), r
        real(dp) :: d(3)
        d = [10*(u(2) - u(1)), u(1)*(r - u(3)) - u(2), u(1)*u(2) - 8*u(3)/3]
    end function rate

    !> y = p^3 + p +- e at p = h (-2 .. 2): slope 1, the quadratic fit has 1 + h^2 sum x^4/sum x^2 = 1 + 3.4 h^2,
    !> S^2 = 2 e^2, and two runs per value halve the sum of the squared weights, 130/144.
    subroutine cubic()
        real(dp), parameter :: h = 0.1_dp, e = 0.01_dp
        real(dp) :: p(10), y(10), value(2), slope(2), truncation
        integer :: i, freedom, st
        p = h*[(mod(i, 5) - 2, i=0, 9)]
        y = p**3 + p + e*[(merge(1, -1, i < 5), i=0, 9)]
        call mean_derivative(p, y, 0.0_dp, value, slope, truncation, freedom, st)
        print '(a, 3f12.8)', 'cubic: slope, error, truncation', slope, truncation
        if (st /= 0 .or. freedom /= 5) bad = .true.
        if (abs(slope(1) - 1) > 1e-12_dp) bad = .true.
        if (abs(truncation - 3.4_dp*h**2) > 1e-12_dp) bad = .true.
        if (abs(slope(2) - e/h*sqrt(130/144.0_dp)) > 1e-12_dp) bad = .true.
    end subroutine cubic

    subroutine refusals()
        real(dp) :: value(2), slope(2), truncation, p(6)
        integer :: freedom, st
        p = [1, 2, 3, 4, 5, 6]
        call mean_derivative(p, p, 3.0_dp, value, slope, truncation, freedom, st)
        if (st /= 1) bad = .true. ! no two runs at one value
        p = [1, 1, 2, 2, 3, 3]
        call mean_derivative(p, p, 2.0_dp, value, slope, truncation, freedom, st)
        if (st /= 1) bad = .true. ! three values
        p = [1, 1, 2, 3, 4, 4]
        call mean_derivative(p, p, 5.0_dp, value, slope, truncation, freedom, st)
        if (st /= 2) bad = .true. ! outside
    end subroutine refusals
end program test_mean_derivative
