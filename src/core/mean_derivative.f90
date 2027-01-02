!> Derivative of a time average of a chaotic or stochastic system in a parameter, with its error
!! (docs/gyrokinetics.md, "Derivatives of time averages"). The adjoint of one long run grows with the largest
!! Lyapunov exponent and gives no such derivative. Here independent runs at several parameter values are
!! fitted by a polynomial around p0. Runs with the same parameter give the variance of a run mean, which needs
!! no estimate of the correlation time and contains what slow changes within a run add.
module milca_mean_derivative
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_lapack_qr, only: fortnum_dgels
    implicit none
    private
    public :: mean_derivative
contains
    !> From run means y(i) at p(i): value and slope at p0 of a cubic through at least 4 parameter values, each
    !> with one standard error, and truncation: the change of the slope against the quadratic fit, an estimate for
    !> the lower order and no bound. freedom: degrees of freedom of the variance, for the factor of Student's t.
    !> status 1: fewer than 4 values or no value with two runs, 2: p0 outside of the values or a singular fit.
    subroutine mean_derivative(p, y, p0, value, slope, truncation, freedom, status)
        real(dp), intent(in) :: p(:), y(:), p0
        real(dp), intent(out) :: value(2), slope(2), truncation
        integer, intent(out) :: freedom, status
        real(dp) :: x(size(p)), group, variance, scale, lower(2), ignored(2)
        logical :: same(size(p)), new(size(p))
        integer :: i, groups
        value = 0; slope = 0; truncation = 0; freedom = 0; status = 1
        if (size(p) < 5 .or. size(y) /= size(p)) return
        scale = maxval(abs(p - p0))
        if (.not. scale > 0) return
        x = (p - p0)/scale
        groups = 0; variance = 0; new = .true.
        do i = 1, size(p)
            if (.not. new(i)) cycle
            same = abs(x - x(i)) < 1e-9_dp
            new = new .and. .not. same
            groups = groups + 1
            group = sum(y, mask=same)/count(same)
            variance = variance + sum((y - group)**2, mask=same)
        end do
        freedom = size(p) - groups
        if (groups < 4 .or. freedom < 1) return
        variance = variance/freedom
        status = 2
        if (minval(x) > 0 .or. maxval(x) < 0) return
        call fit(x, y, 2, variance, ignored, lower, status)
        if (status /= 0) return
        call fit(x, y, 3, variance, value, slope, status)
        slope = slope/scale
        truncation = abs(slope(1) - lower(1)/scale)
    end subroutine mean_derivative

    !> Constant and linear coefficient of the least-squares polynomial of a degree, with their errors.
    subroutine fit(x, y, degree, variance, constant, linear, status)
        real(dp), intent(in) :: x(:), y(:), variance
        integer, intent(in) :: degree
        real(dp), intent(out) :: constant(2), linear(2)
        integer, intent(out) :: status
        real(dp) :: a(size(x), degree + 1), b(size(x), size(x) + 1), work(64*(degree + 1 + size(x)))
        integer :: i, n
        n = size(x)
        a = reshape([(x**i, i=0, degree)], [n, degree + 1])
        ! with the unit vectors as further right sides the solution holds the weight of every run
        b = 0; b(:, 1) = y
        do i = 1, n
            b(i, i + 1) = 1
        end do
        call fortnum_dgels('N', n, degree + 1, n + 1, a, n, b, n, work, size(work), status)
        constant = [b(1, 1), sqrt(variance*sum(b(1, 2:)**2))]
        linear = [b(2, 1), sqrt(variance*sum(b(2, 2:)**2))]
        if (status /= 0) status = 2
    end subroutine fit
end module milca_mean_derivative
