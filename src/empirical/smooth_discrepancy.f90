module milca_smooth_discrepancy
    !! A smooth function of a few variables with a Gaussian process as prior, as a sum of features
    !! (docs/scaling-laws.md#calculated-mean-with-a-discrepancy):
    !!   delta(x) = s sum_j phi_j(x) w_j + rest,  w_j ~ N(0, 1),
    !!   phi(x) phi(y)' -> k(x, y) = exp(-sum_i (x_i - y_i)^2/(2 l_i^2)).
    !! The features are the columns of a pivoted Cholesky factor of k at the data: the next point is the one
    !! with the largest variance that the features before it leave. rest has at most the variance
    !! `tolerance` s^2 at the data. Far from them every feature is zero and the rest has the full s^2.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: smooth_discrepancy_t

    type :: smooth_discrepancy_t
        real(dp), allocatable :: points(:, :), length(:)
            !! points(variable, j)
        real(dp), allocatable :: lower(:, :)
            !! Factor of k between the points
        real(dp) :: left = 1
            !! Largest variance of the rest at the data over s^2
    contains
        procedure :: setup, features
    end type smooth_discrepancy_t

contains

    subroutine setup(self, x, length, tolerance, most)
        class(smooth_discrepancy_t), intent(out) :: self
        real(dp), intent(in) :: x(:, :), length(:), tolerance
            !! x(row, variable)
        integer, intent(in) :: most
            !! Largest number of features
        real(dp) :: variance(size(x, 1)), factor(size(x, 1), most), column(size(x, 1))
        integer :: at(most), j, k
        variance = 1; self%length = length
        do j = 0, most - 1
            k = maxloc(variance, 1)
            if (variance(k) <= tolerance) exit
            at(j + 1) = k
            column = kernel(x, x(k, :), length) - matmul(factor(:, :j), factor(k, :j))
            factor(:, j + 1) = column/sqrt(variance(k))
            variance = max(0.0_dp, variance - factor(:, j + 1)**2); variance(k) = 0
        end do
        self%left = maxval(variance)
        self%points = transpose(x(at(:j), :)); self%lower = factor(at(:j), :j)
    end subroutine setup

    pure subroutine features(self, x, phi, rest)
        !! Features at x and the variance of the rest over s^2
        class(smooth_discrepancy_t), intent(in) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: phi(:), rest
        integer :: j
        phi = kernel(transpose(self%points), x, self%length)
        do j = 1, size(phi)
            phi(j) = (phi(j) - dot_product(self%lower(j, :j - 1), phi(:j - 1)))/self%lower(j, j)
        end do
        rest = max(0.0_dp, 1 - sum(phi**2))
    end subroutine features

    pure function kernel(x, y, length) result(k)
        real(dp), intent(in) :: x(:, :), y(:), length(:)
        real(dp) :: k(size(x, 1))
        integer :: i
        k = 0
        do i = 1, size(y)
            k = k - 0.5_dp*((x(:, i) - y(i))/length(i))**2
        end do
        k = exp(k)
    end function kernel
end module milca_smooth_discrepancy
