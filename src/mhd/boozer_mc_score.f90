!> Derivatives of the losses of milca_boozer_mc with respect to the births (docs/markers.md).
!> The fate of a marker is a step function of its orbit, whose derivative is zero or infinite, so the
!> probability of its birth is differentiated instead.
module milca_boozer_mc_score
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_boozer_mc, only: boozer_mc_field_t, boozer_mc_end_t, END_LOST
    implicit none
    private
    public :: boozer_mc_loss_births
contains

    !> Derivative of the shares of markers, slope(:, 1), and energy, slope(:, 2), lost until t with
    !> respect to ln(f%births), and its standard error. For births drawn from f, not for given ones
    !> or weights. A profile that changes by d(ln births) changes the losses by the product with slope.
    subroutine boozer_mc_loss_births(f, ends, t, slope, error)
        type(boozer_mc_field_t), intent(in) :: f
        type(boozer_mc_end_t), intent(in) :: ends(:)
        real(dp), intent(in) :: t
        real(dp), intent(out) :: slope(:, :), error(:, :) !! (size(f%births), 2)
        real(dp) :: lost(size(ends), 2), share(size(ends)), x(size(ends)), product(size(ends))
        integer :: j, k, n
        n = size(ends)
        lost(:, 1) = merge(1.0_dp, 0.0_dp, ends%kind >= END_LOST .and. ends%t <= t)
        lost(:, 2) = lost(:, 1)*ends%energy/(sum(ends%born)/n)
        do j = 1, 2
            lost(:, j) = lost(:, j) - sum(lost(:, j))/n
        end do
        x = sqrt(ends%s)*(size(f%births) - 1)
        do k = 1, size(f%births)
            ! share of point k in the rate at the birth, d ln(rate)/d ln(births(k))
            share = f%births(k)*max(1 - abs(x - (k - 1)), 0.0_dp)/rate(x)
            share = share - sum(share)/n
            do j = 1, 2
                product = lost(:, j)*share
                slope(k, j) = sum(product)/(n - 1)
                error(k, j) = sqrt(sum((product - sum(product)/n)**2)/(n - 1)/n)
            end do
        end do
    contains
        elemental real(dp) function rate(x)
            real(dp), intent(in) :: x
            integer :: i
            i = min(int(x) + 1, size(f%births) - 1)
            rate = f%births(i) + (x - i + 1)*(f%births(i + 1) - f%births(i))
        end function rate
    end subroutine boozer_mc_loss_births
end module milca_boozer_mc_score
