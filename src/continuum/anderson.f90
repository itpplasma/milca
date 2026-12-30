!> Anderson's iteration on a fixed point x = f(x).
module milca_anderson
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: anderson
contains

    !> Step k = 1, 2, ... from x with fx = f(x), from the last iterates in
    !> history(:, 1 or 2, age), x and f(x) - x. The first step is first*(f(x) - x).
    subroutine anderson(k, history, x, fx, first)
        integer, intent(in) :: k
        real(dp), intent(inout) :: history(:, :, 0:), x(:, :)
        real(dp), intent(in) :: fx(:, :)
        real(dp), intent(in) :: first
        real(dp), parameter :: floor = 1e-13_dp
        real(dp) :: gram(ubound(history, 3), ubound(history, 3)), c(ubound(history, 3), 1)
        integer :: i, j, m, info, pivot(ubound(history, 3))
        do i = ubound(history, 3), 1, -1
            history(:, :, i) = history(:, :, i - 1)
        end do
        history(:, 1, 0) = reshape(x, [size(x)]); history(:, 2, 0) = reshape(fx - x, [size(x)])
        m = min(k - 1, ubound(history, 3))
        if (m == 0) then
            x = x + first*(fx - x)
            return
        end if
        do j = 1, m
            do i = 1, m
                gram(i, j) = sum((history(:, 2, 0) - history(:, 2, i)) &
                    *(history(:, 2, 0) - history(:, 2, j)))
            end do
            c(j, 1) = sum((history(:, 2, 0) - history(:, 2, j))*history(:, 2, 0))
        end do
        do j = 1, m
            gram(j, j) = gram(j, j)*(1 + floor)
        end do
        call dgetrf(m, m, gram, size(gram, 1), pivot, info)
        call dgetrs('N', m, 1, gram, size(gram, 1), pivot, c, size(c, 1), info)
        x = fx
        do j = 1, m
            x = x - c(j, 1)*reshape(history(:, 1, 0) - history(:, 1, j) + history(:, 2, 0) &
                - history(:, 2, j), shape(x))
        end do
    end subroutine anderson
end module milca_anderson
