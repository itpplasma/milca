!> Transforms of many lines (milca_fourier_batch) against the sum over the points and against fortnum_fft, for lengths with
!! the factors 2, 3, 4, 5, 7 and 13 and both signs. A wrong twiddle factor, sign or order of the passes fails.
program test_fourier_batch
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_fft, only: fft_c2c
    use milca_fourier_batch, only: fourier_batch_t, fourier_batch_init, fourier_batch
    implicit none
    integer, parameter :: lengths(12) = [1, 2, 3, 4, 7, 16, 24, 30, 64, 96, 168, 312], lines = 5
    real(dp), parameter :: pi = 4*atan(1.0_dp)
    type(fourier_batch_t) :: p
    real(dp), allocatable :: a(:, :, :), x(:, :, :), work(:, :, :)
    complex(dp), allocatable :: z(:), direct(:)
    real(dp) :: worst
    integer :: i, n, sign, b, j, k
    worst = 0
    do i = 1, size(lengths)
        n = lengths(i)
        allocate (x(lines, 2, n), work(lines, 2, n), direct(n))
        call random_number(x)
        call fourier_batch_init(p, n)
        do sign = -1, 1, 2
            a = x
            call fourier_batch(p, lines, sign, a, work)
            do b = 1, lines
                z = cmplx(x(b, 1, :), x(b, 2, :), dp)
                do k = 0, n - 1
                    direct(k + 1) = sum([(z(j + 1)*exp(cmplx(0, sign*2*pi*mod(j*k, n)/n, dp)), j=0, n - 1)])
                end do
                call fft_c2c(z, sign)
                worst = max(worst, maxval(abs(cmplx(a(b, 1, :), a(b, 2, :), dp) - direct))/n, &
                    maxval(abs(cmplx(a(b, 1, :), a(b, 2, :), dp) - z))/n)
            end do
        end do
        deallocate (x, work, direct)
    end do
    print '(a, es9.1)', 'largest difference per point', worst
    if (.not. worst < 1e-14_dp) error stop 'FAIL: transform'
    print '(a)', 'All tests passed!'
end program test_fourier_batch
