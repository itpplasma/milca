!> Discrete Fourier transforms of many lines at once: a(batch, re:im, n) along n, with the loop over the batch
!! innermost, so that every butterfly is a vector operation. Self-sorting passes of Stockham as in fortnum_fft, which
!! transforms one line per call. Radix 4, 2 and 3, and for every other prime factor r the sum with the terms t and r - t in pairs.
!! The last pass reads and writes the same places. It has radix 4 where 4 divides n and works in place behind an even
!! number of passes, so that the result is copied only for an odd number of passes of other radices.
!!   sign -1: sum_j a_j exp(-2 pi i j k/n),   sign 1: sum_j a_j exp(2 pi i j k/n), both without the factor 1/n.
module milca_fourier_batch
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: fourier_batch_t, fourier_batch_init, fourier_batch

    type :: fourier_batch_t
        integer :: n = 0
        integer, allocatable :: factor(:)
        !> cos and sin of 2 pi k/n
        real(dp), allocatable :: c(:), s(:)
    end type
contains
    subroutine fourier_batch_init(p, n)
        type(fourier_batch_t), intent(out) :: p
        integer, intent(in) :: n
        real(dp), parameter :: two_pi = 8*atan(1.0_dp)
        integer :: k, r, rest, fours
        if (n < 1) error stop 'fourier_batch_init: n < 1'
        p%n = n
        allocate (p%c(0:n - 1), p%s(0:n - 1), p%factor(0))
        do k = 0, n - 1
            p%c(k) = cos(two_pi*k/n); p%s(k) = sin(two_pi*k/n)
        end do
        rest = n; fours = 0
        do while (mod(rest, 4) == 0)
            fours = fours + 1; rest = rest/4
        end do
        r = 2
        do while (rest > 1)
            if (mod(rest, r) == 0) then
                p%factor = [p%factor, r]; rest = rest/r
            else
                r = r + 1
            end if
        end do
        p%factor = [p%factor, (4, k=1, fours)]
    end subroutine fourier_batch_init

    !> Every line of a in place, work as large as a.
    subroutine fourier_batch(p, batch, sign, a, work)
        type(fourier_batch_t), intent(in) :: p
        integer, intent(in) :: batch, sign
        real(dp), intent(inout) :: a(batch, 2, 0:p%n - 1), work(batch, 2, 0:p%n - 1)
        integer :: f, la
        logical :: in_a
        la = 1; in_a = .true.
        do f = 1, size(p%factor)
            if (in_a .and. f == size(p%factor) .and. p%factor(f) == 4) then
                call last_pass(p, batch, sign, la, a)
                return
            else if (in_a) then
                call pass(p, batch, sign, p%factor(f), la, a, work)
            else
                call pass(p, batch, sign, p%factor(f), la, work, a)
            end if
            in_a = .not. in_a; la = la*p%factor(f)
        end do
        if (.not. in_a) a = work
    end subroutine fourier_batch

    !> One pass of radix r behind passes of the product la.
    subroutine pass(p, batch, sign, r, la, x, y)
        type(fourier_batch_t), intent(in) :: p
        integer, intent(in) :: batch, sign, r, la
        real(dp), intent(in) :: x(batch, 2, 0:p%n - 1)
        real(dp), intent(out) :: y(batch, 2, 0:p%n - 1)
        real(dp) :: c(3), s(3)
        integer :: q, k, m, rest, i, o, j
        rest = p%n/(la*r)
        do q = 0, rest - 1
            do k = 0, la - 1
                i = q*la + k; o = r*q*la + k; j = rest*la
                do m = 1, min(r - 1, 3)
                    c(m) = p%c(m*k*rest); s(m) = sign*p%s(m*k*rest)
                end do
                select case (r)
                case (4)
                    call radix4(batch, real(sign, dp), c, s, x(1, 1, i), x(1, 1, i + j), x(1, 1, i + 2*j), x(1, 1, i + 3*j), &
                        y(1, 1, o), y(1, 1, o + la), y(1, 1, o + 2*la), y(1, 1, o + 3*la))
                case (2)
                    call radix2(batch, c(1), s(1), x(1, 1, i), x(1, 1, i + j), y(1, 1, o), y(1, 1, o + la))
                case (3)
                    call radix3(batch, real(sign, dp), c, s, x(1, 1, i), x(1, 1, i + j), x(1, 1, i + 2*j), &
                        y(1, 1, o), y(1, 1, o + la), y(1, 1, o + 2*la))
                case default
                    call prime(p, batch, sign, r, k*rest, j, la, x(1, 1, i), y(1, 1, o))
                end select
            end do
        end do
    end subroutine pass

    !> The last pass of radix 4, whose outputs lie at the places of its inputs.
    subroutine last_pass(p, batch, sign, la, a)
        type(fourier_batch_t), intent(in) :: p
        integer, intent(in) :: batch, sign, la
        real(dp), intent(inout) :: a(batch, 2, 0:p%n - 1)
        integer :: k
        do k = 0, la - 1
            call radix4_in_place(batch, real(sign, dp), p%c([k, 2*k, 3*k]), sign*p%s([k, 2*k, 3*k]), &
                a(1, 1, k), a(1, 1, k + la), a(1, 1, k + 2*la), a(1, 1, k + 3*la))
        end do
    end subroutine last_pass

    !> Radix r for an odd prime r, twiddle factors exp(sign 2 pi i m turn/n) on input m. With the sums and differences of the
    !> inputs m and r - m the outputs l and r - l are a + i b and a - i b with real factors in a and b.
    pure subroutine prime(p, n, sign, r, turn, in_step, out_step, x, y)
        type(fourier_batch_t), intent(in) :: p
        integer, intent(in) :: n, sign, r, turn, in_step, out_step
        real(dp), intent(in) :: x(n, 2, 0:(r - 1)*in_step)
        real(dp), intent(inout) :: y(n, 2, 0:(r - 1)*out_step)
        real(dp) :: plus(n, 2, (r - 1)/2), minus(n, 2, (r - 1)/2), b(n, 2), c1, s1, c2, s2, r1, i1, r2, i2
        integer :: m, l, a
        do m = 1, (r - 1)/2
            c1 = p%c(m*turn); s1 = sign*p%s(m*turn); c2 = p%c((r - m)*turn); s2 = sign*p%s((r - m)*turn)
            do a = 1, n
                r1 = c1*x(a, 1, m*in_step) - s1*x(a, 2, m*in_step)
                i1 = c1*x(a, 2, m*in_step) + s1*x(a, 1, m*in_step)
                r2 = c2*x(a, 1, (r - m)*in_step) - s2*x(a, 2, (r - m)*in_step)
                i2 = c2*x(a, 2, (r - m)*in_step) + s2*x(a, 1, (r - m)*in_step)
                plus(a, 1, m) = r1 + r2; plus(a, 2, m) = i1 + i2
                minus(a, 1, m) = r1 - r2; minus(a, 2, m) = i1 - i2
            end do
        end do
        y(:, :, 0) = x(:, :, 0)
        do m = 1, (r - 1)/2
            y(:, :, 0) = y(:, :, 0) + plus(:, :, m)
        end do
        do l = 1, (r - 1)/2
            associate (up => y(:, :, l*out_step), down => y(:, :, (r - l)*out_step))
                up = x(:, :, 0); b = 0
                do m = 1, (r - 1)/2
                    c1 = p%c(mod(l*m, r)*(p%n/r)); s1 = sign*p%s(mod(l*m, r)*(p%n/r))
                    up = up + c1*plus(:, :, m); b = b + s1*minus(:, :, m)
                end do
                down(:, 1) = up(:, 1) + b(:, 2); down(:, 2) = up(:, 2) - b(:, 1)
                up(:, 1) = up(:, 1) - b(:, 2); up(:, 2) = up(:, 2) + b(:, 1)
            end associate
        end do
    end subroutine prime

    pure subroutine radix2(n, c, s, x0, x1, y0, y1)
        integer, intent(in) :: n
        real(dp), intent(in) :: c, s, x0(n, 2), x1(n, 2)
        real(dp), intent(out) :: y0(n, 2), y1(n, 2)
        real(dp) :: r, i
        integer :: a
        do a = 1, n
            r = c*x1(a, 1) - s*x1(a, 2); i = c*x1(a, 2) + s*x1(a, 1)
            y0(a, 1) = x0(a, 1) + r; y0(a, 2) = x0(a, 2) + i
            y1(a, 1) = x0(a, 1) - r; y1(a, 2) = x0(a, 2) - i
        end do
    end subroutine radix2

    pure subroutine radix3(n, sg, c, s, x0, x1, x2, y0, y1, y2)
        integer, intent(in) :: n
        real(dp), intent(in) :: sg, c(3), s(3)
        real(dp), intent(in), dimension(n, 2) :: x0, x1, x2
        real(dp), intent(out), dimension(n, 2) :: y0, y1, y2
        real(dp), parameter :: half_root3 = sqrt(3.0_dp)/2
        real(dp) :: r1, i1, r2, i2, sr, si, dr, di, tr, ti, h
        integer :: a
        h = sg*half_root3
        do a = 1, n
            r1 = c(1)*x1(a, 1) - s(1)*x1(a, 2); i1 = c(1)*x1(a, 2) + s(1)*x1(a, 1)
            r2 = c(2)*x2(a, 1) - s(2)*x2(a, 2); i2 = c(2)*x2(a, 2) + s(2)*x2(a, 1)
            sr = r1 + r2; si = i1 + i2
            dr = -h*(i1 - i2); di = h*(r1 - r2)
            tr = x0(a, 1) - sr/2; ti = x0(a, 2) - si/2
            y0(a, 1) = x0(a, 1) + sr; y0(a, 2) = x0(a, 2) + si
            y1(a, 1) = tr + dr; y1(a, 2) = ti + di
            y2(a, 1) = tr - dr; y2(a, 2) = ti - di
        end do
    end subroutine radix3

    pure subroutine radix4(n, sg, c, s, x0, x1, x2, x3, y0, y1, y2, y3)
        integer, intent(in) :: n
        real(dp), intent(in) :: sg, c(3), s(3)
        real(dp), intent(in), dimension(n, 2) :: x0, x1, x2, x3
        real(dp), intent(out), dimension(n, 2) :: y0, y1, y2, y3
        real(dp) :: r1, i1, r2, i2, r3, i3, ar, ai, br, bi, cr, ci, dr, di
        integer :: a
        do a = 1, n
            r1 = c(1)*x1(a, 1) - s(1)*x1(a, 2); i1 = c(1)*x1(a, 2) + s(1)*x1(a, 1)
            r2 = c(2)*x2(a, 1) - s(2)*x2(a, 2); i2 = c(2)*x2(a, 2) + s(2)*x2(a, 1)
            r3 = c(3)*x3(a, 1) - s(3)*x3(a, 2); i3 = c(3)*x3(a, 2) + s(3)*x3(a, 1)
            ar = x0(a, 1) + r2; ai = x0(a, 2) + i2
            br = x0(a, 1) - r2; bi = x0(a, 2) - i2
            cr = r1 + r3; ci = i1 + i3
            dr = -sg*(i1 - i3); di = sg*(r1 - r3)
            y0(a, 1) = ar + cr; y0(a, 2) = ai + ci
            y1(a, 1) = br + dr; y1(a, 2) = bi + di
            y2(a, 1) = ar - cr; y2(a, 2) = ai - ci
            y3(a, 1) = br - dr; y3(a, 2) = bi - di
        end do
    end subroutine radix4

    pure subroutine radix4_in_place(n, sg, c, s, x0, x1, x2, x3)
        integer, intent(in) :: n
        real(dp), intent(in) :: sg, c(3), s(3)
        real(dp), intent(inout), dimension(n, 2) :: x0, x1, x2, x3
        real(dp) :: r1, i1, r2, i2, r3, i3, ar, ai, br, bi, cr, ci, dr, di
        integer :: a
        do a = 1, n
            r1 = c(1)*x1(a, 1) - s(1)*x1(a, 2); i1 = c(1)*x1(a, 2) + s(1)*x1(a, 1)
            r2 = c(2)*x2(a, 1) - s(2)*x2(a, 2); i2 = c(2)*x2(a, 2) + s(2)*x2(a, 1)
            r3 = c(3)*x3(a, 1) - s(3)*x3(a, 2); i3 = c(3)*x3(a, 2) + s(3)*x3(a, 1)
            ar = x0(a, 1) + r2; ai = x0(a, 2) + i2
            br = x0(a, 1) - r2; bi = x0(a, 2) - i2
            cr = r1 + r3; ci = i1 + i3
            dr = -sg*(i1 - i3); di = sg*(r1 - r3)
            x0(a, 1) = ar + cr; x0(a, 2) = ai + ci
            x1(a, 1) = br + dr; x1(a, 2) = bi + di
            x2(a, 1) = ar - cr; x2(a, 2) = ai - ci
            x3(a, 1) = br - dr; x3(a, 2) = bi - di
        end do
    end subroutine radix4_in_place
end module milca_fourier_batch
