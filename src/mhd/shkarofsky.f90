module milca_shkarofsky
    ! Dispersion functions of a weakly relativistic Maxwellian (docs/electron-cyclotron-waves.md):
    !   F_q(z, a) = -i int_0^inf dt (1 - i t)^(-q) exp(i z t - a t^2/(1 - i t)),   Im z = +0.
    ! With p = 1 - i t integration by parts gives
    !   a F_(q+2) = 1 - q F_(q+1) - (z - a) F_q,   dF_q/dz = F_q - F_(q-1),
    !   dF_q/da = F_(q-1) - 2 F_q + F_(q+1).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_special_faddeeva, only: faddeeva_w
    implicit none
    private
    public :: shkarofsky
    integer, parameter, public :: SHKAROFSKY_TOP = 7
contains
    subroutine shkarofsky(z, a_in, f)
        !! f(k) = F_(k+1/2)(z, a), a >= 0. f(0) is infinite at z = a.
        real(dp), intent(in) :: z, a_in
        complex(dp), intent(out) :: f(0:SHKAROFSKY_TOP)
        integer, parameter :: last = 60
        real(dp), parameter :: rootpi = sqrt(acos(-1.0_dp))
        complex(dp) :: s, low, high, first, g(last)
        real(dp) :: a, c, r, q, d(last), term, factor
        integer :: k, j, m
        a = max(a_in, 1.0e-8_dp)
        c = z - a; r = sqrt(a)
        s = sqrt(cmplx(c, 0.0_dp, dp))
        low = faddeeva_w((0, 1)*s - r); high = faddeeva_w((0, 1)*s + r)
        first = rootpi/2*s*(low + high) ! (z - a) F_(1/2)
        f(0) = first/merge(c, tiny(1.0_dp), abs(c) > 0)
        f(1) = rootpi/(2*(0, 1)*r)*(high - low)
        if (a >= 1) then
            f(2) = (1 - 0.5_dp*f(1) - first)/a
            do k = 3, SHKAROFSKY_TOP
                f(k) = (1 - (k - 1.5_dp)*f(k - 1) - c*f(k - 2))/a
            end do
        else if (abs(c) < 30) then
            ! The recursion as a tridiagonal system between F_(3/2) and F_(q) = 1/(q + c), q >> |c|
            d(2) = 1.5_dp; g(2) = 1 - c*f(1)
            do k = 3, last - 1
                d(k) = k - 0.5_dp - c*a/d(k - 1)
                g(k) = 1 - c*g(k - 1)/d(k - 1)
            end do
            g(last) = 1/(last + 0.5_dp + c)
            do k = last - 1, 2, -1
                g(k) = (g(k) - a*g(k + 1))/d(k)
            end do
            f(2:) = g(2:SHKAROFSKY_TOP)
        else
            ! F_q(z, a) = exp(-a) sum_j a^j/j! F_(q+j)(c, 0) with the asymptotic series in 1/c
            do k = 2, SHKAROFSKY_TOP
                f(k) = 0; factor = exp(-a)
                do j = 0, 12
                    q = k + j + 0.5_dp; term = 1/c; r = term
                    do m = 1, min(int(abs(c) - q), 40)
                        term = -term*(q + m - 1)/c
                        r = r + term
                    end do
                    f(k) = f(k) + factor*r
                    factor = factor*a/(j + 1)
                end do
            end do
        end if
    end subroutine shkarofsky
end module milca_shkarofsky
