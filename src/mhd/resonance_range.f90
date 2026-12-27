module milca_resonance_range
    !! Range of the reconnected fluxes at resonant surfaces for every layer model
    !! (docs/resonance-range.md). The outer ideal region gives S psi + D psi = c with the
    !! tearing matrix -S, the drive c and the unknown layer matrix D.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: resonance_range
    integer, parameter, public :: RANGE_OK = 0, RANGE_BAD_INPUT = 1, RANGE_UNSTABLE = 2

contains

    subroutine resonance_range(s, c, g, lag, centre, radius, status)
        !! Smallest disc that contains sum(conjg(g(:, k))*psi) for every D, diagonal or not, whose
        !! product with exp(-i lag) has a non-negative Hermitian part. s: Hermitian, in a
        !! normalisation of the fluxes that makes it so. lag in radians, |lag| < pi/2: 0 for
        !! layers with a phase of D up to 90 degrees, pi/8 in the sense of the rotation for
        !! resistive-inertial ones.
        !! status: RANGE_UNSTABLE if s is not positive definite, a tearing-unstable plasma.
        complex(dp), intent(in) :: s(:, :), c(:), g(:, :)
        real(dp), intent(in) :: lag
        complex(dp), intent(out) :: centre(:)
        real(dp), intent(out) :: radius(:)
        integer, intent(out) :: status
        complex(dp), allocatable :: a(:, :), x(:, :)
        real(dp) :: drive
        integer :: n, k, info
        centre = 0; radius = 0; status = RANGE_BAD_INPUT
        n = size(c)
        if (n < 1 .or. any(shape(s) /= n) .or. size(g, 1) /= n) return
        if (size(centre) /= size(g, 2) .or. size(radius) /= size(g, 2)) return
        if (.not. cos(lag) > sqrt(epsilon(lag)) .or. .not. abs(lag) < 2) return
        if (.not. maxval(abs(s - conjg(transpose(s)))) <= 1e-8_dp*maxval(abs(s))) return
        a = s
        allocate (x(n, size(g, 2) + 1))
        x(:, 1) = c; x(:, 2:) = g
        call zposv('U', n, size(x, 2), a, n, x, n, info)
        status = RANGE_UNSTABLE
        if (info /= 0) return
        drive = real(dot_product(c, x(:, 1)), dp)
        do k = 1, size(g, 2)
            centre(k) = exp(cmplx(0, -lag, dp))*dot_product(g(:, k), x(:, 1))/(2*cos(lag))
            radius(k) = sqrt(drive*real(dot_product(g(:, k), x(:, k + 1)), dp))/(2*cos(lag))
        end do
        status = RANGE_OK
    end subroutine resonance_range

end module milca_resonance_range
