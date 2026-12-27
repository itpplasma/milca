module milca_stream_function
    !! lambda of nested surfaces from J^s = 0 (docs/stability-flux-coordinates.md,
    !! "Radial current").
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_cholesky, only: cholesky_factorization_t
    use fortnum_status, only: fortnum_status_t, FORTNUM_OK
    use milca_vmec_state, only: vmec_state_t, vmec_state_jet
    implicit none
    private
    public :: stream_function

    real(dp), parameter :: twopi = 2*acos(-1.0_dp)
contains
    subroutine stream_function(st, iota, xm, xn, odd, lam, f, status)
        !! lambda = sum_k lam(k, j) sin(xm theta - xn zeta - odd pi/2) on every surface j > 1 of the
        !! half grid from J^s = 0, the stationary point of int B^2 sqrt(g) in lambda, with
        !! B = Phi_s [(iota - lambda_zeta) e_theta + (1 + lambda_theta) e_zeta]/sqrt(g_s).
        type(vmec_state_t), intent(in) :: st !! R and Z
        real(dp), intent(in) :: iota(:) !! half grid
        real(dp), intent(in) :: xm(:), xn(:)
        integer, intent(in) :: odd(:)
        real(dp), intent(out) :: lam(:, :)
        real(dp), intent(out) :: f(:) !! mean covariant B_zeta over Phi_s
        integer, intent(out) :: status !! 0, or 1
        integer, allocatable :: free(:), m(:), n(:), o(:)
        integer :: j, k, nt, nz, mm, nn, bad
        free = pack([(k, k=1, size(xm))], nint(xm) /= 0 .or. nint(xn) /= 0)
        m = nint(xm(free)); n = nint(xn(free)/st%nfp); o = odd(free)
        mm = maxval(m); nn = maxval(abs(n))
        ! Products of two harmonics with a metric of the bandwidth of R and Z
        nt = 2*max(mm + maxval(st%m), 2*mm, 7) + 2
        nz = max(1, 2*max(nn + nint(maxval(abs(st%xn))/st%nfp), 2*nn) + 2)
        if (nn == 0 .and. maxval(abs(st%xn)) < 0.5_dp) nz = 1
        lam = 0; f = 0; bad = 0
        !$omp parallel do schedule(dynamic) reduction(+: bad) default(shared)
        do j = 2, st%ns
            call surface(j, bad)
        end do
        !$omp end parallel do
        status = merge(1, 0, bad > 0)
    contains
        subroutine surface(j, bad)
            integer, intent(in) :: j
            integer, intent(inout) :: bad
            ! w: theta theta, theta zeta and zeta zeta element of the metric over sqrt(g),
            ! h: their sums with exp(i (p theta - q nfp zeta))
            real(dp), allocatable :: w(:, :, :), a(:, :), x(:)
            complex(dp), allocatable :: h(:, :, :), et(:, :), ez(:, :)
            real(dp) :: rj(10), zj(10), lj(10), jac, rho, s(3), d(3)
            type(cholesky_factorization_t) :: factor
            type(fortnum_status_t) :: info
            integer :: it, iz, k, l
            allocate (w(nt, nz, 3), a(size(m), size(m)), x(size(m)), et(-2*mm:2*mm, nt), &
                ez(nz, -2*nn:2*nn), h(-2*mm:2*mm, -2*nn:2*nn, 3))
            rho = sqrt(st%sh(j))
            do iz = 1, nz
                do it = 1, nt
                    call vmec_state_jet(st, rho, twopi*it/nt, twopi*iz/(nz*st%nfp), rj, zj, lj)
                    ! The jets are in rho, d s = 2 rho d rho
                    jac = abs(rj(1)*(rj(2)*zj(3) - rj(3)*zj(2)))/(2*rho)*nt*nz
                    w(it, iz, :) = [rj(3)**2 + zj(3)**2, rj(3)*rj(4) + zj(3)*zj(4), &
                        rj(1)**2 + rj(4)**2 + zj(4)**2]/jac
                end do
            end do
            do it = 1, nt
                et(:, it) = exp((0, 1)*twopi*[(mod(k*it, nt), k=-2*mm, 2*mm)]/nt)
            end do
            do iz = 1, nz
                ez(iz, :) = exp(-(0, 1)*twopi*[(mod(k*iz, nz), k=-2*nn, 2*nn)]/nz)
            end do
            do k = 1, 3
                h(:, :, k) = matmul(et, matmul(w(:, :, k), ez))
            end do
            ! (-lambda_zeta, lambda_theta) of a harmonic is (n, m) times its cosine
            do l = 1, size(m)
                do k = l, size(m)
                    s = turned(h(m(k) + m(l), n(k) + n(l), :), o(k) + o(l))
                    d = turned(h(m(k) - m(l), n(k) - n(l), :), o(k) - o(l))
                    s = (s + d)/2
                    a(k, l) = xn(free(k))*xn(free(l))*s(1) + m(k)*m(l)*s(3) &
                        + (xn(free(k))*m(l) + m(k)*xn(free(l)))*s(2)
                    a(l, k) = a(k, l)
                end do
                s = turned(h(m(l), n(l), :), o(l))
                x(l) = -xn(free(l))*(iota(j)*s(1) + s(2)) - m(l)*(iota(j)*s(2) + s(3))
            end do
            call factor%factorize(a, info)
            if (info%code == FORTNUM_OK) call factor%solve_vector(x, info)
            if (info%code /= FORTNUM_OK) then
                bad = bad + 1; return
            end if
            lam(free, j) = x
            f(j) = iota(j)*real(h(0, 0, 2)) + real(h(0, 0, 3))
            do l = 1, size(m)
                s = turned(h(m(l), n(l), :), o(l))
                f(j) = f(j) + x(l)*(xn(free(l))*s(2) + m(l)*s(3))
            end do
        end subroutine surface

        pure function turned(z, quarters) result(r)
            ! Real part of z exp(-i quarters pi/2)
            complex(dp), intent(in) :: z(3)
            integer, intent(in) :: quarters
            real(dp) :: r(3)
            select case (modulo(quarters, 4))
            case (0); r = real(z)
            case (1); r = aimag(z)
            case (2); r = -real(z)
            case default; r = -aimag(z)
            end select
        end function turned
    end subroutine stream_function
end module milca_stream_function
