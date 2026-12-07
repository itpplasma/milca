!> Invariant surface of the field-line Hamiltonian
!>   chi = iota0 psi + iota' psi^2/2 + eps cos(m theta - n zeta)
!> with zero mean flux, in the helical angle u = m theta - n zeta:
!>   F(Psi) = d/du [delta Psi + mu Psi^2/2] - eps m sin u = 0,
!> delta = m iota0 - n, mu = m iota'. Fourier-Galerkin Newton against the
!> closed form Psi = (-delta + sqrt(C - 2 mu eps m cos u))/mu, which exists
!> iff h = mu eps m/delta^2 <= pi^2/16.
!> With a file name as argument the scan is also written as CSV.
program test_resonant_surface_certificate
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_newton_certificate, only: newton_certificate_t, newton_certificate
    implicit none
    integer, parameter :: nk = 64, nq = 8192
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp), parameter :: eps = 1.0e-4_dp, shear = 1.0_dp
    integer, parameter :: m = 5
    real(dp), parameter :: mu = m*shear
    real(dp), parameter :: hs(12) = [0.004_dp, 0.016_dp, 0.0625_dp, 0.12_dp, 0.18_dp, 0.25_dp, &
        0.35_dp, 0.45_dp, 0.5_dp, 0.58_dp, 0.7_dp, 1.0_dp]
    complex(dp) :: c(-nk:nk), exact(-nk:nk), zero(-nk:nk)
    type(newton_certificate_t) :: cert
    real(dp) :: delta, h, eta, omega, residual, error, classical
    logical :: exists, converged, table
    character(256) :: path
    integer :: i, unit, iterations

    table = command_argument_count() > 0
    if (table) then
        call get_command_argument(1, path)
        open (newunit=unit, file=trim(path), status='replace', action='write')
        write (unit, '(a)') 'delta,h,exists,newton_converged,residual,error,eta,radius,classical_radius'
    end if
    zero = 0
    do i = 1, size(hs)
        h = hs(i)
        delta = sqrt(mu*eps*m/h)
        call closed_form(delta, exact, exists)
        c = 0
        call newton(delta, c, converged, iterations)
        residual = wiener(force(delta, zero))
        ! J(0) is diagonal with entries i k delta and J(x) - J(y) = d/du [mu (x - y) .]
        eta = eps*m/delta
        omega = mu/delta
        cert = newton_certificate(eta, omega)
        classical = -1
        if (h <= 0.5_dp) classical = 2*eta/(1 + sqrt(1 - 2*h))
        error = -1
        if (exists) error = wiener(exact)

        call check(abs(residual - eps*m) < 1.0e-15_dp, 'the residual of the unperturbed surface is eps m')
        call check(exists .eqv. (h <= pi**2/16), 'the surface exists iff h <= pi^2/16')
        call check(cert%certified .eqv. (h <= 0.25_dp), 'certified iff h <= 1/4')
        if (exists) then
            ! a residual of fixed size hides an error that grows like 1/delta
            call check(error >= residual/delta, 'error >= residual/delta')
            call check(converged .and. wiener(c - exact) < 1.0e-9_dp, 'Newton reaches the closed form')
        end if
        if (cert%certified) then
            call check(exists, 'a certified surface exists')
            call check(error <= cert%radius .and. cert%radius <= 2*eta, 'error <= radius <= 2 eta')
            call check(cert%uniqueness_radius >= cert%radius, 'uniqueness radius')
        end if
        if (classical > 0) call check(exists .and. error <= classical, 'error <= classical Kantorovich radius')
        if (table) write (unit, '(2(es13.6,","),2(l1,","),4(es13.6,","),es13.6)') delta, h, exists, &
            converged, residual, error, eta, merge(cert%radius, -1.0_dp, cert%certified), classical
    end do
    if (table) close (unit)
    cert = newton_certificate(1.0_dp, -1.0_dp)
    call check(.not. cert%certified, 'negative bounds are rejected')
    print '(a)', 'PASS resonant surface certificate'

contains

    subroutine check(ok, label)
        logical, intent(in) :: ok
        character(*), intent(in) :: label
        if (ok) return
        print '(a,a,a,es10.3)', 'FAIL ', label, ' at h = ', h
        error stop 1
    end subroutine check

    pure real(dp) function wiener(a)
        complex(dp), intent(in) :: a(-nk:nk)
        wiener = sum(abs(a))
    end function wiener

    pure function force(delta, a) result(f)
        real(dp), intent(in) :: delta
        complex(dp), intent(in) :: a(-nk:nk)
        complex(dp) :: f(-nk:nk), conv
        integer :: k, j
        do k = -nk, nk
            conv = 0
            do j = max(-nk, k - nk), min(nk, k + nk)
                conv = conv + a(j)*a(k - j)
            end do
            f(k) = cmplx(0.0_dp, k, dp)*(delta*a(k) + 0.5_dp*mu*conv)
        end do
        ! eps m sin u
        f(1) = f(1) - eps*m/cmplx(0.0_dp, 2.0_dp, dp)
        f(-1) = f(-1) + eps*m/cmplx(0.0_dp, 2.0_dp, dp)
    end function force

    subroutine newton(delta, a, converged, iterations)
        real(dp), intent(in) :: delta
        complex(dp), intent(inout) :: a(-nk:nk)
        logical, intent(out) :: converged
        integer, intent(out) :: iterations
        complex(dp) :: f(-nk:nk), rhs(2*nk, 1)
        complex(dp), allocatable :: jac(:, :)
        integer :: piv(2*nk), info, k, l, row, col
        interface
            subroutine zgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
                import :: dp
                integer, intent(in) :: n, nrhs, lda, ldb
                complex(dp), intent(inout) :: a(lda, *), b(ldb, *)
                integer, intent(out) :: ipiv(*), info
            end subroutine zgesv
        end interface

        allocate (jac(2*nk, 2*nk))
        converged = .false.
        do iterations = 0, 40
            f = force(delta, a)
            if (wiener(f) < 1.0e-13_dp) then
                converged = .true.
                return
            end if
            if (.not. wiener(f) < 1.0e3_dp) return
            row = 0
            do k = -nk, nk
                if (k == 0) cycle
                row = row + 1
                rhs(row, 1) = f(k)
                col = 0
                do l = -nk, nk
                    if (l == 0) cycle
                    col = col + 1
                    jac(row, col) = 0
                    if (abs(k - l) <= nk) jac(row, col) = cmplx(0.0_dp, k, dp)*mu*a(k - l)
                    if (k == l) jac(row, col) = jac(row, col) + cmplx(0.0_dp, k, dp)*delta
                end do
            end do
            call zgesv(2*nk, 1, jac, 2*nk, piv, rhs, 2*nk, info)
            if (info /= 0) return
            a(-nk:-1) = a(-nk:-1) - rhs(1:nk, 1)
            a(1:nk) = a(1:nk) - rhs(nk + 1:2*nk, 1)
        end do
    end subroutine newton

    !> Zero-mean closed form by midpoint quadrature and bisection on C.
    subroutine closed_form(delta, a, exists)
        real(dp), intent(in) :: delta
        complex(dp), intent(out) :: a(-nk:nk)
        logical, intent(out) :: exists
        real(dp) :: amp, lo, hi, mid, u, psi(nq)
        integer :: it, k, q

        amp = 2*mu*eps*m
        a = 0
        exists = mean_flux(delta, amp, amp) <= 0
        if (.not. exists) return
        lo = amp
        hi = amp + 10*delta**2
        do it = 1, 200
            mid = 0.5_dp*(lo + hi)
            if (mean_flux(delta, amp, mid) <= 0) then
                lo = mid
            else
                hi = mid
            end if
        end do
        do q = 1, nq
            u = 2*pi*(q - 0.5_dp)/nq
            psi(q) = (-delta + sqrt(max(lo - amp*cos(u), 0.0_dp)))/mu
        end do
        do k = 1, nk
            do q = 1, nq
                u = 2*pi*(q - 0.5_dp)/nq
                a(k) = a(k) + psi(q)*cos(k*u)/nq
            end do
            a(-k) = a(k)
        end do
    end subroutine closed_form

    pure real(dp) function mean_flux(delta, amp, cc)
        real(dp), intent(in) :: delta, amp, cc
        integer :: p
        mean_flux = 0
        do p = 1, nq
            mean_flux = mean_flux + (-delta + sqrt(max(cc - amp*cos(2*pi*(p - 0.5_dp)/nq), 0.0_dp)))/(mu*nq)
        end do
    end function mean_flux

end program test_resonant_surface_certificate
