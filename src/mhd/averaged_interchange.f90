module milca_averaged_interchange
    ! Ideal interchange stability of a straight stellarator cylinder whose
    ! helical field-line curvature is averaged (Greene-Johnson): the reduced
    ! MHD model of Carreras et al., Phys. Plasmas 8, 990 (2001), Eqs. 2-9.
    ! The equilibrium is current-free, the transform iota(r) is that of the
    ! averaged helical field and the curvature is Eq. 7,
    ! d Omega/dr = eps^2 M (4 r iota + r^2 iota'). Lengths are in units of the
    ! minor radius a, growth rates in units of tau = R0 sqrt(mu0 rho)/B0 and
    ! the pressure in units of p(0), so that beta0 = 2 mu0 p(0)/B0^2 and eps
    ! cancel from the drive D_s = -(beta0/2 eps^2) p' Omega' of Eq. 9.
    !
    ! For a single helicity Phi(r) exp(i(m theta - n z/R0)), F = n - m iota,
    ! Eq. 9 is the Euler-Lagrange equation of
    !     gamma^2 K(Phi) = beta0 P(Phi) - B(Phi),
    !     K = int (r Phi'^2 + m^2 Phi^2/r) dr,
    !     B = int (r ((F Phi)')^2 + m^2 F^2 Phi^2/r) dr,
    !     beta0 P = int m^2 D_s Phi^2/r dr,
    ! with K and B positive. The form follows from Eqs. 2-6 linearised about a
    ! current-free state; expanding (F Phi)' reproduces the coefficients
    ! (m iota'/r + m iota'') F of Eq. 9. The critical beta is the least
    ! beta0 with min (B - beta0 P) = 0, the largest eigenvalue mu of
    ! P x = mu B x (beta_c = 1/mu): the marginal point itself, with no growth
    ! rate extrapolated. At the marginal point the ideal displacement may jump
    ! across the resonant surface F = 0; the space may therefore be split
    ! there (B and P stay finite, K would not).
    !
    ! Pressure: p0 = 1 - r^2 flattened at the radii r_k by Eq. 8,
    ! p = p0 - sum_k p0'(r_k) (r^2 - r_k^2)/(2 r_k) exp(-(r - r_k)^2/(2 W_k^2)),
    ! normalised to p(0) = 1. Transform: iota = sum_j c_j r^(2j-2).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_legendre_ab
    implicit none
    private
    public :: averaged_cylinder_t, averaged_profile, averaged_forms
    public :: averaged_growth_rate, averaged_critical_beta

    type :: averaged_cylinder_t
        integer :: m = 1, n = 0
        !> Number of toroidal field periods M of Eq. 7.
        integer :: periods = 1
        real(dp), allocatable :: iota_coefficients(:)
        !> Flat spots of Eq. 8: radii r_k and Gaussian widths W_k.
        real(dp), allocatable :: spot_radius(:), spot_width(:)
    end type averaged_cylinder_t

    !> Band forms of one discretization, upper storage ab(kd+1+i-j, j).
    type, public :: averaged_forms_t
        integer :: ndof = 0, kd = 0
        real(dp), allocatable :: kinetic(:, :), bending(:, :), drive(:, :)
        !> d drive / d W_1 (only when requested).
        real(dp), allocatable :: drive_width(:, :)
    end type averaged_forms_t
contains
    pure subroutine averaged_profile(c, r, iota, iotap, drive, drive_width)
        ! iota, iota' and the drive per unit beta0, m^2-free:
        ! d(r) = D_s/beta0 = -(1/2) p' M (4 r iota + r^2 iota'), and its
        ! derivative with respect to the width of the first flat spot.
        type(averaged_cylinder_t), intent(in) :: c
        real(dp), intent(in) :: r
        real(dp), intent(out) :: iota, iotap, drive
        real(dp), intent(out), optional :: drive_width
        real(dp) :: x, dp0, dpw, e, w, rk, ds, axis, daxis
        integer :: j, k
        iota = 0; iotap = 0
        do j = size(c%iota_coefficients), 1, -1
            iota = iota*r*r + c%iota_coefficients(j)
        end do
        do j = size(c%iota_coefficients), 2, -1
            iotap = iotap*r*r + 2*(j - 1)*c%iota_coefficients(j)
        end do
        iotap = iotap*r
        ! p0 = 1 - r^2 with p0'(r_k) = -2 r_k: the spot term is
        ! (r^2 - r_k^2) exp(-(r - r_k)^2/(2 W_k^2)).
        dp0 = -2*r; axis = 1; dpw = 0; daxis = 0
        if (allocated(c%spot_radius)) then
            do k = 1, size(c%spot_radius)
                rk = c%spot_radius(k); w = c%spot_width(k); x = r - rk
                e = exp(-x*x/(2*w*w))
                ds = 2*r*e - (r*r - rk*rk)*x/(w*w)*e
                dp0 = dp0 + ds
                axis = axis - rk*rk*exp(-rk*rk/(2*w*w))
                if (k == 1) then
                    ! d e/dW = e x^2/W^3
                    dpw = 2*r*e*x*x/w**3 - (r*r - rk*rk)*(-2*x/w**3 &
                        + x/(w*w)*x*x/w**3)*e
                    daxis = -rk*rk*exp(-rk*rk/(2*w*w))*rk*rk/w**3
                end if
            end do
        end if
        drive = -0.5_dp*dp0/axis*c%periods*(4*r*iota + r*r*iotap)
        if (present(drive_width)) drive_width = -0.5_dp*(dpw/axis &
            - dp0*daxis/axis**2)*c%periods*(4*r*iota + r*r*iotap)
    end subroutine averaged_profile

    subroutine averaged_forms(c, edges, degree, forms, status, split, &
            edge_log_derivative, width_derivative)
        ! Continuous Lagrange elements of the given degree (Chebyshev-Lobatto
        ! nodes) on edges(0) = 0 < ... < edges(ne). Phi vanishes on the axis
        ! and, by default, at the last edge. With split = k the space is
        ! discontinuous at edges(k). With edge_log_derivative = kappa the
        ! last edge is free and carries r Phi'/Phi = kappa (matching to an
        ! outer solution); the boundary terms of K and B are then included.
        type(averaged_cylinder_t), intent(in) :: c
        real(dp), intent(in) :: edges(0:)
        integer, intent(in) :: degree
        type(averaged_forms_t), intent(out) :: forms
        integer, intent(out) :: status
        integer, intent(in), optional :: split
        real(dp), intent(in), optional :: edge_log_derivative
        logical, intent(in), optional :: width_derivative
        real(dp), allocatable :: xq(:), wq(:)
        real(dp) :: nodes(0:degree), phi(0:degree), dphi(0:degree)
        real(dp) :: r, w, iota, iotap, d, dw, f, fp, a, b, kap
        integer :: ne, e, q, i, j, gi, gj, cut, nq, last, dof(0:degree)
        logical :: robin, deriv
        status = 1
        ne = size(edges) - 1
        if (degree < 1 .or. ne < 1 .or. c%m < 1) return
        if (abs(edges(0)) > 0 .or. any(edges(1:) <= edges(:ne-1))) return
        if (.not. allocated(c%iota_coefficients)) return
        cut = -1
        if (present(split)) cut = split
        if (cut == 0 .or. cut >= ne) return
        robin = present(edge_log_derivative)
        deriv = .false.
        if (present(width_derivative)) deriv = width_derivative
        if (deriv) then
            if (.not. allocated(c%spot_radius)) return
            if (size(c%spot_radius) < 1) return
        end if
        do i = 0, degree
            nodes(i) = -cos(acos(-1.0_dp)*i/degree)
        end do
        ! Global node g = e*degree + k (+1 beyond the split); node 0 (axis)
        ! is constrained, and the last node unless robin.
        last = ne*degree + merge(1, 0, cut > 0)
        forms%ndof = last - merge(0, 1, robin)
        forms%kd = degree
        allocate(forms%kinetic(degree + 1, forms%ndof), &
            forms%bending(degree + 1, forms%ndof), &
            forms%drive(degree + 1, forms%ndof))
        forms%kinetic = 0; forms%bending = 0; forms%drive = 0
        if (deriv) then
            allocate(forms%drive_width(degree + 1, forms%ndof))
            forms%drive_width = 0
        end if
        nq = degree + 4
        allocate(xq(nq), wq(nq))
        do e = 1, ne
            do i = 0, degree
                dof(i) = (e - 1)*degree + i
                if (cut > 0 .and. e > cut) dof(i) = dof(i) + 1
                if (dof(i) > forms%ndof) dof(i) = 0
            end do
            call gauss_legendre_ab(nq, edges(e - 1), edges(e), xq, wq)
            do q = 1, nq
                r = xq(q); w = wq(q)
                call lagrange(nodes, 2*(r - edges(e - 1))/(edges(e) &
                    - edges(e - 1)) - 1, phi, dphi)
                dphi = dphi*2/(edges(e) - edges(e - 1))
                if (deriv) then
                    call averaged_profile(c, r, iota, iotap, d, dw)
                else
                    call averaged_profile(c, r, iota, iotap, d)
                end if
                f = c%n - c%m*iota; fp = -c%m*iotap
                do j = 0, degree
                    gj = dof(j)
                    if (gj == 0) cycle
                    do i = 0, degree
                        gi = dof(i)
                        if (gi == 0 .or. gi > gj) cycle
                        a = r*dphi(i)*dphi(j) + c%m**2*phi(i)*phi(j)/r
                        b = r*(fp*phi(i) + f*dphi(i))*(fp*phi(j) + f*dphi(j)) &
                            + c%m**2*f*f*phi(i)*phi(j)/r
                        forms%kinetic(degree + 1 + gi - gj, gj) = &
                            forms%kinetic(degree + 1 + gi - gj, gj) + w*a
                        forms%bending(degree + 1 + gi - gj, gj) = &
                            forms%bending(degree + 1 + gi - gj, gj) + w*b
                        forms%drive(degree + 1 + gi - gj, gj) = &
                            forms%drive(degree + 1 + gi - gj, gj) &
                            + w*c%m**2*d*phi(i)*phi(j)/r
                        if (deriv) forms%drive_width(degree + 1 + gi - gj, gj) &
                            = forms%drive_width(degree + 1 + gi - gj, gj) &
                            + w*c%m**2*dw*phi(i)*phi(j)/r
                    end do
                end do
            end do
        end do
        if (robin) then
            ! Boundary terms of the integrations by parts at r = r_e with
            ! r Phi' = kappa Phi: K - kappa Phi^2, B - (kappa F^2 + r F F') Phi^2.
            kap = edge_log_derivative; r = edges(ne)
            call averaged_profile(c, r, iota, iotap, d)
            f = c%n - c%m*iota; fp = -c%m*iotap
            forms%kinetic(degree + 1, forms%ndof) = &
                forms%kinetic(degree + 1, forms%ndof) - kap
            forms%bending(degree + 1, forms%ndof) = &
                forms%bending(degree + 1, forms%ndof) - (kap*f*f + r*f*fp)
        end if
        status = 0
    contains
        pure subroutine lagrange(x, s, v, dv)
            real(dp), intent(in) :: x(0:), s
            real(dp), intent(out) :: v(0:), dv(0:)
            integer :: k, l, o
            real(dp) :: t
            do k = 0, size(x) - 1
                v(k) = 1; dv(k) = 0
                do l = 0, size(x) - 1
                    if (l == k) cycle
                    v(k) = v(k)*(s - x(l))/(x(k) - x(l))
                    t = 1/(x(k) - x(l))
                    do o = 0, size(x) - 1
                        if (o == k .or. o == l) cycle
                        t = t*(s - x(o))/(x(k) - x(o))
                    end do
                    dv(k) = dv(k) + t
                end do
            end do
        end subroutine lagrange
    end subroutine averaged_forms

    subroutine averaged_growth_rate(forms, beta, gamma2, mode, status)
        ! Largest gamma^2 of (beta P - B) x = gamma^2 K x (gamma^2 < 0: stable).
        type(averaged_forms_t), intent(in) :: forms
        real(dp), intent(in) :: beta
        real(dp), intent(out) :: gamma2
        real(dp), intent(out) :: mode(:)
        integer, intent(out) :: status
        call largest(beta*forms%drive - forms%bending, forms%kinetic, &
            forms%kd, gamma2, mode, status)
    end subroutine averaged_growth_rate

    subroutine averaged_critical_beta(forms, beta_c, mode, status, dbeta_dwidth)
        ! beta_c = 1/mu_max of P x = mu B x. With the width derivative of
        ! the drive assembled, d beta_c/d W_1 = -beta_c^2 x^T P_W x for
        ! x^T B x = 1 (Hellmann-Feynman; the eigenvalue is simple).
        type(averaged_forms_t), intent(in) :: forms
        real(dp), intent(out) :: beta_c
        real(dp), intent(out) :: mode(:)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: dbeta_dwidth
        real(dp) :: mu
        call largest(forms%drive, forms%bending, forms%kd, mu, mode, status)
        if (status /= 0) return
        if (.not. (mu > 0)) then
            status = 2
            return
        end if
        beta_c = 1/mu
        if (present(dbeta_dwidth)) then
            if (.not. allocated(forms%drive_width)) then
                status = 3
                return
            end if
            dbeta_dwidth = -beta_c**2*band_quadratic(forms%drive_width, &
                forms%kd, mode)
        end if
    end subroutine averaged_critical_beta

    subroutine largest(a, b, kd, lambda, x, status)
        ! Largest eigenvalue of the symmetric-definite band pencil (a, b):
        ! lambda = inf { s : s b - a positive definite }, bisected on the
        ! success of the band Cholesky factorization (Sylvester), then the
        ! b-normalised vector by inverse iteration with the band LU of
        ! a - sigma b and lambda as its Rayleigh quotient.
        real(dp), intent(in) :: a(:, :), b(:, :)
        integer, intent(in) :: kd
        real(dp), intent(out) :: lambda, x(:)
        integer, intent(out) :: status
        real(dp), allocatable :: lu(:, :), y(:, :)
        real(dp) :: lo, hi, mid, sigma, scale, step
        integer, allocatable :: piv(:)
        integer :: n, info, it, i, j
        interface
            subroutine dgbsv(n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
                import :: dp
                integer, intent(in) :: n, kl, ku, nrhs, ldab, ldb
                real(dp), intent(inout) :: ab(ldab, *), b(ldb, *)
                integer, intent(out) :: ipiv(*), info
            end subroutine dgbsv
        end interface
        n = size(a, 2)
        status = 1
        if (size(x) /= n .or. n < 1) return
        ! Bracket: hi with hi b - a definite, lo without.
        step = 1
        hi = 0
        do it = 1, 200
            if (definite(hi)) exit
            hi = hi + step; step = 2*step
        end do
        if (.not. definite(hi)) return
        step = 1
        lo = hi - step
        do it = 1, 200
            if (.not. definite(lo)) exit
            hi = lo; step = 2*step; lo = hi - step
        end do
        if (definite(lo)) return
        do it = 1, 200
            mid = 0.5_dp*(lo + hi)
            if (mid <= lo .or. mid >= hi) exit
            if (definite(mid)) then
                hi = mid
            else
                lo = mid
            end if
            if (hi - lo <= 1.0e-13_dp*max(abs(hi), abs(lo))) exit
        end do
        sigma = hi + 1.0e-12_dp*max(abs(hi), tiny(1.0_dp))
        allocate(lu(3*kd + 1, n), piv(n), y(n, 1))
        x = 1
        do it = 1, 3
            lu = 0
            do j = 1, n
                do i = max(1, j - kd), j
                    lu(2*kd + 1 + i - j, j) = a(kd + 1 + i - j, j) &
                        - sigma*b(kd + 1 + i - j, j)
                    lu(2*kd + 1 + j - i, i) = lu(2*kd + 1 + i - j, j)
                end do
            end do
            y(:, 1) = band_times(b, kd, x)
            call dgbsv(n, kd, kd, 1, lu, 3*kd + 1, piv, y, n, info)
            if (info /= 0) then
                status = 3
                return
            end if
            scale = sqrt(band_quadratic(b, kd, y(:, 1)))
            x = y(:, 1)/scale
        end do
        lambda = band_quadratic(a, kd, x)
        if (lambda < lo .or. lambda > sigma) lambda = hi
        status = 0
    contains
        logical function definite(s)
            real(dp), intent(in) :: s
            real(dp) :: c(kd + 1, n)
            integer :: ok
            interface
                subroutine dpbtrf(uplo, n, kd, ab, ldab, info)
                    import :: dp
                    character, intent(in) :: uplo
                    integer, intent(in) :: n, kd, ldab
                    real(dp), intent(inout) :: ab(ldab, *)
                    integer, intent(out) :: info
                end subroutine dpbtrf
            end interface
            c = s*b - a
            call dpbtrf('U', n, kd, c, kd + 1, ok)
            definite = ok == 0
        end function definite
    end subroutine largest

    pure function band_times(a, kd, x) result(y)
        real(dp), intent(in) :: a(:, :), x(:)
        integer, intent(in) :: kd
        real(dp) :: y(size(x))
        integer :: i, j
        y = 0
        do j = 1, size(x)
            do i = max(1, j - kd), j
                y(i) = y(i) + a(kd + 1 + i - j, j)*x(j)
                if (i /= j) y(j) = y(j) + a(kd + 1 + i - j, j)*x(i)
            end do
        end do
    end function band_times

    pure real(dp) function band_quadratic(a, kd, x) result(v)
        real(dp), intent(in) :: a(:, :), x(:)
        integer, intent(in) :: kd
        integer :: i, j
        v = 0
        do j = 1, size(x)
            do i = max(1, j - kd), j
                v = v + merge(1, 2, i == j)*a(kd + 1 + i - j, j)*x(i)*x(j)
            end do
        end do
    end function band_quadratic
end module milca_averaged_interchange
