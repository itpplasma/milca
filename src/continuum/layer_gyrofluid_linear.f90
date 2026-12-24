!> Linear response of the gyrofluid layer model to a radially constant B_r
!> at one rational surface (stage LG1 of docs/layer-gyrofluid.md). SI.
!>
!> Slab x = r - r_s on the periodic window [-L, L), profiles frozen at the
!> surface, k_par(x) = k_par' (L/pi) sin(pi x/L), perturbations
!> exp(i k_s y - i wt t) with wt the frequency in the frame of the
!> equilibrium E x B flow. At each x the four parallel electron moments
!> respond to B_r, to phi_e = Gamma_1e Phi in the parallel force and in the
!> E x B convection, and to Omega_e = Gamma_2e Phi. Quasi-neutrality,
!>     Gamma_1e N_e + (n0/T_e) Gamma_2e Theta_e + (e n0/T_e)(1 - Gamma_0e) Phi
!>       + (e n0/T_i) [P + (f_n w_n - f_T w_T)/wt] Phi + (eps0/e) k_perp^2 Phi = 0,
!> is solved in the Fourier basis exp(i k_l x), k_l = pi l/L, where the
!> operators are diagonal and the products with functions of x are
!> convolutions with their discrete Fourier coefficients.
module milca_layer_gyrofluid_linear
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_species, only: qe => elementary_charge_si, electron_mass_si
    use milca_layer_gyrofluid_closure, only: lg_ion_response
    use milca_layer_gyrofluid_leaves, only: gyrofluid_electron_operators, &
        gyrofluid_electron_moments
    implicit none
    private
    public :: lg_surface_t, lg_electron_point_t, lg_electron_point, lg_linear_response, &
        lg_layer_current
    integer, parameter, public :: LG_OK = 0, LG_BAD_INPUT = 1, LG_SINGULAR = 2
    real(dp), parameter, public :: lg_epsilon0 = 8.8541878128e-12_dp
    real(dp), parameter, public :: lg_deuteron_mass = 3.3435837768e-27_dp
    !> Weight of the Theta_e advection in the electron temperature equation.
    real(dp), parameter, public :: lg_electron_c = 2

    real(dp), parameter :: pi = 4*atan(1.0_dp)
    complex(dp), parameter :: iu = (0.0_dp, 1.0_dp)

    !> Values at the rational surface: density [m^-3], temperatures [J],
    !> their radial derivatives, B0 [T], electron collision frequency [1/s],
    !> k_s [1/m], dkpar = d k_par/dx [1/m^2], masses [kg]. Ions of charge e.
    type :: lg_surface_t
        real(dp) :: n0 = 0, te = 0, ti = 0, dn = 0, dte = 0, dti = 0
        real(dp) :: b0 = 0, nu = 0, ks = 0, dkpar = 0
        real(dp) :: me = electron_mass_si, mi = lg_deuteron_mass
    end type

    !> J_par = alpha beta_r + gamma_f phi_f + gamma_c phi_c + gamma_o Omega_e,
    !> N_e   = a_n beta_r + g_f phi_f + g_c phi_c + g_o Omega_e
    !> at one x: beta_r = B_r/B0, phi_f the potential of the parallel force,
    !> phi_c the one of the E x B convection.
    type :: lg_electron_point_t
        complex(dp) :: alpha = 0, gamma_f = 0, gamma_c = 0, gamma_o = 0
        complex(dp) :: a_n = 0, g_f = 0, g_c = 0, g_o = 0
    end type

    interface
        subroutine zgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
            import :: dp
            integer, intent(in) :: n, nrhs, lda, ldb
            complex(dp), intent(inout) :: a(lda, *), b(ldb, *)
            integer, intent(out) :: ipiv(*), info
        end subroutine
    end interface
contains
    pure logical function valid(s, wt)
        type(lg_surface_t), intent(in) :: s
        real(dp), intent(in) :: wt
        valid = s%n0 > 0 .and. s%te > 0 .and. s%ti > 0 .and. s%b0 > 0 .and. s%nu >= 0 &
                .and. s%me > 0 .and. s%mi > 0 .and. abs(s%ks) > 0 .and. abs(wt) > 0
    end function

    subroutine lg_electron_point(s, kpar, wt, p, status)
        type(lg_surface_t), intent(in) :: s
        real(dp), intent(in) :: kpar, wt
        type(lg_electron_point_t), intent(out) :: p
        integer, intent(out) :: status
        real(dp) :: m11i, m12i, m21i, m22r, m22i, m23i, m32i, m33i, m34i, m43i, m44r, m44i
        real(dp) :: sb2, sb4, sf2i, sc1i, sc3i, so1i
        real(dp) :: vt, col(4), row(4)
        complex(dp) :: a(4, 4), r(4, 4)
        integer :: ipiv(4), info, i

        status = LG_BAD_INPUT
        if (.not. valid(s, wt)) return
        call gyrofluid_electron_moments(kpar, wt, s%nu, s%n0, s%te, s%dn, s%dte, s%b0, s%ks, &
            s%me, qe, m11i, m12i, m21i, m22r, m22i, m23i, m32i, m33i, m34i, m43i, m44r, m44i, &
            sb2, sb4, sf2i, sc1i, sc3i, so1i)
        a = 0
        a(1, 1) = iu*m11i; a(1, 2) = iu*m12i
        a(2, 1) = iu*m21i; a(2, 2) = cmplx(m22r, m22i, dp); a(2, 3) = iu*m23i
        a(3, 2) = iu*m32i; a(3, 3) = iu*m33i; a(3, 4) = iu*m34i
        a(4, 3) = iu*m43i; a(4, 4) = cmplx(m44r, m44i, dp)
        r = 0
        r(2, 1) = sb2; r(4, 1) = sb4
        r(2, 2) = iu*sf2i
        r(1, 3) = iu*sc1i; r(3, 3) = iu*sc3i
        r(1, 4) = iu*so1i
        ! Units n0, v_T, T_e, n0 T_e v_T for (N_e, u, T, q): all entries of
        ! the scaled matrix are frequencies.
        vt = sqrt(s%te/s%me)
        col = [s%n0, vt, s%te, s%n0*s%te*vt]
        row = [1/s%n0, 1/(s%me*s%n0*vt), 1/(s%n0*s%te), 1/(s%n0*s%te*vt)]
        do i = 1, 4
            a(i, :) = row(i)*a(i, :)*col
            r(i, :) = row(i)*r(i, :)
        end do
        call zgesv(4, 4, a, 4, ipiv, r, 4, info)
        status = LG_SINGULAR
        if (info /= 0) return
        do i = 1, 4
            r(i, :) = col(i)*r(i, :)
        end do
        p%a_n = r(1, 1); p%g_f = r(1, 2); p%g_c = r(1, 3); p%g_o = r(1, 4)
        p%alpha = -qe*s%n0*r(2, 1); p%gamma_f = -qe*s%n0*r(2, 2)
        p%gamma_c = -qe*s%n0*r(2, 3); p%gamma_o = -qe*s%n0*r(2, 4)
        status = LG_OK
    end subroutine

    !> x(n) [m], Phi [V/T] and J_par [A m^-2 T^-1] per unit B_r on the window
    !> of half width half; n even.
    subroutine lg_linear_response(s, wt, half, n, x, phi, jpar, status)
        type(lg_surface_t), intent(in) :: s
        real(dp), intent(in) :: wt, half
        integer, intent(in) :: n
        real(dp), intent(out) :: x(n)
        complex(dp), intent(out) :: phi(n), jpar(n)
        integer, intent(out) :: status
        type(lg_electron_point_t) :: p
        complex(dp), allocatable :: a(:, :), rhs(:, :), phase(:)
        complex(dp) :: an(n), gfc(n), go(n), alpha(n), cfc(n), co(n)
        complex(dp) :: anh(0:n - 1), gfch(0:n - 1), goh(0:n - 1), m1(n), m2(n), md(n)
        complex(dp) :: vr, theta, f1(n), f2(n)
        real(dp) :: k2, b, be, pp, fn, ft, g0e, g1e, g2e, wn, wtemp
        integer, allocatable :: ipiv(:)
        integer :: j, l, lp, info, st

        x = 0; phi = 0; jpar = 0
        status = LG_BAD_INPUT
        if (.not. valid(s, wt) .or. half <= 0 .or. n < 4 .or. mod(n, 2) /= 0) return
        allocate (phase(0:n - 1))
        phase = [(exp(2*pi*iu*real(j, dp)/n), j=0, n - 1)]
        do j = 1, n
            x(j) = (j - 1 - n/2)*(2*half/n)
            call lg_electron_point(s, s%dkpar*half/pi*sin(pi*x(j)/half), wt, p, st)
            if (st /= LG_OK) then
                status = st
                return
            end if
            an(j) = p%a_n; gfc(j) = p%g_f + p%g_c; go(j) = p%g_o
            alpha(j) = p%alpha; cfc(j) = p%gamma_f + p%gamma_c; co(j) = p%gamma_o
        end do
        ! Fourier coefficients of the pointwise electron responses for the
        ! wave-number differences 0..n-1 (periodic in n).
        do l = 0, n - 1
            anh(l) = 0; gfch(l) = 0; goh(l) = 0
            do j = 1, n
                anh(l) = anh(l) + an(j)*conjg(phase(modulo(l*(j - 1 - n/2), n)))
                gfch(l) = gfch(l) + gfc(j)*conjg(phase(modulo(l*(j - 1 - n/2), n)))
                goh(l) = goh(l) + go(j)*conjg(phase(modulo(l*(j - 1 - n/2), n)))
            end do
        end do
        anh = anh/n; gfch = gfch/n; goh = goh/n
        vr = -iu*s%ks/s%b0
        wn = s%ks*s%ti*s%dn/(qe*s%n0*s%b0)
        wtemp = s%ks*s%dti/(qe*s%b0)
        do l = 1, n
            k2 = (pi*(l - 1 - n/2)/half)**2 + s%ks**2
            b = k2*s%ti*s%mi/(qe*s%b0)**2
            be = k2*s%te*s%me/(qe*s%b0)**2
            call lg_ion_response(b, pp, fn, ft)
            call gyrofluid_electron_operators(be, g0e, g1e, g2e)
            m1(l) = g1e; m2(l) = g2e
            theta = vr*(s%dte*g1e + (s%te*s%dn/s%n0 + lg_electron_c*s%dte)*g2e)/(iu*wt)
            md(l) = (qe*s%n0/s%te)*(1 - g0e) + (s%n0/s%te)*g2e*theta &
                    + (qe*s%n0/s%ti)*(pp + (fn*wn - ft*wtemp)/wt) + lg_epsilon0*k2/qe
        end do
        allocate (a(n, n), rhs(n, 1), ipiv(n))
        do lp = 1, n
            do l = 1, n
                a(l, lp) = m1(l)*(gfch(modulo(l - lp, n))*m1(lp) + goh(modulo(l - lp, n))*m2(lp))
            end do
            a(lp, lp) = a(lp, lp) + md(lp)
        end do
        do l = 1, n
            rhs(l, 1) = -m1(l)*anh(modulo(l - 1 - n/2, n))
        end do
        call zgesv(n, 1, a, n, ipiv, rhs, n, info)
        status = LG_SINGULAR
        if (info /= 0) return
        do j = 1, n
            phi(j) = 0; f1(j) = 0; f2(j) = 0
            do l = 1, n
                phi(j) = phi(j) + rhs(l, 1)*phase(modulo((l - 1 - n/2)*(j - 1 - n/2), n))
                f1(j) = f1(j) + m1(l)*rhs(l, 1)*phase(modulo((l - 1 - n/2)*(j - 1 - n/2), n))
                f2(j) = f2(j) + m2(l)*rhs(l, 1)*phase(modulo((l - 1 - n/2)*(j - 1 - n/2), n))
            end do
        end do
        jpar = (alpha + cfc*f1 + co*f2)/s%b0
        phi = phi/s%b0
        status = LG_OK
    end subroutine

    !> Trapezoid rule of jpar over the grid points with |x| <= width.
    pure function lg_layer_current(x, jpar, width) result(current)
        real(dp), intent(in) :: x(:), width
        complex(dp), intent(in) :: jpar(:)
        complex(dp) :: current
        integer :: j

        current = 0
        do j = 1, size(x) - 1
            if (abs(x(j)) <= width .and. abs(x(j + 1)) <= width) &
                current = current + (jpar(j) + jpar(j + 1))*(x(j + 1) - x(j))/2
        end do
    end function
end module milca_layer_gyrofluid_linear
