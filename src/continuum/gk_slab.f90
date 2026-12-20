!> Linear electrostatic gyrokinetics of a slab with adiabatic electrons, one
!! Fourier mode (k_par, k_perp), the GK0 rung of docs/gyrokinetics.md.
!! Units: v_t = sqrt(T_i/m_i) = 1, rho_i = v_t/Omega_i = 1, so k_par is in
!! 1/rho_i and frequencies in v_t/rho_i. With b = k_perp^2, the diamagnetic
!! frequency omega_star, eta = L_n/L_T and tau = T_e/T_i the non-adiabatic
!! ion response h obeys
!!   (omega - k_par v_par) h = (omega - omega_T) F J0 phi,
!!   omega_T = omega_star (1 + eta (v^2/2 - 3/2)),
!!   (1 + 1/tau) phi = int J0 h d^3v,      phi = e phi/T_i,
!! and, in g = h - F J0 phi,
!!   omega g = k_par v_par (g + F J0 phi) - omega_T F J0 phi,
!!   phi = int J0 g/(1 + 1/tau - Gamma0).
!! gk_slab_eigen discretises g on Gauss-Hermite nodes in v_par = sqrt(2) x and
!! Gauss-Laguerre nodes in y = v_perp^2/2 (Maxwellian weights), so Gamma0 is
!! the same quadrature of F J0^2. gk_slab_root is the Newton root of the
!! dispersion relation
!!   D = 1 + 1/tau - omega Gamma0 I0 + omega_star ((1 - 3 eta/2) Gamma0 I0
!!       + eta Gamma0 I2 + eta (Gamma0 - b (Gamma0 - Gamma1)) I0),
!!   I0 = -Z(zeta)/(sqrt(2) k_par), I2 = -zeta (1 + zeta Z)/(sqrt(2) k_par),
!!   zeta = omega/(sqrt(2) k_par), Gamma_n = exp(-b) I_n(b).
module milca_gk_slab
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_hermite, gauss_gen_laguerre
    use fortnum_lapack_geev, only: fortnum_zgeev
    use fortnum_lapack_lu, only: fortnum_zgesv
    use fortnum_special_bessel, only: bessel_in_scaled
    use milca_vlasov_response, only: plasma_dispersion
    implicit none
    private
    public :: gk_slab_t, gk_slab_eigen, gk_slab_root, gk_slab_dispersion, gk_slab_response
    real(dp), parameter :: pi = 4*atan(1.0_dp)

    type :: gk_slab_t
        real(dp) :: k_par = 1, b = 0, omega_star = 0, eta = 0, tau = 1
    end type
contains
    !> All eigenvalues of the discrete operator with npar Hermite and nperp
    !> Laguerre nodes.
    subroutine gk_slab_eigen(p, npar, nperp, omega, status)
        type(gk_slab_t), intent(in) :: p
        integer, intent(in) :: npar, nperp
        complex(dp), allocatable, intent(out) :: omega(:)
        integer, intent(out) :: status
        complex(dp), allocatable :: a(:, :), work(:)
        complex(dp) :: dummy(1, 1)
        real(dp), allocatable :: rwork(:), wt(:), jv(:)
        real(dp) :: den
        integer :: n
        call slab_operator(p, npar, nperp, a, wt, jv, den)
        n = size(a, 1)
        allocate (work(4*n), rwork(2*n))
        allocate (omega(n))
        call fortnum_zgeev('N', 'N', n, a, n, omega, dummy, 1, dummy, 1, work, size(work), &
            rwork, status)
    end subroutine gk_slab_eigen

    !> Operator A of omega g = A g, the quadrature weights wt (Maxwellian
    !> included) and J0 at the nodes, and den = 1 + 1/tau - Gamma0, so that
    !> phi = sum(wt J0 g)/den.
    subroutine slab_operator(p, npar, nperp, a, wt, jv, den)
        type(gk_slab_t), intent(in) :: p
        integer, intent(in) :: npar, nperp
        complex(dp), allocatable, intent(out) :: a(:, :)
        real(dp), allocatable, intent(out) :: wt(:), jv(:)
        real(dp), intent(out) :: den
        real(dp) :: x(npar), wx(npar), y(nperp), wy(nperp), j0(nperp)
        real(dp), allocatable :: v(:), om(:)
        integer :: n, i, j, k, l
        call gauss_hermite(npar, x, wx)
        call gauss_gen_laguerre(nperp, 0.0_dp, y, wy)
        wx = wx/sqrt(pi)
        j0 = bessel_j0(sqrt(2*p%b*y))
        den = 1 + 1/p%tau - sum(wy*j0**2)
        n = npar*nperp
        allocate (v(n), jv(n), wt(n), om(n), a(n, n))
        do j = 1, nperp
            do i = 1, npar
                k = i + npar*(j - 1)
                v(k) = sqrt(2.0_dp)*x(i)
                wt(k) = wx(i)*wy(j)
                jv(k) = j0(j)
                om(k) = p%omega_star*(1 + p%eta*(x(i)**2 + y(j) - 1.5_dp))
            end do
        end do
        ! The weights carry the Maxwellian, so F = 1 at the nodes.
        do l = 1, n
            do k = 1, n
                a(k, l) = (p%k_par*v(k) - om(k))*jv(k)*wt(l)*jv(l)/den
            end do
            a(l, l) = a(l, l) + p%k_par*v(l)
        end do
    end subroutine slab_operator

    !> phi(t) = sum(wt J0 g(t))/den of the initial value g(0) = J0 (a density
    !> perturbation with Maxwellian velocities), exactly through the eigen
    !> decomposition g(t) = V exp(-i Lambda t) V^-1 g(0).
    subroutine gk_slab_response(p, npar, nperp, t, phi, status)
        type(gk_slab_t), intent(in) :: p
        integer, intent(in) :: npar, nperp
        real(dp), intent(in) :: t(:)
        complex(dp), intent(out) :: phi(:)
        integer, intent(out) :: status
        complex(dp), allocatable :: a(:, :), vr(:, :), lam(:), c(:, :), work(:), proj(:)
        complex(dp) :: dummy(1, 1)
        real(dp), allocatable :: wt(:), jv(:), rwork(:)
        integer, allocatable :: ipiv(:)
        real(dp) :: den
        integer :: n, m
        call slab_operator(p, npar, nperp, a, wt, jv, den)
        n = size(a, 1)
        allocate (vr(n, n), lam(n), c(n, 1), work(4*n), rwork(2*n), ipiv(n), proj(n))
        call fortnum_zgeev('N', 'V', n, a, n, lam, dummy, 1, vr, n, work, size(work), &
            rwork, status)
        if (status /= 0) return
        proj = matmul(wt*jv, vr)/den
        c(:, 1) = jv
        a = vr
        call fortnum_zgesv(n, 1, a, n, ipiv, c, n, status)
        if (status /= 0) return
        do m = 1, size(t)
            phi(m) = sum(proj*c(:, 1)*exp(-(0, 1)*lam*t(m)))
        end do
    end subroutine gk_slab_response

    !> D(omega) of the dispersion relation.
    complex(dp) function gk_slab_dispersion(p, omega) result(d)
        type(gk_slab_t), intent(in) :: p
        complex(dp), intent(in) :: omega
        complex(dp) :: zeta, z, dz, i0, i2
        real(dp) :: g0, g1
        zeta = omega/(sqrt(2.0_dp)*p%k_par)
        call plasma_dispersion(zeta, z, dz)
        i0 = -z/(sqrt(2.0_dp)*p%k_par)
        i2 = -zeta*(1 + zeta*z)/(sqrt(2.0_dp)*p%k_par)
        g0 = bessel_in_scaled(0, p%b); g1 = bessel_in_scaled(1, p%b)
        d = 1 + 1/p%tau - omega*g0*i0 + p%omega_star*((1 - 1.5_dp*p%eta)*g0*i0 &
            + p%eta*g0*i2 + p%eta*(g0 - p%b*(g0 - g1))*i0)
    end function gk_slab_dispersion

    !> Newton root of D from omega, with a central difference for D'.
    subroutine gk_slab_root(p, omega, status)
        type(gk_slab_t), intent(in) :: p
        complex(dp), intent(inout) :: omega
        integer, intent(out) :: status
        complex(dp) :: d, dd, step
        real(dp) :: h
        integer :: it
        status = 1
        do it = 1, 60
            d = gk_slab_dispersion(p, omega)
            h = 1e-6_dp*max(1.0_dp, abs(omega))
            dd = (gk_slab_dispersion(p, omega + h) - gk_slab_dispersion(p, omega - h))/(2*h)
            step = d/dd
            omega = omega - step
            if (abs(step) <= 1e-14_dp*max(1.0_dp, abs(omega))) then
                status = 0
                return
            end if
        end do
    end subroutine gk_slab_root
end module milca_gk_slab
