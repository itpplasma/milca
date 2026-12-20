!> Linear electromagnetic gyrokinetics of a uniform slab with kinetic ions
!! and electrons, one Fourier mode (k_par, k_perp): the kinetic Alfven wave
!! of the GK0 rung (docs/gyrokinetics.md). Units v_ti = rho_i = Omega_i = 1,
!! phi = e phi/T_i, A = e v_ti A_par/T_i. Species s has charge Z, mass m and
!! temperature T in units of e, m_i, T_i, thermal speed v_s = sqrt(T/m) and
!! b_s = k_perp^2 m T/Z^2. With chi = phi - v_par A the non-adiabatic part h_s
!! (per unit density) obeys
!!   (omega - k_par v_par) h_s = omega (Z/T) J0s chi F_s,
!!   sum_s Z (int J0s h_s - (Z/T) phi) = 0,
!!   k_perp^2 A = (beta_i/2) sum_s Z int v_par J0s h_s.
!! With g_s = h_s - (Z/T) J0s chi F_s this is omega g = k_par v_par (g + (Z/T)
!! J0s chi(g) F_s), where (phi, A) follow from g through a 2 x 2 system.
module milca_gk_slab_em
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_hermite, gauss_gen_laguerre
    use fortnum_lapack_geev, only: fortnum_zgeev
    use fortnum_lapack_lu, only: fortnum_zgesv
    use fortnum_special_bessel, only: bessel_in_scaled
    use milca_vlasov_response, only: plasma_dispersion
    implicit none
    private
    public :: gk_species_t, gk_em_t, gk_em_response, gk_em_dispersion, gk_em_root, gk_em_eigen
    real(dp), parameter :: pi = 4*atan(1.0_dp)

    type :: gk_species_t
        real(dp) :: z = 1, m = 1, t = 1
    end type
    type :: gk_em_t
        real(dp) :: k_par = 1, k_perp = 0.5_dp, beta_i = 0.01_dp
        !> rotation of the v_par contour, v = sqrt(2) v_s u exp(-i theta): the
        !> eigenvalues follow the Landau continuation for |arg zeta| < theta
        real(dp) :: theta = 0
        type(gk_species_t) :: s(2) = [gk_species_t(1, 1, 1), gk_species_t(-1, 1/1836.15267343_dp, 1)]
    end type
contains
    !> Response phi(t) to g_s(0) = J0s F_s Z_s (a charge-neutral density
    !> perturbation of each species), exactly through the eigen decomposition.
    subroutine gk_em_response(p, npar, nperp, t, phi, status)
        type(gk_em_t), intent(in) :: p
        integer, intent(in) :: npar(2), nperp
        real(dp), intent(in) :: t(:)
        complex(dp), intent(out) :: phi(:)
        integer, intent(out) :: status
        complex(dp), allocatable :: a(:, :), vr(:, :), lam(:), c(:, :), work(:), pp(:)
        complex(dp) :: dummy(1, 1)
        real(dp), allocatable :: rwork(:), init(:)
        complex(dp), allocatable :: fphi(:, :)
        integer, allocatable :: ipiv(:)
        integer :: n, m
        call em_operator(p, npar, nperp, a, init, fphi)
        n = size(a, 1)
        allocate (vr(n, n), lam(n), c(n, 1), work(4*n), rwork(2*n), ipiv(n), pp(n))
        call fortnum_zgeev('N', 'V', n, a, n, lam, dummy, 1, vr, n, work, size(work), &
            rwork, status)
        if (status /= 0) return
        pp = matmul(fphi(1, :), vr)
        c(:, 1) = init
        a = vr
        call fortnum_zgesv(n, 1, a, n, ipiv, c, n, status)
        if (status /= 0) return
        do m = 1, size(t)
            phi(m) = sum(pp*c(:, 1)*exp(-(0, 1)*lam*t(m)))
        end do
    end subroutine gk_em_response

    !> All eigenvalues of the operator on the (rotated) contour.
    subroutine gk_em_eigen(p, npar, nperp, omega, status)
        type(gk_em_t), intent(in) :: p
        integer, intent(in) :: npar(2), nperp
        complex(dp), allocatable, intent(out) :: omega(:)
        integer, intent(out) :: status
        complex(dp), allocatable :: a(:, :), work(:), fphi(:, :)
        complex(dp) :: dummy(1, 1)
        real(dp), allocatable :: rwork(:), init(:)
        integer :: n
        call em_operator(p, npar, nperp, a, init, fphi)
        n = size(a, 1)
        allocate (omega(n), work(4*n), rwork(2*n))
        call fortnum_zgeev('N', 'N', n, a, n, omega, dummy, 1, dummy, 1, work, size(work), &
            rwork, status)
    end subroutine gk_em_eigen

    !> Operator of omega g = A g on both species, the initial value and the
    !> rows fphi(1, :), fphi(2, :) that give phi and A from g.
    subroutine em_operator(p, npar, nperp, a, init, fphi)
        type(gk_em_t), intent(in) :: p
        integer, intent(in) :: npar(2), nperp
        complex(dp), allocatable, intent(out) :: a(:, :), fphi(:, :)
        real(dp), allocatable, intent(out) :: init(:)
        real(dp), allocatable :: x(:), wx(:)
        real(dp) :: y(nperp), wy(nperp)
        real(dp), allocatable :: j0(:), zt(:)
        integer, allocatable :: spec(:)
        complex(dp), allocatable :: v(:), w(:), r(:, :)
        complex(dp) :: mat(2, 2), inv(2, 2), det, rot
        real(dp) :: vs, rho
        integer :: n, i, j, k, l, s
        call gauss_gen_laguerre(nperp, 0.0_dp, y, wy)
        rot = exp(cmplx(0, -p%theta, dp))
        n = (npar(1) + npar(2))*nperp
        allocate (v(n), w(n), j0(n), zt(n), r(2, n), init(n), fphi(2, n), a(n, n), spec(n))
        ! With h = g + (Z/T) J0 (phi - v A) F the field equations read
        ! M (phi, A) = (-R1 g, R2 g), M from the moments of F J0^2.
        mat = 0
        k = 0
        do s = 1, 2
            if (allocated(x)) deallocate (x, wx)
            allocate (x(npar(s)), wx(npar(s)))
            call gauss_hermite(npar(s), x, wx)
            wx = wx/sqrt(pi)
            vs = sqrt(p%s(s)%t/p%s(s)%m)
            rho = sqrt(p%s(s)%m*p%s(s)%t)/abs(p%s(s)%z)
            do j = 1, nperp
                do i = 1, npar(s)
                    k = k + 1
                    spec(k) = s
                    v(k) = sqrt(2.0_dp)*vs*x(i)*rot
                    w(k) = wx(i)*wy(j)*rot*exp(-x(i)**2*(rot**2 - 1))
                    j0(k) = bessel_j0(p%k_perp*rho*sqrt(2*y(j)))
                    zt(k) = p%s(s)%z/p%s(s)%t
                    init(k) = p%s(s)%z*j0(k)
                end do
            end do
        end do
        do k = 1, n
            s = spec(k)
            ! quasineutrality row: sum Z (int J0 h) - sum Z^2/T phi = 0
            r(1, k) = p%s(s)%z*w(k)*j0(k)
            ! Ampere row: k_perp^2 A - (beta/2) sum Z int v J0 h = 0
            r(2, k) = p%beta_i/2*p%s(s)%z*w(k)*v(k)*j0(k)
            mat(1, 1) = mat(1, 1) + p%s(s)%z*zt(k)*w(k)*j0(k)**2
            mat(1, 2) = mat(1, 2) - p%s(s)%z*zt(k)*w(k)*j0(k)**2*v(k)
            mat(2, 1) = mat(2, 1) - p%beta_i/2*p%s(s)%z*zt(k)*w(k)*v(k)*j0(k)**2
            mat(2, 2) = mat(2, 2) + p%beta_i/2*p%s(s)%z*zt(k)*w(k)*v(k)**2*j0(k)**2
        end do
        mat(1, 1) = mat(1, 1) - sum(p%s%z**2/p%s%t)
        mat(2, 2) = mat(2, 2) + p%k_perp**2
        det = mat(1, 1)*mat(2, 2) - mat(1, 2)*mat(2, 1)
        inv = reshape([mat(2, 2), -mat(2, 1), -mat(1, 2), mat(1, 1)], [2, 2])/det
        fphi(1, :) = -inv(1, 1)*r(1, :) + inv(1, 2)*r(2, :)
        fphi(2, :) = -inv(2, 1)*r(1, :) + inv(2, 2)*r(2, :)
        do l = 1, n
            do k = 1, n
                a(k, l) = p%k_par*v(k)*zt(k)*j0(k)*(fphi(1, l) - v(k)*fphi(2, l))
            end do
            a(l, l) = a(l, l) + p%k_par*v(l)
        end do
    end subroutine em_operator

    !> det of the 2 x 2 dispersion matrix in (phi, A), from the plasma
    !> dispersion function of each species.
    complex(dp) function gk_em_dispersion(p, omega) result(d)
        type(gk_em_t), intent(in) :: p
        complex(dp), intent(in) :: omega
        complex(dp) :: m(2, 2), zeta, z, dz, r0, r1, r2
        real(dp) :: vs, b, g0
        integer :: s
        m = 0
        do s = 1, 2
            vs = sqrt(p%s(s)%t/p%s(s)%m)
            b = (p%k_perp*sqrt(p%s(s)%m*p%s(s)%t)/abs(p%s(s)%z))**2
            g0 = bessel_in_scaled(0, b)
            zeta = omega/(sqrt(2.0_dp)*p%k_par*vs)
            call plasma_dispersion(zeta, z, dz)
            ! <v^j omega/(omega - k v)> over the Maxwellian, j = 0, 1, 2
            r0 = -zeta*z
            r1 = -zeta*sqrt(2.0_dp)*vs*(1 + zeta*z)
            r2 = -zeta*2*vs**2*zeta*(1 + zeta*z)
            m(1, 1) = m(1, 1) + p%s(s)%z**2/p%s(s)%t*(g0*r0 - 1)
            m(1, 2) = m(1, 2) - p%s(s)%z**2/p%s(s)%t*g0*r1
            m(2, 1) = m(2, 1) + p%beta_i/2*p%s(s)%z**2/p%s(s)%t*g0*r1
            m(2, 2) = m(2, 2) - p%beta_i/2*p%s(s)%z**2/p%s(s)%t*g0*r2
        end do
        m(2, 2) = m(2, 2) - p%k_perp**2
        d = m(1, 1)*m(2, 2) - m(1, 2)*m(2, 1)
    end function gk_em_dispersion

    subroutine gk_em_root(p, omega, status)
        type(gk_em_t), intent(in) :: p
        complex(dp), intent(inout) :: omega
        integer, intent(out) :: status
        complex(dp) :: step
        real(dp) :: h
        integer :: it
        status = 1
        do it = 1, 80
            h = 1e-7_dp*max(1.0_dp, abs(omega))
            step = gk_em_dispersion(p, omega)/((gk_em_dispersion(p, omega + h) &
                - gk_em_dispersion(p, omega - h))/(2*h))
            omega = omega - step
            if (abs(step) <= 1e-13_dp*max(1.0_dp, abs(omega))) then
                status = 0
                return
            end if
        end do
    end subroutine gk_em_root
end module milca_gk_slab_em
