!> The GK1 flux tube of milca_gk_flux_tube with mu in Laguerre moments of the
!! local y = mu B(z), as GX does, for the eigenvalues with collisions. With
!! phi_l(y) = L_l(y) exp(-y/2) and v_par on the n_v Gauss-Hermite nodes of
!! milca_gk_flux_tube (the span of the Hermite functions psi_m, m < n_v),
!!   Q(v, mu, z) = sum_(l < n_l) q_l(v, z) phi_l(mu B(z)).
!! d/dz at fixed mu of phi_l(mu B) is (B'/B) y phi_l', and y phi_l' and
!! y phi_l are tridiagonal in l:
!!   y phi_l' = ((l + 1) phi_(l+1) - phi_l - l phi_(l-1))/2              (Y)
!!   y phi_l  = -(l + 1) phi_(l+1) + (2 l + 1) phi_l - l phi_(l-1),       (J)
!! so (1) of milca_gk_flux_tube becomes, for h = g + J0 sqrt(F_M) phi,
!!   dq_g/dt = -v gradpar (dq_h/dz + (B'/B) Y q_h) + gradpar (B'/B) J dq_h/dv
!!             - i (cv v^2 + gb J) q_h - i drive phi + C(q_h),              (4)
!! with the drive omega_T J0 sqrt(F_M) and the Dougherty operator C of
!! dougherty_moment_apply, diagonal -(m + 2 l + b) nu plus three conserving
!! terms. FLR enters through the Laguerre coefficients
!!   J0(sqrt(2 b y)) = sum_l J_l phi_l exp(y/2),  J_l = exp(-b/2) (b/2)^l/l!,
!!   sqrt(2 y) J1(sqrt(2 b y)) = sum_l K_l L_l(y), K_l = sqrt(b) (J_l - J_(l-1)),
!! and quasineutrality reads (1 + tau_ie - sum_l J_l^2) phi = sum_a wq_a sum_l
!! J_l q_g(v_a, l). The operator couples neighbouring l, the n_v nodes of one
!! (l, z) and, through the upwind d/dz, z points two apart: with the index
!! a + n_v (l + n_l (c - 1)), L - sigma is a band matrix of half-width
!! 2 n_v n_l, and the field term the rank-n_z correction of gk_tube_eigen.
module milca_gk_tube_moments
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_hermite
    use fortnum_lapack_lu, only: fortnum_zgbtrf, fortnum_zgbtrs, fortnum_zgetrf, fortnum_zgetrs
    use fortnum_eigen, only: krylov_schur, eigen_options_t, eigen_stats_t, EIGEN_OK, EIGEN_NEAREST, &
        eigen_complex_operator_dp_t, eigen_complex_solve_dp_t
    use milca_gk_flux_tube, only: gk_tube_t, hermite_functions, hermite_function_derivative
    use milca_gk_electrons, only: upwind_weights
    use milca_gk_dougherty, only: dougherty_v_matrix, dougherty_moment_apply
    implicit none
    private
    public :: gk_tube_moment_eigen
    real(dp), parameter :: pi = 4*atan(1.0_dp)

    !> Nodes, weights and the z-dependent coefficients of (4).
    type :: moment_op_t
        integer :: nv = 0, nl = 0, nz = 0
        real(dp) :: dz = 0
        real(dp), allocatable :: v(:), wq(:), ef(:), dv(:, :), lv(:, :)
        !> jl(0:nl, nz), kl(0:nl-1, nz), the drive coefficients dr(nv, 0:nl-1, nz)
        real(dp), allocatable :: jl(:, :), kl(:, :), dr(:, :, :), den(:)
    end type

    !> Band LU of L - sigma over all of (v, l, z) and LU of the capacitance.
    type :: moment_shift_t
        type(gk_tube_t) :: p
        type(moment_op_t) :: o
        complex(dp) :: sigma = 0
        integer :: bw = 0
        complex(dp), allocatable :: ab(:, :), cap(:, :)
        integer, allocatable :: ipiv(:), cpiv(:)
    end type

    type, extends(eigen_complex_operator_dp_t) :: moment_apply_t
        type(moment_shift_t), pointer :: s => null()
    contains
        procedure :: apply => moment_apply
    end type

    type, extends(eigen_complex_solve_dp_t) :: moment_solve_t
        type(moment_shift_t), pointer :: s => null()
    contains
        procedure :: solve => moment_shift_solve
    end type
contains
    !> As gk_tube_eigen, with nl Laguerre moments in place of the mu nodes and
    !> any p%nu >= 0. Status 1: invalid input; 3: the band LU fails its check;
    !> 4: Krylov-Schur did not converge.
    subroutine gk_tube_moment_eigen(p, nv, nl, omega_s, omega, phi, status, residual)
        type(gk_tube_t), intent(in) :: p
        integer, intent(in) :: nv, nl
        complex(dp), intent(in) :: omega_s
        complex(dp), intent(out) :: omega(:), phi(:, :)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: residual(:)
        type(moment_shift_t), target :: s
        type(moment_apply_t) :: ap
        type(moment_solve_t) :: sv
        type(eigen_options_t) :: options
        type(eigen_stats_t) :: stats
        complex(dp), allocatable :: start(:, :, :), vec(:, :), lam(:)
        real(dp), allocatable :: res(:)
        integer :: nz, nev, a, l, c, k, info, im
        status = 1
        omega = 0; phi = 0
        nz = size(p%z); nev = size(omega)
        if (nz < 8 .or. nv < 2 .or. nl < 1 .or. nev < 1 .or. p%nu < 0) return
        if (size(phi, 1) /= nz .or. size(phi, 2) /= nev) return
        s%p = p
        call moment_setup(p, nv, nl, s%o)
        s%sigma = -(0, 1)*omega_s
        call shift_factor(s, status)
        if (status /= 0) return
        ! A deterministic start with every z parity and velocity structure,
        ! zero at the inflow ends, where A has zero rows.
        allocate (start(nv, 0:nl - 1, nz))
        do c = 1, nz
            do l = 0, nl - 1
                do a = 1, nv
                    im = a + nv*(l + nl*(c - 1))
                    start(a, l, c) = s%o%ef(a)*cmplx(sin(1.7_dp*im) + 0.3_dp*cos(0.37_dp*im), &
                        cos(0.91_dp*im), dp)/(1 + l)
                end do
            end do
        end do
        if (.not. p%periodic) then
            do a = 1, nv
                start(a, :, merge(1, nz, s%o%v(a) > 0)) = 0
            end do
        end if
        ap%s => s; sv%s => s
        options%which = EIGEN_NEAREST
        options%max_basis = max(24, 3*nev)
        options%max_restarts = 200
        allocate (vec(nv*nl*nz, nev), lam(nev), res(nev))
        call krylov_schur(ap, reshape(start, [nv*nl*nz]), lam, vec, res, 1.0e-10_dp, options, &
            info, stats, solve_shift=sv, sigma=s%sigma)
        if (present(residual)) residual = res(:min(nev, size(residual)))
        if (info /= EIGEN_OK) then
            status = 4
            return
        end if
        omega = (0, 1)*lam
        do k = 1, nev
            do c = 1, nz
                phi(c, k) = moment_field(s%o, vec(:, k), c)
            end do
            phi(:, k) = phi(:, k)/phi(maxloc(abs(phi(:, k)), 1), k)
        end do
        status = 0
    end subroutine gk_tube_moment_eigen

    subroutine moment_setup(p, nv, nl, o)
        type(gk_tube_t), intent(in) :: p
        integer, intent(in) :: nv, nl
        type(moment_op_t), intent(out) :: o
        real(dp) :: x(nv), wx(nv), b, ot
        integer :: nz, a, l, c
        nz = size(p%z)
        o%nv = nv; o%nl = nl; o%nz = nz
        o%dz = p%z(2) - p%z(1)
        call gauss_hermite(nv, x, wx)
        o%v = sqrt(2.0_dp)*x
        o%wq = wx*exp(x**2/2)/sqrt(pi)
        o%ef = exp(-x**2/2)
        o%dv = hermite_function_derivative(x)/sqrt(2.0_dp)
        o%lv = dougherty_v_matrix(x, wx, hermite_functions(x))
        allocate (o%jl(0:nl, nz), o%kl(0:nl - 1, nz), o%dr(nv, 0:nl - 1, nz), o%den(nz))
        do c = 1, nz
            b = p%kperp2(c)
            o%jl(0, c) = exp(-b/2)
            do l = 1, nl
                o%jl(l, c) = o%jl(l - 1, c)*(b/2)/l
            end do
            o%kl(0, c) = sqrt(b)*o%jl(0, c)
            do l = 1, nl - 1
                o%kl(l, c) = sqrt(b)*(o%jl(l, c) - o%jl(l - 1, c))
            end do
            o%den(c) = 1 + p%tau_ie - sum(o%jl(0:nl - 1, c)**2)
            ! omega_T J0 sqrt(F_M): (omega_n + omega_t (v^2/2 - 3/2)) J_l + omega_t (J J)_l
            do l = 0, nl - 1
                ot = (2*l + 1)*o%jl(l, c) - (l + 1)*o%jl(l + 1, c)
                if (l > 0) ot = ot - l*o%jl(l - 1, c)
                do a = 1, nv
                    o%dr(a, l, c) = o%ef(a)*((p%omega_n + p%omega_t*(o%v(a)**2/2 - 1.5_dp))*o%jl(l, c) &
                        + p%omega_t*ot)
                end do
            end do
        end do
    end subroutine moment_setup

    !> phi at z point c from quasineutrality.
    pure complex(dp) function moment_field(o, gg, c) result(f)
        type(moment_op_t), intent(in) :: o
        complex(dp), intent(in) :: gg(o%nv, 0:o%nl - 1, o%nz)
        integer, intent(in) :: c
        integer :: l
        f = 0
        do l = 0, o%nl - 1
            f = f + o%jl(l, c)*sum(o%wq*gg(:, l, c))
        end do
        f = f/o%den(c)
    end function moment_field

    !> dg = L h + D phi of (4), for h and phi given independently.
    subroutine moment_stream(p, o, h, phi, dg)
        type(gk_tube_t), intent(in) :: p
        type(moment_op_t), intent(in) :: o
        complex(dp), intent(in) :: h(o%nv, 0:o%nl - 1, o%nz), phi(o%nz)
        complex(dp), intent(out) :: dg(o%nv, 0:o%nl - 1, o%nz)
        complex(dp) :: hv(o%nv, 0:o%nl - 1), dhz(o%nv, 0:o%nl - 1), yh(o%nv), jh(o%nv), jhv(o%nv), &
            cq(o%nv, 0:o%nl - 1)
        real(dp) :: wp(-2:2), wm(-2:2), rb
        integer :: a, l, c, k, cc, nl, nz
        nl = o%nl; nz = o%nz
        wp = upwind_weights(1.0_dp)/o%dz; wm = upwind_weights(-1.0_dp)/o%dz
        !$omp parallel do schedule(static) private(a, l, k, cc, hv, dhz, yh, jh, jhv, cq, rb)
        do c = 1, nz
            dhz = 0
            do k = -2, 2
                cc = c + k
                if (p%periodic) cc = modulo(cc - 1, nz) + 1
                if (cc < 1 .or. cc > nz) cycle
                do l = 0, nl - 1
                    dhz(:, l) = dhz(:, l) + merge(wp(k), wm(k), o%v > 0)*h(:, l, cc)
                end do
            end do
            do l = 0, nl - 1
                hv(:, l) = matmul(o%dv, h(:, l, c))
            end do
            rb = p%dbdz(c)/p%bmag(c)
            do l = 0, nl - 1
                yh = -h(:, l, c)/2
                jh = (2*l + 1)*h(:, l, c)
                jhv = (2*l + 1)*hv(:, l)
                if (l > 0) then
                    yh = yh + l*h(:, l - 1, c)/2
                    jh = jh - l*h(:, l - 1, c)
                    jhv = jhv - l*hv(:, l - 1)
                end if
                if (l < nl - 1) then
                    yh = yh - (l + 1)*h(:, l + 1, c)/2
                    jh = jh - (l + 1)*h(:, l + 1, c)
                    jhv = jhv - (l + 1)*hv(:, l + 1)
                end if
                dg(:, l, c) = -o%v*p%gradpar*(dhz(:, l) + rb*yh) + p%gradpar*rb*jhv &
                    - (0, 1)*(p%cv(c)*o%v**2*h(:, l, c) + p%gb(c)*jh) - (0, 1)*o%dr(:, l, c)*phi(c)
            end do
            if (p%nu > 0) then
                call dougherty_moment_apply(p%nu, p%kperp2(c), o%v, o%wq, o%ef, o%lv, o%jl(:, c), &
                    o%kl(:, c), h(:, :, c), cq)
                dg(:, :, c) = dg(:, :, c) + cq
            end if
        end do
        !$omp end parallel do
        if (.not. p%periodic) then
            ! h = 0 enters at the inflow ends.
            do a = 1, o%nv
                dg(a, :, merge(1, nz, o%v(a) > 0)) = 0
            end do
        end if
    end subroutine moment_stream

    !> u = U phi = L S phi + D phi, S phi = J0 sqrt(F_M) phi.
    subroutine field_image(s, phi, u)
        type(moment_shift_t), intent(in) :: s
        complex(dp), intent(in) :: phi(s%o%nz)
        complex(dp), intent(out) :: u(s%o%nv, 0:s%o%nl - 1, s%o%nz)
        complex(dp), allocatable :: h(:, :, :)
        integer :: c, l
        allocate (h(s%o%nv, 0:s%o%nl - 1, s%o%nz))
        do c = 1, s%o%nz
            do l = 0, s%o%nl - 1
                h(:, l, c) = s%o%ef*s%o%jl(l, c)*phi(c)
            end do
        end do
        call moment_stream(s%p, s%o, h, phi, u)
    end subroutine field_image

    !> dg = A g.
    subroutine moment_rhs(p, o, gg, dg)
        type(gk_tube_t), intent(in) :: p
        type(moment_op_t), intent(in) :: o
        complex(dp), intent(in) :: gg(o%nv, 0:o%nl - 1, o%nz)
        complex(dp), intent(out) :: dg(o%nv, 0:o%nl - 1, o%nz)
        complex(dp), allocatable :: h(:, :, :)
        complex(dp) :: phi(o%nz)
        integer :: c, l
        allocate (h(o%nv, 0:o%nl - 1, o%nz))
        do c = 1, o%nz
            phi(c) = moment_field(o, gg, c)
            do l = 0, o%nl - 1
                h(:, l, c) = gg(:, l, c) + o%ef*o%jl(l, c)*phi(c)
            end do
        end do
        call moment_stream(p, o, h, phi, dg)
    end subroutine moment_rhs

    !> Band LU of L - sigma (half-width 2 n_v n_l, all of it when periodic) and
    !> LU of C = 1 + P (L - sigma)^(-1) U; status 3 if a factor fails or the
    !> band misses an entry of L.
    subroutine shift_factor(s, status)
        type(moment_shift_t), intent(inout) :: s
        integer, intent(out) :: status
        complex(dp), allocatable :: x(:), y(:), u(:)
        complex(dp) :: e(s%o%nz)
        real(dp) :: scale
        integer :: n, nb, bw, ncol, k, i, j, c, info
        status = 3
        nb = s%o%nv*s%o%nl; n = nb*s%o%nz
        bw = merge(n - 1, min(2*nb, n - 1), s%p%periodic)
        s%bw = bw
        allocate (s%ab(3*bw + 1, n), s%ipiv(n), s%cap(s%o%nz, s%o%nz), s%cpiv(s%o%nz))
        allocate (x(n), y(n))
        ! Columns more than 2 bw apart share one probe of L.
        ncol = min(2*bw + 1, n)
        s%ab = 0
        e = 0
        do k = 0, ncol - 1
            x = 0
            x(k + 1:n:ncol) = 1
            call moment_stream(s%p, s%o, x, e, y)
            do j = k + 1, n, ncol
                do i = max(1, j - bw), min(n, j + bw)
                    s%ab(2*bw + 1 + i - j, j) = y(i)
                end do
            end do
        end do
        s%ab(2*bw + 1, :) = s%ab(2*bw + 1, :) - s%sigma
        call fortnum_zgbtrf(n, n, bw, bw, s%ab, 3*bw + 1, s%ipiv, info)
        if (info /= 0) return
        ! The probe assumes the band: check (L - sigma) M^(-1) x = x.
        do i = 1, n
            x(i) = cmplx(sin(2.3_dp*i), cos(0.71_dp*i), dp)
        end do
        y = x
        call band_solve(s, y)
        allocate (u(n))
        call moment_stream(s%p, s%o, y, e, u)
        scale = sqrt(sum(abs(u)**2)) + abs(s%sigma)*sqrt(sum(abs(y)**2))
        u = u - s%sigma*y - x
        if (.not. sqrt(sum(abs(u)**2)) <= 1.0e-10_dp*scale) return
        !$omp parallel do schedule(dynamic) private(e, u, c)
        do k = 1, s%o%nz
            e = 0
            e(k) = 1
            call field_image(s, e, u)
            call band_solve(s, u)
            do c = 1, s%o%nz
                s%cap(c, k) = moment_field(s%o, u, c)
            end do
            s%cap(k, k) = s%cap(k, k) + 1
        end do
        !$omp end parallel do
        call fortnum_zgetrf(s%o%nz, s%o%nz, s%cap, s%o%nz, s%cpiv, info)
        if (info /= 0) return
        status = 0
    end subroutine shift_factor

    subroutine band_solve(s, x)
        type(moment_shift_t), intent(in) :: s
        complex(dp), intent(inout) :: x(:)
        integer :: info
        call fortnum_zgbtrs('N', size(x), s%bw, s%bw, 1, s%ab, 3*s%bw + 1, s%ipiv, x, size(x), info)
    end subroutine band_solve

    subroutine moment_apply(self, x, y)
        class(moment_apply_t), intent(inout) :: self
        complex(dp), intent(in) :: x(:)
        complex(dp), intent(out) :: y(:)
        call moment_rhs(self%s%p, self%s%o, x, y)
    end subroutine moment_apply

    !> y = (A - sigma)^(-1) x by Woodbury, as in gk_tube_eigen.
    subroutine moment_shift_solve(self, x, y, info)
        class(moment_solve_t), intent(inout) :: self
        complex(dp), intent(in) :: x(:)
        complex(dp), intent(out) :: y(:)
        integer, intent(out) :: info
        complex(dp), allocatable :: u(:)
        complex(dp) :: phi(self%s%o%nz)
        integer :: c
        y = x
        call band_solve(self%s, y)
        do c = 1, self%s%o%nz
            phi(c) = moment_field(self%s%o, y, c)
        end do
        call fortnum_zgetrs('N', self%s%o%nz, 1, self%s%cap, self%s%o%nz, self%s%cpiv, phi, &
            self%s%o%nz, info)
        if (info /= 0) return
        allocate (u(size(x)))
        call field_image(self%s, phi, u)
        call band_solve(self%s, u)
        y = y - u
    end subroutine moment_shift_solve
end module milca_gk_tube_moments
