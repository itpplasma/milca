!> Global shear-Alfven eigenmodes of a Boozer-coordinate equilibrium in the
!! reduced ideal-MHD weak form of AE3D (docs/alfven.md):
!!   omega^2 int mu0 rho/B^2 grad(phi~)* . grad(phi) dV = int grad(u~)* . grad(u) dV,
!!   u = b.grad(phi) = B/(G + iota I) (iota d_theta + d_phi_B) phi,
!! with the full contravariant metric of (s, theta, phi_B). The potential is
!! phi = sum_a f_a(s) exp(i(m_a theta - n_a phi_B)), f_a in C0 Lagrange elements
!! of order p on [s_in, s_out]; phi = 0 at s_out and, for m /= 0, at s_in. The
!! harmonics form one toroidal family (n mod N_p equal), averaged over one
!! field period. A and M are Hermitian banded (node-major unknowns).
module milca_alfven_global
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_boozer_file, only: boozer_file_t, boozer_surface_t, boozer_frame_t, &
        boozer_surface, boozer_frame, BOOZER_OK
    use milca_alfven_continuum_leaves, only: alfven_inverse_metric
    use milca_alfven_continuum, only: mu0, ALFVEN_OK, ALFVEN_SURFACE, ALFVEN_GRID, ALFVEN_SOLVE
    use fortnum_lapack_syev, only: fortnum_zhegv, fortnum_zheev
    implicit none
    private
    public :: alfven_global_t, alfven_global_assemble, alfven_global_dense, &
        alfven_global_target, alfven_global_profile, alfven_global_eval, alfven_global_norm
    integer, parameter, public :: ALFVEN_FAMILY = 5

    type :: alfven_global_t
        integer :: nh = 0, order = 1, nel = 0, nnode = 0, ndof = 0, kd = 0
        integer, allocatable :: m(:), n(:)
        real(dp), allocatable :: node_s(:)
        ! Free unknown of (node, harmonic), 0 where phi is fixed.
        integer, allocatable :: free(:, :)
        ! Upper triangles in LAPACK Hermitian band storage: x(kd + 1 + i - j, j).
        complex(dp), allocatable :: a(:, :), mass(:, :)
    end type

    real(dp), parameter :: twopi = 8*atan(1.0_dp)
    complex(dp), parameter :: iu = (0.0_dp, 1.0_dp)

contains

    !> Assemble A (bending) and M (inertia) at flat mass density rho [kg/m^3] on
    !> nel elements of order p, uniform in s on [s_in, s_out].
    subroutine alfven_global_assemble(bf, m, n, rho, s_in, s_out, nel, order, ntheta, nphi, &
        sys, status)
        type(boozer_file_t), intent(in) :: bf
        integer, intent(in) :: m(:), n(:), nel, order, ntheta, nphi
        real(dp), intent(in) :: rho, s_in, s_out
        type(alfven_global_t), intent(out) :: sys
        integer, intent(out) :: status
        real(dp), allocatable :: xq(:), wq(:), lv(:, :), ld(:, :)
        complex(dp), allocatable :: ca(:, :, :), cm(:, :, :), ke(:, :), me(:, :)
        type(boozer_surface_t) :: surf
        real(dp) :: h, s, x
        integer :: nh, e, q, nq, p, pp, a, b, i, j, st, nloc, nper, ip, jp

        nh = size(m)
        sys%nh = nh; sys%order = order; sys%nel = nel
        sys%m = m; sys%n = n
        sys%nnode = nel*order + 1
        sys%node_s = [(s_in + (s_out - s_in)*i/real(sys%nnode - 1, dp), i=0, sys%nnode - 1)]
        nper = bf%d%nper
        status = ALFVEN_FAMILY
        if (any(modulo(n - n(1), nper) /= 0)) return
        allocate (sys%free(sys%nnode, nh))
        sys%free = 0
        sys%ndof = 0
        do i = 1, sys%nnode
            do a = 1, nh
                if (i == sys%nnode) cycle
                if (i == 1 .and. m(a) /= 0) cycle
                sys%ndof = sys%ndof + 1
                sys%free(i, a) = sys%ndof
            end do
        end do
        sys%kd = (order + 1)*nh - 1
        allocate (sys%a(sys%kd + 1, sys%ndof), sys%mass(sys%kd + 1, sys%ndof))
        sys%a = 0; sys%mass = 0

        ! Gauss-Legendre with order + 2 points: the coefficients vary in s.
        nq = order + 2
        call gauss_legendre(nq, xq, wq)
        nloc = order + 1
        allocate (lv(nloc, nq), ld(nloc, nq))
        do q = 1, nq
            call lagrange(order, xq(q), lv(:, q), ld(:, q))
        end do
        h = (s_out - s_in)/nel
        status = ALFVEN_OK
        !$omp parallel do schedule(dynamic) private(e, q, s, x, surf, st, ca, cm, ke, me, p, pp, a, b, i, j, ip, jp)
        do e = 1, nel
            allocate (ke(nloc*nh, nloc*nh), me(nloc*nh, nloc*nh))
            ke = 0; me = 0
            do q = 1, nq
                s = s_in + h*(e - 1 + 0.5_dp*(xq(q) + 1))
                call boozer_surface(bf, s, surf, st)
                if (st /= BOOZER_OK) then
                    !$omp atomic write
                    status = ALFVEN_SURFACE
                    cycle
                end if
                call quadrature_blocks(surf, m, n, rho, ntheta, nphi, ca, cm, st)
                if (st /= ALFVEN_OK) then
                    !$omp atomic write
                    status = st
                    cycle
                end if
                x = 0.5_dp*h*wq(q)
                ! Blocks 1..4 of ca, cm: (f, f), (f, f'), (f', f), (f', f') for
                ! (test, trial); derivatives in s carry 2/h.
                do p = 1, nloc
                    do pp = 1, nloc
                        ip = (pp - 1)*nh
                        jp = (p - 1)*nh
                        ke(ip + 1:ip + nh, jp + 1:jp + nh) = ke(ip + 1:ip + nh, jp + 1:jp + nh) + x*( &
                            ca(:, :, 1)*lv(pp, q)*lv(p, q) + ca(:, :, 2)*lv(pp, q)*ld(p, q)*2/h &
                            + ca(:, :, 3)*ld(pp, q)*2/h*lv(p, q) + ca(:, :, 4)*ld(pp, q)*ld(p, q)*4/h**2)
                        me(ip + 1:ip + nh, jp + 1:jp + nh) = me(ip + 1:ip + nh, jp + 1:jp + nh) + x*( &
                            cm(:, :, 1)*lv(pp, q)*lv(p, q) + cm(:, :, 2)*lv(pp, q)*ld(p, q)*2/h &
                            + cm(:, :, 3)*ld(pp, q)*2/h*lv(p, q) + cm(:, :, 4)*ld(pp, q)*ld(p, q)*4/h**2)
                    end do
                end do
            end do
            !$omp critical (alfven_global_scatter)
            do p = 1, nloc
                do a = 1, nh
                    j = sys%free((e - 1)*order + p, a)
                    if (j == 0) cycle
                    do pp = 1, nloc
                        do b = 1, nh
                            i = sys%free((e - 1)*order + pp, b)
                            if (i == 0 .or. i > j) cycle
                            sys%a(sys%kd + 1 + i - j, j) = sys%a(sys%kd + 1 + i - j, j) &
                                + ke((pp - 1)*nh + b, (p - 1)*nh + a)
                            sys%mass(sys%kd + 1 + i - j, j) = sys%mass(sys%kd + 1 + i - j, j) &
                                + me((pp - 1)*nh + b, (p - 1)*nh + a)
                        end do
                    end do
                end do
            end do
            !$omp end critical (alfven_global_scatter)
            deallocate (ke, me)
        end do
        !$omp end parallel do
    end subroutine alfven_global_assemble

    !> Angular averages at one surface: ca(b, a, k) and cm(b, a, k) for the
    !> (test, trial) parts k = (f, f), (f, f'), (f', f), (f', f') of the bending
    !> and the inertia, over an ntheta x nphi grid of one field period.
    subroutine quadrature_blocks(surf, m, n, rho, ntheta, nphi, ca, cm, status)
        type(boozer_surface_t), intent(in) :: surf
        integer, intent(in) :: m(:), n(:), ntheta, nphi
        real(dp), intent(in) :: rho
        complex(dp), allocatable, intent(out) :: ca(:, :, :), cm(:, :, :)
        integer, intent(out) :: status
        complex(dp), allocatable :: bf(:, :, :), bd(:, :, :), mf(:, :, :), md(:, :, :)
        complex(dp), allocatable :: lbf(:, :, :), lbd(:, :, :), lmf(:, :, :), lmd(:, :, :)
        real(dp), allocatable :: wb(:, :, :), wm(:, :, :)
        type(boozer_frame_t) :: f
        real(dp) :: theta, phi, jac, g(6), gi, gi_s, c, c_s, c_t, c_p, k, kp
        complex(dp) :: ea
        integer :: nh, ng, it, ip, ig, a, nc(size(n)), mu_max, nu_max

        nh = size(m)
        nc = nint(surf%chart)*n
        mu_max = maxval(m) - minval(m)
        nu_max = (maxval(nc) - minval(nc))/surf%nper
        status = ALFVEN_GRID
        if (ntheta < 2*mu_max + 1 .or. nphi < 2*nu_max + 1) return
        status = ALFVEN_OK
        ng = ntheta*nphi
        allocate (bf(3, ng, nh), bd(3, ng, nh), mf(3, ng, nh), md(3, ng, nh))
        allocate (wb(3, 3, ng), wm(3, 3, ng))
        gi = surf%g_cov + surf%iota*surf%i_cov
        gi_s = surf%g_cov_s + surf%diota_ds*surf%i_cov + surf%iota*surf%i_cov_s
        do ip = 1, nphi
            phi = twopi*(ip - 1)/(nphi*surf%nper)
            do it = 1, ntheta
                theta = twopi*(it - 1)/ntheta
                ig = it + (ip - 1)*ntheta
                f = boozer_frame(surf, theta, phi)
                call alfven_inverse_metric(f%r, f%r_s, f%r_t, f%r_p, f%z_s, f%z_t, f%z_p, &
                    f%phi_s, f%phi_t, f%phi_p, jac, g(1), g(2), g(3), g(4), g(5), g(6))
                wb(:, :, ig) = abs(jac)*reshape([g(1), g(2), g(3), g(2), g(4), g(5), &
                    g(3), g(5), g(6)], [3, 3])
                wm(:, :, ig) = mu0*rho/f%bmod**2*wb(:, :, ig)
                ! u = c (iota d_theta + d_phi) phi with c = B/(G + iota I).
                c = f%bmod/gi
                c_s = f%bmod_s/gi - f%bmod*gi_s/gi**2
                c_t = f%bmod_t/gi
                c_p = f%bmod_p/gi
                do a = 1, nh
                    ea = exp(iu*(m(a)*theta - nc(a)*phi))
                    k = m(a)*surf%iota - nc(a)
                    kp = m(a)*surf%diota_ds
                    mf(:, ig, a) = ea*[(0.0_dp, 0.0_dp), iu*m(a), -iu*nc(a)]
                    md(:, ig, a) = ea*[(1.0_dp, 0.0_dp), (0.0_dp, 0.0_dp), (0.0_dp, 0.0_dp)]
                    bf(:, ig, a) = iu*ea*[cmplx(c_s*k + c*kp, 0, dp), c_t*k + iu*m(a)*c*k, &
                        c_p*k - iu*nc(a)*c*k]
                    bd(:, ig, a) = iu*ea*[cmplx(c*k, 0, dp), (0.0_dp, 0.0_dp), (0.0_dp, 0.0_dp)]
                end do
            end do
        end do
        call weigh(wb, bf, lbf); call weigh(wb, bd, lbd)
        call weigh(wm, mf, lmf); call weigh(wm, md, lmd)
        allocate (ca(nh, nh, 4), cm(nh, nh, 4))
        call project(bf, lbf, ca(:, :, 1)); call project(bf, lbd, ca(:, :, 2))
        call project(bd, lbf, ca(:, :, 3)); call project(bd, lbd, ca(:, :, 4))
        call project(mf, lmf, cm(:, :, 1)); call project(mf, lmd, cm(:, :, 2))
        call project(md, lmf, cm(:, :, 3)); call project(md, lmd, cm(:, :, 4))
        ! Harmonics of the family differ in n by multiples of N_p: the average
        ! over one field period is that over the torus.
        ca = ca/ng; cm = cm/ng
    contains
        subroutine weigh(w, v, lv)
            real(dp), intent(in) :: w(:, :, :)
            complex(dp), intent(in) :: v(:, :, :)
            complex(dp), allocatable, intent(out) :: lv(:, :, :)
            integer :: ig_, a_
            allocate (lv, mold=v)
            do a_ = 1, size(v, 3)
                do ig_ = 1, size(v, 2)
                    lv(:, ig_, a_) = matmul(w(:, :, ig_), v(:, ig_, a_))
                end do
            end do
        end subroutine weigh

        !> out(b, a) = sum over grid and components of conj(x(:, :, b)) y(:, :, a).
        subroutine project(x, y, out)
            complex(dp), intent(in), contiguous, target :: x(:, :, :), y(:, :, :)
            complex(dp), intent(out) :: out(:, :)
            integer :: rows
            rows = size(x, 1)*size(x, 2)
            call zgemm('C', 'N', size(x, 3), size(y, 3), rows, (1.0_dp, 0.0_dp), x, rows, &
                y, rows, (0.0_dp, 0.0_dp), out, size(out, 1))
        end subroutine project
    end subroutine quadrature_blocks

    !> All omega^2 [rad^2/s^2] ascending and the M-normalized eigenvectors of
    !> the dense pencil (for validation and small problems).
    subroutine alfven_global_dense(sys, omega2, vectors, status)
        type(alfven_global_t), intent(in) :: sys
        real(dp), allocatable, intent(out) :: omega2(:)
        complex(dp), allocatable, intent(out) :: vectors(:, :)
        integer, intent(out) :: status
        complex(dp), allocatable :: mass(:, :), work(:)
        real(dp), allocatable :: rwork(:)
        integer :: info, nd

        nd = sys%ndof
        call unband(sys%a, sys%kd, vectors)
        call unband(sys%mass, sys%kd, mass)
        allocate (omega2(nd), work(2*nd), rwork(3*nd))
        call fortnum_zhegv(1, 'V', 'U', nd, vectors, nd, mass, nd, omega2, work, size(work), &
            rwork, info)
        status = ALFVEN_OK
        if (info /= 0) status = ALFVEN_SOLVE
    end subroutine alfven_global_dense

    !> The nev eigenpairs with omega^2 nearest target [rad^2/s^2] by shift-invert
    !> Lanczos in the M inner product, with full reorthogonalization; the
    !> subspace grows until every residual |A x - omega^2 M x|/|A x| < tol.
    subroutine alfven_global_target(sys, target, nev, tol, omega2, vectors, residual, status)
        type(alfven_global_t), intent(in) :: sys
        real(dp), intent(in) :: target, tol
        integer, intent(in) :: nev
        real(dp), allocatable, intent(out) :: omega2(:), residual(:)
        complex(dp), allocatable, intent(out) :: vectors(:, :)
        integer, intent(out) :: status
        complex(dp), allocatable :: lu(:, :), v(:, :), w(:), mv(:, :), h(:, :), y(:, :)
        complex(dp), allocatable :: work(:), ax(:), mx(:)
        real(dp), allocatable :: theta(:), rwork(:), seed(:, :)
        integer, allocatable :: ipiv(:), order(:)
        integer :: nd, kd, kmax, j, i, info, pass, k
        complex(dp) :: proj

        nd = sys%ndof
        kd = sys%kd
        status = ALFVEN_SOLVE
        ! A - target M as a general band matrix for zgbtrf (kl = ku = kd).
        allocate (lu(3*kd + 1, nd), ipiv(nd))
        lu = 0
        do j = 1, nd
            do i = max(1, j - kd), min(nd, j + kd)
                lu(2*kd + 1 + i - j, j) = band_entry(sys%a, i, j) - target*band_entry(sys%mass, i, j)
            end do
        end do
        call zgbtrf(nd, nd, kd, kd, lu, 3*kd + 1, ipiv, info)
        if (info /= 0) return

        kmax = min(nd, max(2*nev + 20, 40))
        allocate (seed(nd, 2))
        call random_seed(put=[(7*i + 3, i=1, 64)])
        call random_number(seed)
        do
            allocate (v(nd, kmax), mv(nd, kmax), w(nd))
            w = cmplx(seed(:, 1) - 0.5_dp, seed(:, 2) - 0.5_dp, dp)
            call append(1)
            do j = 1, kmax
                ! w = (A - target M)^-1 M v_j, M-orthogonalized twice.
                w = mv(:, j)
                call zgbtrs('N', nd, kd, kd, 1, lu, 3*kd + 1, ipiv, w, nd, info)
                if (j == kmax) exit
                do pass = 1, 2
                    do i = 1, j
                        proj = dot_product(mv(:, i), w)
                        w = w - proj*v(:, i)
                    end do
                end do
                call append(j + 1)
            end do
            ! Rayleigh-Ritz on the M-orthonormal basis: H = V^H M S V with
            ! S = (A - target M)^-1 M, Hermitian in the M inner product.
            allocate (h(kmax, kmax), theta(kmax), work(2*kmax), rwork(3*kmax))
            do j = 1, kmax
                w = mv(:, j)
                call zgbtrs('N', nd, kd, kd, 1, lu, 3*kd + 1, ipiv, w, nd, info)
                do i = 1, kmax
                    h(i, j) = dot_product(mv(:, i), w)
                end do
            end do
            h = 0.5_dp*(h + conjg(transpose(h)))
            call fortnum_zheev('V', 'U', kmax, h, kmax, theta, work, size(work), rwork, info)
            if (info /= 0) return
            ! Largest |theta| are nearest the target: lambda = target + 1/theta.
            order = sort_by_magnitude(theta)
            allocate (omega2(nev), vectors(nd, nev), residual(nev), y(kmax, nev), ax(nd), mx(nd))
            do k = 1, nev
                y(:, k) = h(:, order(k))
                omega2(k) = target + 1/theta(order(k))
                vectors(:, k) = matmul(v, y(:, k))
                call hermitian_band_mv(sys%a, kd, vectors(:, k), ax)
                call hermitian_band_mv(sys%mass, kd, vectors(:, k), mx)
                residual(k) = norm2(abs(ax - omega2(k)*mx))/max(norm2(abs(ax)), tiny(1.0_dp))
            end do
            if (all(residual < tol) .or. kmax == nd) exit
            kmax = min(nd, 2*kmax)
            deallocate (v, mv, w, h, theta, work, rwork, omega2, vectors, residual, y, ax, mx)
        end do
        status = ALFVEN_OK
        if (any(residual >= tol)) status = ALFVEN_SOLVE
        call sort_ascending(omega2, vectors, residual)
    contains
        !> v(:, col) = w/|w|_M and mv(:, col) = M v(:, col).
        subroutine append(col)
            integer, intent(in) :: col
            real(dp) :: norm
            call hermitian_band_mv(sys%mass, kd, w, mv(:, col))
            norm = sqrt(real(dot_product(w, mv(:, col)), dp))
            v(:, col) = w/norm
            mv(:, col) = mv(:, col)/norm
        end subroutine append
    end subroutine alfven_global_target

    !> Radial profile of eigenvector x: |phi_a| at the nodes, zero where fixed.
    subroutine alfven_global_profile(sys, x, amplitude)
        type(alfven_global_t), intent(in) :: sys
        complex(dp), intent(in) :: x(:)
        real(dp), intent(out) :: amplitude(:, :)
        integer :: i, a
        amplitude = 0
        do a = 1, sys%nh
            do i = 1, sys%nnode
                if (sys%free(i, a) > 0) amplitude(i, a) = abs(x(sys%free(i, a)))
            end do
        end do
    end subroutine alfven_global_profile

    !> Harmonic amplitudes f_a(s) and df_a/ds of the potential with free
    !> unknowns x at s in [s_in, s_out] (zero where phi is fixed).
    pure subroutine alfven_global_eval(sys, x, s, f, f_s)
        type(alfven_global_t), intent(in) :: sys
        complex(dp), intent(in) :: x(:)
        real(dp), intent(in) :: s
        complex(dp), intent(out) :: f(sys%nh), f_s(sys%nh)
        real(dp) :: h, xi, lv(sys%order + 1), ld(sys%order + 1)
        integer :: e, p, a, j
        h = (sys%node_s(sys%nnode) - sys%node_s(1))/sys%nel
        e = min(sys%nel, max(1, int((s - sys%node_s(1))/h) + 1))
        xi = 2*(s - sys%node_s(1) - (e - 1)*h)/h - 1
        call lagrange(sys%order, xi, lv, ld)
        f = 0
        f_s = 0
        do p = 1, sys%order + 1
            do a = 1, sys%nh
                j = sys%free((e - 1)*sys%order + p, a)
                if (j == 0) cycle
                f(a) = f(a) + lv(p)*x(j)
                f_s(a) = f_s(a) + ld(p)*2/h*x(j)
            end do
        end do
    end subroutine alfven_global_eval

    !> x^H M x: the angle average of int mu0 rho |grad phi|^2/B^2 over s, so that
    !> the energy of phi = Re(phi_hat e^{-i omega t}) is (2 pi)^2 x^H M x/(2 mu0).
    real(dp) function alfven_global_norm(sys, x) result(w)
        type(alfven_global_t), intent(in) :: sys
        complex(dp), intent(in) :: x(:)
        complex(dp), allocatable :: y(:)
        allocate (y(size(x)))
        call hermitian_band_mv(sys%mass, sys%kd, x, y)
        w = real(dot_product(x, y), dp)
    end function alfven_global_norm

    pure complex(dp) function band_entry(band, i, j) result(x)
        complex(dp), intent(in) :: band(:, :)
        integer, intent(in) :: i, j
        integer :: kd
        kd = size(band, 1) - 1
        if (i <= j) then
            x = band(kd + 1 + i - j, j)
        else
            x = conjg(band(kd + 1 + j - i, i))
        end if
    end function band_entry

    subroutine hermitian_band_mv(band, kd, x, y)
        complex(dp), intent(in) :: band(:, :), x(:)
        integer, intent(in) :: kd
        complex(dp), intent(out) :: y(:)
        integer :: i, j
        y = 0
        do j = 1, size(x)
            do i = max(1, j - kd), j
                y(i) = y(i) + band(kd + 1 + i - j, j)*x(j)
                if (i /= j) y(j) = y(j) + conjg(band(kd + 1 + i - j, j))*x(i)
            end do
        end do
    end subroutine hermitian_band_mv

    subroutine unband(band, kd, full)
        complex(dp), intent(in) :: band(:, :)
        integer, intent(in) :: kd
        complex(dp), allocatable, intent(out) :: full(:, :)
        integer :: i, j, nd
        nd = size(band, 2)
        allocate (full(nd, nd))
        full = 0
        do j = 1, nd
            do i = max(1, j - kd), j
                full(i, j) = band(kd + 1 + i - j, j)
                full(j, i) = conjg(full(i, j))
            end do
        end do
    end subroutine unband

    function sort_by_magnitude(x) result(idx)
        real(dp), intent(in) :: x(:)
        integer, allocatable :: idx(:)
        integer :: i, j, t
        idx = [(i, i=1, size(x))]
        do i = 2, size(x)
            t = idx(i)
            j = i - 1
            do while (j >= 1)
                if (abs(x(idx(j))) >= abs(x(t))) exit
                idx(j + 1) = idx(j)
                j = j - 1
            end do
            idx(j + 1) = t
        end do
    end function sort_by_magnitude

    subroutine sort_ascending(w, x, r)
        real(dp), intent(inout) :: w(:), r(:)
        complex(dp), intent(inout) :: x(:, :)
        integer :: i, j
        real(dp) :: tw, tr
        complex(dp), allocatable :: tx(:)
        do i = 2, size(w)
            tw = w(i); tr = r(i); tx = x(:, i)
            j = i - 1
            do while (j >= 1)
                if (w(j) <= tw) exit
                w(j + 1) = w(j); r(j + 1) = r(j); x(:, j + 1) = x(:, j)
                j = j - 1
            end do
            w(j + 1) = tw; r(j + 1) = tr; x(:, j + 1) = tx
        end do
    end subroutine sort_ascending

    !> Gauss-Legendre nodes and weights on [-1, 1] by Newton on P_n.
    subroutine gauss_legendre(nq, x, w)
        integer, intent(in) :: nq
        real(dp), allocatable, intent(out) :: x(:), w(:)
        real(dp) :: z, p0, p1, p2, dp1
        integer :: i, k, it
        allocate (x(nq), w(nq))
        do i = 1, nq
            z = cos(0.5_dp*twopi*(i - 0.25_dp)/(nq + 0.5_dp))
            do it = 1, 100
                p0 = 1; p1 = z
                do k = 2, nq
                    p2 = ((2*k - 1)*z*p1 - (k - 1)*p0)/k
                    p0 = p1; p1 = p2
                end do
                if (nq == 1) then
                    p1 = z; p0 = 1
                end if
                dp1 = nq*(z*p1 - p0)/(z*z - 1)
                if (abs(p1/dp1) < 1e-15_dp) exit
                z = z - p1/dp1
            end do
            x(nq + 1 - i) = z
            w(nq + 1 - i) = 2/((1 - z*z)*dp1*dp1)
        end do
    end subroutine gauss_legendre

    !> Lagrange basis of equispaced nodes on [-1, 1] and its derivative at xi.
    pure subroutine lagrange(order, xi, l, dl)
        integer, intent(in) :: order
        real(dp), intent(in) :: xi
        real(dp), intent(out) :: l(order + 1), dl(order + 1)
        real(dp) :: node(order + 1), term
        integer :: i, j, k
        node = [(-1 + 2*real(i, dp)/order, i=0, order)]
        do i = 1, order + 1
            l(i) = 1
            dl(i) = 0
            do j = 1, order + 1
                if (j == i) cycle
                l(i) = l(i)*(xi - node(j))/(node(i) - node(j))
                term = 1/(node(i) - node(j))
                do k = 1, order + 1
                    if (k == i .or. k == j) cycle
                    term = term*(xi - node(k))/(node(i) - node(k))
                end do
                dl(i) = dl(i) + term
            end do
        end do
    end subroutine lagrange

end module milca_alfven_global
