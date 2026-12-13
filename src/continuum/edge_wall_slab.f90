!> Steady thermal test ions between two absorbing walls (docs/edge-wall-loads.md).
!>
!> Test ions of the background species are born uniformly in -l < z < l with
!> the background Maxwellian at rate S per volume, stream along B = B e_z,
!> collide with the Maxwellian background through the test-particle Landau
!> operator (milca_dk_collop) and are absorbed where they reach z = -/+ l.
!> The steady kinetic equation
!>   v xi d_z f = C[f] + S F/n
!> is discretized by continuous Galerkin elements in speed (f = F h) and
!> Gauss-Legendre ordinates in pitch, and solved exactly in z: the even and
!> odd pitch parts e, o of h obey V e' = T o and V o' = S e + R, whose modes
!> exp(+/- sqrt(mu) z) come from the symmetric-definite eigenproblem
!> (-S) e = mu (-V T^-1 V) e. The Maxwellian null vector of S adds the
!> diffusive solution a z^2 + w, and the absorbing conditions (no incoming
!> ordinate at either wall) fix the amplitudes. Particle balance holds to
!> rounding: the outflow equals the source.
!>
!> Outputs per wall: tau = N/(2 l S) (mean time to loss), the energy per lost
!> particle in units of T and the diffusive-limit coefficient
!> D = -<v xi C^-1(v xi F)>/n of the same discretization.
module milca_edge_wall_slab
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_legendre
    use milca_dk_collop, only: collop_species_t, collop_grid_t, collop_t, collop_make_grid, &
        collop_build, collop_moments, collop_nuhat, collop_vth, COLLOP_TEST_PARTICLE, COLLOP_OK
    implicit none
    private
    public :: wall_slab_t, wall_slab_solve

    integer, parameter, public :: WALL_SLAB_OK = 0, WALL_SLAB_BAD_INPUT = 1, &
        WALL_SLAB_LINEAR_ALGEBRA = 2
    real(dp), parameter :: pi = 4*atan(1.0_dp)

    type :: wall_slab_t
        ! mean residence time [s], energy per lost particle [T], diffusive
        ! coefficient [m^2/s], energy flux per area and wall per unit source
        ! rate density [J/m^2 per m^-3], outflow/source - 1
        real(dp) :: tau = 0, energy = 0, d_eff = 0, energy_flux = 0, balance = 0
        real(dp) :: nuhat = 0, vth = 0
        ! modes whose decay rate was capped
        integer :: capped = 0
    end type

    interface
        subroutine dsygv(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, info)
            import :: dp
            integer, intent(in) :: itype, n, lda, ldb, lwork
            character, intent(in) :: jobz, uplo
            real(dp), intent(inout) :: a(lda, *), b(ldb, *), work(*)
            real(dp), intent(out) :: w(*)
            integer, intent(out) :: info
        end subroutine dsygv
        subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
            import :: dp
            integer, intent(in) :: n, nrhs, lda, ldb
            real(dp), intent(inout) :: a(lda, *), b(ldb, *)
            integer, intent(out) :: ipiv(*), info
        end subroutine dgesv
    end interface
contains

    !> Background species sp (test ions are the same species), Coulomb
    !> logarithm lnl, half length l [m]; nxi even ordinates, speed elements
    !> with the given edges (x = v/v_t) and order.
    subroutine wall_slab_solve(sp, lnl, l, edges, order, nxi, res, status)
        type(collop_species_t), intent(in) :: sp
        real(dp), intent(in) :: lnl, l, edges(0:)
        integer, intent(in) :: order, nxi
        type(wall_slab_t), intent(out) :: res
        integer, intent(out) :: status
        type(collop_grid_t) :: grid
        type(collop_t) :: op
        real(dp), allocatable :: xi(:), om(:), p(:, :), x0(:, :), m0(:, :), mom0(:), mom1(:), &
            mom3(:), unused(:, :), kl(:, :, :), s(:, :), t(:, :), v(:, :), kk(:, :), &
            r(:), one(:), w(:), mu(:), vec(:, :), ohat(:, :), o1(:), sys(:, :), rhs(:), &
            work(:), b(:, :), ev(:), e_l(:), o_l(:), w0(:), w1(:), w3(:), qb(:, :), pq(:, :), &
            cmat(:, :)
        real(dp) :: c0, a, ex, lam, density
        integer :: nh, nv, n, i, j, q, kp, km, lmax, info, k, m
        integer, allocatable :: piv(:)

        status = WALL_SLAB_BAD_INPUT
        if (nxi < 2 .or. mod(nxi, 2) /= 0 .or. .not. l > 0) return
        call collop_make_grid(edges(ubound(edges, 1)), size(edges) - 1, order, grid, info, edges)
        if (info /= COLLOP_OK) return
        lmax = nxi - 1
        call collop_build([sp], reshape([lnl], [1, 1]), grid, COLLOP_TEST_PARTICLE, lmax, op, &
            info)
        if (info /= COLLOP_OK) return
        nv = grid%n
        nh = nxi/2
        n = nh*nv
        res%nuhat = collop_nuhat(sp, sp, lnl)
        res%vth = collop_vth(sp)
        c0 = sp%n/pi**1.5_dp

        ! Ordinates ascending, so xi(nh + q) = -xi(nh + 1 - q) > 0.
        allocate (xi(nxi), om(nxi), p(nxi, 0:lmax))
        call gauss_legendre(nxi, xi, om)
        p(:, 0) = 1
        p(:, 1) = xi
        do j = 2, lmax
            p(:, j) = ((2*j - 1)*xi*p(:, j - 1) - (j - 1)*p(:, j - 2))/j
        end do
        allocate (x0(nv, nv), m0(nv, nv), unused(nv, nv), mom0(nv), mom1(nv), mom3(nv))
        call collop_moments(grid, 3, 2, x0, mom0)
        call collop_moments(grid, 2, 3, m0, mom1)
        call collop_moments(grid, 2, 5, unused, mom3)
        ! Speed blocks K_l = a_l (2l + 1)/(4 pi) and the ordinate coupling
        ! sum_l om_k P_l(xi_k) (2l + 1)/2 P_l(xi_m) om_m K_l.
        allocate (kl(nv, nv, 0:lmax))
        do j = 0, lmax
            kl(:, :, j) = op%a(:, :, j)*(2*j + 1)/(4*pi)
        end do
        allocate (s(n, n), t(n, n), v(n, n))
        s = 0; t = 0; v = 0
        do i = 1, nh
            kp = nh + i
            do q = 1, nh
                km = nh + 1 - q
                do j = 0, lmax
                    ! even: (+,+) + (+,-) couples; odd: (+,+) - (+,-)
                    s(blk(i), blk(q)) = s(blk(i), blk(q)) + om(kp)*p(kp, j)*(2*j + 1)/2* &
                        (p(nh + q, j) + p(km, j))*om(nh + q)*kl(:, :, j)
                    t(blk(i), blk(q)) = t(blk(i), blk(q)) + om(kp)*p(kp, j)*(2*j + 1)/2* &
                        (p(nh + q, j) - p(km, j))*om(nh + q)*kl(:, :, j)
                end do
            end do
            v(blk(i), blk(i)) = om(kp)*xi(kp)*res%vth*c0*x0
        end do
        s = (s + transpose(s))/2
        t = (t + transpose(t))/2

        ! K = V T^-1 V and ohat1 = T^-1 V 1.
        allocate (one(n), r(n), kk(n, n), o1(n), piv(n))
        one = 1
        kk = t
        b = v
        call dgesv(n, n, kk, n, piv, b, n, info)
        if (info /= 0) goto 9
        kk = matmul(v, b)
        kk = (kk + transpose(kk))/2
        o1 = matmul(b, one)
        do i = 1, nh
            r(blk(i)) = om(nh + i)*c0*matmul(m0, [(1.0_dp, j=1, nv)])
        end do
        ! Diffusive solution e = a z^2 + w with 1^T w = 0, o = 2 a z ohat1.
        a = sum(r)/(2*dot_product(one, matmul(kk, one)))
        res%d_eff = -dot_product(one, matmul(kk, one))/(c0*sqrt(pi)/4)
        allocate (w(n), sys(n, n))
        sys = -s
        do j = 1, n
            sys(:, j) = sys(:, j) + one
        end do
        w = -(2*a*matmul(kk, one) - r)
        call solve(sys, w, info)
        if (info /= 0) goto 9

        ! Modes (-S) e = mu B e, B = -K, with mu > 0 are B-orthogonal to the
        ! Maxwellian 1. With e = P Q y (Q an orthonormal basis of 1^perp, P
        ! the B-orthogonal projector off 1) they solve the definite pencil
        ! (PQ)^T B (PQ) y = sigma Q^T (-S) Q y, sigma = 1/mu, whose largest
        ! sigma (the slowest spatial modes) carry relative accuracy. Rates
        ! beyond 1/sigma_floor decay within 1e-6 of the longest mode length
        ! and are capped there.
        m = n - 1
        b = -kk
        deallocate (sys)
        allocate (qb(n, m), pq(n, m), sys(m, m), cmat(m, m), mu(m), work(64*n))
        call complement_basis(n, qb)
        ev = matmul(b, one)
        pq = qb - spread(one, 2, m)*spread(matmul(ev, qb), 1, n)/dot_product(one, ev)
        sys = matmul(transpose(pq), matmul(b, pq))
        cmat = -matmul(transpose(qb), matmul(s, qb))
        sys = (sys + transpose(sys))/2
        cmat = (cmat + transpose(cmat))/2
        call dsygv(1, 'V', 'U', m, sys, m, cmat, m, mu, work, size(work), info)
        if (info /= 0) goto 9
        res%capped = count(mu < 1e-12_dp*mu(m))
        mu = 1/max(mu, 1e-12_dp*mu(m))
        allocate (vec(n, m), ohat(n, m))
        vec = matmul(pq, sys)
        b = t
        ohat = matmul(v, vec)
        call solve_many(b, ohat, info)
        if (info /= 0) goto 9

        ! Symmetric solution (alpha = beta): e - o = 0 at z = +l.
        deallocate (sys)
        allocate (sys(n, n), rhs(n))
        sys(:, 1) = one
        do k = 1, m
            lam = sqrt(mu(k))
            ex = exp(-2*lam*l)
            sys(:, k + 1) = (1 + ex)*vec(:, k) - lam*(1 - ex)*ohat(:, k)
        end do
        rhs = -(a*l**2*one + w - 2*a*l*o1)
        call solve(sys, rhs, info)
        if (info /= 0) goto 9

        ! e and o at the wall and the integral of e over -l < z < l.
        allocate (e_l(n), o_l(n), w0(n), w1(n), w3(n))
        e_l = a*l**2*one + w + rhs(1)*one
        o_l = 2*a*l*o1
        density = 0
        w0 = 2*a*l**3/3*one + 2*l*(w + rhs(1)*one)
        do k = 1, m
            lam = sqrt(mu(k))
            ex = exp(-2*lam*l)
            e_l = e_l + rhs(k + 1)*(1 + ex)*vec(:, k)
            o_l = o_l + rhs(k + 1)*lam*(1 - ex)*ohat(:, k)
            w0 = w0 + rhs(k + 1)*2*(1 - ex)/lam*vec(:, k)
        end do
        ! N = 4 pi c0 sum om m0.int(e); Gamma = 4 pi c0 v_t sum om xi m1.o;
        ! Q = T times the same with m3.
        do i = 1, nh
            density = density + om(nh + i)*dot_product(mom0, w0(blk(i)))
            w1(blk(i)) = om(nh + i)*xi(nh + i)*mom1
            w3(blk(i)) = om(nh + i)*xi(nh + i)*mom3
        end do
        density = 4*pi*c0*density
        res%tau = density/(2*l*sp%n)
        res%energy = dot_product(w3, o_l)/dot_product(w1, o_l)
        res%energy_flux = 4*pi*c0*res%vth*sp%t*dot_product(w3, o_l)/sp%n
        res%balance = 2*4*pi*c0*res%vth*dot_product(w1, o_l)/(2*l*sp%n) - 1
        status = WALL_SLAB_OK
        return
9       status = WALL_SLAB_LINEAR_ALGEBRA

    contains

        pure function blk(i) result(idx)
            integer, intent(in) :: i
            integer :: idx(nv)
            idx = [((i - 1)*nv + j, j=1, nv)]
        end function blk
    end subroutine wall_slab_solve

    !> Orthonormal basis of the complement of (1, ..., 1): columns 2..n of
    !> the Householder reflector that maps it to a multiple of e_1.
    subroutine complement_basis(n, q)
        integer, intent(in) :: n
        real(dp), intent(out) :: q(n, n - 1)
        real(dp) :: u(n)
        integer :: j
        u = 1
        u(1) = 1 + sqrt(real(n, dp))
        do j = 1, n - 1
            q(:, j) = -2*u*u(j + 1)/dot_product(u, u)
            q(j + 1, j) = q(j + 1, j) + 1
        end do
    end subroutine complement_basis

    subroutine solve(matrix, x, info)
        real(dp), intent(in) :: matrix(:, :)
        real(dp), intent(inout) :: x(:)
        integer, intent(out) :: info
        real(dp) :: a(size(x), size(x)), b(size(x), 1)
        integer :: piv(size(x))
        a = matrix
        b(:, 1) = x
        call dgesv(size(x), 1, a, size(x), piv, b, size(x), info)
        x = b(:, 1)
    end subroutine solve

    subroutine solve_many(matrix, x, info)
        real(dp), intent(in) :: matrix(:, :)
        real(dp), intent(inout) :: x(:, :)
        integer, intent(out) :: info
        real(dp), allocatable :: a(:, :)
        integer, allocatable :: piv(:)
        a = matrix
        allocate (piv(size(x, 1)))
        call dgesv(size(x, 1), size(x, 2), a, size(x, 1), piv, x, size(x, 1), info)
    end subroutine solve_many
end module milca_edge_wall_slab
