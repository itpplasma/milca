module milca_mrx_beltrami
    ! One relaxed region on a spline-Fourier map (docs/equilibrium-mrxmhd.md).
    ! A = A_theta grad theta + A_phi grad phi, each a regular B-spline basis in
    ! rho times cos(m theta - n nfp phi), and without stellarator symmetry also
    ! times sin(...). The discrete Taylor functional W = int B^2/2 dV -
    ! (mu/2) int A.B dV is quadratic in the coefficients y, W = y^T (K_B + mu
    ! K_H) y/2, its point Hessian is a FortSym leaf and its angular sums are 2D
    ! transforms of that Hessian (docs/spline-fourier-map.md (12)-(13)), so K
    ! is banded in rho with p + 1 slot blocks. The tangential trace of A at
    ! rho = 1 is prescribed: it fixes B.n, the toroidal flux and the gauge.
    ! Stationarity in the free coefficients is curl B = mu B, and dy/dmu solves
    ! with the same factor.
    !
    ! Components c = 1..nc: A_theta and A_phi of the cos coefficients (c = 1, 2)
    ! and, without stellarator symmetry (nc = 4), of the sin coefficients (3, 4).
    ! The map is the stellarator-symmetric R cos, Z sin of the spline-Fourier
    ! map plus, for nc = 4, the R sin, Z cos coefficients ga of the region.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_radial_basis, sf_map_initial, SF_OK, &
        sf_point_fields => point_fields, sf_analyse => analyse, sf_synthesize => synthesize
    use milca_mrx_beltrami_leaves, only: mrx_point_hessian, mrx_point_field, &
        mrx_point_hessian_jvp, mrx_point_field_jvp
    implicit none
    private
    public :: mrx_helicity_curvature, mrx_flux_density, pack_dofs
    public :: mrx_region_t, mrx_init, mrx_set_trace, mrx_solve, mrx_field_grid
    public :: mrx_integrals, mrx_vector_field, mrx_surface_field, mrx_interface_force
    public :: mrx_set_fluxes, mrx_shape_action, mrx_response, mrx_surface_field_jvp
    public :: mrx_flux_response, mrx_point_b, mrx_point_b_jacobian, mrx_set_normal, mrx_asym_map, mrx_point_field_at
    integer, parameter, public :: MRX_OK = 0, MRX_BAD_INPUT = 1, MRX_SINGULAR = 2
    real(dp), parameter :: pi = acos(-1.0_dp)
    ! Local variables v = (A_theta, A_theta_rho, A_theta_phi, A_phi, A_phi_rho,
    ! A_phi_theta): field, rho derivative and angular form. Of a cos
    ! coefficient form 0 is cos(m theta - n nfp phi), 1 is n nfp sin(...), 2 is
    ! -m sin(...); of a sin coefficient 0 is sin, 1 is -n nfp cos, 2 is m cos.
    integer, parameter :: vfield(6) = [1, 1, 1, 2, 2, 2], vrho(6) = [0, 1, 0, 0, 1, 0]
    integer, parameter :: vform(6) = [0, 0, 1, 0, 0, 2]

    type :: mrx_region_t
        integer :: nmode = 0, nbasis = 0, degree = 0, ndof = 0, kd = 0, nc = 2
        real(dp) :: mu = 0
        ! meff(k, f): poloidal number whose axis conditions hold for mode k of
        ! field f. A_phi is regular like a scalar, A_theta = A . e_theta
        ! carries rho^2 at m = 0 (docs/spline-fourier-map.md (4)).
        integer, allocatable :: meff(:, :)
        logical, allocatable :: fixed(:, :, :)
        ! Boundary slot: B.n fixes m A_phi + n nfp A_theta for m > 0 in each
        ! parity, so A_phi = y(nbasis, k, c_phi) + tie(k) A_theta with A_theta
        ! free there. The surface gradients grad chi(theta, phi), m > 0, are not
        ! a gauge in the regular A_rho = 0 space, they are part of the solution.
        ! m = 0 traces (toroidal flux, regular gauges) are fixed.
        real(dp), allocatable :: tie(:)
        ! y(slot, mode, component) and dy/dmu in the regular basis of the map
        real(dp), allocatable :: y(:, :, :), dy(:, :, :)
        ! R sin and Z cos coefficients of the map (slot, mode, 1:2), nc = 4 only
        real(dp), allocatable :: ga(:, :, :)
        ! lower symmetric band of K_B and K_H, kb(1 + i - j, j) = K(i, j), i >= j
        real(dp), allocatable :: kb(:, :), kh(:, :)
        ! factor of T^T (K_B + mu K_H) T with the fixed rows, from mrx_solve:
        ! band Cholesky (lower, kd + 1 rows) where it is definite, as for small
        ! mu, otherwise band LU with pivots
        real(dp), allocatable :: ab(:, :)
        integer, allocatable :: ipiv(:)
        logical :: cholesky = .false.
        ! sign of the definite matrix: -1 for a clockwise theta (J < 0)
        real(dp) :: ksign = 1
    end type

    abstract interface
        subroutine mrx_vector_field(x, a)
            ! a = (A_R, A_phi, A_Z) at x = (R, phi, Z)
            import :: dp
            real(dp), intent(in) :: x(3)
            real(dp), intent(out) :: a(3)
        end subroutine
    end interface

    interface
        subroutine dgbtrf(m, n, kl, ku, ab, ldab, ipiv, info)
            import :: dp
            integer, intent(in) :: m, n, kl, ku, ldab
            real(dp), intent(inout) :: ab(ldab, *)
            integer, intent(out) :: ipiv(*), info
        end subroutine
        subroutine dpbtrf(uplo, n, kd, ab, ldab, info)
            import :: dp
            character, intent(in) :: uplo
            integer, intent(in) :: n, kd, ldab
            real(dp), intent(inout) :: ab(ldab, *)
            integer, intent(out) :: info
        end subroutine
        subroutine dpbtrs(uplo, n, kd, nrhs, ab, ldab, b, ldb, info)
            import :: dp
            character, intent(in) :: uplo
            integer, intent(in) :: n, kd, nrhs, ldab, ldb
            real(dp), intent(in) :: ab(ldab, *)
            real(dp), intent(inout) :: b(ldb, *)
            integer, intent(out) :: info
        end subroutine
        subroutine dgbtrs(trans, n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
            import :: dp
            character, intent(in) :: trans
            integer, intent(in) :: n, kl, ku, nrhs, ldab, ldb
            real(dp), intent(in) :: ab(ldab, *)
            integer, intent(in) :: ipiv(*)
            real(dp), intent(inout) :: b(ldb, *)
            integer, intent(out) :: info
        end subroutine
    end interface
contains
    pure integer function dof(reg, slot, mode, comp)
        type(mrx_region_t), intent(in) :: reg
        integer, intent(in) :: slot, mode, comp
        dof = ((slot - 1)*reg%nc + comp - 1)*reg%nmode + mode
    end function

    pure integer function cfield(c)
        ! 1 for A_theta, 2 for A_phi
        integer, intent(in) :: c
        cfield = 1 + mod(c - 1, 2)
    end function

    pure integer function cpar(c)
        ! 1 for cos, 2 for sin coefficients
        integer, intent(in) :: c
        cpar = 1 + (c - 1)/2
    end function

    pure integer function vtrig(v, par)
        ! 0: cos, 1: sin of the phase, for local variable v of parity par
        integer, intent(in) :: v, par
        vtrig = min(vform(v), 1)
        if (par == 2) vtrig = 1 - vtrig
    end function

    pure real(dp) function vfactor(map, v, par, k) result(f)
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: v, par, k
        select case (vform(v))
        case (0)
            f = 1
        case (1)
            f = map%n(k)*map%nfp
        case default
            f = -map%m(k)
        end select
        if (par == 2 .and. vform(v) > 0) f = -f
    end function

    subroutine mrx_init(reg, map, status, ga)
        ! Basis and matrices on the fixed geometry of map (R cos, Z sin of
        ! map%y) and, without stellarator symmetry, ga (R sin, Z cos).
        type(mrx_region_t), intent(out) :: reg
        type(sf_map_t), intent(in) :: map
        integer, intent(out) :: status
        real(dp), intent(in), optional :: ga(:, :, :)
        integer :: k, c, p
        status = MRX_BAD_INPUT
        p = map%degree
        if (map%mpol < 2 .or. map%nbasis <= p + 1) return
        if (present(ga)) then
            if (any(shape(ga) /= [map%nbasis, map%nmode, 2])) return
            reg%nc = 4
            reg%ga = ga
        end if
        reg%nmode = map%nmode; reg%nbasis = map%nbasis; reg%degree = p
        reg%ndof = reg%nc*map%nbasis*map%nmode
        reg%kd = reg%nc*(p + 1)*map%nmode - 1
        allocate (reg%meff(map%nmode, 2), reg%fixed(map%nbasis, map%nmode, reg%nc))
        allocate (reg%y(map%nbasis, map%nmode, reg%nc), reg%dy(map%nbasis, map%nmode, reg%nc))
        reg%y = 0; reg%dy = 0
        reg%meff(:, 2) = map%m
        reg%meff(:, 1) = merge(2, map%m, map%m == 0)
        reg%fixed = .false.
        do c = 1, reg%nc
            do k = 1, map%nmode
                reg%fixed(1:map%naxis(min(reg%meff(k, cfield(c)), p + 1)), k, c) = .true.
            end do
            ! per parity: A_phi tied or a gauge, A_theta at m = 0 fixed by B.n
            if (cfield(c) == 2) then
                reg%fixed(map%nbasis, :, c) = .true.
            else
                reg%fixed(map%nbasis, :, c) = map%m == 0
            end if
            if (map%annulus) then
                ! Between two surfaces grad chi(theta, phi) is a gauge: it is
                ! fixed on the inner one, so the outer A_phi(m = 0, n /= 0) is free.
                reg%fixed(1, :, c) = .true.
                if (cfield(c) == 2) reg%fixed(map%nbasis, :, c) = map%m > 0 .or. map%n == 0
            end if
        end do
        ! sin(0) = 0: the sin coefficients have no (0, 0) mode
        if (reg%nc == 4) reg%fixed(:, 1, 3:4) = .true.
        allocate (reg%tie(map%nmode))
        reg%tie = 0
        where (map%m > 0) reg%tie = -real(map%n*map%nfp, dp)/max(map%m, 1)
        call assemble(reg, map)
        status = MRX_OK
    end subroutine

    subroutine mrx_asym_map(map, outer, inner, axis_rs, axis_zc, ga, status)
        ! R sin, Z cos coefficients ga(slot, mode, 1:2) of the region map from
        ! those of its surfaces (outer(mode, 1:2), inner for an annulus) and the
        ! axis (sin and cos coefficients in n), interpolated as the R cos, Z sin
        ! part of the map. Z cos has the parity of R cos and R sin that of
        ! Z sin, so sf_map_initial interpolates them in swapped slots.
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: outer(:, :), inner(:, :), axis_rs(0:), axis_zc(0:)
        real(dp), intent(out) :: ga(:, :, :)
        integer, intent(out) :: status
        type(sf_map_t) :: s
        s = map
        s%y = 0
        s%y(s%nbasis, :, 1) = outer(:, 2)
        s%y(s%nbasis, :, 2) = outer(:, 1)
        if (map%annulus) then
            s%y(1, :, 1) = inner(:, 2)
            s%y(1, :, 2) = inner(:, 1)
        end if
        call sf_map_initial(s, axis_zc, axis_rs, status)
        status = merge(MRX_OK, MRX_BAD_INPUT, status == SF_OK)
        ga(:, :, 1) = s%y(:, :, 2)
        ga(:, :, 2) = s%y(:, :, 1)
    end subroutine

    subroutine assemble(reg, map)
        type(mrx_region_t), intent(inout) :: reg
        type(sf_map_t), intent(in) :: map
        real(dp), allocatable :: u(:, :, :), h0(:, :, :), h1(:, :, :)
        real(dp), allocatable :: t(:, :, :, :), jac(:, :)
        real(dp) :: weight
        integer :: color, e, g, r, p, nq
        p = map%degree
        nq = 2*reg%nc
        allocate (reg%kb(reg%kd + 1, reg%ndof), reg%kh(reg%kd + 1, reg%ndof))
        reg%kb = 0; reg%kh = 0
        ! Elements of one colour share no slot, so they add without races.
        do color = 0, p
            !$omp parallel do schedule(dynamic) private(g, r, u, h0, h1, t, jac, weight)
            do e = 1 + color, map%nelem, p + 1
                allocate (u(map%ntheta, map%nphi, 10))
                allocate (h0(map%ntheta, map%nphi, 21), h1(map%ntheta, map%nphi, 21))
                allocate (jac(map%ntheta, map%nphi), t(map%nmode, map%nmode, nq, nq))
                do g = 1, map%ngauss
                    r = g + map%ngauss*(e - 1)
                    call map_fields(reg, map, e, map%psi(:, :, :, r), u)
                    call point_hessian(u, 0.0_dp, jac, h0)
                    call point_hessian(u, 1.0_dp, jac, h1)
                    h1 = h1 - h0
                    weight = map%wrad(r)*4*pi**2/(map%ntheta*map%nphi)
                    call angular_blocks(map, reg%nc/2, h0, t)
                    call add_band(reg, map, r, e, weight, t, reg%kb)
                    call angular_blocks(map, reg%nc/2, h1, t)
                    call add_band(reg, map, r, e, weight, t, reg%kh)
                end do
                deallocate (u, h0, h1, jac, t)
            end do
            !$omp end parallel do
        end do
    end subroutine

    subroutine point_hessian(u, mu, jac, h)
        real(dp), intent(in) :: u(:, :, :), mu
        real(dp), intent(out) :: jac(:, :), h(:, :, :)
        call mrx_point_hessian(u(:, :, 1), u(:, :, 2), u(:, :, 3), u(:, :, 4), u(:, :, 5), &
            u(:, :, 6), u(:, :, 7), u(:, :, 8), mu, jac, h(:, :, 1), h(:, :, 2), h(:, :, 3), &
            h(:, :, 4), h(:, :, 5), h(:, :, 6), h(:, :, 7), h(:, :, 8), h(:, :, 9), h(:, :, 10), &
            h(:, :, 11), h(:, :, 12), h(:, :, 13), h(:, :, 14), h(:, :, 15), h(:, :, 16), &
            h(:, :, 17), h(:, :, 18), h(:, :, 19), h(:, :, 20), h(:, :, 21))
    end subroutine

    subroutine angular_blocks(map, npar, h, t)
        ! t(k, k', q, q') = sum_ij sum_{v in q, v' in q'} h_vv' f_v,k f_v',k' over
        ! the angular grid, q = 2 (component - 1) + rho derivative + 1. With the
        ! transform H(M, N) of h_vv', products of cos/sin of the phases
        ! (k + k') and (k - k') are exact for the grid sums
        ! (docs/spline-fourier-map.md (12)-(13)).
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: npar
        real(dp), intent(in) :: h(:, :, :)
        real(dp), intent(out) :: t(:, :, :, :)
        complex(dp) :: spec(-2*map%mpol:2*map%mpol, -2*map%ntor:2*map%ntor), sd, ss
        real(dp) :: ai, aj, val
        integer :: i, j, k, kk, q, qq, ti, tj, pi_, pj
        t = 0
        do j = 1, 6
            do i = 1, 6
                associate (hij => h(:, :, min(i, j) + max(i, j)*(max(i, j) - 1)/2))
                    if (maxval(abs(hij)) <= 0) cycle
                    call sf_analyse(map, hij, 2*map%mpol, 2*map%ntor, spec)
                end associate
                do pj = 1, npar
                    do pi_ = 1, npar
                        q = 2*(vfield(i) + 2*(pi_ - 1) - 1) + vrho(i) + 1
                        qq = 2*(vfield(j) + 2*(pj - 1) - 1) + vrho(j) + 1
                        ti = vtrig(i, pi_); tj = vtrig(j, pj)
                        do kk = 1, map%nmode
                            aj = vfactor(map, j, pj, kk)
                            if (abs(aj) <= 0) cycle
                            if (tj == 1 .and. kk == 1) cycle
                            do k = 1, map%nmode
                                ai = vfactor(map, i, pi_, k)
                                if (abs(ai) <= 0) cycle
                                if (ti == 1 .and. k == 1) cycle
                                sd = spec(map%m(k) - map%m(kk), map%n(k) - map%n(kk))
                                ss = spec(map%m(k) + map%m(kk), map%n(k) + map%n(kk))
                                if (ti == 0 .and. tj == 0) then
                                    val = real(sd) + real(ss)
                                else if (ti == 1 .and. tj == 1) then
                                    val = real(sd) - real(ss)
                                else if (ti == 1) then
                                    val = aimag(ss) + aimag(sd)
                                else
                                    val = aimag(ss) - aimag(sd)
                                end if
                                t(k, kk, q, qq) = t(k, kk, q, qq) + 0.5_dp*ai*aj*val
                            end do
                        end do
                    end do
                end do
            end do
        end do
    end subroutine

    subroutine add_band(reg, map, r, e, weight, t, band)
        type(mrx_region_t), intent(in) :: reg
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: r, e
        real(dp), intent(in) :: weight, t(:, :, :, :)
        real(dp), intent(inout) :: band(:, :)
        integer :: a, aa, q, qq, k, kk, row, col, nq
        real(dp) :: pk, pkk
        logical :: nonzero(2*reg%nc, 2*reg%nc)
        nq = 2*reg%nc
        do qq = 1, nq
            do q = 1, nq
                nonzero(q, qq) = maxval(abs(t(:, :, q, qq))) > 0
            end do
        end do
        do qq = 1, nq
            do aa = 0, reg%degree
                do kk = 1, reg%nmode
                    pkk = map%psi(aa, mod(qq - 1, 2), reg%meff(kk, cfield((qq + 1)/2)), r)
                    if (abs(pkk) <= 0) cycle
                    col = dof(reg, e + aa, kk, (qq + 1)/2)
                    do q = 1, nq
                        ! the helicity matrix couples a quarter of the blocks
                        if (.not. nonzero(q, qq)) cycle
                        do a = 0, reg%degree
                            do k = 1, reg%nmode
                                row = dof(reg, e + a, k, (q + 1)/2)
                                if (row < col) cycle
                                pk = map%psi(a, mod(q - 1, 2), reg%meff(k, cfield((q + 1)/2)), r)
                                band(1 + row - col, col) = band(1 + row - col, col) &
                                    + weight*pk*pkk*t(k, kk, q, qq)
                            end do
                        end do
                    end do
                end do
            end do
        end do
    end subroutine

    subroutine mrx_set_trace(reg, map, field, status, inner)
        ! Boundary data at rho = 1 from a vector potential in cylindrical
        ! components: its trace A_theta = A . dX/dtheta, A_phi = A . dX/dphi
        ! on the cos (and sin) modes gives B.n, the toroidal flux and the m = 0
        ! gauges. inner sets the whole trace at rho = 0 of an annulus, which
        ! fixes the gauge, and with the outer trace the poloidal flux.
        type(mrx_region_t), intent(inout) :: reg
        type(sf_map_t), intent(in) :: map
        procedure(mrx_vector_field) :: field
        integer, intent(out) :: status
        logical, intent(in), optional :: inner
        real(dp) :: grid(map%ntheta, map%nphi, 2), v(6), av(3), ph, rc, zs, rs, zc, cs, sn
        complex(dp) :: spec(-map%mpol:map%mpol, -map%ntor:map%ntor)
        integer :: i, j, k, f, slot, par
        status = MRX_BAD_INPUT
        slot = reg%nbasis
        if (present(inner)) then
            if (inner .and. .not. map%annulus) return
            if (inner) slot = 1
        end if
        ! At rho = 0 and 1 only the first and last clamped B-splines are
        ! nonzero, so their coefficients give R, Z and the angular derivatives.
        do j = 1, map%nphi
            do i = 1, map%ntheta
                v = 0
                do k = 1, map%nmode
                    ph = map%m(k)*map%theta(i) - map%n(k)*map%nfp*map%phi(j)
                    cs = cos(ph); sn = sin(ph)
                    rc = map%y(slot, k, 1); zs = map%y(slot, k, 2)
                    v = v + [rc*cs, -map%m(k)*rc*sn, map%n(k)*map%nfp*rc*sn, &
                             zs*sn, map%m(k)*zs*cs, -map%n(k)*map%nfp*zs*cs]
                    if (reg%nc == 4) then
                        rs = reg%ga(slot, k, 1); zc = reg%ga(slot, k, 2)
                        v = v + [rs*sn, map%m(k)*rs*cs, -map%n(k)*map%nfp*rs*cs, &
                                 zc*cs, -map%m(k)*zc*sn, map%n(k)*map%nfp*zc*sn]
                    end if
                end do
                call field([v(1), map%phi(j), v(4)], av)
                grid(i, j, 1) = av(1)*v(2) + av(3)*v(5)
                grid(i, j, 2) = av(1)*v(3) + av(3)*v(6) + av(2)*v(1)
            end do
        end do
        do f = 1, 2
            call sf_analyse(map, grid(:, :, f), map%mpol, map%ntor, spec)
            do k = 1, reg%nmode
                reg%y(slot, k, f) = real(spec(map%m(k), map%n(k))) &
                    *merge(1, 2, map%m(k) == 0 .and. map%n(k) == 0)/(map%ntheta*map%nphi)
                if (reg%nc == 4 .and. k > 1) &
                    reg%y(slot, k, f + 2) = aimag(spec(map%m(k), map%n(k)))*2/(map%ntheta*map%nphi)
            end do
        end do
        if (slot == reg%nbasis) then
            do par = 1, reg%nc/2
                reg%y(slot, :, 2*par) = reg%y(slot, :, 2*par) - reg%tie*reg%y(slot, :, 2*par - 1)
            end do
        end if
        status = MRX_OK
    end subroutine

    subroutine mrx_solve(reg, mu, status)
        ! (K_B + mu K_H) y = 0 in the free rows, with the axis slots and the
        ! fixed boundary values imposed and the tied boundary A_phi eliminated
        ! (T^T K T). The factor is kept for mrx_response, which gives
        ! dy/dmu = -(T^T K T)^-1 T^T K_H y.
        type(mrx_region_t), intent(inout) :: reg
        real(dp), intent(in) :: mu
        integer, intent(out) :: status
        real(dp), allocatable :: rhs(:, :), y0(:), lower(:, :)
        logical, allocatable :: fix(:)
        real(dp) :: val
        integer :: n, kd, i, j, k, it, ip, info, par
        n = reg%ndof; kd = reg%kd
        if (allocated(reg%ab)) deallocate (reg%ab, reg%ipiv)
        allocate (reg%ab(3*kd + 1, n), reg%ipiv(n), rhs(n, 1), y0(n), fix(n))
        associate (ab => reg%ab)
            fix = pack_flags(reg, reg%fixed)
            y0 = merge(pack_dofs(reg, reg%y), 0.0_dp, fix)
            rhs(:, 1) = -band_product(reg%kb, kd, y0) - mu*band_product(reg%kh, kd, y0)
            ab = 0
            do j = 1, n
                do i = j, min(n, j + kd)
                    val = reg%kb(1 + i - j, j) + mu*reg%kh(1 + i - j, j)
                    ab(2*kd + 1 + i - j, j) = val
                    ab(2*kd + 1 + j - i, i) = val
                end do
            end do
            ! The tied pairs lie in the last slot, so T^T K T keeps the band.
            do par = 1, reg%nc/2
                do k = 1, reg%nmode
                    if (abs(reg%tie(k)) <= 0) cycle
                    it = dof(reg, reg%nbasis, k, 2*par - 1); ip = dof(reg, reg%nbasis, k, 2*par)
                    do i = max(1, ip - kd), n
                        ab(2*kd + 1 + i - it, it) = ab(2*kd + 1 + i - it, it) &
                            + reg%tie(k)*ab(2*kd + 1 + i - ip, ip)
                    end do
                    do j = max(1, ip - kd), n
                        ab(2*kd + 1 + it - j, j) = ab(2*kd + 1 + it - j, j) &
                            + reg%tie(k)*ab(2*kd + 1 + ip - j, j)
                    end do
                    rhs(it, 1) = rhs(it, 1) + reg%tie(k)*rhs(ip, 1)
                end do
            end do
            do j = 1, n
                do i = max(1, j - kd), min(n, j + kd)
                    if (fix(i) .or. fix(j)) ab(2*kd + 1 + i - j, j) = merge(1.0_dp, 0.0_dp, i == j)
                end do
            end do
            where (fix) rhs(:, 1) = y0
        end associate
        status = MRX_SINGULAR
        ! Cholesky on the lower band first: half the work of LU and blocked.
        ! The energy matrix carries 1/J, so it is negative definite for a
        ! clockwise poloidal angle (J < 0): factor -K then.
        lower = reg%ab(2*kd + 1:3*kd + 1, :)
        reg%ksign = 1
        do i = 1, n
            if (.not. fix(i)) then
                reg%ksign = sign(1.0_dp, lower(1, i))
                exit
            end if
        end do
        where (spread(.not. fix, 1, kd + 1)) lower = reg%ksign*lower
        call dpbtrf('L', n, kd, lower, kd + 1, info)
        reg%cholesky = info == 0
        if (reg%cholesky) then
            call move_alloc(lower, reg%ab)
            where (.not. fix) rhs(:, 1) = reg%ksign*rhs(:, 1)
            call dpbtrs('L', n, kd, 1, reg%ab, kd + 1, rhs, n, info)
        else
            deallocate (lower)
            call dgbtrf(n, n, kd, kd, reg%ab, 3*kd + 1, reg%ipiv, info)
            if (info /= 0) return
            call dgbtrs('N', n, kd, kd, 1, reg%ab, 3*kd + 1, reg%ipiv, rhs, n, info)
        end if
        if (info /= 0) return
        call unpack_dofs(reg, rhs(:, 1), reg%y)
        do par = 1, reg%nc/2
            reg%y(reg%nbasis, :, 2*par) = reg%y(reg%nbasis, :, 2*par) &
                + reg%tie*reg%y(reg%nbasis, :, 2*par - 1)
        end do
        reg%mu = mu
        call mrx_response(reg, band_product(reg%kh, kd, pack_dofs(reg, reg%y)), reg%dy, status)
    end subroutine

    subroutine mrx_response(reg, r, dy, status)
        ! dy = -(T^T K T)^-1 T^T r in the free rows, zero in the fixed ones and
        ! tied through the boundary slot: the response of y to a perturbation
        ! r = (dK) y of the equations (shape: mrx_shape_action, mu: K_H y).
        type(mrx_region_t), intent(in) :: reg
        real(dp), intent(in) :: r(:)
        real(dp), intent(out) :: dy(:, :, :)
        integer, intent(out) :: status
        real(dp) :: rhs(reg%ndof, 1)
        integer :: k, it, ip, info, par
        status = MRX_SINGULAR
        if (.not. allocated(reg%ab)) return
        rhs(:, 1) = -r
        do par = 1, reg%nc/2
            do k = 1, reg%nmode
                if (abs(reg%tie(k)) <= 0) cycle
                it = dof(reg, reg%nbasis, k, 2*par - 1); ip = dof(reg, reg%nbasis, k, 2*par)
                rhs(it, 1) = rhs(it, 1) + reg%tie(k)*rhs(ip, 1)
            end do
        end do
        where (pack_flags(reg, reg%fixed)) rhs(:, 1) = 0
        if (reg%cholesky) then
            rhs(:, 1) = reg%ksign*rhs(:, 1)
            call dpbtrs('L', reg%ndof, reg%kd, 1, reg%ab, reg%kd + 1, rhs, reg%ndof, info)
        else
            call dgbtrs('N', reg%ndof, reg%kd, reg%kd, 1, reg%ab, 3*reg%kd + 1, reg%ipiv, &
                        rhs, reg%ndof, info)
        end if
        if (info /= 0) return
        call unpack_dofs(reg, rhs(:, 1), dy)
        do par = 1, reg%nc/2
            dy(reg%nbasis, :, 2*par) = dy(reg%nbasis, :, 2*par) + reg%tie*dy(reg%nbasis, :, 2*par - 1)
        end do
        status = MRX_OK
    end subroutine

    subroutine mrx_set_fluxes(reg, psi_t, psi_p)
        ! Boundary data of a region bounded by interfaces (B.n = 0): toroidal
        ! flux psi_t = 2 pi [A_theta,00], poloidal flux psi_p = -2 pi [A_phi,00]
        ! across the region, all other traces and the inner gauge zero.
        type(mrx_region_t), intent(inout) :: reg
        real(dp), intent(in) :: psi_t, psi_p
        reg%y(reg%nbasis, :, :) = 0
        reg%y(1, :, :) = 0
        reg%y(reg%nbasis, 1, 1) = psi_t/(2*pi)
        reg%y(reg%nbasis, 1, 2) = -psi_p/(2*pi)
    end subroutine

    subroutine mrx_set_normal(reg, map, bn, bnc)
        ! Normal field on the outer surface, b^rho = sqrt(g) B . grad rho =
        ! sum_k bn(k) sin(m_k theta - n_k nfp phi) + bnc(k) cos(...). With A =
        ! (a cos + s sin)(grad theta, grad phi): b^rho has sin coefficients
        ! -(m a_phi + n nfp a_theta) and cos coefficients m s_phi + n nfp
        ! s_theta, which fix the tied A_phi for m > 0 and A_theta for m = 0.
        ! The (0, 0) traces (fluxes) are left as they are.
        type(mrx_region_t), intent(inout) :: reg
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: bn(:)
        real(dp), intent(in), optional :: bnc(:)
        integer :: k
        do k = 2, reg%nmode
            if (map%m(k) > 0) then
                reg%y(reg%nbasis, k, 1) = 0
                reg%y(reg%nbasis, k, 2) = -bn(k)/map%m(k)
            else
                reg%y(reg%nbasis, k, 1) = -bn(k)/(map%n(k)*map%nfp)
                reg%y(reg%nbasis, k, 2) = 0
            end if
            if (reg%nc < 4 .or. .not. present(bnc)) cycle
            if (map%m(k) > 0) then
                reg%y(reg%nbasis, k, 3) = 0
                reg%y(reg%nbasis, k, 4) = bnc(k)/map%m(k)
            else
                reg%y(reg%nbasis, k, 3) = bnc(k)/(map%n(k)*map%nfp)
                reg%y(reg%nbasis, k, 4) = 0
            end if
        end do
    end subroutine

    subroutine mrx_flux_response(reg, dpsi_t, dpsi_p, dy, status)
        ! dy/d(psi_t, psi_p) . (dpsi_t, dpsi_p): the fixed boundary values move
        ! and the free coefficients respond through the kept factor.
        type(mrx_region_t), intent(in) :: reg
        real(dp), intent(in) :: dpsi_t, dpsi_p
        real(dp), intent(out) :: dy(:, :, :)
        integer, intent(out) :: status
        real(dp) :: d0(reg%nbasis, reg%nmode, reg%nc), x(reg%ndof)
        d0 = 0
        d0(reg%nbasis, 1, 1) = dpsi_t/(2*pi)
        d0(reg%nbasis, 1, 2) = -dpsi_p/(2*pi)
        x = pack_dofs(reg, d0)
        call mrx_response(reg, band_product(reg%kb, reg%kd, x) &
                          + reg%mu*band_product(reg%kh, reg%kd, x), dy, status)
        dy = dy + d0
    end subroutine

    subroutine mrx_shape_action(reg, map, dmap, r)
        ! r = (dK/dX . dX) y: the change of the equations at fixed y when the
        ! map coefficients change by dmap(slot, mode, :) (R cos, Z sin and, for
        ! nc = 4, R sin, Z cos), from the tangent of the point Hessian, summed
        ! on the quadrature grid.
        type(mrx_region_t), intent(in) :: reg
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: dmap(:, :, :)
        real(dp), intent(out) :: r(:)
        real(dp), allocatable :: u(:, :, :), du(:, :, :)
        real(dp), allocatable :: v(:, :, :), dh(:, :, :), djac(:, :), g(:, :)
        complex(dp), allocatable :: spec(:, :)
        real(dp) :: c(reg%nbasis, reg%nmode, reg%nc), weight, val
        integer :: rr, e, i, j, k, aa, cc, par
        allocate (u(map%ntheta, map%nphi, 10))
        allocate (du(map%ntheta, map%nphi, 10), v(map%ntheta, map%nphi, 6))
        allocate (dh(map%ntheta, map%nphi, 21), djac(map%ntheta, map%nphi), g(map%ntheta, map%nphi))
        allocate (spec(-map%mpol:map%mpol, -map%ntor:map%ntor))
        c = 0
        do rr = 1, map%nrad
            e = map%elem(rr)
            call map_fields(reg, map, e, map%psi(:, :, :, rr), u)
            call map_fields(reg, map, e, map%psi(:, :, :, rr), du, dmap)
            call local_fields(reg, map, e, map%psi(:, :, :, rr), reg%y, v)
            call mrx_point_hessian_jvp(u(:, :, 1), u(:, :, 2), u(:, :, 3), u(:, :, 4), &
                u(:, :, 5), u(:, :, 6), u(:, :, 7), u(:, :, 8), reg%mu, du(:, :, 1), du(:, :, 2), &
                du(:, :, 3), du(:, :, 4), du(:, :, 5), du(:, :, 6), du(:, :, 7), du(:, :, 8), &
                0.0_dp, djac, dh(:, :, 1), dh(:, :, 2), dh(:, :, 3), dh(:, :, 4), dh(:, :, 5), &
                dh(:, :, 6), dh(:, :, 7), dh(:, :, 8), dh(:, :, 9), dh(:, :, 10), dh(:, :, 11), &
                dh(:, :, 12), dh(:, :, 13), dh(:, :, 14), dh(:, :, 15), dh(:, :, 16), &
                dh(:, :, 17), dh(:, :, 18), dh(:, :, 19), dh(:, :, 20), dh(:, :, 21))
            weight = map%wrad(rr)*4*pi**2/(map%ntheta*map%nphi)
            do i = 1, 6
                g = 0
                do j = 1, 6
                    g = g + dh(:, :, min(i, j) + max(i, j)*(max(i, j) - 1)/2)*v(:, :, j)
                end do
                call sf_analyse(map, g, map%mpol, map%ntor, spec)
                do par = 1, reg%nc/2
                    cc = vfield(i) + 2*(par - 1)
                    do k = 1, reg%nmode
                        val = vfactor(map, i, par, k)
                        if (vtrig(i, par) == 0) then
                            val = val*real(spec(map%m(k), map%n(k)))
                        else
                            val = val*aimag(spec(map%m(k), map%n(k)))
                        end if
                        do aa = 0, reg%degree
                            c(e + aa, k, cc) = c(e + aa, k, cc) &
                                + weight*map%psi(aa, vrho(i), reg%meff(k, vfield(i)), rr)*val
                        end do
                    end do
                end do
            end do
        end do
        r = pack_dofs(reg, c)
    end subroutine

    subroutine mrx_flux_density(reg, map, b)
        ! b(:, :, 1:3, r) = curl A = (b^rho, b^theta, b^phi), J times the contravariant
        ! field, at the points of map. It does not depend on R and Z.
        type(mrx_region_t), intent(in) :: reg
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: b(:, :, :, :)
        real(dp) :: v(map%ntheta, map%nphi, 6)
        integer :: r
        do r = 1, map%nrad
            call local_fields(reg, map, map%elem(r), map%psi(:, :, :, r), reg%y, v)
            b(:, :, 1, r) = v(:, :, 6) - v(:, :, 3)
            b(:, :, 2, r) = -v(:, :, 5)
            b(:, :, 3, r) = v(:, :, 2)
        end do
    end subroutine

    subroutine local_fields(reg, map, e, psi, y, v)
        ! v(i, j, :) the six local variables of the potential with
        ! coefficients y on the angular grid.
        type(mrx_region_t), intent(in) :: reg
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: e
        real(dp), intent(in) :: psi(0:, 0:, 0:), y(:, :, :)
        real(dp), intent(out) :: v(:, :, :)
        complex(dp) :: coef(map%nmode), grid(map%ntheta, map%nphi)
        real(dp) :: rad
        integer :: i, k, c, par
        v = 0
        do i = 1, 6
            do par = 1, reg%nc/2
                c = vfield(i) + 2*(par - 1)
                do k = 1, map%nmode
                    rad = sum(psi(:, vrho(i), reg%meff(k, vfield(i)))*y(e:e + reg%degree, k, c))
                    coef(k) = rad*vfactor(map, i, par, k)
                end do
                call sf_synthesize(map, coef, grid)
                v(:, :, i) = v(:, :, i) + merge(real(grid), aimag(grid), vtrig(i, par) == 0)
            end do
        end do
    end subroutine

    subroutine map_fields(reg, map, e, psi, u, ycoef)
        ! u(i, j, :) the ten local variables of the region map (the first
        ! eight: R, R_rho, R_theta, R_phi, Z, ...) on the angular grid, of the
        ! map itself or, with ycoef(slot, mode, :), of the coefficients ycoef
        ! (R cos, Z sin and, for nc = 4, R sin, Z cos).
        type(mrx_region_t), intent(in) :: reg
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: e
        real(dp), intent(in) :: psi(0:, 0:, 0:)
        real(dp), intent(out) :: u(:, :, :)
        real(dp), intent(in), optional :: ycoef(:, :, :)
        real(dp) :: a(map%nmode, 0:1, 3), rs(map%nmode, 0:1), zc(map%nmode, 0:1)
        complex(dp) :: coef(map%nmode), grid(map%ntheta, map%nphi), fac(map%nmode)
        integer :: k, d, f, w
        a = 0; rs = 0; zc = 0
        do d = 0, 1
            do k = 1, map%nmode
                do f = 1, 2
                    if (present(ycoef)) then
                        a(k, d, f) = sum(psi(:, d, map%m(k))*ycoef(e:e + map%degree, k, f))
                    else
                        a(k, d, f) = sum(psi(:, d, map%m(k))*map%y(e:e + map%degree, k, f))
                    end if
                end do
                if (reg%nc < 4) cycle
                if (present(ycoef)) then
                    rs(k, d) = sum(psi(:, d, map%m(k))*ycoef(e:e + map%degree, k, 3))
                    zc(k, d) = sum(psi(:, d, map%m(k))*ycoef(e:e + map%degree, k, 4))
                else
                    rs(k, d) = sum(psi(:, d, map%m(k))*reg%ga(e:e + map%degree, k, 1))
                    zc(k, d) = sum(psi(:, d, map%m(k))*reg%ga(e:e + map%degree, k, 2))
                end if
            end do
        end do
        call sf_point_fields(map, a, u)
        if (reg%nc < 4) return
        ! R sin: Im of the series, Z cos: Re; derivatives as for the symmetric part
        do w = 1, 8
            d = merge(1, 0, w == 2 .or. w == 6)
            fac = 1
            if (w == 3 .or. w == 7) fac = cmplx(0, map%m, dp)
            if (w == 4 .or. w == 8) fac = cmplx(0, -map%n*map%nfp, dp)
            if (w <= 4) then
                coef = rs(:, d)*fac
            else
                coef = zc(:, d)*fac
            end if
            call sf_synthesize(map, coef, grid)
            u(:, :, w) = u(:, :, w) + merge(aimag(grid), real(grid), w <= 4)
        end do
    end subroutine

    subroutine mrx_integrals(reg, energy, helicity)
        ! int B^2/2 dV = y^T K_B y/2 and int A.B dV = -y^T K_H y for a
        ! counterclockwise theta. A clockwise theta (J < 0) turns the discrete
        ! functional into -W, with the same stationary point, so both carry
        ! the sign ksign of the definite matrix found by mrx_solve.
        type(mrx_region_t), intent(in) :: reg
        real(dp), intent(out) :: energy, helicity
        real(dp) :: y(reg%ndof)
        y = pack_dofs(reg, reg%y)
        energy = reg%ksign*dot_product(y, band_product(reg%kb, reg%kd, y))/2
        helicity = -reg%ksign*dot_product(y, band_product(reg%kh, reg%kd, y))
    end subroutine

    subroutine mrx_helicity_curvature(reg, curvature)
        ! Second derivative in mu of the stationary value of int B^2/2 dV -
        ! mu/2 int A.B dV at fixed fluxes: -1/2 d(int A.B dV)/dmu
        type(mrx_region_t), intent(in) :: reg
        real(dp), intent(out) :: curvature
        curvature = reg%ksign*dot_product(pack_dofs(reg, reg%dy), &
            band_product(reg%kh, reg%kd, pack_dofs(reg, reg%y)))
    end subroutine

    function pack_dofs(reg, c) result(x)
        type(mrx_region_t), intent(in) :: reg
        real(dp), intent(in) :: c(:, :, :)
        real(dp) :: x(reg%ndof)
        integer :: s, k, j
        do j = 1, reg%nc
            do k = 1, reg%nmode
                do s = 1, reg%nbasis
                    x(dof(reg, s, k, j)) = c(s, k, j)
                end do
            end do
        end do
    end function

    function pack_flags(reg, f) result(x)
        type(mrx_region_t), intent(in) :: reg
        logical, intent(in) :: f(:, :, :)
        logical :: x(reg%ndof)
        integer :: s, k, j
        do j = 1, reg%nc
            do k = 1, reg%nmode
                do s = 1, reg%nbasis
                    x(dof(reg, s, k, j)) = f(s, k, j)
                end do
            end do
        end do
    end function

    subroutine unpack_dofs(reg, x, c)
        type(mrx_region_t), intent(in) :: reg
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: c(:, :, :)
        integer :: s, k, j
        do j = 1, reg%nc
            do k = 1, reg%nmode
                do s = 1, reg%nbasis
                    c(s, k, j) = x(dof(reg, s, k, j))
                end do
            end do
        end do
    end subroutine

    function band_product(band, kd, x) result(y)
        ! y = K x for K symmetric with lower band band(1 + i - j, j) = K(i, j).
        real(dp), intent(in) :: band(:, :), x(:)
        integer, intent(in) :: kd
        real(dp) :: y(size(x))
        integer :: i, j, n
        n = size(x)
        y = 0
        do j = 1, n
            y(j) = y(j) + band(1, j)*x(j)
            do i = j + 1, min(n, j + kd)
                y(i) = y(i) + band(1 + i - j, j)*x(j)
                y(j) = y(j) + band(1 + i - j, j)*x(i)
            end do
        end do
    end function

    subroutine mrx_field_grid(reg, map, r, x, b, jac)
        ! At radial quadrature point r on the angular grid: x = (R, phi, Z),
        ! b = (B_R, B_phi, B_Z) and the Jacobian J.
        type(mrx_region_t), intent(in) :: reg
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: r
        real(dp), intent(out) :: x(:, :, :), b(:, :, :), jac(:, :)
        call field_on_grid(reg, map, map%elem(r), map%psi(:, :, :, r), x, b, jac)
    end subroutine

    subroutine mrx_surface_field(reg, map, rho, x, b, jac, status)
        ! As mrx_field_grid on the surface rho, e.g. an interface at 0 or 1.
        type(mrx_region_t), intent(in) :: reg
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: rho
        real(dp), intent(out) :: x(:, :, :), b(:, :, :), jac(:, :)
        integer, intent(out) :: status
        real(dp) :: psi(0:map%degree, 0:1, 0:map%mpol)
        integer :: e
        call sf_map_radial_basis(map, rho, e, psi, status)
        if (status /= SF_OK) then
            status = MRX_BAD_INPUT
            return
        end if
        call field_on_grid(reg, map, e, psi, x, b, jac)
        status = MRX_OK
    end subroutine

    subroutine mrx_interface_force(inner, map_in, outer, map_out, p_in, p_out, f, status)
        ! f = [[p + B^2/2]] = p_out + B_out^2/2 - p_in - B_in^2/2 on the angular
        ! grid of the interface, which is rho = 1 of map_in and rho = 0 of the
        ! annulus map_out (same surface coefficients and grid).
        type(mrx_region_t), intent(in) :: inner, outer
        type(sf_map_t), intent(in) :: map_in, map_out
        real(dp), intent(in) :: p_in, p_out
        real(dp), intent(out) :: f(:, :)
        integer, intent(out) :: status
        real(dp), dimension(map_in%ntheta, map_in%nphi, 3) :: x1, b1, x2, b2
        real(dp), dimension(map_in%ntheta, map_in%nphi) :: j1, j2
        status = MRX_BAD_INPUT
        if (.not. map_out%annulus .or. map_out%ntheta /= map_in%ntheta &
            .or. map_out%nphi /= map_in%nphi) return
        if (maxval(abs(map_out%y(1, :, 1:2) - map_in%y(map_in%nbasis, :, 1:2))) > 0) return
        call mrx_surface_field(inner, map_in, 1.0_dp, x1, b1, j1, status)
        if (status /= MRX_OK) return
        call mrx_surface_field(outer, map_out, 0.0_dp, x2, b2, j2, status)
        if (status /= MRX_OK) return
        f = p_out + sum(b2**2, 3)/2 - p_in - sum(b1**2, 3)/2
    end subroutine

    subroutine field_on_grid(reg, map, e, psi, x, b, jac)
        type(mrx_region_t), intent(in) :: reg
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: e
        real(dp), intent(in) :: psi(0:, 0:, 0:)
        real(dp), intent(out) :: x(:, :, :), b(:, :, :), jac(:, :)
        real(dp) :: u(map%ntheta, map%nphi, 10), v(map%ntheta, map%nphi, 6)
        real(dp) :: h(map%ntheta, map%nphi, 21)
        call map_fields(reg, map, e, psi, u)
        call local_fields(reg, map, e, psi, reg%y, v)
        call mrx_point_field(u(:, :, 1), u(:, :, 2), u(:, :, 3), u(:, :, 4), u(:, :, 5), &
            u(:, :, 6), u(:, :, 7), u(:, :, 8), v(:, :, 1), v(:, :, 2), v(:, :, 3), &
            v(:, :, 4), v(:, :, 5), v(:, :, 6), b(:, :, 1), b(:, :, 2), b(:, :, 3))
        call point_hessian(u, 0.0_dp, jac, h)
        x(:, :, 1) = u(:, :, 1)
        x(:, :, 2) = spread(map%phi, 1, map%ntheta)
        x(:, :, 3) = u(:, :, 5)
    end subroutine

    subroutine mrx_point_b(reg, map, rho, theta, phi, b, rz, status)
        ! b = (b^rho, b^theta, b^phi) = curl A in (rho, theta, phi), the flux
        ! density per d theta d phi (B^i = b^i / (sigma J)), and rz = (R, Z) at
        ! a point of the region. Field lines obey d(rho, theta)/dphi = b/b^phi.
        type(mrx_region_t), intent(in) :: reg
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: rho, theta, phi
        real(dp), intent(out) :: b(3), rz(2)
        integer, intent(out) :: status
        real(dp) :: psi(0:map%degree, 0:1, 0:map%mpol), at(0:1), ap(0:1), ph, cs, sn, f(0:1)
        real(dp) :: st(0:1), sp(0:1), nn
        integer :: e, k
        call sf_map_radial_basis(map, rho, e, psi, status)
        if (status /= SF_OK) then
            status = MRX_BAD_INPUT
            return
        end if
        b = 0; rz = 0
        do k = 1, map%nmode
            ph = map%m(k)*theta - map%n(k)*map%nfp*phi
            cs = cos(ph); sn = sin(ph)
            nn = map%n(k)*map%nfp
            at(0) = sum(psi(:, 0, reg%meff(k, 1))*reg%y(e:e + reg%degree, k, 1))
            at(1) = sum(psi(:, 1, reg%meff(k, 1))*reg%y(e:e + reg%degree, k, 1))
            ap(0) = sum(psi(:, 0, reg%meff(k, 2))*reg%y(e:e + reg%degree, k, 2))
            ap(1) = sum(psi(:, 1, reg%meff(k, 2))*reg%y(e:e + reg%degree, k, 2))
            ! b^rho = d_theta A_phi - d_phi A_theta, b^theta = -d_rho A_phi, b^phi = d_rho A_theta
            b(1) = b(1) - map%m(k)*ap(0)*sn - nn*at(0)*sn
            b(2) = b(2) - ap(1)*cs
            b(3) = b(3) + at(1)*cs
            f(0) = sum(psi(:, 0, map%m(k))*map%y(e:e + map%degree, k, 1))
            f(1) = sum(psi(:, 0, map%m(k))*map%y(e:e + map%degree, k, 2))
            rz = rz + [f(0)*cs, f(1)*sn]
            if (reg%nc < 4) cycle
            st(0) = sum(psi(:, 0, reg%meff(k, 1))*reg%y(e:e + reg%degree, k, 3))
            st(1) = sum(psi(:, 1, reg%meff(k, 1))*reg%y(e:e + reg%degree, k, 3))
            sp(0) = sum(psi(:, 0, reg%meff(k, 2))*reg%y(e:e + reg%degree, k, 4))
            sp(1) = sum(psi(:, 1, reg%meff(k, 2))*reg%y(e:e + reg%degree, k, 4))
            b(1) = b(1) + map%m(k)*sp(0)*cs + nn*st(0)*cs
            b(2) = b(2) - sp(1)*sn
            b(3) = b(3) + st(1)*sn
            f(0) = sum(psi(:, 0, map%m(k))*reg%ga(e:e + map%degree, k, 1))
            f(1) = sum(psi(:, 0, map%m(k))*reg%ga(e:e + map%degree, k, 2))
            rz = rz + [f(0)*sn, f(1)*cs]
        end do
        status = MRX_OK
    end subroutine

    subroutine mrx_point_b_jacobian(reg, map, rho, theta, phi, b, db, status)
        ! b of mrx_point_b and db(:, j) = d b / d (rho, theta)_j, exact for
        ! the discrete field: the radial basis to second order and the
        ! Fourier factors differentiated in theta.
        type(mrx_region_t), intent(in) :: reg
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: rho, theta, phi
        real(dp), intent(out) :: b(3), db(3, 2)
        integer, intent(out) :: status
        real(dp) :: psi(0:map%degree, 0:2, 0:map%mpol), at(0:2), ap(0:2), st(0:2), sp(0:2)
        real(dp) :: ph, cs, sn, nn, mk
        integer :: e, k, d
        call sf_map_radial_basis(map, rho, e, psi, status)
        if (status /= SF_OK) then
            status = MRX_BAD_INPUT
            return
        end if
        b = 0; db = 0
        st = 0; sp = 0
        do k = 1, map%nmode
            mk = map%m(k)
            ph = mk*theta - map%n(k)*map%nfp*phi
            cs = cos(ph); sn = sin(ph)
            nn = map%n(k)*map%nfp
            do d = 0, 2
                at(d) = sum(psi(:, d, reg%meff(k, 1))*reg%y(e:e + reg%degree, k, 1))
                ap(d) = sum(psi(:, d, reg%meff(k, 2))*reg%y(e:e + reg%degree, k, 2))
                if (reg%nc < 4) cycle
                st(d) = sum(psi(:, d, reg%meff(k, 1))*reg%y(e:e + reg%degree, k, 3))
                sp(d) = sum(psi(:, d, reg%meff(k, 2))*reg%y(e:e + reg%degree, k, 4))
            end do
            b(1) = b(1) - (mk*ap(0) + nn*at(0))*sn + (mk*sp(0) + nn*st(0))*cs
            b(2) = b(2) - ap(1)*cs - sp(1)*sn
            b(3) = b(3) + at(1)*cs + st(1)*sn
            db(1, 1) = db(1, 1) - (mk*ap(1) + nn*at(1))*sn + (mk*sp(1) + nn*st(1))*cs
            db(2, 1) = db(2, 1) - ap(2)*cs - sp(2)*sn
            db(3, 1) = db(3, 1) + at(2)*cs + st(2)*sn
            db(1, 2) = db(1, 2) - mk*((mk*ap(0) + nn*at(0))*cs + (mk*sp(0) + nn*st(0))*sn)
            db(2, 2) = db(2, 2) + mk*(ap(1)*sn - sp(1)*cs)
            db(3, 2) = db(3, 2) + mk*(-at(1)*sn + st(1)*cs)
        end do
        status = MRX_OK
    end subroutine

    subroutine mrx_point_field_at(reg, map, rho, theta, phi, bcyl, u8, status)
        ! Cylindrical (B_R, B_phi, B_Z) and the map variables u8 = (R, R_rho,
        ! R_theta, R_phi, Z, Z_rho, Z_theta, Z_phi) at a point of the region.
        type(mrx_region_t), intent(in) :: reg
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: rho, theta, phi
        real(dp), intent(out) :: bcyl(3), u8(8)
        integer, intent(out) :: status
        real(dp) :: psi(0:map%degree, 0:1, 0:map%mpol), v(6), ph, cs, sn, mm, nn, a(0:1, 4), g(0:1, 4)
        integer :: e, k, c, f
        call sf_map_radial_basis(map, rho, e, psi, status)
        if (status /= SF_OK) then
            status = MRX_BAD_INPUT
            return
        end if
        u8 = 0; v = 0
        do k = 1, map%nmode
            ph = map%m(k)*theta - map%n(k)*map%nfp*phi
            cs = cos(ph); sn = sin(ph)
            mm = map%m(k); nn = map%n(k)*map%nfp
            do f = 1, 2
                g(0, f) = sum(psi(:, 0, map%m(k))*map%y(e:e + map%degree, k, f))
                g(1, f) = sum(psi(:, 1, map%m(k))*map%y(e:e + map%degree, k, f))
            end do
            u8 = u8 + [g(0, 1)*cs, g(1, 1)*cs, -mm*g(0, 1)*sn, nn*g(0, 1)*sn, &
                       g(0, 2)*sn, g(1, 2)*sn, mm*g(0, 2)*cs, -nn*g(0, 2)*cs]
            do c = 1, reg%nc
                a(0, c) = sum(psi(:, 0, reg%meff(k, cfield(c)))*reg%y(e:e + reg%degree, k, c))
                a(1, c) = sum(psi(:, 1, reg%meff(k, cfield(c)))*reg%y(e:e + reg%degree, k, c))
            end do
            ! v = (A_theta, A_theta_rho, A_theta_phi, A_phi, A_phi_rho, A_phi_theta)
            v = v + [a(0, 1)*cs, a(1, 1)*cs, nn*a(0, 1)*sn, a(0, 2)*cs, a(1, 2)*cs, -mm*a(0, 2)*sn]
            if (reg%nc < 4) cycle
            do f = 1, 2
                g(0, f + 2) = sum(psi(:, 0, map%m(k))*reg%ga(e:e + map%degree, k, f))
                g(1, f + 2) = sum(psi(:, 1, map%m(k))*reg%ga(e:e + map%degree, k, f))
            end do
            u8 = u8 + [g(0, 3)*sn, g(1, 3)*sn, mm*g(0, 3)*cs, -nn*g(0, 3)*cs, &
                       g(0, 4)*cs, g(1, 4)*cs, -mm*g(0, 4)*sn, nn*g(0, 4)*sn]
            v = v + [a(0, 3)*sn, a(1, 3)*sn, -nn*a(0, 3)*cs, a(0, 4)*sn, a(1, 4)*sn, mm*a(0, 4)*cs]
        end do
        call mrx_point_field(u8(1), u8(2), u8(3), u8(4), u8(5), u8(6), u8(7), u8(8), &
                             v(1), v(2), v(3), v(4), v(5), v(6), bcyl(1), bcyl(2), bcyl(3))
        status = MRX_OK
    end subroutine

    subroutine mrx_surface_field_jvp(reg, map, rho, dmap, dy, b, db, status)
        ! B on the surface rho and its change db when the map coefficients
        ! change by dmap(slot, mode, :) and the potential by dy.
        type(mrx_region_t), intent(in) :: reg
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: rho, dmap(:, :, :), dy(:, :, :)
        real(dp), intent(out) :: b(:, :, :), db(:, :, :)
        integer, intent(out) :: status
        real(dp) :: psi(0:map%degree, 0:1, 0:map%mpol)
        real(dp), dimension(map%ntheta, map%nphi, 10) :: u, du
        real(dp), dimension(map%ntheta, map%nphi, 6) :: v, dv
        integer :: e
        call sf_map_radial_basis(map, rho, e, psi, status)
        if (status /= SF_OK) then
            status = MRX_BAD_INPUT
            return
        end if
        call map_fields(reg, map, e, psi, u)
        call map_fields(reg, map, e, psi, du, dmap)
        call local_fields(reg, map, e, psi, reg%y, v)
        call local_fields(reg, map, e, psi, dy, dv)
        call mrx_point_field_jvp(u(:, :, 1), u(:, :, 2), u(:, :, 3), u(:, :, 4), u(:, :, 5), &
            u(:, :, 6), u(:, :, 7), u(:, :, 8), v(:, :, 1), v(:, :, 2), v(:, :, 3), &
            v(:, :, 4), v(:, :, 5), v(:, :, 6), du(:, :, 1), du(:, :, 2), du(:, :, 3), &
            du(:, :, 4), du(:, :, 5), du(:, :, 6), du(:, :, 7), du(:, :, 8), dv(:, :, 1), &
            dv(:, :, 2), dv(:, :, 3), dv(:, :, 4), dv(:, :, 5), dv(:, :, 6), &
            db(:, :, 1), db(:, :, 2), db(:, :, 3))
        call mrx_point_field(u(:, :, 1), u(:, :, 2), u(:, :, 3), u(:, :, 4), u(:, :, 5), &
            u(:, :, 6), u(:, :, 7), u(:, :, 8), v(:, :, 1), v(:, :, 2), v(:, :, 3), &
            v(:, :, 4), v(:, :, 5), v(:, :, 6), b(:, :, 1), b(:, :, 2), b(:, :, 3))
        status = MRX_OK
    end subroutine
end module milca_mrx_beltrami
