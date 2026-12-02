module milca_spline_fourier_flux_map
    ! CEMV (the flux map u: space -> flux disc, docs/flux-map.md) on the
    ! spline-Fourier basis of the GVEC mode (docs/spline-fourier-map.md).
    ! A fixed chart q(rho, theta, phi) = (R, Z) of the plasma section (any
    ! non-folding spline-Fourier map) carries the unknown u = (x, y): clamped
    ! B-splines in rho times Fourier series in (theta, phi), x cosine and y
    ! sine (stellarator symmetry), regular at rho = 0 by the axis conditions
    ! of the GVEC mode. The chart is a mesh: rho = 0 need not be the magnetic
    ! axis, which is the zero of u. The wall carries an angle,
    !     u = u_int + B_N(rho) (cos Theta, sin Theta),  Theta = theta + t,
    ! with B_N the last B-spline and t a sine series, so |u| = 1 holds at every
    ! point of the wall and the toroidal flux is exact for every state
    ! (flux-map.md, section 2). With s = x^2 + y^2,
    !     B = -[tau(s) grad x X grad y + psi'(s) grad phi X grad s],
    !     W = int (|B|^2/2 - p(s)) dV,
    ! the generated leaf flux_map_energy_3d_batch, composed with the chart. Newton
    ! uses the exact Hessian: per radial point a 2D discrete transform of the
    ! point Hessian, block banded in rho, factored by band Cholesky.
    ! Unknowns per slot: x modes, then y modes; on the last slot the y modes
    ! are the wall angle t and the x modes are fixed.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortnum_bspline, only: bspline_workspace_t, bspline_init, bspline_set_knots, &
        bspline_eval_deriv
    use fortnum_status, only: fortnum_status_t, FORTNUM_OK
    use milca_spline_fourier_map, only: sf_map_t, sf_map_point, SF_OK, sf_boundary_force_t, &
        sf_gauge_basis, radial_values
    use milca_flux_map_leaves, only: flux_map_energy_3d_batch, &
        flux_map_energy_3d_gradient_batch, flux_map_energy_3d_value_batch, &
        flux_map_energy_chart_batch, flux_map_force_3d
    use milca_ideal_seed_3d, only: toroidal_profile_t
    use milca_inertia_newton, only: inertia_newton_t, inertia_newton_accept
    implicit none
    private

    public :: sfu_map_t, sfu_report_t, sfu_init, sfu_start, sfu_energy, sfu_hessian
    public :: sfu_solve, sfu_point, sfu_label_at, sfu_axis, sfu_surface_point, sfu_dof
    public :: sfu_profiles, sfu_set_chart, sfu_chart_terms, sfu_solve_free, sfu_circulation
    public :: sfu_chart_weights, sfu_move_chart
    integer, parameter, public :: SFU_OK = 0, SFU_BAD_INPUT = 1, SFU_FOLDED = 2, &
        SFU_SINGULAR = 3, SFU_NOT_CONVERGED = 4, SFU_NOT_FOUND = 5

    ! local variables of one point: X, X_rho, X_theta, X_phi, Y, ..., Y_phi,
    ! T, T_theta, T_phi (interior x, y and the wall angle series)
    integer, parameter :: nl = 11
    integer, parameter :: lfield(nl) = [1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3]
    integer, parameter :: lrho(nl) = [0, 1, 0, 0, 0, 1, 0, 0, 0, 0, 0]
    integer, parameter :: ltheta(nl) = [0, 0, 1, 0, 0, 0, 1, 0, 0, 1, 0]
    integer, parameter :: lphi(nl) = [0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 1]
    integer, parameter :: lclass(nl) = [1, 2, 1, 1, 3, 4, 3, 3, 5, 5, 5]
    integer, parameter :: cfield(5) = [1, 1, 2, 2, 3], crho(5) = [0, 1, 0, 1, 0]
    real(dp), parameter :: pi = acos(-1.0_dp)

    interface
        subroutine dpbtrf(uplo, n, kd, ab, ldab, info)
            import :: dp
            character, intent(in) :: uplo
            integer, intent(in) :: n, kd, ldab
            real(dp), intent(inout) :: ab(ldab, *)
            integer, intent(out) :: info
        end subroutine
        subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
            import :: dp
            integer, intent(in) :: n, nrhs, lda, ldb
            real(dp), intent(inout) :: a(lda, *), b(ldb, *)
            integer, intent(out) :: ipiv(*), info
        end subroutine
        subroutine dpbtrs(uplo, n, kd, nrhs, ab, ldab, b, ldb, info)
            import :: dp
            character, intent(in) :: uplo
            integer, intent(in) :: n, kd, nrhs, ldab, ldb
            real(dp), intent(in) :: ab(ldab, *)
            real(dp), intent(inout) :: b(ldb, *)
            integer, intent(out) :: info
        end subroutine
    end interface

    type :: sfu_map_t
        ! basis and quadrature tables (nelem, degree, modes, grids, psi, axis)
        type(sf_map_t) :: b
        ! chart at the quadrature points: R, R_rho, R_theta, R_phi, Z, ..., Z_phi
        real(dp), allocatable :: chart(:, :, :, :)
        ! y(slot, mode, 1:2) in regular coordinates; y(nbasis, :, 2) = t
        real(dp), allocatable :: y(:, :, :)
        logical, allocatable :: fixed(:, :, :)
        ! profiles at s: tau = Phi'/pi, psi' = iota Phi'/(2 pi) times sign, mu0 p
        type(toroidal_profile_t) :: profile
        real(dp) :: phiedge = 0, sign = 1
        ! minimum over the quadrature points of the oriented Jacobian of u
        real(dp) :: min_jacobian = 0
    end type

    type :: sfu_report_t
        integer :: iterations = 0, factorizations = 0, folded_trials = 0
        real(dp) :: energy = 0, gradient = 0, initial_gradient = 0
        real(dp) :: energy_s = 0, hessian_s = 0, factor_s = 0
    end type

    type :: kernel_work_t
        ! Batch-kernel columns over the points of one plane grid, and cos, sin
        ! of theta + T there. One per thread, reused for every radial point.
        real(dp), allocatable :: jet(:, :), prof(:, :), val(:), grad(:, :), hess(:, :), &
            cs(:), sn(:)
    end type

contains

    pure integer function sfu_dof(fm, slot, mode, field) result(dof)
        type(sfu_map_t), intent(in) :: fm
        integer, intent(in) :: slot, mode, field
        dof = (slot - 1)*2*fm%b%nmode + (field - 1)*fm%b%nmode + mode
    end function

    subroutine sfu_init(fm, basis, chart, profile, phiedge, sign, status)
        ! basis: an initialised sf_map_t with the elements, degree, modes and
        ! grids of u. chart: a spline-Fourier map of the section on the same
        ! radial elements, degree and angular grid (its R, Z state is read).
        ! sign: +1 or -1, the orientation of psi' relative to the chart.
        type(sfu_map_t), intent(out) :: fm
        type(sf_map_t), intent(in) :: basis, chart
        type(toroidal_profile_t), intent(in) :: profile
        real(dp), intent(in) :: phiedge, sign
        integer, intent(out) :: status
        integer :: k, local, nb, nm
        status = SFU_BAD_INPUT
        if (chart%nelem /= basis%nelem .or. chart%degree /= basis%degree .or. &
            chart%ntheta /= basis%ntheta .or. chart%nphi /= basis%nphi .or. &
            chart%nfp /= basis%nfp .or. chart%ngauss /= basis%ngauss) return
        fm%b = basis
        fm%profile = profile; fm%phiedge = phiedge; fm%sign = sign
        nb = basis%nbasis; nm = basis%nmode
        allocate (fm%chart(basis%ntheta, basis%nphi, basis%nrad, 8))
        call sfu_set_chart(fm, chart, local)
        if (local /= SFU_OK) return
        allocate (fm%y(nb, nm, 2), source=0.0_dp)
        allocate (fm%fixed(nb, nm, 2), source=.false.)
        do k = 1, nm
            fm%fixed(1:basis%naxis(min(basis%m(k), basis%degree + 1)), k, :) = .true.
        end do
        fm%fixed(:, 1, 2) = .true.
        fm%fixed(nb, :, 1) = .true.
        fm%fixed(nb, :, 2) = .false.
        fm%fixed(nb, 1, 2) = .true.
        status = SFU_OK
    end subroutine

    subroutine sfu_start(fm)
        ! u = rho (cos theta, sin theta) in the chart: the (1, 0) modes carry
        ! rho - B_N(rho), whose B-spline coefficients are the Greville
        ! abscissae minus the last one, and t = 0.
        type(sfu_map_t), intent(inout) :: fm
        integer :: i, k, p
        p = fm%b%degree
        fm%y = 0
        k = findloc(fm%b%m == 1 .and. fm%b%n == 0, .true., 1)
        if (k == 0) return
        do i = 1, fm%b%nbasis - 1
            fm%y(i, k, 1) = greville(i)
            fm%y(i, k, 2) = greville(i)
        end do
        where (fm%fixed(:, :, :)) fm%y = 0
        fm%y(fm%b%nbasis, :, :) = 0
    contains
        real(dp) function greville(i)
            integer, intent(in) :: i
            real(dp) :: knots(fm%b%nbasis + p + 1)
            integer :: j
            knots(1:p + 1) = 0
            knots(p + 2:fm%b%nbasis) = fm%b%breaks(1:fm%b%nelem - 1)
            knots(fm%b%nbasis + 1:) = 1
            greville = 0
            do j = i + 1, i + p
                greville = greville + knots(j)
            end do
            greville = greville/p
        end function
    end subroutine

    subroutine sfu_profiles(fm, s, tau, gp, pr)
        ! tau, psi', mu0 p and their first two s derivatives at the label s.
        type(sfu_map_t), intent(in) :: fm
        real(dp), intent(in) :: s
        real(dp), intent(out) :: tau(3), gp(3), pr(3)
        real(dp) :: io(3), unused, ip, pp, ilo, plo, ihi, phi, h, sl, sh
        integer :: k
        associate (prof => fm%profile)
            io = 0; pr = 0
            if (.not. allocated(prof%iota_values) .and. .not. allocated(prof%pressure_values)) then
                if (allocated(prof%iota)) then
                    do k = size(prof%iota), 1, -1
                        io(3) = io(3)*s + io(2)*2
                        io(2) = io(2)*s + io(1)
                        io(1) = io(1)*s + prof%iota(k)
                    end do
                end if
                if (allocated(prof%pressure)) then
                    do k = size(prof%pressure), 1, -1
                        pr(3) = pr(3)*s + pr(2)*2
                        pr(2) = pr(2)*s + pr(1)
                        pr(1) = pr(1)*s + prof%pressure(k)
                    end do
                end if
            else
                ! Hermite profiles: the second derivative from the slopes
                call prof%evaluate(s, io(1), pr(1), unused, iota_slope=io(2), pressure_slope=pr(2))
                h = 1e-6_dp
                sl = max(0.0_dp, s - h); sh = min(1.0_dp, s + h)
                call prof%evaluate(sl, ip, pp, unused, iota_slope=ilo, pressure_slope=plo)
                call prof%evaluate(sh, ip, pp, unused, iota_slope=ihi, pressure_slope=phi)
                io(3) = (ihi - ilo)/(sh - sl); pr(3) = (phi - plo)/(sh - sl)
            end if
        end associate
        tau = [fm%phiedge/pi, 0.0_dp, 0.0_dp]
        gp = fm%sign*fm%phiedge/(2*pi)*io
    end subroutine

    subroutine full_coefficients(fm, c)
        ! Spline coefficients c(slot, mode, 1:2) of u_int; the last slot is zero.
        type(sfu_map_t), intent(in) :: fm
        real(dp), intent(out) :: c(:, :, :)
        integer :: k, nd, mc, p
        p = fm%b%degree
        c = fm%y
        c(fm%b%nbasis, :, :) = 0
        do k = 1, fm%b%nmode
            mc = min(fm%b%m(k), p + 1)
            nd = fm%b%naxis(mc)
            if (nd == 0) cycle
            if (nd > p) then
                c(1:nd, k, :) = 0
            else
                c(1:nd, k, :) = matmul(fm%b%axis(1:nd, 1:p + 1 - nd, mc), fm%y(nd + 1:p + 1, k, :))
            end if
        end do
    end subroutine

    pure complex(dp) function factor(fm, l, k) result(c)
        type(sfu_map_t), intent(in) :: fm
        integer, intent(in) :: l, k
        c = (1, 0)
        if (ltheta(l) == 1) c = c*cmplx(0, fm%b%m(k), dp)
        if (lphi(l) == 1) c = c*cmplx(0, -fm%b%n(k)*fm%b%nfp, dp)
    end function

    subroutine point_values(fm, r, lv, bw)
        ! lv(i, j, l): the local variables at radial point r; bw = (B_N, B_N').
        type(sfu_map_t), intent(in) :: fm
        integer, intent(in) :: r
        real(dp), intent(out) :: lv(:, :, :), bw(0:1)
        complex(dp) :: c(0:fm%b%mpol, -fm%b%ntor:fm%b%ntor), t(0:fm%b%mpol, fm%b%nphi)
        complex(dp) :: grid(fm%b%ntheta, fm%b%nphi)
        real(dp) :: a
        integer :: l, k, e, aa, nb, p
        e = fm%b%elem(r); p = fm%b%degree; nb = fm%b%nbasis
        bw = 0
        if (nb - e <= p) bw = fm%b%psi(nb - e, :, 0, r)
        do l = 1, nl
            c = 0
            do k = 1, fm%b%nmode
                if (lfield(l) == 3) then
                    a = fm%y(nb, k, 2)
                else
                    a = 0
                    do aa = 0, p
                        if (e + aa < nb) a = a + fm%b%psi(aa, lrho(l), fm%b%m(k), r) &
                            *fm%y(e + aa, k, lfield(l))
                    end do
                end if
                c(fm%b%m(k), fm%b%n(k)) = a*factor(fm, l, k)
            end do
            t = matmul(c, transpose(fm%b%eph(:, -fm%b%ntor:fm%b%ntor)))
            grid = matmul(fm%b%eth(:, 0:fm%b%mpol), t)
            if (lfield(l) == 1) then
                lv(:, :, l) = real(grid)
            else
                lv(:, :, l) = aimag(grid)
            end if
        end do
    end subroutine

    subroutine point_kernels(fm, r, lv, bw, order, work, w, jac, g, h)
        ! Energy density per d rho d theta d phi at the angle points (i, j) of
        ! radial point r, and its first (order >= 1) and second (order 2)
        ! derivatives in the local variables. The generated energy kernel runs
        ! once over all points of the plane grid. The wall term
        ! B_N (cos, sin)(theta + T) enters nonlinearly in T.
        type(sfu_map_t), intent(in) :: fm
        integer, intent(in) :: r, order
        real(dp), intent(in) :: lv(:, :, :), bw(0:1)
        type(kernel_work_t), intent(inout) :: work
        real(dp), intent(out) :: w(:, :), jac(:, :), g(:, :, :)
        real(dp), intent(out), optional :: h(:, :, :, :)
        real(dp) :: rr(8), q(8), a(8, 8), g8(8), h8(8, 8), gr(8), hr(8, 8), jl(8, nl), lp(nl)
        real(dp) :: d2(8, 3, 3), tau(3), gp(3), pr(3), s, cs, sn, th, b, bp, dd, tt, tp
        integer :: n, p, i, j, m, k, nt
        nt = size(lv, 1)
        n = nt*size(lv, 2)
        call kernel_work_size(work, n, 9, 8, merge(36, 0, order >= 2))
        do j = 1, size(lv, 2)
            do i = 1, nt
                p = i + (j - 1)*nt
                q = fm%chart(i, j, r, :)
                lp = lv(i, j, :)
                th = fm%b%theta(i) + lp(9)
                work%cs(p) = cos(th); work%sn(p) = sin(th)
                call reference_jet(lp, bw, work%cs(p), work%sn(p), rr, jl)
                call chart_transform(q, a, dd)
                g8 = matmul(a, rr)
                s = g8(1)**2 + g8(2)**2
                call sfu_profiles(fm, s, tau, gp, pr)
                work%jet(p, 1) = q(1)
                work%jet(p, 2:9) = g8
                work%prof(p, 1:3) = tau
                work%prof(p, 4:6) = gp
                work%prof(p, 7:9) = pr
            end do
        end do
        select case (order)
        case (0)
            call flux_map_energy_3d_value_batch(n, work%jet, work%prof, work%val)
        case (1)
            call flux_map_energy_3d_gradient_batch(n, work%jet, work%prof, work%val, work%grad)
        case default
            call flux_map_energy_3d_batch(n, work%jet, work%prof, work%val, work%grad, work%hess)
        end select
        if (order == 0) then
            g = 0
            if (present(h)) h = 0
        end if
        b = bw(0); bp = bw(1)
        do j = 1, size(lv, 2)
            do i = 1, nt
                p = i + (j - 1)*nt
                q = fm%chart(i, j, r, :)
                call chart_transform(q, a, dd)
                jac(i, j) = abs(dd)
                w(i, j) = work%val(p)*jac(i, j)
                if (order == 0) cycle
                lp = lv(i, j, :)
                cs = work%cs(p); sn = work%sn(p)
                call reference_jet(lp, bw, cs, sn, rr, jl)
                gr = work%grad(p, :)
                ! to the reference variables (linear, the chart is fixed)
                gr = matmul(transpose(a), gr)*jac(i, j)
                ! reference variables in the local ones; T_theta, T_phi enter linearly
                g(i, j, :) = matmul(transpose(jl), gr)
                if (order < 2) cycle
                k = 0
                do m = 1, 8
                    h8(m, m:8) = work%hess(p, k + 1:k + 9 - m)
                    h8(m:8, m) = work%hess(p, k + 1:k + 9 - m)
                    k = k + 9 - m
                end do
                hr = matmul(transpose(a), matmul(h8, a))*jac(i, j)
                h(i, j, :, :) = matmul(transpose(jl), matmul(hr, jl))
                ! second derivatives of the reference variables in (T, T_theta, T_phi)
                tt = 1 + lp(10); tp = lp(11)
                d2 = 0
                d2(:, 1, 1) = [-b*cs, -b*sn, -bp*cs, b*sn*tt, b*sn*tp, -bp*sn, -b*cs*tt, -b*cs*tp]
                d2(4, 1, 2) = -b*cs; d2(7, 1, 2) = -b*sn
                d2(5, 1, 3) = -b*cs; d2(8, 1, 3) = -b*sn
                d2(:, 2, 1) = d2(:, 1, 2); d2(:, 3, 1) = d2(:, 1, 3)
                do m = 1, 3
                    do k = 1, 3
                        h(i, j, 8 + m, 8 + k) = h(i, j, 8 + m, 8 + k) + sum(gr*d2(:, m, k))
                    end do
                end do
            end do
        end do
    end subroutine

    subroutine kernel_work_size(work, n, njet, ngrad, nhess)
        ! Reallocates work only when the point count or a column count changes.
        type(kernel_work_t), intent(inout) :: work
        integer, intent(in) :: n, njet, ngrad, nhess
        if (allocated(work%jet)) then
            if (size(work%jet, 1) == n .and. size(work%jet, 2) == njet .and. &
                size(work%grad, 2) == ngrad .and. size(work%hess, 2) >= nhess) return
            deallocate (work%jet, work%prof, work%val, work%grad, work%hess, work%cs, work%sn)
        end if
        allocate (work%jet(n, njet), work%prof(n, 9), work%val(n), work%grad(n, ngrad), &
            work%hess(n, nhess), work%cs(n), work%sn(n))
    end subroutine

    pure subroutine chart_transform(q, a, dd)
        ! (u_R, u_phi/R, u_Z) = T (u_rho, u_theta, u_phi) for x and y from the
        ! chart jet q, and the chart determinant dd = R_rho Z_theta - R_theta Z_rho.
        real(dp), intent(in) :: q(8)
        real(dp), intent(out) :: a(8, 8), dd
        dd = q(2)*q(7) - q(3)*q(6)
        a = 0; a(1, 1) = 1; a(2, 2) = 1
        a(3, 3:5) = [q(7)/dd, -q(6)/dd, 0.0_dp]
        a(4, 3:5) = [(-q(4)*q(7) + q(8)*q(3))/(dd*q(1)), (q(4)*q(6) - q(8)*q(2))/(dd*q(1)), &
                     1/q(1)]
        a(5, 3:5) = [-q(3)/dd, q(2)/dd, 0.0_dp]
        a(6:8, 6:8) = a(3:5, 3:5)
    end subroutine

    pure subroutine reference_jet(lv, bw, cs, sn, rr, jl)
        ! rr = (x, y, x_rho, x_theta, x_phi, y_rho, y_theta, y_phi) of u at a
        ! point from the local variables lv, the wall term B_N (cos, sin)
        ! (theta + T) included with cs, sn = cos, sin(theta + T), and
        ! jl = d rr/d lv.
        real(dp), intent(in) :: lv(nl), bw(0:1), cs, sn
        real(dp), intent(out) :: rr(8), jl(8, nl)
        real(dp) :: b, bp, tt, tp
        b = bw(0); bp = bw(1)
        tt = 1 + lv(10); tp = lv(11)
        rr = [lv(1) + b*cs, lv(5) + b*sn, lv(2) + bp*cs, lv(3) - b*sn*tt, lv(4) - b*sn*tp, &
              lv(6) + bp*sn, lv(7) + b*cs*tt, lv(8) + b*cs*tp]
        jl = 0
        jl(1, 1) = 1; jl(3, 2) = 1; jl(4, 3) = 1; jl(5, 4) = 1
        jl(2, 5) = 1; jl(6, 6) = 1; jl(7, 7) = 1; jl(8, 8) = 1
        jl(:, 9) = [-b*sn, b*cs, -bp*sn, -b*cs*tt, -b*cs*tp, bp*cs, -b*sn*tt, -b*sn*tp]
        jl(4, 10) = -b*sn; jl(7, 10) = b*cs
        jl(5, 11) = -b*sn; jl(8, 11) = b*cs
    end subroutine

    subroutine chart_kernels(fm, r, lv, bw, work, gq, hlq, hqq)
        ! Derivatives of the energy density per d rho d theta d phi in the
        ! chart jet q (F4, F5) at the angle points (i, j) of radial point r:
        ! gq = dw/dq, hlq = d2w/dlv dq, hqq = d2w/dq2. The generated chart
        ! kernel runs once over all points of the plane grid.
        type(sfu_map_t), intent(in) :: fm
        integer, intent(in) :: r
        real(dp), intent(in) :: lv(:, :, :), bw(0:1)
        type(kernel_work_t), intent(inout) :: work
        real(dp), intent(out) :: gq(:, :, :), hlq(:, :, :, :), hqq(:, :, :, :)
        real(dp) :: rr(8), q(8), jl(8, nl), lp(nl), tau(3), gp(3), pr(3), s, sg, th, h16(16, 16)
        integer :: n, p, i, j, m, k, nt
        nt = size(lv, 1)
        n = nt*size(lv, 2)
        call kernel_work_size(work, n, 16, 16, 136)
        do j = 1, size(lv, 2)
            do i = 1, nt
                p = i + (j - 1)*nt
                lp = lv(i, j, :)
                th = fm%b%theta(i) + lp(9)
                work%cs(p) = cos(th); work%sn(p) = sin(th)
                call reference_jet(lp, bw, work%cs(p), work%sn(p), rr, jl)
                s = rr(1)**2 + rr(2)**2
                call sfu_profiles(fm, s, tau, gp, pr)
                work%jet(p, 1:8) = rr
                work%jet(p, 9:16) = fm%chart(i, j, r, :)
                work%prof(p, 1:3) = tau
                work%prof(p, 4:6) = gp
                work%prof(p, 7:9) = pr
            end do
        end do
        call flux_map_energy_chart_batch(n, work%jet, work%prof, work%val, work%grad, work%hess)
        do j = 1, size(lv, 2)
            do i = 1, nt
                p = i + (j - 1)*nt
                q = fm%chart(i, j, r, :)
                lp = lv(i, j, :)
                call reference_jet(lp, bw, work%cs(p), work%sn(p), rr, jl)
                k = 0
                do m = 1, 16
                    h16(m, m:16) = work%hess(p, k + 1:k + 17 - m)
                    h16(m:16, m) = work%hess(p, k + 1:k + 17 - m)
                    k = k + 17 - m
                end do
                sg = sign(1.0_dp, q(2)*q(7) - q(3)*q(6))
                gq(i, j, :) = sg*work%grad(p, 9:16)
                hlq(i, j, :, :) = sg*matmul(transpose(jl), h16(1:8, 9:16))
                hqq(i, j, :, :) = sg*h16(9:16, 9:16)
            end do
        end do
    end subroutine

    subroutine sfu_set_chart(fm, chart, status)
        ! Chart jets at the quadrature points from the spline-Fourier map chart.
        type(sfu_map_t), intent(inout) :: fm
        type(sf_map_t), intent(in) :: chart
        integer, intent(out) :: status
        real(dp) :: x(3), bb(3), jac, v(10)
        integer :: r, i, j, local
        status = SFU_BAD_INPUT
        do r = 1, fm%b%nrad
            do j = 1, fm%b%nphi
                do i = 1, fm%b%ntheta
                    call sf_map_point(chart, fm%b%rho(r), fm%b%theta(i), fm%b%phi(j), x, bb, &
                        jac, local, v)
                    if (local /= SF_OK) return
                    fm%chart(i, j, r, :) = v(1:8)
                end do
            end do
        end do
        status = SFU_OK
    end subroutine

    subroutine oriented_jacobian(fm, r, i, j, lv, bw, det)
        ! det d(x, y)/d(R, Z) times the chart orientation sign: positive when u
        ! keeps the counterclockwise sense of the chart.
        type(sfu_map_t), intent(in) :: fm
        integer, intent(in) :: r, i, j
        real(dp), intent(in) :: lv(nl), bw(0:1)
        real(dp), intent(out) :: det
        real(dp) :: th, cs, sn, xr, xt, yr, yt, q(8)
        q = fm%chart(i, j, r, :)
        th = fm%b%theta(i) + lv(9)
        cs = cos(th); sn = sin(th)
        xr = lv(2) + bw(1)*cs; xt = lv(3) - bw(0)*sn*(1 + lv(10))
        yr = lv(6) + bw(1)*sn; yt = lv(7) + bw(0)*cs*(1 + lv(10))
        det = xr*yt - xt*yr
        if (q(2)*q(7) - q(3)*q(6) < 0) det = -det
    end subroutine

    subroutine sfu_energy(fm, energy, status, gradient, magnetic)
        ! W over the torus and its gradient in the regular coefficients (zero
        ! on the fixed ones). status SFU_FOLDED when u reverses orientation at
        ! a quadrature point. Radial points run in parallel and each thread
        ! sums its own gradient, because colouring the elements keeps only
        ! nelem/(p + 1) threads busy. Points are taken in colour order with
        ! one energy sum per colour, so that one thread reproduces the
        ! coloured sums bit for bit.
        type(sfu_map_t), intent(inout) :: fm
        real(dp), intent(out) :: energy
        integer, intent(out) :: status
        real(dp), intent(out), optional :: gradient(:, :, :), magnetic
        real(dp) :: lv(fm%b%ntheta, fm%b%nphi, nl), gp(fm%b%ntheta, fm%b%nphi, nl), bw(0:1)
        real(dp), allocatable :: w(:, :), jac(:, :), gsum(:, :, :)
        real(dp) :: weight, wsum, psum, jmin, det, s, tau(3), gq(3), pr(3)
        real(dp) :: wc(0:fm%b%degree), pc(0:fm%b%degree)
        integer :: rs(fm%b%nelem*fm%b%ngauss), r, i, j, k, c, ee, p, order
        logical :: want
        p = fm%b%degree
        k = 0
        do c = 0, p
            do ee = 1, fm%b%nelem
                if (mod(ee, p + 1) /= c) cycle
                do r = (ee - 1)*fm%b%ngauss + 1, ee*fm%b%ngauss
                    k = k + 1
                    rs(k) = r
                end do
            end do
        end do
        want = present(gradient)
        order = merge(1, 0, want)
        if (want) then
            allocate (gsum, mold=gradient)
        else
            allocate (gsum(0, 0, 0))
        end if
        gsum = 0
        wc = 0; pc = 0; jmin = huge(1.0_dp)
        !$omp parallel default(shared) &
        !$omp private(r, c, lv, gp, bw, w, jac, weight, det, i, j, &
        !$omp s, tau, gq, pr) reduction(+:wc, pc, gsum) reduction(min:jmin)
        block
            type(kernel_work_t) :: work
            allocate (w(fm%b%ntheta, fm%b%nphi), jac(fm%b%ntheta, fm%b%nphi))
            !$omp do schedule(dynamic)
            do k = 1, size(rs)
                r = rs(k)
                c = mod((r - 1)/fm%b%ngauss + 1, p + 1)
                call point_values(fm, r, lv, bw)
                weight = fm%b%wrad(r)*4*pi**2/(fm%b%ntheta*fm%b%nphi)
                call point_kernels(fm, r, lv, bw, order, work, w, jac, gp)
                do j = 1, fm%b%nphi
                    do i = 1, fm%b%ntheta
                        wc(c) = wc(c) + weight*w(i, j)
                        call oriented_jacobian(fm, r, i, j, lv(i, j, :), bw, det)
                        jmin = min(jmin, det)
                        if (present(magnetic)) then
                            s = (lv(i, j, 1) + bw(0)*cos(fm%b%theta(i) + lv(i, j, 9)))**2 &
                                + (lv(i, j, 5) + bw(0)*sin(fm%b%theta(i) + lv(i, j, 9)))**2
                            call sfu_profiles(fm, s, tau, gq, pr)
                            pc(c) = pc(c) + weight*pr(1)*jac(i, j)*fm%chart(i, j, r, 1)
                        end if
                    end do
                end do
                if (want) call assemble(fm, r, bw, weight, gp, gsum)
            end do
            !$omp end do
            deallocate (w, jac)
        end block
        !$omp end parallel
        wsum = 0; psum = 0
        do c = 0, p
            wsum = wsum + wc(c)
            psum = psum + pc(c)
        end do
        if (want) gradient = gsum
        energy = wsum
        if (present(magnetic)) magnetic = wsum + psum
        fm%min_jacobian = jmin
        if (want) where (fm%fixed) gradient = 0
        status = SFU_OK
        if (.not. (jmin > 0) .or. .not. ieee_is_finite(energy)) status = SFU_FOLDED
    end subroutine

    subroutine assemble(fm, r, bw, weight, gp, gradient)
        ! Adds weight times the projection of gp(i, j, l), a derivative in the
        ! local variables at the grid of radial point r, onto the coefficients.
        type(sfu_map_t), intent(in) :: fm
        integer, intent(in) :: r
        real(dp), intent(in) :: bw(0:1), weight, gp(:, :, :)
        real(dp), intent(inout) :: gradient(:, :, :)
        complex(dp) :: spec(-fm%b%mpol:fm%b%mpol, -fm%b%ntor:fm%b%ntor), t(fm%b%ntheta, &
            -fm%b%ntor:fm%b%ntor)
        real(dp) :: s
        integer :: l, k, aa, e, nb, p
        nb = fm%b%nbasis; p = fm%b%degree
        e = fm%b%elem(r)
        do l = 1, nl
            if (lfield(l) == 3 .and. bw(0) == 0 .and. bw(1) == 0) cycle
            t = matmul(cmplx(gp(:, :, l), 0, dp), fm%b%eph(:, -fm%b%ntor:fm%b%ntor))
            spec = matmul(transpose(fm%b%eth(:, -fm%b%mpol:fm%b%mpol)), t)
            do k = 1, fm%b%nmode
                if (lfield(l) == 1) then
                    s = real(factor(fm, l, k)*spec(fm%b%m(k), fm%b%n(k)))
                else
                    s = aimag(factor(fm, l, k)*spec(fm%b%m(k), fm%b%n(k)))
                end if
                if (lfield(l) == 3) then
                    gradient(nb, k, 2) = gradient(nb, k, 2) + weight*s
                    cycle
                end if
                do aa = 0, p
                    if (e + aa >= nb) cycle
                    gradient(e + aa, k, lfield(l)) = gradient(e + aa, k, lfield(l)) &
                        + weight*fm%b%psi(aa, lrho(l), fm%b%m(k), r)*s
                end do
            end do
        end do
    end subroutine

    subroutine sfu_hessian(fm, ab)
        ! Exact Hessian in LAPACK lower band storage, ab(1 + g - g', g'),
        ! g = sfu_dof. With f_k = Re/Im(F_k e^(i phi_k)), A_k = F_k/2 or
        ! F_k/(2i) and H(M, N) = sum_ij h e^(i (M theta_i - N nfp phi_j)),
        !     sum_ij h f_k f_k' = 2 Re[A_k A_k' H(k + k') + A_k conj(A_k') H(k - k')].
        ! Elements of one colour (p + 1 apart) touch disjoint slots.
        type(sfu_map_t), intent(in) :: fm
        real(dp), intent(out) :: ab(:, :)
        real(dp), allocatable :: lv(:, :, :), hp(:, :, :, :), gc(:, :, :, :)
        real(dp), allocatable :: w(:, :), jac(:, :), gl(:, :, :)
        real(dp) :: bw(0:1), weight, va(fm%b%nmode), vb(fm%b%nmode)
        complex(dp), allocatable :: hm(:, :), t(:, :)
        complex(dp) :: fa(fm%b%nmode, nl)
        integer :: r, i, j, l, ll, e, ee, color, nb, p, nm, kd, c, cc, aa, bb, k, kk, g, ng
        logical :: wall
        nb = fm%b%nbasis; p = fm%b%degree; nm = fm%b%nmode
        kd = (p + 1)*2*nm - 1
        ng = 2*nb*nm
        ab = 0
        do l = 1, nl
            do k = 1, nm
                ! A_k of local variable l: F/2 (cos) or F/(2i) (sin)
                fa(k, l) = factor(fm, l, k)*merge((0.5_dp, 0.0_dp), (0.0_dp, -0.5_dp), lfield(l) == 1)
            end do
        end do
        do color = 0, p
            !$omp parallel default(shared) private(ee, r, lv, hp, gc, bw, w, jac, gl, weight, &
            !$omp hm, t, i, j, l, ll, e, c, cc, aa, bb, k, kk, va, vb, wall)
            block
                type(kernel_work_t) :: work
                allocate (lv(fm%b%ntheta, fm%b%nphi, nl), hp(fm%b%ntheta, fm%b%nphi, nl, nl))
                allocate (w(fm%b%ntheta, fm%b%nphi), jac(fm%b%ntheta, fm%b%nphi), &
                    gl(fm%b%ntheta, fm%b%nphi, nl))
                allocate (gc(nm, nm, 5, 5), hm(-2*fm%b%mpol:2*fm%b%mpol, -2*fm%b%ntor:2*fm%b%ntor))
                allocate (t(fm%b%ntheta, -2*fm%b%ntor:2*fm%b%ntor))
                !$omp do schedule(dynamic)
                do ee = 1, fm%b%nelem
                    if (mod(ee, p + 1) /= color) cycle
                    do r = (ee - 1)*fm%b%ngauss + 1, ee*fm%b%ngauss
                        call point_values(fm, r, lv, bw)
                        wall = bw(0) /= 0 .or. bw(1) /= 0
                        weight = fm%b%wrad(r)*4*pi**2/(fm%b%ntheta*fm%b%nphi)
                        call point_kernels(fm, r, lv, bw, 2, work, w, jac, gl, hp)
                        hp = weight*hp
                        gc = 0
                        do ll = 1, nl
                            if (lfield(ll) == 3 .and. .not. wall) cycle
                            do l = 1, ll
                                if (lfield(l) == 3 .and. .not. wall) cycle
                                t = matmul(cmplx(hp(:, :, l, ll), 0, dp), fm%b%eph)
                                hm = matmul(transpose(fm%b%eth), t)
                                call add_pair(l, ll, hm, gc)
                            end do
                        end do
                        e = fm%b%elem(r)
                        do cc = 1, 5
                            if (cc == 5 .and. .not. wall) cycle
                            do c = 1, 5
                                if (c == 5 .and. .not. wall) cycle
                                do bb = 0, merge(0, p, cc == 5)
                                    if (cc /= 5 .and. e + bb >= nb) cycle
                                    do kk = 1, nm
                                        vb(kk) = merge(1.0_dp, fm%b%psi(bb, crho(cc), fm%b%m(kk), r), &
                                            cc == 5)
                                    end do
                                    do aa = 0, merge(0, p, c == 5)
                                        if (c /= 5 .and. e + aa >= nb) cycle
                                        do k = 1, nm
                                            va(k) = merge(1.0_dp, fm%b%psi(aa, crho(c), fm%b%m(k), r), &
                                                c == 5)
                                        end do
                                        call scatter(slot_of(c, e + aa), field_of(c), &
                                            slot_of(cc, e + bb), field_of(cc), va, vb, gc(:, :, c, cc))
                                    end do
                                end do
                            end do
                        end do
                    end do
                end do
                !$omp end do
                deallocate (lv, hp, gc, hm, t, w, jac, gl)
            end block
            !$omp end parallel
        end do
        do g = 1, ng
            if (.not. is_fixed(g)) cycle
            ab(:, g) = 0
            do i = 1, min(kd, g - 1)
                ab(1 + i, g - i) = 0
            end do
            ab(1, g) = 1
        end do
    contains
        pure integer function slot_of(c, slot)
            integer, intent(in) :: c, slot
            slot_of = merge(nb, slot, c == 5)
        end function

        pure integer function field_of(c)
            integer, intent(in) :: c
            field_of = merge(2, cfield(c), c == 5)
        end function

        logical function is_fixed(g)
            integer, intent(in) :: g
            integer :: slot, rest
            slot = (g - 1)/(2*nm) + 1
            rest = g - (slot - 1)*2*nm
            is_fixed = fm%fixed(slot, mod(rest - 1, nm) + 1, (rest - 1)/nm + 1)
        end function

        subroutine add_pair(l, ll, hm, gc)
            integer, intent(in) :: l, ll
            complex(dp), intent(in) :: hm(-2*fm%b%mpol:, -2*fm%b%ntor:)
            real(dp), intent(inout) :: gc(:, :, :, :)
            real(dp) :: gt(nm, nm)
            integer :: k, kk
            do kk = 1, nm
                do k = 1, nm
                    gt(k, kk) = 2*real(fa(k, l)*fa(kk, ll)*hm(fm%b%m(k) + fm%b%m(kk), &
                        fm%b%n(k) + fm%b%n(kk)) + fa(k, l)*conjg(fa(kk, ll)) &
                        *hm(fm%b%m(k) - fm%b%m(kk), fm%b%n(k) - fm%b%n(kk)))
                end do
            end do
            gc(:, :, lclass(l), lclass(ll)) = gc(:, :, lclass(l), lclass(ll)) + gt
            if (l /= ll) gc(:, :, lclass(ll), lclass(l)) = gc(:, :, lclass(ll), lclass(l)) &
                + transpose(gt)
        end subroutine

        subroutine scatter(slot, f, slot2, ff, va, vb, gcc)
            ! Rows (slot, f), columns (slot2, ff): the lower triangle only.
            integer, intent(in) :: slot, f, slot2, ff
            real(dp), intent(in) :: va(:), vb(:), gcc(:, :)
            integer :: k, kk, rr, col
            do kk = 1, nm
                col = sfu_dof(fm, slot2, kk, ff)
                do k = 1, nm
                    rr = sfu_dof(fm, slot, k, f)
                    if (rr < col) cycle
                    ab(1 + rr - col, col) = ab(1 + rr - col, col) + va(k)*vb(kk)*gcc(k, kk)
                end do
            end do
        end subroutine
    end subroutine

    subroutine sfu_solve(fm, tolerance, max_iterations, report, status, verbose)
        ! Damped Newton, (H + delta diag H) d = -g with the inertia_newton_t
        ! policy; a trial that reverses the orientation of u is rejected.
        ! Converged when |g| <= tolerance |g_0| or three steps inside the
        ! roundoff band of W with |g| <= sqrt(tolerance) |g_0|.
        type(sfu_map_t), intent(inout) :: fm
        real(dp), intent(in) :: tolerance
        integer, intent(in) :: max_iterations
        type(sfu_report_t), intent(out) :: report
        integer, intent(out) :: status
        logical, intent(in), optional :: verbose
        type(inertia_newton_t) :: opt
        real(dp), allocatable :: ab(:, :), fac(:, :), diag(:), g(:, :, :), gv(:), d(:), y0(:, :, :)
        real(dp) :: energy, trial, gnorm, gtrial, delta, predicted, t0
        integer :: n, kd, info, it, attempt, local, stalled, nm, nb
        logical :: talk, accepted
        talk = .false.
        if (present(verbose)) talk = verbose
        nm = fm%b%nmode; nb = fm%b%nbasis
        n = 2*nb*nm
        kd = (fm%b%degree + 1)*2*nm - 1
        allocate (ab(kd + 1, n), fac(kd + 1, n), diag(n), g(nb, nm, 2), gv(n), d(n))
        t0 = wall_seconds()
        call sfu_energy(fm, energy, status, gradient=g)
        report%energy_s = wall_seconds() - t0
        if (status /= SFU_OK) return
        gnorm = norm2(g)
        report%initial_gradient = gnorm
        stalled = 0
        do it = 1, max_iterations
            report%iterations = it - 1
            report%energy = energy; report%gradient = gnorm
            if (talk) print '(a,i4,es24.15,2es11.3)', 'CEMV spline-Fourier Newton ', it - 1, &
                energy, gnorm/max(tiny(1.0_dp), report%initial_gradient), opt%delta_last
            if (gnorm <= tolerance*report%initial_gradient) then
                status = SFU_OK
                return
            end if
            t0 = wall_seconds()
            call sfu_hessian(fm, ab)
            report%hessian_s = report%hessian_s + wall_seconds() - t0
            diag = ab(1, :)
            gv = pack_vector(g)
            delta = 0
            accepted = .false.
            do attempt = 1, 60
                t0 = wall_seconds()
                fac = ab
                fac(1, :) = diag*(1 + delta)
                call dpbtrf('L', n, kd, fac, kd + 1, info)
                report%factorizations = report%factorizations + 1
                d = -gv
                if (info == 0) call dpbtrs('L', n, kd, 1, fac, kd + 1, d, n, info)
                report%factor_s = report%factor_s + wall_seconds() - t0
                if (info /= 0) then
                    delta = next_delta(opt, delta)
                    cycle
                end if
                predicted = -0.5_dp*dot_product(gv, d) + 0.5_dp*delta*sum(diag*d**2)
                y0 = fm%y
                call add_step(fm, d)
                t0 = wall_seconds()
                trial = huge(1.0_dp); gtrial = huge(1.0_dp)
                call sfu_energy(fm, trial, local, gradient=g)
                report%energy_s = report%energy_s + wall_seconds() - t0
                if (local == SFU_OK) then
                    gtrial = norm2(g)
                    accepted = inertia_newton_accept(opt, energy, trial, predicted, gnorm, gtrial)
                else
                    report%folded_trials = report%folded_trials + 1
                end if
                if (talk) print '(a,i3,4es12.4,l2)', '  trial ', attempt, delta, predicted, &
                    energy - trial, gtrial, accepted
                if (accepted) exit
                fm%y = y0
                delta = next_delta(opt, delta)
            end do
            if (.not. accepted) then
                call sfu_energy(fm, energy, status, gradient=g)
                status = SFU_NOT_CONVERGED
                return
            end if
            opt%delta_last = delta
            stalled = merge(stalled + 1, 0, max(energy - trial, predicted) <= &
                opt%roundoff_band*epsilon(1.0_dp)*abs(energy))
            energy = trial; gnorm = gtrial
            if (stalled >= 3 .and. gnorm <= sqrt(tolerance)*report%initial_gradient) then
                report%iterations = it; report%energy = energy; report%gradient = gnorm
                status = SFU_OK
                return
            end if
        end do
        report%iterations = max_iterations
        report%energy = energy; report%gradient = gnorm
        status = merge(SFU_OK, SFU_NOT_CONVERGED, gnorm <= tolerance*report%initial_gradient)
    contains
        function pack_vector(gg) result(v)
            real(dp), intent(in) :: gg(:, :, :)
            real(dp) :: v(n)
            integer :: slot, k, f
            do slot = 1, nb
                do f = 1, 2
                    do k = 1, nm
                        v(sfu_dof(fm, slot, k, f)) = gg(slot, k, f)
                    end do
                end do
            end do
        end function
    end subroutine

    subroutine sfu_chart_weights(chart, w)
        ! Radial profile w(:, k) of a boundary displacement of mode k across
        ! the chart: the interpolant of rho^m (rho^2 for m = 0) at the
        ! Greville abscissae, w = 1 on the boundary slot, zero on the axis
        ! slots, the profile of the start map (sf_map_start_from_boundary).
        ! Moving only the boundary slot would shear the last element and
        ! leave H_uu indefinite after the first step.
        type(sf_map_t), intent(in) :: chart
        real(dp), intent(out) :: w(:, :)
        type(bspline_workspace_t) :: ws
        type(fortnum_status_t) :: fstat
        real(dp) :: colloc(chart%nbasis, chart%nbasis), dv(0:0, chart%nbasis), g(chart%nbasis)
        integer :: piv(chart%nbasis), b, k, p, info
        p = chart%degree
        call bspline_init(ws, p + 1, chart%nelem + 1, fstat)
        call bspline_set_knots(ws, chart%breaks, fstat)
        do b = 1, chart%nbasis
            g(b) = sum(ws%knots(b + 1:b + p))/p
            call bspline_eval_deriv(ws, g(b), 0, dv, fstat)
            colloc(b, :) = dv(0, :)
        end do
        do k = 1, chart%nmode
            w(:, k) = g**max(chart%m(k), 1)
            if (chart%m(k) == 0) w(:, k) = g**2
        end do
        call dgesv(chart%nbasis, chart%nmode, colloc, chart%nbasis, piv, w, chart%nbasis, info)
        do k = 1, chart%nmode
            w(1:chart%naxis(min(chart%m(k), p + 1)), k) = 0
        end do
        w(chart%nbasis, :) = 1
    end subroutine

    subroutine sfu_move_chart(chart, w, dc)
        ! Boundary step dc (R modes, then Z modes) spread over the chart by w.
        type(sf_map_t), intent(inout) :: chart
        real(dp), intent(in) :: w(:, :), dc(:)
        integer :: k
        do k = 1, chart%nmode
            chart%y(:, k, 1) = chart%y(:, k, 1) + w(:, k)*dc(k)
            chart%y(:, k, 2) = chart%y(:, k, 2) + w(:, k)*dc(chart%nmode + k)
        end do
    end subroutine

    subroutine sfu_chart_terms(fm, chart, gc, status, hcc, huc)
        ! Derivatives of W in the boundary coefficients c of the chart (R
        ! modes, then Z modes, F6), the chart moving by sfu_move_chart: gc =
        ! dW/dc, hcc = d2W/dc2 and huc = d2W/du dc over the packed
        ! coefficients of u (zero on the fixed ones). The chart jets of fm
        ! must be those of chart.
        type(sfu_map_t), intent(in) :: fm
        type(sf_map_t), intent(in) :: chart
        real(dp), intent(out) :: gc(:)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: hcc(:, :), huc(:, :)
        real(dp), allocatable :: dq(:, :, :, :, :), gpc(:, :, :, :), cols(:, :, :, :), w(:, :), &
            yw(:, :, :), a(:, :, :)
        real(dp) :: lv(fm%b%ntheta, fm%b%nphi, nl), bw(0:1)
        real(dp), allocatable :: gq(:, :, :), hlq(:, :, :, :), hqq(:, :, :, :)
        type(kernel_work_t) :: work
        real(dp) :: weight, m8(8, 2*chart%nmode), ph, cs, sn, tm, tn
        integer :: nc, nr, r, i, j, c, k, f, slot
        status = SFU_BAD_INPUT
        nc = 2*chart%nmode; nr = fm%b%nelem*fm%b%ngauss
        allocate (dq(fm%b%ntheta, fm%b%nphi, nr, 8, nc), w(chart%nbasis, chart%nmode), &
            yw(chart%nbasis, chart%nmode, 3), a(chart%nmode, 0:1, 3))
        call sfu_chart_weights(chart, w)
        ! the chart moves by W_k(rho) e_c(theta, phi) (F6): its jet is the
        ! radial table of W_k times the angular basis and its derivatives
        if (size(chart%rho) /= nr) return
        if (maxval(abs(chart%rho - fm%b%rho)) > 0) return
        yw = 0; yw(:, :, 1) = w
        do r = 1, nr
            call radial_values(chart, r, yw, a)
            do j = 1, fm%b%nphi
                do i = 1, fm%b%ntheta
                    do c = 1, nc
                        k = mod(c - 1, chart%nmode) + 1
                        ph = chart%m(k)*fm%b%theta(i) - chart%n(k)*chart%nfp*fm%b%phi(j)
                        cs = cos(ph); sn = sin(ph)
                        tm = chart%m(k)*a(k, 0, 1); tn = chart%n(k)*chart%nfp*a(k, 0, 1)
                        if (c <= chart%nmode) then
                            dq(i, j, r, :, c) = [a(k, 0, 1)*cs, a(k, 1, 1)*cs, -tm*sn, tn*sn, &
                                0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp]
                        else
                            dq(i, j, r, :, c) = [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
                                a(k, 0, 1)*sn, a(k, 1, 1)*sn, tm*cs, -tn*cs]
                        end if
                    end do
                end do
            end do
        end do
        gc = 0
        if (present(hcc)) hcc = 0
        allocate (gpc(fm%b%ntheta, fm%b%nphi, nl, nc), &
            cols(fm%b%nbasis, fm%b%nmode, 2, nc), source=0.0_dp)
        allocate (gq(fm%b%ntheta, fm%b%nphi, 8), hlq(fm%b%ntheta, fm%b%nphi, nl, 8), &
            hqq(fm%b%ntheta, fm%b%nphi, 8, 8))
        do r = 1, nr
            call point_values(fm, r, lv, bw)
            weight = fm%b%wrad(r)*4*pi**2/(fm%b%ntheta*fm%b%nphi)
            call chart_kernels(fm, r, lv, bw, work, gq, hlq, hqq)
            do j = 1, fm%b%nphi
                do i = 1, fm%b%ntheta
                    gc = gc + weight*matmul(gq(i, j, :), dq(i, j, r, :, :))
                    if (.not. present(hcc)) cycle
                    m8 = matmul(hqq(i, j, :, :), dq(i, j, r, :, :))
                    hcc = hcc + weight*matmul(transpose(dq(i, j, r, :, :)), m8)
                    gpc(i, j, :, :) = matmul(hlq(i, j, :, :), dq(i, j, r, :, :))
                end do
            end do
            if (.not. present(huc)) cycle
            !$omp parallel do default(shared) private(c) schedule(dynamic)
            do c = 1, nc
                call assemble(fm, r, bw, weight, gpc(:, :, :, c), cols(:, :, :, c))
            end do
            !$omp end parallel do
        end do
        status = SFU_OK
        if (.not. (present(hcc) .and. present(huc))) return
        huc = 0
        do c = 1, nc
            do slot = 1, fm%b%nbasis
                do f = 1, 2
                    do k = 1, fm%b%nmode
                        if (.not. fm%fixed(slot, k, f)) huc(sfu_dof(fm, slot, k, f), c) = &
                            cols(slot, k, f, c)
                    end do
                end do
            end do
        end do
        hcc = (hcc + transpose(hcc))/2
        status = SFU_OK
    end subroutine

    subroutine sfu_circulation(fm, chart, gamma, status)
        ! Circulation of the plasma field at rho = 1, oint B . X_theta d theta,
        ! mean over the planes of the grid; B = -[tau grad x X grad y +
        ! psi' grad phi X grad s] from the force-balance leaf (its B needs
        ! only the 1-jet of u).
        type(sfu_map_t), intent(in) :: fm
        type(sf_map_t), intent(in) :: chart
        real(dp), intent(out) :: gamma
        integer, intent(out) :: status
        real(dp) :: x(3), bb(3), jac, v(10), u(2), du(2, 3), gx(3), gy(3), dd, s, z6(6)
        real(dp) :: tau(3), gp(3), pr(3), b(3), jn(3), fn(3), mn(3), jj
        integer :: i, j, local
        status = SFU_BAD_INPUT
        gamma = 0; z6 = 0
        do j = 1, fm%b%nphi
            do i = 1, fm%b%ntheta
                call sf_map_point(chart, 1.0_dp, fm%b%theta(i), fm%b%phi(j), x, bb, jac, local, v)
                if (local /= SF_OK) return
                call sfu_point(fm, 1.0_dp, fm%b%theta(i), fm%b%phi(j), u, du, local)
                if (local /= SFU_OK) return
                ! (d/dR, d/dphi at fixed R, Z, d/dZ) of x and y (F5)
                dd = v(2)*v(7) - v(3)*v(6)
                gx = gradient(du(1, :)); gy = gradient(du(2, :))
                s = u(1)**2 + u(2)**2
                call sfu_profiles(fm, s, tau, gp, pr)
                call flux_map_force_3d(v(1), u(1), u(2), gx(1), gx(2), gx(3), z6(1), z6(2), &
                    z6(3), z6(4), z6(5), z6(6), gy(1), gy(2), gy(3), z6(1), z6(2), z6(3), z6(4), &
                    z6(5), z6(6), tau(1), tau(2), gp(1), gp(2), pr(2), b(1), b(2), b(3), jn(1), &
                    jn(2), jn(3), fn(1), fn(2), fn(3), mn(1), mn(2), mn(3), jj)
                gamma = gamma + (b(1)*v(3) + b(3)*v(7))*2*pi/(fm%b%ntheta*fm%b%nphi)
            end do
        end do
        status = SFU_OK
    contains
        function gradient(d) result(g)
            real(dp), intent(in) :: d(3)
            real(dp) :: g(3)
            g(1) = (v(7)*d(1) - v(6)*d(2))/dd
            g(3) = (v(2)*d(2) - v(3)*d(1))/dd
            g(2) = d(3) + ((v(8)*v(3) - v(4)*v(7))*d(1) + (v(4)*v(6) - v(8)*v(2))*d(2))/dd
        end function
    end subroutine

    subroutine sfu_solve_free(fm, chart, boundary, tolerance, max_iterations, report, status, &
                              verbose, gradient_scale)
        ! Free boundary of the CEMV direction (F7): Newton on u and the
        ! boundary coefficients of the chart (moved by sfu_move_chart), with
        ! the force and stiffness of boundary. Reduced Newton: the chart step
        ! from the Schur complement S at u in equilibrium, then u re-solved
        ! on the moved chart (the linear prediction of u leaves the region
        ! where H_uu is positive definite). A step is accepted when it
        ! lowers |g|; else S is damped by (1 + delta) on its diagonal.
        type(sfu_map_t), intent(inout) :: fm
        type(sf_map_t), intent(inout) :: chart
        class(sf_boundary_force_t), intent(inout) :: boundary
        real(dp), intent(in) :: tolerance
        integer, intent(in) :: max_iterations
        type(sfu_report_t), intent(out) :: report
        integer, intent(out) :: status
        logical, intent(in), optional :: verbose
        ! |g| that the tolerance refers to (default: the initial |g|)
        real(dp), intent(in), optional :: gradient_scale
        type(inertia_newton_t) :: opt
        real(dp), allocatable :: ab(:, :), fac(:, :), gu(:), gc(:), hcc(:, :), &
            huc(:, :), kb(:, :), z(:, :), sc(:, :), rhs(:), du(:), dc(:), y0(:, :, :), c0(:, :, :)
        integer, allocatable :: ipiv(:), gidx(:), fidx(:)
        logical, allocatable :: cfixed(:)
        real(dp), allocatable :: tg(:, :), sz(:, :), rz(:), wc(:, :), s0(:, :), r0(:)
        type(sfu_report_t) :: inner
        real(dp) :: gnorm, gtrial, delta, gold
        integer :: stalled
        logical :: floor
        integer :: n, kd, nc, nm, info, it, attempt, local, c, keep
        logical :: talk, accepted
        talk = .false.
        if (present(verbose)) talk = verbose
        nm = fm%b%nmode; n = 2*fm%b%nbasis*nm; nc = 2*chart%nmode
        kd = (fm%b%degree + 1)*2*nm - 1
        allocate (ab(kd + 1, n), fac(kd + 1, n), gu(n), gc(nc), hcc(nc, nc), &
            huc(n, nc), kb(nc, nc), z(n, nc + 1), sc(nc, nc), rhs(nc), du(n), dc(nc), &
            ipiv(nc), cfixed(nc), sz(nc, nc), rz(nc))
        ! the Z mode (0, 0) of the boundary is held (vertical position)
        cfixed = .false.; cfixed(chart%nmode + 1) = .true.
        chart%fixed(chart%nbasis, :, 1:2) = .false.
        chart%fixed(chart%nbasis, 1, 2) = .true.
        fidx = pack([(c, c = 1, nc)], .not. cfixed)
        allocate (wc(chart%nbasis, chart%nmode))
        call sfu_chart_weights(chart, wc)
        ! tangential relabelling of the boundary is a near-null direction: the
        ! chart step lies in the complement P (sf_gauge_basis), and the norm
        ! takes P^T g_c (docs/spline-fourier-map.md, free boundary)
        call sf_gauge_basis(chart, tg, gidx, keep)
        call residual(gnorm, status)
        if (status /= SFU_OK) return
        report%initial_gradient = gnorm
        if (present(gradient_scale)) report%initial_gradient = gradient_scale
        stalled = 0
        do it = 1, max_iterations
            report%iterations = it - 1; report%gradient = gnorm
            if (talk) print '(a,i4,2es11.3)', 'CEMV free-boundary Newton ', it - 1, &
                gnorm/max(tiny(1.0_dp), report%initial_gradient), opt%delta_last
            if (gnorm <= tolerance*report%initial_gradient) then
                status = SFU_OK
                return
            end if
            call sfu_hessian(fm, ab)
            call sfu_chart_terms(fm, chart, gc, local, hcc, huc)
            if (local /= SFU_OK) then
                status = local
                return
            end if
            call boundary%stiffness(chart, kb, local)
            if (local /= SF_OK) then
                status = SFU_BAD_INPUT
                return
            end if
            call residual(gnorm, local)
            ! u is at equilibrium on the current chart: H_uu is positive
            ! definite and S the exact Jacobian of P^T (g_c + F) along it
            fac = ab
            call dpbtrf('L', n, kd, fac, kd + 1, info)
            report%factorizations = report%factorizations + 1
            if (info /= 0) then
                status = SFU_SINGULAR
                return
            end if
            z(:, 1:nc) = huc; z(:, nc + 1) = gu
            call dpbtrs('L', n, kd, nc + 1, fac, kd + 1, z, n, info)
            sc = hcc + kb - matmul(transpose(huc), z(:, 1:nc))
            rhs = -gc + matmul(transpose(huc), z(:, nc + 1))
            s0 = matmul(transpose(tg(:, 1:keep)), matmul(sc(fidx, fidx), tg(:, 1:keep)))
            r0 = matmul(rhs(fidx), tg(:, 1:keep))
            delta = 0
            accepted = .false.
            ! at the rounding floor a rejected step ends the solve
            floor = gnorm <= sqrt(tolerance)*report%initial_gradient
            do attempt = 1, merge(4, 60, floor)
                sz = s0; rz = r0
                do c = 1, keep
                    sz(c, c) = s0(c, c)*(1 + delta)
                end do
                call dgesv(keep, 1, sz, keep, ipiv, rz, keep, info)
                if (info /= 0) then
                    if (talk) print '(a,i3,es12.4,a,i0)', '  trial ', attempt, delta, &
                        ' Schur complement singular at ', info
                    delta = next_delta(opt, delta)
                    cycle
                end if
                dc = 0
                dc(fidx) = matmul(tg(:, 1:keep), rz)
                du = -(z(:, nc + 1) + matmul(z(:, 1:nc), dc))
                y0 = fm%y; c0 = chart%y
                call sfu_move_chart(chart, wc, dc)
                call sfu_set_chart(fm, chart, local)
                gtrial = huge(1.0_dp)
                if (local == SFU_OK) then
                    ! u re-solved on the moved chart from the linear predictor,
                    ! else from the old u
                    call add_step(fm, du)
                    call sfu_solve(fm, tolerance, max_iterations, inner, local)
                    if (local /= SFU_OK .and. local /= SFU_NOT_CONVERGED) then
                        fm%y = y0
                        call sfu_solve(fm, tolerance, max_iterations, inner, local)
                    end if
                    report%factorizations = report%factorizations + inner%factorizations
                    if (local == SFU_OK .or. local == SFU_NOT_CONVERGED) &
                        call residual(gtrial, local)
                end if
                accepted = local == SFU_OK .and. gtrial < gnorm
                if (talk) print '(a,i3,3es12.4,l2,a,i0,a,i0)', '  trial ', attempt, delta, &
                    gnorm, gtrial, accepted, ' status ', local, ', inner Newton ', inner%iterations
                if (accepted) exit
                fm%y = y0; chart%y = c0
                call sfu_set_chart(fm, chart, local)
                delta = next_delta(opt, delta)
            end do
            if (.not. accepted) then
                status = merge(SFU_OK, SFU_NOT_CONVERGED, floor)
                return
            end if
            opt%delta_last = delta
            gold = gnorm
            call sf_gauge_basis(chart, tg, gidx, keep)
            call residual(gnorm, local)
            ! rounding floor of the differenced chart jets
            stalled = merge(stalled + 1, 0, gnorm > 0.5_dp*gold .and. &
                gnorm <= sqrt(tolerance)*report%initial_gradient)
            if (stalled >= 3) then
                report%iterations = it; report%gradient = gnorm
                status = SFU_OK
                return
            end if
        end do
        report%iterations = max_iterations; report%gradient = gnorm
        status = merge(SFU_OK, SFU_NOT_CONVERGED, gnorm <= tolerance*report%initial_gradient)
    contains
        subroutine residual(norm, st)
            ! g_u and g_c + F at the current state; norm = |(g_u, g_c + F)|.
            real(dp), intent(out) :: norm
            integer, intent(out) :: st
            real(dp), allocatable :: g(:, :, :), gch(:, :, :)
            real(dp) :: energy
            integer :: slot, k, f
            allocate (g(fm%b%nbasis, nm, 2))
            norm = huge(1.0_dp)
            call sfu_energy(fm, energy, st, gradient=g)
            if (st /= SFU_OK) return
            report%energy = energy
            do slot = 1, fm%b%nbasis
                do f = 1, 2
                    do k = 1, nm
                        gu(sfu_dof(fm, slot, k, f)) = g(slot, k, f)
                    end do
                end do
            end do
            call sfu_chart_terms(fm, chart, gc, st)
            if (st /= SFU_OK) return
            allocate (gch(chart%nbasis, chart%nmode, chart%nband), source=0.0_dp)
            call boundary%force(chart, gch, k)
            if (k /= SF_OK) then
                st = SFU_BAD_INPUT
                return
            end if
            gc(1:chart%nmode) = gc(1:chart%nmode) + gch(chart%nbasis, :, 1)
            gc(chart%nmode + 1:) = gc(chart%nmode + 1:) + gch(chart%nbasis, :, 2)
            where (cfixed) gc = 0
            norm = sqrt(sum(gu**2) + sum(matmul(gc(fidx), tg(:, 1:keep))**2))
        end subroutine
    end subroutine

    pure real(dp) function next_delta(opt, delta) result(next)
        type(inertia_newton_t), intent(in) :: opt
        real(dp), intent(in) :: delta
        if (.not. delta > 0) then
            next = opt%delta_first
            if (opt%delta_last > 0) next = max(opt%delta_min, opt%delta_last/3)
        else
            next = delta*opt%delta_factor
        end if
    end function

    subroutine add_step(fm, d)
        type(sfu_map_t), intent(inout) :: fm
        real(dp), intent(in) :: d(:)
        integer :: slot, k, f
        do slot = 1, fm%b%nbasis
            do f = 1, 2
                do k = 1, fm%b%nmode
                    if (.not. fm%fixed(slot, k, f)) fm%y(slot, k, f) = fm%y(slot, k, f) &
                        + d(sfu_dof(fm, slot, k, f))
                end do
            end do
        end do
    end subroutine

    real(dp) function wall_seconds()
        integer(8) :: count, rate
        call system_clock(count, rate)
        wall_seconds = real(count, dp)/real(rate, dp)
    end function

    subroutine sfu_point(fm, rho, theta, phi, u, du, status)
        ! u = (x, y) at chart coordinates (rho, theta, phi) and du(:, 1:3) its
        ! derivatives in rho, theta, phi.
        type(sfu_map_t), intent(in) :: fm
        real(dp), intent(in) :: rho, theta, phi
        real(dp), intent(out) :: u(2), du(2, 3)
        integer, intent(out) :: status
        type(bspline_workspace_t) :: ws
        type(fortnum_status_t) :: fstat
        real(dp) :: c(fm%b%nbasis, fm%b%nmode, 2), dv(0:1, fm%b%nbasis), rad(0:1), ph, cs, sn
        real(dp) :: t, tt, tp, th
        integer :: k, f, nb
        status = SFU_BAD_INPUT
        if (rho < 0 .or. rho > 1) return
        nb = fm%b%nbasis
        call bspline_init(ws, fm%b%degree + 1, fm%b%nelem + 1, fstat)
        call bspline_set_knots(ws, fm%b%breaks, fstat)
        call bspline_eval_deriv(ws, rho, 1, dv, fstat)
        if (fstat%code /= FORTNUM_OK) return
        call full_coefficients(fm, c)
        u = 0; du = 0; t = 0; tt = 0; tp = 0
        do k = 1, fm%b%nmode
            ph = fm%b%m(k)*theta - fm%b%n(k)*fm%b%nfp*phi
            cs = cos(ph); sn = sin(ph)
            do f = 1, 2
                rad(0) = sum(dv(0, :)*c(:, k, f)); rad(1) = sum(dv(1, :)*c(:, k, f))
                if (f == 1) then
                    u(1) = u(1) + rad(0)*cs; du(1, 1) = du(1, 1) + rad(1)*cs
                    du(1, 2) = du(1, 2) - fm%b%m(k)*rad(0)*sn
                    du(1, 3) = du(1, 3) + fm%b%n(k)*fm%b%nfp*rad(0)*sn
                else
                    u(2) = u(2) + rad(0)*sn; du(2, 1) = du(2, 1) + rad(1)*sn
                    du(2, 2) = du(2, 2) + fm%b%m(k)*rad(0)*cs
                    du(2, 3) = du(2, 3) - fm%b%n(k)*fm%b%nfp*rad(0)*cs
                end if
            end do
            t = t + fm%y(nb, k, 2)*sn
            tt = tt + fm%b%m(k)*fm%y(nb, k, 2)*cs
            tp = tp - fm%b%n(k)*fm%b%nfp*fm%y(nb, k, 2)*cs
        end do
        th = theta + t
        u = u + dv(0, nb)*[cos(th), sin(th)]
        du(:, 1) = du(:, 1) + dv(1, nb)*[cos(th), sin(th)]
        du(:, 2) = du(:, 2) + dv(0, nb)*(1 + tt)*[-sin(th), cos(th)]
        du(:, 3) = du(:, 3) + dv(0, nb)*tp*[-sin(th), cos(th)]
        status = SFU_OK
    end subroutine

    subroutine solve_in_chart(fm, chart, phi, target, rho, theta, status)
        ! Chart coordinates (rho, theta) with u(rho, theta, phi) = target, by
        ! Newton in (rho cos theta, rho sin theta) from the given start.
        type(sfu_map_t), intent(in) :: fm
        type(sf_map_t), intent(in) :: chart
        real(dp), intent(in) :: phi, target(2)
        real(dp), intent(inout) :: rho, theta
        integer, intent(out) :: status
        real(dp) :: u(2), du(2, 3), a, b, ja(2, 2), det, step(2), res
        integer :: it, local
        a = rho*cos(theta); b = rho*sin(theta)
        status = SFU_NOT_FOUND
        do it = 1, 60
            rho = min(1.0_dp, hypot(a, b)); theta = atan2(b, a)
            call sfu_point(fm, rho, theta, phi, u, du, local)
            if (local /= SFU_OK) return
            res = norm2(u - target)
            if (res < 1e-13_dp) then
                status = SFU_OK
                return
            end if
            ! d/da, d/db from d/drho, d/dtheta
            if (rho > 1e-12_dp) then
                ja(:, 1) = du(:, 1)*cos(theta) - du(:, 2)*sin(theta)/rho
                ja(:, 2) = du(:, 1)*sin(theta) + du(:, 2)*cos(theta)/rho
            else
                ja(:, 1) = du(:, 1); ja(:, 2) = du(:, 2)
                call sfu_point(fm, 1e-6_dp, 0.0_dp, phi, u, du, local)
                ja(:, 1) = du(:, 1)
                call sfu_point(fm, 1e-6_dp, pi/2, phi, u, du, local)
                ja(:, 2) = du(:, 1)
                call sfu_point(fm, 0.0_dp, 0.0_dp, phi, u, du, local)
            end if
            det = ja(1, 1)*ja(2, 2) - ja(1, 2)*ja(2, 1)
            if (det == 0) return
            step = [ja(2, 2)*(target(1) - u(1)) - ja(1, 2)*(target(2) - u(2)), &
                    -ja(2, 1)*(target(1) - u(1)) + ja(1, 1)*(target(2) - u(2))]/det
            a = a + step(1); b = b + step(2)
            if (hypot(a, b) > 1) then
                a = a/hypot(a, b); b = b/hypot(a, b)
            end if
        end do
        if (res < 1e-10_dp) status = SFU_OK
        if (.false.) print *, chart%nelem
    end subroutine

    subroutine sfu_axis(fm, chart, phi, rz, status)
        ! The magnetic axis at phi: the zero of u, mapped through the chart.
        type(sfu_map_t), intent(in) :: fm
        type(sf_map_t), intent(in) :: chart
        real(dp), intent(in) :: phi
        real(dp), intent(out) :: rz(2)
        integer, intent(out) :: status
        call sfu_surface_point(fm, chart, 0.0_dp, 0.0_dp, phi, rz, status)
    end subroutine

    subroutine sfu_surface_point(fm, chart, s, angle, phi, rz, status, bfield)
        ! The point with u = sqrt(s) (cos, sin)(angle) at phi, (R, Z), and the
        ! cylindrical field (B_R, B_phi, B_Z) there.
        type(sfu_map_t), intent(in) :: fm
        type(sf_map_t), intent(in) :: chart
        real(dp), intent(in) :: s, angle, phi
        real(dp), intent(out) :: rz(2)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: bfield(3)
        real(dp) :: rho, theta, x(3), bb(3), jac, v(10)
        integer :: local, it
        rho = sqrt(s); theta = angle
        ! a few starts along the ray in the chart
        do it = 0, 3
            if (it > 0) then
                rho = min(1.0_dp, sqrt(s) + 0.1_dp*it); theta = angle
            end if
            call solve_in_chart(fm, chart, phi, sqrt(s)*[cos(angle), sin(angle)], rho, theta, status)
            if (status == SFU_OK) exit
        end do
        if (status /= SFU_OK) return
        call sf_map_point(chart, rho, theta, phi, x, bb, jac, local, v)
        rz = x(1:2)
        if (present(bfield)) call field_at(fm, rho, theta, phi, v, bfield)
    end subroutine

    subroutine field_at(fm, rho, theta, phi, q, b)
        ! B = -[tau grad x X grad y + psi' grad phi X grad s] in (R, phi, Z).
        type(sfu_map_t), intent(in) :: fm
        real(dp), intent(in) :: rho, theta, phi, q(10)
        real(dp), intent(out) :: b(3)
        real(dp) :: u(2), du(2, 3), gx(3), gy(3), gs(3), dd, tau(3), gp(3), pr(3), ephi(3)
        integer :: local
        call sfu_point(fm, rho, theta, phi, u, du, local)
        dd = q(2)*q(7) - q(3)*q(6)
        gx = gradient_of(du(1, :)); gy = gradient_of(du(2, :))
        gs = 2*(u(1)*gx + u(2)*gy)
        call sfu_profiles(fm, sum(u**2), tau, gp, pr)
        ephi = [0.0_dp, 1/q(1), 0.0_dp]
        b = -(tau(1)*cross(gx, gy) + gp(1)*cross(ephi, gs))
    contains
        function gradient_of(d) result(gr)
            real(dp), intent(in) :: d(3)
            real(dp) :: gr(3), ur, uz
            ur = (q(7)*d(1) - q(6)*d(2))/dd
            uz = (-q(3)*d(1) + q(2)*d(2))/dd
            gr = [ur, (d(3) - q(4)*ur - q(8)*uz)/q(1), uz]
        end function
        pure function cross(a, c) result(o)
            real(dp), intent(in) :: a(3), c(3)
            real(dp) :: o(3)
            o = [a(2)*c(3) - a(3)*c(2), a(3)*c(1) - a(1)*c(3), a(1)*c(2) - a(2)*c(1)]
        end function
    end subroutine

    subroutine sfu_label_at(fm, chart, rz, phi, s, status)
        ! s = |u|^2 at the physical point (R, Z, phi): the chart is inverted by
        ! Newton from the centroid-like start rho = 1/2 along the direction of
        ! the point.
        type(sfu_map_t), intent(in) :: fm
        type(sf_map_t), intent(in) :: chart
        real(dp), intent(in) :: rz(2), phi
        real(dp), intent(out) :: s
        integer, intent(out) :: status
        real(dp) :: x(3), bb(3), jac, v(10), a, b, rho, theta, res(2), ja(2, 2), det, u(2), du(2, 3)
        real(dp) :: c0(2), step(2)
        integer :: it, local
        status = SFU_NOT_FOUND
        call sf_map_point(chart, 0.0_dp, 0.0_dp, phi, x, bb, jac, local, v)
        c0 = x(1:2)
        theta = atan2(rz(2) - c0(2), rz(1) - c0(1)); rho = 0.5_dp
        a = rho*cos(theta); b = rho*sin(theta)
        do it = 1, 80
            rho = min(1.0_dp, max(1e-9_dp, hypot(a, b))); theta = atan2(b, a)
            call sf_map_point(chart, rho, theta, phi, x, bb, jac, local, v)
            if (local /= SF_OK) return
            res = rz - x(1:2)
            if (norm2(res) < 1e-12_dp) exit
            ja(:, 1) = v([2, 6])*cos(theta) - v([3, 7])*sin(theta)/rho
            ja(:, 2) = v([2, 6])*sin(theta) + v([3, 7])*cos(theta)/rho
            det = ja(1, 1)*ja(2, 2) - ja(1, 2)*ja(2, 1)
            if (det == 0) return
            step = [ja(2, 2)*res(1) - ja(1, 2)*res(2), -ja(2, 1)*res(1) + ja(1, 1)*res(2)]/det
            a = a + 0.7_dp*step(1); b = b + 0.7_dp*step(2)
        end do
        if (norm2(res) > 1e-9_dp) return
        call sfu_point(fm, rho, theta, phi, u, du, local)
        if (local /= SFU_OK) return
        s = sum(u**2)
        status = SFU_OK
    end subroutine
end module milca_spline_fourier_flux_map
