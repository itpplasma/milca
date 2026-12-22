module milca_gs_critical_fit
    !! Smooth stationary points of a finite-element flux psi_h: the axis and the
    !! X points of the Solov'ev and free-boundary operations.
    !!
    !! q_c is the weighted L2 projection of psi_h onto quartics over the disk
    !! |y - c| < r, weight (1 - |y - c|^2/r^2)^3, integrated with the cell
    !! quadrature. Its coefficients a = G psi(nodes) are linear in the flux, and
    !! q_c depends smoothly on the centre c because a quadrature point enters
    !! the disk with zero weight and zero first and second derivative. The
    !! stationary point x* solves grad q_{x*}(x*) = 0 (Newton on the centre).
    !! Unlike the stationary point of one cell polynomial, x* and psi* = q(x*)
    !! do not jump when x* crosses a cell edge or vertex.
    !!
    !! With K = d grad q_c(c)/dc at x* (the Hessian of q plus the moving-weight
    !! term), the linear response to a nodal change dpsi is
    !!     dx* = -K^-1 grad q[dpsi](x*),   dpsi* = q[dpsi](x*) + da_0/dc . dx*,
    !! where grad q_{x*}(x*) = 0 removes the gradient term from dpsi*
    !! (envelope) and da_0/dc is the moving-weight change of the constant
    !! coefficient.
    !!
    !! Accuracy (r = 2 r0 (h/r0)^(3/5), gs_fit_radius): the radial weight
    !! keeps odd remainder terms out of even coefficients, so the smooth
    !! remainder is O(r^6) in the value and O(r^4) in the gradient and Hessian.
    !! The flux error e = psi - psi_h enters the k-th derivative as the integral
    !! of e against a kernel of size r^(-2-k), O(h^(2p) r^(-p-k)) by duality for
    !! cells of degree p: for P3, psi* O(h^(18/5)) and x* O(h^(12/5)), with the
    !! mesh-dependent flux part at least 3/5 order higher. A sum over nodes
    !! instead of the integral breaks the symmetry through the node layout.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use milca_grad_shafranov, only: gs_state_t, gs_cell_data
    use fortfem_gauss_quadrature_2d, only: gauss_quadrature_triangle_t
    implicit none
    private
    public :: gs_fit_t, gs_critical_fit_t
    public :: gs_fit_radius, gs_fit_prepare, gs_fit_hessian_adjoint, gs_critical_fit
    public :: GS_FIT_OK, GS_FIT_FEW_NODES, GS_FIT_SINGULAR, GS_FIT_NO_POINT
    ! Monomials up to degree 4 in (x - c)/radius.
    integer, parameter, public :: gs_fit_terms = 15
    integer, parameter :: n_mono = gs_fit_terms
    ! Twice the quartic's coefficients: fewer nodes leave the fit ill posed.
    integer, parameter, public :: gs_fit_min_nodes = 2*n_mono
    integer, parameter :: mono(2, n_mono) = reshape([0, 0, 1, 0, 0, 1, 2, 0, 1, 1, &
        0, 2, 3, 0, 2, 1, 1, 2, 0, 3, 4, 0, 3, 1, 2, 2, 1, 3, 0, 4], [2, n_mono])
    ! Patch radius in units of r0 (h/r0)^(3/5).
    real(dp), parameter :: fit_scale = 2.0_dp
    integer, parameter :: GS_FIT_OK = 0, GS_FIT_SINGULAR = 1, GS_FIT_FEW_NODES = 2, &
        GS_FIT_NO_POINT = 3

    !> The projection at one centre. Per quadrature point in the disk: basis,
    !! d weight/d centre, and the cell shape values with their nodes as
    !! positions in `nodes`; g maps psi(nodes) to the coefficients.
    type :: gs_fit_t
        real(dp) :: radius = 0
        integer, allocatable :: nodes(:), local(:, :)
        real(dp), allocatable :: g(:, :), basis(:, :), dweight(:, :), inverse(:, :)
        real(dp), allocatable :: shape(:, :)
    end type gs_fit_t

    !> A recovered stationary point x* with value psi* = q(x*), coefficients
    !! a, their change da(:, i) with the centre x*(i) at fixed flux, the
    !! Jacobian k of the fit gradient at x*, the Hessian [H11, H12, H22] and
    !! its derivative dh(:, i) in x*(i), and the rows of the linear response:
    !! dx* = dx dpsi(nodes), dpsi* = dpsi . dpsi(nodes).
    type :: gs_critical_fit_t
        type(gs_fit_t) :: fit
        real(dp) :: x(2) = 0, psi = 0, coef(n_mono) = 0, da(n_mono, 2) = 0
        real(dp) :: k(2, 2) = 0, hessian(3) = 0, dh(3, 2) = 0
        real(dp), allocatable :: dx(:, :), dpsi(:)
    end type gs_critical_fit_t

contains

    pure real(dp) function gs_fit_radius(contour) result(radius)
        !! r = 2 r0 (h/r0)^(3/5) of the closed curve: r0 = sqrt(area/pi), h the
        !! perimeter over the number of points.
        real(dp), intent(in) :: contour(:, :)
        real(dp) :: area, h, r0
        area = abs(sum(contour(1, :)*cshift(contour(2, :), 1) &
            - cshift(contour(1, :), 1)*contour(2, :)))/2
        h = sum(norm2(contour - cshift(contour, 1, dim=2), dim=1))/size(contour, 2)
        r0 = sqrt(area/acos(-1.0_dp))
        radius = fit_scale*r0*(h/r0)**0.6_dp
    end function gs_fit_radius

    subroutine gs_fit_prepare(state, x, radius, fit, status)
        !! The projection of the flux of `state`'s mesh onto quartics over the
        !! disk of `radius` about x. The projection reproduces quartics, also
        !! under quadrature, because data and moments use the same rule.
        type(gs_state_t), intent(in) :: state
        real(dp), intent(in) :: x(2), radius
        type(gs_fit_t), intent(out) :: fit
        integer, intent(out) :: status
        type(gauss_quadrature_triangle_t) :: rule
        real(dp), allocatable :: points(:, :), shape(:, :), measure(:), weight(:)
        real(dp), allocatable :: q(:, :), hs(:, :, :), gradients(:, :)
        integer, allocatable :: cells(:), position(:), n_of(:)
        logical, allocatable :: near(:)
        real(dp) :: rho(2), s2, r(n_mono, n_mono), rinv(n_mono, n_mono)
        real(dp) :: c(n_mono), det, reach
        integer :: j, k, m, n, pass, e, nq, stat, nloc
        status = GS_FIT_SINGULAR
        fit%radius = radius
        call rule%init(6)
        nloc = size(state%triangles, 1)
        ! Cells whose first vertex is within the radius plus twice the cell size.
        allocate (near(size(state%triangles, 2)))
        do e = 1, size(near)
            reach = maxval(norm2(state%points(:, state%triangles(2:3, e)) &
                - spread(state%points(:, state%triangles(1, e)), 2, 2), dim=1))
            near(e) = norm2(state%points(:, state%triangles(1, e)) - x) &
                < fit%radius + 2*reach
        end do
        cells = pack([(e, e=1, size(near))], near)
        allocate (points(2, size(cells)*rule%n_points), &
            shape(nloc, size(cells)*rule%n_points), measure(size(cells)*rule%n_points), &
            position(size(cells)*rule%n_points), hs(2, 2, nloc), gradients(2, nloc))
        nq = 0
        do k = 1, size(cells)
            do j = 1, rule%n_points
                call gs_cell_data(state, cells(k), [rule%xi(j), rule%eta(j)], &
                    points(:, nq + 1), det, shape(:, nq + 1), gradients, hs, stat)
                if (stat /= 0) return
                if (sum((points(:, nq + 1) - x)**2) >= fit%radius**2) cycle
                nq = nq + 1
                measure(nq) = abs(det)*rule%weights(j)
                position(nq) = cells(k)
            end do
        end do
        ! The nodes of the cells that hold quadrature points in the disk.
        allocate (n_of(size(state%points, 2)))
        n_of = 0
        do n = 1, nq
            n_of(state%triangles(:, position(n))) = 1
        end do
        fit%nodes = pack([(j, j=1, size(n_of))], n_of > 0)
        m = size(fit%nodes)
        status = GS_FIT_FEW_NODES
        if (m < gs_fit_min_nodes) return
        status = GS_FIT_SINGULAR
        n_of(fit%nodes) = [(j, j=1, m)]
        allocate (fit%local(nloc, nq))
        do n = 1, nq
            fit%local(:, n) = n_of(state%triangles(:, position(n)))
        end do
        allocate (fit%basis(n_mono, nq), weight(nq), fit%dweight(2, nq), &
            fit%g(n_mono, m), fit%inverse(n_mono, n_mono), q(nq, n_mono))
        fit%shape = shape(:, :nq)
        do n = 1, nq
            rho = (points(:, n) - x)/fit%radius
            s2 = sum(rho**2)
            weight(n) = measure(n)*(1 - s2)**3
            ! d weight/d x, from d rho/d x = -1/radius.
            fit%dweight(:, n) = measure(n)*6*(1 - s2)**2*rho/fit%radius
            fit%basis(:, n) = rho(1)**mono(1, :)*rho(2)**mono(2, :)
        end do
        ! QR of the weighted basis by Gram-Schmidt applied twice; the normal
        ! equations would square the condition number of the quartic fit.
        q = transpose(fit%basis*spread(sqrt(weight), 1, n_mono))
        r = 0
        do k = 1, n_mono
            do pass = 1, 2
                c(:k - 1) = matmul(q(:, k), q(:, :k - 1))
                q(:, k) = q(:, k) - matmul(q(:, :k - 1), c(:k - 1))
                r(:k - 1, k) = r(:k - 1, k) + c(:k - 1)
            end do
            r(k, k) = norm2(q(:, k))
            if (.not. r(k, k) > 1.0e-12_dp*norm2(r(:k, k))) return
            q(:, k) = q(:, k)/r(k, k)
        end do
        ! inverse = M^-1 = R^-1 R^-T. The coefficients per quadrature point,
        ! R^-1 Q^T W^(1/2), are gathered onto the nodes with the shape values.
        rinv = 0
        do k = n_mono, 1, -1
            rinv(k, k) = 1/r(k, k)
            do j = k + 1, n_mono
                rinv(k, j) = -dot_product(r(k, k + 1:j), rinv(k + 1:j, j))/r(k, k)
            end do
        end do
        fit%inverse = matmul(rinv, transpose(rinv))
        q = matmul(q*spread(sqrt(weight), 2, n_mono), transpose(rinv))
        fit%g = 0
        do n = 1, nq
            do k = 1, nloc
                fit%g(:, fit%local(k, n)) = fit%g(:, fit%local(k, n)) &
                    + q(n, :)*fit%shape(k, n)
            end do
        end do
        if (.not. all(ieee_is_finite(fit%g))) return
        status = GS_FIT_OK
    end subroutine gs_fit_prepare

    pure function gs_fit_hessian_adjoint(fit, bar) result(values)
        !! Nodal cotangent of the fit Hessian [H11, H12, H22] at fixed centre.
        type(gs_fit_t), intent(in) :: fit
        real(dp), intent(in) :: bar(3)
        real(dp) :: values(size(fit%nodes))
        values = (2*bar(1)*fit%g(4, :) + bar(2)*fit%g(5, :) + 2*bar(3)*fit%g(6, :)) &
            /fit%radius**2
    end function gs_fit_hessian_adjoint

    subroutine recover(state, psi, c, status)
        ! The fit centred at c%x and its derivatives in the centre.
        type(gs_state_t), intent(in) :: state
        real(dp), intent(in) :: psi(:)
        type(gs_critical_fit_t), intent(inout) :: c
        integer, intent(out) :: status
        real(dp), allocatable :: values(:), residual(:)
        real(dp) :: a(n_mono), da(n_mono), r
        integer :: i, j
        r = c%fit%radius
        call gs_fit_prepare(state, c%x, r, c%fit, status)
        if (status /= GS_FIT_OK) return
        values = psi(c%fit%nodes)
        a = matmul(c%fit%g, values)
        ! psi_h - q at the quadrature points.
        allocate (residual(size(c%fit%basis, 2)))
        do j = 1, size(residual)
            residual(j) = dot_product(c%fit%shape(:, j), values(c%fit%local(:, j)))
        end do
        residual = residual - matmul(a, c%fit%basis)
        c%coef = a
        c%psi = a(1)
        c%hessian = [2*a(4), a(5), 2*a(6)]/r**2
        ! Third derivatives of the fit, then the moving weights over the
        ! quadrature points x_j: da = M^-1 sum_j dw_j p_j (psi_h - q)(x_j).
        c%dh(:, 1) = [6*a(7), 2*a(8), 2*a(9)]/r**3
        c%dh(:, 2) = [2*a(8), 2*a(9), 6*a(10)]/r**3
        c%k = reshape([2*a(4), a(5), a(5), 2*a(6)], [2, 2])/r**2
        do i = 1, 2
            da = matmul(c%fit%inverse, matmul(c%fit%basis, &
                c%fit%dweight(i, :)*residual))
            c%da(:, i) = da
            c%dh(:, i) = c%dh(:, i) + [2*da(4), da(5), 2*da(6)]/r**2
            c%k(:, i) = c%k(:, i) + da(2:3)/r
        end do
    end subroutine recover

    subroutine gs_critical_fit(state, psi, start, radius, c, status)
        !! The stationary point x* of the fit near `start` (Newton on the
        !! centre, one more step after |step| <= 1e-10 r, so x* is converged to
        !! rounding) and its linear response rows. status: GS_FIT_FEW_NODES
        !! (fewer than gs_fit_min_nodes nodes in the disk), GS_FIT_SINGULAR (the
        !! fit or K is singular), GS_FIT_NO_POINT (no convergence within 30
        !! steps, or x* farther than r/2 from start).
        type(gs_state_t), intent(in) :: state
        real(dp), intent(in) :: psi(:), start(2), radius
        type(gs_critical_fit_t), intent(out) :: c
        integer, intent(out) :: status
        real(dp) :: step(2), kinv(2, 2), det
        logical :: close
        integer :: k
        c%x = start
        c%fit%radius = radius
        close = .false.
        status = GS_FIT_OK
        do k = 1, 30
            call recover(state, psi, c, status)
            if (status /= GS_FIT_OK) exit
            step = -solve2(c%k, c%coef(2:3)/radius)
            if (.not. all(ieee_is_finite(step))) then
                status = GS_FIT_SINGULAR
                exit
            end if
            c%x = c%x + step
            if (close) exit
            close = norm2(step) <= 1.0e-10_dp*radius
        end do
        if (status == GS_FIT_OK) call recover(state, psi, c, status)
        if (status /= GS_FIT_OK) return
        status = GS_FIT_NO_POINT
        if (k > 30 .or. norm2(c%x - start) > radius/2) return
        status = GS_FIT_SINGULAR
        det = c%k(1, 1)*c%k(2, 2) - c%k(1, 2)*c%k(2, 1)
        if (det == 0) return
        kinv = reshape([c%k(2, 2), -c%k(2, 1), -c%k(1, 2), c%k(1, 1)], [2, 2])/det
        c%dx = -matmul(kinv, c%fit%g(2:3, :))/radius
        c%dpsi = c%fit%g(1, :) + matmul(c%da(1, :), c%dx)
        status = GS_FIT_OK
    end subroutine gs_critical_fit

    pure function solve2(a, b) result(x)
        real(dp), intent(in) :: a(2, 2), b(2)
        real(dp) :: x(2)
        x = [a(2, 2)*b(1) - a(1, 2)*b(2), a(1, 1)*b(2) - a(2, 1)*b(1)] &
            /(a(1, 1)*a(2, 2) - a(1, 2)*a(2, 1))
    end function solve2
end module milca_gs_critical_fit
