module milca_spline_fourier_free_boundary
    ! Free boundary of the spline-Fourier map (docs/spline-fourier-map.md,
    ! "Free boundary"). Outside the plasma boundary Gamma the field is
    !     B = B_e + grad u,   B_e = B_coil + Gamma_I b_I,
    ! b_I the field of a closed filament inside the plasma with circulation
    ! one around Gamma, Gamma_I = oint B . dX/dtheta dtheta of the plasma at
    ! rho = 1, and u the decaying single-valued potential with
    ! du/dn = -B_e . n on Gamma. u is a sum of point sources on a surface
    ! inside the plasma (method of fundamental solutions), repeated over the
    ! field periods, with strengths fitted to the Neumann data in least
    ! squares on a collocation grid of Gamma. With nystrom, u solves the
    ! boundary integral equation (1/2 - K) u = -S du/dn on a uniform grid of
    ! Gamma (FortFEM toroidal Nystrom), the force is integrated on that grid
    ! and the stiffness is its exact derivative (the shape derivative of the
    ! discrete operators, of the coil field and of the grid geometry). Boundary
    ! force on the
    ! coefficients c of the boundary slot: the shape derivative of minus the
    ! exterior magnetic energy at fixed coil currents,
    !     F_c = int |B_t|^2/2 (dX/dc . n) dA,
    ! which the energy gradient of the map completes to
    ! int (|B_t|^2 - |B_in|^2 - 2 p)/2 (dX/dc . n) dA.
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use milca_coils_3d, only: coil_set_t, coil_set_from_polylines, coil_set_b_cart, &
        coil_set_b_jacobian
    use milca_mgrid_basis, only: mgrid_basis_t
    use fortnum_quadrature, only: gauss_legendre
    use fortnum_status, only: fortnum_status_t, FORTNUM_OK
    use fortnum_tensor_bspline, only: tensor_bspline_t, tensor_bspline_init, &
        tensor_bspline_eval, tensor_bspline_eval_grad, tensor_bspline_eval_hess
    use milca_island_leaves, only: cylindrical_field_jacobian, cylindrical_field_hessian
    use milca_sf_vacuum_leaves, only: sfv_point_jet1, sfv_point_jet2, sfv_sweep_jet1, &
        sfv_sweep_jet2
    use milca_spline_fourier_map, only: sf_map_t, sf_map_angle, sf_map_point, sf_boundary_force_t, &
        SF_OK, SF_BAD_INPUT, SF_R, SF_Z
    use fortfem_toroidal_nystrom, only: toroidal_nystrom_t, toroidal_nystrom_build, &
        toroidal_nystrom_exterior_neumann, toroidal_nystrom_surface_gradient, TNYS_OK, &
        toroidal_nystrom_operator_jvp_many, toroidal_nystrom_solve_many, &
        toroidal_nystrom_surface_gradient_jvp_many, toroidal_nystrom_periodic_derivative, &
        toroidal_nystrom_operator_jvp_transpose_many, toroidal_nystrom_operator_hessian_many
    use fortfem_toroidal_mode_nystrom, only: toroidal_mode_nystrom_t, toroidal_mode_nystrom_build, &
        toroidal_mode_nystrom_exterior_neumann, toroidal_mode_nystrom_surface_gradient, TMNYS_OK, &
        toroidal_mode_nystrom_shape_derivatives, toroidal_mode_nystrom_solve, &
        TMNYS_SINGLE_LAYER, TMNYS_DOUBLE_LAYER
    implicit none
    private
    public :: sf_external_field_t, sf_vacuum_t, sf_vacuum_init, sf_vacuum_field, sf_vacuum_export
    public :: sf_vacuum_circulation, sf_mgrid_field_t, sf_mgrid_field_set_currents
    public :: sf_external_load, sf_external_pullback
    public :: sf_vacuum_energy, sf_direct_field_t, sf_direct_field_read, sf_direct_field_flip
    real(dp), parameter :: pi = acos(-1.0_dp), mu0_si = 4.0e-7_dp*pi
    ! Gauss nodes across the shell of swept_volume, and (rg, zg, rgt, zgt) of its
    ! leaves in the local variables of vacuum_points
    integer, parameter :: shell_nodes = 16, sweep_vars(4) = [1, 4, 2, 5]
    interface
        subroutine dgetrs(trans, n, nrhs, a, lda, ipiv, b, ldb, info)
            import :: dp
            character, intent(in) :: trans
            integer, intent(in) :: n, nrhs, lda, ldb
            real(dp), intent(in) :: a(lda, *)
            integer, intent(in) :: ipiv(*)
            real(dp), intent(inout) :: b(ldb, *)
            integer, intent(out) :: info
        end subroutine
    end interface
    interface
        subroutine dgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
            import :: dp
            character, intent(in) :: transa, transb
            integer, intent(in) :: m, n, k, lda, ldb, ldc
            real(dp), intent(in) :: alpha, beta, a(lda, *), b(ldb, *)
            real(dp), intent(inout) :: c(ldc, *)
        end subroutine dgemm
    end interface

    type, abstract :: sf_external_field_t
    contains
        procedure(external_field), deferred :: field
        procedure(external_field_jacobian), deferred :: field_jacobian
    end type
    abstract interface
        subroutine external_field(self, x, b, status)
            ! Field (T) of the coils at Cartesian points x(3, n) (m).
            import :: sf_external_field_t, dp
            class(sf_external_field_t), intent(in) :: self
            real(dp), intent(in) :: x(:, :)
            real(dp), intent(out) :: b(:, :)
            integer, intent(out) :: status
        end subroutine
        subroutine external_field_jacobian(self, x, b, j, status, h)
            ! field and its exact Cartesian gradient j(a, i, k) = dB_a/dx_i
            ! (T/m) at x(:, k); optionally h(a, i, l, k) = d2B_a/dx_i dx_l
            ! (T/m^2).
            import :: sf_external_field_t, dp
            class(sf_external_field_t), intent(in) :: self
            real(dp), intent(in) :: x(:, :)
            real(dp), intent(out) :: b(:, :), j(:, :, :)
            integer, intent(out) :: status
            real(dp), intent(out), optional :: h(:, :, :, :)
        end subroutine
    end interface

    ! Coil groups of an mgrid file at the currents extcur (A), set with
    ! sf_mgrid_field_set_currents.
    type, extends(sf_external_field_t) :: sf_mgrid_field_t
        type(mgrid_basis_t) :: basis
        real(dp), allocatable :: extcur(:)
        type(tensor_bspline_t) :: spline
        ! the moving-stencil Lagrange polynomial (mgrid_local_jet) instead of
        ! the spline: its derivatives jump where the stencil moves
        logical :: local = .false.
    contains
        procedure :: field => mgrid_field
        procedure :: field_jacobian => mgrid_field_jacobian
    end type

    ! External field evaluated directly instead of tabulated: point sources
    ! b = q (x - y)/|x - y|^3 at y(3, k) and a straight wire on the z axis,
    ! b = c (-y, x, 0)/(x^2 + y^2). An mgrid of 36 planes per period missed
    ! the field of sources 0.5 a outside an HSX boundary by up to 100 % on
    ! the boundary, since the plane spacing (5 cm) is the scale of the field.
    ! Coils: straight segments of coils (coils_3d), coil k carrying the
    ! current weight(k) in A, by Biot-Savart with exact derivatives.
    type, extends(sf_external_field_t) :: sf_direct_field_t
        real(dp), allocatable :: y(:, :), q(:)
        real(dp) :: wire = 0
        type(coil_set_t) :: coils
        real(dp), allocatable :: weight(:)
    contains
        procedure :: field => direct_field
        procedure :: field_jacobian => direct_field_jacobian
    end type

    ! base + step change, for the derivative in the external field.
    type, extends(sf_external_field_t) :: varied_field_t
        class(sf_external_field_t), allocatable :: base, change
        real(dp) :: step = 0
    contains
        procedure :: field => varied_field
        procedure :: field_jacobian => varied_jacobian
    end type

    type, extends(sf_boundary_force_t) :: sf_vacuum_t
        ! Gamma: R = sum rc cos(m theta - n nfp phi - phase), Z = sum zs sin(...),
        ! phase = odd pi/2 as in sf_map_angle
        integer :: nfp = 1
        integer, allocatable :: m(:), n(:)
        real(dp), allocatable :: phase(:)
        real(dp), allocatable :: rc(:), zs(:)
        class(sf_external_field_t), allocatable :: external
        type(coil_set_t) :: filament
        ! point sources ys(3, nst nfine) of one period (Cartesian), theta
        ! fastest; w(nfine, nb) the strength basis along a line; unknowns
        ! q(nst, nb); collocation angles tc, pc
        real(dp), allocatable :: ys(:, :), w(:, :), tc(:), pc(:), q(:, :)
        integer :: nst = 0, nfine = 0, nb = 0
        ! QR factors of the collocation matrix (dgeqrf) at the last refactor
        real(dp), allocatable :: qr(:, :), tau(:)
        real(dp) :: circulation = 0, fd_step = 1.0e-4_dp
        real(dp) :: field_seconds = 0, fit_residual = 0, asymmetry = 0
        integer :: solves = 0, stiffness_calls = 0, stiffness_every = 1
        real(dp), allocatable :: h_last(:, :)
        ! refit the collocation matrix in every stiffness column (else use the
        ! factors of the unperturbed boundary)
        logical :: exact_columns = .true.
        ! stiffness by central differences of the force instead of its
        ! derivative (reference for the derivative)
        logical :: differenced = .false.
        ! keep circulation fixed in the force (outer iteration on it), so the
        ! force is the gradient of a functional and its Jacobian symmetric
        logical :: hold_circulation = .false.
        ! symmetrise the stiffness here; sf_map_solve factors its symmetric
        ! part and adds the antisymmetric rest (the discrete force is a
        ! gradient only up to the fit error) by refinement
        logical :: symmetric = .false.
        ! boundary integral equation instead of point sources for the field
        ! of the force, on nystrom_grid = (theta, phi per period) points
        ! (default max(24, map grid) and the phi points of equal spacing)
        logical :: nystrom = .false.
        integer :: nystrom_grid(2) = 0
        ! the operator of the last force and its boundary: the stiffness at
        ! the same boundary (every Newton step) reuses it
        type(toroidal_nystrom_t) :: op_last
        real(dp), allocatable :: op_rc(:), op_zs(:)
        ! bordered (sf_boundary_force_t): the circulation in units of
        ! circulation_scale is a Newton unknown with the constraint that it
        ! equals the circulation of the plasma field on Gamma
        real(dp) :: circulation_scale = 1
        ! smooth centre curve of the vacuum volume term, R = sum ar(n) cos(n
        ! nfp phi), Z = sum az(n) sin(n nfp phi) fitted to the filament (and
        ! the other parity as, ac of an asymmetric map), and
        ! the boundary Gamma_0 whose half way to it is the inner surface of
        ! the volume term (swept_volume), both fixed between rebases
        ! (sf_vacuum_energy)
        real(dp), allocatable :: ar(:), az(:), as(:), ac(:), inner_rc(:), inner_zs(:)
        ! the default Nystrom grid fixed by rebase: its point count follows
        ! the minor radius, and a jump within one minimisation would make the
        ! discrete energy discontinuous
        integer :: grid_run(2) = 0
    contains
        procedure :: force => vacuum_force
        procedure :: stiffness => vacuum_stiffness
        procedure :: parameter_terms => vacuum_circulation_terms
        procedure :: constraint => vacuum_circulation_misfit
        procedure :: shift_parameter => vacuum_circulation_shift
        procedure :: energy => vacuum_boundary_energy
        procedure :: energy_hessian => vacuum_energy_hessian
        procedure :: rebase => vacuum_rebase
        procedure :: rebase_due => vacuum_rebase_due
    end type
contains
    subroutine sf_mgrid_field_set_currents(self, extcur, status)
        ! extcur and the local quasi-interpolant of the summed groups: the
        ! tensor B-spline of the degree of the basis on knots at the nodes,
        ! (R, phi, Z), periodic in phi, C^(degree - 1) with exact derivatives,
        ! each coefficient from 7 nodes per direction: the interpolant through
        ! all nodes carries a coil that crosses the grid along every grid line
        ! (docs/spline-fourier-map.md). A grid with fewer planes than
        ! degree + 1 enters repeated over enough field periods, which leaves
        ! the periodic stencil that of one period.
        class(sf_mgrid_field_t), intent(inout) :: self
        real(dp), intent(in) :: extcur(:)
        integer, intent(out) :: status
        type(fortnum_status_t) :: st
        real(dp), allocatable :: y(:, :, :, :), xr(:), xp(:), xz(:)
        real(dp) :: period
        integer :: nr, nz, kp, nrep, i, j, l, g
        status = 1
        if (size(extcur) /= self%basis%ngroup .or. self%basis%ngroup < 1) return
        self%extcur = extcur
        nr = self%basis%ir; nz = self%basis%jz; kp = self%basis%kp
        nrep = (self%basis%degree + kp)/kp
        period = 2*pi/self%basis%nfp
        allocate (y(3, nr, kp*nrep, nz), xr(nr), xp(kp*nrep), xz(nz))
        xr = [(self%basis%rmin + (i - 1)*(self%basis%rmax - self%basis%rmin)/(nr - 1), i=1, nr)]
        xz = [(self%basis%zmin + (j - 1)*(self%basis%zmax - self%basis%zmin)/(nz - 1), j=1, nz)]
        xp = [(period*(l - 1)/kp, l=1, kp*nrep)]
        y = 0
        do g = 1, self%basis%ngroup
            do j = 1, nz
                do l = 1, kp*nrep
                    do i = 1, nr
                        y(:, i, l, j) = y(:, i, l, j) &
                            + extcur(g)*self%basis%b(:, i, j, modulo(l - 1, kp) + 1, g)
                    end do
                end do
            end do
        end do
        call tensor_bspline_init(self%spline, xr, xp, xz, y, self%basis%degree, &
            [.false., .true., .false.], [0.0_dp, nrep*period, 0.0_dp], st, local=3)
        if (st%code /= FORTNUM_OK) return
        status = 0
    end subroutine

    subroutine mgrid_jet(self, x, order, cyl, status, d, d2)
        ! B_cyl = (B_R, B_phi, B_Z) of the interpolant at the Cartesian points
        ! x and its derivatives up to order (0, 1 or 2) in u = (R, phi, Z):
        ! d(:, c, k) = dB_cyl/du_c, d2(:, c, e, k) = d2B_cyl/du_c du_e (c <= e
        ! with local). status 1 if a point lies outside the grid or the
        ! spline is missing.
        class(sf_mgrid_field_t), intent(in) :: self
        real(dp), intent(in) :: x(:, :)
        integer, intent(in) :: order
        real(dp), intent(out) :: cyl(:, :)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: d(:, :, :), d2(:, :, :, :)
        type(fortnum_status_t) :: st
        real(dp), allocatable :: u(:, :), dc(:, :, :), d2c(:, :, :, :)
        real(dp) :: dl(3, 3), d2l(3, 3, 3), tol
        integer :: k, n, a, local
        n = size(x, 2)
        cyl = 0
        if (present(d)) d = 0
        if (present(d2)) d2 = 0
        allocate (u(3, n))
        status = 0
        ! x = (R cos phi, R sin phi, Z) returns R through hypot only to a few
        ! ulp (cos, sin, two products and hypot, each at most one), so a point
        ! on the R edge of the grid may come back outside by that rounding.
        tol = 8*epsilon(1.0_dp)*self%basis%rmax
        do k = 1, n
            u(:, k) = [hypot(x(1, k), x(2, k)), atan2(x(2, k), x(1, k)), x(3, k)]
            if (u(1, k) < self%basis%rmin .and. u(1, k) >= self%basis%rmin - tol) &
                u(1, k) = self%basis%rmin
            if (u(1, k) > self%basis%rmax .and. u(1, k) <= self%basis%rmax + tol) &
                u(1, k) = self%basis%rmax
            if (.not. (u(1, k) >= self%basis%rmin .and. u(1, k) <= self%basis%rmax .and. &
                       u(3, k) >= self%basis%zmin .and. u(3, k) <= self%basis%zmax)) status = 1
        end do
        if (status /= 0) return
        if (self%local) then
            !$omp parallel do default(shared) schedule(static) private(k, local, dl, d2l) &
            !$omp reduction(max: status)
            do k = 1, n
                call mgrid_local_jet(self, u(1, k), u(2, k), u(3, k), order, cyl(:, k), dl, &
                    d2l, local)
                status = max(status, local)
                if (order > 0) d(:, :, k) = dl
                if (order > 1) d2(:, :, :, k) = d2l
            end do
            !$omp end parallel do
            return
        end if
        status = 1
        if (.not. allocated(self%spline%coef)) return
        select case (order)
        case (0)
            call tensor_bspline_eval(self%spline, u, cyl, st)
        case (1)
            allocate (dc(3, 3, n))
            call tensor_bspline_eval_grad(self%spline, u, cyl, dc, st)
        case default
            allocate (dc(3, 3, n), d2c(3, 3, 3, n))
            call tensor_bspline_eval_hess(self%spline, u, cyl, dc, d2c, st)
        end select
        if (st%code /= FORTNUM_OK) return
        status = 0
        if (order == 0) return
        !$omp parallel do default(shared) schedule(static) private(k, a)
        do k = 1, n
            d(:, :, k) = transpose(dc(:, :, k))
            if (order < 2) cycle
            do a = 1, 3
                d2(a, :, :, k) = d2c(:, :, a, k)
            end do
        end do
        !$omp end parallel do
    end subroutine

    subroutine mgrid_field(self, x, b, status)
        ! The interpolant of the grid at x, cylindrical to Cartesian.
        class(sf_mgrid_field_t), intent(in) :: self
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: b(:, :)
        integer, intent(out) :: status
        real(dp), allocatable :: cyl(:, :)
        real(dp) :: phi
        integer :: k
        allocate (cyl(3, size(x, 2)))
        b = 0
        call mgrid_jet(self, x, 0, cyl, status)
        if (status /= 0) return
        do k = 1, size(x, 2)
            phi = atan2(x(2, k), x(1, k))
            b(:, k) = [cyl(1, k)*cos(phi) - cyl(2, k)*sin(phi), &
                cyl(1, k)*sin(phi) + cyl(2, k)*cos(phi), cyl(3, k)]
        end do
    end subroutine

    pure subroutine mgrid_local_jet(self, r, phi, z, order, cyl, d, d2, status)
        ! B_cyl = (B_R, B_phi, B_Z) and its derivatives up to order (0, 1 or
        ! 2) in u = (R, phi, Z): d(:, c) = dB_cyl/du_c, d2(:, c, e) =
        ! d2B_cyl/du_c du_e for c <= e. Tensor Lagrange polynomial of degree p
        ! = basis%degree on the (p + 1)^3 nodes around the point, periodic in
        ! phi over the field period of the grid. Errors O(h^(p+1)) in B,
        ! O(h^p) in d and O(h^(p-1)) in d2, with jumps of these orders where
        ! the stencil moves. A toroidal Fourier series at fixed (R, Z) is
        ! not used: it does not converge on circles that pass a coil.
        class(sf_mgrid_field_t), intent(in) :: self
        real(dp), intent(in) :: r, phi, z
        integer, intent(in) :: order
        real(dp), intent(out) :: cyl(3), d(3, 3), d2(3, 3, 3)
        integer, intent(out) :: status
        ! derivative orders in (R, Z, phi) of the ten jet entries
        integer, parameter :: jet(3, 10) = reshape([0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 1, 0, &
            2, 0, 0, 1, 0, 1, 1, 1, 0, 0, 0, 2, 0, 1, 1, 0, 2, 0], [3, 10])
        integer, parameter :: last(0:2) = [1, 4, 10]
        real(dp) :: t(3), step(3), w(0:5, 0:2, 3), node(3), acc(3, 10), period, factor
        integer :: n(3), i0(3), p, pp, a, e, f, l, g, q
        p = self%basis%degree
        n = [self%basis%ir, self%basis%jz, self%basis%kp]
        period = 2*pi/self%basis%nfp
        status = 0
        cyl = 0; d = 0; d2 = 0
        if (.not. (r >= self%basis%rmin .and. r <= self%basis%rmax .and. z >= self%basis%zmin &
                   .and. z <= self%basis%zmax)) then
            status = 1
            return
        end if
        step = [(self%basis%rmax - self%basis%rmin)/(n(1) - 1), &
                (self%basis%zmax - self%basis%zmin)/(n(2) - 1), period/n(3)]
        t = [(r - self%basis%rmin)/step(1), (z - self%basis%zmin)/step(2), modulo(phi, period)/step(3)]
        i0 = floor(t) - (p - 1)/2
        i0(1:2) = max(0, min(n(1:2) - 1 - p, i0(1:2)))
        ! fewer planes than p + 1 (one for an axisymmetric grid): their degree
        pp = min(p, n(3) - 1)
        i0(3) = floor(t(3)) - (pp - 1)/2
        if (pp == 0) i0(3) = 0
        w = 0
        do a = 1, 2
            call lagrange_jet(p, t(a) - i0(a), w(0:p, :, a))
        end do
        call lagrange_jet(pp, t(3) - i0(3), w(0:pp, :, 3))
        do a = 1, 3
            w(:, 1, a) = w(:, 1, a)/step(a)
            w(:, 2, a) = w(:, 2, a)/step(a)**2
        end do
        acc = 0
        do l = 0, pp
            do f = 0, p
                do e = 0, p
                    node = 0
                    do g = 1, self%basis%ngroup
                        node = node + self%extcur(g)*self%basis%b(:, i0(1) + e + 1, i0(2) + f + 1, &
                            modulo(i0(3) + l, n(3)) + 1, g)
                    end do
                    do q = 1, last(order)
                        factor = w(e, jet(1, q), 1)*w(f, jet(2, q), 2)*w(l, jet(3, q), 3)
                        acc(:, q) = acc(:, q) + factor*node
                    end do
                end do
            end do
        end do
        cyl = acc(:, 1)
        d(:, 1) = acc(:, 2); d(:, 2) = acc(:, 3); d(:, 3) = acc(:, 4)
        d2(:, 1, 1) = acc(:, 5); d2(:, 1, 2) = acc(:, 6); d2(:, 1, 3) = acc(:, 7)
        d2(:, 2, 2) = acc(:, 8); d2(:, 2, 3) = acc(:, 9); d2(:, 3, 3) = acc(:, 10)
    end subroutine

    pure subroutine lagrange_jet(p, t, w)
        ! Lagrange polynomials on the nodes 0..p at t and their first and
        ! second derivatives.
        integer, intent(in) :: p
        real(dp), intent(in) :: t
        real(dp), intent(out) :: w(0:p, 0:2)
        real(dp) :: prod
        integer :: e, f, g, q
        w = 0
        do e = 0, p
            w(e, 0) = 1
            do f = 0, p
                if (f /= e) w(e, 0) = w(e, 0)*(t - f)/(e - f)
            end do
            do g = 0, p
                if (g == e) cycle
                prod = 1.0_dp/(e - g)
                do f = 0, p
                    if (f /= e .and. f /= g) prod = prod*(t - f)/(e - f)
                end do
                w(e, 1) = w(e, 1) + prod
                do q = 0, p
                    if (q == e .or. q == g) cycle
                    prod = 1.0_dp/((e - g)*(e - q))
                    do f = 0, p
                        if (f /= e .and. f /= g .and. f /= q) prod = prod*(t - f)/(e - f)
                    end do
                    w(e, 2) = w(e, 2) + prod
                end do
            end do
        end do
    end subroutine

    subroutine mgrid_field_jacobian(self, x, b, j, status, h)
        ! mgrid_field and the exact first and second derivatives of the same
        ! interpolant: the jet of B_cyl(R, phi, Z) (mgrid_jet). The generated
        ! leaves map it to b = Q(phi) B_cyl and its Cartesian derivatives.
        class(sf_mgrid_field_t), intent(in) :: self
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: b(:, :), j(:, :, :)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: h(:, :, :, :)
        real(dp), allocatable :: cyl(:, :), dc(:, :, :), d2c(:, :, :, :)
        real(dp) :: d(3, 3), d2(3, 3, 3), hs(3, 6)
        integer :: k, n, a
        n = size(x, 2)
        b = 0; j = 0
        if (present(h)) h = 0
        allocate (cyl(3, n), dc(3, 3, n))
        if (present(h)) then
            allocate (d2c(3, 3, 3, n))
            call mgrid_jet(self, x, 2, cyl, status, dc, d2c)
        else
            call mgrid_jet(self, x, 1, cyl, status, dc)
        end if
        if (status /= 0) return
        !$omp parallel do default(shared) schedule(static) private(k, a, d, d2, hs)
        do k = 1, n
            ! d(:, c) = dB_cyl/du_c, d2(:, c, e) = d2B_cyl/du_c du_e, u = (R, phi, Z)
            d = dc(:, :, k)
            if (.not. present(h)) then
                call cylindrical_field_jacobian(x(1, k), x(2, k), x(3, k), cyl(1, k), &
                    cyl(2, k), cyl(3, k), d(1, 1), d(1, 2), d(1, 3), d(2, 1), d(2, 2), &
                    d(2, 3), d(3, 1), d(3, 2), d(3, 3), b(1, k), b(2, k), b(3, k), j(1, 1, k), &
                    j(1, 2, k), j(1, 3, k), j(2, 1, k), j(2, 2, k), j(2, 3, k), j(3, 1, k), &
                    j(3, 2, k), j(3, 3, k))
                cycle
            end if
            d2 = d2c(:, :, :, k)
            call cylindrical_field_hessian(x(1, k), x(2, k), x(3, k), cyl(1, k), cyl(2, k), &
                cyl(3, k), d(1, 1), d(1, 2), d(1, 3), d(2, 1), d(2, 2), d(2, 3), d(3, 1), &
                d(3, 2), d(3, 3), d2(1, 1, 1), d2(1, 1, 2), d2(1, 1, 3), d2(1, 2, 2), &
                d2(1, 2, 3), d2(1, 3, 3), d2(2, 1, 1), d2(2, 1, 2), d2(2, 1, 3), &
                d2(2, 2, 2), d2(2, 2, 3), d2(2, 3, 3), d2(3, 1, 1), d2(3, 1, 2), &
                d2(3, 1, 3), d2(3, 2, 2), d2(3, 2, 3), d2(3, 3, 3), b(1, k), b(2, k), &
                b(3, k), j(1, 1, k), j(1, 2, k), j(1, 3, k), j(2, 1, k), j(2, 2, k), &
                j(2, 3, k), j(3, 1, k), j(3, 2, k), j(3, 3, k), hs(1, 1), hs(1, 2), &
                hs(1, 3), hs(1, 4), hs(1, 5), hs(1, 6), hs(2, 1), hs(2, 2), hs(2, 3), &
                hs(2, 4), hs(2, 5), hs(2, 6), hs(3, 1), hs(3, 2), hs(3, 3), hs(3, 4), &
                hs(3, 5), hs(3, 6))
            ! symmetric pairs xx, xy, xz, yy, yz, zz
            do a = 1, 3
                h(a, :, :, k) = reshape([hs(a, 1), hs(a, 2), hs(a, 3), hs(a, 2), hs(a, 4), &
                    hs(a, 5), hs(a, 3), hs(a, 5), hs(a, 6)], [3, 3])
            end do
        end do
        !$omp end parallel do
    end subroutine

    pure subroutine surface_point(vac, theta, phi, x, xt, xp)
        ! Cartesian point of Gamma and its tangents d/dtheta, d/dphi.
        type(sf_vacuum_t), intent(in) :: vac
        real(dp), intent(in) :: theta, phi
        real(dp), intent(out) :: x(3), xt(3), xp(3)
        real(dp) :: r, z, rt, rp, zt, zp, a, c, s
        integer :: k
        r = 0; z = 0; rt = 0; rp = 0; zt = 0; zp = 0
        do k = 1, size(vac%m)
            a = vac%m(k)*theta - vac%n(k)*vac%nfp*phi - vac%phase(k)
            c = cos(a); s = sin(a)
            r = r + vac%rc(k)*c; z = z + vac%zs(k)*s
            rt = rt - vac%rc(k)*vac%m(k)*s; rp = rp + vac%rc(k)*vac%n(k)*vac%nfp*s
            zt = zt + vac%zs(k)*vac%m(k)*c; zp = zp - vac%zs(k)*vac%n(k)*vac%nfp*c
        end do
        c = cos(phi); s = sin(phi)
        x = [r*c, r*s, z]
        xt = [rt*c, rt*s, zt]
        xp = [rp*c - r*s, rp*s + r*c, zp]
    end subroutine

    subroutine sf_vacuum_init(vac, map, external, axis_points, status, alpha, nsource, depth)
        ! Gamma from the boundary slot of map, the filament through
        ! axis_points(3, :) (Cartesian, one full turn in increasing phi).
        ! Sources lie on Gamma with its m > 0 coefficients scaled by alpha
        ! (default 0.6), or with depth at the distance depth a along the
        ! inward normal of Gamma, which keeps them equally far from Gamma
        ! where the scaled surface comes close to it on shaped sections
        ! (d = depth a below). They sit on nst lines theta = const; along each line the
        ! strength is a trigonometric polynomial of degree nh in nfp phi
        ! (nsource = (nst, nh)), sampled by point sources spaced at most d/4,
        ! d = (1 - alpha) a. Defaults: nst = max(2 mpol + 4, 2 pi a/d),
        ! nh = 2 ntor + 2 (0 for an axisymmetric boundary). Collocation on
        ! 2 nst x 2 (2 nh + 1) points of a period (at least 8 planes).
        type(sf_vacuum_t), intent(inout) :: vac
        type(sf_map_t), intent(in) :: map
        class(sf_external_field_t), intent(in) :: external
        real(dp), intent(in) :: axis_points(:, :)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: alpha
        integer, intent(in), optional :: nsource(2)
        real(dp), intent(in), optional :: depth
        real(dp) :: al, minor, d, xt(3), xp(3), r0, phi, nrm(3), x0(3), orient
        real(dp), allocatable :: rc(:), zs(:)
        integer :: nst, nh, nfine, ncp, i, j, k, b
        status = SF_BAD_INPUT
        al = 0.6_dp
        if (present(alpha)) al = alpha
        if (.not. (al > 0 .and. al < 1)) return
        allocate (vac%external, source=external)
        vac%nfp = map%nfp; vac%m = map%m; vac%n = map%n; vac%phase = map%odd*pi/2
        vac%rc = map%y(map%nbasis, :, SF_R); vac%zs = map%y(map%nbasis, :, SF_Z)
        r0 = vac%rc(1)
        minor = sqrt(sum(merge(vac%rc**2 + vac%zs**2, 0.0_dp, vac%m == 1))/2)
        if (.not. minor > 0) return
        d = (1 - al)*minor
        if (present(depth)) then
            if (.not. (depth > 0 .and. depth < 1)) return
            d = depth*minor
        end if
        nst = max(2*maxval(map%m) + 4, ceiling(2*pi*minor/d))
        nh = 2*maxval(abs(map%n)) + merge(2, 0, maxval(abs(map%n)) > 0)
        if (present(nsource)) then
            nst = nsource(1); nh = nsource(2)
        end if
        if (nst < 4 .or. nh < 0) return
        nfine = max(4*(2*nh + 1), ceiling(4*2*pi*(r0 + minor)/(map%nfp*d)))
        vac%nst = nst; vac%nfine = nfine; vac%nb = 2*nh + 1
        rc = vac%rc; zs = vac%zs
        orient = 1
        if (present(depth)) then
            ! cross(xp, xt) points out where the m = 1 harmonic runs counterclockwise
            call surface_point(vac, 0.0_dp, 0.0_dp, x0, xt, xp)
            nrm = cross(xp, xt)
            orient = sign(1.0_dp, nrm(1)*(x0(1) - r0))
        else
            where (vac%m > 0)
                vac%rc = al*vac%rc; vac%zs = al*vac%zs
            end where
        end if
        allocate (vac%ys(3, nst*nfine), vac%w(nfine, 2*nh + 1))
        do j = 1, nfine
            phi = 2*pi*(j - 0.5_dp)/(map%nfp*nfine)
            do i = 1, nst
                call surface_point(vac, 2*pi*(i - 0.5_dp)/nst, phi, &
                    vac%ys(:, i + (j - 1)*nst), xt, xp)
                if (present(depth)) then
                    nrm = orient*cross(xp, xt)
                    vac%ys(:, i + (j - 1)*nst) = vac%ys(:, i + (j - 1)*nst) - d*nrm/norm2(nrm)
                end if
            end do
            vac%w(j, 1) = 1
            do b = 1, nh
                vac%w(j, 2*b) = cos(b*map%nfp*phi); vac%w(j, 2*b + 1) = sin(b*map%nfp*phi)
            end do
        end do
        vac%w = vac%w/nfine
        vac%rc = rc; vac%zs = zs
        ncp = max(8, 2*(2*nh + 1))
        allocate (vac%tc(2*nst*ncp), vac%pc(2*nst*ncp))
        k = 0
        do j = 1, ncp
            do i = 1, 2*nst
                k = k + 1
                vac%tc(k) = 2*pi*(i - 1)/(2*nst)
                vac%pc(k) = 2*pi*(j - 1)/(map%nfp*ncp)
            end do
        end do
        call coil_set_from_polylines(vac%filament, [size(axis_points, 2)], axis_points, &
                                     status=status)
        if (status /= 0) return
        call fit_centre(vac, axis_points)
        vac%inner_rc = vac%rc; vac%inner_zs = vac%zs
        status = SF_OK
    end subroutine

    subroutine external_total(vac, x, b, status)
        ! B_e = B_coil + Gamma_I b_I at Cartesian points.
        type(sf_vacuum_t), intent(in) :: vac
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: b(:, :)
        integer, intent(out) :: status
        real(dp) :: bi(3)
        integer :: k
        call vac%external%field(x, b, status)
        if (status /= 0) return
        if (vac%circulation == 0) return
        !$omp parallel do default(shared) private(k, bi) schedule(static)
        do k = 1, size(x, 2)
            ! a current I along +phi has the circulation -mu0 I along theta
            call coil_set_b_cart(vac%filament, [-vac%circulation/mu0_si], x(:, k), bi)
            b(:, k) = b(:, k) + bi
        end do
        !$omp end parallel do
    end subroutine

    subroutine source_gradient(vac, x, n, g)
        ! g(:, j) = grad_x of sum over the field periods of 1/(4 pi |x - y_j|).
        type(sf_vacuum_t), intent(in) :: vac
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: g(:, :)
        integer, intent(in) :: n
        real(dp) :: y(3), d(3), r, c, s
        integer :: j, p
        g = 0
        do p = 0, vac%nfp - 1
            c = cos(2*pi*p/vac%nfp); s = sin(2*pi*p/vac%nfp)
            do j = 1, n
                y = [c*vac%ys(1, j) - s*vac%ys(2, j), s*vac%ys(1, j) + c*vac%ys(2, j), vac%ys(3, j)]
                d = x - y; r = norm2(d)
                g(:, j) = g(:, j) - d/(4*pi*r**3)
            end do
        end do
    end subroutine

    subroutine fit(vac, refactor, status)
        ! Source strengths q of grad u . n = -B_e . n at the collocation
        ! points, least squares by QR (new factors with refactor).
        type(sf_vacuum_t), intent(inout) :: vac
        logical, intent(in) :: refactor
        integer, intent(out) :: status
        real(dp), allocatable :: x(:, :), nh(:, :), be(:, :), rhs(:), work(:), g(:, :)
        real(dp) :: xt(3), xp(3), lw(1)
        integer :: nc, ns, k, info, lwork
        status = SF_BAD_INPUT
        nc = size(vac%tc); ns = vac%nst*vac%nb
        allocate (x(3, nc), nh(3, nc), be(3, nc), rhs(nc))
        do k = 1, nc
            call surface_point(vac, vac%tc(k), vac%pc(k), x(:, k), xt, xp)
            nh(:, k) = cross(xp, xt); nh(:, k) = nh(:, k)/norm2(nh(:, k))
        end do
        call external_total(vac, x, be, status)
        if (status /= 0) return
        rhs = -sum(be*nh, dim=1)
        if (refactor .or. .not. allocated(vac%qr)) then
            if (allocated(vac%qr)) deallocate (vac%qr, vac%tau)
            allocate (vac%qr(nc, ns), vac%tau(ns))
            !$omp parallel do default(shared) private(k, g) schedule(static)
            do k = 1, nc
                allocate (g(3, size(vac%ys, 2)))
                call source_gradient(vac, x(:, k), size(vac%ys, 2), g)
                vac%qr(k, :) = reshape(matmul(reshape(matmul(nh(:, k), g), &
                    [vac%nst, vac%nfine]), vac%w), [ns])
                deallocate (g)
            end do
            !$omp end parallel do
            call dgeqrf(nc, ns, vac%qr, nc, vac%tau, lw, -1, info)
            lwork = int(lw(1)); allocate (work(lwork))
            call dgeqrf(nc, ns, vac%qr, nc, vac%tau, work, lwork, info)
            if (info /= 0) return
            deallocate (work)
        end if
        call dormqr('L', 'T', nc, 1, ns, vac%qr, nc, vac%tau, rhs, nc, lw, -1, info)
        lwork = int(lw(1)); allocate (work(lwork))
        call dormqr('L', 'T', nc, 1, ns, vac%qr, nc, vac%tau, rhs, nc, work, lwork, info)
        if (info /= 0) return
        vac%fit_residual = norm2(rhs(ns + 1:nc))/max(tiny(1.0_dp), norm2(sum(be*nh, dim=1)))
        do k = ns, 1, -1
            rhs(k) = (rhs(k) - dot_product(vac%qr(k, k + 1:ns), rhs(k + 1:ns)))/vac%qr(k, k)
        end do
        vac%q = reshape(rhs(1:ns), [vac%nst, vac%nb])
        vac%solves = vac%solves + 1
        status = SF_OK
    end subroutine

    subroutine sf_vacuum_export(vac, dir, status)
        ! dir/sources.txt: the point sources of one period (x, y, z in m,
        ! strength in T m^2) and dir/boundary.txt: |B_t| (T) of the exterior
        ! field on a 64 x 32 grid of Gamma over one period. SF_BAD_INPUT for an
        ! exterior that was never set up (a coarse start that failed).
        type(sf_vacuum_t), intent(inout) :: vac
        character(*), intent(in) :: dir
        integer, intent(out) :: status
        integer, parameter :: nt = 64, np = 32
        real(dp) :: th(nt*np), ph(nt*np), bt(3, nt*np), x(3, nt*np)
        real(dp), allocatable :: strength(:)
        integer :: u, i, j, k
        status = SF_BAD_INPUT
        if (.not. allocated(vac%tc)) return
        do j = 1, np
            do i = 1, nt
                th(i + (j - 1)*nt) = 2*pi*(i - 1)/nt
                ph(i + (j - 1)*nt) = 2*pi*(j - 1)/(np*vac%nfp)
            end do
        end do
        call sf_vacuum_field(vac, th, ph, bt, status, xout=x)
        if (status /= SF_OK) return
        strength = reshape(matmul(vac%q, transpose(vac%w)), [size(vac%ys, 2)])
        open (newunit=u, file=trim(dir)//'/sources.txt', status='replace')
        write (u, '(a)') '# x y z (m) strength (T m^2), one field period'
        do k = 1, size(vac%ys, 2)
            write (u, '(4es18.9)') vac%ys(:, k), strength(k)
        end do
        close (u)
        open (newunit=u, file=trim(dir)//'/boundary.txt', status='replace')
        write (u, '(a)') '# theta phi x y z (m) |B_t| (T), one field period'
        do k = 1, nt*np
            write (u, '(6es18.9)') th(k), ph(k), x(:, k), norm2(bt(:, k))
        end do
        close (u)
    end subroutine

    subroutine sf_vacuum_field(vac, theta, phi, bt, status, xout, normal, refactor)
        ! Tangential exterior field B_t (Cartesian, T) at the points (theta,
        ! phi) of Gamma. xout: the points, normal: outward dA n per
        ! d theta d phi.
        type(sf_vacuum_t), intent(inout) :: vac
        real(dp), intent(in) :: theta(:), phi(:)
        real(dp), intent(out) :: bt(:, :)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: xout(:, :), normal(:, :)
        logical, intent(in), optional :: refactor
        real(dp), allocatable :: x(:, :), be(:, :), g(:, :), strength(:)
        real(dp) :: xt(3), xp(3), nh(3), gu(3)
        integer :: k, ns
        integer(int64) :: t0, t1, rate
        logical :: again
        call system_clock(t0, rate)
        again = .true.
        if (present(refactor)) again = refactor
        call fit(vac, again, status)
        if (status /= SF_OK) return
        ns = size(vac%ys, 2)
        strength = reshape(matmul(vac%q, transpose(vac%w)), [ns])
        allocate (x(3, size(theta)), be(3, size(theta)))
        do k = 1, size(theta)
            call surface_point(vac, theta(k), phi(k), x(:, k), xt, xp)
            if (present(normal)) normal(:, k) = cross(xp, xt)
        end do
        call external_total(vac, x, be, status)
        if (status /= 0) return
        !$omp parallel do default(shared) private(k, g, gu, nh, xt, xp) schedule(static)
        do k = 1, size(theta)
            allocate (g(3, ns))
            call surface_point(vac, theta(k), phi(k), nh, xt, xp)
            nh = cross(xp, xt); nh = nh/norm2(nh)
            call source_gradient(vac, x(:, k), ns, g)
            gu = matmul(g, strength) + be(:, k)
            bt(:, k) = gu - dot_product(gu, nh)*nh
            deallocate (g)
        end do
        !$omp end parallel do
        if (present(xout)) xout = x
        call system_clock(t1)
        vac%field_seconds = vac%field_seconds + real(t1 - t0, dp)/rate
        status = SF_OK
    end subroutine

    subroutine force_vector(vac, map, fvec, refactor, status)
        ! F_c = int |B_t|^2/2 (dX/dc . n) dA for the R (1:nmode) and Z
        ! (nmode+1:2 nmode) coefficients of the boundary, on the quadrature
        ! grid of map.
        type(sf_vacuum_t), intent(inout) :: vac
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: fvec(:)
        logical, intent(in) :: refactor
        integer, intent(out) :: status
        real(dp), allocatable :: th(:), ph(:), bt(:, :), nrm(:, :), half(:)
        real(dp) :: a, nr
        integer :: i, j, k, idx, npt
        if (vac%nystrom) then
            call nystrom_force_vector(vac, map, fvec, status)
            return
        end if
        npt = map%ntheta*map%nphi
        allocate (th(npt), ph(npt), bt(3, npt), nrm(3, npt), half(npt))
        do j = 1, map%nphi
            do i = 1, map%ntheta
                idx = i + (j - 1)*map%ntheta
                th(idx) = map%theta(i); ph(idx) = map%phi(j)
            end do
        end do
        call sf_vacuum_field(vac, th, ph, bt, status, normal=nrm, refactor=refactor)
        if (status /= SF_OK) return
        half = 0.5_dp*sum(bt**2, dim=1)*4*pi**2/npt
        fvec = 0
        do idx = 1, npt
            nr = nrm(1, idx)*cos(ph(idx)) + nrm(2, idx)*sin(ph(idx))
            do k = 1, map%nmode
                a = sf_map_angle(map, k, th(idx), ph(idx))
                fvec(k) = fvec(k) + half(idx)*cos(a)*nr
                fvec(map%nmode + k) = fvec(map%nmode + k) + half(idx)*sin(a)*nrm(3, idx)
            end do
        end do
        if (.not. all(ieee_is_finite(fvec))) status = SF_BAD_INPUT
    end subroutine

    subroutine nystrom_force_vector(vac, map, fvec, status)
        ! force_vector with B_t from the boundary integral equation on a
        ! uniform grid of Gamma, theta_i = 2 pi (i - 1)/nt, phi_j = 2 pi
        ! (j - 1)/(np nfp): B_t = B_e,t + grad_s u, du/dn = -B_e . n.
        type(sf_vacuum_t), intent(inout) :: vac
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: fvec(:)
        integer, intent(out) :: status
        type(toroidal_nystrom_t) :: op
        real(dp), allocatable :: x(:, :), nrm(:, :), be(:, :), g(:), u(:), gs(:, :), bt(:, :)
        real(dp), allocatable :: th(:), ph(:)
        real(dp) :: xt(3), xp(3), nh(3), a, nr, half
        integer :: nt, np, npt, i, j, k, idx, st
        integer(int64) :: t0, t1, rate
        if (all(map%n == 0)) then
            call axisymmetric_force_vector(vac, map, fvec, status)
            return
        end if
        call system_clock(t0, rate)
        status = SF_BAD_INPUT
        call nystrom_grid(vac, map, nt, np)
        npt = nt*np
        allocate (x(3, npt), nrm(3, npt), be(3, npt), g(npt), u(npt), gs(3, npt), bt(3, npt))
        allocate (th(npt), ph(npt))
        do j = 1, np
            do i = 1, nt
                idx = i + (j - 1)*nt
                th(idx) = 2*pi*(i - 1)/nt; ph(idx) = 2*pi*(j - 1)/(np*vac%nfp)
                call surface_point(vac, th(idx), ph(idx), x(:, idx), xt, xp)
                nrm(:, idx) = cross(xp, xt)
            end do
        end do
        call toroidal_nystrom_build(op, x, nt, np, vac%nfp, st)
        if (st /= TNYS_OK) return
        call external_total(vac, x, be, st)
        if (st /= 0) return
        do idx = 1, npt
            nh = nrm(:, idx)/norm2(nrm(:, idx))
            g(idx) = -dot_product(be(:, idx), nh)
            bt(:, idx) = be(:, idx) + g(idx)*nh
        end do
        call toroidal_nystrom_exterior_neumann(op, g, u, st)
        if (st /= TNYS_OK) return
        call toroidal_nystrom_surface_gradient(op, u, gs, st)
        if (st /= TNYS_OK) return
        bt = bt + gs
        fvec = 0
        do idx = 1, npt
            half = 0.5_dp*sum(bt(:, idx)**2)*4*pi**2/npt
            nr = nrm(1, idx)*cos(ph(idx)) + nrm(2, idx)*sin(ph(idx))
            do k = 1, map%nmode
                a = sf_map_angle(map, k, th(idx), ph(idx))
                fvec(k) = fvec(k) + half*cos(a)*nr
                fvec(map%nmode + k) = fvec(map%nmode + k) + half*sin(a)*nrm(3, idx)
            end do
        end do
        vac%op_last = op; vac%op_rc = vac%rc; vac%op_zs = vac%zs
        vac%solves = vac%solves + 1
        call system_clock(t1)
        vac%field_seconds = vac%field_seconds + real(t1 - t0, dp)/rate
        status = SF_OK
        if (.not. all(ieee_is_finite(fvec))) status = SF_BAD_INPUT
    end subroutine

    subroutine axisymmetric_force_vector(vac, map, fvec, status)
        ! nystrom_force_vector of an axisymmetric boundary on the meridional
        ! curve at phi = 0: the n = 0 reduction of the boundary integral
        ! equation (FortFEM toroidal_mode_nystrom), spectral in theta.
        type(sf_vacuum_t), intent(inout) :: vac
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: fvec(:)
        integer, intent(out) :: status
        type(toroidal_mode_nystrom_t) :: op
        real(dp), allocatable :: x(:, :), xt(:, :), xp(:, :), be(:, :), rz(:, :), g(:), u(:)
        real(dp), allocatable :: gr(:, :), th(:)
        real(dp) :: bt(3), nh(3), nrm(3), half
        integer :: nt, i, k, st
        integer(int64) :: t0, t1, rate
        call system_clock(t0, rate)
        status = SF_BAD_INPUT
        nt = axisymmetric_points(vac, map)
        allocate (x(3, nt), xt(3, nt), xp(3, nt), be(3, nt), rz(2, nt), g(nt), u(nt))
        allocate (gr(2, nt), th(nt))
        do i = 1, nt
            th(i) = 2*pi*(i - 1)/nt
            call surface_point(vac, th(i), 0.0_dp, x(:, i), xt(:, i), xp(:, i))
            rz(:, i) = [x(1, i), x(3, i)]
        end do
        call toroidal_mode_nystrom_build(op, rz, 0, st)
        if (st /= TMNYS_OK) return
        call external_total(vac, x, be, st)
        if (st /= 0) return
        ! at phi = 0 the cylindrical (R, Z) components are (x, z)
        do i = 1, nt
            g(i) = -(be(1, i)*op%normal(1, i) + be(3, i)*op%normal(2, i))
        end do
        call toroidal_mode_nystrom_exterior_neumann(op, g, u, st)
        if (st /= TMNYS_OK) return
        call toroidal_mode_nystrom_surface_gradient(op, u, gr, st)
        if (st /= TMNYS_OK) return
        fvec = 0
        do i = 1, nt
            nh = [op%normal(1, i), 0.0_dp, op%normal(2, i)]
            bt = be(:, i) + g(i)*nh + [gr(1, i), 0.0_dp, gr(2, i)]
            nrm = cross(xp(:, i), xt(:, i))
            half = 0.5_dp*sum(bt**2)*4*pi**2/nt
            do k = 1, map%nmode
                fvec(k) = fvec(k) + half*cos(sf_map_angle(map, k, th(i), 0.0_dp))*nrm(1)
                fvec(map%nmode + k) = fvec(map%nmode + k) + half*sin(sf_map_angle(map, k, th(i), 0.0_dp))*nrm(3)
            end do
        end do
        vac%solves = vac%solves + 1
        call system_clock(t1)
        vac%field_seconds = vac%field_seconds + real(t1 - t0, dp)/rate
        status = SF_OK
        if (.not. all(ieee_is_finite(fvec))) status = SF_BAD_INPUT
    end subroutine

    integer function axisymmetric_points(vac, map) result(nt)
        ! the log-split product rule converges spectrally: 4 points per
        ! boundary harmonic of the force integrand
        type(sf_vacuum_t), intent(in) :: vac
        type(sf_map_t), intent(in) :: map
        nt = 2*max(32, 2*map%ntheta)
        if (vac%nystrom_grid(1) > 0) nt = 2*((vac%nystrom_grid(1) + 1)/2)
    end function

    subroutine axisymmetric_stiffness(vac, map, h, status)
        ! h(:, c) = dF/dc of axisymmetric_force_vector, exact: with the shape
        ! derivatives of the assembled S and K (FortFEM
        ! toroidal_mode_nystrom_shape_derivatives) and A = 1/2 - K,
        !   A du = dK u - dS g - S dg,
        ! then the meridional gradient u_theta t/|t|^2 and the force integrand
        ! change as in nystrom_stiffness; the circulation is held.
        type(sf_vacuum_t), intent(inout) :: vac
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: h(:, :)
        integer, intent(out) :: status
        type(toroidal_mode_nystrom_t) :: op
        real(dp), allocatable :: x(:, :), xt(:, :), xp(:, :), be(:, :), je(:, :, :), rz(:, :)
        real(dp), allocatable :: g(:), u(:), th(:), d(:, :), ut(:), jk(:, :, :), js(:, :, :)
        real(dp), allocatable :: dxm(:, :), dgm(:, :), rhs(:, :), du(:, :), dut(:, :)
        real(dp), allocatable :: tc(:, :), ts(:, :), pr(:, :), pz(:, :), cosm(:), sinm(:)
        real(dp) :: nh(3), dnh(3), nrm(3), dnrm(3), dx(3), dxt(3), dxp(3), dbe(3), bt(3), dbt(3)
        real(dp) :: t(2), dt(2), l2, gr(2), dgr(2), half, dhalf, w, ca, sa
        integer :: nt, i, k, col, ncol, st, mm, nm
        logical :: is_r
        status = SF_BAD_INPUT
        nm = map%nmode; ncol = 2*nm
        nt = axisymmetric_points(vac, map)
        allocate (x(3, nt), xt(3, nt), xp(3, nt), rz(2, nt), g(nt), u(nt), th(nt))
        do i = 1, nt
            th(i) = 2*pi*(i - 1)/nt
            call surface_point(vac, th(i), 0.0_dp, x(:, i), xt(:, i), xp(:, i))
            rz(:, i) = [x(1, i), x(3, i)]
        end do
        call toroidal_mode_nystrom_build(op, rz, 0, st)
        if (st /= TMNYS_OK) return
        call external_jacobian(vac, x, be, je, st)
        if (st /= 0) return
        do i = 1, nt
            g(i) = -(be(1, i)*op%normal(1, i) + be(3, i)*op%normal(2, i))
        end do
        call toroidal_mode_nystrom_exterior_neumann(op, g, u, st)
        if (st /= TMNYS_OK) return
        d = toroidal_nystrom_periodic_derivative(nt)
        ut = matmul(d, u)
        allocate (jk(nt, 2, nt), js(nt, 2, nt))
        call toroidal_mode_nystrom_shape_derivatives(op, TMNYS_DOUBLE_LAYER, u, u, &
            jac_right=jk, status=st)
        if (st /= TMNYS_OK) return
        call toroidal_mode_nystrom_shape_derivatives(op, TMNYS_SINGLE_LAYER, g, g, &
            jac_right=js, status=st)
        if (st /= TMNYS_OK) return
        allocate (dxm(2*nt, ncol), dgm(nt, ncol))
        do col = 1, ncol
            do i = 1, nt
                call motion(col, i)
                dxm(2*i - 1, col) = dx(1); dxm(2*i, col) = dx(3)
                dgm(i, col) = -(dbe(1)*nh(1) + dbe(3)*nh(3) + be(1, i)*dnh(1) + be(3, i)*dnh(3))
            end do
        end do
        rhs = matmul(reshape(jk - js, [nt, 2*nt]), dxm) - matmul(op%single, dgm)
        allocate (du(nt, ncol))
        call toroidal_mode_nystrom_solve(op, rhs, du, st)
        if (st /= TMNYS_OK) return
        dut = matmul(d, du)
        w = 4*pi**2/nt
        allocate (tc(nt, nm), ts(nt, nm), pr(nt, ncol), pz(nt, ncol))
        do i = 1, nt
            do k = 1, nm
                tc(i, k) = cos(sf_map_angle(map, k, th(i), 0.0_dp))
                ts(i, k) = sin(sf_map_angle(map, k, th(i), 0.0_dp))
            end do
        end do
        do col = 1, ncol
            do i = 1, nt
                call motion(col, i)
                l2 = sum(t**2)
                gr = ut(i)*t/l2
                dgr = dut(i, col)*t/l2 + ut(i)*(dt/l2 - 2*t*dot_product(t, dt)/l2**2)
                bt = be(:, i) + g(i)*nh + [gr(1), 0.0_dp, gr(2)]
                dbt = dbe + dgm(i, col)*nh + g(i)*dnh + [dgr(1), 0.0_dp, dgr(2)]
                nrm = cross(xp(:, i), xt(:, i))
                dnrm = cross(dxp, xt(:, i)) + cross(xp(:, i), dxt)
                half = 0.5_dp*sum(bt**2)*w; dhalf = dot_product(bt, dbt)*w
                pr(i, col) = dhalf*nrm(1) + half*dnrm(1)
                pz(i, col) = dhalf*nrm(3) + half*dnrm(3)
            end do
        end do
        h(1:nm, :) = matmul(transpose(tc), pr); h(nm + 1:, :) = matmul(transpose(ts), pz)
        vac%solves = vac%solves + 1
        if (.not. all(ieee_is_finite(h))) return
        status = SF_OK
    contains
        subroutine motion(c, ii)
            ! boundary motion of coefficient c at point ii (phi = 0, n = 0):
            ! dX, dX/dtheta, dX/dphi, the unit normal and the coil field
            integer, intent(in) :: c, ii
            real(dp) :: l
            k = mod(c - 1, nm) + 1; is_r = c <= nm; mm = map%m(k)
            ca = cos(sf_map_angle(map, k, th(ii), 0.0_dp)); sa = sin(sf_map_angle(map, k, th(ii), 0.0_dp))
            if (is_r) then
                dx = [ca, 0.0_dp, 0.0_dp]; dxt = [-mm*sa, 0.0_dp, 0.0_dp]; dxp = [0.0_dp, ca, 0.0_dp]
            else
                dx = [0.0_dp, 0.0_dp, sa]; dxt = [0.0_dp, 0.0_dp, mm*ca]; dxp = 0
            end if
            t = op%tangent(:, ii); dt = [dxt(1), dxt(3)]
            l = norm2(t)
            nh = [op%normal(1, ii), 0.0_dp, op%normal(2, ii)]
            dnh = op%orientation*[dt(2), 0.0_dp, -dt(1)]/l - nh*dot_product(t, dt)/l**2
            dbe = matmul(je(:, :, ii), dx)
        end subroutine
    end subroutine

    subroutine nystrom_grid(vac, map, nt, np)
        ! the grid of the boundary-integral force: about equal spacing in
        ! theta and phi, np nfp = nt R0/a, and 2 mpol + 8 points in theta,
        ! Nyquist of the boundary modes with a margin: on the CTH-like deck at
        ! 43 kA and map mpol 16, 40 x 30 moves the boundary by 0.16 mm against
        ! 65 x 49 at 0.44 of the time. At least 40: on the manufactured
        ! ellipse near the (5,1) resonance (map 10 x 8) 28 points moved the
        ! boundary by 14 um against 40 to 64.
        type(sf_vacuum_t), intent(in) :: vac
        type(sf_map_t), intent(in) :: map
        integer, intent(out) :: nt, np
        real(dp) :: minor
        minor = sqrt(sum(merge(vac%rc**2 + vac%zs**2, 0.0_dp, vac%m == 1))/2)
        nt = max(40, 2*map%mpol + 8)
        np = max(map%nphi, ceiling(nt*vac%rc(1)/(minor*map%nfp)))
        if (all(vac%grid_run > 0)) then
            nt = vac%grid_run(1); np = vac%grid_run(2)
        end if
        if (vac%nystrom_grid(1) > 0) nt = vac%nystrom_grid(1)
        if (vac%nystrom_grid(2) > 0) np = vac%nystrom_grid(2)
    end subroutine

    subroutine nystrom_stiffness(vac, map, h, status)
        ! h(:, c) = dF/dc of nystrom_force_vector, exact: along the boundary
        ! displacement dX = dX/dc the area normal, the coil field (its
        ! Jacobian), the Neumann data g = -B_e . n, the potential u from
        !   du = (1/2 - K)^-1 (dK u - dS g - S dg)
        ! (shape derivative of the discrete operators), its surface gradient
        ! and the force integrand change; the circulation is held.
        type(sf_vacuum_t), intent(inout) :: vac
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: h(:, :)
        integer, intent(out) :: status
        type(toroidal_nystrom_t) :: op
        real(dp), allocatable :: x(:, :), xt(:, :), xp(:, :), nrm(:, :), nh(:, :), be(:, :)
        real(dp), allocatable :: je(:, :, :), g(:), u(:), gs(:, :), bt(:, :), th(:), ph(:)
        real(dp), allocatable :: dx(:, :, :), dg(:, :), da(:, :, :), du(:, :), dgs(:, :, :)
        real(dp), allocatable :: sv(:, :), kw(:, :), dhalf(:), dnrm(:, :, :), half(:)
        real(dp), allocatable :: tc(:, :), ts(:, :), pr(:, :), pz(:, :), nrr(:), hr(:, :), hz(:, :)
        real(dp) :: dxt(3), dxp(3), dnh(3), dbe(3), ca, sa, cp, sp, w, ar, dnr, ln
        integer :: nt, np, npt, i, j, k, idx, st, col, mm, nn, row, ncol
        logical :: is_r
        status = SF_BAD_INPUT
        call nystrom_grid(vac, map, nt, np)
        npt = nt*np
        allocate (x(3, npt), xt(3, npt), xp(3, npt), nrm(3, npt), nh(3, npt), g(npt))
        allocate (u(npt), gs(3, npt), bt(3, npt), th(npt), ph(npt), half(npt))
        do j = 1, np
            do i = 1, nt
                idx = i + (j - 1)*nt
                th(idx) = 2*pi*(i - 1)/nt; ph(idx) = 2*pi*(j - 1)/(np*vac%nfp)
                call surface_point(vac, th(idx), ph(idx), x(:, idx), xt(:, idx), xp(:, idx))
                nrm(:, idx) = cross(xp(:, idx), xt(:, idx))
                nh(:, idx) = nrm(:, idx)/norm2(nrm(:, idx))
            end do
        end do
        if (allocated(vac%op_rc)) then
            if (all(vac%op_rc == vac%rc) .and. all(vac%op_zs == vac%zs) .and. &
                vac%op_last%n1 == npt) then
                op = vac%op_last
            else
                call toroidal_nystrom_build(op, x, nt, np, vac%nfp, st)
                if (st /= TNYS_OK) return
            end if
        else
            call toroidal_nystrom_build(op, x, nt, np, vac%nfp, st)
            if (st /= TNYS_OK) return
        end if
        call external_jacobian(vac, x, be, je, st)
        if (st /= 0) return
        g = -sum(be*nh, dim=1)
        call toroidal_nystrom_exterior_neumann(op, g, u, st)
        if (st /= TNYS_OK) return
        call toroidal_nystrom_surface_gradient(op, u, gs, st)
        if (st /= TNYS_OK) return
        do idx = 1, npt
            bt(:, idx) = be(:, idx) + g(idx)*nh(:, idx) + gs(:, idx)
        end do
        w = 4*pi**2/npt
        half = 0.5_dp*sum(bt**2, dim=1)*w
        ncol = 2*map%nmode
        allocate (dx(3, npt, ncol), dg(npt, ncol), da(3, npt, ncol), dnrm(3, npt, ncol))
        allocate (du(npt, ncol), sv(npt, ncol), kw(npt, ncol), dgs(3, npt, ncol), dhalf(npt))
        do col = 1, ncol
            k = mod(col - 1, map%nmode) + 1; is_r = col <= map%nmode
            mm = map%m(k); nn = map%n(k)
            do idx = 1, npt
                ar = sf_map_angle(map, k, th(idx), ph(idx))
                ca = cos(ar); sa = sin(ar); cp = cos(ph(idx)); sp = sin(ph(idx))
                if (is_r) then
                    dx(:, idx, col) = ca*[cp, sp, 0.0_dp]
                    dxt = -mm*sa*[cp, sp, 0.0_dp]
                    dxp = nn*map%nfp*sa*[cp, sp, 0.0_dp] + ca*[-sp, cp, 0.0_dp]
                else
                    dx(:, idx, col) = [0.0_dp, 0.0_dp, sa]
                    dxt = [0.0_dp, 0.0_dp, mm*ca]
                    dxp = [0.0_dp, 0.0_dp, -nn*map%nfp*ca]
                end if
                dnrm(:, idx, col) = cross(dxp, xt(:, idx)) + cross(xp(:, idx), dxt)
                ln = norm2(nrm(:, idx))
                dnh = (dnrm(:, idx, col) - &
                       nh(:, idx)*dot_product(nh(:, idx), dnrm(:, idx, col)))/ln
                dbe = matmul(je(:, :, idx), dx(:, idx, col))
                dg(idx, col) = -dot_product(dbe, nh(:, idx)) - dot_product(be(:, idx), dnh)
                da(:, idx, col) = dbe + dg(idx, col)*nh(:, idx) + g(idx)*dnh
            end do
        end do
        ! all boundary modes at once: one gathered operator derivative and
        ! one multi-column solve
        call toroidal_nystrom_operator_jvp_many(op, dx, g, u, sv, kw, st)
        if (st /= TNYS_OK) return
        kw = kw - sv
        call dgemm('N', 'N', npt, ncol, npt, -1.0_dp, op%single, npt, dg, npt, 1.0_dp, kw, npt)
        call toroidal_nystrom_solve_many(op, kw, du, st)
        if (st /= TNYS_OK) return
        call toroidal_nystrom_surface_gradient_jvp_many(op, u, du, dx, dgs, st)
        if (st /= TNYS_OK) return
        ! h = basis^T (dhalf n + half dn) per field: tabulated mode functions
        ! and one product instead of trigonometric calls per entry
        allocate (tc(npt, map%nmode), ts(npt, map%nmode), pr(npt, ncol), pz(npt, ncol))
        allocate (nrr(npt), hr(map%nmode, ncol), hz(map%nmode, ncol))
        do idx = 1, npt
            nrr(idx) = nrm(1, idx)*cos(ph(idx)) + nrm(2, idx)*sin(ph(idx))
            do row = 1, map%nmode
                ar = sf_map_angle(map, row, th(idx), ph(idx))
                tc(idx, row) = cos(ar); ts(idx, row) = sin(ar)
            end do
        end do
        do col = 1, ncol
            dhalf = sum(bt*(da(:, :, col) + dgs(:, :, col)), dim=1)*w
            do idx = 1, npt
                cp = cos(ph(idx)); sp = sin(ph(idx))
                dnr = dnrm(1, idx, col)*cp + dnrm(2, idx, col)*sp
                pr(idx, col) = dhalf(idx)*nrr(idx) + half(idx)*dnr
                pz(idx, col) = dhalf(idx)*nrm(3, idx) + half(idx)*dnrm(3, idx, col)
            end do
        end do
        call dgemm('T', 'N', map%nmode, ncol, npt, 1.0_dp, tc, npt, pr, npt, 0.0_dp, hr, &
                   map%nmode)
        call dgemm('T', 'N', map%nmode, ncol, npt, 1.0_dp, ts, npt, pz, npt, 0.0_dp, hz, &
                   map%nmode)
        h(1:map%nmode, :) = hr; h(map%nmode + 1:, :) = hz
        if (.not. all(ieee_is_finite(h))) return
        status = SF_OK
    end subroutine

    subroutine vacuum_points(vac, map, nt, np, ph, tc, ts, y, x)
        ! The uniform nt x np grid of a period (theta fastest): phi, the mode
        ! tables tc, ts (npt, nmode) of cos, sin (sf_map_angle), the local
        ! variables y = (R, R_theta, R_phi, Z, Z_theta, Z_phi) of Gamma and the
        ! Cartesian points x.
        type(sf_vacuum_t), intent(in) :: vac
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: nt, np
        real(dp), allocatable, intent(out) :: ph(:), tc(:, :), ts(:, :), y(:, :), x(:, :)
        real(dp) :: a
        integer :: i, j, k, idx
        allocate (ph(nt*np), tc(nt*np, map%nmode), ts(nt*np, map%nmode), y(6, nt*np), &
            x(3, nt*np))
        do j = 1, np
            do i = 1, nt
                idx = i + (j - 1)*nt
                ph(idx) = 2*pi*(j - 1)/(np*vac%nfp)
                do k = 1, map%nmode
                    a = sf_map_angle(map, k, 2*pi*(i - 1)/nt, ph(idx))
                    tc(idx, k) = cos(a); ts(idx, k) = sin(a)
                end do
            end do
        end do
        y(1, :) = matmul(tc, vac%rc); y(2, :) = -matmul(ts, map%m*vac%rc)
        y(3, :) = matmul(ts, map%n*vac%nfp*vac%rc)
        y(4, :) = matmul(ts, vac%zs); y(5, :) = matmul(tc, map%m*vac%zs)
        y(6, :) = -matmul(tc, map%n*vac%nfp*vac%zs)
        x(1, :) = y(1, :)*cos(ph); x(2, :) = y(1, :)*sin(ph); x(3, :) = y(4, :)
    end subroutine

    subroutine point_columns(map, nfp, tc, ts, gy, d)
        ! d(p, c) = sum_a gy(a, p) dy_a(p)/dc_c over the R (c <= nmode) and Z
        ! coefficients c, y the local variables of vacuum_points
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: nfp
        real(dp), intent(in) :: tc(:, :), ts(:, :), gy(:, :)
        real(dp), intent(out) :: d(:, :)
        integer :: k, nm
        nm = map%nmode
        do k = 1, nm
            d(:, k) = gy(1, :)*tc(:, k) + (-map%m(k)*gy(2, :) + map%n(k)*nfp*gy(3, :))*ts(:, k)
            d(:, nm + k) = gy(4, :)*ts(:, k) + (map%m(k)*gy(5, :) - map%n(k)*nfp*gy(6, :))*tc(:, k)
        end do
    end subroutine

    subroutine point_gradient(map, nfp, tc, ts, gy, gradient)
        ! gradient(c) = sum_p sum_a gy(a, p) dy_a(p)/dc_c (point_columns summed)
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: nfp
        real(dp), intent(in) :: tc(:, :), ts(:, :), gy(:, :)
        real(dp), intent(out) :: gradient(:)
        integer :: nm
        nm = map%nmode
        gradient(1:nm) = matmul(gy(1, :), tc) + map%m*matmul(-gy(2, :), ts) &
            + map%n*nfp*matmul(gy(3, :), ts)
        gradient(nm + 1:2*nm) = matmul(gy(4, :), ts) + map%m*matmul(gy(5, :), tc) &
            - map%n*nfp*matmul(gy(6, :), tc)
    end subroutine

    subroutine point_hessian(map, nfp, tc, ts, hy, h)
        ! h(c, e) += sum_p sum_ab hy_ab(p) dy_a(p)/dc_c dy_b(p)/dc_e, hy(k, p)
        ! the upper triangle (k = b (b - 1)/2 + a, a <= b) of the point
        ! Hessians in y: per family (R, Z) one product over the stacked points
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: nfp
        real(dp), intent(in) :: tc(:, :), ts(:, :), hy(:, :)
        real(dp), intent(inout) :: h(:, :)
        real(dp), allocatable :: tr(:, :, :), tz(:, :, :), wr(:, :, :), wz(:, :, :), hf(:, :, :)
        real(dp), allocatable :: hr(:, :), hz(:, :)
        integer :: npt, nm, ncol, a, b, k, c
        npt = size(hy, 2); nm = map%nmode; ncol = 2*nm
        allocate (hf(6, 6, npt))
        do b = 1, 6
            do a = 1, b
                hf(a, b, :) = hy(b*(b - 1)/2 + a, :); hf(b, a, :) = hf(a, b, :)
            end do
        end do
        ! dy_a/dc for the R (tr) and Z (tz) coefficients, a within the family
        allocate (tr(npt, 3, nm), tz(npt, 3, nm), wr(npt, 3, ncol), wz(npt, 3, ncol))
        do k = 1, nm
            tr(:, 1, k) = tc(:, k); tr(:, 2, k) = -map%m(k)*ts(:, k)
            tr(:, 3, k) = map%n(k)*nfp*ts(:, k)
            tz(:, 1, k) = ts(:, k); tz(:, 2, k) = map%m(k)*tc(:, k)
            tz(:, 3, k) = -map%n(k)*nfp*tc(:, k)
        end do
        !$omp parallel do default(shared) private(c, k, a) schedule(static)
        do c = 1, ncol
            k = mod(c - 1, nm) + 1
            do a = 1, 3
                if (c <= nm) then
                    wr(:, a, c) = hf(a, 1, :)*tr(:, 1, k) + hf(a, 2, :)*tr(:, 2, k) &
                        + hf(a, 3, :)*tr(:, 3, k)
                    wz(:, a, c) = hf(3 + a, 1, :)*tr(:, 1, k) + hf(3 + a, 2, :)*tr(:, 2, k) &
                        + hf(3 + a, 3, :)*tr(:, 3, k)
                else
                    wr(:, a, c) = hf(a, 4, :)*tz(:, 1, k) + hf(a, 5, :)*tz(:, 2, k) &
                        + hf(a, 6, :)*tz(:, 3, k)
                    wz(:, a, c) = hf(3 + a, 4, :)*tz(:, 1, k) + hf(3 + a, 5, :)*tz(:, 2, k) &
                        + hf(3 + a, 6, :)*tz(:, 3, k)
                end if
            end do
        end do
        !$omp end parallel do
        allocate (hr(nm, ncol), hz(nm, ncol))
        call dgemm('T', 'N', nm, ncol, 3*npt, 1.0_dp, tr, 3*npt, wr, 3*npt, 0.0_dp, hr, nm)
        call dgemm('T', 'N', nm, ncol, 3*npt, 1.0_dp, tz, 3*npt, wz, 3*npt, 0.0_dp, hz, nm)
        h(1:nm, :) = h(1:nm, :) + hr; h(nm + 1:, :) = h(nm + 1:, :) + hz
    end subroutine

    pure subroutine point_jet(y, ph, b, j, g, gg, gy, ggy, h, al, sg, hp)
        ! g = -B_e . n and G = g |N| at a grid point and their gradients in
        ! y; with h (field Hessian) the Hessian hp of al G - sg g
        real(dp), intent(in) :: y(6), ph, b(3), j(3, 3)
        real(dp), intent(out) :: g, gg, gy(6), ggy(6)
        real(dp), intent(in), optional :: h(3, 3, 3), al, sg
        real(dp), intent(out), optional :: hp(21)
        real(dp) :: c, s
        c = cos(ph); s = sin(ph)
        if (.not. present(hp)) then
            call sfv_point_jet1(y(1), y(2), y(3), y(4), y(5), y(6), c, s, b(1), b(2), b(3), &
                j(1, 1), j(1, 2), j(1, 3), j(2, 1), j(2, 2), j(2, 3), j(3, 1), j(3, 2), &
                j(3, 3), g, gg, gy(1), gy(2), gy(3), gy(4), gy(5), gy(6), ggy(1), ggy(2), &
                ggy(3), ggy(4), ggy(5), ggy(6))
            return
        end if
        call sfv_point_jet2(y(1), y(2), y(3), y(4), y(5), y(6), c, s, b(1), b(2), b(3), &
            j(1, 1), j(1, 2), j(1, 3), j(2, 1), j(2, 2), j(2, 3), j(3, 1), j(3, 2), j(3, 3), &
            h(1, 1, 1), h(1, 1, 2), h(1, 1, 3), h(1, 2, 2), h(1, 2, 3), h(1, 3, 3), &
            h(2, 1, 1), h(2, 1, 2), h(2, 1, 3), h(2, 2, 2), h(2, 2, 3), h(2, 3, 3), &
            h(3, 1, 1), h(3, 1, 2), h(3, 1, 3), h(3, 2, 2), h(3, 2, 3), h(3, 3, 3), al, sg, &
            g, gg, gy(1), gy(2), gy(3), gy(4), gy(5), gy(6), ggy(1), ggy(2), ggy(3), &
            ggy(4), ggy(5), ggy(6), hp(1), hp(2), hp(3), hp(4), hp(5), hp(6), hp(7), &
            hp(8), hp(9), hp(10), hp(11), hp(12), hp(13), hp(14), hp(15), hp(16), hp(17), &
            hp(18), hp(19), hp(20), hp(21))
    end subroutine

    subroutine swept_volume(vac, map, y, ph, tc, ts, vol, status, gy, hy)
        ! V up to a constant: 1/2 int |B_e|^2 dV over the shell between the
        ! fixed inner surface P = A + (Gamma_0 - A)/2 of the last rebase and
        ! Gamma, X = P + s (Gamma - P), with cylindrical Jacobian R (R_s Z_theta
        ! - R_theta Z_s) on 16 Gauss points in s and the grid of vacuum_points;
        ! gy(6, npt) its gradient and hy(21, npt) its Hessian in the local
        ! variables y of each grid point (generated leaves). The filament lies
        ! inside P, so the integrand is smooth and the part inside P, a
        ! constant, is never formed. P is fixed, so X and the Jacobian move
        ! only with Gamma.
        type(sf_vacuum_t), intent(in) :: vac
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: y(:, :), ph(:), tc(:, :), ts(:, :)
        real(dp), intent(out) :: vol
        integer, intent(out) :: status
        real(dp), intent(out), optional :: gy(:, :), hy(:, :)
        integer, parameter :: ns = shell_nodes, vm(4) = sweep_vars
        real(dp) :: sx(ns), sw(ns), s, orient, wa, f, df(4), hf(10), c, sn
        real(dp), allocatable :: xq(:, :), be(:, :), je(:, :, :), he(:, :, :, :), pin(:, :)
        integer :: q, k, idx, npt, st, a, b, i, l
        logical :: second
        status = SF_BAD_INPUT
        npt = size(y, 2)
        second = present(hy)
        call shell_points(vac, map, y, ph, tc, ts, sx, sw, pin, xq, orient, st)
        if (st /= SF_OK) return
        if (second) then
            call external_jacobian(vac, xq, be, je, st, he)
        else
            call external_jacobian(vac, xq, be, je, st)
        end if
        if (st /= 0) return
        wa = 4*pi**2/npt
        if (present(gy)) gy = 0
        if (second) hy = 0
        vol = 0
        !$omp parallel do default(shared) schedule(static) reduction(+: vol) &
        !$omp private(idx, q, k, s, f, df, hf, c, sn, a, b, i, l)
        do idx = 1, npt
            c = cos(ph(idx)); sn = sin(ph(idx))
            do q = 1, ns
                k = q + (idx - 1)*ns
                s = sx(q)
                if (second) then
                    call sweep_jet(y(vm, idx), s, pin(:, idx), c, sn, orient, be(:, k), &
                        je(:, :, k), f, df, he(:, :, :, k), hf)
                else
                    call sweep_jet(y(vm, idx), s, pin(:, idx), c, sn, orient, be(:, k), &
                        je(:, :, k), f, df)
                end if
                vol = vol + sw(q)*wa*f
                if (present(gy)) gy(vm, idx) = gy(vm, idx) + sw(q)*wa*df
                if (.not. second) cycle
                do l = 1, 4
                    do i = 1, l
                        a = min(vm(i), vm(l)); b = max(vm(i), vm(l))
                        hy(b*(b - 1)/2 + a, idx) = hy(b*(b - 1)/2 + a, idx) &
                            + sw(q)*wa*hf(l*(l - 1)/2 + i)
                    end do
                end do
            end do
        end do
        !$omp end parallel do
        status = SF_OK
        if (.not. ieee_is_finite(vol)) status = SF_BAD_INPUT
    end subroutine

    subroutine shell_points(vac, map, y, ph, tc, ts, sx, sw, pin, xq, orient, status)
        ! The Gauss nodes sx, weights sw and points xq (nodes fastest) of the shell of
        ! swept_volume, pin its inner surface (R, Z, R_theta, Z_theta).
        type(sf_vacuum_t), intent(in) :: vac
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: y(:, :), ph(:), tc(:, :), ts(:, :)
        real(dp), intent(out) :: sx(shell_nodes), sw(shell_nodes), orient
        real(dp), allocatable, intent(out) :: pin(:, :), xq(:, :)
        integer, intent(out) :: status
        real(dp) :: ra, za, rap, zap
        integer :: idx, q, npt
        status = SF_BAD_INPUT
        npt = size(y, 2)
        call gauss_legendre(shell_nodes, sx, sw)
        sx = 0.5_dp*(sx + 1); sw = 0.5_dp*sw
        ! P and P_theta: half way from the centre curve to Gamma_0
        allocate (pin(4, npt), xq(3, shell_nodes*npt))
        pin(1, :) = 0.5_dp*matmul(tc, vac%inner_rc); pin(2, :) = 0.5_dp*matmul(ts, vac%inner_zs)
        pin(3, :) = -0.5_dp*matmul(ts, map%m*vac%inner_rc)
        pin(4, :) = 0.5_dp*matmul(tc, map%m*vac%inner_zs)
        do idx = 1, npt
            call centre_at(vac, ph(idx), ra, za, rap, zap)
            pin(1:2, idx) = pin(1:2, idx) + 0.5_dp*[ra, za]
            ! Gamma beyond P on the ray from the centre curve through P, so
            ! that the shell keeps clear of the filament
            if ((y(1, idx) - ra)*(pin(1, idx) - ra) + (y(4, idx) - za)*(pin(2, idx) - za) &
                <= (pin(1, idx) - ra)**2 + (pin(2, idx) - za)**2) return
            do q = 1, shell_nodes
                xq(:, q + (idx - 1)*shell_nodes) = [(pin(1, idx) + sx(q)*(y(1, idx) &
                    - pin(1, idx)))*[cos(ph(idx)), sin(ph(idx))], &
                    pin(2, idx) + sx(q)*(y(4, idx) - pin(2, idx))]
            end do
        end do
        orient = sign(1.0_dp, sum((y(1, :) - pin(1, :))*y(5, :) - y(2, :)*(y(4, :) - pin(2, :))))
        status = SF_OK
    end subroutine shell_points

    pure subroutine sweep_jet(v, s, inner, c, sn, orient, b, j, f, df, h, hf)
        ! integrand of swept_volume at a Gauss point, its gradient in v = (rg,
        ! zg, rgt, zgt) and with h (field Hessian) its Hessian; inner = (R, Z,
        ! R_theta, Z_theta) of P
        real(dp), intent(in) :: v(4), s, inner(4), c, sn, orient, b(3), j(3, 3)
        real(dp), intent(out) :: f, df(4)
        real(dp), intent(in), optional :: h(3, 3, 3)
        real(dp), intent(out), optional :: hf(10)
        if (.not. present(hf)) then
            call sfv_sweep_jet1(v(1), v(2), v(3), v(4), s, inner(1), inner(2), inner(3), &
                inner(4), c, sn, orient, b(1), b(2), b(3), j(1, 1), j(1, 2), j(1, 3), &
                j(2, 1), j(2, 2), j(2, 3), j(3, 1), j(3, 2), j(3, 3), f, df(1), df(2), &
                df(3), df(4))
            return
        end if
        call sfv_sweep_jet2(v(1), v(2), v(3), v(4), s, inner(1), inner(2), inner(3), &
            inner(4), c, sn, orient, b(1), b(2), b(3), j(1, 1), j(1, 2), j(1, 3), j(2, 1), &
            j(2, 2), j(2, 3), j(3, 1), j(3, 2), j(3, 3), h(1, 1, 1), h(1, 1, 2), &
            h(1, 1, 3), h(1, 2, 2), h(1, 2, 3), h(1, 3, 3), h(2, 1, 1), h(2, 1, 2), &
            h(2, 1, 3), h(2, 2, 2), h(2, 2, 3), h(2, 3, 3), h(3, 1, 1), h(3, 1, 2), &
            h(3, 1, 3), h(3, 2, 2), h(3, 2, 3), h(3, 3, 3), f, df(1), df(2), df(3), &
            df(4), hf(1), hf(2), hf(3), hf(4), hf(5), hf(6), hf(7), hf(8), hf(9), hf(10))
    end subroutine

    subroutine fit_centre(vac, axis_points)
        ! least-squares Fourier fit of the filament polyline in cylindrical
        ! coordinates, harmonics n nfp up to a quarter of its points per period
        type(sf_vacuum_t), intent(inout) :: vac
        real(dp), intent(in) :: axis_points(:, :)
        real(dp), allocatable :: ac(:, :), as(:, :), r(:), z(:), ph(:), both(:)
        integer :: k, n, nh, np_
        np_ = size(axis_points, 2)
        nh = max(0, min(16, np_/(4*vac%nfp)))
        allocate (ac(np_, 0:nh), as(np_, nh), r(np_), z(np_), ph(np_))
        do k = 1, np_
            ph(k) = atan2(axis_points(2, k), axis_points(1, k))
            r(k) = hypot(axis_points(1, k), axis_points(2, k)); z(k) = axis_points(3, k)
            do n = 0, nh
                ac(k, n) = cos(n*vac%nfp*ph(k))
                if (n > 0) as(k, n) = sin(n*vac%nfp*ph(k))
            end do
        end do
        if (allocated(vac%ar)) deallocate (vac%ar, vac%az, vac%as, vac%ac)
        allocate (vac%ar(0:nh), vac%az(0:nh), vac%as(0:nh), vac%ac(0:nh))
        vac%ar(:) = 0; vac%az = 0; vac%as = 0; vac%ac = 0
        if (any(vac%phase > 0)) then
            both = lstsq(reshape([ac, as], [np_, 2*nh + 1]), r)
            vac%ar(:) = both(:nh + 1); vac%as(1:) = both(nh + 2:)
            both = lstsq(reshape([ac, as], [np_, 2*nh + 1]), z)
            vac%ac(:) = both(:nh + 1); vac%az(1:) = both(nh + 2:)
        else
            vac%ar(:) = lstsq(ac, r)
            if (nh > 0) vac%az(1:) = lstsq(as, z)
        end if
    contains
        function lstsq(a, b) result(c)
            real(dp), intent(in) :: a(:, :), b(:)
            real(dp) :: c(size(a, 2)), m(size(a, 2), size(a, 2)), rhs(size(a, 2)), f
            integer :: i, j, nn
            m = matmul(transpose(a), a); rhs = matmul(transpose(a), b); nn = size(a, 2)
            do j = 1, nn
                do i = j + 1, nn
                    f = m(i, j)/m(j, j); m(i, :) = m(i, :) - f*m(j, :); rhs(i) = rhs(i) - f*rhs(j)
                end do
            end do
            do i = nn, 1, -1
                c(i) = (rhs(i) - dot_product(m(i, i + 1:), c(i + 1:)))/m(i, i)
            end do
        end function
    end subroutine

    pure subroutine centre_at(vac, phi, r, z, rp, zp)
        ! the centre curve and its phi derivatives
        type(sf_vacuum_t), intent(in) :: vac
        real(dp), intent(in) :: phi
        real(dp), intent(out) :: r, z, rp, zp
        real(dp) :: c, s
        integer :: n
        r = 0; z = 0; rp = 0; zp = 0
        do n = 0, ubound(vac%ar, 1)
            c = cos(n*vac%nfp*phi); s = sin(n*vac%nfp*phi)
            r = r + vac%ar(n)*c + vac%as(n)*s; rp = rp + n*vac%nfp*(vac%as(n)*c - vac%ar(n)*s)
            z = z + vac%az(n)*s + vac%ac(n)*c; zp = zp + n*vac%nfp*(vac%az(n)*c - vac%ac(n)*s)
        end do
    end subroutine

    subroutine sf_vacuum_energy(vac, map, value, status, gradient, hessian)
        ! Vacuum energy at fixed coil currents and circulation, up to a
        ! constant: W_v = 1/2 int_ext |B_e + grad u|^2 = W_inf + E - V with
        !     E = -1/2 oint u B_e . n dA,    V = 1/2 int_plasma |B_e|^2 dV,
        ! u the exterior Neumann potential (du/dn = -B_e . n) of the Nystrom
        ! solve on the uniform grid of Gamma. V is taken over the shell between
        ! a fixed inner surface around the filament and Gamma (swept_volume):
        ! a signed integral, a function of Gamma only, and the true V less a
        ! constant. value = E - V, its exact gradient and Hessian over the boundary
        ! R (1:nmode) and Z (nmode+1:2 nmode) coefficients x. The discrete E =
        ! w/2 sum u G, G = g |N|, g = -B_e . n, with (1/2 - K) u = -S g, has
        ! the Lagrangian
        !     L = w/2 sum u G + v^T (-S g - (1/2 - K) u),
        ! L_u = 0 for the adjoint v, dE/dx = L_x and, as L_uu = 0,
        !     d2E/dx2 = L_xx + L_xu du/dx + (L_xu du/dx)^T,
        !     du/dx = (1/2 - K)^-1 (dK u - dS g - S dg).
        ! The free-boundary functional is W_p - value. Fixed coefficients have
        ! zero gradient and zero Hessian rows and columns.
        type(sf_vacuum_t), intent(inout) :: vac
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: value
        integer, intent(out) :: status
        real(dp), intent(out), optional :: gradient(:), hessian(:, :)
        type(toroidal_nystrom_t) :: op
        real(dp), allocatable :: x(:, :), y(:, :), ph(:), tc(:, :), ts(:, :), be(:, :)
        real(dp), allocatable :: je(:, :, :), he(:, :, :, :), g(:), gg(:), gy(:, :), ggy(:, :)
        real(dp), allocatable :: u(:), v(:, :), sg(:), vy(:, :), vh(:, :), hy(:, :)
        real(dp), allocatable :: dx(:, :, :), dg(:, :), dgg(:, :), sv(:, :), kw(:, :), du(:, :)
        real(dp), allocatable :: svt(:, :), kwt(:, :), hs(:, :), hk(:, :)
        real(dp) :: vol, w
        integer :: nt, np, npt, idx, st, col, k, ncol, info
        logical :: first, second
        status = SF_BAD_INPUT
        first = present(gradient) .or. present(hessian)
        second = present(hessian)
        vac%rc = map%y(map%nbasis, :, SF_R); vac%zs = map%y(map%nbasis, :, SF_Z)
        call nystrom_grid(vac, map, nt, np)
        npt = nt*np
        call vacuum_points(vac, map, nt, np, ph, tc, ts, y, x)
        call toroidal_nystrom_build(op, x, nt, np, vac%nfp, st)
        if (st /= TNYS_OK) return
        if (second) then
            call external_jacobian(vac, x, be, je, st, he)
        else
            call external_jacobian(vac, x, be, je, st)
        end if
        if (st /= 0) return
        allocate (g(npt), gg(npt), gy(6, npt), ggy(6, npt), u(npt))
        do idx = 1, npt
            call point_jet(y(:, idx), ph(idx), be(:, idx), je(:, :, idx), g(idx), gg(idx), &
                gy(:, idx), ggy(:, idx))
        end do
        call toroidal_nystrom_exterior_neumann(op, g, u, st)
        if (st /= TNYS_OK) return
        w = 4*pi**2/npt
        value = 0.5_dp*w*sum(u*gg)
        vac%solves = vac%solves + 1
        if (second) then
            allocate (vy(6, npt), vh(21, npt))
            call swept_volume(vac, map, y, ph, tc, ts, vol, st, vy, vh)
        else if (first) then
            allocate (vy(6, npt))
            call swept_volume(vac, map, y, ph, tc, ts, vol, st, vy)
        else
            call swept_volume(vac, map, y, ph, tc, ts, vol, st)
        end if
        if (st /= SF_OK) return
        value = value - vol
        status = SF_OK
        if (.not. first) return
        ! v = (1/2 - K)^-T (w G/2): one transposed solve
        status = SF_BAD_INPUT
        allocate (v(npt, 1))
        v(:, 1) = 0.5_dp*w*gg
        call dgetrs('T', npt, 1, op%factors, npt, op%pivots, v, npt, info)
        if (info /= 0) return
        ncol = 2*map%nmode
        allocate (dx(3, npt, ncol), dg(npt, ncol), dgg(npt, ncol), sv(npt, ncol), kw(npt, ncol))
        do col = 1, ncol
            k = mod(col - 1, map%nmode) + 1
            if (col <= map%nmode) then
                dx(1, :, col) = tc(:, k)*cos(ph); dx(2, :, col) = tc(:, k)*sin(ph)
                dx(3, :, col) = 0
            else
                dx(1:2, :, col) = 0; dx(3, :, col) = ts(:, k)
            end if
        end do
        call point_columns(map, vac%nfp, tc, ts, gy, dg)
        call point_columns(map, vac%nfp, tc, ts, ggy, dgg)
        ! kw = dK u - dS g - S dg = (1/2 - K) du/dx
        call toroidal_nystrom_operator_jvp_many(op, dx, g, u, sv, kw, st)
        if (st /= TNYS_OK) return
        kw = kw - sv
        call dgemm('N', 'N', npt, ncol, npt, -1.0_dp, op%single, npt, dg, npt, 1.0_dp, kw, npt)
        if (present(gradient)) then
            ! dE = v . kw + w/2 u . dG; dV from the point gradients
            call point_gradient(map, vac%nfp, tc, ts, spread(0.5_dp*w*u, 1, 6)*ggy - vy, gradient)
            gradient = gradient + matmul(v(:, 1), kw)
            call zero_fixed(gradient=gradient)
            if (.not. all(ieee_is_finite(gradient))) return
        end if
        if (.not. second) then
            status = SF_OK
            return
        end if
        allocate (du(npt, ncol), svt(npt, ncol), kwt(npt, ncol), hs(ncol, ncol), hk(ncol, ncol))
        call toroidal_nystrom_solve_many(op, kw, du, st)
        if (st /= TNYS_OK) return
        ! svt(:, c) = dS_c^T v, kwt(:, c) = dK_c^T v; hs = v^T d2S g, hk = v^T d2K u
        call toroidal_nystrom_operator_jvp_transpose_many(op, dx, v(:, 1), v(:, 1), svt, kwt, st)
        if (st /= TNYS_OK) return
        call toroidal_nystrom_operator_hessian_many(op, dx, v(:, 1), g, v(:, 1), u, hs, hk, st)
        if (st /= TNYS_OK) return
        ! L_xx: the point Hessians of w/2 u G - (S^T v) g, minus those of V
        sg = matmul(v(:, 1), op%single)
        allocate (hy(21, npt))
        do idx = 1, npt
            call point_jet(y(:, idx), ph(idx), be(:, idx), je(:, :, idx), g(idx), gg(idx), &
                gy(:, idx), ggy(:, idx), he(:, :, :, idx), 0.5_dp*w*u(idx), sg(idx), hy(:, idx))
        end do
        hessian = hk - hs
        call point_hessian(map, vac%nfp, tc, ts, hy - vh, hessian)
        ! - v^T (dS_c dg_e + dS_e dg_c)
        call dgemm('T', 'N', ncol, ncol, npt, -1.0_dp, svt, npt, dg, npt, 1.0_dp, hessian, ncol)
        call dgemm('T', 'N', ncol, ncol, npt, -1.0_dp, dg, npt, svt, npt, 1.0_dp, hessian, ncol)
        ! L_xu du/dx and its transpose, L_xu = w/2 dG + dK^T v
        kwt = kwt + 0.5_dp*w*dgg
        call dgemm('T', 'N', ncol, ncol, npt, 1.0_dp, kwt, npt, du, npt, 1.0_dp, hessian, ncol)
        call dgemm('T', 'N', ncol, ncol, npt, 1.0_dp, du, npt, kwt, npt, 1.0_dp, hessian, ncol)
        call zero_fixed(hessian=hessian)
        if (.not. all(ieee_is_finite(hessian))) return
        status = SF_OK
    contains
        subroutine zero_fixed(gradient, hessian)
            real(dp), intent(inout), optional :: gradient(:), hessian(:, :)
            integer :: c, kk
            do c = 1, 2*map%nmode
                kk = mod(c - 1, map%nmode) + 1
                if (.not. map%fixed(map%nbasis, kk, merge(SF_R, SF_Z, c <= map%nmode))) cycle
                if (present(gradient)) gradient(c) = 0
                if (present(hessian)) then
                    hessian(c, :) = 0; hessian(:, c) = 0
                end if
            end do
        end subroutine
    end subroutine

    subroutine sf_external_load(vac, map, change, circulation, load, status)
        ! Change of the gradient of e = V - E (vacuum_boundary_energy) in the
        ! boundary coefficients (mode, R:Z) when the external field changes by
        ! change and the circulation by circulation, both to first order. e is
        ! quadratic in the total external field, so the central difference is
        ! exact for any step. The step makes both parts equal in size.
        type(sf_vacuum_t), intent(in) :: vac
        type(sf_map_t), intent(in) :: map
        class(sf_external_field_t), intent(in) :: change
        real(dp), intent(in) :: circulation
        real(dp), intent(out) :: load(:, :)
        integer, intent(out) :: status
        type(sf_vacuum_t) :: moved
        type(varied_field_t) :: field
        real(dp) :: value, plus(2*map%nmode), minus(2*map%nmode), b(3, 1), db(3, 1), x(3, 1), step
        x(:, 1) = [sum(map%y(map%nbasis, :, SF_R)), 0.0_dp, 0.0_dp]
        call external_total(vac, x, b, status)
        if (status /= 0) return
        allocate (moved%external, source=change)
        moved%filament = vac%filament; moved%circulation = circulation
        call external_total(moved, x, db, status)
        if (status /= 0) return
        step = 1
        if (norm2(db) > 0) step = norm2(b)/norm2(db)
        allocate (field%base, source=vac%external)
        allocate (field%change, source=change)
        moved = vac
        call at(step, plus)
        if (status /= SF_OK) return
        call at(-step, minus)
        load = reshape((plus - minus)/(2*step), shape(load))
    contains
        subroutine at(s, gradient)
            real(dp), intent(in) :: s
            real(dp), intent(out) :: gradient(:)
            field%step = s
            deallocate (moved%external)
            allocate (moved%external, source=field)
            moved%circulation = vac%circulation + s*circulation
            call vacuum_boundary_energy(moved, map, value, status, gradient)
        end subroutine at
    end subroutine sf_external_load

    subroutine sf_external_pullback(vac, map, v, x, a, m, circulation, status)
        ! Transpose of sf_external_load: for a boundary direction v (mode, R:Z),
        !     sum v load(dB, dGamma) = sum_k a(:, k).dB(x_k) + m(c, i, k) d(dB_c)/dx_i(x_k)
        !                              + circulation dGamma
        ! for every change dB of the external field with the field periods of map. As e
        ! is quadratic in B, this is the derivative along v of de/dB, with
        !     de/dB = d(vol)/dB - w/2 u dG/dB + s dg/dB,  s = S^T v_a,
        ! on the points of sf_vacuum_energy, u and v_a its potential and adjoint. The
        ! points move with the boundary, which gives m. They are repeated in every field
        ! period with a share of the weights. So a change without the field periods, such as that
        ! of one coil, gives the response to its mean over them.
        type(sf_vacuum_t), intent(in) :: vac
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: v(:, :)
        real(dp), allocatable, intent(out) :: x(:, :), a(:, :), m(:, :, :)
        real(dp), intent(out) :: circulation
        integer, intent(out) :: status
        type(sf_vacuum_t) :: now
        type(toroidal_nystrom_t) :: op
        real(dp), allocatable :: xg(:, :), y(:, :), ph(:), tc(:, :), ts(:, :), be(:, :), &
            je(:, :, :), g(:), gg(:), dg(:), dgg(:), u(:), du(:, :), va(:, :), dva(:, :), &
            dy(:, :), dx(:, :, :), sv(:, :), kw(:, :), svt(:, :), kwt(:, :), s(:), ds(:), &
            pin(:, :), xq(:, :), columns(:, :)
        real(dp) :: direction(2*map%nmode), unit(6, 1), gy(6), ggy(6), w, sx(shell_nodes), &
            sw(shell_nodes), orient, jac, djac(4), e(3), cg, cgg, zero(3, 3), &
            bi(3), ji(3, 3), move(3)
        integer :: nt, np, npt, st, i, k, q, c, info
        status = SF_BAD_INPUT
        now = vac
        now%rc = map%y(map%nbasis, :, SF_R); now%zs = map%y(map%nbasis, :, SF_Z)
        direction = reshape(merge(0.0_dp, v, map%fixed(map%nbasis, :, [SF_R, SF_Z])), &
            [2*map%nmode])
        call nystrom_grid(now, map, nt, np)
        npt = nt*np; w = 4*pi**2/npt; zero = 0
        call vacuum_points(now, map, nt, np, ph, tc, ts, y, xg)
        call toroidal_nystrom_build(op, xg, nt, np, now%nfp, st)
        if (st /= TNYS_OK) return
        call external_jacobian(now, xg, be, je, st)
        if (st /= 0) return
        ! The motion of the local variables and points along v
        allocate (dy(6, npt), dx(3, npt, 1), columns(npt, 2*map%nmode))
        do k = 1, 6
            unit = 0; unit(k, 1) = 1
            call point_columns(map, now%nfp, tc, ts, spread(unit(:, 1), 2, npt), columns)
            dy(k, :) = matmul(columns, direction)
        end do
        dx(1, :, 1) = dy(1, :)*cos(ph); dx(2, :, 1) = dy(1, :)*sin(ph); dx(3, :, 1) = dy(4, :)
        allocate (g(npt), gg(npt), dg(npt), dgg(npt), u(npt), va(npt, 1), dva(npt, 1), &
            sv(npt, 1), kw(npt, 1), du(npt, 1), svt(npt, 1), kwt(npt, 1))
        do i = 1, npt
            call point_jet(y(:, i), ph(i), be(:, i), je(:, :, i), g(i), gg(i), gy, ggy)
            dg(i) = dot_product(gy, dy(:, i)); dgg(i) = dot_product(ggy, dy(:, i))
        end do
        call toroidal_nystrom_exterior_neumann(op, g, u, st)
        if (st /= TNYS_OK) return
        va(:, 1) = 0.5_dp*w*gg
        call dgetrs('T', npt, 1, op%factors, npt, op%pivots, va, npt, info)
        if (info /= 0) return
        call toroidal_nystrom_operator_jvp_many(op, dx, g, u, sv, kw, st)
        if (st /= TNYS_OK) return
        kw(:, 1) = kw(:, 1) - sv(:, 1) - matmul(op%single, dg)
        call toroidal_nystrom_solve_many(op, kw, du, st)
        if (st /= TNYS_OK) return
        call toroidal_nystrom_operator_jvp_transpose_many(op, dx, va(:, 1), va(:, 1), svt, kwt, st)
        if (st /= TNYS_OK) return
        dva(:, 1) = 0.5_dp*w*dgg + kwt(:, 1)
        call dgetrs('T', npt, 1, op%factors, npt, op%pivots, dva, npt, info)
        if (info /= 0) return
        s = matmul(va(:, 1), op%single); ds = svt(:, 1) + matmul(dva(:, 1), op%single)
        call shell_points(now, map, y, ph, tc, ts, sx, sw, pin, xq, orient, st)
        if (st /= SF_OK) return
        deallocate (be, je)
        allocate (a(3, npt*(1 + shell_nodes)), m(3, 3, npt*(1 + shell_nodes)))
        x = reshape([xg, xq], [3, npt*(1 + shell_nodes)])
        do i = 1, npt
            do c = 1, 3
                ! g and G = g |N| are linear in B: their factors of B_c
                e = 0; e(c) = 1
                call point_jet(y(:, i), ph(i), e, zero, cg, cgg, gy, ggy)
                a(c, i) = ds(i)*cg + s(i)*dot_product(gy, dy(:, i)) &
                    - 0.5_dp*w*(du(i, 1)*cgg + u(i)*dot_product(ggy, dy(:, i)))
                m(c, :, i) = (s(i)*cg - 0.5_dp*w*u(i)*cgg)*dx(:, i, 1)
            end do
        end do
        call external_jacobian(now, xq, be, je, st)
        if (st /= 0) return
        e = [sqrt(2.0_dp), 0.0_dp, 0.0_dp]
        do i = 1, npt
            do q = 1, shell_nodes
                k = q + (i - 1)*shell_nodes
                ! |B|^2/2 = 1 leaves the volume element
                call sweep_jet(y(sweep_vars, i), sx(q), pin(:, i), cos(ph(i)), sin(ph(i)), &
                    orient, e, zero, jac, djac)
                move = sx(q)*dx(:, i, 1)
                a(:, npt + k) = sw(q)*w*(dot_product(djac, dy(sweep_vars, i))*be(:, k) &
                    + jac*matmul(je(:, :, k), move))
                do c = 1, 3
                    m(c, :, npt + k) = sw(q)*w*jac*be(c, k)*move
                end do
            end do
        end do
        circulation = 0
        !$omp parallel do default(shared) private(k, bi, ji) schedule(static) &
        !$omp reduction(+: circulation)
        do k = 1, size(x, 2)
            call coil_set_b_jacobian(now%filament, [-1/mu0_si], x(:, k), bi, ji)
            circulation = circulation + dot_product(a(:, k), bi) + sum(m(:, :, k)*ji)
        end do
        !$omp end parallel do
        call repeat_periods(now%nfp, x, a, m)
        status = SF_OK
    end subroutine sf_external_pullback

    subroutine repeat_periods(nfp, x, a, m)
        ! The points of one field period with their weights, turned into all and shared among them
        integer, intent(in) :: nfp
        real(dp), allocatable, intent(inout) :: x(:, :), a(:, :), m(:, :, :)
        real(dp) :: turn(3, 3), phi
        integer :: k, i, n, at
        n = size(x, 2)
        a = a/nfp; m = m/nfp
        x = reshape(x, [3, nfp*n], pad=x); a = reshape(a, [3, nfp*n], pad=a)
        m = reshape(m, [3, 3, nfp*n], pad=m)
        do k = 1, nfp - 1
            phi = 2*pi*k/nfp
            turn = reshape([cos(phi), sin(phi), 0.0_dp, -sin(phi), cos(phi), 0.0_dp, 0.0_dp, &
                0.0_dp, 1.0_dp], [3, 3])
            do i = 1, n
                at = k*n + i
                x(:, at) = matmul(turn, x(:, i)); a(:, at) = matmul(turn, a(:, i))
                m(:, :, at) = matmul(turn, matmul(m(:, :, i), transpose(turn)))
            end do
        end do
    end subroutine repeat_periods

    subroutine varied_field(self, x, b, status)
        class(varied_field_t), intent(in) :: self
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: b(:, :)
        integer, intent(out) :: status
        real(dp) :: db(size(b, 1), size(b, 2))
        call self%base%field(x, b, status)
        if (status /= 0) return
        call self%change%field(x, db, status)
        b = b + self%step*db
    end subroutine varied_field

    subroutine varied_jacobian(self, x, b, j, status, h)
        class(varied_field_t), intent(in) :: self
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: b(:, :), j(:, :, :)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: h(:, :, :, :)
        real(dp) :: db(3, size(x, 2)), dj(3, 3, size(x, 2))
        real(dp), allocatable :: dh(:, :, :, :)
        if (present(h)) allocate (dh, mold=h)
        call self%base%field_jacobian(x, b, j, status, h)
        if (status /= 0) return
        call self%change%field_jacobian(x, db, dj, status, dh)
        b = b + self%step*db; j = j + self%step*dj
        if (present(h)) h = h + self%step*dh
    end subroutine varied_jacobian

    subroutine vacuum_rebase(self, map)
        ! the filament on the magnetic axis of map, the centre curve fitted to
        ! it, the inner surface of the volume term half way to the boundary of
        ! map and the Nystrom grid, all fixed until the next rebase: within one
        ! minimisation V changes only by a constant and the discrete energy
        ! stays a smooth function. The exterior field B_e + grad u does not
        ! depend on where the filament lies inside the plasma, so E - V
        ! changes at a rebase by a constant in the continuum
        ! (docs/spline-fourier-map.md, (R1) to (R4))
        class(sf_vacuum_t), intent(inout) :: self
        type(sf_map_t), intent(in) :: map
        real(dp), allocatable :: axis(:, :)
        real(dp) :: x(3), b(3), jac, phi
        integer :: nt, np, k, nax, st
        self%rc = map%y(map%nbasis, :, SF_R); self%zs = map%y(map%nbasis, :, SF_Z)
        nax = 64*map%nfp
        allocate (axis(3, nax))
        do k = 1, nax
            phi = 2*pi*(k - 1)/nax
            call sf_map_point(map, 0.0_dp, 0.0_dp, phi, x, b, jac, st)
            axis(:, k) = [x(1)*cos(phi), x(1)*sin(phi), x(2)]
        end do
        if (st == SF_OK .and. all(ieee_is_finite(axis))) then
            call coil_set_from_polylines(self%filament, [nax], axis, status=st)
            if (st == 0) then
                call fit_centre(self, axis)
            end if
        end if
        self%inner_rc = self%rc; self%inner_zs = self%zs
        self%grid_run = 0
        call nystrom_grid(self, map, nt, np)
        self%grid_run = [nt, np]
    end subroutine

    logical function vacuum_rebase_due(self, map) result(due)
        ! the boundary of map has moved a quarter of the way from the last
        ! rebase boundary to the centre curve somewhere on the grid: the least
        ! ratio t = (Gamma - A).(P - A)/|P - A|^2, 2 right after a rebase, falls
        ! below 3/2, half way to t = 1, where the shell from P to Gamma ends
        class(sf_vacuum_t), intent(inout) :: self
        type(sf_map_t), intent(in) :: map
        due = shell_ratio(self, map) < 1.5_dp
    end function

    real(dp) function shell_ratio(vac, map) result(t)
        ! min over the grid of (Gamma - A).(P - A)/|P - A|^2 on the ray from
        ! the centre curve A through the inner surface P (swept_volume)
        type(sf_vacuum_t), intent(inout) :: vac
        type(sf_map_t), intent(in) :: map
        real(dp), allocatable :: ph(:), tc(:, :), ts(:, :), y(:, :), x(:, :)
        real(dp) :: ra, za, rap, zap, pr, pz
        integer :: nt, np, idx
        vac%rc = map%y(map%nbasis, :, SF_R); vac%zs = map%y(map%nbasis, :, SF_Z)
        call nystrom_grid(vac, map, nt, np)
        call vacuum_points(vac, map, nt, np, ph, tc, ts, y, x)
        t = huge(1.0_dp)
        do idx = 1, nt*np
            call centre_at(vac, ph(idx), ra, za, rap, zap)
            pr = 0.5_dp*(dot_product(tc(idx, :), vac%inner_rc) - ra)
            pz = 0.5_dp*(dot_product(ts(idx, :), vac%inner_zs) - za)
            t = min(t, ((y(1, idx) - ra)*pr + (y(4, idx) - za)*pz)/(pr**2 + pz**2))
        end do
    end function

    subroutine vacuum_boundary_energy(self, map, value, status, gradient)
        ! e = V - E = -(W_v - W_inf): W_p + e is the free-boundary energy at
        ! fixed coil currents and circulation, and force approximates grad e
        class(sf_vacuum_t), intent(inout) :: self
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: value
        integer, intent(out) :: status
        real(dp), intent(out), optional :: gradient(:)
        call sf_vacuum_energy(self, map, value, status, gradient)
        value = -value
        if (present(gradient)) gradient = -gradient
    end subroutine

    subroutine vacuum_energy_hessian(self, map, h, status)
        ! the exact Hessian of e = V - E (vacuum_boundary_energy)
        class(sf_vacuum_t), intent(inout) :: self
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: h(:, :)
        integer, intent(out) :: status
        real(dp) :: value
        call sf_vacuum_energy(self, map, value, status, hessian=h)
        h = -h
    end subroutine

    subroutine vacuum_force(self, map, gradient, status)
        class(sf_vacuum_t), intent(inout) :: self
        type(sf_map_t), intent(in) :: map
        real(dp), intent(inout) :: gradient(:, :, :)
        integer, intent(out) :: status
        real(dp) :: fvec(2*map%nmode)
        integer :: k
        self%rc = map%y(map%nbasis, :, SF_R); self%zs = map%y(map%nbasis, :, SF_Z)
        if (.not. self%hold_circulation) then
            call sf_vacuum_circulation(map, self%circulation, status)
            if (status /= SF_OK) return
        end if
        call force_vector(self, map, fvec, .true., status)
        if (status /= SF_OK) return
        do k = 1, map%nmode
            if (.not. map%fixed(map%nbasis, k, SF_R)) gradient(map%nbasis, k, SF_R) = &
                gradient(map%nbasis, k, SF_R) + fvec(k)
            if (.not. map%fixed(map%nbasis, k, SF_Z)) gradient(map%nbasis, k, SF_Z) = &
                gradient(map%nbasis, k, SF_Z) + fvec(map%nmode + k)
        end do
    end subroutine

    subroutine vacuum_circulation_terms(self, map, fp, status)
        ! dF/dp, p = circulation/circulation_scale, by central differences:
        ! the force is quadratic in the circulation, so they are exact up to
        ! roundoff
        class(sf_vacuum_t), intent(inout) :: self
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: fp(:, :, :)
        integer, intent(out) :: status
        real(dp) :: fplus(2*map%nmode), fminus(2*map%nmode), c0, h
        integer :: k
        fp = 0
        self%rc = map%y(map%nbasis, :, SF_R); self%zs = map%y(map%nbasis, :, SF_Z)
        c0 = self%circulation; h = 1.0e-3_dp*self%circulation_scale
        self%circulation = c0 + h
        call force_vector(self, map, fplus, .true., status)
        self%circulation = c0 - h
        if (status == SF_OK) call force_vector(self, map, fminus, .true., status)
        self%circulation = c0
        if (status /= SF_OK) return
        do k = 1, map%nmode
            if (.not. map%fixed(map%nbasis, k, SF_R)) fp(map%nbasis, k, SF_R) = &
                (fplus(k) - fminus(k))*self%circulation_scale/(2*h)
            if (.not. map%fixed(map%nbasis, k, SF_Z)) fp(map%nbasis, k, SF_Z) = &
                (fplus(map%nmode + k) - fminus(map%nmode + k))*self%circulation_scale/(2*h)
        end do
    end subroutine

    subroutine vacuum_circulation_misfit(self, map, c, status)
        ! (circulation of the plasma field on Gamma - circulation)/scale
        class(sf_vacuum_t), intent(inout) :: self
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: c
        integer, intent(out) :: status
        call sf_vacuum_circulation(map, c, status)
        c = (c - self%circulation)/self%circulation_scale
    end subroutine

    subroutine vacuum_circulation_shift(self, dp_)
        class(sf_vacuum_t), intent(inout) :: self
        real(dp), intent(in) :: dp_
        self%circulation = self%circulation + dp_*self%circulation_scale
    end subroutine

    subroutine vacuum_stiffness(self, map, h, status)
        ! dF/dc (the circulation held), symmetrised, by force_derivative or
        ! central differences in the boundary coefficients. h(2 nmode, 2 nmode), rows and
        ! columns as force_vector.
        class(sf_vacuum_t), intent(inout) :: self
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: h(:, :)
        integer, intent(out) :: status
        real(dp) :: fp(2*map%nmode), fm(2*map%nmode), eps
        integer :: col, k, f
        ! modified Newton: the last differences for stiffness_every - 1 calls
        if (allocated(self%h_last)) then
            if (mod(self%stiffness_calls, self%stiffness_every) /= 0) then
                h = self%h_last
                self%stiffness_calls = self%stiffness_calls + 1
                status = SF_OK
                return
            end if
        end if
        h = 0
        self%rc = map%y(map%nbasis, :, SF_R); self%zs = map%y(map%nbasis, :, SF_Z)
        if (self%nystrom .and. .not. all(map%n == 0)) then
            call nystrom_stiffness(self, map, h, status)
            if (status /= SF_OK) return
            call finish()
            return
        end if
        if (self%nystrom .and. .not. self%differenced) then
            call axisymmetric_stiffness(self, map, h, status)
            if (status /= SF_OK) return
            call finish()
            return
        end if
        if (.not. self%differenced .and. .not. self%nystrom) then
            call force_derivative(self, map, h, status)
            if (status /= SF_OK) return
            call finish()
            return
        end if
        eps = self%fd_step*abs(self%rc(1))
        if (.not. self%exact_columns .and. .not. self%nystrom) call fit(self, .true., status)
        do col = 1, 2*map%nmode
            k = mod(col - 1, map%nmode) + 1; f = merge(SF_R, SF_Z, col <= map%nmode)
            if (map%fixed(map%nbasis, k, f)) cycle
            call shift(k, f, eps)
            call force_vector(self, map, fp, self%exact_columns, status)
            call shift(k, f, -2*eps)
            if (status == SF_OK) call force_vector(self, map, fm, self%exact_columns, status)
            call shift(k, f, eps)
            if (status /= SF_OK) return
            h(:, col) = (fp - fm)/(2*eps)
        end do
        call finish()
    contains
        subroutine finish()
            ! a fixed coefficient has neither a column nor a row: its force is
            ! balanced by nothing and would spoil the symmetrised matrix
            do col = 1, 2*map%nmode
                k = mod(col - 1, map%nmode) + 1; f = merge(SF_R, SF_Z, col <= map%nmode)
                if (map%fixed(map%nbasis, k, f)) then
                    h(:, col) = 0; h(col, :) = 0
                end if
            end do
            self%asymmetry = maxval(abs(h - transpose(h)))/max(tiny(1.0_dp), maxval(abs(h)))
            if (self%symmetric) h = 0.5_dp*(h + transpose(h))
            self%h_last = h
            self%stiffness_calls = self%stiffness_calls + 1
            status = SF_OK
        end subroutine
        subroutine shift(kk, ff, d)
            integer, intent(in) :: kk, ff
            real(dp), intent(in) :: d
            if (ff == SF_R) then
                self%rc(kk) = self%rc(kk) + d
            else
                self%zs(kk) = self%zs(kk) + d
            end if
        end subroutine
    end subroutine

    subroutine force_derivative(vac, map, h, status)
        ! h = dF/dc of force_vector (circulation held, sources fixed),
        ! differentiated through the least-squares fit q = A^+ b:
        !   dq = R^-1 Q^T (db - dA q) + R^-1 R^-T dA^T (b - A q).
        ! The coil field gradient is a central difference, all other
        ! derivatives are exact.
        type(sf_vacuum_t), intent(inout) :: vac
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: h(:, :)
        integer, intent(out) :: status
        real(dp), allocatable :: xc(:, :), be(:, :), je(:, :, :), d(:, :), p(:, :), t(:, :)
        real(dp), allocatable :: dn(:, :), vv(:, :), e(:, :), dq(:, :), qflat(:), work(:), &
            strength(:)
        real(dp), allocatable :: th(:), ph(:), btg(:, :), s0(:, :), kk(:, :), vw(:, :), dnp(:, :)
        real(dp) :: xt(3), xp(3), nrm(3), nn, lw(1)
        integer :: nc, ns, nl, npt, c, i, j, idx, info, lwork
        nl = 2*map%nmode
        call fit(vac, .true., status)
        if (status /= SF_OK) return
        status = SF_BAD_INPUT
        nc = size(vac%tc); ns = vac%nst*vac%nb
        qflat = reshape(vac%q, [ns])
        strength = reshape(matmul(vac%q, transpose(vac%w)), [size(vac%ys, 2)])
        allocate (xc(3, nc))
        do c = 1, nc
            call surface_point(vac, vac%tc(c), vac%pc(c), xc(:, c), xt, xp)
        end do
        call external_jacobian(vac, xc, be, je, status)
        if (status /= 0) return
        allocate (d(nc, nl), p(3*nc, ns), t(3*nc, ns), dn(3*nc, nl), vv(3*nc, nl))
        !$omp parallel do default(shared) schedule(static) private(c, xt, xp, nrm, nn)
        do c = 1, nc
            block
                real(dp) :: x(3), n(3), gred(3, ns), hn(3, ns), hu(3, 3), bf(3), r, &
                    v(3, nl), dnl(3, nl), dnn(3, nl)
                integer :: l
                call surface_point(vac, vac%tc(c), vac%pc(c), x, xt, xp)
                n = cross(xp, xt); nn = norm2(n); nrm = n/nn
                call source_jets(vac, x, nrm, strength, gred, hn, hu)
                bf = be(:, c) + matmul(gred, qflat)
                r = -dot_product(bf, nrm)
                p(3*c - 2:3*c, :) = r*gred; t(3*c - 2:3*c, :) = r*hn
                call motions(vac, map, vac%tc(c), vac%pc(c), xt, xp, v, dnl)
                do l = 1, nl
                    dnn(:, l) = (dnl(:, l) - dot_product(nrm, dnl(:, l))*nrm)/nn
                    d(c, l) = -dot_product(matmul(je(:, :, c) + hu, v(:, l)), nrm) &
                        - dot_product(bf, dnn(:, l))
                end do
                dn(3*c - 2:3*c, :) = dnn; vv(3*c - 2:3*c, :) = v
            end block
        end do
        !$omp end parallel do
        ! R^-1 Q^T (db - dA q)
        call dormqr('L', 'T', nc, nl, ns, vac%qr, nc, vac%tau, d, nc, lw, -1, info)
        lwork = int(lw(1)); allocate (work(lwork))
        call dormqr('L', 'T', nc, nl, ns, vac%qr, nc, vac%tau, d, nc, work, lwork, info)
        if (info /= 0) return
        dq = d(1:ns, :)
        call dtrsm('L', 'U', 'N', 'N', ns, nl, 1.0_dp, vac%qr, nc, dq, ns)
        ! R^-1 R^-T dA^T r
        e = matmul(transpose(p), dn) + matmul(transpose(t), vv)
        call dtrsm('L', 'U', 'T', 'N', ns, nl, 1.0_dp, vac%qr, nc, e, ns)
        call dtrsm('L', 'U', 'N', 'N', ns, nl, 1.0_dp, vac%qr, nc, e, ns)
        dq = dq + e
        deallocate (p, t, dn, vv, d, xc, be, je)
        ! force points
        npt = map%ntheta*map%nphi
        allocate (th(npt), ph(npt), xc(3, npt))
        do j = 1, map%nphi
            do i = 1, map%ntheta
                idx = i + (j - 1)*map%ntheta
                th(idx) = map%theta(i); ph(idx) = map%phi(j)
                call surface_point(vac, th(idx), ph(idx), xc(:, idx), xt, xp)
            end do
        end do
        call external_jacobian(vac, xc, be, je, status)
        if (status /= 0) return
        status = SF_BAD_INPUT
        allocate (btg(npt, ns), s0(npt, nl), kk(npt, nl), vw(3*npt, nl), dnp(3*npt, nl))
        !$omp parallel do default(shared) schedule(static) private(idx, xt, xp, nrm, nn)
        do idx = 1, npt
            block
                real(dp) :: x(3), n(3), gred(3, ns), hn(3, ns), hu(3, 3), bf(3), bt(3), &
                    v(3, nl), dnl(3, nl), w, dnn(3)
                integer :: l
                call surface_point(vac, th(idx), ph(idx), x, xt, xp)
                n = cross(xp, xt); nn = norm2(n); nrm = n/nn
                call source_jets(vac, x, nrm, strength, gred, hn, hu)
                bf = be(:, idx) + matmul(gred, qflat)
                bt = bf - dot_product(bf, nrm)*nrm
                w = 4*pi**2/npt
                btg(idx, :) = matmul(bt, gred)
                call motions(vac, map, th(idx), ph(idx), xt, xp, v, dnl)
                do l = 1, nl
                    dnn = (dnl(:, l) - dot_product(nrm, dnl(:, l))*nrm)/nn
                    s0(idx, l) = dot_product(bt, matmul(je(:, :, idx) + hu, v(:, l))) &
                        - dot_product(bf, nrm)*dot_product(bt, dnn)
                    kk(idx, l) = w*dot_product(v(:, l), n)
                end do
                vw(3*idx - 2:3*idx, :) = 0.5_dp*w*sum(bt**2)*v
                dnp(3*idx - 2:3*idx, :) = dnl
            end block
        end do
        !$omp end parallel do
        s0 = s0 + matmul(btg, dq)
        h = matmul(transpose(kk), s0) + matmul(transpose(vw), dnp)
        if (.not. all(ieee_is_finite(h))) return
        status = SF_OK
    end subroutine

    pure subroutine motions(vac, map, theta, phi, xt, xp, v, dn)
        ! v(:, l) = dX/dc_l and dn(:, l) = d(X_phi x X_theta)/dc_l at
        ! (theta, phi) for the R (l <= nmode) and Z coefficients.
        type(sf_vacuum_t), intent(in) :: vac
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: theta, phi, xt(3), xp(3)
        real(dp), intent(out) :: v(:, :), dn(:, :)
        real(dp) :: er(3), ep(3), ez(3), a, ca, sa, vt(3), vp(3)
        integer :: k
        er = [cos(phi), sin(phi), 0.0_dp]; ep = [-sin(phi), cos(phi), 0.0_dp]
        ez = [0.0_dp, 0.0_dp, 1.0_dp]
        do k = 1, map%nmode
            a = vac%m(k)*theta - vac%n(k)*vac%nfp*phi - vac%phase(k)
            ca = cos(a); sa = sin(a)
            v(:, k) = ca*er
            vt = -vac%m(k)*sa*er
            vp = vac%n(k)*vac%nfp*sa*er + ca*ep
            dn(:, k) = cross(vp, xt) + cross(xp, vt)
            v(:, map%nmode + k) = sa*ez
            vt = vac%m(k)*ca*ez
            vp = -vac%n(k)*vac%nfp*ca*ez
            dn(:, map%nmode + k) = cross(vp, xt) + cross(xp, vt)
        end do
    end subroutine

    pure subroutine source_jets(vac, x, nrm, strength, gred, hn, hu)
        ! For the strength basis (nst nb, as q): gred = grad u_s and
        ! hn = (grad grad u_s) nrm at x; hu = grad grad u of the point
        ! strengths of the fitted q.
        type(sf_vacuum_t), intent(in) :: vac
        real(dp), intent(in) :: x(3), nrm(3), strength(:)
        real(dp), intent(out) :: gred(:, :), hn(:, :), hu(3, 3)
        real(dp) :: gf(3, size(vac%ys, 2)), hf(3, size(vac%ys, 2)), y(3), dd(3), r, c, s, &
            hess(3, 3)
        integer :: j, p, i
        gf = 0; hf = 0; hu = 0
        do p = 0, vac%nfp - 1
            c = cos(2*pi*p/vac%nfp); s = sin(2*pi*p/vac%nfp)
            do j = 1, size(vac%ys, 2)
                y = [c*vac%ys(1, j) - s*vac%ys(2, j), s*vac%ys(1, j) + c*vac%ys(2, j), vac%ys(3, j)]
                dd = x - y; r = norm2(dd)
                gf(:, j) = gf(:, j) - dd/(4*pi*r**3)
                do i = 1, 3
                    hess(:, i) = 3*dd*dd(i)/r**5
                    hess(i, i) = hess(i, i) - 1/r**3
                end do
                hess = hess/(4*pi)
                hf(:, j) = hf(:, j) + matmul(hess, nrm)
                hu = hu + strength(j)*hess
            end do
        end do
        do i = 1, 3
            gred(i, :) = reshape(matmul(reshape(gf(i, :), [vac%nst, vac%nfine]), vac%w), &
                [vac%nst*vac%nb])
            hn(i, :) = reshape(matmul(reshape(hf(i, :), [vac%nst, vac%nfine]), vac%w), &
                [vac%nst*vac%nb])
        end do
    end subroutine

    subroutine external_jacobian(vac, x, be, je, status, he)
        ! B_e at x(3, n), its exact gradient je(a, i, k) = dB_e,a/dx_i and
        ! optionally its second derivatives he(a, i, l, k) = d2B_e,a/dx_i dx_l.
        type(sf_vacuum_t), intent(in) :: vac
        real(dp), intent(in) :: x(:, :)
        real(dp), allocatable, intent(out) :: be(:, :), je(:, :, :)
        integer, intent(out) :: status
        real(dp), allocatable, intent(out), optional :: he(:, :, :, :)
        real(dp) :: bi(3), ji(3, 3), hi(3, 3, 3)
        integer :: k
        allocate (be(3, size(x, 2)), je(3, 3, size(x, 2)))
        if (present(he)) then
            allocate (he(3, 3, 3, size(x, 2)))
            call vac%external%field_jacobian(x, be, je, status, he)
        else
            call vac%external%field_jacobian(x, be, je, status)
        end if
        if (status /= 0) return
        if (vac%circulation == 0) return
        !$omp parallel do default(shared) private(k, bi, ji, hi) schedule(static)
        do k = 1, size(x, 2)
            ! a current I along +phi has the circulation -mu0 I along theta
            if (present(he)) then
                call coil_set_b_jacobian(vac%filament, [-vac%circulation/mu0_si], x(:, k), &
                    bi, ji, hi)
                he(:, :, :, k) = he(:, :, :, k) + hi
            else
                call coil_set_b_jacobian(vac%filament, [-vac%circulation/mu0_si], x(:, k), &
                    bi, ji)
            end if
            be(:, k) = be(:, k) + bi
            je(:, :, k) = je(:, :, k) + ji
        end do
        !$omp end parallel do
    end subroutine

    subroutine sf_vacuum_circulation(map, circulation, status, scale)
        ! oint B . dX/dtheta dtheta at rho = 1 (T m), mean over the planes of
        ! the quadrature grid; scale the same of |B . dX/dtheta|, finite also
        ! at zero net current
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: circulation
        integer, intent(out) :: status
        real(dp), intent(out), optional :: scale
        real(dp) :: x(3), b(3), jac, v(10), absum
        integer :: i, j, local
        circulation = 0; absum = 0; status = SF_OK
        do j = 1, map%nphi
            do i = 1, map%ntheta
                call sf_map_point(map, 1.0_dp, map%theta(i), map%phi(j), x, b, jac, local, v)
                if (local /= SF_OK) status = local
                circulation = circulation + (b(1)*v(3) + b(3)*v(7))
                absum = absum + abs(b(1)*v(3) + b(3)*v(7))
            end do
        end do
        circulation = circulation*2*pi/(map%ntheta*map%nphi)
        if (present(scale)) scale = absum*2*pi/(map%ntheta*map%nphi)
    end subroutine

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function
    subroutine sf_direct_field_read(self, path, status)
        ! path: a line "n c" (n sources, wire coefficient c in T m), then n
        ! lines "x y z q" (m, T m^2), every field period and image included.
        type(sf_direct_field_t), intent(out) :: self
        character(*), intent(in) :: path
        integer, intent(out) :: status
        integer :: u, n, k
        open (newunit=u, file=path, status='old', action='read', iostat=status)
        if (status /= 0) return
        read (u, *, iostat=status) n, self%wire
        if (status /= 0 .or. n < 0) then
            status = 1
            close (u)
            return
        end if
        allocate (self%y(3, n), self%q(n))
        do k = 1, n
            read (u, *, iostat=status) self%y(:, k), self%q(k)
            if (status /= 0) exit
        end do
        close (u)
    end subroutine

    subroutine sf_direct_field_flip(self)
        ! B -> -B
        type(sf_direct_field_t), intent(inout) :: self
        if (allocated(self%q)) self%q = -self%q
        self%wire = -self%wire
        if (allocated(self%weight)) self%weight = -self%weight
    end subroutine

    subroutine direct_field(self, x, b, status)
        class(sf_direct_field_t), intent(in) :: self
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: b(:, :)
        integer, intent(out) :: status
        real(dp) :: j(3, 3, size(x, 2))
        call direct_field_jacobian(self, x, b, j, status)
    end subroutine

    subroutine direct_field_jacobian(self, x, b, j, status, h)
        ! the exact field, gradient j(a, i, k) = dB_a/dx_i and optionally
        ! h(a, i, l, k) = d2B_a/dx_i dx_l
        class(sf_direct_field_t), intent(in) :: self
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: b(:, :), j(:, :, :)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: h(:, :, :, :)
        real(dp) :: r(3), d2, d, w3, w5, w7, bk(3), jk(3, 3), hk(3, 3, 3), s, ca, cc, cp, cq
        integer :: k, m, a, i, l, nq, ncoil
        logical :: second
        real(dp) :: bc(3), jc(3, 3), hc(3, 3, 3)
        second = present(h)
        status = 0
        nq = 0
        if (allocated(self%q)) nq = size(self%q)
        ncoil = 0
        if (allocated(self%weight)) ncoil = size(self%weight)
        !$omp parallel do default(shared) schedule(static) &
        !$omp private(k, m, a, i, l, r, d2, d, w3, w5, w7, bk, jk, hk, s, ca, cc, cp, cq, bc, jc, hc) &
        !$omp reduction(max: status)
        do k = 1, size(x, 2)
            bk = 0; jk = 0; hk = 0
            do m = 1, nq
                r = x(:, k) - self%y(:, m)
                d2 = sum(r**2)
                if (.not. d2 > 0) then
                    status = 1
                    cycle
                end if
                d = sqrt(d2); w3 = self%q(m)/(d*d2); w5 = w3/d2
                bk = bk + w3*r
                do i = 1, 3
                    jk(:, i) = jk(:, i) - 3*w5*r(i)*r
                    jk(i, i) = jk(i, i) + w3
                end do
                if (.not. second) cycle
                w7 = w5/d2
                do l = 1, 3
                    do i = 1, 3
                        do a = 1, 3
                            hk(a, i, l) = hk(a, i, l) + 15*w7*r(a)*r(i)*r(l)
                        end do
                        hk(i, i, l) = hk(i, i, l) - 3*w5*r(l)
                        hk(i, l, i) = hk(i, l, i) - 3*w5*r(l)
                        hk(l, i, i) = hk(l, i, i) - 3*w5*r(l)
                    end do
                end do
            end do
            if (self%wire /= 0) then
                s = x(1, k)**2 + x(2, k)**2
                if (.not. s > 0) then
                    status = 1
                else
                    bk(1:2) = bk(1:2) + self%wire*[-x(2, k), x(1, k)]/s
                    ca = self%wire*2*x(1, k)*x(2, k)/s**2
                    cc = self%wire*(x(2, k)**2 - x(1, k)**2)/s**2
                    jk(1, 1) = jk(1, 1) + ca; jk(1, 2) = jk(1, 2) + cc
                    jk(2, 1) = jk(2, 1) + cc; jk(2, 2) = jk(2, 2) - ca
                    if (second) then
                        cp = self%wire*2*x(1, k)*(x(1, k)**2 - 3*x(2, k)**2)/s**3
                        cq = self%wire*2*x(2, k)*(x(2, k)**2 - 3*x(1, k)**2)/s**3
                        hk(1, 1, 1) = hk(1, 1, 1) + cq; hk(1, 1, 2) = hk(1, 1, 2) + cp
                        hk(1, 2, 1) = hk(1, 2, 1) + cp; hk(1, 2, 2) = hk(1, 2, 2) - cq
                        hk(2, 1, 1) = hk(2, 1, 1) + cp; hk(2, 1, 2) = hk(2, 1, 2) - cq
                        hk(2, 2, 1) = hk(2, 2, 1) - cq; hk(2, 2, 2) = hk(2, 2, 2) - cp
                    end if
                end if
            end if
            if (ncoil > 0) then
                if (second) then
                    call coil_set_b_jacobian(self%coils, self%weight, x(:, k), bc, jc, hc)
                    hk = hk + hc
                else
                    call coil_set_b_jacobian(self%coils, self%weight, x(:, k), bc, jc)
                end if
                bk = bk + bc; jk = jk + jc
            end if
            b(:, k) = bk; j(:, :, k) = jk
            if (second) h(:, :, :, k) = hk
        end do
        !$omp end parallel do
    end subroutine

end module milca_spline_fourier_free_boundary
