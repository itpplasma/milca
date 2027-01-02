module milca_spline_fourier_map
    !! Fixed-boundary nested equilibrium on a spline-Fourier map
    !! (docs/spline-fourier-map.md). The discretisation follows GVEC's
    !! representation: R, Z and lambda are clamped B-splines of degree p in
    !! rho = sqrt(s) times Fourier series in (theta, phi) with stellarator
    !! symmetry, regular at the axis through derivative conditions on the
    !! first p + 1 spline coefficients of each mode. The energy is the frozen
    !! energy of the map lane, w = |DX b|^2/(2 mu0 J) - p J, with
    !!     b = (Phi'/2 pi) [(iota - lambda_phi) e_theta + (1 + lambda_theta) e_phi],
    !! summed by tensor-product quadrature (Gauss in rho, uniform in angle).
    !! Newton uses the exact Hessian of that discrete sum. Its angular part is
    !! a 2D discrete Fourier transform of the point Hessian, so it is block
    !! banded in rho with p + 1 blocks, and band Cholesky factors it. lambda
    !! enters w quadratically and is minimised exactly after every step.
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortnum_bspline, only: bspline_workspace_t, bspline_init, bspline_set_knots, &
        bspline_eval_deriv
    use fortnum_status, only: fortnum_status_t, FORTNUM_OK
    use fortnum_quadrature, only: gauss_legendre
    use fortnum_polynomial, only: lagrange_weights, lagrange_deriv_weights
    use milca_spline_fourier_leaves, only: sf_point_energy, sf_point_gradient, &
        sf_point_hessian, sf_point_field, sf_point_barrier, sf_point_barrier_gradient, &
        sf_point_barrier_hessian, sf_point_chip_gradient, sf_point_chip_hessian, &
        sf_given_energy, sf_given_gradient, sf_given_hessian
    use milca_equilibrium_chart, only: curve_chart_t
    use milca_hot_pressure, only: hot_pressure_t, hot_point_t, hot_point, hot_gradient, hot_hessian, &
        hot_chip_hessian
    use milca_toroidal_profile, only: toroidal_profile_t
    use milca_inertia_newton, only: inertia_newton_t, inertia_newton_accept
    use fortsparse, only: sparse_solver_t, sparse_refactor, sparse_solve, sparse_inertia, &
        fortsparse_status_t, status_ok, FORTSPARSE_BACKEND_NATIVE, FORTSPARSE_SYM_INDEFINITE, &
        FORTSPARSE_TRIANGLE_LOWER, FORTSPARSE_ORDER_NATURAL, FORTSPARSE_INERTIA_RELIABLE
    use omp_lib, only: omp_get_max_threads
    implicit none
    private
    public :: sf_map_t, sf_map_init, sf_map_set_curve, sf_map_set_profiles, sf_map_set_boundary
    public :: sf_map_set_pressure, sf_map_set_adiabatic, sf_map_adiabatic_pressure
    public :: sf_relaxed_status
    public :: sf_map_initial, sf_map_full, sf_map_set_full, sf_map_energy
    public :: sf_map_enclosed_current, sf_map_border_width, sf_map_sheet
    public :: lambda_vector, add_lambda, lambda_column, region_of
    public :: sf_map_hessian, sf_map_eliminate_lambda, sf_map_solve, sf_map_point
    public :: sf_map_dof, sf_map_report_t, sf_map_axis_rows, sf_map_integrals
    public :: sf_map_fold_check, sf_map_barrier_points
    public :: sf_map_angle, sf_map_wave, sf_map_fix_origin, sf_map_free_boundary, sf_map_centroid_axis, sf_map_inertia, add_step
    public :: sf_boundary_force_t, sf_gauge_basis
    public :: sf_map_mode_weights, sf_map_compose, sf_map_set_gauge, sf_gauge_retract
    public :: sf_gauge_quality, gauge_band
    ! Linear algebra of the solved state for milca_spline_fourier_sensitivity.
    public :: add_point_gradient, current_weight, current_iota
    public :: indefinite_factor_t, indefinite_factor, indefinite_solve
    ! Basis and transform helpers for the relaxed regions (milca_mrx_beltrami).
    public :: radial_values, radial_state, sf_map_lambda, point_fields, analyse, synthesize, sf_map_radial_basis
    integer, parameter, public :: SF_OK = 0, SF_BAD_INPUT = 1, SF_FOLDED = 2, &
        SF_NOT_CONVERGED = 3, SF_SINGULAR = 4, SF_NO_MINIMUM = 5
    integer, parameter, public :: SF_R = 1, SF_Z = 2, SF_LAMBDA = 3
    real(dp), parameter :: pi = acos(-1.0_dp), mu0_si = 4.0e-7_dp*pi
    ! Local variables u of the point leaves and their (field, rho derivative,
    ! theta derivative, phi derivative).
    integer, parameter :: ufield(10) = [1, 1, 1, 1, 2, 2, 2, 2, 3, 3]
    integer, parameter :: urho(10) = [0, 1, 0, 0, 0, 1, 0, 0, 0, 0]
    integer, parameter :: utheta(10) = [0, 0, 1, 0, 0, 0, 1, 0, 1, 0]
    integer, parameter :: uphi(10) = [0, 0, 0, 1, 0, 0, 0, 1, 0, 1]
    ! Radial classes (field, rho derivative): (R,0) (R,1) (Z,0) (Z,1) (lambda,0).
    integer, parameter :: uclass(10) = [1, 2, 1, 1, 3, 4, 3, 3, 5, 5]
    ! The local variables of the fold barrier: R, R_rho, R_theta, Z_rho, Z_theta.
    integer, parameter :: bvar(5) = [1, 2, 3, 6, 7]
    ! the local variables of the energy at a given flux density
    integer, parameter :: gvar(7) = [1, 2, 3, 4, 6, 7, 8]
    integer, parameter :: cfield(5) = [1, 1, 2, 2, 3], crho(5) = [0, 1, 0, 1, 0]
    interface
        subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
            import :: dp
            integer, intent(in) :: n, nrhs, lda, ldb
            real(dp), intent(inout) :: a(lda, *), b(ldb, *)
            integer, intent(out) :: ipiv(*), info
        end subroutine
        subroutine dposv(uplo, n, nrhs, a, lda, b, ldb, info)
            import :: dp
            character, intent(in) :: uplo
            integer, intent(in) :: n, nrhs, lda, ldb
            real(dp), intent(inout) :: a(lda, *), b(ldb, *)
            integer, intent(out) :: info
        end subroutine
        subroutine dpotrf(uplo, n, a, lda, info)
            import :: dp
            character, intent(in) :: uplo
            integer, intent(in) :: n, lda
            real(dp), intent(inout) :: a(lda, *)
            integer, intent(out) :: info
        end subroutine
        subroutine dpotrs(uplo, n, nrhs, a, lda, b, ldb, info)
            import :: dp
            character, intent(in) :: uplo
            integer, intent(in) :: n, nrhs, lda, ldb
            real(dp), intent(in) :: a(lda, *)
            real(dp), intent(inout) :: b(ldb, *)
            integer, intent(out) :: info
        end subroutine
        subroutine dgemm(ta, tb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
            import :: dp
            character, intent(in) :: ta, tb
            integer, intent(in) :: m, n, k, lda, ldb, ldc
            real(dp), intent(in) :: alpha, beta, a(lda, *), b(ldb, *)
            real(dp), intent(inout) :: c(ldc, *)
        end subroutine
        subroutine dpbsv(uplo, n, kd, nrhs, ab, ldab, b, ldb, info)
            import :: dp
            character, intent(in) :: uplo
            integer, intent(in) :: n, kd, nrhs, ldab, ldb
            real(dp), intent(inout) :: ab(ldab, *), b(ldb, *)
            integer, intent(out) :: info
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
    end interface

    type :: sf_map_t
        integer :: nfp = 1, degree = 3, nelem = 0, nbasis = 0
        integer :: mpol = 0, ntor = 0, nmode = 0, ntheta = 0, nphi = 0
        integer :: ngauss = 0, nrad = 0
        real(dp) :: mu0 = 1
        ! interfaces: rho where iota and p may jump (sheet currents). R and Z are
        ! continuous there and their slopes free: breaks repeats the value degree
        ! times, and the empty elements between carry no radial points.
        ! relaxed(j): the region between interfaces j - 1 and j is no ideal plasma. It is
        ! one element without radial points, R and Z linear in rho between its faces, and its
        ! energy is that of milca_spline_fourier_relaxed. The angle of the plasma inside
        ! it is not tied to that outside, so both have one harmonic lambda.
        ! region(r) counts the sets of lambda, nregion in all, at a radial point.
        real(dp), allocatable :: interfaces(:)
        logical, allocatable :: relaxed(:)
        integer :: nregion = 1
        ! elements and halvings towards the interfaces, as given to sf_map_init
        integer :: elements = 0, halvings = 0
        ! rho at equal shares of the elements (radial_elements)
        real(dp), allocatable :: packing(:)
        integer, allocatable :: region(:)
        ! modes k: (m, n) with cos/sin(m theta - n nfp phi); (0, 0) first
        integer, allocatable :: m(:), n(:)
        ! asymmetric: without stellarator symmetry the same (m, n) follow a
        ! second time with odd(k) = 1. R is cos and Z, lambda are sin of
        ! sf_map_angle, m theta - n nfp phi - odd pi/2, so that the second modes
        ! are sin(m theta - n nfp phi) in R and -cos(m theta - n nfp phi) in Z, lambda.
        ! theta -> theta + eta(rho) then leaves the energy unchanged, so sin(theta)
        ! in R is fixed to zero (sf_map_set_boundary moves the origin of theta)
        logical :: asymmetric = .false.
        integer, allocatable :: odd(:)
        ! radial quadrature: rho, weight (with the element Jacobian), element.
        ! Element e has the points first(e) to first(e + 1) - 1
        real(dp), allocatable :: rho(:), wrad(:)
        integer, allocatable :: elem(:), first(:)
        ! psi(a, d, m, r): d-th rho derivative of the regular basis function
        ! of slot elem(r) + a for poloidal number m (zero on axis-fixed slots)
        real(dp), allocatable :: psi(:, :, :, :)
        ! slots 1..naxis(m) are fixed by the axis conditions,
        ! c(1:naxis) = axis(1:naxis, 1:p+1-naxis, m) c(naxis+1:p+1)
        integer, allocatable :: naxis(:)
        ! annulus: rho runs between two prescribed surfaces (slots 1 and
        ! nbasis), without axis conditions (naxis = 0)
        logical :: annulus = .false.
        real(dp), allocatable :: axis(:, :, :)
        real(dp), allocatable :: breaks(:), theta(:), phi(:)
        ! exp(i M theta_i), exp(-i N nfp phi_j) for |M| <= 2 mpol, |N| <= 2 ntor
        complex(dp), allocatable :: eth(:, :), eph(:, :)
        ! profiles at the radial points: Phi'/(2 pi), iota Phi'/(2 pi), mu0 p
        real(dp), allocatable :: phip(:), chip(:), pres(:)
        ! Adiabatic pressure (gamma > 0): p(s) = K(s)/V'(s)^gamma, with V' = dV/ds
        ! over the full torus and K(s) = mass(r) at rho(r) (mu0 = 1 units).
        ! mass_profile holds K(s) as its pressure profile so refinements evaluate K
        ! at their own radial points; map%profile and map%pres hold the solved p(s).
        real(dp) :: gamma = 0
        real(dp), allocatable :: mass(:)
        type(toroidal_profile_t), allocatable :: mass_profile
        ! Anisotropic pressure of a further species, hot_pres its profile at the radial points
        type(hot_pressure_t), allocatable :: hot
        real(dp), allocatable :: hot_pres(:)
        ! prescribed current (allocated, harmonic lambda): the enclosed
        ! toroidal current I_r (A, as sf_map_enclosed_current) at the radial
        ! points. chip is then minimised with lambda in the Legendre transform
        !     W_I = W - sum_r wrad_r 2 pi (mu0_SI/mu0) I_r chip_r,
        ! stationary in chip_r where the current at rho_r is I_r, and profile
        ! holds the iota of the minimiser (current_iota).
        real(dp), allocatable :: current_target(:)
        type(toroidal_profile_t) :: profile
        real(dp) :: phiedge = 0
        ! curve (sf_map_set_curve): R and Z are the coordinates (q1, q2) in the planes
        ! normal to a closed curve. frame(:, j) holds curve_frame at phi_j.
        type(curve_chart_t), allocatable :: curve
        real(dp), allocatable :: frame(:, :)
        ! harmonic: lambda = sum_k rho^m l_k sin(m theta - n nfp phi) in every
        ! region, its coefficients l_k in y(region, k, 3); rpow(m, r) = rho_r^m.
        ! Fixes the relabelling theta -> theta + eta that leaves the energy of the
        ! spline lambda unchanged (docs/spline-fourier-map.md#gauge). eta is
        ! continuous, so the jump of lambda at an interface is no gauge.
        logical :: harmonic = .false.
        integer :: nband = 3
        ! reference(slot, k): a held spline part of lambda, added to the harmonic one. It
        ! moves the angle that the harmonic lambda selects to one that few harmonics of R
        ! and Z represent (docs/spline-fourier-map.md#reference-angle).
        real(dp), allocatable :: reference(:, :)
        real(dp), allocatable :: rpow(:, :)
        ! Fold check (sf_map_fold_check): nfold Chebyshev nodes per element,
        ! fold_psi like psi at fold_rho(node, element), fold_bern(j, node) the
        ! Bernstein coefficients of degree nfold - 1 from node values, and the
        ! angular grid twice as fine as the quadrature, fold_eth, fold_eph.
        integer :: nfold = 0, ftheta = 0, fphi = 0
        real(dp), allocatable :: fold_rho(:, :), fold_psi(:, :, :, :, :), fold_bern(:, :)
        complex(dp), allocatable :: fold_eth(:, :), fold_eph(:, :)
        ! barrier: the points are those of sf_map_barrier_points and the
        ! density is the fold barrier -log J in place of w
        logical :: barrier = .false.
        ! given(i, j, :, r): the flux density (b^rho, b^theta, b^phi) at the points, held
        ! in the derivatives, in place of that of the frozen fluxes
        real(dp), allocatable :: given(:, :, :, :)
        ! coefficients y(slot, mode, field) of the regular basis; fixed(...)
        real(dp), allocatable :: y(:, :, :)
        logical, allocatable :: fixed(:, :, :)
        ! free boundary: R, Z coefficients of the boundary whose arc-length
        ! density the angle keeps (sf_map_set_gauge, sf_gauge_retract)
        real(dp), allocatable :: gauge_ref(:, :)
    end type

    ! Free boundary (milca_spline_fourier_free_boundary): force adds the
    ! exterior force on the free boundary coefficients to the energy
    ! gradient, stiffness returns an approximation of its derivative,
    ! h(2 nmode, 2 nmode) over the R then Z coefficients of the last slot.
    ! bordered: a scalar parameter p of the force (the plasma current) is a
    ! Newton unknown with the constraint c(map, p) = 0, dc/dp = -1;
    ! parameter_terms gives dF/dp shaped as the gradient, constraint c and
    ! shift_parameter p <- p + dp.
    type, abstract :: sf_boundary_force_t
        logical :: bordered = .false.
    contains
        procedure(boundary_force), deferred :: force
        procedure(boundary_stiffness), deferred :: stiffness
        procedure :: parameter_terms => no_parameter_terms
        procedure :: constraint => no_constraint
        procedure :: shift_parameter => no_shift_parameter
        procedure :: energy => no_boundary_energy
        procedure :: energy_hessian => no_boundary_energy_hessian
        procedure :: rebase => no_rebase
        procedure :: rebase_due => no_rebase_due
    end type

    type :: sf_map_report_t
        integer :: iterations = 0, factorizations = 0, lambda_solves = 0
        ! free boundary: remaps of the angle to the reference density
        integer :: remaps = 0
        ! Newton trials rejected because the map folds between quadrature points
        integer :: folded_trials = 0
        ! smooth state (milca_spline_fourier_smooth): held modes and the force on them
        integer :: held = 0
        real(dp) :: held_force = 0
        ! whether the Hessian at the returned state is indefinite (no Cholesky)
        logical :: indefinite = .false.
        ! negative eigenvalues of the exact Hessian of min_lambda W at the
        ! returned state (-1: not computed), and whether the inertia count is
        ! reliable (every pivot above its rounding threshold). fold_limited:
        ! the last Newton step on a positive definite Hessian folded the map.
        integer :: negative = -1
        logical :: inertia_reliable = .false., fold_limited = .false.
        real(dp) :: energy = 0, gradient = 0, initial_gradient = 0, damping = 0
        real(dp) :: energy_s = 0, hessian_s = 0, factor_s = 0, fold_s = 0
        ! free boundary: largest displacement of the boundary along its
        ! section normal in the last and the last but one accepted Newton
        ! step (m), and the Levenberg shifts of these steps (0: full Newton)
        real(dp) :: boundary_step = 0, boundary_step_previous = 0
        real(dp) :: boundary_step_damping = 0, boundary_step_previous_damping = 0
        ! the last undamped step predicts an energy change within the roundoff
        ! of the energy: the state cannot be resolved further
        logical :: at_floor = .false.
    end type
    ! Symmetric indefinite factor P^T D K D P = L B L^T (FortSparse
    ! Bunch-Kaufman LDL^T, 1x1 and 2x2 pivots) of the exact Hessian K, the
    ! band and for the harmonic lambda its border and corner, with the
    ! congruence scaling D; inertia (negative, zero, positive) of B.
    type :: indefinite_factor_t
        type(sparse_solver_t) :: solver
        real(dp), allocatable :: scale(:)
        integer :: n = 0, nl = 0
        integer :: inertia(3) = -1
        logical :: reliable = .false.
    end type
    abstract interface
        subroutine boundary_force(self, map, gradient, status)
            import :: sf_boundary_force_t, sf_map_t, dp
            class(sf_boundary_force_t), intent(inout) :: self
            type(sf_map_t), intent(in) :: map
            real(dp), intent(inout) :: gradient(:, :, :)
            integer, intent(out) :: status
        end subroutine
        subroutine boundary_stiffness(self, map, h, status)
            import :: sf_boundary_force_t, sf_map_t, dp
            class(sf_boundary_force_t), intent(inout) :: self
            type(sf_map_t), intent(in) :: map
            real(dp), intent(out) :: h(:, :)
            integer, intent(out) :: status
        end subroutine
    end interface
contains
    subroutine no_parameter_terms(self, map, fp, status)
        class(sf_boundary_force_t), intent(inout) :: self
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: fp(:, :, :)
        integer, intent(out) :: status
        fp = 0; status = SF_BAD_INPUT
    end subroutine

    subroutine no_constraint(self, map, c, status)
        class(sf_boundary_force_t), intent(inout) :: self
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: c
        integer, intent(out) :: status
        c = 0; status = SF_BAD_INPUT
    end subroutine

    subroutine no_boundary_energy(self, map, value, status, gradient)
        !! the boundary term e of the energy W + e whose gradient force
        !! approximates, and its exact gradient over the boundary R (1:nmode)
        !! and Z (nmode+1:2 nmode) coefficients; not provided by default
        class(sf_boundary_force_t), intent(inout) :: self
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: value
        integer, intent(out) :: status
        real(dp), intent(out), optional :: gradient(:)
        value = 0; status = SF_BAD_INPUT
        if (present(gradient)) gradient = 0
    end subroutine

    subroutine no_boundary_energy_hessian(self, map, h, status)
        !! the exact Hessian of energy, rows and columns as its gradient; not
        !! provided by default
        class(sf_boundary_force_t), intent(inout) :: self
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: h(:, :)
        integer, intent(out) :: status
        h = 0; status = SF_BAD_INPUT
    end subroutine

    subroutine no_rebase(self, map)
        !! adapt discretisation choices that must stay fixed within one
        !! minimisation to the boundary of map (between minimisations, or at
        !! an accepted point where rebase_due holds); energy changes by a
        !! constant in the continuum and by its discretisation error here
        class(sf_boundary_force_t), intent(inout) :: self
        type(sf_map_t), intent(in) :: map
    end subroutine

    logical function no_rebase_due(self, map) result(due)
        !! whether the boundary of map has moved so far from the last rebase
        !! that the frozen choices must follow it
        class(sf_boundary_force_t), intent(inout) :: self
        type(sf_map_t), intent(in) :: map
        due = .false.
    end function

    subroutine no_shift_parameter(self, dp_)
        class(sf_boundary_force_t), intent(inout) :: self
        real(dp), intent(in) :: dp_
    end subroutine

    pure integer function sf_map_border_width(map) result(width)
        !! Columns of the border of sf_map_hessian: the harmonic lambda modes,
        !! then chip at the radial points with a prescribed current.
        type(sf_map_t), intent(in) :: map
        width = map%nregion*map%nmode
        if (allocated(map%current_target)) width = width + map%nrad
    end function

    pure integer function lambda_column(map, r) result(start)
        !! The border column before those of the harmonic lambda at radial point r.
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: r
        start = (map%region(r) - 1)*map%nmode
    end function

    pure function lambda_vector(map, y) result(l)
        !! The harmonic lambda of y, shaped as map%y, in the order of the border.
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: y(:, :, :)
        real(dp) :: l(map%nregion*map%nmode)
        l = reshape(transpose(y(:map%nregion, :, SF_LAMBDA)), shape(l))
    end function

    pure subroutine add_lambda(map, y, l)
        !! The transpose of lambda_vector on the free coefficients: y += l.
        type(sf_map_t), intent(in) :: map
        real(dp), intent(inout) :: y(:, :, :)
        real(dp), intent(in) :: l(:)
        integer :: j, k
        do k = 1, map%nmode
            do j = 1, map%nregion
                if (.not. map%fixed(j, k, SF_LAMBDA)) &
                    y(j, k, SF_LAMBDA) = y(j, k, SF_LAMBDA) + l((j - 1)*map%nmode + k)
            end do
        end do
    end subroutine

    pure integer function sf_map_dof(map, slot, mode, field) result(dof)
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: slot, mode, field
        dof = (slot - 1)*map%nband*map%nmode + (field - 1)*map%nmode + mode
    end function

    subroutine sf_map_init(map, nfp, mpol, ntor, nelem, degree, ntheta, nphi, &
                           ngauss, status, harmonic, annulus, asymmetric, interfaces, &
                           halvings, relaxed, packing)
        !! nelem elements in rho, by default uniform between the interfaces (type sf_map_t), and each one
        !! at an interface shrinks towards it by 2^-halvings (radial_elements); ntheta, nphi <= 0 choose 4 mpol + 1 and
        !! 4 ntor + 1, ngauss <= 0 chooses degree + 3 points per element.
        type(sf_map_t), intent(out) :: map
        integer, intent(in) :: nfp, mpol, ntor, nelem, degree, ntheta, nphi, ngauss
        integer, intent(out) :: status
        logical, intent(in), optional :: harmonic, annulus, asymmetric
        real(dp), intent(in), optional :: interfaces(:)
        integer, intent(in), optional :: halvings
        logical, intent(in), optional :: relaxed(:) !! per region
        real(dp), intent(in), optional :: packing(:) !! from 0 to 1, increasing
        type(bspline_workspace_t) :: ws
        type(fortnum_status_t) :: fstat
        real(dp), allocatable :: xg(:), wg(:), dv(:, :)
        real(dp) :: h
        integer :: e, g, r, k, mm, nn, i, j, n
        status = SF_BAD_INPUT
        allocate (map%interfaces(0))
        if (present(interfaces)) map%interfaces = interfaces
        n = size(map%interfaces) + 1
        allocate (map%relaxed(n), source=.false.)
        if (present(relaxed)) then
            if (size(relaxed) /= n) return
            map%relaxed = relaxed
            if (map%relaxed(1) .or. map%relaxed(n)) return
            if (any(map%relaxed(2:) .and. map%relaxed(:n - 1))) return
        end if
        map%nregion = n - 2*count(map%relaxed)
        map%elements = nelem
        if (present(halvings) .and. n > 1) map%halvings = halvings
        if (map%halvings < 0) return
        map%packing = [0.0_dp, 1.0_dp]
        if (present(packing)) map%packing = packing
        associate (x => map%packing, last => size(map%packing))
            if (last < 2) return
            if (abs(x(1)) > 0 .or. abs(x(last) - 1) > 0 .or. any(x(2:) <= x(:last - 1))) return
        end associate
        if (n > 1) then
            ! the angle of the regions is fixed by the harmonic lambda only
            if (.not. present(harmonic)) return
            if (.not. harmonic .or. present(annulus)) return
            if (any([map%interfaces, 1.0_dp] <= [0.0_dp, map%interfaces])) return
        end if
        if (nfp < 1 .or. mpol < 0 .or. ntor < 0 .or. degree < 1) return
        if (nelem < 2*n - count(map%relaxed)) return
        map%nfp = nfp; map%mpol = mpol; map%ntor = ntor
        map%degree = degree
        call radial_elements(map%interfaces, map%relaxed, nelem, map%halvings, degree, &
            map%packing, map%breaks)
        map%nelem = ubound(map%breaks, 1)
        map%nbasis = map%nelem + degree
        map%ntheta = merge(ntheta, 4*mpol + 1, ntheta > 0)
        map%nphi = merge(nphi, 4*ntor + 1, nphi > 0)
        if (map%ntheta < 2*mpol + 1 .or. map%nphi < 2*ntor + 1) return
        map%ngauss = merge(ngauss, degree + 3, ngauss > 0)
        map%nmode = 1 + ntor + mpol*(2*ntor + 1)
        if (present(asymmetric)) map%asymmetric = asymmetric
        if (map%asymmetric) map%nmode = 2*map%nmode
        allocate (map%m(map%nmode), map%n(map%nmode), map%odd(map%nmode))
        map%odd = 0
        k = 0
        do mm = 0, mpol
            do nn = merge(0, -ntor, mm == 0), ntor
                k = k + 1
                map%m(k) = mm; map%n(k) = nn
            end do
        end do
        if (map%asymmetric) then
            map%m(k + 1:) = map%m(:k); map%n(k + 1:) = map%n(:k); map%odd(k + 1:) = 1
        end if
        call bspline_init(ws, degree + 1, map%nelem + 1, fstat)
        if (fstat%code /= FORTNUM_OK) return
        call bspline_set_knots(ws, map%breaks, fstat)
        if (fstat%code /= FORTNUM_OK) return
        call axis_conditions(map, ws, status)
        if (status /= SF_OK) return
        if (present(annulus)) map%annulus = annulus
        if (map%annulus) map%naxis = 0
        status = SF_BAD_INPUT
        map%nrad = map%ngauss*(count(map%breaks(1:) > map%breaks(:map%nelem - 1)) &
            - count(map%relaxed))
        allocate (xg(map%ngauss), wg(map%ngauss), dv(0:1, map%nbasis))
        call gauss_legendre(map%ngauss, xg, wg)
        allocate (map%rho(map%nrad), map%wrad(map%nrad), map%elem(map%nrad), map%region(map%nrad), &
            map%first(map%nelem + 1))
        allocate (map%psi(0:degree, 0:1, 0:mpol, map%nrad))
        r = 0
        do e = 1, map%nelem
            map%first(e) = r + 1
            h = map%breaks(e) - map%breaks(e - 1)
            if (.not. h > 0 .or. relaxed_element(map, e)) cycle
            do g = 1, map%ngauss
                r = r + 1
                map%rho(r) = map%breaks(e - 1) + 0.5_dp*h*(xg(g) + 1)
                map%wrad(r) = 0.5_dp*h*wg(g)
                map%elem(r) = e
                call bspline_eval_deriv(ws, map%rho(r), 1, dv, fstat)
                if (fstat%code /= FORTNUM_OK) return
                call regular_basis(map, e, dv, map%psi(:, :, :, r))
            end do
        end do
        map%first(map%nelem + 1) = r + 1
        map%region = region_of(map, map%rho)
        allocate (map%theta(map%ntheta), map%phi(map%nphi))
        map%theta = [(2*pi*(i - 0.5_dp)/map%ntheta, i=1, map%ntheta)]
        map%phi = [(2*pi*(j - 0.5_dp)/(nfp*map%nphi), j=1, map%nphi)]
        allocate (map%eth(map%ntheta, -2*mpol:2*mpol), map%eph(map%nphi, -2*ntor:2*ntor))
        do mm = -2*mpol, 2*mpol
            map%eth(:, mm) = exp(cmplx(0, mm*map%theta, dp))
        end do
        do nn = -2*ntor, 2*ntor
            map%eph(:, nn) = exp(cmplx(0, -nn*nfp*map%phi, dp))
        end do
        call fold_tables(map, ws, status)
        if (status /= SF_OK) return
        status = SF_BAD_INPUT
        allocate (map%y(map%nbasis, map%nmode, 3), map%fixed(map%nbasis, map%nmode, 3))
        map%y = 0
        map%fixed = .false.
        do k = 1, map%nmode
            map%fixed(1:map%naxis(min(map%m(k), degree + 1)), k, :) = .true.
        end do
        do e = 1, map%nelem
            if (relaxed_element(map, e)) map%fixed(e + 1:e + degree - 1, :, :) = .true.
        end do
        map%fixed(map%nbasis, :, SF_R:SF_Z) = .true.
        if (map%annulus) map%fixed(1, :, SF_R:SF_Z) = .true.
        if (present(harmonic)) map%harmonic = harmonic
        if (map%harmonic) then
            map%nband = 2
            map%fixed(:, :, SF_LAMBDA) = .true.
            map%fixed(:map%nregion, :, SF_LAMBDA) = .false.
        end if
        ! a constant lambda has no effect
        where (spread(map%m == 0 .and. map%n == 0, 1, map%nbasis)) map%fixed(:, :, SF_LAMBDA) = .true.
        do r = 1, map%nbasis
            call fix_gauge(map, r)
        end do
        allocate (map%rpow(0:mpol, map%nrad))
        do mm = 0, mpol
            map%rpow(mm, :) = map%rho**mm
        end do
        allocate (map%phip(map%nrad), map%chip(map%nrad), map%pres(map%nrad))
        map%phip = 0; map%chip = 0; map%pres = 0
        status = SF_OK
    end subroutine

    pure subroutine radial_elements(interfaces, relaxed, nelem, halvings, degree, packing, breaks)
        !! nelem elements, each region divided evenly, at least in two, and the next element
        !! always given to the region with the longest ones. The element at an interface is
        !! then cut at 2^-1/2, 2^-1, ..., 2^-halvings of its length from it: m iota - n continued
        !! across an interface vanishes at the distance [[iota]]/iota' or less, and a
        !! resonant displacement varies on that scale (docs/current-sheet-equilibrium.md).
        !! With elements halved each time the splines of continuity degree - 1 gain one
        !! coefficient per octave, too few for that displacement.
        !! Interfaces appear degree times. A relaxed region is one element.
        !! All lengths are those of a label u in [0, 1]. Its equal steps are the entries of packing,
        !! linear between them, so [0, 1] leaves u = rho.
        real(dp), intent(in) :: interfaces(:)
        logical, intent(in) :: relaxed(:)
        integer, intent(in) :: nelem, halvings, degree
        real(dp), intent(in) :: packing(:)
        real(dp), allocatable, intent(out) :: breaks(:)
        real(dp) :: ends(0:size(interfaces) + 1)
        real(dp) :: h, label(size(packing))
        integer :: parts(size(interfaces) + 1), n, j, e, at
        n = size(parts)
        label = [(real(j, dp)/(size(packing) - 1), j=0, size(packing) - 1)]
        ends = [0.0_dp, linear(packing, label, interfaces), 1.0_dp]
        parts = merge(2, 1, n > 1 .and. .not. relaxed)
        do e = sum(parts) + 1, nelem
            j = maxloc((ends(1:) - ends(:n - 1))/parts, 1, mask=.not. relaxed)
            parts(j) = parts(j) + 1
        end do
        allocate (breaks(0:nelem + (n - 1)*(degree - 1 + 4*halvings) - 4*halvings*count(relaxed)))
        breaks(0) = 0; at = 0
        do j = 1, n
            h = (ends(j) - ends(j - 1))/parts(j)
            if (j > 1 .and. .not. relaxed(j)) then
                breaks(at + 1:at + 2*halvings) = [(ends(j - 1) + h/sqrt(2.0_dp)**e, e=2*halvings, 1, -1)]
                at = at + 2*halvings
            end if
            do e = 1, parts(j) - 1
                breaks(at + e) = ends(j - 1) + (ends(j) - ends(j - 1))*e/parts(j)
            end do
            at = at + parts(j) - 1
            if (j == n) exit
            if (.not. relaxed(j)) then
                breaks(at + 1:at + 2*halvings) = [(ends(j) - h/sqrt(2.0_dp)**e, e=1, 2*halvings)]
                at = at + 2*halvings
            end if
            breaks(at + 1:at + degree) = ends(j)
            at = at + degree
        end do
        breaks = linear(label, packing, breaks)
        do j = 1, n - 1
            ! rounding must not split an interface
            where (abs(breaks - interfaces(j)) < 1e-13_dp) breaks = interfaces(j)
        end do
        breaks(ubound(breaks, 1)) = 1
    end subroutine

    pure function linear(x, y, at) result(value)
        !! Through the points (x, y), x increasing.
        real(dp), intent(in) :: x(:), y(:), at(:)
        real(dp) :: value(size(at))
        integer :: i, k
        do i = 1, size(at)
            k = max(1, min(size(x) - 1, count(x <= at(i))))
            value(i) = y(k) + (y(k + 1) - y(k))*((at(i) - x(k))/(x(k + 1) - x(k)))
        end do
    end function linear

    pure elemental integer function region_of(map, rho) result(region)
        !! An interface belongs to the region outside it, as the element of sf_map_radial_basis.
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: rho
        integer :: n
        n = size(map%interfaces)
        region = 1 + count(map%interfaces <= rho .and. .not. (map%relaxed(:n) .or. map%relaxed(2:)))
    end function

    pure logical function relaxed_element(map, e)
        !! Whether radial element e is a relaxed region.
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: e
        relaxed_element = map%breaks(e) > map%breaks(e - 1)
        if (relaxed_element) relaxed_element = &
            map%relaxed(1 + count(map%interfaces <= (map%breaks(e) + map%breaks(e - 1))/2))
    end function

    subroutine sf_map_set_curve(map, curve, status)
        !! Sections in the planes normal to a closed curve instead of the planes phi = const, for an
        !! axis that is no function of the toroidal angle. q1 and q2 have the
        !! symmetry of R and Z, and phi is the parameter of the curve.
        type(sf_map_t), intent(inout) :: map
        type(curve_chart_t), intent(in) :: curve
        integer, intent(out) :: status
        status = SF_BAD_INPUT
        if (curve%field_periods() /= map%nfp) return
        map%curve = curve
        map%frame = curve_frame(curve, map%phi)
        status = SF_OK
    end subroutine

    pure function curve_frame(curve, phi) result(c)
        !! With unit normals N, B and tangent T of the curve G(phi), x = G + q1 N + q2 B has
        !!     x_phi = (c1 + c2 q1 + c3 q2) T + (q1_phi - c4 q2) N + (q2_phi + c4 q1) B.
        !! In cylindrical coordinates it is R e_phi + R_phi e_R + Z_phi e_Z, so the
        !! point leaves serve both after the substitution of into_frame.
        type(curve_chart_t), intent(in) :: curve
        real(dp), intent(in) :: phi(:)
        real(dp) :: c(4, size(phi)), x(3), d1(3, 3), d2(3, 3, 3), d3(3, 3, 3, 3), t(3)
        integer :: j
        do j = 1, size(phi)
            call curve%jet([0.0_dp, 0.0_dp, phi(j)], x, d1, d2, d3)
            c(1, j) = norm2(d1(:, 3)); t = d1(:, 3)/c(1, j)
            c(2, j) = dot_product(d2(:, 1, 3), t)
            c(3, j) = dot_product(d2(:, 2, 3), t)
            c(4, j) = dot_product(d2(:, 1, 3), d1(:, 2))
        end do
    end function

    pure subroutine into_frame(c, v, tangent)
        !! Local variables v(i, u) of a plane, the arguments of the point leaves from those of
        !! q1, q2 (curve_frame). tangent: a change of them.
        real(dp), intent(in) :: c(4)
        real(dp), intent(inout) :: v(:, :)
        logical, intent(in) :: tangent
        v(:, 4) = v(:, 4) - c(4)*v(:, 5)
        v(:, 8) = v(:, 8) + c(4)*v(:, 1)
        v(:, 1) = merge(0.0_dp, c(1), tangent) + c(2)*v(:, 1) + c(3)*v(:, 5)
    end subroutine

    pure subroutine from_frame(c, g)
        !! Transpose of the linear part of into_frame.
        real(dp), intent(in) :: c(4)
        real(dp), intent(inout) :: g(:, :)
        g(:, 5) = g(:, 5) + c(3)*g(:, 1) - c(4)*g(:, 4)
        g(:, 1) = c(2)*g(:, 1) + c(4)*g(:, 8)
    end subroutine

    pure subroutine hessian_from_frame(c, h)
        !! The same for packed second derivatives h(i + j (j - 1)/2), i <= j.
        real(dp), intent(in) :: c(4)
        real(dp), intent(inout) :: h(55)
        real(dp) :: full(10, 10)
        integer :: i, j
        do j = 1, 10
            do i = 1, j
                full(i, j) = h(i + j*(j - 1)/2); full(j, i) = full(i, j)
            end do
        end do
        call from_frame(c, full)
        full = transpose(full)
        call from_frame(c, full)
        do j = 1, 10
            do i = 1, j
                h(i + j*(j - 1)/2) = full(i, j)
            end do
        end do
    end subroutine

    subroutine axis_conditions(map, ws, status)
        !! A mode f_m(rho) e^(i m theta) is smooth on the disc when f_m is rho^m
        !! times an even polynomial: d^j f_m/drho^j = 0 at rho = 0 for j < m and
        !! for j > m with j - m odd, j <= p. Clamped B-splines have
        !! d^j B_i(0) = 0 for i > j + 1, so these rows touch the first p + 1
        !! coefficients only; the first nd of them are solved for the others.
        type(sf_map_t), intent(inout) :: map
        type(bspline_workspace_t), intent(in) :: ws
        integer, intent(out) :: status
        type(fortnum_status_t) :: fstat
        real(dp) :: dv(0:map%degree, map%nbasis), a(map%degree + 1, map%degree + 1)
        integer :: piv(map%degree + 1), rows(map%degree + 1)
        integer :: p, mm, j, nd, info
        p = map%degree
        status = SF_BAD_INPUT
        call bspline_eval_deriv(ws, 0.0_dp, p, dv, fstat)
        if (fstat%code /= FORTNUM_OK) return
        allocate (map%naxis(0:p + 1), map%axis(p + 1, p + 1, 0:p + 1))
        map%axis = 0
        do mm = 0, p + 1
            nd = 0
            do j = 0, p
                if (j < mm .or. mod(j - mm, 2) == 1) then
                    nd = nd + 1
                    rows(nd) = j
                end if
            end do
            map%naxis(mm) = nd
            if (nd == 0 .or. nd == p + 1) cycle
            do j = 1, nd
                a(j, :) = dv(rows(j), 1:p + 1)
            end do
            map%axis(1:nd, 1:p + 1 - nd, mm) = -a(1:nd, nd + 1:p + 1)
            call dgesv(nd, p + 1 - nd, a, p + 1, piv, map%axis(:, :, mm), p + 1, info)
            if (info /= 0) return
        end do
        status = SF_OK
    end subroutine

    subroutine fold_tables(map, ws, status)
        !! J = R (R_rho Z_theta - R_theta Z_rho) is a polynomial of degree 3p - 1
        !! in rho on each element (J/rho on the first, where J vanishes on the
        !! axis), so its values at 3p nodes give its Bernstein coefficients.
        type(sf_map_t), intent(inout) :: map
        type(bspline_workspace_t), intent(in) :: ws
        integer, intent(out) :: status
        type(fortnum_status_t) :: fstat
        real(dp) :: dv(0:1, map%nbasis), t, h, binom
        real(dp), allocatable :: m(:, :)
        integer, allocatable :: piv(:)
        integer :: e, k, j, n, info, mm, nn
        status = SF_BAD_INPUT
        n = 3*map%degree
        map%nfold = n
        allocate (map%fold_rho(n, map%nelem), map%fold_psi(0:map%degree, 0:1, 0:map%mpol, n, &
            map%nelem), m(n, n), piv(n), map%fold_bern(n, n))
        map%fold_rho = 0; map%fold_psi = 0
        do e = 1, map%nelem
            h = map%breaks(e) - map%breaks(e - 1)
            if (.not. h > 0) cycle
            do k = 1, n
                t = 0.5_dp*(1 - cos((2*k - 1)*pi/(2*n)))
                map%fold_rho(k, e) = map%breaks(e - 1) + h*t
                call bspline_eval_deriv(ws, map%fold_rho(k, e), 1, dv, fstat)
                if (fstat%code /= FORTNUM_OK) return
                call regular_basis(map, e, dv, map%fold_psi(:, :, :, k, e))
            end do
        end do
        do k = 1, n
            t = 0.5_dp*(1 - cos((2*k - 1)*pi/(2*n)))
            binom = 1
            do j = 0, n - 1
                if (j > 0) binom = binom*(n - j)/j
                m(k, j + 1) = binom*t**j*(1 - t)**(n - 1 - j)
            end do
        end do
        map%fold_bern = 0
        do k = 1, n
            map%fold_bern(k, k) = 1
        end do
        call dgesv(n, n, m, n, piv, map%fold_bern, n, info)
        if (info /= 0) return
        map%ftheta = 2*map%ntheta
        map%fphi = merge(1, 2*map%nphi, map%ntor == 0)
        allocate (map%fold_eth(map%ftheta, 0:map%mpol), map%fold_eph(map%fphi, -map%ntor:map%ntor))
        do mm = 0, map%mpol
            map%fold_eth(:, mm) = exp(cmplx(0, mm*2*pi*[(k - 1, k=1, map%ftheta)]/map%ftheta, dp))
        end do
        do nn = -map%ntor, map%ntor
            map%fold_eph(:, nn) = exp(cmplx(0, -nn*map%nfp*2*pi*[(k - 1, k=1, map%fphi)] &
                /(map%nfp*map%fphi), dp))
        end do
        status = SF_OK
    end subroutine

    subroutine sf_map_fold_check(map, folded, bound)
        !! folded: J <= 0 somewhere on the radial segments through a grid twice
        !! as fine in angle as the quadrature. Per element and angle, the
        !! Bernstein coefficients of J (J/rho on the first element) bound its
        !! minimum from below; an inconclusive segment is halved by de
        !! Casteljau up to 6 times, and counts as folded after that.
        !! bound: the smallest certified lower bound relative to max |J|.
        type(sf_map_t), intent(in) :: map
        logical, intent(out) :: folded
        real(dp), intent(out) :: bound
        ! On the heap: the stack of an OpenMP thread, 512 kB on macOS, is too small.
        real(dp), allocatable :: a(:, :, :), jv(:, :, :), u(:, :, :), coef(:)
        complex(dp), allocatable :: c(:, :), tt(:, :), grid(:, :)
        real(dp) :: scale, low
        integer, parameter :: uvar(6) = [1, 2, 3, 6, 7, 5]
        real(dp) :: frame(4, map%fphi)
        integer :: e, k, kk, q, i, j, f, d, nq
        folded = .false.
        bound = huge(1.0_dp)
        nq = 5
        if (allocated(map%curve)) then
            nq = 6
            frame = curve_frame(map%curve, [(2*pi*(j - 1)/(map%nfp*map%fphi), j=1, map%fphi)])
        end if
        !$omp parallel default(shared) private(e, k, kk, q, i, j, f, d, &
        !$omp a, jv, u, coef, scale, low, c, tt, grid) reduction(min:bound) reduction(.or.:folded)
        allocate (a(map%nmode, 0:1, 3), jv(map%ftheta, map%fphi, map%nfold), &
            u(map%ftheta, map%fphi, 6), coef(map%nfold), &
            c(0:map%mpol, -map%ntor:map%ntor), tt(0:map%mpol, map%fphi), &
            grid(map%ftheta, map%fphi))
        !$omp do schedule(dynamic)
        do e = 1, map%nelem
            if (.not. map%breaks(e) > map%breaks(e - 1)) cycle
            do k = 1, map%nfold
                do f = 1, 2
                    do d = 0, 1
                        do kk = 1, map%nmode
                            a(kk, d, f) = sum(map%fold_psi(:, d, map%m(kk), k, e) &
                                *map%y(e:e + map%degree, kk, f))
                        end do
                    end do
                end do
                do q = 1, nq
                    c = 0
                    do kk = 1, map%nmode
                        c(map%m(kk), map%n(kk)) = c(map%m(kk), map%n(kk)) &
                            + a(kk, urho(uvar(q)), ufield(uvar(q))) &
                            *factor(map, uvar(q), kk)
                    end do
                    tt = matmul(c, transpose(map%fold_eph))
                    grid = matmul(map%fold_eth, tt)
                    if (ufield(uvar(q)) == SF_R) then
                        u(:, :, q) = real(grid)
                    else
                        u(:, :, q) = aimag(grid)
                    end if
                end do
                if (nq == 6) then
                    do j = 1, map%fphi
                        u(:, j, 1) = frame(1, j) + frame(2, j)*u(:, j, 1) + frame(3, j)*u(:, j, 6)
                    end do
                end if
                jv(:, :, k) = u(:, :, 1)*(u(:, :, 2)*u(:, :, 5) - u(:, :, 3)*u(:, :, 4))
                if (e == 1) jv(:, :, k) = jv(:, :, k)/map%fold_rho(k, e)
            end do
            scale = maxval(abs(jv))
            do j = 1, map%fphi
                do i = 1, map%ftheta
                    coef = matmul(map%fold_bern, jv(i, j, :))
                    low = certified_minimum(coef, 6)
                    bound = min(bound, low/max(scale, tiny(1.0_dp)))
                    if (.not. low > 0) folded = .true.
                end do
            end do
        end do
        !$omp end do
        !$omp end parallel
    end subroutine

    recursive real(dp) function certified_minimum(coef, depth) result(low)
        !! A lower bound of the Bernstein polynomial on [0, 1] that is positive
        !! when the polynomial is, refined by halving where it is not.
        real(dp), intent(in) :: coef(:)
        integer, intent(in) :: depth
        real(dp) :: left(size(coef)), right(size(coef)), w(size(coef))
        integer :: n, r
        low = minval(coef)
        if (low > 0 .or. depth == 0) return
        if (coef(1) <= 0 .or. coef(size(coef)) <= 0) return
        n = size(coef)
        w = coef
        left(1) = w(1); right(n) = w(n)
        do r = 1, n - 1
            w(1:n - r) = 0.5_dp*(w(1:n - r) + w(2:n - r + 1))
            left(r + 1) = w(1)
            right(n - r) = w(n - r)
        end do
        low = min(certified_minimum(left, depth - 1), certified_minimum(right, depth - 1))
    end function

    subroutine sf_map_barrier_points(map, bmap, status)
        !! bmap: map with its quadrature replaced by the points where
        !! sf_map_fold_check decides, the fold grid in angle times the nfold
        !! Chebyshev nodes and the outer end of every element in rho, with
        !! weights wrad = h/(nfold + 1), and the density by the fold barrier
        !! -log J. sf_map_energy and sf_map_hessian of bmap (after bmap%y =
        !! map%y) return B = sum_q w_q (-log J_q) and its exact derivatives;
        !! B is finite wherever the fold check passes.
        type(sf_map_t), intent(in) :: map
        type(sf_map_t), intent(out) :: bmap
        integer, intent(out) :: status
        type(bspline_workspace_t) :: ws
        type(fortnum_status_t) :: fstat
        real(dp) :: dv(0:1, map%nbasis), h
        integer :: e, k, r, nb, mm, nn
        status = SF_BAD_INPUT
        bmap = map
        bmap%gamma = 0
        if (allocated(bmap%mass)) deallocate (bmap%mass)
        if (allocated(bmap%mass_profile)) deallocate (bmap%mass_profile)
        bmap%barrier = .true.
        ! B is geometric: the current term of W_I is not part of it
        if (allocated(bmap%current_target)) deallocate (bmap%current_target)
        nb = map%nfold + 1
        bmap%ngauss = nb; bmap%nrad = nb*count(map%breaks(1:) > map%breaks(:map%nelem - 1))
        deallocate (bmap%rho, bmap%wrad, bmap%elem, bmap%region, bmap%psi, bmap%rpow, bmap%phip, &
            bmap%chip, bmap%pres, bmap%theta, bmap%phi, bmap%eth, bmap%eph)
        allocate (bmap%rho(bmap%nrad), bmap%wrad(bmap%nrad), bmap%elem(bmap%nrad))
        allocate (bmap%psi(0:map%degree, 0:1, 0:map%mpol, bmap%nrad))
        call bspline_init(ws, map%degree + 1, map%nelem + 1, fstat)
        if (fstat%code /= FORTNUM_OK) return
        call bspline_set_knots(ws, map%breaks, fstat)
        if (fstat%code /= FORTNUM_OK) return
        r = 0
        do e = 1, map%nelem
            bmap%first(e) = r + 1
            h = map%breaks(e) - map%breaks(e - 1)
            if (.not. h > 0) cycle
            do k = 1, nb
                r = r + 1
                bmap%elem(r) = e
                bmap%wrad(r) = h/nb
                if (k <= map%nfold) then
                    bmap%rho(r) = map%fold_rho(k, e)
                    bmap%psi(:, :, :, r) = map%fold_psi(:, :, :, k, e)
                else
                    ! the inner side of an interface
                    bmap%rho(r) = map%breaks(e)
                    if (e < map%nelem .and. size(map%interfaces) > 0) &
                        bmap%rho(r) = map%breaks(e)*(1 - 4*epsilon(h))
                    call bspline_eval_deriv(ws, bmap%rho(r), 1, dv, fstat)
                    if (fstat%code /= FORTNUM_OK) return
                    call regular_basis(map, e, dv, bmap%psi(:, :, :, r))
                end if
            end do
        end do
        bmap%first(map%nelem + 1) = r + 1
        bmap%region = region_of(map, bmap%rho)
        allocate (bmap%rpow(0:map%mpol, bmap%nrad))
        do mm = 0, map%mpol
            bmap%rpow(mm, :) = bmap%rho**mm
        end do
        allocate (bmap%phip(bmap%nrad), bmap%chip(bmap%nrad), bmap%pres(bmap%nrad))
        bmap%phip = 0; bmap%chip = 0; bmap%pres = 0
        bmap%ntheta = map%ftheta; bmap%nphi = map%fphi
        allocate (bmap%theta(bmap%ntheta), bmap%phi(bmap%nphi))
        bmap%theta = [(2*pi*(k - 1)/bmap%ntheta, k=1, bmap%ntheta)]
        bmap%phi = [(2*pi*(k - 1)/(map%nfp*bmap%nphi), k=1, bmap%nphi)]
        allocate (bmap%eth(bmap%ntheta, -2*map%mpol:2*map%mpol), &
            bmap%eph(bmap%nphi, -2*map%ntor:2*map%ntor))
        do mm = -2*map%mpol, 2*map%mpol
            bmap%eth(:, mm) = exp(cmplx(0, mm*bmap%theta, dp))
        end do
        do nn = -2*map%ntor, 2*map%ntor
            bmap%eph(:, nn) = exp(cmplx(0, -nn*map%nfp*bmap%phi, dp))
        end do
        if (allocated(bmap%curve)) bmap%frame = curve_frame(bmap%curve, bmap%phi)
        status = SF_OK
    end subroutine

    pure subroutine sf_map_axis_rows(map, mm, nd, e)
        !! Axis conditions of poloidal number mm: c(1:nd) = e c(nd+1:p+1).
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: mm
        integer, intent(out) :: nd
        real(dp), intent(out) :: e(:, :)
        integer :: mc
        mc = min(mm, map%degree + 1)
        nd = map%naxis(mc)
        e = 0
        if (nd > 0 .and. nd <= map%degree) &
            e(1:nd, 1:map%degree + 1 - nd) = map%axis(1:nd, 1:map%degree + 1 - nd, mc)
    end subroutine

    pure subroutine regular_basis(map, e, dv, psi)
        !! psi(a, d, m): the basis of slot e + a in the regular coordinates,
        !! B_s + sum_j axis(j, s - nd) B_j for a free slot s <= p + 1, B_s beyond,
        !! and zero on the fixed slots. In a relaxed region the slots of its faces e and
        !! e + p carry the linear functions, whose coefficients are linear too.
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: e
        real(dp), intent(in) :: dv(0:, :)
        real(dp), intent(out) :: psi(0:, 0:, 0:)
        integer :: mm, mc, nd, a, s, j, p
        p = map%degree
        if (relaxed_element(map, e)) then
            psi = 0
            do a = 0, p
                do mm = 0, map%mpol
                    psi(0, :, mm) = psi(0, :, mm) + (p - a)*dv(:, e + a)/p
                    psi(p, :, mm) = psi(p, :, mm) + a*dv(:, e + a)/p
                end do
            end do
            return
        end if
        do mm = 0, map%mpol
            mc = min(mm, p + 1)
            nd = map%naxis(mc)
            do a = 0, p
                s = e + a
                psi(a, :, mm) = 0
                if (s > nd) psi(a, :, mm) = dv(:, s)
            end do
            do j = e, min(nd, e + p)
                do s = nd + 1, p + 1
                    psi(s - e, :, mm) = psi(s - e, :, mm) + map%axis(j, s - nd, mc)*dv(:, j)
                end do
            end do
        end do
    end subroutine

    subroutine sf_map_radial_basis(map, rho, e, psi, status)
        ! Regular basis at any rho in [0, 1], like map%psi at a quadrature
        ! point: psi(a, d, m) for slot e + a of element e, radial derivatives
        ! d up to the extent of psi.
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: rho
        integer, intent(out) :: e, status
        real(dp), intent(out) :: psi(0:, 0:, 0:)
        type(bspline_workspace_t) :: ws
        type(fortnum_status_t) :: fstat
        real(dp) :: dv(0:size(psi, 2) - 1, map%nbasis)
        status = SF_BAD_INPUT
        if (rho < 0 .or. rho > 1) return
        call bspline_init(ws, map%degree + 1, map%nelem + 1, fstat)
        call bspline_set_knots(ws, map%breaks, fstat)
        call bspline_eval_deriv(ws, rho, size(psi, 2) - 1, dv, fstat)
        if (fstat%code /= FORTNUM_OK) return
        e = min(map%nelem, 1 + count(map%breaks(1:map%nelem - 1) <= rho))
        call regular_basis(map, e, dv, psi)
        status = SF_OK
    end subroutine

    subroutine sf_map_set_profiles(map, profile, phiedge, hot)
        !! Phi = phiedge rho^2, so Phi'/(2 pi) = phiedge rho/pi; profile is in
        !! s = rho^2 with mu0 p.
        type(sf_map_t), intent(inout) :: map
        type(toroidal_profile_t), intent(in) :: profile
        real(dp), intent(in) :: phiedge
        type(hot_pressure_t), intent(in), optional :: hot !! in the units of profile
        real(dp) :: iota, p, unused
        integer :: r
        map%profile = profile; map%phiedge = phiedge
        do r = 1, map%nrad
            call profile%evaluate(map%rho(r)**2, iota, p, unused)
            map%phip(r) = phiedge*map%rho(r)/pi
            map%chip(r) = iota*map%phip(r)
            map%pres(r) = p
        end do
        if (present(hot)) then
            map%hot = hot
            map%hot_pres = [(hot%at(map%rho(r)**2), r=1, map%nrad)]
        end if
    end subroutine

    subroutine sf_map_set_pressure(map, knots, values, slopes)
        !! mu0 p and its slopes in s on knots, for a map that keeps its rotational transform
        type(sf_map_t), intent(inout) :: map
        real(dp), intent(in) :: knots(:), values(:), slopes(:)
        real(dp) :: unused(2)
        integer :: r
        call map%profile%set_hermite_pressure(knots, values, slopes)
        do r = 1, map%nrad
            call map%profile%evaluate(map%rho(r)**2, unused(1), map%pres(r), unused(2))
        end do
    end subroutine

    subroutine sf_map_set_adiabatic(map, gamma, mass_profile, status)
        !! Adiabatic pressure p(s) = K(s)/V'(s)^gamma with V' = dV/ds over the full
        !! torus. mass_profile carries K(s) in its pressure channel (mu0 = 1 units).
        !! gamma = 0 restores frozen pressure.
        type(sf_map_t), intent(inout) :: map
        real(dp), intent(in) :: gamma
        type(toroidal_profile_t), intent(in) :: mass_profile
        integer, intent(out) :: status
        real(dp) :: unused(2)
        integer :: r
        status = SF_BAD_INPUT
        if (.not. ieee_is_finite(gamma) .or. gamma < 0) return
        if (gamma == 0) then
            map%gamma = 0
            if (allocated(map%mass)) deallocate (map%mass)
            if (allocated(map%mass_profile)) deallocate (map%mass_profile)
            status = SF_OK
            return
        end if
        map%gamma = gamma
        map%mass_profile = mass_profile
        if (allocated(map%mass)) deallocate (map%mass)
        allocate (map%mass(map%nrad))
        do r = 1, map%nrad
            call mass_profile%evaluate(map%rho(r)**2, unused(1), map%mass(r), unused(2))
        end do
        status = SF_OK
    end subroutine

    pure real(dp) function adiabatic_f(v, gamma) result(f)
        !! Thermal energy kernel f(v) = (v^(1 - gamma) - 1)/(gamma - 1),
        !! continuous at gamma = 1 where f(v) = -log(v), with f'(v) = -v^(-gamma).
        real(dp), intent(in) :: v, gamma
        real(dp) :: lnv, x
        lnv = log(v)
        x = (gamma - 1)*lnv
        if (abs(x) <= 1.0e-4_dp) then
            f = -lnv*(1 - x*(0.5_dp - x*(1.0_dp/6 - x*(1.0_dp/24 - x/120))))
        else
            f = (v**(1 - gamma) - 1)/(gamma - 1)
        end if
    end function

    subroutine sf_map_adiabatic_pressure(map, status, vp)
        !! Evaluate V'(s_r) = dV/ds at the radial quadrature points and, when
        !! gamma > 0, update map%pres and map%profile to the adiabatic pressure
        !! p(s) = K(s)/V'(s)^gamma by the same piecewise cubic Hermite fit as
        !! current_iota.
        type(sf_map_t), intent(inout) :: map
        integer, intent(out) :: status
        real(dp), intent(out), optional :: vp(:)
        real(dp), parameter :: gap = 1e-12_dp
        real(dp) :: a(map%nmode, 0:1, 3), v(map%ntheta, map%nphi, 10), jac(map%ntheta, map%nphi)
        real(dp) :: darea, vpr(map%nrad)
        real(dp), dimension(map%nrad + 2*map%nregion) :: knots, values, slopes
        real(dp) :: ends(0:map%nregion), s(map%ngauss), pr(map%ngauss), wv(map%ngauss), &
            wd(map%ngauss)
        integer :: r, e, g, r0, ng, region, at
        darea = 4*pi**2/(map%ntheta*map%nphi)
        status = SF_OK
        do r = 1, map%nrad
            call radial_state(map, r, a)
            call point_fields(map, a, v)
            jac = v(:, :, 1)*(v(:, :, 2)*v(:, :, 7) - v(:, :, 3)*v(:, :, 6))
            if (.not. (minval(jac) > 0)) then
                status = SF_FOLDED
                return
            end if
            vpr(r) = darea*sum(jac)/(2*map%rho(r))
            if (.not. (vpr(r) > 0)) then
                status = SF_FOLDED
                return
            end if
            if (map%gamma > 0) map%pres(r) = map%mass(r)/vpr(r)**map%gamma
        end do
        if (present(vp)) vp = vpr
        if (.not. (map%gamma > 0)) return
        ng = map%ngauss
        ends(0) = 0; ends(map%nregion) = 1; ends(1:map%nregion - 1) = map%interfaces**2
        do e = 1, map%nelem
            r0 = map%first(e) - 1
            if (map%first(e + 1) - 1 == r0) cycle
            region = map%region(r0 + 1)
            at = r0 + 2*region - 1
            s = map%rho(r0 + 1:r0 + ng)**2
            pr = map%pres(r0 + 1:r0 + ng)
            do g = 1, ng
                call lagrange_deriv_weights(ng, s(g), s, wd)
                knots(at + g) = s(g); values(at + g) = pr(g)
                slopes(at + g) = dot_product(wd, pr)
            end do
            if (r0 == 0) then
                call continue_to(at, ends(0))
            else if (map%region(r0) < region) then
                call continue_to(at, ends(region - 1))
            end if
            if (r0 + ng == map%nrad) then
                call continue_to(at + ng + 1, ends(region))
            else if (map%region(r0 + ng + 1) > region) then
                call continue_to(at + ng + 1, ends(region)*(1 - gap))
            end if
        end do
        if (allocated(map%profile%pressure_step)) map%profile%pressure_step = 0
        call map%profile%set_hermite_pressure(knots, values, slopes)
    contains
        subroutine continue_to(k, x)
            integer, intent(in) :: k
            real(dp), intent(in) :: x
            knots(k) = x
            call lagrange_weights(ng, x, s, wv)
            call lagrange_deriv_weights(ng, x, s, wd)
            values(k) = dot_product(wv, pr); slopes(k) = dot_product(wd, pr)
        end subroutine
    end subroutine

    subroutine sf_map_set_boundary(map, boundary, nb, status, inner)
        !! boundary(1:4, -nb:nb, 0:mb) = (rc, rs, zc, zs) of cos/sin(m theta -
        !! n nfp phi). rs and zc need an asymmetric map, which counts theta from
        !! the angle where sin(theta) vanishes in R.
        !! inner sets the surface rho = 0 of an annulus.
        type(sf_map_t), intent(inout) :: map
        integer, intent(in) :: nb
        real(dp), intent(in) :: boundary(:, -nb:, 0:)
        integer, intent(out) :: status
        logical, intent(in), optional :: inner
        integer :: k, mb, slot, m, n, r, z
        status = SF_BAD_INPUT
        mb = ubound(boundary, 3)
        if (.not. map%asymmetric .and. maxval(abs(boundary(2:3, :, :))) > 0) return
        if (mb > map%mpol .or. nb > map%ntor) return
        slot = map%nbasis
        if (present(inner)) then
            if (inner .and. .not. map%annulus) return
            if (inner) slot = 1
        end if
        map%y(slot, :, SF_R:SF_Z) = 0
        do k = 1, map%nmode
            m = map%m(k); n = map%n(k)
            if (m > mb .or. abs(n) > nb) cycle
            r = 1 + map%odd(k); z = 4 - map%odd(k)
            map%y(slot, k, SF_R) = boundary(r, n, m)
            map%y(slot, k, SF_Z) = (1 - 2*map%odd(k))*boundary(z, n, m)
            if (m == 0 .and. n == 0) map%y(slot, k, merge(SF_Z, SF_R, map%odd(k) == 0)) = 0
            ! m = 0 keeps n > 0: cos is even and sin is odd in n
            if (m == 0 .and. n > 0) then
                map%y(slot, k, SF_R) = map%y(slot, k, SF_R) + (1 - 2*map%odd(k))*boundary(r, -n, m)
                map%y(slot, k, SF_Z) = map%y(slot, k, SF_Z) - boundary(z, -n, m)
            end if
        end do
        call sf_map_fix_origin(map, slot)
        status = SF_OK
    end subroutine

    subroutine fix_gauge(map, slot)
        !! Fix the coefficients of R and Z that are zero in one slot: the sines
        !! of the mode (0, 0) and, in an asymmetric map, sin(theta) in R.
        type(sf_map_t), intent(inout) :: map
        integer, intent(in) :: slot
        integer :: k
        do k = 1, map%nmode
            if (map%n(k) /= 0) cycle
            if (map%m(k) == 0) map%fixed(slot, k, merge(SF_Z, SF_R, map%odd(k) == 0)) = .true.
            if (map%m(k) == 1 .and. map%odd(k) == 1) map%fixed(slot, k, SF_R) = .true.
        end do
    end subroutine

    subroutine sf_map_free_boundary(map)
        !! R and Z of the boundary slot become unknowns.
        type(sf_map_t), intent(inout) :: map
        map%fixed(map%nbasis, :, SF_R:SF_Z) = .false.
        call fix_gauge(map, map%nbasis)
    end subroutine

    subroutine sf_map_fix_origin(map, slot)
        !! Move the origin of theta in one slot of an asymmetric map to where
        !! sin(theta) vanishes in R.
        type(sf_map_t), intent(inout) :: map
        integer, intent(in) :: slot
        real(dp) :: shift, c(3), s(3), ca, sa
        integer :: k, half, one
        if (.not. map%asymmetric) return
        half = map%nmode/2
        one = findloc(map%m == 1 .and. map%n == 0, .true., 1)
        if (one == 0) return
        shift = atan2(map%y(slot, half + one, SF_R), map%y(slot, one, SF_R))
        do k = 1, half
            c = map%y(slot, k, :); s = map%y(slot, half + k, :)
            ca = cos(map%m(k)*shift); sa = sin(map%m(k)*shift)
            map%y(slot, k, SF_R:SF_Z) = ca*c(:2) + sa*s(:2)
            map%y(slot, half + k, SF_R:SF_Z) = ca*s(:2) - sa*c(:2)
            if (map%harmonic) cycle
            map%y(slot, k, SF_LAMBDA) = ca*c(3) + sa*s(3)
            map%y(slot, half + k, SF_LAMBDA) = ca*s(3) - sa*c(3)
        end do
        map%y(slot, half + one, SF_R) = 0
    end subroutine

    subroutine sf_map_initial(map, raxis, zaxis, status, edge_linear, straight, raxis_sin, zaxis_cos)
        !! Initial map: m = 0 modes (1 - rho^2) axis + rho^2 boundary, m > 0
        !! modes rho^m boundary, interpolated at the Greville abscissae and made
        !! regular by the axis conditions; lambda = 0. edge_linear uses
        !! rho^m exp((m - 1)(1 - rho)) instead, ~ rho^m at the axis with slope 1
        !! at the edge, where rho^m pushes high-m shaping into a thin layer
        !! that folds for strongly shaped sections. raxis(0:ntor) and
        !! zaxis(0:ntor) are the cos and sin coefficients of the axis,
        !! raxis_sin and zaxis_cos the others of an asymmetric map. An
        !! annulus interpolates linearly between its two surfaces, which the
        !! Greville interpolant represents exactly. The axis is not used.
        !! straight interpolates x_axis + rho (x_boundary - x_axis) in every
        !! mode, whose Jacobian rho (x_b - x_axis) x x_b' is positive for a
        !! section star-shaped about the axis, regular only outside the first
        !! elements (precise QH and W7-X of DESC fold with rho^m).
        type(sf_map_t), intent(inout) :: map
        real(dp), intent(in) :: raxis(0:), zaxis(0:)
        integer, intent(out) :: status
        logical, intent(in), optional :: edge_linear, straight
        real(dp), intent(in), optional :: raxis_sin(0:), zaxis_cos(0:)
        type(bspline_workspace_t) :: ws
        type(fortnum_status_t) :: fstat
        real(dp) :: colloc(map%nbasis, map%nbasis), rhs(map%nbasis, 2*map%nmode)
        real(dp) :: dv(0:0, map%nbasis), greville(map%nbasis), boundary(2), axis(2)
        integer :: piv(map%nbasis), b, k, f, info, p
        logical :: edge, line
        status = SF_BAD_INPUT
        edge = .false.
        if (present(edge_linear)) edge = edge_linear
        line = .false.
        if (present(straight)) line = straight
        p = map%degree
        call bspline_init(ws, p + 1, map%nelem + 1, fstat)
        call bspline_set_knots(ws, map%breaks, fstat)
        do b = 1, map%nbasis
            greville(b) = sum(ws%knots(b + 1:b + p))/p
            call bspline_eval_deriv(ws, greville(b), 0, dv, fstat)
            if (fstat%code /= FORTNUM_OK) return
            colloc(b, :) = dv(0, :)
        end do
        if (map%annulus) then
            do b = 1, map%nbasis
                map%y(b, :, SF_R:SF_Z) = (1 - greville(b))*map%y(1, :, SF_R:SF_Z) &
                    + greville(b)*map%y(map%nbasis, :, SF_R:SF_Z)
            end do
            map%y(:, :, SF_LAMBDA) = 0
            status = SF_OK
            return
        end if
        do k = 1, map%nmode
            boundary = map%y(map%nbasis, k, SF_R:SF_Z)
            axis = 0
            if (map%m(k) == 0 .and. map%n(k) <= ubound(raxis, 1)) then
                if (map%odd(k) == 0) then
                    axis = [raxis(map%n(k)), zaxis(map%n(k))]
                else if (present(raxis_sin) .and. present(zaxis_cos)) then
                    axis = [raxis_sin(map%n(k)), -zaxis_cos(map%n(k))]
                end if
            end if
            do f = 1, 2
                if (line) then
                    rhs(:, f + 2*(k - 1)) = (1 - greville)*axis(f) + greville*boundary(f)
                else if (map%m(k) == 0) then
                    rhs(:, f + 2*(k - 1)) = (1 - greville**2)*axis(f) + greville**2*boundary(f)
                else if (edge) then
                    rhs(:, f + 2*(k - 1)) = greville**map%m(k)*exp((map%m(k) - 1)*(1 - greville))*boundary(f)
                else
                    rhs(:, f + 2*(k - 1)) = greville**map%m(k)*boundary(f)
                end if
            end do
        end do
        call dgesv(map%nbasis, 2*map%nmode, colloc, map%nbasis, piv, rhs, map%nbasis, info)
        if (info /= 0) return
        do k = 1, map%nmode
            do f = 1, 2
                map%y(:, k, f) = rhs(:, f + 2*(k - 1))
            end do
        end do
        map%y(:, :, SF_LAMBDA) = 0
        do b = 1, map%nelem
            if (relaxed_element(map, b)) map%y(b + 1:b + p - 1, :, :) = 0
        end do
        do k = 1, map%nmode
            map%y(1:map%naxis(min(map%m(k), p + 1)), k, :) = 0
        end do
        do k = 1, map%nmode
            if (map%m(k) == 0 .and. map%n(k) == 0) &
                map%y(:, k, merge(SF_Z, SF_R, map%odd(k) == 0)) = 0
        end do
        status = SF_OK
    end subroutine

    subroutine sf_map_centroid_axis(map, raxis, zaxis, raxis_sin, zaxis_cos)
        !! Start axis: the area centroid of the boundary cross-section in
        !! 4 ntor + 1 planes of a period, as cos/sin(-n nfp phi) coefficients.
        !! The boundary's m = 0 curve can lie outside a strongly shaped section.
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: raxis(0:map%ntor), zaxis(0:map%ntor)
        real(dp), intent(out), optional :: raxis_sin(0:map%ntor), zaxis_cos(0:map%ntor)
        integer, parameter :: nt = 512
        real(dp) :: rc(4*map%ntor + 1), zc(4*map%ntor + 1), r(nt), z(nt), phi, t, cr, area
        integer :: j, i, k, np
        np = 4*map%ntor + 1
        do j = 1, np
            phi = 2*pi*(j - 1)/(map%nfp*np)
            r = 0; z = 0
            do i = 1, nt
                t = 2*pi*(i - 1)/nt
                do k = 1, map%nmode
                    r(i) = r(i) + map%y(map%nbasis, k, SF_R)*sf_map_wave(map, k, SF_R, t, phi)
                    z(i) = z(i) + map%y(map%nbasis, k, SF_Z)*sf_map_wave(map, k, SF_Z, t, phi)
                end do
            end do
            area = 0; rc(j) = 0; zc(j) = 0
            do i = 1, nt
                cr = r(i)*z(mod(i, nt) + 1) - r(mod(i, nt) + 1)*z(i)
                area = area + cr/2
                rc(j) = rc(j) + (r(i) + r(mod(i, nt) + 1))*cr/6
                zc(j) = zc(j) + (z(i) + z(mod(i, nt) + 1))*cr/6
            end do
            rc(j) = rc(j)/area; zc(j) = zc(j)/area
        end do
        do k = 0, map%ntor
            raxis(k) = 0; zaxis(k) = 0
            do j = 1, np
                phi = 2*pi*(j - 1)/(map%nfp*np)
                raxis(k) = raxis(k) + rc(j)*cos(k*map%nfp*phi)*merge(1, 2, k == 0)/np
                zaxis(k) = zaxis(k) - zc(j)*sin(k*map%nfp*phi)*2/np
            end do
        end do
        if (.not. (present(raxis_sin) .and. present(zaxis_cos))) return
        raxis_sin = 0; zaxis_cos = 0
        do k = 0, map%ntor
            do j = 1, np
                phi = 2*pi*(j - 1)/(map%nfp*np)
                raxis_sin(k) = raxis_sin(k) - rc(j)*sin(k*map%nfp*phi)*2/np
                zaxis_cos(k) = zaxis_cos(k) + zc(j)*cos(k*map%nfp*phi)*merge(1, 2, k == 0)/np
            end do
        end do
    end subroutine

    subroutine sf_map_full(map, c)
        !! Spline coefficients c(slot, mode, field) of the regular state. Those of a harmonic
        !! lambda are the coefficients of its reference.
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: c(:, :, :)
        integer :: k, nd, mc, p, e, a
        p = map%degree
        c = map%y
        if (map%harmonic) c(:, :, SF_LAMBDA) = 0
        if (allocated(map%reference)) c(:, :, SF_LAMBDA) = map%reference
        do e = 1, map%nelem
            if (.not. relaxed_element(map, e)) cycle
            do a = 1, p - 1
                c(e + a, :, :) = ((p - a)*c(e, :, :) + a*c(e + p, :, :))/p
            end do
        end do
        do k = 1, map%nmode
            mc = min(map%m(k), p + 1)
            nd = map%naxis(mc)
            if (nd == 0) cycle
            if (nd > p) then
                c(1:nd, k, :) = 0
            else
                c(1:nd, k, :) = matmul(map%axis(1:nd, 1:p + 1 - nd, mc), c(nd + 1:p + 1, k, :))
            end if
        end do
    end subroutine

    subroutine sf_map_set_full(map, c)
        !! Regular state from spline coefficients that satisfy the axis
        !! conditions (the fixed slots are implied by the free ones).
        type(sf_map_t), intent(inout) :: map
        real(dp), intent(in) :: c(:, :, :)
        integer :: k
        map%y = c
        do k = 1, map%nmode
            map%y(1:map%naxis(min(map%m(k), map%degree + 1)), k, :) = 0
        end do
        map%y(:, 1, SF_Z:SF_LAMBDA) = 0
    end subroutine

    subroutine radial_values(map, r, y, a)
        !! a(k, d, f): d-th rho derivative of mode k of field f at radial point r.
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: r
        real(dp), intent(in) :: y(:, :, :)
        real(dp), intent(out) :: a(:, 0:, :)
        integer :: k, d, f, e
        e = map%elem(r)
        do f = 1, 3
            do d = 0, 1
                do k = 1, map%nmode
                    a(k, d, f) = sum(map%psi(:, d, map%m(k), r)*y(e:e + map%degree, k, f))
                end do
            end do
        end do
        if (map%harmonic) then
            a(:, 1, SF_LAMBDA) = 0
            do k = 1, map%nmode
                a(k, 0, SF_LAMBDA) = map%rpow(map%m(k), r)*y(map%region(r), k, SF_LAMBDA)
            end do
        end if
    end subroutine

    subroutine radial_state(map, r, a)
        !! radial_values of the state of map, with the reference of lambda
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: r
        real(dp), intent(out) :: a(:, 0:, :)
        integer :: k, e
        call radial_values(map, r, map%y, a)
        if (.not. allocated(map%reference)) return
        e = map%elem(r)
        do k = 1, map%nmode
            a(k, 0, SF_LAMBDA) = a(k, 0, SF_LAMBDA) &
                + sum(map%psi(:, 0, map%m(k), r)*map%reference(e:e + map%degree, k))
        end do
    end subroutine

    pure real(dp) function sf_map_lambda(map, k, rho, e, psi) result(l)
        !! Coefficient of mode k of lambda at rho, where element e has the basis values psi
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: k, e
        real(dp), intent(in) :: rho, psi(:)
        if (.not. map%harmonic) then
            l = dot_product(psi, map%y(e:e + map%degree, k, SF_LAMBDA))
            return
        end if
        l = rho**map%m(k)*map%y(region_of(map, rho), k, SF_LAMBDA)
        if (allocated(map%reference)) l = l + dot_product(psi, map%reference(e:e + map%degree, k))
    end function

    pure complex(dp) function factor(map, u, k) result(c)
        !! (i m)^dtheta (-i n nfp)^dphi of local variable u and mode k. The
        !! real part (R) or imaginary part (Z, lambda) of its product with
        !! exp(i (m theta - n nfp phi)) is the variable, for an odd mode with
        !! the phase -pi/2 of sf_map_angle.
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: u, k
        c = (1, 0)
        if (utheta(u) == 1) c = c*cmplx(0, map%m(k), dp)
        if (uphi(u) == 1) c = c*cmplx(0, -map%n(k)*map%nfp, dp)
        if (map%odd(k) == 1) c = c*(0, -1)
    end function

    elemental real(dp) function sf_map_angle(map, k, theta, phi) result(angle)
        !! Argument of the cosine (R) and sine (Z, lambda) of mode k.
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: k
        real(dp), intent(in) :: theta, phi
        angle = map%m(k)*theta - map%n(k)*map%nfp*phi - map%odd(k)*pi/2
    end function

    elemental real(dp) function sf_map_wave(map, k, field, theta, phi) result(w)
        !! The function of mode k in field.
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: k, field
        real(dp), intent(in) :: theta, phi
        if (field == SF_R) then
            w = cos(sf_map_angle(map, k, theta, phi))
        else
            w = sin(sf_map_angle(map, k, theta, phi))
        end if
    end function

    pure integer function sf_relaxed_status(status, report, tolerance, gradient_scale) result(final)
        !! Status of a solve that was cut off at a step limit and may already
        !! be converged on the scale gradient_scale. A solve that failed
        !! (folded, singular, bad input) returns an empty report and keeps
        !! its status.
        integer, intent(in) :: status
        type(sf_map_report_t), intent(in) :: report
        real(dp), intent(in) :: tolerance, gradient_scale
        final = status
        if (status == SF_NOT_CONVERGED .and. report%gradient <= tolerance*gradient_scale) final = SF_OK
    end function

    pure function boundary_normal_step(map, y0) result(step)
        !! Largest change of the boundary from the coefficients y0 to map%y,
        !! along the normal of the section curve of y0, on the map's angle grid (m).
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: y0(:, :, :)
        real(dp) :: step, phase, dr, dz, rt, zt
        integer :: i, j, k
        step = 0
        do j = 1, map%nphi
            do i = 1, map%ntheta
                dr = 0; dz = 0; rt = 0; zt = 0
                do k = 1, map%nmode
                    phase = sf_map_angle(map, k, map%theta(i), map%phi(j))
                    dr = dr + (map%y(map%nbasis, k, SF_R) - y0(map%nbasis, k, SF_R))*cos(phase)
                    dz = dz + (map%y(map%nbasis, k, SF_Z) - y0(map%nbasis, k, SF_Z))*sin(phase)
                    rt = rt - map%m(k)*y0(map%nbasis, k, SF_R)*sin(phase)
                    zt = zt + map%m(k)*y0(map%nbasis, k, SF_Z)*cos(phase)
                end do
                step = max(step, abs(dr*zt - dz*rt)/hypot(rt, zt))
            end do
        end do
    end function

    subroutine synthesize(map, coef, grid)
        !! grid(i, j) = sum_k coef(k) exp(i (m theta_i - n nfp phi_j)).
        type(sf_map_t), intent(in) :: map
        complex(dp), intent(in) :: coef(:)
        complex(dp), intent(out) :: grid(:, :)
        complex(dp) :: c(0:map%mpol, -map%ntor:map%ntor), t(0:map%mpol, map%nphi)
        integer :: k
        c = 0
        do k = 1, map%nmode
            c(map%m(k), map%n(k)) = c(map%m(k), map%n(k)) + coef(k)
        end do
        t = matmul(c, transpose(map%eph(:, -map%ntor:map%ntor)))
        grid = matmul(map%eth(:, 0:map%mpol), t)
    end subroutine

    subroutine analyse(map, grid, mmax, nmax, spec)
        !! spec(M, N) = sum_ij grid(i, j) exp(i (M theta_i - N nfp phi_j)).
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: grid(:, :)
        integer, intent(in) :: mmax, nmax
        complex(dp), intent(out) :: spec(-mmax:, -nmax:)
        complex(dp) :: t(map%ntheta, -nmax:nmax)
        t = matmul(cmplx(grid, 0, dp), map%eph(:, -nmax:nmax))
        spec = matmul(transpose(map%eth(:, -mmax:mmax)), t)
    end subroutine

    subroutine point_fields(map, a, v, tangent)
        !! v(i, j, u): the ten local variables on the angular grid, or with tangent
        !! their change under a change a of the radial values.
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: a(:, 0:, :)
        real(dp), intent(out) :: v(:, :, :)
        logical, intent(in), optional :: tangent
        logical :: change
        complex(dp) :: coef(map%nmode), grid(map%ntheta, map%nphi)
        integer :: u, k, j
        do u = 1, 10
            do k = 1, map%nmode
                coef(k) = a(k, urho(u), ufield(u))*factor(map, u, k)
            end do
            call synthesize(map, coef, grid)
            if (ufield(u) == SF_R) then
                v(:, :, u) = real(grid)
            else
                v(:, :, u) = aimag(grid)
            end if
        end do
        if (.not. allocated(map%frame)) return
        change = .false.
        if (present(tangent)) change = tangent
        do j = 1, map%nphi
            call into_frame(map%frame(:, j), v(:, j, :), change)
        end do
    end subroutine

    subroutine sf_map_energy(map, energy, status, gradient, magnetic, min_jacobian, gchip)
        !! Energy W = int (B^2/2 - mu0 p) dV over the torus (mu0 = 1 units) and
        !! its gradient with respect to the regular coefficients (zero on the
        !! fixed ones). magnetic: the B^2/2 part. With a prescribed current
        !! the energy is W_I (sf_map_t%current_target) and gchip(r) = dW_I/dchip_r,
        !! wrad_r 2 pi (oint B . X_theta dtheta - mu0_SI I_r)/mu0 on the mean
        !! over the planes; without, gchip = dW/dchip.
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: energy
        integer, intent(out) :: status
        real(dp), intent(out), optional :: gradient(:, :, :), magnetic, min_jacobian, gchip(:)
        ! On the heap: the stack of an OpenMP thread, 512 kB on macOS, is too small.
        real(dp), allocatable :: a(:, :, :), v(:, :, :), gp(:, :, :), w(:, :), jac(:, :), gc(:, :)
        type(hot_point_t) :: at
        real(dp) :: darea, weight, wsum, psum, hsum, jmin, pr, vp, th
        integer :: r, i, j, color, ee
        logical :: want, adiabatic
        want = present(gradient)
        adiabatic = map%gamma > 0 .and. .not. map%barrier .and. .not. allocated(map%given)
        darea = 4*pi**2/(map%ntheta*map%nphi)
        if (want) gradient = 0
        wsum = 0; psum = 0; hsum = 0; jmin = huge(1.0_dp)
        allocate (a(map%nmode, 0:1, 3), v(map%ntheta, map%nphi, 10), gp(map%ntheta, map%nphi, 10), &
            w(map%ntheta, map%nphi), jac(map%ntheta, map%nphi), gc(map%ntheta, map%nphi))
        do color = 0, map%degree
            !$omp parallel do schedule(dynamic) default(shared) &
            !$omp private(ee, r, a, v, w, jac, gp, gc, weight, i, j, at, pr, vp, th) &
            !$omp reduction(+:wsum, psum, hsum) reduction(min:jmin)
            do ee = 1, map%nelem
                if (mod(ee, map%degree + 1) /= color) cycle
                do r = map%first(ee), map%first(ee + 1) - 1
                    call radial_state(map, r, a)
                    call point_fields(map, a, v)
                    weight = map%wrad(r)*darea
                    pr = map%pres(r)
                    if (adiabatic) then
                        jac = v(:, :, 1)*(v(:, :, 2)*v(:, :, 7) - v(:, :, 3)*v(:, :, 6))
                        jmin = min(jmin, minval(jac))
                        if (.not. (minval(jac) > 0)) cycle
                        vp = darea*sum(jac)/(2*map%rho(r))
                        if (.not. (vp > 0)) then
                            jmin = min(jmin, -1.0_dp)
                            cycle
                        end if
                        pr = map%mass(r)/vp**map%gamma
                    end if
                    if (map%barrier .and. want) then
                        gp = 0
                        call sf_point_barrier_gradient(v(:, :, 1), v(:, :, 2), v(:, :, 3), &
                            v(:, :, 6), v(:, :, 7), w, jac, gp(:, :, 1), gp(:, :, 2), &
                            gp(:, :, 3), gp(:, :, 6), gp(:, :, 7))
                    else if (map%barrier) then
                        call sf_point_barrier(v(:, :, 1), v(:, :, 2), v(:, :, 3), v(:, :, 6), &
                            v(:, :, 7), w, jac)
                    else if (allocated(map%given) .and. want) then
                        gp = 0
                        call sf_given_gradient(v(:, :, 1), v(:, :, 2), v(:, :, 3), v(:, :, 4), &
                            v(:, :, 6), v(:, :, 7), v(:, :, 8), map%given(:, :, 1, r), &
                            map%given(:, :, 2, r), map%given(:, :, 3, r), pr, map%mu0, &
                            w, jac, gp(:, :, 1), gp(:, :, 2), gp(:, :, 3), gp(:, :, 4), &
                            gp(:, :, 6), gp(:, :, 7), gp(:, :, 8))
                    else if (allocated(map%given)) then
                        call sf_given_energy(v(:, :, 1), v(:, :, 2), v(:, :, 3), v(:, :, 4), &
                            v(:, :, 6), v(:, :, 7), v(:, :, 8), map%given(:, :, 1, r), &
                            map%given(:, :, 2, r), map%given(:, :, 3, r), pr, &
                            map%mu0, w, jac)
                    else if (allocated(map%hot)) then
                        do j = 1, map%nphi
                            do i = 1, map%ntheta
                                at = hot_point(map%hot, map%hot_pres(r), v(i, j, :), map%phip(r), &
                                    map%chip(r), pr, map%mu0)
                                w(i, j) = at%w; jac(i, j) = at%jac
                                hsum = hsum - weight*at%parallel*at%jac
                                if (want .or. present(gchip)) call hot_gradient(at, v(i, j, :), &
                                    map%phip(r), map%chip(r), map%mu0, gp(i, j, :), gc(i, j))
                            end do
                        end do
                    else if (want) then
                        do j = 1, map%nphi
                            do i = 1, map%ntheta
                                call sf_point_gradient(v(i, j, 1), v(i, j, 2), v(i, j, 3), &
                                    v(i, j, 4), v(i, j, 5), v(i, j, 6), v(i, j, 7), v(i, j, 8), &
                                    v(i, j, 9), v(i, j, 10), map%phip(r), map%chip(r), &
                                    pr, map%mu0, w(i, j), jac(i, j), gp(i, j, 1), &
                                    gp(i, j, 2), gp(i, j, 3), gp(i, j, 4), gp(i, j, 5), &
                                    gp(i, j, 6), gp(i, j, 7), gp(i, j, 8), gp(i, j, 9), &
                                    gp(i, j, 10))
                            end do
                        end do
                    else
                        call sf_point_energy(v(:, :, 1), v(:, :, 2), v(:, :, 3), v(:, :, 4), &
                            v(:, :, 5), v(:, :, 6), v(:, :, 7), v(:, :, 8), v(:, :, 9), &
                            v(:, :, 10), map%phip(r), map%chip(r), pr, map%mu0, w, jac)
                    end if
                    if (present(gchip) .and. .not. allocated(map%hot)) &
                        call sf_point_chip_gradient(v(:, :, 1), v(:, :, 2), v(:, :, 3), &
                            v(:, :, 4), v(:, :, 5), v(:, :, 6), v(:, :, 7), v(:, :, 8), &
                            v(:, :, 9), v(:, :, 10), map%phip(r), map%chip(r), pr, &
                            map%mu0, gc)
                    if (present(gchip)) gchip(r) = weight*sum(gc)
                    if (adiabatic) then
                        th = map%wrad(r)*2*map%rho(r)*map%mass(r)*adiabatic_f(vp, map%gamma)
                        wsum = wsum + weight*sum(w) + weight*pr*sum(jac) + th
                        psum = psum + th
                    else
                        wsum = wsum + weight*sum(w)
                        psum = psum - weight*pr*sum(jac)
                    end if
                    jmin = min(jmin, minval(jac))
                    if (want) call add_point_gradient(map, r, weight, gp, gradient)
                end do
            end do
            !$omp end parallel do
        end do
        energy = wsum
        if (allocated(map%current_target)) then
            energy = energy - sum(current_weight(map)*map%chip)
            if (present(gchip)) gchip = gchip - current_weight(map)
        end if
        if (present(magnetic)) magnetic = wsum - psum - hsum
        if (present(min_jacobian)) min_jacobian = jmin
        if (want) where (map%fixed) gradient = 0
        status = SF_OK
        if (.not. (jmin > 0) .or. .not. ieee_is_finite(energy)) status = SF_FOLDED
    end subroutine

    pure function current_weight(map) result(c)
        !! dW/dchip_r at the prescribed current: wrad_r 2 pi (mu0_SI/mu0) I_r
        type(sf_map_t), intent(in) :: map
        real(dp) :: c(map%nrad)
        c = map%wrad*2*pi*(mu0_si/map%mu0)*map%current_target
    end function

    subroutine add_point_gradient(map, r, weight, gp, gradient)
        !! gradient += weight times the angular sums of gp(i, j, u) against
        !! the basis of local variable u of every coefficient at radial point r
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: r
        real(dp), intent(in) :: weight, gp(:, :, :)
        real(dp), intent(inout) :: gradient(:, :, :)
        complex(dp) :: full(-map%mpol:map%mpol, -map%ntor:map%ntor)
        real(dp), allocatable :: g(:, :, :)
        real(dp) :: s
        integer :: u, k, aa, e, j
        e = map%elem(r)
        g = gp
        if (allocated(map%frame)) then
            do j = 1, map%nphi
                call from_frame(map%frame(:, j), g(:, j, :))
            end do
        end if
        do u = 1, 10
            if (map%barrier .and. .not. any(u == barrier_variables(map))) cycle
            call analyse(map, g(:, :, u), map%mpol, map%ntor, full)
            do k = 1, map%nmode
                if (ufield(u) == SF_R) then
                    s = real(factor(map, u, k)*full(map%m(k), map%n(k)))
                else
                    s = aimag(factor(map, u, k)*full(map%m(k), map%n(k)))
                end if
                if (map%harmonic .and. ufield(u) == SF_LAMBDA) then
                    !$omp atomic
                    gradient(map%region(r), k, SF_LAMBDA) = gradient(map%region(r), k, SF_LAMBDA) &
                        + weight*map%rpow(map%m(k), r)*s
                    cycle
                end if
                do aa = 0, map%degree
                    gradient(e + aa, k, ufield(u)) = gradient(e + aa, k, ufield(u)) &
                        + weight*map%psi(aa, urho(u), map%m(k), r)*s
                end do
            end do
        end do
    end subroutine

    pure function barrier_variables(map) result(sel)
        !! The local variables of the fold barrier. In the frame of a curve R depends on q2 too.
        type(sf_map_t), intent(in) :: map
        integer, allocatable :: sel(:)
        sel = bvar
        if (allocated(map%frame)) sel = [1, 2, 3, 5, 6, 7]
    end function

    subroutine chip_column(map, r, column, diagonal)
        !! The derivative in chip_r of the energy gradient, column(slot, mode,
        !! field) (unfixed entries), and d2W/dchip_r^2: the sums of
        !! d2w/dchip du and d2w/dchip2 at radial point r.
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: r
        real(dp), intent(out) :: column(:, :, :), diagonal
        ! On the heap: the stack of an OpenMP thread, 512 kB on macOS, is too small.
        real(dp), allocatable :: a(:, :, :), v(:, :, :), hc(:, :, :), gc(:, :), hcc(:, :)
        real(dp) :: weight
        integer :: i, j
        allocate (a(map%nmode, 0:1, 3), v(map%ntheta, map%nphi, 10), hc(map%ntheta, map%nphi, 10), &
            gc(map%ntheta, map%nphi), hcc(map%ntheta, map%nphi))
        call radial_state(map, r, a)
        call point_fields(map, a, v)
        weight = map%wrad(r)*4*pi**2/(map%ntheta*map%nphi)
        if (allocated(map%hot)) then
            do j = 1, map%nphi
                do i = 1, map%ntheta
                    call hot_chip_hessian(hot_point(map%hot, map%hot_pres(r), v(i, j, :), &
                        map%phip(r), map%chip(r), map%pres(r), map%mu0), v(i, j, :), map%phip(r), &
                        map%chip(r), map%mu0, hc(i, j, :), hcc(i, j))
                end do
            end do
        else
            call sf_point_chip_hessian(v(:, :, 1), v(:, :, 2), v(:, :, 3), v(:, :, 4), &
                v(:, :, 5), v(:, :, 6), v(:, :, 7), v(:, :, 8), v(:, :, 9), v(:, :, 10), &
                map%phip(r), map%chip(r), map%pres(r), map%mu0, gc, hc(:, :, 1), hc(:, :, 2), &
                hc(:, :, 3), hc(:, :, 4), hc(:, :, 5), hc(:, :, 6), hc(:, :, 7), hc(:, :, 8), &
                hc(:, :, 9), hc(:, :, 10), hcc)
        end if
        column = 0
        call add_point_gradient(map, r, weight, hc, column)
        where (map%fixed) column = 0
        diagonal = weight*sum(hcc)
    end subroutine

    subroutine sf_map_hessian(map, ab, lambda_only, border, corner)
        !! Exact Hessian of the discrete energy in LAPACK lower band storage,
        !! ab(1 + g - g', g') for g >= g'. Unknowns are ordered slot-major:
        !! g = sf_map_dof (all fields) or (slot - 1) nmode + mode (lambda only).
        !! Fixed coefficients get unit rows. Per radial point, the angular part
        !!     sum_ij h(i,j) f_k(i,j) f_k'(i,j)
        !!         = 2 Re[A_k A_k' H(k + k') + A_k conj(A_k') H(k - k')]
        !! with f_k = Re/Im(F_k e^(i phi_k)), A_k = F_k/2 (cos) or F_k/(2i) (sin)
        !! and H the 2D discrete transform of h (point_classes). A batch of
        !! radial points forms its classes in parallel, then each thread adds
        !! whole mode columns kk of all its points: every target column of ab,
        !! border and corner belongs to one mode, so no two threads share one.
        !! Harmonic lambda: ab holds the R, Z block, border(g, k) the
        !! R, Z - lambda block and corner(k, k') the lambda block (lambda_only:
        !! corner alone). With a prescribed current chip at the radial points
        !! follows lambda in border and corner (sf_map_border_width columns):
        !! border(g, nl + r) = d2W/dx_g dchip_r after the nl lambda columns, and the
        !! corner's chip block is diagonal. The lambda blocks of two regions do not couple.
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: ab(:, :)
        logical, intent(in) :: lambda_only
        real(dp), intent(out), optional :: border(:, :), corner(:, :)
        real(dp), allocatable :: gcb(:, :, :, :, :), vab(:, :, :, :), tth(:, :), tph(:, :)
        real(dp), allocatable :: work(:)
        integer, allocatable :: sel(:)
        integer :: r, i, u, k, kk, nv, kd, row, nb, nbat, r0, ib, f, flo, fhi
        integer :: ulo, slot, mm, nn, mt, ntt, aa, c
        real(dp), allocatable :: column(:, :, :)
        real(dp) :: diagonal
        nv = merge(1, map%nband, lambda_only)*map%nmode
        kd = (map%degree + 1)*nv - 1
        if (.not. (map%harmonic .and. lambda_only)) ab = 0
        if (map%harmonic) then
            corner = 0
            if (.not. lambda_only) border = 0
        end if
        ulo = merge(9, 1, lambda_only)
        sel = [(u, u=ulo, 10)]
        if (map%barrier) sel = barrier_variables(map)
        if (allocated(map%given)) sel = gvar
        ! fields in the band: R, Z (harmonic), lambda alone, or all three
        flo = merge(3, 1, lambda_only); fhi = merge(2, 3, map%harmonic)
        ! cos/sin(M theta_i), M = 0..2 mpol, and cos/sin(N nfp phi_j), |N| <= 2 ntor
        mt = 2*map%mpol + 1; ntt = 4*map%ntor + 1
        allocate (tth(2*mt, map%ntheta), tph(2*ntt, map%nphi))
        do mm = 0, 2*map%mpol
            tth(1 + mm, :) = cos(mm*map%theta); tth(mt + 1 + mm, :) = sin(mm*map%theta)
        end do
        do nn = -2*map%ntor, 2*map%ntor
            tph(1 + nn + 2*map%ntor, :) = cos(nn*map%nfp*map%phi)
            tph(ntt + 1 + nn + 2*map%ntor, :) = sin(nn*map%nfp*map%phi)
        end do
        nb = min(map%nrad, omp_get_max_threads())
        allocate (gcb(map%nmode, map%nmode, 5, 5, nb), vab(map%nmode, 0:map%degree, 5, nb))
        do r0 = 1, map%nrad, nb
            nbat = min(nb, map%nrad - r0 + 1)
            !$omp parallel default(shared) private(ib, r, work, kk, aa, c, k)
            allocate (work(point_work_size(map, size(sel))))
            !$omp do schedule(dynamic)
            do ib = 1, nbat
                r = r0 + ib - 1
                call point_classes(map, r, sel, tth, tph, gcb(:, :, :, :, ib), work)
                do c = 1, 5
                    do aa = 0, map%degree
                        do k = 1, map%nmode
                            vab(k, aa, c, ib) = map%psi(aa, crho(c), map%m(k), r)
                        end do
                    end do
                end do
            end do
            !$omp end do
            deallocate (work)
            !$omp do schedule(dynamic)
            do kk = 1, map%nmode
                do ib = 1, nbat
                    call add_column(r0 + ib - 1, kk, gcb(:, :, :, :, ib), vab(:, :, :, ib))
                end do
            end do
            !$omp end do
            !$omp end parallel
        end do
        if (allocated(map%current_target)) then
            nn = map%nregion*map%nmode
            allocate (column(map%nbasis, map%nmode, 3))
            !$omp parallel do schedule(dynamic) default(shared) &
            !$omp private(r, column, diagonal, f, k, slot)
            do r = 1, map%nrad
                call chip_column(map, r, column, diagonal)
                corner(nn + r, nn + r) = diagonal
                corner(1:nn, nn + r) = lambda_vector(map, column)
                corner(nn + r, 1:nn) = corner(1:nn, nn + r)
                if (lambda_only) cycle
                do f = SF_R, SF_Z
                    do k = 1, map%nmode
                        do slot = 1, map%nbasis
                            border(sf_map_dof(map, slot, k, f), nn + r) = column(slot, k, f)
                        end do
                    end do
                end do
            end do
            !$omp end parallel do
        end if
        if (map%harmonic) then
            do k = 1, map%nmode
                if (.not. map%fixed(1, k, SF_LAMBDA)) cycle
                do i = k, map%nregion*map%nmode, map%nmode
                    corner(i, :) = 0; corner(:, i) = 0; corner(i, i) = 1
                    if (.not. lambda_only) border(:, i) = 0
                end do
            end do
            if (lambda_only) return
        end if
        do f = merge(3, 1, lambda_only .and. .not. map%harmonic), &
                merge(2, 3, map%harmonic)
            do k = 1, map%nmode
                do slot = 1, map%nbasis
                    if (.not. map%fixed(slot, k, f)) cycle
                    row = index_of(slot, k, f)
                    ab(:, row) = 0
                    do i = 1, min(kd, row - 1)
                        ab(1 + i, row - i) = 0
                    end do
                    ab(1, row) = 1
                    if (map%harmonic) border(row, :) = 0
                end do
            end do
        end do
    contains
        subroutine add_column(r, kk, gc, va)
            !! All columns of mode kk that radial point r adds to: band columns
            !! (slot e + bb, kk, ff) below the diagonal, border and corner
            !! column kk. The class sums over cc are formed once per column,
            !! so each band entry is read and written once per point.
            !! Arguments, not host association: the callers' locals are
            !! OpenMP-private.
            integer, intent(in) :: r, kk
            real(dp), intent(in) :: gc(:, :, :, :), va(:, 0:, :)
            integer, parameter :: cfirst(3) = [1, 3, 5], clast(3) = [2, 4, 5]
            real(dp) :: t(map%nmode, 5), vb, rk(map%nmode)
            integer :: e, ff, f, bb, aa, c, cc, col, row0, k0, k, lo, hi, l0
            e = map%elem(r)
            if (map%harmonic) then
                do k = 1, map%nmode
                    rk(k) = map%rpow(map%m(k), r)
                end do
                l0 = lambda_column(map, r)
                corner(l0 + 1:l0 + map%nmode, l0 + kk) = corner(l0 + 1:l0 + map%nmode, l0 + kk) &
                    + rk*rk(kk)*gc(:, kk, 5, 5)
                if (lambda_only) return
                do c = 1, 4
                    do aa = 0, map%degree
                        row0 = index_of(e + aa, 1, cfield(c))
                        border(row0:row0 + map%nmode - 1, l0 + kk) = &
                            border(row0:row0 + map%nmode - 1, l0 + kk) &
                            + rk(kk)*va(:, aa, c)*gc(:, kk, c, 5)
                    end do
                end do
            end if
            do ff = flo, fhi
                do bb = 0, map%degree
                    col = index_of(e + bb, kk, ff)
                    t = 0
                    do cc = cfirst(ff), clast(ff)
                        vb = map%psi(bb, crho(cc), map%m(kk), r)
                        do c = cfirst(flo), clast(fhi)
                            t(:, c) = t(:, c) + vb*gc(:, kk, c, cc)
                        end do
                    end do
                    do aa = bb, map%degree
                        do f = flo, fhi
                            row0 = index_of(e + aa, 1, f)
                            k0 = max(1, col - row0 + 1)
                            if (k0 > map%nmode) cycle
                            lo = 1 + row0 + k0 - 1 - col; hi = row0 + map%nmode - col
                            if (cfirst(f) == clast(f)) then
                                ab(lo:hi, col) = ab(lo:hi, col) &
                                    + va(k0:, aa, cfirst(f))*t(k0:, cfirst(f))
                            else
                                ab(lo:hi, col) = ab(lo:hi, col) &
                                    + va(k0:, aa, cfirst(f))*t(k0:, cfirst(f)) &
                                    + va(k0:, aa, clast(f))*t(k0:, clast(f))
                            end if
                        end do
                    end do
                end do
            end do
        end subroutine

        pure integer function index_of(s, k2, f2)
            integer, intent(in) :: s, k2, f2
            if (lambda_only .and. .not. map%harmonic) then
                index_of = (s - 1)*map%nmode + k2
            else
                index_of = sf_map_dof(map, s, k2, f2)
            end if
        end function
    end subroutine

    pure integer function point_work_size(map, nsel) result(n)
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: nsel
        integer :: np, mt, ntt
        np = nsel*(nsel + 1)/2
        mt = 2*map%mpol + 1; ntt = 4*map%ntor + 1
        ! v, hp, stage 1 and its transpose, stage 2
        n = map%ntheta*map%nphi*(10 + np) + 2*2*mt*map%nphi*np + 2*ntt*2*mt*np
    end function

    subroutine point_classes(map, r, sel, tth, tph, gc, work)
        !! gc(k, k', c, c'): the weighted angular sums of one radial point,
        !! summed over the local variables of the classes c, c'. With
        !! A_u(k) = a_u(k) i^q_u, a_u real, and H the transform of h_uu',
        !!     sum_ij h f_k f_k' = 2 a_u(k) a_u'(k') [Re(i^(q+q') H(k + k'))
        !!                                          + Re(i^(q-q') H(k - k'))].
        !! H for all pairs is two dgemm, theta then phi, with one transpose.
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: r, sel(:)
        real(dp), intent(in) :: tth(:, :), tph(:, :)
        real(dp), intent(out) :: gc(:, :, :, :)
        real(dp), intent(inout), target :: work(:)
        real(dp), pointer :: v(:, :, :), hp(:, :, :), u1(:, :, :), x(:, :, :), y(:, :)
        real(dp) :: a(map%nmode, 0:1, 3), h(55), w, jac, g(10), darea, weight, ar(map%nmode, 10)
        real(dp) :: gb(5), hb(15), hg(28), pr, v_rho, coeff, sv
        real(dp), allocatable :: dj(:, :, :), dc(:, :)
        complex(dp), allocatable :: full(:, :)
        integer, allocatable :: jvar(:)
        logical :: adiabatic
        real(dp) :: re, im
        real(dp) :: pa(-2*map%ntor:2*map%ntor, -2*map%mpol:2*map%mpol, 0:1, 0:1)
        real(dp) :: pb(-2*map%ntor:2*map%ntor, -2*map%mpol:2*map%mpol, 0:1, 0:1)
        integer :: first(0:map%mpol), nlo, nhi, o1, o2, odds, half
        integer :: qu(10, 0:1), nsel, np, mt, ntt, i, j, pu, puu, u, uu, p, k, kk, c, cc
        integer :: o, mm, nn
        nsel = size(sel); np = nsel*(nsel + 1)/2
        mt = 2*map%mpol + 1; ntt = 4*map%ntor + 1
        o = 0
        v(1:map%ntheta, 1:map%nphi, 1:10) => work(o + 1:); o = o + map%ntheta*map%nphi*10
        hp(1:map%ntheta, 1:map%nphi, 1:np) => work(o + 1:); o = o + map%ntheta*map%nphi*np
        u1(1:2*mt, 1:map%nphi, 1:np) => work(o + 1:); o = o + 2*mt*map%nphi*np
        x(1:map%nphi, 1:2*mt, 1:np) => work(o + 1:); o = o + 2*map%nphi*mt*np
        y(1:2*ntt, 1:2*mt*np) => work(o + 1:)
        call radial_state(map, r, a)
        call point_fields(map, a, v)
        darea = 4*pi**2/(map%ntheta*map%nphi)
        weight = map%wrad(r)*darea
        adiabatic = map%gamma > 0 .and. .not. map%barrier .and. .not. allocated(map%given)
        pr = map%pres(r); v_rho = 0
        if (adiabatic) then
            v_rho = darea*sum(v(:, :, 1)*(v(:, :, 2)*v(:, :, 7) - v(:, :, 3)*v(:, :, 6)))
            pr = map%mass(r)/(v_rho/(2*map%rho(r)))**map%gamma
        end if
        do j = 1, map%nphi
            do i = 1, map%ntheta
                if (map%barrier) then
                    call sf_point_barrier_hessian(v(i, j, 1), v(i, j, 2), v(i, j, 3), &
                        v(i, j, 6), v(i, j, 7), w, jac, gb(1), gb(2), gb(3), gb(4), gb(5), &
                        hb(1), hb(2), hb(3), hb(4), hb(5), hb(6), hb(7), hb(8), hb(9), &
                        hb(10), hb(11), hb(12), hb(13), hb(14), hb(15))
                    p = 0; h = 0
                    do pu = 1, 5
                        do puu = 1, pu
                            p = p + 1
                            h(bvar(puu) + bvar(pu)*(bvar(pu) - 1)/2) = hb(p)
                        end do
                    end do
                else if (allocated(map%given)) then
                    call sf_given_hessian(v(i, j, 1), v(i, j, 2), v(i, j, 3), v(i, j, 4), &
                        v(i, j, 6), v(i, j, 7), v(i, j, 8), map%given(i, j, 1, r), &
                        map%given(i, j, 2, r), map%given(i, j, 3, r), pr, map%mu0, w, &
                        jac, g(1), g(2), g(3), g(4), g(5), g(6), g(7), hg(1), hg(2), hg(3), &
                        hg(4), hg(5), hg(6), hg(7), hg(8), hg(9), hg(10), hg(11), hg(12), &
                        hg(13), hg(14), hg(15), hg(16), hg(17), hg(18), hg(19), hg(20), &
                        hg(21), hg(22), hg(23), hg(24), hg(25), hg(26), hg(27), hg(28))
                    p = 0; h = 0
                    do pu = 1, 7
                        do puu = 1, pu
                            p = p + 1
                            h(gvar(puu) + gvar(pu)*(gvar(pu) - 1)/2) = hg(p)
                        end do
                    end do
                else if (allocated(map%hot)) then
                    call hot_hessian(hot_point(map%hot, map%hot_pres(r), v(i, j, :), map%phip(r), &
                        map%chip(r), pr, map%mu0), v(i, j, :), map%phip(r), map%chip(r), &
                        map%mu0, h)
                else
                    call sf_point_hessian(v(i, j, 1), v(i, j, 2), v(i, j, 3), v(i, j, 4), &
                        v(i, j, 5), v(i, j, 6), v(i, j, 7), v(i, j, 8), v(i, j, 9), &
                        v(i, j, 10), map%phip(r), map%chip(r), pr, map%mu0, &
                        w, jac, g(1), g(2), g(3), g(4), g(5), g(6), g(7), g(8), g(9), &
                        g(10), h(1), h(2), h(3), h(4), h(5), h(6), h(7), h(8), h(9), h(10), &
                        h(11), h(12), h(13), h(14), h(15), h(16), h(17), h(18), h(19), h(20), &
                        h(21), h(22), h(23), h(24), h(25), h(26), h(27), h(28), h(29), h(30), &
                        h(31), h(32), h(33), h(34), h(35), h(36), h(37), h(38), h(39), h(40), &
                        h(41), h(42), h(43), h(44), h(45), h(46), h(47), h(48), h(49), h(50), &
                        h(51), h(52), h(53), h(54), h(55))
                end if
                if (allocated(map%frame)) call hessian_from_frame(map%frame(:, j), h)
                p = 0
                do puu = 1, nsel
                    do pu = 1, puu
                        p = p + 1
                        hp(i, j, p) = h(sel(pu) + sel(puu)*(sel(puu) - 1)/2)
                    end do
                end do
            end do
        end do
        call dgemm('N', 'N', 2*mt, map%nphi*np, map%ntheta, 1.0_dp, tth, 2*mt, hp, &
            map%ntheta, 0.0_dp, u1, 2*mt)
        do p = 1, np
            x(:, :, p) = transpose(u1(:, :, p))
        end do
        call dgemm('N', 'N', 2*ntt, 2*mt*np, map%nphi, 1.0_dp, tph, 2*ntt, x, map%nphi, &
            0.0_dp, y, 2*ntt)
        do u = 1, 10
            qu(u, 0) = utheta(u) + uphi(u) + merge(0, 3, ufield(u) == SF_R)
            qu(u, 1) = qu(u, 0) + 3
            do k = 1, map%nmode
                ar(k, u) = 0.5_dp*real(map%m(k), dp)**utheta(u) &
                    *real(-map%n(k)*map%nfp, dp)**uphi(u)
            end do
        end do
        do mm = map%mpol, 0, -1
            first(mm) = merge(1, 1 + map%ntor + 1 + (mm - 1)*(2*map%ntor + 1), mm == 0)
        end do
        ! every ordered pair (u, u') adds its own block: the transpose of
        ! pair (u, u') is pair (u', u) at the conjugate H, so no block is
        ! transposed and every sum runs down contiguous columns
        gc = 0
        odds = merge(1, 0, map%asymmetric); half = map%nmode/(1 + odds)
        do puu = 1, nsel
            do pu = 1, nsel
                p = min(pu, puu) + max(pu, puu)*(max(pu, puu) - 1)/2
                u = sel(pu); uu = sel(puu)
                c = uclass(u); cc = uclass(uu)
                ! pa(N, M) = Re(i^(q+q') H(M, N)), pb(N, M) = Re(i^(q-q') H(M, N))
                do mm = -2*map%mpol, 2*map%mpol
                    do nn = -2*map%ntor, 2*map%ntor
                        call lookup(mm, nn, re, im)
                        do o2 = 0, odds
                            do o1 = 0, odds
                                pa(nn, mm, o1, o2) = pick(modulo(qu(u, o1) + qu(uu, o2), 4), re, im)
                                pb(nn, mm, o1, o2) = pick(modulo(qu(u, o1) - qu(uu, o2), 4), re, im)
                            end do
                        end do
                    end do
                end do
                ! modes come in blocks of one m with contiguous n
                do kk = 1, map%nmode
                    o2 = map%odd(kk)
                    do o1 = 0, odds
                        do mm = 0, map%mpol
                            k = first(mm) + o1*half
                            nlo = map%n(k); nhi = map%ntor
                            gc(k:k + nhi - nlo, kk, c, cc) = gc(k:k + nhi - nlo, kk, c, cc) &
                                + 2*weight*ar(kk, uu)*ar(k:k + nhi - nlo, u) &
                                *(pa(nlo + map%n(kk):nhi + map%n(kk), mm + map%m(kk), o1, o2) &
                                + pb(nlo - map%n(kk):nhi - map%n(kk), mm - map%m(kk), o1, o2))
                        end do
                    end do
                end do
            end do
        end do
        if (adiabatic .and. sel(1) < 9 .and. pr /= 0) then
            ! Rank-1 adiabatic stiffening at radial point r:
            ! (wrad gamma p_r / v_rho) (dv_rho/dx)(dv_rho/dx)^T inside the band block.
            allocate (dj(map%ntheta, map%nphi, 10), dc(map%nmode, 4), &
                full(-map%mpol:map%mpol, -map%ntor:map%ntor))
            do j = 1, map%nphi
                do i = 1, map%ntheta
                    call sf_point_gradient(v(i, j, 1), v(i, j, 2), v(i, j, 3), v(i, j, 4), &
                        v(i, j, 5), v(i, j, 6), v(i, j, 7), v(i, j, 8), v(i, j, 9), v(i, j, 10), &
                        0.0_dp, 0.0_dp, -1.0_dp, 1.0_dp, w, jac, dj(i, j, 1), dj(i, j, 2), &
                        dj(i, j, 3), dj(i, j, 4), dj(i, j, 5), dj(i, j, 6), dj(i, j, 7), &
                        dj(i, j, 8), dj(i, j, 9), dj(i, j, 10))
                end do
                if (allocated(map%frame)) call from_frame(map%frame(:, j), dj(:, j, :))
            end do
            dc = 0
            jvar = barrier_variables(map)
            do pu = 1, size(jvar)
                u = jvar(pu)
                call analyse(map, dj(:, :, u), map%mpol, map%ntor, full)
                c = uclass(u)
                do k = 1, map%nmode
                    if (ufield(u) == SF_R) then
                        sv = real(factor(map, u, k)*full(map%m(k), map%n(k)))
                    else
                        sv = aimag(factor(map, u, k)*full(map%m(k), map%n(k)))
                    end if
                    dc(k, c) = dc(k, c) + darea*sv
                end do
            end do
            coeff = map%wrad(r)*map%gamma*pr/v_rho
            do cc = 1, 4
                do c = 1, 4
                    do kk = 1, map%nmode
                        gc(:, kk, c, cc) = gc(:, kk, c, cc) + coeff*dc(:, c)*dc(kk, cc)
                    end do
                end do
            end do
        end if
    contains
        pure subroutine lookup(m0, n0, re, im)
            !! H(M, N') of pair p; H(-K) = conj(H(K)).
            integer, intent(in) :: m0, n0
            real(dp), intent(out) :: re, im
            integer :: mc, ms2, nc, nsn
            if (m0 >= 0) then
                mc = 1 + m0; nc = 1 + n0 + 2*map%ntor
                ms2 = mt + mc; nsn = ntt + nc
                re = y(nc, mc + 2*mt*(p - 1)) + y(nsn, ms2 + 2*mt*(p - 1))
                im = y(nc, ms2 + 2*mt*(p - 1)) - y(nsn, mc + 2*mt*(p - 1))
            else
                mc = 1 - m0; nc = 1 - n0 + 2*map%ntor
                ms2 = mt + mc; nsn = ntt + nc
                re = y(nc, mc + 2*mt*(p - 1)) + y(nsn, ms2 + 2*mt*(p - 1))
                im = -(y(nc, ms2 + 2*mt*(p - 1)) - y(nsn, mc + 2*mt*(p - 1)))
            end if
        end subroutine

        pure real(dp) function pick(sq, re, im)
            !! Re(i^sq (re + i im))
            integer, intent(in) :: sq
            real(dp), intent(in) :: re, im
            select case (sq)
            case (0); pick = re
            case (1); pick = -im
            case (2); pick = -re
            case default; pick = im
            end select
        end function
    end subroutine

    subroutine sf_map_eliminate_lambda(map, status)
        !! W is quadratic in lambda at fixed R, Z: one Newton step on lambda is
        !! its exact minimiser (two steps remove the roundoff of the first).
        !! With a prescribed current W_I is a positive definite quadratic in
        !! (lambda, chip) (the Gram form of gen/gen_spline_fourier_map.f90),
        !! minimised jointly in the same way. An anisotropic pressure adds terms of
        !! higher order: the steps go on until rounding ends the fall of the gradient.
        type(sf_map_t), intent(inout) :: map
        integer, intent(out) :: status
        real(dp), allocatable :: ab(:, :), g(:, :, :), rhs(:), corner(:, :), gchip(:)
        real(dp) :: energy, size_of, last
        integer :: n, kd, info, it, slot, k, nm, nb, nl
        logical :: current
        current = allocated(map%current_target)
        status = SF_BAD_INPUT
        if (current .and. .not. map%harmonic) return
        nm = map%nmode; nl = map%nregion*nm; nb = sf_map_border_width(map)
        n = map%nbasis*nm
        kd = (map%degree + 1)*nm - 1
        if (map%harmonic) then
            allocate (ab(1, 1), corner(nb, nb))
        else
            allocate (ab(kd + 1, n))
        end if
        allocate (g(map%nbasis, nm, 3), rhs(max(n, nb)), gchip(map%nrad))
        gchip = 0; last = huge(1.0_dp)
        do it = 1, merge(20, 2, allocated(map%hot))
            if (current) then
                call sf_map_energy(map, energy, status, gradient=g, gchip=gchip)
            else
                call sf_map_energy(map, energy, status, gradient=g)
            end if
            if (status /= SF_OK) return
            size_of = norm2([norm2(g(:, :, SF_LAMBDA)), norm2(gchip)])
            if (it > 2 .and. size_of > 0.1_dp*last) exit
            last = size_of
            if (map%harmonic) then
                call sf_map_hessian(map, ab, .true., corner=corner)
                rhs(1:nl) = -lambda_vector(map, g)
                if (current) rhs(nl + 1:nb) = -gchip
                call dposv('L', nb, 1, corner, nb, rhs, nb, info)
                if (info /= 0) then
                    status = SF_SINGULAR
                    return
                end if
                call add_lambda(map, map%y, rhs)
                if (current) map%chip = map%chip + rhs(nl + 1:nb)
                cycle
            end if
            call sf_map_hessian(map, ab, .true.)
            do slot = 1, map%nbasis
                do k = 1, map%nmode
                    rhs((slot - 1)*map%nmode + k) = -g(slot, k, SF_LAMBDA)
                end do
            end do
            call dpbsv('L', n, kd, 1, ab, kd + 1, rhs, n, info)
            if (info /= 0) then
                status = SF_SINGULAR
                return
            end if
            do slot = 1, map%nbasis
                do k = 1, map%nmode
                    map%y(slot, k, SF_LAMBDA) = map%y(slot, k, SF_LAMBDA) &
                        + rhs((slot - 1)*map%nmode + k)
                end do
            end do
        end do
        if (current) call current_iota(map)
        status = SF_OK
    end subroutine

    subroutine current_iota(map)
        !! profile's iota from the eliminated chip, for sf_map_point and the
        !! export: in every region the cubic Hermite in s through iota_r = chip_r/phip_r
        !! at the radial points, with the slopes of the polynomial in s through
        !! the points of their element, continued to both ends of the region
        !! by its first and last element. At an interface iota steps over the width gap,
        !! because the knots have to increase.
        type(sf_map_t), intent(inout) :: map
        real(dp), parameter :: gap = 1e-12_dp
        real(dp), dimension(map%nrad + 2*map%nregion) :: knots, values, slopes
        real(dp) :: ends(0:map%nregion), s(map%ngauss), iota(map%ngauss), wv(map%ngauss), &
            wd(map%ngauss)
        integer :: e, g, r0, ng, region, at
        ng = map%ngauss
        ends(0) = 0; ends(map%nregion) = 1; ends(1:map%nregion - 1) = map%interfaces**2
        do e = 1, map%nelem
            r0 = map%first(e) - 1
            if (map%first(e + 1) - 1 == r0) cycle
            region = map%region(r0 + 1)
            at = r0 + 2*region - 1
            s = map%rho(r0 + 1:r0 + ng)**2
            iota = map%chip(r0 + 1:r0 + ng)/map%phip(r0 + 1:r0 + ng)
            do g = 1, ng
                call lagrange_deriv_weights(ng, s(g), s, wd)
                knots(at + g) = s(g); values(at + g) = iota(g)
                slopes(at + g) = dot_product(wd, iota)
            end do
            if (r0 == 0) then
                call continue_to(at, ends(0))
            else if (map%region(r0) < region) then
                call continue_to(at, ends(region - 1))
            end if
            if (r0 + ng == map%nrad) then
                call continue_to(at + ng + 1, ends(region))
            else if (map%region(r0 + ng + 1) > region) then
                call continue_to(at + ng + 1, ends(region)*(1 - gap))
            end if
        end do
        if (allocated(map%profile%iota_step)) map%profile%iota_step = 0
        call map%profile%set_hermite_iota(knots, values, slopes)
    contains
        subroutine continue_to(k, x)
            integer, intent(in) :: k
            real(dp), intent(in) :: x
            knots(k) = x
            call lagrange_weights(ng, x, s, wv)
            call lagrange_deriv_weights(ng, x, s, wd)
            values(k) = dot_product(wv, iota); slopes(k) = dot_product(wd, iota)
        end subroutine
    end subroutine

    subroutine sf_map_solve(map, tolerance, max_iterations, report, status, verbose, &
                            boundary, gradient_scale)
        !! Newton with lambda at its exact minimum before every step, so the
        !! joint step on the gradient (g_X, 0) is the Newton step of the
        !! reduced energy min_lambda W. The step solves (H + delta diag(H_XX))
        !! d = -g: band Cholesky of the R, Z (and spline lambda) block, and for
        !! harmonic lambda the Schur complement of its border. delta follows
        !! the inertia_newton_t policy (raised on a failed factor or a rejected
        !! ratio test, or a trial that folds by sf_map_fold_check). Converged
        !! when |g| <= tolerance |g_0|, with the harmonic lambda after an undamped step or
        !! at an indefinite Hessian only (a damped step leaves the soft directions
        !! unsolved, however small |g| is there), or when three
        !! successive steps change W by less than its roundoff band, with the
        !! harmonic lambda only where the undamped step gains no ulp of W, folds or
        !! has an indefinite Hessian, while
        !! |g| <= sqrt(tolerance) |g_0|. A stationary state is a minimum only
        !! where the Hessian is positive definite (Nocedal and Wright, Theorem
        !! 2.4): its Cholesky factor at delta = 0 in the last step certifies
        !! that, and where that factor failed the inertia of the exact Hessian
        !! at the returned state decides (sf_map_inertia); k > 0 negative
        !! directions end with SF_NO_MINIMUM. Three steps inside the roundoff
        !! band of W with |g| above that bound end the same way, with the
        !! inertia there, instead of raising the shift without end; with k = 0
        !! when the undamped Newton step folds (report%fold_limited), else
        !! with SF_NOT_CONVERGED. With boundary (free boundary) the
        !! gradient carries the exterior force on the unfixed boundary
        !! coefficients, the Hessian its approximate derivative, and a step is
        !! accepted when it lowers |g| (the exterior energy is not evaluated).
        type(sf_map_t), intent(inout) :: map
        real(dp), intent(in) :: tolerance
        integer, intent(in) :: max_iterations
        type(sf_map_report_t), intent(out) :: report
        integer, intent(out) :: status
        logical, intent(in), optional :: verbose
        class(sf_boundary_force_t), intent(inout), optional :: boundary
        ! converged at |g| <= tolerance gradient_scale (default |g_0|)
        real(dp), intent(in), optional :: gradient_scale
        type(inertia_newton_t) :: opt
        real(dp), allocatable :: ab(:, :), fac(:, :), diag(:), g(:, :, :), gv(:), d(:)
        real(dp), allocatable :: y0(:, :, :), border(:, :), corner(:, :), schur(:, :)
        real(dp), allocatable :: ay(:, :), dl(:), hb(:, :), tgauge(:, :)
        real(dp), allocatable :: kz(:, :)
        integer, allocatable :: gidx(:), hpos(:)
        integer :: keep
        real(dp) :: energy, trial, gnorm, gtrial, delta, predicted, t0, bound, gprev
        ! bordered parameter: dF/dp (fp, ev), its solve e, el, constraint c,
        ! weight wp = |dF/dp| of c in the merit sqrt(|g|^2 + (wp c)^2)
        real(dp), allocatable :: fp(:, :, :), ev(:), e(:), el(:)
        real(dp) :: cnow, ctrial, wp, dpar, gd, ge, merit, mtrial, pfix
        logical :: bord
        integer :: n, kd, info, it, slot, k, f, attempt, local, stalled, nm, nb, i, j, gi, gj
        logical :: talk, accepted, folded
        ! fixed boundary: the delta = 0 factor of this and of the last accepted
        ! step failed, and the delta = 0 trial of this step folded
        logical :: indefinite_now, last_indefinite, newton_folded, floor_first, settles, spent
        talk = .false.
        ! the harmonic lambda fixes the angle, so the Newton steps end undamped. A free lambda
        ! leaves the curved valley of relabelling, where only W decides
        settles = map%harmonic .and. .not. present(boundary)
        indefinite_now = .false.; last_indefinite = .false.; newton_folded = .false.
        if (present(verbose)) talk = verbose
        status = SF_BAD_INPUT
        if (any(map%relaxed)) return ! solved by milca_spline_fourier_trust
        if (present(boundary) .and. .not. map%harmonic) return
        nm = map%nmode; nb = sf_map_border_width(map)
        n = map%nbasis*map%nband*nm
        kd = (map%degree + 1)*map%nband*nm - 1
        allocate (ab(kd + 1, n), fac(kd + 1, n), diag(n), g(map%nbasis, nm, 3))
        allocate (gv(n), d(n))
        if (map%harmonic) allocate (border(n, nb), corner(nb, nb), schur(nb, nb), &
            ay(n, nb), dl(nb))
        if (.not. map%harmonic) allocate (dl(1))
        call sf_map_fold_check(map, folded, bound)
        status = SF_FOLDED
        if (folded) return
        t0 = wall_seconds()
        call sf_map_eliminate_lambda(map, status)
        report%lambda_solves = 1
        if (status /= SF_OK) return
        call sf_map_energy(map, energy, status, gradient=g)
        if (status == SF_OK .and. present(boundary)) call boundary%force(map, g, status)
        report%energy_s = report%energy_s + wall_seconds() - t0
        if (status /= SF_OK) return
        ! bordered: p solved from c = c(x) - p = 0 at the start as in every trial
        if (status == SF_OK .and. present(boundary)) then
            if (boundary%bordered) then
                call boundary%constraint(map, pfix, status)
                if (status == SF_OK .and. pfix /= 0) then
                    call boundary%shift_parameter(pfix)
                    call sf_map_energy(map, energy, status, gradient=g)
                    if (status == SF_OK) call boundary%force(map, g, status)
                end if
                if (status /= SF_OK) return
            end if
        end if
        gnorm = norm2(g)
        if (present(boundary)) then
            if (.not. allocated(map%gauge_ref)) call sf_map_set_gauge(map)
            call sf_gauge_basis(map, tgauge, gidx, keep)
            gnorm = gauge_norm(map, g, tgauge, gidx, keep)
        end if
        report%initial_gradient = gnorm
        if (present(gradient_scale)) report%initial_gradient = gradient_scale
        bord = .false.; cnow = 0; wp = 0; dpar = 0
        if (present(boundary)) bord = boundary%bordered
        if (bord) then
            call boundary%constraint(map, cnow, status)
            if (status /= SF_OK) return
            allocate (fp, mold=g); allocate (ev(n), e(n), el(size(dl)))
        end if
        delta = 0
        stalled = 0
        do it = 1, max_iterations
            report%iterations = it - 1
            report%energy = energy; report%gradient = gnorm
            if (talk) print '(a,i4,es24.15,2es11.3)', 'spline-Fourier Newton ', it - 1, &
                energy, gnorm/max(tiny(1.0_dp), report%initial_gradient), delta
            if (gnorm <= tolerance*report%initial_gradient .and. abs(cnow) <= tolerance .and. &
                (.not. settles .or. last_indefinite .or. .not. report%damping > 0)) then
                status = SF_OK
                call second_order()
                return
            end if
            indefinite_now = .false.; newton_folded = .false.
            t0 = wall_seconds()
            if (map%harmonic) then
                call sf_map_hessian(map, ab, .false., border, corner)
            else
                call sf_map_hessian(map, ab, .false.)
            end if
            if (present(boundary)) then
                if (.not. allocated(hb)) allocate (hb(2*nm, 2*nm))
                call boundary%stiffness(map, hb, local)
                if (local /= SF_OK) then
                    status = local
                    return
                end if
                do j = 1, 2*nm
                    gj = sf_map_dof(map, map%nbasis, mod(j - 1, nm) + 1, merge(SF_R, SF_Z, j <= nm))
                    do i = 1, 2*nm
                        gi = sf_map_dof(map, map%nbasis, mod(i - 1, nm) + 1, merge(SF_R, SF_Z, i <= nm))
                        if (gi >= gj) ab(1 + gi - gj, gj) = ab(1 + gi - gj, gj) &
                            + 0.5_dp*(hb(i, j) + hb(j, i))
                    end do
                end do
                ! the discrete exterior force is a gradient only up to its
                ! quadrature error: the antisymmetric rest of its exact
                ! Jacobian, in the gauge variables, enters by refinement
                if (.not. allocated(hpos)) then
                    allocate (hpos(n)); hpos = 0
                    do i = 1, 2*nm
                        hpos(sf_map_dof(map, map%nbasis, mod(i - 1, nm) + 1, &
                            merge(SF_R, SF_Z, i <= nm))) = i
                    end do
                end if
                kz = 0.5_dp*(hb(hpos(gidx), hpos(gidx)) - transpose(hb(hpos(gidx), hpos(gidx))))
                kz = matmul(transpose(tgauge), matmul(kz, tgauge))
                kz(keep + 1:, :) = 0; kz(:, keep + 1:) = 0
            end if
            report%hessian_s = report%hessian_s + wall_seconds() - t0
            diag = ab(1, :)
            do slot = 1, map%nbasis
                do f = 1, map%nband
                    do k = 1, nm
                        gv(sf_map_dof(map, slot, k, f)) = g(slot, k, f)
                    end do
                end do
            end do
            if (present(boundary)) then
                call gauge_band(ab, gv, kd, tgauge, gidx, keep, border)
                diag = ab(1, :)
            end if
            if (bord) then
                ! dF/dp changes slowly with the map: once per solve, the merit
                ! test guards the steps it makes inexact
                if (it == 1) then
                    call boundary%parameter_terms(map, fp, local)
                    if (local /= SF_OK) then
                        status = local
                        return
                    end if
                end if
                wp = gauge_norm(map, fp, tgauge, gidx, keep)
                do slot = 1, map%nbasis
                    do f = 1, map%nband
                        do k = 1, nm
                            ev(sf_map_dof(map, slot, k, f)) = fp(slot, k, f)
                        end do
                    end do
                end do
                ev(gidx) = matmul(transpose(tgauge), ev(gidx))
            end if
            merit = sqrt(gnorm**2 + (wp*cnow)**2)
            delta = 0
            ! free boundary: after a damped step start at a third of its
            ! shift, and after a rejected decrease return to that shift
            ! before raising it (raising from the rejected value made the
            ! shift oscillate for 30 steps on the CTH-like deck)
            if (present(boundary)) delta = opt%delta_last/3
            accepted = .false.; floor_first = .false.; spent = .false.
            do attempt = 1, 60
                t0 = wall_seconds()
                fac = ab
                ! the shift scales |diag|: the exterior stiffness can make a
                ! boundary diagonal negative, and diag (1 + delta) keeps it so
                fac(1, :) = diag + delta*abs(diag)
                call dpbtrf('L', n, kd, fac, kd + 1, info)
                report%factorizations = report%factorizations + 1
                if (info == 0 .and. map%harmonic) then
                    ! S = C - B^T A^-1 B of the harmonic lambda border
                    ay = border
                    call dpbtrs('L', n, kd, nb, fac, kd + 1, ay, n, info)
                    schur = corner
                    call dgemm('T', 'N', nb, nb, n, -1.0_dp, border, n, ay, n, 1.0_dp, schur, nb)
                    if (info == 0) call dpotrf('L', nb, schur, nb, info)
                end if
                d = -gv
                if (info == 0) call solve_into(d, dl, info)
                if (info == 0 .and. bord) then
                    e = ev
                    call solve_into(e, el, info)
                end if
                report%factor_s = report%factor_s + wall_seconds() - t0
                if (info /= 0) then
                    if (.not. delta > 0) indefinite_now = .true.
                    if (talk) print '(a,i3,es12.4,a,i0)', '  trial ', attempt, delta, &
                        ' not positive definite at ', info
                    delta = raised_delta(delta)
                    cycle
                end if
                ! model decrease with the undamped H: -g.d/2 + delta d.diag.d/2
                predicted = -0.5_dp*dot_product(gv, d) + 0.5_dp*delta*sum(abs(diag)*d**2)
                ! a gradient that stalls is at its roundoff floor only when the
                ! undamped step has nothing left to gain: damped steps gain as
                ! little while the boundary still moves by 0.1 mm a step
                report%at_floor = .not. delta > 0 .and. predicted <= &
                    opt%roundoff_band*epsilon(1.0_dp)*abs(energy)
                if (attempt == 1) floor_first = report%at_floor
                if (attempt == 1) spent = predicted <= epsilon(1.0_dp)*abs(energy)
                if (present(boundary)) d(gidx) = matmul(tgauge, d(gidx))
                y0 = map%y
                if (bord) then
                    ! dx = d - e dp, c + c_x.dx - dp = 0
                    e(gidx) = matmul(tgauge, e(gidx))
                    gd = constraint_slope(d, dl); ge = constraint_slope(e, el)
                    map%y = y0
                    dpar = (cnow + gd)/(1 + ge)
                    d = d - dpar*e
                    dl = dl - dpar*el
                    call boundary%shift_parameter(dpar)
                end if
                call add_step(map, d)
                if (map%harmonic) call add_lambda(map, map%y, dl)
                t0 = wall_seconds()
                call sf_map_eliminate_lambda(map, local)
                report%lambda_solves = report%lambda_solves + 1
                ! c = c(x) - p is solved for p at the trial map, so the step
                ! vanishes with the shift and the merit is |g| on c = 0. The
                ! linear dp tends to c instead, and where that correction
                ! alone raises the merit no shift is accepted (CTH-like deck
                ! at zero current from its own boundary: 63 Newton steps
                ! rejected after 60 trials each).
                pfix = 0
                if (local == SF_OK .and. bord) then
                    call boundary%constraint(map, pfix, local)
                    if (local == SF_OK) call boundary%shift_parameter(pfix)
                end if
                trial = huge(1.0_dp); gtrial = huge(1.0_dp)
                if (local == SF_OK) then
                    call sf_map_energy(map, trial, local, gradient=g)
                    if (local == SF_OK .and. present(boundary)) &
                        call boundary%force(map, g, local)
                    if (local == SF_OK) gtrial = norm2(g)
                    if (local == SF_OK .and. present(boundary)) &
                        gtrial = gauge_norm(map, g, tgauge, gidx, keep)
                end if
                report%energy_s = report%energy_s + wall_seconds() - t0
                ! a map that folds between the quadrature points is no candidate
                if (local == SF_OK) then
                    t0 = wall_seconds()
                    call sf_map_fold_check(map, folded, bound)
                    report%fold_s = report%fold_s + wall_seconds() - t0
                    if (folded) then
                        local = SF_FOLDED
                        report%folded_trials = report%folded_trials + 1
                    end if
                end if
                ! the undamped Newton step leaves the unfolded maps (J <= 0 at a
                ! quadrature point or between them)
                if (local /= SF_OK .and. .not. delta > 0) newton_folded = .true.
                ctrial = 0
                if (local == SF_OK .and. bord) call boundary%constraint(map, ctrial, local)
                mtrial = sqrt(gtrial**2 + (wp*ctrial)**2)
                if (local == SF_OK .and. present(boundary)) then
                    accepted = mtrial < merit
                else if (local == SF_OK) then
                    accepted = inertia_newton_accept(opt, energy, trial, predicted, gnorm, gtrial)
                    ! the gradients still resolve a change that W does not, and along a
                    ! curved valley |g| rises in a good step
                    if (settles .and. predicted <= opt%roundoff_band*epsilon(1.0_dp)*abs(energy)) &
                        accepted = accepted .or. gradient_decrease() >= opt%eta_accept*predicted
                end if
                if (talk) print '(a,i3,4es12.4,l2)', '  trial ', attempt, delta, predicted, &
                    energy - trial, gtrial, accepted
                if (accepted) exit
                map%y = y0
                if (bord) call boundary%shift_parameter(-dpar - pfix)
                delta = raised_delta(delta)
            end do
            if (.not. accepted) then
                call sf_map_energy(map, energy, status, gradient=g)
                status = SF_NOT_CONVERGED
                report%at_floor = floor_first
                ! free boundary at the roundoff floor of its gradient
                if (present(boundary) .and. report%at_floor .and. &
                    gnorm <= sqrt(tolerance)*report%initial_gradient) status = SF_OK
                if (status == SF_OK .and. map%gamma > 0) call sf_map_adiabatic_pressure(map, local)
                report%fold_limited = newton_folded
                if (.not. present(boundary)) call no_minimum()
                return
            end if
            ! the last shift used survives an undamped step, as in IPOPT: from delta_first every
            ! soft direction costs ten steps again
            if (.not. settles .or. delta > 0) opt%delta_last = delta
            last_indefinite = indefinite_now
            report%fold_limited = newton_folded
            if (present(boundary)) then
                report%boundary_step_previous = report%boundary_step
                report%boundary_step_previous_damping = report%boundary_step_damping
                report%boundary_step = boundary_normal_step(map, y0)
                report%boundary_step_damping = delta
            end if
            stalled = merge(stalled + 1, 0, max(energy - trial, predicted) <= &
                opt%roundoff_band*epsilon(1.0_dp)*abs(energy) .and. &
                (.not. settles .or. spent .or. indefinite_now .or. newton_folded))
            gprev = gnorm
            energy = trial; gnorm = gtrial; cnow = ctrial
            ! the step moves the boundary normal to itself, which bunches its
            ! points where it moves far (CTH-like deck at zero current from
            ! its own boundary: |x_theta| 2.5e-4 against a mean of 0.15, then
            ! a fold). When the spacing relative to the reference has drifted
            ! by a factor 2, the angle is remapped to the reference density.
            ! Relabelling is no exact symmetry of the harmonic lambda, so it
            ! happens at accepted states only, not in every trial.
            if (present(boundary)) then
                if (sf_gauge_quality(map) < 0.5_dp) then
                    y0 = map%y
                    call sf_gauge_retract(map)
                    call sf_map_fold_check(map, folded, bound)
                    local = SF_FOLDED
                    if (.not. folded) call sf_map_eliminate_lambda(map, local)
                    pfix = 0
                    if (local == SF_OK .and. bord) then
                        call boundary%constraint(map, pfix, local)
                        if (local == SF_OK) call boundary%shift_parameter(pfix)
                    end if
                    if (local == SF_OK) then
                        call sf_map_energy(map, energy, local, gradient=g)
                        if (local == SF_OK) call boundary%force(map, g, local)
                    end if
                    if (local /= SF_OK) then
                        map%y = y0
                        if (bord) call boundary%shift_parameter(-pfix)
                        call sf_map_eliminate_lambda(map, local)
                        call sf_map_energy(map, energy, local, gradient=g)
                        call boundary%force(map, g, local)
                    end if
                    if (bord) call boundary%constraint(map, cnow, local)
                    report%remaps = report%remaps + 1
                    if (talk) print '(a,f7.3)', '  angle remapped, spacing quality ', sf_gauge_quality(map)
                end if
                call sf_gauge_basis(map, tgauge, gidx, keep)
                gnorm = gauge_norm(map, g, tgauge, gidx, keep)
            end if
            report%damping = delta
            ! free boundary: |g| stalls at the roundoff floor of the exterior
            ! force (about 1e-9 of |g_0| on the axisymmetric Solov'ev deck)
            if (present(boundary)) stalled = merge(stalled + 1, 0, &
                gtrial > 0.9_dp*gprev .and. report%at_floor)
            if (stalled >= 3 .and. gnorm <= sqrt(tolerance)*report%initial_gradient .and. &
                abs(cnow) <= sqrt(tolerance)) then
                report%iterations = it; report%energy = energy; report%gradient = gnorm
                status = SF_OK
                call second_order()
                return
            end if
            ! W no longer resolves the steps while |g| is far from zero
            if (stalled >= 3 .and. .not. present(boundary)) then
                report%iterations = it; report%energy = energy; report%gradient = gnorm
                call no_minimum()
                return
            end if
        end do
        report%iterations = max_iterations
        report%energy = energy; report%gradient = gnorm
        status = merge(SF_OK, SF_NOT_CONVERGED, gnorm <= tolerance*report%initial_gradient &
            .and. abs(cnow) <= tolerance .and. &
            (.not. settles .or. last_indefinite .or. .not. report%damping > 0))
        if (status == SF_OK) call second_order()
    contains
        real(dp) function gradient_decrease() result(decrease)
            ! W(y0) - W(y0 + d) by the trapezoidal rule from the gradients at both ends, with
            ! an error of third order in d
            integer :: slot_, k_, f_
            decrease = 0
            do slot_ = 1, map%nbasis
                do f_ = 1, map%nband
                    do k_ = 1, nm
                        associate (at => sf_map_dof(map, slot_, k_, f_))
                            decrease = decrease - 0.5_dp*(gv(at) + g(slot_, k_, f_))*d(at)
                        end associate
                    end do
                end do
            end do
        end function

        subroutine second_order()
            ! fixed boundary: the last step's delta = 0 Cholesky factor, else
            ! the inertia at the returned state
            integer :: zero, local_
            if (map%gamma > 0) call sf_map_adiabatic_pressure(map, local_)
            if (present(boundary)) return
            if (it > 1 .and. .not. last_indefinite) then
                report%negative = 0; report%inertia_reliable = .true.
                return
            end if
            if (it == 1) return
            call sf_map_inertia(map, report%negative, zero, report%inertia_reliable, local_)
            if (report%negative > 0) status = SF_NO_MINIMUM
        end subroutine

        subroutine no_minimum()
            ! the minimiser cannot proceed: the inertia at the current state
            ! tells a saddle (k > 0) or a minimum beyond a fold (k = 0 and the
            ! undamped Newton step folds) from a plain failure
            integer :: zero, local_
            call sf_map_inertia(map, report%negative, zero, report%inertia_reliable, local_)
            status = SF_NOT_CONVERGED
            if (report%negative > 0 .or. report%fold_limited) status = SF_NO_MINIMUM
        end subroutine

        subroutine solve_into(x, xl, info_)
            ! x <- (H + delta diag)^-1 x on the factor, with the harmonic
            ! lambda border (xl) and the refinement by the antisymmetric
            ! exterior part K: x <- M^-1 (b - K x)
            real(dp), intent(inout) :: x(:)
            real(dp), intent(inout) :: xl(:)
            integer, intent(out) :: info_
            real(dp), allocatable :: x0(:), xl0(:), rr(:), rrl(:), xprev(:)
            real(dp) :: chg
            integer :: sweep
            call dpbtrs('L', n, kd, 1, fac, kd + 1, x, n, info_)
            if (info_ /= 0) return
            if (map%harmonic) then
                ! S xl = -B^T A^-1 b, x = A^-1 (b - B xl)
                xl = matmul(transpose(border), -x)
                call dpotrs('L', nb, 1, schur, nb, xl, nb, info_)
                x = x - matmul(ay, xl)
            end if
            if (.not. allocated(kz)) return
            x0 = x
            xl0 = xl
            ! the sweeps contract by |M^-1 K|, about 3e-3 on the CTH-like
            ! deck; a growing correction means they diverge
            chg = huge(1.0_dp)
            do sweep = 1, 3
                xprev = x
                rr = [(0.0_dp, i=1, n)]
                rr(gidx) = -matmul(kz, x(gidx))
                call dpbtrs('L', n, kd, 1, fac, kd + 1, rr, n, info_)
                rrl = matmul(transpose(border), -rr)
                call dpotrs('L', nb, 1, schur, nb, rrl, nb, info_)
                rr = rr - matmul(ay, rrl)
                xl = xl0 + rrl
                x = x0 + rr
                if (norm2(x - xprev) >= chg) then
                    x = x0
                    xl = xl0
                    exit
                end if
                chg = norm2(x - xprev)
            end do
        end subroutine

        real(dp) function constraint_slope(x, xl) result(slope)
            ! c_x . x by a difference along the step x (lambda eliminated)
            real(dp), intent(in) :: x(:), xl(:)
            real(dp) :: h, cs
            integer :: st
            h = 1.0e-6_dp/max(tiny(1.0_dp), maxval(abs(x)))
            map%y = y0
            call add_step(map, h*x)
            call add_lambda(map, map%y, h*xl)
            call sf_map_eliminate_lambda(map, st)
            call boundary%constraint(map, cs, st)
            slope = (cs - cnow)/h
        end function

        real(dp) function raised_delta(d) result(next)
            real(dp), intent(in) :: d
            next = next_delta(opt, d)
            if (present(boundary) .and. d < opt%delta_last) next = opt%delta_last
        end function
    end subroutine

    subroutine sf_gauge_basis(map, tmat, idx, keep)
        !! Free boundary: a tangential relabelling theta -> theta + eta of the
        !! boundary leaves the shape unchanged and is a near-null direction of
        !! the Hessian. The step of the boundary coefficients is restricted to
        !! the complement of these directions at the current boundary,
        !!     int (dR R_theta + dZ Z_theta) sin(m theta - n nfp phi) = 0,
        !! one row per sin mode: d_B = P z with P the null space of the rows. The
        !! constant relabelling of an asymmetric map has no row, as sin(theta) in R is fixed.
        !! The band (rows and columns of the boundary dofs idx), gv and border
        !! are transformed to z (gauge_band); tmat = [P, 0] maps z back, the
        !! last nf - keep z are unit rows.
        type(sf_map_t), intent(in) :: map
        real(dp), allocatable, intent(out) :: tmat(:, :)
        integer, allocatable, intent(out) :: idx(:)
        integer, intent(out) :: keep
        real(dp), allocatable :: c(:, :), sv(:), vt(:, :), work(:)
        real(dp), allocatable :: tcos(:, :), tsin(:, :), rt(:), zt(:), b(:, :)
        real(dp) :: lw(1)
        integer :: nm, nf, k, i, info, l, npt, rank
        integer, allocatable :: jpvt(:)
        integer, allocatable :: field(:), mode(:)
        nm = map%nmode
        allocate (field(2*nm), mode(2*nm))
        nf = 0
        do l = 1, 2
            do k = 1, nm
                if (map%fixed(map%nbasis, k, l)) cycle
                nf = nf + 1; field(nf) = l; mode(nf) = k
            end do
        end do
        allocate (idx(nf), c(nm, nf))
        if (nf == 0) then
            ! fixed boundary: no gauge variables (LAPACK rejects lda = 0)
            allocate (tmat(0, 0))
            keep = 0
            return
        end if
        do i = 1, nf
            idx(i) = sf_map_dof(map, map%nbasis, mode(i), field(i))
        end do
        ! the mode functions tabulated on the map grid: one product instead
        ! of trigonometric calls per point, mode and coefficient
        npt = map%ntheta*map%nphi
        allocate (tcos(npt, nm), tsin(npt, nm), rt(npt), zt(npt), b(npt, nf))
        call grid_tables(map, tcos, tsin)
        rt = -matmul(tsin, map%y(map%nbasis, :, SF_R)*map%m)
        zt = matmul(tcos, map%y(map%nbasis, :, SF_Z)*map%m)
        do i = 1, nf
            if (field(i) == SF_R) then
                b(:, i) = rt*tcos(:, mode(i))
            else
                b(:, i) = zt*tsin(:, mode(i))
            end if
        end do
        c = matmul(transpose(tsin), b)/npt
        where (spread(map%m == 0 .and. map%n == 0, 2, nf)) c = 0
        ! null space of c: pivoted QR of c^T, the rank from |R_ii| > 1e-10
        ! |R_11| and the trailing columns of Q
        allocate (sv(nm), vt(nf, max(nf, nm)), jpvt(nm))
        vt = 0; vt(:, 1:nm) = transpose(c); jpvt = 0
        call dgeqp3(nf, nm, vt, nf, jpvt, sv, lw, -1, info)
        allocate (work(max(int(lw(1)), 4*nf)))
        call dgeqp3(nf, nm, vt, nf, jpvt, sv, work, size(work), info)
        rank = 0
        do i = 1, min(nm, nf)
            if (abs(vt(i, i)) > 1.0e-10_dp*abs(vt(1, 1))) rank = rank + 1
        end do
        call dorgqr(nf, nf, min(nm, nf), vt, nf, sv, work, size(work), info)
        keep = nf - rank
        allocate (tmat(nf, nf))
        tmat = 0
        tmat(:, 1:keep) = vt(:, rank + 1:nf)
    end subroutine

    subroutine sf_map_mode_weights(map, w)
        !! Radial profile w(:, k) of a displacement of boundary mode k across
        !! the map: the interpolant of rho^m (rho^2 for m = 0) at the
        !! Greville abscissae, 1 on the boundary slot, 0 on the axis slots,
        !! the profile of the start map. Moving only the boundary slot would
        !! shear the last element.
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: w(:, :)
        type(bspline_workspace_t) :: ws
        type(fortnum_status_t) :: fstat
        real(dp) :: colloc(map%nbasis, map%nbasis), dv(0:0, map%nbasis), g(map%nbasis)
        integer :: piv(map%nbasis), b, k, p, info
        p = map%degree
        call bspline_init(ws, p + 1, map%nelem + 1, fstat)
        call bspline_set_knots(ws, map%breaks, fstat)
        do b = 1, map%nbasis
            g(b) = sum(ws%knots(b + 1:b + p))/p
            call bspline_eval_deriv(ws, g(b), 0, dv, fstat)
            colloc(b, :) = dv(0, :)
        end do
        do k = 1, map%nmode
            w(:, k) = g**max(map%m(k), 1)
            if (map%m(k) == 0) w(:, k) = g**2
        end do
        call dgesv(map%nbasis, map%nmode, colloc, map%nbasis, piv, w, map%nbasis, info)
        do k = 1, map%nmode
            w(1:map%naxis(min(map%m(k), p + 1)), k) = 0
        end do
        w(map%nbasis, :) = 1
    end subroutine

    subroutine sf_map_compose(map, eta)
        !! Relabel theta -> theta + eta_s in every slot s, eta_s = sum_k
        !! w(s, k) eta(k) sin(m_k theta - n_k nfp phi) with w of
        !! sf_map_mode_weights. R and Z are resampled on the map grid and
        !! projected on the modes, as a difference, so that eta = 0 changes
        !! nothing. A spline lambda becomes lambda(theta + eta_s) + eta_s, so
        !! that theta + lambda is unchanged; a harmonic lambda is left to the
        !! caller's elimination.
        type(sf_map_t), intent(inout) :: map
        real(dp), intent(in) :: eta(:)
        real(dp), allocatable :: w(:, :), tcos(:, :), tsin(:, :), es(:), dv(:, :)
        real(dp) :: a, f
        integer :: npt, it, ip, q, k, b, nm
        logical :: mean
        nm = map%nmode
        npt = map%ntheta*map%nphi
        allocate (w(map%nbasis, nm), tcos(npt, nm), tsin(npt, nm), es(npt), dv(npt, 3))
        call sf_map_mode_weights(map, w)
        call grid_tables(map, tcos, tsin)
        do b = 1, map%nbasis
            es = matmul(tsin, w(b, :)*eta)
            if (maxval(abs(es)) == 0) cycle
            dv = 0
            do ip = 1, map%nphi
                do it = 1, map%ntheta
                    q = it + (ip - 1)*map%ntheta
                    do k = 1, nm
                        a = sf_map_angle(map, k, map%theta(it) + es(q), map%phi(ip))
                        dv(q, 1) = dv(q, 1) + map%y(b, k, SF_R)*(cos(a) - tcos(q, k))
                        dv(q, 2) = dv(q, 2) + map%y(b, k, SF_Z)*(sin(a) - tsin(q, k))
                        dv(q, 3) = dv(q, 3) + map%y(b, k, SF_LAMBDA)*(sin(a) - tsin(q, k))
                    end do
                end do
            end do
            if (map%harmonic) then
                dv(:, 3) = 0
            else
                dv(:, 3) = dv(:, 3) + es
            end if
            do k = 1, nm
                mean = map%m(k) == 0 .and. map%n(k) == 0
                f = merge(1.0_dp, 2.0_dp, mean)/npt
                if (.not. mean .or. map%odd(k) == 0) &
                    map%y(b, k, SF_R) = map%y(b, k, SF_R) + f*dot_product(dv(:, 1), tcos(:, k))
                if (.not. mean .or. map%odd(k) == 1) &
                    map%y(b, k, SF_Z) = map%y(b, k, SF_Z) + f*dot_product(dv(:, 2), tsin(:, k))
                if (.not. mean) &
                    map%y(b, k, SF_LAMBDA) = map%y(b, k, SF_LAMBDA) + f*dot_product(dv(:, 3), tsin(:, k))
            end do
            call sf_map_fix_origin(map, b)
        end do
    end subroutine

    subroutine grid_tables(map, tcos, tsin)
        !! cos and sin of every mode on the map grid, point q = it + (ip - 1) ntheta
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: tcos(:, :), tsin(:, :)
        real(dp) :: a
        integer :: it, ip, k, q
        do ip = 1, map%nphi
            do it = 1, map%ntheta
                q = it + (ip - 1)*map%ntheta
                do k = 1, map%nmode
                    a = sf_map_angle(map, k, map%theta(it), map%phi(ip))
                    tcos(q, k) = cos(a); tsin(q, k) = sin(a)
                end do
            end do
        end do
    end subroutine

    real(dp) function sf_gauge_quality(map) result(quality)
        !! min/max over the boundary of |x_theta|/|x0_theta|, x0 the reference
        !! of the angle (sf_map_set_gauge), on the map grid: 1 while the
        !! spacing keeps the reference's proportions. 1 without a reference.
        type(sf_map_t), intent(in) :: map
        real(dp), allocatable :: tcos(:, :), tsin(:, :), v(:)
        integer :: npt
        quality = 1
        if (.not. allocated(map%gauge_ref)) return
        npt = map%ntheta*map%nphi
        allocate (tcos(npt, map%nmode), tsin(npt, map%nmode))
        call grid_tables(map, tcos, tsin)
        v = hypot(matmul(tsin, map%y(map%nbasis, :, SF_R)*map%m), &
            matmul(tcos, map%y(map%nbasis, :, SF_Z)*map%m)) &
            /hypot(matmul(tsin, map%gauge_ref(:, 1)*map%m), matmul(tcos, map%gauge_ref(:, 2)*map%m))
        quality = minval(v)/maxval(v)
    end function

    subroutine sf_map_set_gauge(map)
        !! The current boundary becomes the reference of the angle
        !! (sf_gauge_retract).
        type(sf_map_t), intent(inout) :: map
        map%gauge_ref = map%y(map%nbasis, :, SF_R:SF_Z)
    end subroutine

    subroutine sf_gauge_retract(map)
        !! Free boundary: relabel theta so that in every plane of the map grid
        !! the boundary's arc length from theta = 0 grows like that of the
        !! reference (sf_map_set_gauge): theta_old(theta) solves
        !! s(theta_old) = s0(theta), s and s0 the arc-length fractions of the
        !! boundary and of the reference, both from their Fourier series, so
        !! that eta = theta_old - theta vanishes to roundoff when the densities
        !! agree. eta, fitted on the sin modes, is composed through all slots
        !! (sf_map_compose). The Newton step moves the boundary normal to
        !! itself (sf_gauge_basis), which bunches its points where it moves
        !! far, and this keeps the start's spacing. No reference: no change.
        type(sf_map_t), intent(inout) :: map
        real(dp), allocatable :: tcos(:, :), tsin(:, :), eta(:), etaq(:), cur(:), ref(:)
        real(dp) :: target, t
        integer :: npt, ip, it, q, k, newton
        if (.not. allocated(map%gauge_ref)) return
        npt = map%ntheta*map%nphi
        allocate (tcos(npt, map%nmode), tsin(npt, map%nmode), eta(map%nmode), etaq(npt))
        call grid_tables(map, tcos, tsin)
        do ip = 1, map%nphi
            call arc_series(map, map%y(map%nbasis, :, SF_R), map%y(map%nbasis, :, SF_Z), &
                map%phi(ip), cur)
            call arc_series(map, map%gauge_ref(:, 1), map%gauge_ref(:, 2), map%phi(ip), ref)
            do it = 1, map%ntheta
                q = it + (ip - 1)*map%ntheta
                target = arc_fraction(ref, map%theta(it))
                ! Newton on s(t) = target, s' = |x_theta|/L > 0
                t = map%theta(it)
                do newton = 1, 30
                    t = t - (arc_fraction(cur, t) - target)/arc_density(cur, t)
                    if (abs(arc_fraction(cur, t) - target) <= 4*epsilon(1.0_dp)) exit
                end do
                etaq(q) = t - map%theta(it)
            end do
        end do
        do k = 1, map%nmode
            eta(k) = merge(1.0_dp, 2.0_dp, map%m(k) == 0 .and. map%n(k) == 0)*dot_product(etaq, tsin(:, k))/npt
        end do
        call sf_map_compose(map, eta)
    end subroutine

    subroutine arc_series(map, rc, zs, phi, c)
        !! Fourier coefficients c = [a_0, a_1, b_1, ..., a_K, b_K] of |x_theta|
        !! of the surface (rc, zs) in the plane phi, K = 8 (mpol + 1).
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: rc(:), zs(:), phi
        real(dp), allocatable, intent(out) :: c(:)
        real(dp), allocatable :: v(:)
        real(dp) :: t, a, rt, zt
        integer :: na, nk, i, k
        nk = 8*(map%mpol + 1); na = 2*nk + 2
        allocate (v(na), c(0:2*nk))
        do i = 1, na
            t = 2*pi*(i - 1)/na
            rt = 0; zt = 0
            do k = 1, map%nmode
                a = sf_map_angle(map, k, t, phi)
                rt = rt - map%m(k)*rc(k)*sin(a)
                zt = zt + map%m(k)*zs(k)*cos(a)
            end do
            v(i) = hypot(rt, zt)
        end do
        c(0) = sum(v)/na
        do k = 1, nk
            c(2*k - 1) = 2*sum(v*cos(k*2*pi*[(i - 1, i=1, na)]/na))/na
            c(2*k) = 2*sum(v*sin(k*2*pi*[(i - 1, i=1, na)]/na))/na
        end do
    end subroutine

    pure real(dp) function arc_fraction(c, t) result(f)
        !! int_0^t |x_theta| / int_0^2pi |x_theta| of the series c
        real(dp), intent(in) :: c(0:), t
        integer :: k
        f = c(0)*t
        do k = 1, size(c)/2
            f = f + (c(2*k - 1)*sin(k*t) - c(2*k)*(cos(k*t) - 1))/k
        end do
        f = f/(2*pi*c(0))
    end function

    pure real(dp) function arc_density(c, t) result(f)
        !! d arc_fraction / dt
        real(dp), intent(in) :: c(0:), t
        integer :: k
        f = c(0)
        do k = 1, size(c)/2
            f = f + c(2*k - 1)*cos(k*t) + c(2*k)*sin(k*t)
        end do
        f = f/(2*pi*c(0))
    end function

    real(dp) function gauge_norm(map, g, tmat, idx, keep) result(gn)
        !! |g| with the boundary part replaced by its components P^T g_B.
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: g(:, :, :), tmat(:, :)
        integer, intent(in) :: idx(:), keep
        real(dp) :: gb(size(idx))
        integer :: i, k
        gn = sum(g(1:map%nbasis - 1, :, :)**2) + sum(g(map%nbasis, :, 3:)**2)
        do i = 1, size(idx)
            k = mod(idx(i) - 1, map%nmode) + 1
            gb(i) = g(map%nbasis, k, merge(SF_R, SF_Z, idx(i) - sf_map_dof(map, map%nbasis, 1, 1) < map%nmode))
        end do
        gn = sqrt(gn + sum(matmul(gb, tmat(:, 1:keep))**2))
    end function

    subroutine gauge_band(ab, gv, kd, tmat, idx, keep, border)
        !! Band, gradient and border in the variables z of gauge_basis.
        real(dp), intent(inout) :: ab(:, :), gv(:)
        integer, intent(in) :: kd, idx(:), keep
        real(dp), intent(in) :: tmat(:, :)
        real(dp), intent(inout), optional :: border(:, :)
        real(dp), allocatable :: col(:, :), blk(:, :)
        integer :: nf, i, lo, n, gi, gj
        nf = size(idx); n = size(gv)
        ! columns of the band that touch the boundary dofs: rows lo..n
        lo = max(1, minval(idx) - kd)
        allocate (col(lo:n, nf))
        do i = 1, nf
            gj = idx(i)
            do gi = lo, n
                if (abs(gi - gj) > kd) then
                    col(gi, i) = 0
                else if (gi >= gj) then
                    col(gi, i) = ab(1 + gi - gj, gj)
                else
                    col(gi, i) = ab(1 + gj - gi, gi)
                end if
            end do
        end do
        ! M T on the boundary columns, then T^T on the boundary rows
        col = matmul(col, tmat)
        blk = matmul(transpose(tmat), col(idx, :))
        do i = 1, nf
            col(idx, i) = blk(:, i)
        end do
        do i = 1, nf
            gj = idx(i)
            do gi = lo, n
                if (abs(gi - gj) > kd) cycle
                if (gi >= gj) then
                    ab(1 + gi - gj, gj) = col(gi, i)
                else
                    ab(1 + gj - gi, gi) = col(gi, i)
                end if
            end do
        end do
        do i = keep + 1, nf
            gj = idx(i)
            do gi = max(1, gj - kd), min(n, gj + kd)
                if (gi >= gj) then
                    ab(1 + gi - gj, gj) = 0
                else
                    ab(1 + gj - gi, gi) = 0
                end if
            end do
            ab(1, gj) = 1
        end do
        gv(idx) = matmul(transpose(tmat), gv(idx))
        if (present(border)) border(idx, :) = matmul(transpose(tmat), border(idx, :))
    end subroutine

    subroutine indefinite_factor(map, ab, fac, status, border, corner)
        !! Factor K = [A B; B^T C] (A the band ab, B, C the border and corner of
        !! the harmonic lambda and of any further unknowns or constraints) as P^T D K D P = L B L^T by the sparse
        !! Bunch-Kaufman LDL^T of FortSparse in natural order, which keeps the
        !! band and fills the lambda rows. D = diag(max_j |K_ij|)^(-1/2) is a
        !! congruence, so B has the inertia of K (Sylvester). The fixed rows
        !! of A and C are unit rows and add positive pivots only. status
        !! SF_SINGULAR when a pivot is exactly zero or the factor fails; the
        !! inertia is kept then.
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: ab(:, :)
        type(indefinite_factor_t), intent(inout) :: fac
        integer, intent(out) :: status
        real(dp), intent(in), optional :: border(:, :), corner(:, :)
        type(fortsparse_status_t) :: sst, ist
        integer, allocatable :: colptr(:), rowidx(:)
        real(dp), allocatable :: val(:)
        integer(int64) :: signs(3)
        integer :: n, nl, nn, kd, i, j, k, p, nz, reliability
        status = SF_SINGULAR
        n = size(ab, 2); kd = size(ab, 1) - 1
        nl = 0
        if (present(border)) nl = size(border, 2)
        nn = n + nl
        fac%n = n; fac%nl = nl; fac%inertia = -1; fac%reliable = .false.
        if (allocated(fac%scale)) deallocate (fac%scale)
        allocate (fac%scale(nn))
        fac%scale = 0
        do j = 1, n
            do i = j, min(n, j + kd)
                fac%scale(i) = max(fac%scale(i), abs(ab(1 + i - j, j)))
                fac%scale(j) = max(fac%scale(j), abs(ab(1 + i - j, j)))
            end do
        end do
        do k = 1, nl
            fac%scale(n + k) = max(maxval(abs(border(:, k))), maxval(abs(corner(:, k))))
            fac%scale(1:n) = max(fac%scale(1:n), abs(border(:, k)))
        end do
        if (any(.not. fac%scale > 0)) return
        fac%scale = 1/sqrt(fac%scale)
        nz = nl*(nl + 1)/2
        do j = 1, n
            nz = nz + min(n, j + kd) - j + 1 + nl
        end do
        allocate (colptr(nn + 1), rowidx(nz), val(nz))
        colptr(1) = 1
        p = 0
        do j = 1, n
            do i = j, min(n, j + kd)
                p = p + 1
                rowidx(p) = i
                val(p) = ab(1 + i - j, j)*fac%scale(i)*fac%scale(j)
            end do
            do k = 1, nl
                p = p + 1
                rowidx(p) = n + k
                val(p) = border(j, k)*fac%scale(n + k)*fac%scale(j)
            end do
            colptr(j + 1) = p + 1
        end do
        do k = 1, nl
            do i = k, nl
                p = p + 1
                rowidx(p) = n + i
                val(p) = corner(i, k)*fac%scale(n + i)*fac%scale(n + k)
            end do
            colptr(n + k + 1) = p + 1
        end do
        fac%solver%backend_id = FORTSPARSE_BACKEND_NATIVE
        fac%solver%options%symmetry = FORTSPARSE_SYM_INDEFINITE
        fac%solver%options%triangle = FORTSPARSE_TRIANGLE_LOWER
        fac%solver%options%ordering = FORTSPARSE_ORDER_NATURAL
        call sparse_refactor(fac%solver, nn, nn, nz, colptr, rowidx, val, sst)
        call sparse_inertia(fac%solver, signs(1), signs(2), signs(3), reliability, ist)
        if (status_ok(ist)) then
            fac%inertia = int(signs)
            fac%reliable = reliability == FORTSPARSE_INERTIA_RELIABLE
        end if
        if (.not. status_ok(sst) .or. .not. status_ok(ist)) return
        if (fac%inertia(2) > 0) return
        status = SF_OK
    end subroutine

    subroutine indefinite_solve(fac, b, x, xl, status, bl)
        !! K (x, xl) = (b, bl) on the factor of indefinite_factor, bl = 0 when
        !! absent; xl, bl the lambda part (harmonic lambda only)
        type(indefinite_factor_t), intent(inout) :: fac
        real(dp), intent(in) :: b(:)
        real(dp), intent(out) :: x(:), xl(:)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: bl(:)
        type(fortsparse_status_t) :: sst
        real(dp) :: rhs(fac%n + fac%nl), sol(fac%n + fac%nl)
        status = SF_SINGULAR
        rhs = 0
        rhs(1:fac%n) = fac%scale(1:fac%n)*b
        if (present(bl)) rhs(fac%n + 1:) = fac%scale(fac%n + 1:)*bl
        call sparse_solve(fac%solver, rhs, sol, sst)
        if (.not. status_ok(sst)) return
        sol = fac%scale*sol
        if (.not. all(ieee_is_finite(sol))) return
        x = sol(1:fac%n)
        if (fac%nl > 0) xl = sol(fac%n + 1:)
        status = SF_OK
    end subroutine

    subroutine sf_map_inertia(map, negative, zero, reliable, status)
        !! Inertia of the exact Hessian of the reduced energy min_lambda W
        !! over the free R, Z coefficients at map (lambda at its minimum). With
        !! K = [A B; B^T C] the Hessian of W and C = H_lambda,lambda positive
        !! definite (checked by Cholesky), Haynsworth's inertia additivity
        !!     In(K) = In(C) + In(A - B C^-1 B^T)
        !! gives the negative and zero counts of the reduced Hessian as those
        !! of K. The axis and boundary conditions are eliminated by the
        !! regular basis, so the count is the one on the constraint null space.
        type(sf_map_t), intent(in) :: map
        integer, intent(out) :: negative, zero
        logical, intent(out) :: reliable
        integer, intent(out) :: status
        type(indefinite_factor_t) :: fac
        real(dp), allocatable :: ab(:, :), border(:, :), corner(:, :), c(:, :)
        integer :: n, nl, kd, info
        negative = -1; zero = -1; reliable = .false.
        status = SF_BAD_INPUT
        if (.not. map%harmonic) return
        n = map%nbasis*map%nband*map%nmode; nl = sf_map_border_width(map)
        kd = (map%degree + 1)*map%nband*map%nmode - 1
        allocate (ab(kd + 1, n), border(n, nl), corner(nl, nl))
        call sf_map_hessian(map, ab, .false., border, corner)
        c = corner
        call dpotrf('L', nl, c, nl, info)
        status = SF_SINGULAR
        if (info /= 0) return
        call indefinite_factor(map, ab, fac, status, border, corner)
        negative = fac%inertia(1); zero = fac%inertia(2); reliable = fac%reliable
        if (negative < 0) status = SF_SINGULAR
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

    subroutine add_step(map, d)
        type(sf_map_t), intent(inout) :: map
        real(dp), intent(in) :: d(:)
        integer :: slot, k, f
        do slot = 1, map%nbasis
            do f = 1, map%nband
                do k = 1, map%nmode
                    if (.not. map%fixed(slot, k, f)) map%y(slot, k, f) = &
                        map%y(slot, k, f) + d(sf_map_dof(map, slot, k, f))
                end do
            end do
        end do
    end subroutine

    subroutine sf_map_point(map, rho, theta, phi, x, b, jac, status, v)
        !! x = (R, Z, lambda), cylindrical b = (B_R, B_phi, B_Z) and J at a point;
        !! v: the local variables (R, R_rho, R_theta, R_phi, Z, ..., lambda_phi).
        !! With a curve x = (q1, q2, lambda), b along its N, T and B, and v as in point_fields.
        !! An interface returns its outer side. In a relaxed region the ideal field does not
        !! exist: SF_BAD_INPUT.
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: rho, theta, phi
        real(dp), intent(out) :: x(3), b(3), jac
        integer, intent(out) :: status
        real(dp), intent(out), optional :: v(10)
        type(bspline_workspace_t) :: ws
        type(fortnum_status_t) :: fstat
        real(dp) :: c(map%nbasis, map%nmode, 3), dv(0:1, map%nbasis), u10(10), rad(0:1)
        real(dp) :: phase, cs, sn, w, phip, chip, plane(4, 1), local(1, 10)
        integer :: u, k
        status = SF_BAD_INPUT
        if (rho < 0 .or. rho > 1) return
        if (map%relaxed(1 + count(map%interfaces <= rho))) return
        call bspline_init(ws, map%degree + 1, map%nelem + 1, fstat)
        call bspline_set_knots(ws, map%breaks, fstat)
        call bspline_eval_deriv(ws, rho, 1, dv, fstat)
        if (fstat%code /= FORTNUM_OK) return
        call sf_map_full(map, c)
        u10 = 0
        do k = 1, map%nmode
            phase = map%m(k)*theta - map%n(k)*map%nfp*phi
            cs = cos(phase); sn = sin(phase)
            do u = 1, 10
                rad(0) = sum(dv(0, :)*c(:, k, ufield(u)))
                rad(1) = sum(dv(1, :)*c(:, k, ufield(u)))
                if (map%harmonic .and. ufield(u) == SF_LAMBDA) &
                    rad(0) = rad(0) + rho**map%m(k)*map%y(region_of(map, rho), k, SF_LAMBDA)
                w = rad(urho(u))
                if (ufield(u) == SF_R) then
                    u10(u) = u10(u) + w*real(factor(map, u, k)*cmplx(cs, sn, dp))
                else
                    u10(u) = u10(u) + w*aimag(factor(map, u, k)*cmplx(cs, sn, dp))
                end if
            end do
        end do
        x(1) = u10(1); x(2) = u10(5)
        x(3) = 0
        do k = 1, map%nmode
            w = sum(dv(0, :)*c(:, k, SF_LAMBDA))
            if (map%harmonic) w = w + rho**map%m(k)*map%y(region_of(map, rho), k, SF_LAMBDA)
            x(3) = x(3) + w*sf_map_wave(map, k, SF_LAMBDA, theta, phi)
        end do
        if (allocated(map%curve)) then
            plane = curve_frame(map%curve, [phi])
            local(1, :) = u10
            call into_frame(plane(:, 1), local, .false.)
            u10 = local(1, :)
        end if
        if (.not. rho > 0) then
            ! the axis: no field-line angle, the field needs a limit
            b = 0; jac = 0
            if (present(v)) v = u10
            status = SF_OK
            return
        end if
        call map%profile%evaluate(rho**2, chip, w, phase)
        phip = map%phiedge*rho/pi
        chip = chip*phip
        call sf_point_energy(u10(1), u10(2), u10(3), u10(4), u10(5), u10(6), u10(7), u10(8), u10(9), u10(10), &
            phip, chip, 0.0_dp, map%mu0, w, jac)
        call sf_point_field(u10(1), u10(2), u10(3), u10(4), u10(5), u10(6), u10(7), u10(8), u10(9), u10(10), &
            phip, chip, 0.0_dp, map%mu0, b(1), b(2), b(3))
        if (present(v)) v = u10
        status = SF_OK
        if (.not. jac > 0) status = SF_FOLDED
    end subroutine

    subroutine sf_map_sheet(map, j, theta, phi, current, jump, status)
        !! At interface j the sheet current K = n x [[B]]/mu0 (A/m, cylindrical components, n
        !! outwards, [[ ]] outside minus inside) and jump = [[mu0 p + B^2/2]]
        !! relative to its mean, which vanishes in equilibrium.
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: j
        real(dp), intent(in) :: theta, phi
        real(dp), intent(out) :: current(3), jump
        integer, intent(out) :: status
        real(dp) :: x(3), b(3, 2), jac, v(10), n(3), t(3), db(3), total(2), iota, p, unused, rho
        integer :: side
        status = SF_BAD_INPUT
        if (j < 1 .or. j > size(map%interfaces) .or. allocated(map%curve)) return
        do side = 1, 2
            rho = map%interfaces(j)*(1 + (2*side - 3)*16*epsilon(rho))
            call sf_map_point(map, rho, theta, phi, x, b(:, side), jac, status, v)
            if (status /= SF_OK) return
            call map%profile%evaluate(rho**2, iota, p, unused)
            total(side) = p + sum(b(:, side)**2)/2
        end do
        ! x_theta x x_phi of (R, phi, Z), outwards for J = R (R_rho Z_theta - R_theta Z_rho) > 0
        t = [v(4), v(1), v(8)]
        n = [-v(7)*t(2), v(7)*t(1) - v(3)*t(3), v(3)*t(2)]
        n = -n/norm2(n)
        db = b(:, 2) - b(:, 1)
        current = [n(2)*db(3) - n(3)*db(2), n(3)*db(1) - n(1)*db(3), n(1)*db(2) - n(2)*db(1)]/mu0_si
        jump = (total(2) - total(1))/(0.5_dp*sum(total))
        status = SF_OK
    end subroutine

    subroutine sf_map_integrals(map, volume, area, magnetic, kinetic, current, status)
        !! Volume, toroidal mean of the cross-section area, int B^2/2 dV,
        !! int mu0 (p + (p_par + 2 p_perp)/3) dV (mu0 = 1 units) by the energy quadrature, and the
        !! enclosed toroidal current (1/mu0_SI) oint B . e_theta dtheta at
        !! rho = 1 as its mean over the planes, which a prescribed current holds
        !! and which does not see the force error of a single plane.
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: volume, area, magnetic, kinetic, current
        integer, intent(out) :: status
        real(dp) :: a(map%nmode, 0:1, 3), v(map%ntheta, map%nphi, 10)
        real(dp) :: w(map%ntheta, map%nphi), jac(map%ntheta, map%nphi), weight, darea, pr, vp
        real(dp) :: x(3), b(3), j1, u(10)
        type(hot_point_t) :: at
        integer :: r, i, j, local
        volume = 0; area = 0; magnetic = 0; kinetic = 0; current = 0
        status = SF_BAD_INPUT
        if (any(map%relaxed)) return ! no points there
        status = SF_OK
        darea = 4*pi**2/(map%ntheta*map%nphi)
        do r = 1, map%nrad
            call radial_state(map, r, a)
            call point_fields(map, a, v)
            call sf_point_energy(v(:, :, 1), v(:, :, 2), v(:, :, 3), v(:, :, 4), &
                v(:, :, 5), v(:, :, 6), v(:, :, 7), v(:, :, 8), v(:, :, 9), &
                v(:, :, 10), map%phip(r), map%chip(r), 0.0_dp, map%mu0, w, jac)
            if (.not. minval(jac) > 0) status = SF_FOLDED
            weight = map%wrad(r)*darea
            pr = map%pres(r)
            if (map%gamma > 0 .and. minval(jac) > 0) then
                vp = darea*sum(jac)/(2*map%rho(r))
                pr = map%mass(r)/vp**map%gamma
            end if
            volume = volume + weight*sum(jac)
            kinetic = kinetic + weight*pr*sum(jac)
            magnetic = magnetic + weight*sum(w)
            if (allocated(map%hot)) then
                do j = 1, map%nphi
                    do i = 1, map%ntheta
                        at = hot_point(map%hot, map%hot_pres(r), v(i, j, :), map%phip(r), &
                            map%chip(r), pr, map%mu0)
                        kinetic = kinetic + weight*at%jac*(at%parallel + 2*at%perpendicular)/3
                    end do
                end do
            end if
            area = area + map%wrad(r)*2*pi/(map%ntheta*map%nphi)*sum(jac/v(:, :, 1))
        end do
        do j = 1, map%nphi
            do i = 1, map%ntheta
                call sf_map_point(map, 1.0_dp, map%theta(i), map%phi(j), x, b, j1, local, u)
                if (local /= SF_OK) status = local
                current = current + (b(1)*u(3) + b(3)*u(7))*2*pi/(map%ntheta*map%nphi)
            end do
        end do
        current = current/mu0_si
    end subroutine

    subroutine sf_map_enclosed_current(map, rho, current, slope, status, phi)
        !! Enclosed toroidal current (1/mu0_SI) oint B . e_theta dtheta on the
        !! surface rho in the plane phi (default 0) on 8 ntheta points, and its
        !! derivative in iota(rho) at fixed map. B is affine in iota on a fixed
        !! map, so the derivative is the current with iota + 1 less the current.
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: rho
        real(dp), intent(out) :: current, slope
        integer, intent(out) :: status
        real(dp), intent(in), optional :: phi
        real(dp) :: x(3), b(3), b1(3), j1, u(10), t, iota, unused1, unused2, phip, plane
        integer :: i, local
        current = 0; slope = 0
        status = SF_BAD_INPUT
        if (.not. (rho > 0 .and. rho <= 1)) return
        status = SF_OK
        call map%profile%evaluate(rho**2, iota, unused1, unused2)
        phip = map%phiedge*rho/pi
        plane = 0
        if (present(phi)) plane = phi
        do i = 1, 8*map%ntheta
            t = 2*pi*(i - 0.5_dp)/(8*map%ntheta)
            call sf_map_point(map, rho, t, plane, x, b, j1, local, u)
            if (local /= SF_OK) status = local
            call sf_point_field(u(1), u(2), u(3), u(4), u(5), u(6), u(7), u(8), u(9), u(10), &
                phip, (iota + 1)*phip, 0.0_dp, map%mu0, b1(1), b1(2), b1(3))
            current = current + (b(1)*u(3) + b(3)*u(7))*2*pi/(8*map%ntheta)
            slope = slope + ((b1(1) - b(1))*u(3) + (b1(3) - b(3))*u(7))*2*pi/(8*map%ntheta)
        end do
        current = current/mu0_si; slope = slope/mu0_si
    end subroutine

    real(dp) function wall_seconds()
        integer(int64) :: count, rate
        call system_clock(count, rate)
        wall_seconds = real(count, dp)/rate
    end function
end module milca_spline_fourier_map
