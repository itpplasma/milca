module milca_nonnested_coupled
    ! NN2: the coupled resistive equilibrium on the NN1 FEEC complex times a
    ! real Fourier series in phi with modes 0..N (N = ubound(field%b, 2)).
    ! Every V0/V1/V2 unknown is stored in FortFEM's real block layout
    ! (fortfem_meridian_fourier_curl): block 0 is mode 0, blocks 2n - 1 and
    ! 2n the cos(n phi) and sin(n phi) amplitudes. Unknowns, in this order:
    !     x = [A (V1 blocks: A_pol Nedelec, a = R A_phi) | lambda (V0 blocks) |
    !          p (V0 blocks) | Phi (V0 blocks) | V],
    ! with B = curl A + F_vac/R e_phi. The residuals are
    !     Ampere   <curl dA, B>/mu0 + <dA, grad lambda> - <dA, J> = 0,
    !     gauge    <A, grad chi> = 0,
    !     pressure <grad v, K grad p> - <v, S> = 0,
    !     current  <grad chi, J> = 0,
    !     loop     phi-mean of int J_phi dR dZ - I_phi = 0,
    ! for all test functions with zero trace, where
    !     J = B x grad p/|B|^2 + g_par b b.E - (g_par b b + g_perp (I - b b))
    !         grad Phi,  E = V/(2 pi R) e_phi,
    !     K = chi_par b b + chi_perp (I - b b).
    ! Inner products are R dR dZ times the phi mean on nphi uniform points
    ! (FortFEM's measure). The Coulomb gauge is used in every block: the
    ! current equation is Ampere tested with grad chi, so lambda vanishes
    ! whenever it holds (discrete solvability of weak Ampere).
    ! curl^T M2 curl, M1 grad and the block curl are FortFEM's Fourier forms
    ! with the identity tensor. J and K grad p and their JVPs are the
    ! generated leaves coupled_current and anisotropic_flux; their phi
    ! components carry the toroidal derivatives. A b that varies in phi
    ! couples the modes through these pointwise terms only.
    ! A floating conductor (problem%floating, V0 boundary nodes) ties the
    ! mode-0 lambda and Phi on those nodes to one unknown each. This removes
    ! the harmonic A of a shell domain and imposes zero net current into
    ! the conductor. See docs/equilibrium-nonnested-nn2.md.
    ! Data hooks: source / g_par_shape take (R, Z) and are axisymmetric;
    ! source_3d / g_par_shape_3d (nc_scalar3_i) take (R, Z, phi) and are
    ! evaluated at every phi point of the element quadrature (exactly one of
    ! source, source_3d and source_flux, at most one g_par shape). The 3D source is loaded
    ! into every Fourier block with the residual's phi rule. Landreman family
    ! 1 uses them: S = -chi_perp lap p = -chi_perp div(J x B) (B.grad p = 0),
    ! Phi = 0 (a nonzero g_perp forbids grad Phi perpendicular to b), and
    ! g_par = g0 w/w_ref with w = R J.B/B_phi so that J.B = g_par V B_phi/
    ! (2 pi R) with V = 2 pi w_ref/g0 (the Pfirsch-Schlueter current included).
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, &
        ieee_quiet_nan
    use fortfem_meridian_feec_n, only: meridian_qpoint, meridian_qgrad, &
        meridian_weight_i
    use fortfem_meridian_fourier_curl, only: meridian_fourier_curl, &
        meridian_fourier_identity_forms, meridian_fourier_curl_curl, &
        meridian_fourier_gradient_coupling
    use milca_nonnested_mapped, only: nn_map_t, nn_map_point, map_metric_t, &
        nn_harmonic_forms, nn_vector_field_i
    use fortsparse, only: csc_t, csc_matvec, csc_from_triplet, csc_matmul, &
        csc_transpose, sparse_solver_t, sparse_factor, sparse_solve, sparse_destroy, &
        fortsparse_status_t, status_ok, FORTSPARSE_BACKEND_NATIVE, FORTSPARSE_ORDER_AMD, &
        FORTSPARSE_SYM_GENERAL, FORTSPARSE_ORDER_ND, FORTSPARSE_MEMORY_LOW, &
        native_ordering_available, FORTSPARSE_LU_SUPERNODAL, sparse_solve_op, &
        FORTSPARSE_OP_NORMAL, FORTSPARSE_OP_TRANSPOSE
    use fortnum_krylov, only: real_fgmres, real_linear_operator_t, KRYLOV_OK
    use fortnum_fft, only: fortnum_fft_plan_t, fortnum_fft_workspace_t, &
        fft_c2c_plan_init, fft_workspace_init, fft_c2c
    use milca_island_closure, only: island_closure_t, island_closure_check, &
        ISLAND_INVALID, ISLAND_NULL_FIELD, ISLAND_BAD_DATA, ISLAND_DELEGATE_B
    use milca_gs_direct, only: gs_direct_available, gs_direct_mpi_ready
    use fortfem_parameter_continuation, only: continuation_options_t, &
        continuation_report_t, continuation_run, continuation_stage_t
    use milca_equilibrium_nonnested, only: free_b_field_t, nn_divergence
    use milca_nonnested_profile, only: nn_fitted_source_t
    use milca_nonnested_leaves, only: coupled_current, coupled_current_jvp, &
        anisotropic_flux, anisotropic_flux_jvp, anisotropic_flux_vjp, &
        coupled_current_vjp, parallel_drive_current, &
        parallel_drive_current_jvp, parallel_drive_current_vjp
    implicit none
    private
    public :: nc_problem_t, nc_layout_t, nc_report_t, nc_layout, nc_residual
    public :: nc_jacobian, nc_solve, nc_fixed, nc_store, nc_reduce
    public :: nc_scalar3_i, nc_continue, nc_validate, nc_jvp, nc_vjp, nc_trig
    public :: nc_state_gradient
    public :: nc_source_data, nc_factor_reduced, nc_background, nc_tabulate, nc_bootstrap, point_frame
    public :: nc_tangent_t, nc_tangent_factor, nc_tangent_solve, nc_tangent_free
    public :: newton_system_t, newton_factor_t, nc_newton, reduced_system, reserve

    abstract interface
        function nc_scalar3_i(x, phi) result(w)
            ! A declared datum at (R, Z) = x and toroidal angle phi.
            import :: dp
            real(dp), intent(in) :: x(2), phi
            real(dp) :: w
        end function
    end interface

    type :: nc_problem_t
        type(island_closure_t) :: closure
        real(dp) :: voltage = 0 ! full-torus loop voltage when drive = V
        real(dp) :: chi_par = 1, chi_perp = 1, g_par = 1, g_perp = 1
        real(dp) :: current = 0 ! net toroidal current, phi-mean int J_phi dR dZ
        integer :: nphi = 0 ! phi points; 0 selects 4 N + 1
        procedure(meridian_weight_i), pointer, nopass :: source => null()
        procedure(meridian_weight_i), pointer, nopass :: g_par_shape => null()
        ! Phi-dependent alternatives; at most one of each pair is associated.
        procedure(nc_scalar3_i), pointer, nopass :: source_3d => null()
        ! Source -div(F) of a physical flux F, loaded as int F.grad(test). It needs no
        ! derivative of F and vanishes in sum if F does on the boundary.
        procedure(nn_vector_field_i), pointer, nopass :: source_flux => null()
        procedure(nc_scalar3_i), pointer, nopass :: g_par_shape_3d => null()
        type(nn_fitted_source_t), allocatable :: fitted ! frozen copied seed/profile
        logical, allocatable :: floating(:) ! V0 boundary nodes of a conductor
        ! Energy of the vacuum outside the domain in the boundary values of A.
        type(csc_t) :: exterior
        ! exterior holds the field of a net toroidal current. Its energy then
        ! fixes the toroidal period of A, which is otherwise a gauge.
        logical :: net_current = .false.
        real(dp), allocatable :: coil_drive(:)
        ! Optional fixed phi-preserving map of the reference domain onto the
        ! physical one (milca_nonnested_mapped). Fields are then reference
        ! 2-forms; currents, fluxes and data are physical at the mapped
        ! point. The map must outlive the problem and share the field period.
        type(nn_map_t), pointer :: map => null()
        ! Optional fixed physical field (B_R, B_phi, B_Z) at the phi samples,
        ! quadrature points and triangles of the solve, filled by
        ! nc_background. It adds to B in the closures and drops out of
        ! Ampere's law; A then carries only the field of the plasma currents.
        ! A curl in the domain is a rigid external current without force.
        real(dp), allocatable :: background(:, :, :, :) ! (3, nphi, nq, ntri)
        ! Optional vector k in the same places, filled by nc_tabulate: the current
        ! (k.grad p) B flows without an electric field. With a flux label s of the state
        ! without islands, k = c(s) grad s/|grad s|^2 gives a bootstrap current that
        ! vanishes where an island flattens the pressure.
        real(dp), allocatable :: bootstrap(:, :, :, :)
    end type

    ! Global index of local entry j of block b of a space is offset +
    ! b*(per-mode size) + j. na, nv are whole-space sizes (all blocks).
    type :: nc_layout_t
        ! Block n holds toroidal mode n*period; phi samples span one period.
        integer :: modes = 0, nb = 1, na1 = 0, n0 = 0, nb2 = 0, period = 1
        integer :: na = 0, nv = 0, n = 0
        integer :: ia = 0, il = 0, ip = 0, iphi = 0, iv = 0
    end type

    type :: nc_report_t
        integer :: newton_steps = 0
        real(dp) :: residual(5) = 0 ! blockwise backward errors at exit
        real(dp) :: history(0:40) = -1 ! max blockwise backward error per step
        real(dp) :: voltage = 0, multiplier = 0, divergence = 0
        integer :: stages = 0, total_steps = 0 ! nc_continue only
        character(160) :: message = ''
        character(32) :: claim = 'candidate'
    end type

    type :: nc_ops_t
        type(csc_t) :: c, s, mg, mgt
        integer :: nphi = 1
        ! Mapped domain: <curl dA, K2 F_vac/R e_phi> on the A rows. It
        ! vanishes for the identity map, whose harmonic is curl free.
        real(dp), allocatable :: harmonic(:)
    end type

    ! Equation-level linearisation of a converged state: the exact Jacobian
    ! (unreduced, for boundary-data directions) and the sparse LU of its
    ! Dirichlet/tie reduction, shared by tangent (J) and adjoint (J^T) solves.
    type :: nc_tangent_t
        type(csc_t) :: jac
        type(sparse_solver_t) :: solver
        logical, allocatable :: fixed(:)
        integer, allocatable :: rep(:)
        logical :: factored = .false.
    end type

    ! dQ = sum(background*dB) + sum(wall*dx) + sum(residual*dR) + sum(transport*dc)
    !   + current*dI + sum(bootstrap*dk) for changes dB of problem%background, dk of
    ! problem%bootstrap, dx of the fixed entries of the
    ! state, dR of the residual at fixed x (sources), dc of (chi_par, chi_perp, g_par,
    ! g_perp) and dI of the net current. nc_vjp fills background, bootstrap and transport.
    type, public :: nc_gradient_t
        real(dp), allocatable :: background(:, :, :, :), bootstrap(:, :, :, :), wall(:), residual(:)
        real(dp) :: transport(4) = 0, current = 0
    end type

    interface nc_trig
        module procedure trig
    end interface

    ! Smallest assembly batch; jacobian_ops takes two elements per thread
    ! if that is more, so that no thread idles.
    integer, parameter :: chunk = 64
    ! Relative correction that a converged Newton solve may still ask for.
    real(dp), parameter :: correction_tol = 1.0e-8_dp

    !> Sparse LU of an earlier Jacobian, which nc_newton_step keeps as preconditioner.
    type :: newton_factor_t
        type(sparse_solver_t) :: solver
        logical :: factored = .false.
    end type newton_factor_t

    !> A nonlinear system for nc_newton. Block k of the unknowns holds the
    !> entries before(k) + 1 to last(k). Entries with mask are fixed, entry i is
    !> tied to rep(i), load is the absolute weak source. multiplier is a block
    !> that vanishes at the solution and carries rounding only, 0 for none. The owner of
    !> kept has its factor used and updated by every call, without it a call starts anew.
    type, abstract :: newton_system_t
        logical, allocatable :: mask(:)
        integer, allocatable :: rep(:), before(:), last(:)
        real(dp), allocatable :: load(:)
        integer :: multiplier = 0
        type(newton_factor_t), pointer :: kept => null()
    contains
        procedure(newton_residual_i), deferred :: residual
        procedure(newton_jacobian_i), deferred :: jacobian
    end type newton_system_t

    abstract interface
        subroutine newton_residual_i(self, x, r, status)
            import :: newton_system_t, dp
            class(newton_system_t), intent(in) :: self
            real(dp), intent(in) :: x(:)
            real(dp), allocatable, intent(out) :: r(:)
            integer, intent(out) :: status
        end subroutine newton_residual_i
        subroutine newton_jacobian_i(self, x, jac, status)
            import :: newton_system_t, csc_t, dp
            class(newton_system_t), intent(in) :: self
            real(dp), intent(in) :: x(:)
            type(csc_t), intent(out) :: jac
            integer, intent(out) :: status
        end subroutine newton_jacobian_i
    end interface

    type, extends(newton_system_t) :: coupled_system_t
        type(free_b_field_t), pointer :: field => null()
        type(nc_problem_t), pointer :: problem => null()
        type(nc_ops_t), pointer :: ops => null()
    contains
        procedure :: residual => coupled_residual
        procedure :: jacobian => coupled_jacobian
    end type coupled_system_t

    ! One stage of nc_continue: nc_solve at the anisotropy of s = t.
    type, extends(continuation_stage_t) :: anisotropy_stage_t
        type(free_b_field_t), pointer :: field => null()
        type(nc_problem_t), pointer :: problem => null(), stage => null()
        type(nc_report_t), pointer :: report => null()
        real(dp) :: tol = 0
        integer :: max_steps = 0
    contains
        procedure :: solve => anisotropy_stage_solve
    end type
    ! The reduced Jacobian and the solve with an earlier factor of the same
    ! pattern (NaN when that solve fails).
    type, extends(real_linear_operator_t) :: csc_operator_t
        type(csc_t), pointer :: a => null()
    contains
        procedure :: apply => csc_operator_apply
    end type
    type, extends(real_linear_operator_t) :: factor_preconditioner_t
        type(sparse_solver_t), pointer :: solver => null()
    contains
        procedure :: apply => factor_preconditioner_apply
    end type
contains
    subroutine nc_validate(problem, status, message)
        type(nc_problem_t), intent(in) :: problem
        integer, intent(out) :: status
        character(*), intent(out) :: message
        call island_closure_check(problem%closure, status, message)
        if (status == ISLAND_DELEGATE_B) then
            if (problem%closure%pressure /= 'B_frozen_fit') return
            message = 'B_frozen_fit requires a ready frozen seed/profile fit'
            if (.not. allocated(problem%fitted)) return
            if (.not. problem%fitted%ready()) return
        else if (status /= 0) then
            return
        end if
        status = ISLAND_INVALID
        message = 'Require finite drive and parallel >= perpendicular > 0'
        if (.not. all(ieee_is_finite([problem%chi_par, problem%chi_perp, &
            problem%g_par, problem%g_perp, problem%current, problem%voltage]))) return
        if (problem%chi_perp <= 0 .or. problem%chi_par < problem%chi_perp) return
        if (problem%g_perp <= 0 .or. problem%g_par < problem%g_perp) return
        if (allocated(problem%fitted)) then
            message = 'A frozen fit requires closure B_frozen_fit and exclusive data'
            if (problem%closure%pressure /= 'B_frozen_fit') return
            if (associated(problem%source) .or. associated(problem%source_3d) &
                .or. associated(problem%source_flux)) return
            if (associated(problem%g_par_shape)) return
            if (associated(problem%g_par_shape_3d)) return
            if (allocated(problem%bootstrap)) return
        else
            message = 'Declare exactly one pressure source hook (zero source is explicit)'
            if (count([associated(problem%source), associated(problem%source_3d), &
                associated(problem%source_flux)]) /= 1) return
        end if
        message = 'A mapped domain excludes frozen fits and floating conductors'
        if (associated(problem%map) .and. (allocated(problem%fitted) .or. &
            allocated(problem%floating))) return
        message = 'Declare at most one parallel conductivity shape hook'
        if (associated(problem%g_par_shape) .and. associated(problem%g_par_shape_3d)) &
            return
        status = 0
        message = 'A+D regularised candidate; Dirichlet data supplied in the seed'
        if (allocated(problem%fitted)) &
            message = 'Frozen-fit A+D candidate; target defects are independent diagnostics'
    end subroutine

    function nc_layout(field) result(lay)
        type(free_b_field_t), intent(in) :: field
        type(nc_layout_t) :: lay
        lay%modes = ubound(field%b, 2); lay%nb = 2*lay%modes + 1
        lay%period = field%period
        lay%na1 = field%fs%sp(1)%ndof; lay%n0 = field%fs%n0
        lay%nb2 = field%fs%sp(2)%ndof
        lay%na = lay%na1*lay%nb; lay%nv = lay%n0*lay%nb
        lay%ia = 0; lay%il = lay%na; lay%ip = lay%na + lay%nv
        lay%iphi = lay%na + 2*lay%nv; lay%iv = lay%na + 3*lay%nv + 1
        lay%n = lay%iv
    end function

    function nc_fixed(field, problem) result(mask)
        ! Dirichlet dofs: A trace (normal B and toroidal flux), lambda,
        ! p = p_b and Phi = 0 on the boundary, in every block. V is free.
        ! Floating-conductor nodes of the mode-0 lambda and Phi are free
        ! (tied, see nc_reduce).
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in), optional :: problem
        logical, allocatable :: mask(:)
        type(nc_layout_t) :: lay
        integer :: b
        lay = nc_layout(field)
        allocate (mask(lay%n))
        do b = 0, lay%nb - 1
            mask(lay%ia + b*lay%na1 + 1:lay%ia + (b + 1)*lay%na1) = &
                field%fs%sp(1)%bnd
            mask(lay%il + b*lay%n0 + 1:lay%il + (b + 1)*lay%n0) = field%fs%sp(0)%bnd
            mask(lay%ip + b*lay%n0 + 1:lay%ip + (b + 1)*lay%n0) = field%fs%sp(0)%bnd
            mask(lay%iphi + b*lay%n0 + 1:lay%iphi + (b + 1)*lay%n0) = &
                field%fs%sp(0)%bnd
        end do
        mask(lay%iv) = .false.
        if (.not. present(problem)) return
        if (problem%closure%drive == 'V') mask(lay%iv) = .true.
        if (allocated(problem%coil_drive)) then
            mask(lay%ia + 1:lay%ia + lay%na) = .false.
            mask(lay%il + 1:lay%il + lay%nv) = .false.
            ! Existing PR47 gauge and covariant toroidal A-period pins.
            mask(lay%il + 1) = .true.
            mask(lay%ia + field%fs%nn + 1) = .not. problem%net_current
        end if
        if (.not. allocated(problem%floating)) return
        where (problem%floating) mask(lay%il + 1:lay%il + lay%n0) = .false.
        where (problem%floating) mask(lay%iphi + 1:lay%iphi + lay%n0) = .false.
    end function

    function representative(field, problem) result(rep)
        ! rep(i) = i, except tied floating dofs, which map to the first one.
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: problem
        integer, allocatable :: rep(:)
        type(nc_layout_t) :: lay
        integer :: i, first
        lay = nc_layout(field)
        rep = [(i, i=1, lay%n)]
        if (.not. allocated(problem%floating)) return
        first = findloc(problem%floating, .true., 1)
        if (first == 0) return
        do i = 1, lay%n0
            if (.not. problem%floating(i)) cycle
            rep(lay%il + i) = lay%il + first
            rep(lay%iphi + i) = lay%iphi + first
        end do
    end function

    subroutine nc_reduce(field, problem, r)
        ! Rows of tied dofs summed into their representative; the others
        ! become zero. Fixed rows are zero already.
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: problem
        real(dp), intent(inout) :: r(:)
        integer, allocatable :: rep(:)
        integer :: i
        rep = representative(field, problem)
        do i = 1, size(r)
            if (rep(i) == i) cycle
            r(rep(i)) = r(rep(i)) + r(i)
            r(i) = 0
        end do
    end subroutine

    subroutine operators(field, problem, ops, status)
        type(free_b_field_t), intent(in), target :: field
        type(nc_problem_t), intent(in) :: problem
        type(nc_ops_t), intent(out) :: ops
        integer, intent(out) :: status
        type(fortsparse_status_t) :: st
        type(map_metric_t) :: k1, k2
        type(csc_t) :: ct
        real(dp), allocatable :: g(:)
        real(dp) :: energy, volume
        integer :: t, nln, modes
        character(160) :: message
        call nc_validate(problem, status, message)
        if (status /= 0) return
        status = 1
        if (.not. allocated(field%b)) return
        if (field%fs%cyl_r0 > 0) return
        modes = ubound(field%b, 2)
        ops%nphi = 4*modes + 1
        if (problem%nphi > 0) ops%nphi = problem%nphi
        if (ops%nphi < 2*modes + 1) return
        if (allocated(problem%background)) then
            if (any(shape(problem%background) /= [3, ops%nphi, field%fs%nq, &
                field%fs%mm%topology%n_triangles])) return
        end if
        if (allocated(problem%bootstrap)) then
            if (any(shape(problem%bootstrap) /= [3, ops%nphi, field%fs%nq, &
                field%fs%mm%topology%n_triangles])) return
        end if
        if (allocated(problem%floating)) then
            if (size(problem%floating) /= field%fs%n0) return
            if (any(problem%floating .and. .not. field%fs%sp(0)%bnd)) return
        end if
        if (allocated(problem%coil_drive)) then
            if (.not. problem%net_current) then
                if (problem%closure%drive /= 'I_phi') return
                if (abs(problem%current) > 0) return
            end if
            if (allocated(problem%floating)) return
            if (size(problem%coil_drive) /= field%fs%sp(1)%ndof*(2*modes + 1)) return
            if (.not. all(ieee_is_finite(problem%coil_drive))) return
            if (problem%exterior%nrow /= size(problem%coil_drive)) return
            if (problem%exterior%ncol /= size(problem%coil_drive)) return
            if (.not. allocated(problem%exterior%val)) return
            if (.not. all(ieee_is_finite(problem%exterior%val))) return
        end if
        nln = field%fs%nln
        do t = 1, field%fs%mm%topology%n_triangles
            if (any(field%fs%sp(1)%dof(nln + 1:, t) &
                /= field%fs%nn + field%fs%sp(0)%dof(:, t))) return
        end do
        ! Exact constant forms avoid mode-pair quadrature storage. Both the
        ! assembled reference and the action retain the same FEEC operators.
        if (field%period < 1) return
        if (associated(problem%map)) then
            ! Physical forms <curl dA . B> and <dA . grad lambda> pulled back:
            ! K2 = J P2^T P2 and K1 = J P1^T P1 of the map.
            if (problem%map%modes > 0 .and. problem%map%period /= field%period) return
            k1%fs => field%fs; k1%map => problem%map; k1%space = 1
            k2%fs => field%fs; k2%map => problem%map; k2%space = 2
            call meridian_fourier_curl(field%fs, modes, ops%c, status, field%period)
            if (status /= 0) return
            call meridian_fourier_curl_curl(field%fs, modes, ops%nphi, k2, ops%s, &
                status, field%period)
            if (status /= 0) return
            call meridian_fourier_gradient_coupling(field%fs, modes, ops%nphi, k1, &
                ops%mg, status, field%period)
            if (status /= 0) return
            call nn_harmonic_forms(field, k2, ops%nphi, g, energy, volume, status)
            if (status /= 0) return
            status = 1
            call csc_transpose(ops%c, ct, st)
            if (.not. status_ok(st)) return
            ops%harmonic = field%f_vac*csc_matvec(ct, g)
            status = 0
        else
            call meridian_fourier_identity_forms(field%fs, modes, &
                ops%c, ops%s, ops%mg, status, field%period)
        end if
        if (status /= 0) return
        status = 1
        call csc_transpose(ops%mg, ops%mgt, st)
        if (.not. status_ok(st)) return
        status = 0
    end subroutine

    subroutine nc_residual(field, problem, x, r, status, boundary_rows)
        ! Default: fixed rows zero and ties reduced. boundary_rows returns
        ! all weak rows before those reductions and the current drive target.
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: problem
        real(dp), intent(in) :: x(:)
        real(dp), allocatable, intent(out) :: r(:)
        integer, intent(out) :: status
        logical, intent(in), optional :: boundary_rows
        type(nc_ops_t) :: ops
        call operators(field, problem, ops, status)
        if (status /= 0) return
        call residual_ops(field, problem, ops, x, r, status, boundary_rows)
    end subroutine

    subroutine residual_ops(field, problem, ops, x, r, status, boundary_rows)
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: problem
        type(nc_ops_t), intent(in) :: ops
        real(dp), intent(in) :: x(:)
        real(dp), allocatable, intent(out) :: r(:)
        integer, intent(out) :: status
        logical, intent(in), optional :: boundary_rows
        type(nc_layout_t) :: lay
        real(dp), allocatable :: b(:), rl(:, :), jb(:, :), jd(:, :)
        integer :: t, nt, st, failure
        status = 1
        lay = nc_layout(field)
        if (size(x) /= lay%n) return
        if (.not. all(ieee_is_finite(x))) return
        b = csc_matvec(ops%c, x(lay%ia + 1:lay%ia + lay%na))
        allocate (r(lay%n))
        r = 0
        r(lay%ia + 1:lay%ia + lay%na) = &
            csc_matvec(ops%s, x(lay%ia + 1:lay%ia + lay%na))/field%mu0 &
            + csc_matvec(ops%mg, x(lay%il + 1:lay%il + lay%nv))
        if (allocated(ops%harmonic)) r(lay%ia + 1:lay%ia + lay%na) = &
            r(lay%ia + 1:lay%ia + lay%na) + ops%harmonic/field%mu0
        r(lay%il + 1:lay%il + lay%nv) = &
            csc_matvec(ops%mgt, x(lay%ia + 1:lay%ia + lay%na))
        nt = field%fs%mm%topology%n_triangles
        allocate (rl(local_rows(field, lay), nt), jb(1, 1), jd(1, 1))
        failure = 0
        !$omp parallel do default(shared) private(t, st) firstprivate(jb, jd) &
        !$omp& schedule(static) reduction(max:failure)
        do t = 1, nt
            call element(field, problem, lay, ops%nphi, b, x, t, .false., &
                rl(:, t), jb, jd, st)
            failure = max(failure, st)
        end do
        !$omp end parallel do
        if (failure /= 0) then
            status = failure
            return
        end if
        do t = 1, nt
            call scatter_residual(field, lay, t, rl(:, t), r)
        end do
        if (allocated(problem%coil_drive)) then
            r(lay%ia + 1:lay%ia + lay%na) = r(lay%ia + 1:lay%ia + lay%na) &
                + (csc_matvec(problem%exterior, x(lay%ia + 1:lay%ia + lay%na)) &
                   - problem%coil_drive)/field%mu0
        end if
        if (present(boundary_rows)) then
            if (boundary_rows) then
                status = 0
                if (.not. all(ieee_is_finite(r))) status = 1
                return
            end if
        end if
        r(lay%iv) = r(lay%iv) - problem%current
        where (nc_fixed(field, problem)) r = 0
        call nc_reduce(field, problem, r)
        if (.not. all(ieee_is_finite(r))) return
        status = 0
    end subroutine

    subroutine nc_jacobian(field, problem, x, jac, status)
        ! Exact Jacobian of the unreduced residual, before the Dirichlet
        ! and tie reductions.
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: problem
        real(dp), intent(in) :: x(:)
        type(csc_t), intent(out) :: jac
        integer, intent(out) :: status
        type(nc_ops_t) :: ops
        call operators(field, problem, ops, status)
        if (status /= 0) return
        call jacobian_ops(field, problem, ops, x, jac, status)
    end subroutine

    subroutine jacobian_ops(field, problem, ops, x, jac, status)
        !$      use omp_lib, only: omp_get_max_threads
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: problem
        type(nc_ops_t), intent(in) :: ops
        real(dp), intent(in) :: x(:)
        type(csc_t), intent(out) :: jac
        integer, intent(out) :: status
        type(nc_layout_t) :: lay
        type(csc_t) :: xb, xbc
        type(fortsparse_status_t) :: st
        real(dp), allocatable :: b(:), rl(:, :), jb(:, :, :), jd(:, :, :)
        real(dp), allocatable :: vals(:), bvals(:)
        integer, allocatable :: rows(:), cols(:), brows(:), bcols(:)
        ! Triplet counts exceed huge(0) at order 4 (n = 947605).
        integer(int64), allocatable :: ob(:), od(:)
        integer(int64) :: count, bcount
        integer :: t, t0, t1, nt, nr, n2, nd, ierr, failure, nc, k
        status = 1
        lay = nc_layout(field)
        if (size(x) /= lay%n) return
        if (.not. all(ieee_is_finite(x))) return
        b = csc_matvec(ops%c, x(lay%ia + 1:lay%ia + lay%na))
        nt = field%fs%mm%topology%n_triangles
        nr = local_rows(field, lay); n2 = field%fs%sp(2)%nloc*lay%nb
        nd = 2*field%fs%nl0*lay%nb + 1
        nc = chunk
        !$      nc = max(chunk, 2*omp_get_max_threads())
        allocate (rl(nr, nc), jb(nr, n2, nc), jd(nr, nd, nc))
        allocate (ob(nc + 1), od(nc + 1))
        allocate (rows(16), cols(16), vals(16), brows(16), bcols(16), bvals(16))
        count = 0; bcount = 0
        do t0 = 1, nt, nc
            t1 = min(nt, t0 + nc - 1)
            failure = 0
            ob = 0; od = 0
            !$omp parallel do default(shared) private(t, k, ierr) schedule(static) &
            !$omp& reduction(max:failure)
            do t = t0, t1
                k = t - t0 + 1
                call element(field, problem, lay, ops%nphi, b, x, t, .true., &
                    rl(:, k), jb(:, :, k), jd(:, :, k), ierr)
                failure = max(failure, ierr)
                ob(k + 1) = count_nonzero(jb(:, :, k))
                od(k + 1) = count_nonzero(jd(:, :, k))
            end do
            !$omp end parallel do
            if (failure /= 0) then
                status = failure
                return
            end if
            ! Offsets in element order: the triplets are those of a serial
            ! scatter, so the assembled matrix does not depend on threads.
            ob(1) = bcount; od(1) = count
            do k = 1, t1 - t0 + 1
                ob(k + 1) = ob(k) + ob(k + 1)
                od(k + 1) = od(k) + od(k + 1)
            end do
            call reserve(brows, bcols, bvals, ob(t1 - t0 + 2))
            call reserve(rows, cols, vals, od(t1 - t0 + 2))
            !$omp parallel do default(shared) private(t, k) schedule(static)
            do t = t0, t1
                k = t - t0 + 1
                call scatter_jacobian(field, lay, t, jb(:, :, k), jd(:, :, k), &
                    rows, cols, vals, od(k), brows, bcols, bvals, ob(k))
            end do
            !$omp end parallel do
            bcount = ob(t1 - t0 + 2); count = od(t1 - t0 + 2)
        end do
        call csc_from_triplet(lay%n, lay%nb2*lay%nb, brows(:bcount), &
            bcols(:bcount), bvals(:bcount), xb, st)
        if (.not. status_ok(st)) return
        deallocate (brows, bcols, bvals)
        call csc_matmul(xb, ops%c, xbc, st)
        if (.not. status_ok(st)) return
        call append(xbc, 0, lay%ia, 1.0_dp, rows, cols, vals, count)
        call append(ops%s, lay%ia, lay%ia, 1/field%mu0, rows, cols, vals, count)
        if (allocated(problem%coil_drive)) call append(problem%exterior, &
            lay%ia, lay%ia, 1/field%mu0, rows, cols, vals, count)
        call append(ops%mg, lay%ia, lay%il, 1.0_dp, rows, cols, vals, count)
        call append(ops%mgt, lay%il, lay%ia, 1.0_dp, rows, cols, vals, count)
        call csc_from_triplet(lay%n, lay%n, rows(:count), cols(:count), &
            vals(:count), jac, st)
        if (.not. status_ok(st)) return
        if (.not. all(ieee_is_finite(jac%val))) return
        status = 0
    end subroutine

    subroutine nc_solve(field, problem, x, report, status, tol, max_steps)
        ! Newton solution of the coupled problem (nc_newton). On entry
        ! x is the seed; its fixed entries are the boundary data and tied
        ! entries must agree. On exit the field holds B = curl A (all
        ! modes), psi = a of mode 0 and the transported p blocks.
        ! Tangents and adjoints of the converged state are solves with the
        ! same Jacobian (equation level); the iteration is not differentiated.
        type(free_b_field_t), intent(inout), target :: field
        type(nc_problem_t), intent(in), target :: problem
        real(dp), intent(inout) :: x(:)
        type(nc_report_t), intent(out) :: report
        integer, intent(out) :: status
        real(dp), intent(in), optional :: tol
        integer, intent(in), optional :: max_steps
        type(nc_layout_t) :: lay
        type(nc_ops_t), target :: ops
        type(coupled_system_t) :: system
        real(dp), allocatable :: load(:)
        logical, allocatable :: mask(:)
        integer, allocatable :: rep(:)
        real(dp) :: target
        integer :: steps, st
        character(160) :: why
        status = 1
        target = 1.0e-11_dp; steps = 30
        if (present(tol)) target = tol
        if (present(max_steps)) steps = min(max_steps, 40)
        call nc_validate(problem, status, report%message)
        if (status /= 0) return
        status = 1
        call operators(field, problem, ops, st)
        if (st /= 0) return
        lay = nc_layout(field)
        if (size(x) /= lay%n) return
        if (problem%closure%drive == 'V') x(lay%iv) = problem%voltage
        mask = nc_fixed(field, problem)
        rep = representative(field, problem)
        if (any(abs(x - x(rep)) > 0)) return
        call source_load(field, problem, lay, ops%nphi, load, st)
        if (st /= 0) return
        ! R_p(B,0) is exactly the negative assembled pressure drive, including
        ! frozen weak flux, so with zero drive and zero pressure data p=0 for
        ! every B (chi_perp>0). Keep that subspace exact: sparse-LU rounding
        ! would otherwise give p~roundoff, whose scale-free relative backward
        ! error rejects every line-search step in a zero-beta equilibrium.
        if (maxval(abs(load(lay%ip + 1:lay%iphi))) <= 0) then
            if (maxval(abs(x(lay%ip + 1:lay%iphi))) <= 0) then
                mask(lay%ip + 1:lay%iphi) = .true.
                ! Zero pressure and zero drive also give Phi=V=0 exactly, but a
                ! frozen fit may carry signed current with zero scalar and
                ! pressure load, so its potential and voltage stay live.
                if (maxval(abs(x(lay%iphi + 1:lay%iv))) <= 0 .and. &
                    .not. allocated(problem%fitted)) then
                    if ((problem%closure%drive == 'I_phi' .and. problem%current == 0) &
                        .or. (problem%closure%drive == 'V' .and. problem%voltage == 0)) &
                        mask(lay%iphi + 1:lay%iv) = .true.
                end if
            end if
        end if
        system%field => field; system%problem => problem; system%ops => ops
        system%mask = mask; system%rep = rep; system%load = load
        system%before = [lay%ia, lay%il, lay%ip, lay%iphi, lay%iv - 1]
        system%last = [lay%il, lay%ip, lay%iphi, lay%iv - 1, lay%iv]
        system%multiplier = 2
        call nc_newton(system, x, report, st, target, steps, why)
        if (st == -1) return
        if (st /= 0) then
            status = st
            select case (st)
            case (ISLAND_NULL_FIELD)
                report%message = &
                    'Null field: A+D requires |B| > 0, with no floor'
            case (ISLAND_BAD_DATA)
                report%message = &
                    'Nonfinite source/field or nonpositive conductivity shape'
            case default
                report%message = 'NN2 assembly or nonlinear solve failed'
                if (len_trim(why) > 0) report%message = why
            end select
            return
        end if
        call nc_store(field, x, st)
        if (st /= 0) return
        report%voltage = x(lay%iv)
        report%multiplier = maxval(abs(x(lay%il + 1:lay%il + lay%nv)))
        call nn_divergence(field, report%divergence, st)
        if (st /= 0) return
        status = 0
    end subroutine

    subroutine coupled_residual(self, x, r, status)
        class(coupled_system_t), intent(in) :: self
        real(dp), intent(in) :: x(:)
        real(dp), allocatable, intent(out) :: r(:)
        integer, intent(out) :: status
        call residual_ops(self%field, self%problem, self%ops, x, r, status)
    end subroutine coupled_residual

    subroutine coupled_jacobian(self, x, jac, status)
        class(coupled_system_t), intent(in) :: self
        real(dp), intent(in) :: x(:)
        type(csc_t), intent(out) :: jac
        integer, intent(out) :: status
        call jacobian_ops(self%field, self%problem, self%ops, x, jac, status)
    end subroutine coupled_jacobian

    subroutine nc_newton(system, x, report, status, tol, steps, why)
        ! Newton with the exact Jacobian. A step is accepted when the
        ! correction that the same Jacobian still asks for shrinks (Deuflhard's
        ! natural monotonicity test) or when the residual falls. The residual
        ! alone misleads at large chi_par/chi_perp: it grows with chi_par
        ! times the small field error of a good step. Converged is a blockwise
        ! backward error |r|/(|J||x| + load) <= tol with a small correction, or
        ! kept over two more steps where rounding sets the correction (a block
        ! that vanishes). At high anisotropy a small residual alone can belong
        ! to a near-singular Jacobian, far from the solution.
        ! status is 0, -1 (not converged) or the assembly's code.
        class(newton_system_t), intent(in) :: system
        real(dp), intent(inout) :: x(:)
        type(nc_report_t), intent(inout) :: report
        integer, intent(out) :: status
        real(dp), intent(in) :: tol
        integer, intent(in) :: steps
        character(*), intent(out) :: why
        type(csc_t) :: jac
        type(newton_factor_t), target :: own
        type(newton_factor_t), pointer :: factor
        real(dp), allocatable :: r(:), rt(:), dx(:), trial(:), scale(:)
        real(dp) :: w(size(system%last)), merit, alpha, left
        integer :: it, extra, ls, nb
        logical :: silent(size(system%last))
        ! No correction is known before the first step, so one is always taken.
        why = ''; left = huge(1.0_dp); extra = 0
        factor => own
        if (associated(system%kept)) factor => system%kept
        nb = size(system%last)
        do it = 0, steps
            ! After a step, r is already the residual of the accepted trial.
            if (it == 0) call system%residual(x, r, status)
            if (status /= 0) exit
            call system%jacobian(x, jac, status)
            if (status /= 0) exit
            ! The load keeps the pressure rows scaled when the seed has p = 0.
            scale = row_scale(x)
            w = backward(r)
            report%history(it) = maxval(w); report%residual(:nb) = w
            report%newton_steps = it
            if (maxval(w) <= tol) then
                if (left <= correction_tol .or. extra == 2) exit
                extra = extra + 1
            else
                extra = 0
            end if
            if (it == steps) then
                if (extra < 2) status = -1
                exit
            end if
            call nc_newton_step(jac, system%mask, system%rep, -r, factor%solver, &
                factor%factored, dx, status, why)
            if (status /= 0) exit
            ! The line search scales by |J|(|x| + |dx|): a block that is zero
            ! in x (p or Phi of a vacuum seed) is scaled by its step.
            scale = row_scale(abs(x) + abs(dx))
            merit = sum(backward(r)**2)
            alpha = 1
            do ls = 1, 12
                trial = x + alpha*dx
                call system%residual(trial, rt, status)
                if (status == 0) then
                    if (correction_shrinks()) exit
                    if (sum(backward(rt)**2) < merit) exit
                end if
                alpha = alpha/2
            end do
            if (ls > 12) then
                ! At the rounding floor no step helps a solved state.
                if (extra == 2 .or. (extra == 1 .and. left <= sqrt(tol))) then
                    status = 0
                else if (status == 0) then
                    status = 1
                    why = 'No step decreases the residual or the correction'
                end if
                exit
            end if
            x = trial
            call move_alloc(rt, r)
        end do
        if (own%factored) call sparse_destroy(own%solver)
    contains
        function row_scale(size_of) result(rows)
            ! |J| m + load with m = |x| plus the block maximum, so that a block
            ! that vanishes still sets the scale of the rows it couples to.
            ! Also marks the silent blocks: without load and too small to change
            ! the rows of any other block, they hold only rounding, whose
            ! relative size says nothing about convergence.
            real(dp), intent(in) :: size_of(:)
            real(dp) :: rows(size(size_of)), part(size(size_of), nb), effect
            integer :: k, i
            do k = 1, nb
                associate (lo => system%before(k) + 1, hi => system%last(k))
                    rows = 0
                    rows(lo:hi) = abs(size_of(lo:hi)) + maxval(abs(size_of(lo:hi)))
                    part(:, k) = nc_abs_matvec(jac, rows)
                end associate
            end do
            rows = sum(part, 2) + system%load
            do k = 1, nb
                associate (lo => system%before(k) + 1, hi => system%last(k))
                    part(lo:hi, k) = 0
                    effect = maxval(part(:, k)/max(tiny(1.0_dp), rows))
                    silent(k) = effect > 0 .and. effect <= epsilon(1.0_dp) &
                        .and. all(system%load(lo:hi) <= 0)
                end associate
            end do
            do i = 1, size(rows)
                if (system%rep(i) == i) cycle
                rows(system%rep(i)) = rows(system%rep(i)) + rows(i)
                rows(i) = 0
            end do
        end function row_scale

        function backward(v) result(e)
            real(dp), intent(in) :: v(:)
            real(dp) :: e(nb)
            integer :: k
            e = 0
            do k = 1, nb
                if (silent(k)) cycle
                associate (lo => system%before(k) + 1, hi => system%last(k))
                    e(k) = norm2(v(lo:hi))/max(tiny(1.0_dp), norm2(scale(lo:hi)))
                end associate
            end do
        end function backward

        logical function correction_shrinks()
            ! |next| < (1 - alpha/2)|dx| for the correction next after the
            ! step, each block scaled by its size. |next| estimates the
            ! relative error that remains.
            real(dp), allocatable :: next(:)
            real(dp) :: change(2), block_size
            integer :: k, bad
            correction_shrinks = .false.
            call nc_newton_step(jac, system%mask, system%rep, -rt, factor%solver, &
                factor%factored, next, bad, why)
            if (bad /= 0) return
            change = 0
            do k = 1, nb
                if (k == system%multiplier .or. silent(k)) cycle
                associate (lo => system%before(k) + 1, hi => system%last(k))
                    block_size = norm2(x(lo:hi)) + norm2(dx(lo:hi))
                    if (block_size <= 0) cycle
                    change = change + ([norm2(next(lo:hi)), norm2(dx(lo:hi))]/block_size)**2
                end associate
            end do
            left = sqrt(change(1))
            correction_shrinks = change(1) < (1 - alpha/2)**2*change(2)
        end function correction_shrinks
    end subroutine nc_newton

    subroutine nc_continue(field, problem, x, report, status, tol, decades, &
            max_steps)
        ! Natural-parameter continuation in the anisotropy: chi_par/chi_perp
        ! = rc^s and g_par/g_perp = rg^s (rc, rg the targets of problem; the
        ! perpendicular chi_perp and parallel g_par are kept) for s from 0 to
        ! 1. Each stage is nc_solve to tol seeded by the previous converged
        ! state, so the end point is the discrete solution at the target and
        ! does not depend on the path. The Newton basin shrinks like
        ! 1/ratio (the pressure rows carry chi_par b(A).grad p, so a b error
        ! enters times chi_par), while the solution itself moves little with
        ! the ratio. Steps are at most `decades` of the larger ratio (default
        ! 1); a stage that fails or needs more than max_steps (default 12)
        ! Newton steps is retried from the last converged state with half
        ! the step, down to 1/64 decade. report is the last stage's, with
        ! the stage count and the total Newton steps.
        type(free_b_field_t), intent(inout), target :: field
        type(nc_problem_t), intent(in), target :: problem
        real(dp), intent(inout) :: x(:)
        type(nc_report_t), intent(out), target :: report
        integer, intent(out) :: status
        real(dp), intent(in), optional :: tol, decades
        integer, intent(in), optional :: max_steps
        type(nc_problem_t), target :: stage
        type(anisotropy_stage_t) :: anisotropy_stage
        type(continuation_options_t) :: path
        type(continuation_report_t) :: walked
        real(dp), allocatable :: xs(:)
        real(dp) :: span, ds_max, target
        integer :: steps, st
        status = 1
        target = 1.0e-11_dp; ds_max = 1; steps = 12
        if (present(tol)) target = tol
        if (present(decades)) ds_max = decades
        if (present(max_steps)) steps = max_steps
        call nc_validate(problem, status, report%message)
        if (status /= 0) return
        status = 1
        if (ds_max <= 0) return
        if (problem%chi_perp <= 0 .or. problem%chi_par < problem%chi_perp) return
        if (problem%g_perp <= 0 .or. problem%g_par < problem%g_perp) return
        span = max(log10(problem%chi_par/problem%chi_perp), &
            log10(problem%g_par/problem%g_perp))
        stage = problem
        anisotropy_stage%field => field; anisotropy_stage%problem => problem
        anisotropy_stage%stage => stage; anisotropy_stage%report => report
        anisotropy_stage%tol = target; anisotropy_stage%max_steps = steps
        if (span <= 0) then
            ! isotropic: one plain solve
            xs = x
            call anisotropy_stage%solve(1.0_dp, xs, walked%total_steps, st)
            report%stages = 1; report%total_steps = walked%total_steps
            if (st /= 0) return
            x = xs; status = 0
            return
        end if
        ! the shared driver (fortfem_parameter_continuation): the isotropic
        ! problem first, then steps of at most ds_max in s, halved on failure
        path%max_step = min(1.0_dp, ds_max/span)
        path%min_step = 1.0_dp/(64*span)
        call continuation_run(anisotropy_stage, x, path, walked, st)
        report%stages = walked%stages; report%total_steps = walked%total_steps
        if (st == 0) status = 0
    end subroutine

    subroutine anisotropy_stage_solve(self, s, x, steps, status)
        ! nc_solve at the anisotropy of s from x.
        class(anisotropy_stage_t), intent(inout) :: self
        real(dp), intent(in) :: s
        real(dp), intent(inout) :: x(:)
        integer, intent(out) :: steps, status
        associate (stage => self%stage, problem => self%problem)
            stage%chi_par = problem%chi_perp*(problem%chi_par/problem%chi_perp)**s
            stage%g_perp = problem%g_par/(problem%g_par/problem%g_perp)**s
            if (s >= 1) then
                stage%chi_par = problem%chi_par; stage%g_perp = problem%g_perp
            end if
        end associate
        call nc_solve(self%field, self%stage, x, self%report, status, tol=self%tol, &
            max_steps=self%max_steps)
        steps = self%report%newton_steps
    end subroutine

    subroutine source_load(field, problem, lay, nphi, load, status)
        ! Absolute weak source on the pressure rows (the phi rule of the
        ! residual) and |I_phi| on the loop row; zero elsewhere.
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: problem
        type(nc_layout_t), intent(in) :: lay
        integer, intent(in) :: nphi
        real(dp), allocatable, intent(out) :: load(:)
        integer, intent(out) :: status
        real(dp), allocatable :: local(:, :)
        integer :: t, bk, st, failure, nt
        allocate (load(lay%n))
        load = 0
        nt = field%fs%mm%topology%n_triangles
        allocate (local(field%fs%nl0*lay%nb, nt))
        failure = 0
        !$omp parallel do default(shared) private(t,st) reduction(max:failure) &
        !$omp& schedule(static)
        do t = 1, nt
            call pressure_source_element(field, problem, lay, nphi, t, local(:, t), st)
            failure = max(failure, st)
        end do
        !$omp end parallel do
        status = failure
        if (status /= 0) return
        do t = 1, nt
            do bk = 1, lay%nb
                associate (g => lay%ip + (bk - 1)*lay%n0 + field%fs%sp(0)%dof(:, t))
                    load(g) = load(g) &
                        + local((bk - 1)*field%fs%nl0 + 1:bk*field%fs%nl0, t)
                end associate
            end do
        end do
        load = abs(load)
        if (allocated(problem%coil_drive)) &
            load(lay%ia + 1:lay%ia + lay%na) = abs(problem%coil_drive)/field%mu0
        load(lay%iv) = abs(problem%current)
        where (nc_fixed(field, problem)) load = 0
        status = 0
    end subroutine

    subroutine pressure_source_element(field, problem, lay, nphi, t, load, status)
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: problem
        type(nc_layout_t), intent(in) :: lay
        integer, intent(in) :: nphi, t
        real(dp), intent(out) :: load(:)
        integer, intent(out) :: status
        real(dp) :: val(field%fs%nl0), grad(2, field%fs%nl0), xq(2), wq
        real(dp) :: tr(lay%nb), dtr(lay%nb), phi, src, flux(3), drive
        real(dp) :: pb(3, 3), pq(3, 3), jw, xp(2)
        integer :: q, j, bk, n0
        load = 0; n0 = field%fs%nl0
        do q = 1, field%fs%nq
            call meridian_qgrad(field%fs, t, q, xq, wq, val, grad, status)
            if (status /= 0) return
            do j = 1, nphi
                phi = 2*acos(-1.0_dp)*(j - 1)/(nphi*lay%period)
                call point_frame(field, problem, t, val, grad, xq, phi, pb, pq, jw, &
                    xp, status)
                if (status /= 0) return
                call nc_source_data(problem, xp, phi, src, flux, drive, status)
                if (status /= 0) return
                src = jw*src; flux = jw*matmul(flux, pq)
                call trig(lay%modes, phi, tr, dtr, lay%period)
                do bk = 1, lay%nb
                    load((bk - 1)*n0 + 1:bk*n0) = load((bk - 1)*n0 + 1:bk*n0) &
                        + wq/nphi*(tr(bk)*(val*src + grad(1, :)*flux(1) &
                        + grad(2, :)*flux(3)) + dtr(bk)*val*flux(2)/xq(1))
                end do
            end do
        end do
        status = 0
    end subroutine

    subroutine nc_store(field, x, status)
        ! B modes in NN1's convention B = B_0 + 2 Re(B_n e^{i n phi}), so
        ! B_n = (c - i s)/2 for the cosine/sine blocks c, s.
        type(free_b_field_t), intent(inout) :: field
        real(dp), intent(in) :: x(:)
        integer, intent(out) :: status
        type(nc_layout_t) :: lay
        type(csc_t) :: c
        real(dp), allocatable :: bv(:)
        integer :: n, m
        lay = nc_layout(field)
        status = 1
        if (size(x) /= lay%n) return
        call meridian_fourier_curl(field%fs, lay%modes, c, status, field%period)
        if (status /= 0) return
        bv = csc_matvec(c, x(lay%ia + 1:lay%ia + lay%na))
        m = lay%nb2
        field%b(:, 0) = cmplx(bv(:m), 0.0_dp, dp)
        do n = 1, lay%modes
            field%b(:, n) = cmplx(bv((2*n - 1)*m + 1:2*n*m), &
                -bv(2*n*m + 1:(2*n + 1)*m), dp)/2
        end do
        field%psi = x(lay%ia + field%fs%nn + 1:lay%ia + lay%na1)
        field%p = x(lay%ip + 1:lay%ip + lay%nv)
        status = 0
    end subroutine

    subroutine nc_source_data(problem, x, phi, s, flux, drive, status)
        type(nc_problem_t), intent(in) :: problem
        real(dp), intent(in) :: x(2), phi
        real(dp), intent(out) :: s, flux(3), drive
        integer, intent(out) :: status
        real(dp) :: points(3, 1), f(3, 1), d(1)
        s = 0; flux = 0; drive = 0; status = ISLAND_BAD_DATA
        if (allocated(problem%fitted)) then
            points(:, 1) = [x, phi]
            call problem%fitted%data(points, f, d, status)
            if (status /= 0) then
                status = ISLAND_BAD_DATA
                return
            end if
            flux = f(:, 1); drive = d(1)
        else if (associated(problem%source_3d)) then
            s = problem%source_3d(x, phi)
        else if (associated(problem%source_flux)) then
            call problem%source_flux([x, phi], flux)
        else if (associated(problem%source)) then
            s = problem%source(x)
        else
            return
        end if
        status = ISLAND_BAD_DATA
        if (.not. ieee_is_finite(s)) return
        if (.not. all(ieee_is_finite(flux))) return
        if (.not. ieee_is_finite(drive)) return
        status = 0
    end subroutine

    subroutine point_data(problem, xq, phi, bq, src, gpar, flux, drive, status)
        ! The action and reference share the residual's declared-data domain.
        type(nc_problem_t), intent(in) :: problem
        real(dp), intent(in) :: xq(2), phi, bq(3)
        real(dp), intent(out) :: src, gpar, flux(3), drive
        integer, intent(out) :: status
        gpar = problem%g_par
        if (associated(problem%g_par_shape)) then
            gpar = gpar*problem%g_par_shape(xq)
        else if (associated(problem%g_par_shape_3d)) then
            gpar = gpar*problem%g_par_shape_3d(xq, phi)
        end if
        status = ISLAND_BAD_DATA
        if (.not. ieee_is_finite(gpar)) return
        if (gpar <= 0) return
        call nc_source_data(problem, xq, phi, src, flux, drive, status)
        if (status /= 0) return
        status = ISLAND_BAD_DATA
        if (.not. all(ieee_is_finite(bq))) return
        status = ISLAND_NULL_FIELD
        if (dot_product(bq, bq) <= tiny(1.0_dp)) return
        status = 0
    end subroutine

    subroutine point_frame(field, problem, t, val, grad, xq, phi, pb, pg, jw, xp, &
                           status)
        ! Reference -> physical cylindrical (R, phi, Z) components at one
        ! quadrature point: B = pb b_ref (2-form), grad = pg grad_ref
        ! (1-form), volume factor jw and the physical (R, Z). Identity
        ! without a map. A physical vector q pairs with a reference test
        ! gradient through jw pg^T q.
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: problem
        integer, intent(in) :: t
        real(dp), intent(in) :: val(:), grad(:, :), xq(2), phi
        real(dp), intent(out) :: pb(3, 3), pg(3, 3), jw, xp(2)
        integer, intent(out) :: status
        real(dp) :: pos(3), p1(3, 3), p2(3, 3), q(3, 3), c, s
        integer :: i
        pb = 0; pg = 0
        do i = 1, 3
            pb(i, i) = 1; pg(i, i) = 1
        end do
        jw = 1; xp = xq; status = 0
        if (.not. associated(problem%map)) return
        call nn_map_point(problem%map, field%fs%sp(0)%dof(:, t), val, grad, xq, phi, &
            pos, p1, p2, jw, status)
        if (status /= 0) return
        status = ISLAND_BAD_DATA
        if (.not. (jw > 0)) return
        c = cos(phi); s = sin(phi)
        q = reshape([c, -s, 0.0_dp, s, c, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [3, 3])
        pb = matmul(q, p2); pg = matmul(q, p1)
        xp = [hypot(pos(1), pos(2)), pos(3)]
        status = 0
    end subroutine

    subroutine nc_background(field, problem, sample, status)
        ! Tabulate a fixed physical field. Its curl is an external current (see %background).
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(inout) :: problem
        procedure(nn_vector_field_i) :: sample
        integer, intent(out) :: status
        real(dp), allocatable :: table(:, :, :, :)
        if (allocated(problem%background)) deallocate (problem%background)
        call nc_tabulate(field, problem, sample, table, status)
        if (status == 0) call move_alloc(table, problem%background)
    end subroutine

    pure function nc_bootstrap(problem, j, q, t) result(k)
        type(nc_problem_t), intent(in) :: problem
        integer, intent(in) :: j, q, t
        real(dp) :: k(3)
        k = 0
        if (allocated(problem%bootstrap)) k = problem%bootstrap(:, j, q, t)
    end function

    subroutine nc_tabulate(field, problem, sample, table, status)
        ! A vector field (R, phi, Z) at the physical points of the solve: phi samples of
        ! problem%nphi, or 4 N + 1, per quadrature point and triangle.
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: problem
        procedure(nn_vector_field_i) :: sample
        real(dp), allocatable, intent(out) :: table(:, :, :, :)
        integer, intent(out) :: status
        real(dp) :: val(field%fs%nl0), grad(2, field%fs%nl0), xq(2), wq, phi
        real(dp) :: pb(3, 3), pq(3, 3), jw, xp(2)
        integer :: nphi, nq, nt, t, q, j, st
        nphi = 4*ubound(field%b, 2) + 1
        if (problem%nphi > 0) nphi = problem%nphi
        nq = field%fs%nq; nt = field%fs%mm%topology%n_triangles
        allocate (table(3, nphi, nq, nt))
        status = 0
        !$omp parallel do default(shared) private(t, q, j, val, grad, xq, wq, &
        !$omp phi, pb, pq, jw, xp, st) reduction(max:status) schedule(dynamic, 4)
        do t = 1, nt
            do q = 1, nq
                call meridian_qgrad(field%fs, t, q, xq, wq, val, grad, st)
                if (st /= 0) then
                    status = max(status, 1)
                    cycle
                end if
                do j = 1, nphi
                    phi = 2*acos(-1.0_dp)*(j - 1)/(nphi*field%period)
                    call point_frame(field, problem, t, val, grad, xq, phi, pb, &
                        pq, jw, xp, st)
                    if (st /= 0) then
                        status = max(status, 1)
                        cycle
                    end if
                    call sample([xp, phi], table(:, j, q, t))
                end do
            end do
        end do
        !$omp end parallel do
        if (status /= 0) return
        status = ISLAND_BAD_DATA
        if (.not. all(ieee_is_finite(table))) return
        status = 0
    end subroutine

    pure integer function local_rows(field, lay) result(nr)
        type(free_b_field_t), intent(in) :: field
        type(nc_layout_t), intent(in) :: lay
        nr = (field%fs%sp(1)%nloc + 2*field%fs%nl0)*lay%nb + 1
    end function

    pure subroutine trig(modes, phi, tr, dtr, period)
        ! tr = 1, cos P phi, sin P phi, cos 2 P phi, ...; dtr = d tr / d phi.
        integer, intent(in) :: modes
        real(dp), intent(in) :: phi
        real(dp), intent(out) :: tr(:), dtr(:)
        integer, intent(in), optional :: period
        integer :: n, per
        per = 1
        if (present(period)) per = period
        tr(1) = 1; dtr(1) = 0
        do n = 1, modes
            tr(2*n) = cos(n*per*phi); tr(2*n + 1) = sin(n*per*phi)
            dtr(2*n) = -n*per*tr(2*n + 1); dtr(2*n + 1) = n*per*tr(2*n)
        end do
    end subroutine

    subroutine element(field, problem, lay, nphi, b, x, t, want, rl, jb, jd, &
                       status)
        ! Local rows [A (n1 per block) | p (n0 per block) | Phi (n0 per
        ! block) | V], block-major. jb columns are local V2 coefficients per
        ! block (chained with the block curl globally), jd columns local p,
        ! Phi per block and V. Orientation signs are applied when scattering.
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: problem
        type(nc_layout_t), intent(in) :: lay
        integer, intent(in) :: nphi
        real(dp), intent(in) :: b(:), x(:)
        integer, intent(in) :: t
        logical, intent(in) :: want
        real(dp), intent(out) :: rl(:), jb(:, :), jd(:, :)
        integer, intent(out) :: status
        real(dp) :: v2(3, field%fs%sp(2)%nloc), v1(3, field%fs%sp(1)%nloc)
        real(dp) :: val(field%fs%nl0), grad(2, field%fs%nl0), xq(2), wq, rr, w
        real(dp) :: bl(field%fs%sp(2)%nloc, lay%nb), pl(field%fs%nl0, lay%nb)
        real(dp) :: fl(field%fs%nl0, lay%nb), bm(3, lay%nb)
        real(dp) :: pv(lay%nb), pg(2, lay%nb), fv(lay%nb), fg(2, lay%nb)
        real(dp) :: tr(lay%nb), dtr(lay%nb), phi
        real(dp) :: bq(3), boot(3), gp(3), gf(3), ephi, gpar, src, cj(3), fq(3)
        real(dp) :: dj(3, 10), dq(3, 6), e(12), two_pi
        real(dp) :: source_flux(3), drive, jdrive(3), ddrive(3)
        real(dp) :: pb(3, 3), pq(3, 3), jw, xp(2), cjt(3), fqt(3)
        ! The meridional basis does not depend on phi: the phi samples are
        ! summed into 3x3 kernels per block pair and contracted once per
        ! quadrature point. A p/Phi gradient column is d = (d_R, d_phi, d_Z)
        ! of the V0 basis; its phi component carries dtr, the others tr.
        real(dp), allocatable :: sab(:, :, :, :), kap(:, :, :, :), kaf(:, :, :, :), &
            kpb(:, :, :, :), kfb(:, :, :, :), kpp(:, :, :, :), kfp(:, :, :, :), &
            kff(:, :, :, :), sav(:, :), sfv(:, :), rbv(:, :), rpv(:, :), rfv(:, :), &
            scratch(:, :)
        real(dp) :: tb(3, 3), tp(3, 3), tf(3, 3), qb(3, 3), qp(3, 3), tv(3), &
            ptb(3, 3), ptp(3, 3), ptf(3, 3), pqb(3, 3), pqp(3, 3), ptv(3), &
            wv(3, lay%nb), dbasis(3, field%fs%nl0), a, c, rvv
        integer :: q, j, k, bk, bl2, i2, j2, n1, n0, n2, nb, ra, rp, rf, rv, cb, cp, cf
        status = 1
        rl = 0
        n1 = field%fs%sp(1)%nloc; n0 = field%fs%nl0; n2 = field%fs%sp(2)%nloc
        nb = lay%nb
        ! Row and column offsets of the local blocks.
        ra = 0; rp = n1*nb; rf = rp + n0*nb; rv = rf + n0*nb + 1
        cb = n2*nb; cp = 0; cf = n0*nb
        if (want) then
            jb = 0; jd = 0
        end if
        if (want) then
            allocate (sab(3, 3, nb, nb), kap(3, 3, nb, nb), kaf(3, 3, nb, nb), &
                kpb(3, 3, nb, nb), kfb(3, 3, nb, nb), kpp(3, 3, nb, nb), &
                kfp(3, 3, nb, nb), kff(3, 3, nb, nb), sav(3, nb), sfv(3, nb), &
                rbv(3, nb), rpv(3, nb), rfv(3, nb), scratch(3, max(n0, n1, n2)))
        end if
        two_pi = 2*acos(-1.0_dp)
        do bk = 1, nb
            bl(:, bk) = b((bk - 1)*lay%nb2 + field%fs%sp(2)%dof(:, t)) &
                *field%fs%sp(2)%sgn(:, t)
            pl(:, bk) = x(lay%ip + (bk - 1)*lay%n0 + field%fs%sp(0)%dof(:, t))
            fl(:, bk) = x(lay%iphi + (bk - 1)*lay%n0 + field%fs%sp(0)%dof(:, t))
        end do
        do q = 1, field%fs%nq
            call meridian_qpoint(field%fs, 2, t, q, xq, wq, v2, status)
            if (status /= 0) return
            call meridian_qpoint(field%fs, 1, t, q, xq, wq, v1, status)
            if (status /= 0) return
            call meridian_qgrad(field%fs, t, q, xq, wq, val, grad, status)
            if (status /= 0) return
            status = 1
            rr = xq(1)
            bm = matmul(v2, bl)
            pv = matmul(val, pl); pg = matmul(grad, pl)
            fv = matmul(val, fl); fg = matmul(grad, fl)
            w = wq/nphi
            if (want) then
                sab = 0; kap = 0; kaf = 0; kpb = 0; kfb = 0; kpp = 0; kfp = 0
                kff = 0; sav = 0; sfv = 0; rbv = 0; rpv = 0; rfv = 0; rvv = 0
            end if
            do j = 1, nphi
                phi = two_pi*(j - 1)/(nphi*lay%period)
                call trig(lay%modes, phi, tr, dtr, lay%period)
                call point_frame(field, problem, t, val, grad, xq, phi, pb, pq, jw, &
                    xp, status)
                if (status /= 0) return
                bq = matmul(bm, tr)
                bq(2) = bq(2) + field%f_vac/rr
                bq = matmul(pb, bq)
                if (allocated(problem%background)) &
                    bq = bq + problem%background(:, j, q, t)
                ephi = x(lay%iv)/(two_pi*xp(1))
                call point_data(problem, xp, phi, bq, src, gpar, &
                    source_flux, drive, status)
                if (status /= 0) return
                status = 1
                gp = [dot_product(pg(1, :), tr), dot_product(pv, dtr)/rr, &
                    dot_product(pg(2, :), tr)]
                gf = [dot_product(fg(1, :), tr), dot_product(fv, dtr)/rr, &
                    dot_product(fg(2, :), tr)]
                gp = matmul(pq, gp); gf = matmul(pq, gf)
                boot = nc_bootstrap(problem, j, q, t)
                call coupled_current(bq(1), bq(2), bq(3), gp(1), gp(2), gp(3), &
                    gf(1), gf(2), gf(3), ephi, gpar, problem%g_perp, boot(1), &
                    boot(2), boot(3), cj(1), cj(2), cj(3))
                call anisotropic_flux(bq(1), bq(2), bq(3), gp(1), gp(2), gp(3), &
                    problem%chi_par, problem%chi_perp, fq(1), fq(2), fq(3))
                if (allocated(problem%fitted)) then
                    call parallel_drive_current(bq(1), bq(2), bq(3), drive, &
                        jdrive(1), jdrive(2), jdrive(3))
                    cj = cj + jdrive
                end if
                fq = fq - source_flux
                ! Physical J and q against reference tests: jw pg^T.
                cjt = jw*matmul(transpose(pq), cj)
                fqt = jw*matmul(transpose(pq), fq)
                do bk = 1, nb
                    rl(ra + (bk - 1)*n1 + 1:ra + bk*n1) = &
                        rl(ra + (bk - 1)*n1 + 1:ra + bk*n1) - w*tr(bk)*matmul(cjt, v1)
                    rl(rp + (bk - 1)*n0 + 1:rp + bk*n0) = &
                        rl(rp + (bk - 1)*n0 + 1:rp + bk*n0) + w*(tr(bk) &
                        *(grad(1, :)*fqt(1) + grad(2, :)*fqt(3) - jw*val*src) &
                        + dtr(bk)*val*fqt(2)/rr)
                    rl(rf + (bk - 1)*n0 + 1:rf + bk*n0) = &
                        rl(rf + (bk - 1)*n0 + 1:rf + bk*n0) + w*(tr(bk) &
                        *(grad(1, :)*cjt(1) + grad(2, :)*cjt(3)) &
                        + dtr(bk)*val*cjt(2)/rr)
                end do
                ! Toroidal current through the physical section: the in-plane
                ! area factor is jw rr/R_phys.
                rl(rv) = rl(rv) + w*jw*cj(2)/xp(1)
                if (.not. want) cycle
                ! Unit tangents: B (3), grad p (3), grad Phi (3), ephi.
                do k = 1, 10
                    e = 0
                    e(k) = 1
                    call coupled_current_jvp(bq(1), bq(2), bq(3), gp(1), gp(2), &
                        gp(3), gf(1), gf(2), gf(3), ephi, gpar, problem%g_perp, &
                        boot(1), boot(2), boot(3), &
                        e(1), e(2), e(3), e(4), e(5), e(6), e(7), e(8), e(9), &
                        e(10), e(11), e(12), 0.0_dp, 0.0_dp, 0.0_dp, dj(1, k), dj(2, k), dj(3, k))
                    if (allocated(problem%fitted)) then
                        call parallel_drive_current_jvp(bq(1), bq(2), bq(3), &
                            drive, e(1), e(2), e(3), 0.0_dp, &
                            ddrive(1), ddrive(2), ddrive(3))
                        dj(:, k) = dj(:, k) + ddrive
                    end if
                end do
                do k = 1, 6
                    e = 0
                    e(k) = 1
                    call anisotropic_flux_jvp(bq(1), bq(2), bq(3), gp(1), gp(2), &
                        gp(3), problem%chi_par, problem%chi_perp, e(1), e(2), &
                        e(3), e(4), e(5), e(6), 0.0_dp, 0.0_dp, dq(1, k), &
                        dq(2, k), dq(3, k))
                end do
                ! Frame-weighted tangents: B columns carry pb, p/Phi
                ! gradient columns pq; test rows carry jw pq^T.
                tb = matmul(dj(:, 1:3), pb); tp = matmul(dj(:, 4:6), pq)
                tf = matmul(dj(:, 7:9), pq); tv = dj(:, 10)/(two_pi*xp(1))
                qb = matmul(dq(:, 1:3), pb); qp = matmul(dq(:, 4:6), pq)
                ptb = matmul(transpose(pq), tb); ptp = matmul(transpose(pq), tp)
                ptf = matmul(transpose(pq), tf); pqb = matmul(transpose(pq), qb)
                pqp = matmul(transpose(pq), qp); ptv = matmul(transpose(pq), tv)
                a = w*jw
                wv(1, :) = tr; wv(2, :) = dtr; wv(3, :) = tr
                do bl2 = 1, nb
                    do bk = 1, nb
                        c = -a*tr(bk)*tr(bl2)
                        sab(:, :, bk, bl2) = sab(:, :, bk, bl2) + c*ptb
                        do j2 = 1, 3
                            c = -a*tr(bk)*wv(j2, bl2)
                            kap(:, j2, bk, bl2) = kap(:, j2, bk, bl2) + c*ptp(:, j2)
                            kaf(:, j2, bk, bl2) = kaf(:, j2, bk, bl2) + c*ptf(:, j2)
                            do i2 = 1, 3
                                c = a*wv(i2, bk)
                                kpb(i2, j2, bk, bl2) = kpb(i2, j2, bk, bl2) &
                                    + c*tr(bl2)*pqb(i2, j2)
                                kfb(i2, j2, bk, bl2) = kfb(i2, j2, bk, bl2) &
                                    + c*tr(bl2)*ptb(i2, j2)
                                c = c*wv(j2, bl2)
                                kpp(i2, j2, bk, bl2) = kpp(i2, j2, bk, bl2) + c*pqp(i2, j2)
                                kfp(i2, j2, bk, bl2) = kfp(i2, j2, bk, bl2) + c*ptp(i2, j2)
                                kff(i2, j2, bk, bl2) = kff(i2, j2, bk, bl2) + c*ptf(i2, j2)
                            end do
                        end do
                    end do
                    sav(:, bl2) = sav(:, bl2) - a*tr(bl2)*ptv
                    sfv(:, bl2) = sfv(:, bl2) + a*wv(:, bl2)*ptv
                    rbv(:, bl2) = rbv(:, bl2) + a*tr(bl2)/xp(1)*tb(2, :)
                    rpv(:, bl2) = rpv(:, bl2) + a*wv(:, bl2)/xp(1)*tp(2, :)
                    rfv(:, bl2) = rfv(:, bl2) + a*wv(:, bl2)/xp(1)*tf(2, :)
                end do
                rvv = rvv + a*tv(2)/xp(1)
            end do
            if (want) call contract()
        end do
        status = 0
    contains
        subroutine contract()
            ! jb/jd += (row basis)^T kernel (column basis) for every block pair.
            integer :: r0, c0, ca, cv
            dbasis(1, :) = grad(1, :); dbasis(2, :) = val/rr; dbasis(3, :) = grad(2, :)
            cv = 2*n0*nb + 1
            do bl2 = 1, nb
                c0 = (bl2 - 1)*n2; ca = (bl2 - 1)*n0
                do bk = 1, nb
                    r0 = ra + (bk - 1)*n1
                    call put(jb, r0, c0, v1, sab(:, :, bk, bl2), v2)
                    call put(jd, r0, cp + ca, v1, kap(:, :, bk, bl2), dbasis)
                    call put(jd, r0, cf + ca, v1, kaf(:, :, bk, bl2), dbasis)
                    r0 = rp + (bk - 1)*n0
                    call put(jb, r0, c0, dbasis, kpb(:, :, bk, bl2), v2)
                    call put(jd, r0, cp + ca, dbasis, kpp(:, :, bk, bl2), dbasis)
                    r0 = rf + (bk - 1)*n0
                    call put(jb, r0, c0, dbasis, kfb(:, :, bk, bl2), v2)
                    call put(jd, r0, cp + ca, dbasis, kfp(:, :, bk, bl2), dbasis)
                    call put(jd, r0, cf + ca, dbasis, kff(:, :, bk, bl2), dbasis)
                end do
                r0 = ra + (bl2 - 1)*n1
                jd(r0 + 1:r0 + n1, cv) = jd(r0 + 1:r0 + n1, cv) + matmul(sav(:, bl2), v1)
                r0 = rf + (bl2 - 1)*n0
                jd(r0 + 1:r0 + n0, cv) = jd(r0 + 1:r0 + n0, cv) &
                    + matmul(sfv(:, bl2), dbasis)
                jb(rv, c0 + 1:c0 + n2) = jb(rv, c0 + 1:c0 + n2) + matmul(rbv(:, bl2), v2)
                jd(rv, cp + ca + 1:cp + ca + n0) = jd(rv, cp + ca + 1:cp + ca + n0) &
                    + matmul(rpv(:, bl2), dbasis)
                jd(rv, cf + ca + 1:cf + ca + n0) = jd(rv, cf + ca + 1:cf + ca + n0) &
                    + matmul(rfv(:, bl2), dbasis)
            end do
            jd(rv, cv) = jd(rv, cv) + rvv
        end subroutine

        subroutine put(m, r0, c0, left, kernel, right)
            ! Explicit loops: the operands are a few entries wide.
            real(dp), intent(inout) :: m(:, :)
            integer, intent(in) :: r0, c0
            real(dp), intent(in) :: left(:, :), kernel(3, 3), right(:, :)
            integer :: i, jj, nc
            nc = size(right, 2)
            do jj = 1, nc
                scratch(:, jj) = kernel(:, 1)*right(1, jj) + kernel(:, 2)*right(2, jj) &
                    + kernel(:, 3)*right(3, jj)
            end do
            do jj = 1, nc
                do i = 1, size(left, 2)
                    m(r0 + i, c0 + jj) = m(r0 + i, c0 + jj) + left(1, i)*scratch(1, jj) &
                        + left(2, i)*scratch(2, jj) + left(3, i)*scratch(3, jj)
                end do
            end do
        end subroutine

    end subroutine

    subroutine local_maps(field, lay, t, grow, srow, gcol)
        ! Global rows (with signs) and p/Phi/V columns of triangle t.
        type(free_b_field_t), intent(in) :: field
        type(nc_layout_t), intent(in) :: lay
        integer, intent(in) :: t
        integer, intent(out) :: grow(:), gcol(:)
        real(dp), intent(out) :: srow(:)
        integer :: bk, n1, n0, nb, o
        n1 = field%fs%sp(1)%nloc; n0 = field%fs%nl0; nb = lay%nb
        srow = 1
        do bk = 0, nb - 1
            o = bk*n1
            grow(o + 1:o + n1) = lay%ia + bk*lay%na1 + field%fs%sp(1)%dof(:, t)
            srow(o + 1:o + n1) = field%fs%sp(1)%sgn(:, t)
            o = n1*nb + bk*n0
            grow(o + 1:o + n0) = lay%ip + bk*lay%n0 + field%fs%sp(0)%dof(:, t)
            gcol(bk*n0 + 1:(bk + 1)*n0) = grow(o + 1:o + n0)
            o = n1*nb + n0*nb + bk*n0
            grow(o + 1:o + n0) = lay%iphi + bk*lay%n0 + field%fs%sp(0)%dof(:, t)
            gcol(n0*nb + bk*n0 + 1:n0*nb + (bk + 1)*n0) = grow(o + 1:o + n0)
        end do
        grow(size(grow)) = lay%iv
        gcol(size(gcol)) = lay%iv
    end subroutine

    subroutine scatter_residual(field, lay, t, rl, r)
        type(free_b_field_t), intent(in) :: field
        type(nc_layout_t), intent(in) :: lay
        integer, intent(in) :: t
        real(dp), intent(in) :: rl(:)
        real(dp), intent(inout) :: r(:)
        integer :: grow(size(rl)), gcol(2*field%fs%nl0*lay%nb + 1), i
        real(dp) :: srow(size(rl))
        call local_maps(field, lay, t, grow, srow, gcol)
        do i = 1, size(rl)
            r(grow(i)) = r(grow(i)) + srow(i)*rl(i)
        end do
    end subroutine

    subroutine scatter_jacobian(field, lay, t, jb, jd, rows, cols, vals, count, &
                                brows, bcols, bvals, bcount)
        ! Nonzero local entries of triangle t, written after positions count
        ! and bcount, which the caller has reserved (count_nonzero).
        type(free_b_field_t), intent(in) :: field
        type(nc_layout_t), intent(in) :: lay
        integer, intent(in) :: t
        real(dp), intent(in) :: jb(:, :), jd(:, :)
        integer, intent(inout) :: rows(:), cols(:), brows(:), bcols(:)
        real(dp), intent(inout) :: vals(:), bvals(:)
        integer(int64), intent(in) :: count, bcount
        integer :: grow(size(jb, 1)), gcol(size(jd, 2)), bcol(size(jb, 2))
        real(dp) :: srow(size(jb, 1)), scol(size(jb, 2))
        integer(int64) :: c
        integer :: i, j, n2, bk
        call local_maps(field, lay, t, grow, srow, gcol)
        n2 = field%fs%sp(2)%nloc
        do bk = 0, lay%nb - 1
            bcol(bk*n2 + 1:(bk + 1)*n2) = bk*lay%nb2 + field%fs%sp(2)%dof(:, t)
            scol(bk*n2 + 1:(bk + 1)*n2) = field%fs%sp(2)%sgn(:, t)
        end do
        c = bcount
        do j = 1, size(jb, 2)
            do i = 1, size(jb, 1)
                if (.not. abs(jb(i, j)) > 0) cycle
                c = c + 1
                brows(c) = grow(i); bcols(c) = bcol(j)
                bvals(c) = srow(i)*scol(j)*jb(i, j)
            end do
        end do
        c = count
        do j = 1, size(jd, 2)
            do i = 1, size(jd, 1)
                if (.not. abs(jd(i, j)) > 0) cycle
                c = c + 1
                rows(c) = grow(i); cols(c) = gcol(j)
                vals(c) = srow(i)*jd(i, j)
            end do
        end do
    end subroutine

    pure integer function count_nonzero(a) result(n)
        ! The entries scatter_jacobian keeps (NaN is dropped there too).
        real(dp), intent(in) :: a(:, :)
        n = count(abs(a) > 0)
    end function

    subroutine append(a, row0, col0, factor, rows, cols, vals, count)
        type(csc_t), intent(in) :: a
        integer, intent(in) :: row0, col0
        real(dp), intent(in) :: factor
        integer, allocatable, intent(inout) :: rows(:), cols(:)
        real(dp), allocatable, intent(inout) :: vals(:)
        integer(int64), intent(inout) :: count
        integer :: j, p
        call reserve(rows, cols, vals, count + a%nnz)
        do j = 1, a%ncol
            do p = a%col_ptr(j), a%col_ptr(j + 1) - 1
                count = count + 1
                rows(count) = row0 + a%row_idx(p); cols(count) = col0 + j
                vals(count) = factor*a%val(p)
            end do
        end do
    end subroutine

    subroutine reserve(rows, cols, vals, need)
        ! Room for need triplets, the ones held are kept.
        integer, allocatable, intent(inout) :: rows(:), cols(:)
        real(dp), allocatable, intent(inout) :: vals(:)
        integer(int64), intent(in) :: need
        integer, allocatable :: ri(:), ci(:)
        real(dp), allocatable :: vi(:)
        integer(int64) :: n
        if (need <= size(rows, kind=int64)) return
        n = max(need, 2*size(rows, kind=int64))
        allocate (ri(n), ci(n), vi(n))
        ri(:size(rows, kind=int64)) = rows; ci(:size(cols, kind=int64)) = cols
        vi(:size(vals, kind=int64)) = vals
        call move_alloc(ri, rows); call move_alloc(ci, cols)
        call move_alloc(vi, vals)
    end subroutine

    function nc_abs_matvec(a, x) result(y)
        type(csc_t), intent(in) :: a
        real(dp), intent(in) :: x(:)
        real(dp) :: y(a%nrow)
        integer :: j, p
        y = 0
        do j = 1, a%ncol
            do p = a%col_ptr(j), a%col_ptr(j + 1) - 1
                y(a%row_idx(p)) = y(a%row_idx(p)) + abs(a%val(p)*x(j))
            end do
        end do
    end function

    subroutine nc_newton_step(a, fixed, rep, rhs, solver, factored, x, status, message)
        ! Newton increment from the reduced system: fixed dofs have zero
        ! increment, tied dofs share the increment of their representative
        ! (rows summed, columns summed). The sparse LU of an earlier Jacobian
        ! of the same solve is kept as a right preconditioner of GMRES on the
        ! current exact Jacobian; the step is accepted only when the
        ! residual of the current reduced system falls below gmres_tol
        ! relative to the right-hand side, otherwise the current Jacobian is
        ! factored and the step is the direct solve, as without reuse.
        type(csc_t), intent(in) :: a
        logical, intent(in) :: fixed(:)
        integer, intent(in) :: rep(:)
        real(dp), intent(in) :: rhs(:)
        type(sparse_solver_t), intent(inout), target :: solver
        logical, intent(inout) :: factored
        real(dp), allocatable, intent(out) :: x(:)
        integer, intent(out) :: status
        ! The sparse backend's reason when the factor or solve fails.
        character(*), intent(inout) :: message
        real(dp), parameter :: gmres_tol = 1.0e-10_dp
        integer, parameter :: gmres_max = 20
        type(csc_t), target :: reduced
        type(csc_operator_t) :: apply
        type(factor_preconditioner_t) :: precondition
        type(fortsparse_status_t) :: st
        real(dp), allocatable :: b(:), y(:)
        real(dp) :: bnorm, rnorm
        integer :: info, iterations
        status = 1
        call reduced_system(a, fixed, rep, reduced, status)
        if (status /= 0) return
        status = 1
        ! rhs is already reduced (tied rows summed, the others zero).
        b = merge(0.0_dp, rhs, fixed)
        allocate (y(size(b)))
        y = 0
        bnorm = norm2(b)
        if (factored .and. bnorm > 0) then
            apply%a => reduced; precondition%solver => solver
            call real_fgmres(apply, precondition, b/bnorm, y, gmres_tol, &
                gmres_max, gmres_max, info, iterations, rnorm)
            if (info == KRYLOV_OK .and. all(ieee_is_finite(y))) then
                x = bnorm*y(rep)
                status = 0
                return
            end if
        end if
        if (factored) call sparse_destroy(solver)
        factored = .false.
        call nc_factor_reduced(reduced, solver, status, message)
        if (status /= 0) return
        status = 1
        factored = .true.
        call sparse_solve(solver, b, y, st)
        if (.not. status_ok(st)) then
            message = 'Sparse solve: '//trim(st%msg)
            return
        end if
        x = y(rep)
        if (.not. all(ieee_is_finite(x))) return
        status = 0
    end subroutine

    subroutine csc_operator_apply(self, input, output)
        class(csc_operator_t), intent(inout) :: self
        real(dp), intent(in) :: input(:)
        real(dp), intent(out) :: output(:)
        output = csc_matvec(self%a, input)
    end subroutine

    subroutine factor_preconditioner_apply(self, input, output)
        class(factor_preconditioner_t), intent(inout) :: self
        real(dp), intent(in) :: input(:)
        real(dp), intent(out) :: output(:)
        type(fortsparse_status_t) :: pst
        call sparse_solve(self%solver, input, output, pst)
        if (.not. status_ok(pst)) output = ieee_value(1.0_dp, ieee_quiet_nan)
    end subroutine

    subroutine reduced_system(a, fixed, rep, reduced, status)
        ! The Jacobian with the Dirichlet and tie reductions applied: unit
        ! rows and columns for fixed and non-representative dofs.
        type(csc_t), intent(in) :: a
        logical, intent(in) :: fixed(:)
        integer, intent(in) :: rep(:)
        type(csc_t), intent(out) :: reduced
        integer, intent(out) :: status
        type(fortsparse_status_t) :: st
        integer, allocatable :: row(:), col(:)
        real(dp), allocatable :: val(:)
        integer :: n, j, p, count
        n = size(fixed); status = 1
        allocate (row(a%nnz + n), col(a%nnz + n), val(a%nnz + n))
        count = 0
        do j = 1, n
            if (fixed(j) .or. rep(j) /= j) then
                count = count + 1
                row(count) = j; col(count) = j; val(count) = 1
            end if
            if (fixed(j)) cycle
            do p = a%col_ptr(j), a%col_ptr(j + 1) - 1
                if (fixed(a%row_idx(p))) cycle
                count = count + 1
                row(count) = rep(a%row_idx(p)); col(count) = rep(j)
                val(count) = a%val(p)
            end do
        end do
        call csc_from_triplet(n, n, row(:count), col(:count), val(:count), &
            reduced, st)
        if (.not. status_ok(st)) return
        status = 0
    end subroutine

    subroutine nc_factor_reduced(reduced, solver, status, message)
        !$      use omp_lib, only: omp_get_max_threads
        ! General sparse LU (the Jacobian is not symmetric).
        type(csc_t), intent(in) :: reduced
        type(sparse_solver_t), intent(inout) :: solver
        integer, intent(out) :: status
        character(*), intent(inout), optional :: message
        type(fortsparse_status_t) :: st
        status = 1
        if (gs_direct_available()) then
            ! The assembled reduced Jacobian requires native unsymmetric LU.
            if (.not. gs_direct_mpi_ready()) return
            solver%backend_id = FORTSPARSE_BACKEND_NATIVE
            solver%options%symmetry = FORTSPARSE_SYM_GENERAL
            solver%options%lu_method = FORTSPARSE_LU_SUPERNODAL
            solver%options%ordering = FORTSPARSE_ORDER_AMD
            solver%options%structural_matching = .true.
            ! ND on the original graph avoids the observed saddle fill growth.
            ! Keep bounded AMD when METIS or its memory policy is unavailable.
            if (native_ordering_available(FORTSPARSE_ORDER_ND) .and. &
                solver%options%host_memory_limit_bytes == 0 .and. &
                solver%options%memory_policy /= FORTSPARSE_MEMORY_LOW) then
                solver%options%ordering = FORTSPARSE_ORDER_ND
                solver%options%structural_matching = .false.
            end if
            solver%options%pivot_tolerance = 0.1_dp
            !$          solver%options%nthreads = omp_get_max_threads()
        else
            solver%backend_id = FORTSPARSE_BACKEND_NATIVE
        end if
        call sparse_factor(solver, reduced, st)
        if (.not. status_ok(st)) then
            if (present(message)) message = 'Sparse LU: '//trim(st%msg)
            return
        end if
        status = 0
    end subroutine
    subroutine nc_tangent_factor(field, problem, x, tangent, status)
        ! Factor the reduced Jacobian of the Newton step at x once. The
        ! converged iteration itself is never differentiated.
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: problem
        real(dp), intent(in) :: x(:)
        type(nc_tangent_t), intent(inout) :: tangent
        integer, intent(out) :: status
        type(nc_ops_t) :: ops
        type(csc_t) :: reduced
        call nc_tangent_free(tangent)
        call operators(field, problem, ops, status)
        if (status /= 0) return
        call jacobian_ops(field, problem, ops, x, tangent%jac, status)
        if (status /= 0) return
        tangent%fixed = nc_fixed(field, problem)
        tangent%rep = representative(field, problem)
        call reduced_system(tangent%jac, tangent%fixed, tangent%rep, reduced, &
            status)
        if (status /= 0) return
        call nc_factor_reduced(reduced, tangent%solver, status)
        if (status /= 0) return
        tangent%factored = .true.
    end subroutine

    subroutine nc_tangent_solve(tangent, rhs, sol, status, adjoint)
        ! Tangent (default): rhs is a reduced residual direction g (the
        ! nc_residual layout: tied rows summed, fixed rows ignored) and
        ! sol = dx solves J_red y = g, dx = y(rep), so dx is zero on fixed
        ! dofs and equal on tied ones. Adjoint: rhs is a state cotangent c
        ! (dL/dx, full layout) and sol = mu solves J_red^T mu = E^T c, with
        ! E^T summing tied entries into their representative and dropping
        ! fixed ones. For every reduced direction g, c . dx(g) = mu . g.
        type(nc_tangent_t), intent(inout) :: tangent
        real(dp), intent(in) :: rhs(:)
        real(dp), allocatable, intent(out) :: sol(:)
        integer, intent(out) :: status
        logical, intent(in), optional :: adjoint
        type(fortsparse_status_t) :: st
        real(dp), allocatable :: b(:), y(:)
        logical :: transpose
        integer :: i
        status = 1
        if (.not. tangent%factored) return
        if (size(rhs) /= size(tangent%fixed)) return
        transpose = .false.
        if (present(adjoint)) transpose = adjoint
        allocate (y(size(rhs)))
        if (transpose) then
            allocate (b(size(rhs)))
            b = 0
            do i = 1, size(rhs)
                if (tangent%fixed(i)) cycle
                b(tangent%rep(i)) = b(tangent%rep(i)) + rhs(i)
            end do
            call sparse_solve_op(tangent%solver, b, y, FORTSPARSE_OP_TRANSPOSE, st)
            if (.not. status_ok(st)) return
            sol = merge(0.0_dp, y, tangent%fixed)
        else
            b = merge(0.0_dp, rhs, tangent%fixed)
            call sparse_solve_op(tangent%solver, b, y, FORTSPARSE_OP_NORMAL, st)
            if (.not. status_ok(st)) return
            sol = y(tangent%rep)
        end if
        if (.not. all(ieee_is_finite(sol))) return
        status = 0
    end subroutine

    subroutine nc_tangent_free(tangent)
        type(nc_tangent_t), intent(inout) :: tangent
        if (tangent%factored) call sparse_destroy(tangent%solver)
        tangent%factored = .false.
        if (allocated(tangent%fixed)) deallocate (tangent%fixed)
        if (allocated(tangent%rep)) deallocate (tangent%rep)
    end subroutine

    ! I3 Fourier actions retained from islands/i34mf 953a01e. Keep them in
    ! the host so native Release links preserve PRIVATE assembly helpers.
    subroutine nc_jvp(field, problem, x, direction, output, status)
        ! Exact directional derivative, with the same phi quadrature as the
        ! dense reference. Fixed rows are zero and floating rows are summed.
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: problem
        real(dp), intent(in) :: x(:), direction(:)
        real(dp), allocatable, intent(out) :: output(:)
        integer, intent(out) :: status
        type(nc_ops_t) :: ops
        call operators(field, problem, ops, status)
        if (status /= 0) return
        call jvp_ops(field, problem, ops, x, direction, output, status)
    end subroutine

    subroutine nc_state_gradient(field, problem, x, slope, gradient, status)
        ! Derivatives of an observable Q of the state x that solves problem, slope = dQ/dx:
        ! dQ = slope.dx with J dx = -dR gives dQ = -mu.dR, J^T mu = slope.
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: problem
        real(dp), intent(in) :: x(:), slope(:)
        type(nc_gradient_t), intent(out) :: gradient
        integer, intent(out) :: status
        type(nc_tangent_t) :: tangent
        real(dp), allocatable :: mu(:), moved(:)
        call nc_tangent_factor(field, problem, x, tangent, status)
        if (status == 0) call nc_tangent_solve(tangent, slope, mu, status, adjoint=.true.)
        if (status == 0) call nc_vjp(field, problem, x, -mu, moved, status, gradient)
        if (status == 0) then
            gradient%wall = merge(slope + moved, 0.0_dp, tangent%fixed)
            gradient%residual = -mu
            gradient%current = mu(size(mu))
        end if
        call nc_tangent_free(tangent)
    end subroutine

    subroutine nc_vjp(field, problem, x, weight, output, status, data)
        ! Transpose of nc_jvp in the Euclidean coefficient pairing. Reverse
        ! the row reduction before testing and retain boundary input columns.
        ! data: derivatives of weight.R in the background and the coefficients.
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: problem
        real(dp), intent(in) :: x(:), weight(:)
        real(dp), allocatable, intent(out) :: output(:)
        integer, intent(out) :: status
        type(nc_gradient_t), intent(out), optional :: data
        type(nc_ops_t) :: ops
        type(nc_layout_t) :: lay
        type(csc_t) :: ct, st, et
        real(dp), allocatable :: background(:, :, :, :), bootstrap(:, :, :, :)
        real(dp) :: transport(4)
        type(fortsparse_status_t) :: sparse_status
        type(fortnum_fft_plan_t) :: plan
        type(fortnum_fft_workspace_t) :: work
        real(dp), allocatable :: b(:), w(:), rb(:, :), rs(:, :), dual_b(:)
        integer, allocatable :: rep(:)
        integer :: t, nt, bk, j, failure, local_status, n0, n2
        status = 1
        if (.not. allocated(field%b)) return
        lay = nc_layout(field)
        if (size(x) /= lay%n .or. size(weight) /= lay%n) return
        if (.not. all(ieee_is_finite(x))) return
        if (.not. all(ieee_is_finite(weight))) return
        call operators(field, problem, ops, status)
        if (status /= 0) return
        status = 1
        call csc_transpose(ops%c, ct, sparse_status)
        if (.not. status_ok(sparse_status)) return
        call csc_transpose(ops%s, st, sparse_status)
        if (.not. status_ok(sparse_status)) return
        if (allocated(problem%coil_drive)) then
            call csc_transpose(problem%exterior, et, sparse_status)
            if (.not. status_ok(sparse_status)) return
        end if
        rep = representative(field, problem)
        w = weight(rep)
        where (nc_fixed(field, problem)) w = 0
        b = csc_matvec(ops%c, x(:lay%na))
        call fft_c2c_plan_init(plan, ops%nphi)
        call fft_workspace_init(work, plan)
        nt = field%fs%mm%topology%n_triangles
        n0 = field%fs%nl0; n2 = field%fs%sp(2)%nloc
        allocate (rb(n2*lay%nb, nt), rs(2*n0*lay%nb + 1, nt))
        allocate (background(3, ops%nphi, field%fs%nq, nt), bootstrap(3, ops%nphi, field%fs%nq, nt))
        failure = 0; transport = 0
        !$omp parallel do default(shared) private(t, local_status) &
        !$omp& firstprivate(work) schedule(static) reduction(max:failure) reduction(+:transport)
        do t = 1, nt
            call element_vjp(field, problem, lay, ops%nphi, b, x, w, t, &
                rb(:, t), rs(:, t), background(:, :, :, t), bootstrap(:, :, :, t), transport, plan, &
                work, local_status)
            failure = max(failure, local_status)
        end do
        !$omp end parallel do
        status = failure
        if (status /= 0) return
        status = 1
        allocate (output(lay%n), dual_b(lay%nb2*lay%nb))
        output = 0; dual_b = 0
        output(:lay%na) = csc_matvec(st, w(:lay%na))/field%mu0 &
            + csc_matvec(ops%mg, w(lay%il + 1:lay%ip))
        output(lay%il + 1:lay%ip) = csc_matvec(ops%mgt, w(:lay%na))
        if (allocated(problem%coil_drive)) output(:lay%na) = output(:lay%na) &
            + csc_matvec(et, w(:lay%na))/field%mu0
        do t = 1, nt
            do bk = 0, lay%nb - 1
                do j = 1, n2
                    local_status = bk*lay%nb2 + field%fs%sp(2)%dof(j, t)
                    dual_b(local_status) = dual_b(local_status) &
                        + field%fs%sp(2)%sgn(j, t)*rb(bk*n2 + j, t)
                end do
                do j = 1, n0
                    local_status = bk*lay%n0 + field%fs%sp(0)%dof(j, t)
                    output(lay%ip + local_status) = output(lay%ip + local_status) &
                        + rs(bk*n0 + j, t)
                    output(lay%iphi + local_status) = &
                        output(lay%iphi + local_status) + rs((lay%nb + bk)*n0 + j, t)
                end do
            end do
            output(lay%iv) = output(lay%iv) + rs(size(rs, 1), t)
        end do
        output(:lay%na) = output(:lay%na) + csc_matvec(ct, dual_b)
        if (.not. all(ieee_is_finite(output))) return
        if (present(data)) then
            data%background = background; data%transport = transport
            data%bootstrap = bootstrap
        end if
        status = 0
    end subroutine

    subroutine element_vjp(field, problem, lay, nphi, b, x, weight, t, rb, rs, &
                           background, bootstrap, transport, plan, work, status)
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: problem
        type(nc_layout_t), intent(in) :: lay
        integer, intent(in) :: nphi, t
        real(dp), intent(in) :: b(:), x(:), weight(:)
        real(dp), intent(out) :: rb(:), rs(:), background(:, :, :), bootstrap(:, :, :)
        real(dp), intent(inout) :: transport(4)
        type(fortnum_fft_plan_t), intent(in) :: plan
        type(fortnum_fft_workspace_t), intent(inout) :: work
        integer, intent(out) :: status
        real(dp) :: v1(3, field%fs%sp(1)%nloc), v2(3, field%fs%sp(2)%nloc)
        real(dp) :: val(field%fs%nl0), grad(2, field%fs%nl0), xq(2), wq
        real(dp) :: u(10, nphi), w(10, nphi), gu(10, nphi), gq(8)
        real(dp) :: am(3, lay%nb), wa(3, nphi), gm(9, lay%nb)
        real(dp) :: al(field%fs%sp(1)%nloc, lay%nb), dummy(2), phi, gpar, src, boot(3)
        real(dp) :: dpmean(lay%nb), dfmean(lay%nb)
        real(dp) :: source_flux(3), drive, adj_drive(4)
        real(dp) :: pb(3, 3), pq(3, 3), jw, xp(2), wj(3), wq3(3)
        integer :: q, j, k, bk, n, n0, n2
        n0 = field%fs%nl0
        n2 = field%fs%sp(2)%nloc
        rb = 0; rs = 0
        do bk = 1, lay%nb
            al(:, bk) = weight((bk - 1)*lay%na1 + field%fs%sp(1)%dof(:, t)) &
                *field%fs%sp(1)%sgn(:, t)
        end do
        do q = 1, field%fs%nq
            call point_series(field, lay, t, q, b, x, u, xq, wq, &
                v1, v2, val, grad, plan, work, status)
            if (status /= 0) return
            call point_series(field, lay, t, q, b, weight, w, xq, wq, &
                v1, v2, val, grad, plan, work, status)
            if (status /= 0) return
            am = matmul(v1, al)
            do k = 1, 3
                call synthesize(am(k, :), wa(k, :), plan, work)
            end do
            u(2, :) = u(2, :) + field%f_vac/xq(1)
            w(7:9, :) = w(7:9, :) - wa
            do j = 1, nphi
                phi = 2*acos(-1.0_dp)*(j - 1)/(nphi*lay%period)
                call point_frame(field, problem, t, val, grad, xq, phi, pb, pq, jw, &
                    xp, status)
                if (status /= 0) return
                u(1:3, j) = matmul(pb, u(1:3, j)); u(4:6, j) = matmul(pq, u(4:6, j))
                if (allocated(problem%background)) &
                    u(1:3, j) = u(1:3, j) + problem%background(:, j, q, t)
                u(7:9, j) = matmul(pq, u(7:9, j)); u(10, j) = u(10, j)*xq(1)/xp(1)
                ! Physical weights of J (Ampere, Phi and loop rows) and q.
                wj = jw*matmul(pq, w(7:9, j))
                wj(2) = wj(2) + jw*weight(lay%iv)/xp(1)
                w(7:9, j) = wj
                wq3 = jw*matmul(pq, w(4:6, j)); w(4:6, j) = wq3
                call point_data(problem, xp, phi, u(:3, j), src, gpar, &
                    source_flux, drive, status)
                if (status /= 0) return
                boot = nc_bootstrap(problem, j, q, t)
                call coupled_current_vjp(u(1, j), u(2, j), u(3, j), u(4, j), &
                    u(5, j), u(6, j), u(7, j), u(8, j), u(9, j), u(10, j), &
                    gpar, problem%g_perp, boot(1), boot(2), boot(3), w(7, j), w(8, j), w(9, j), &
                    gu(1, j), gu(2, j), gu(3, j), gu(4, j), gu(5, j), gu(6, j), &
                    gu(7, j), gu(8, j), gu(9, j), gu(10, j), dummy(1), dummy(2), &
                    bootstrap(1, j, q), bootstrap(2, j, q), bootstrap(3, j, q))
                bootstrap(:, j, q) = wq/nphi*bootstrap(:, j, q)
                if (allocated(problem%fitted)) then
                    call parallel_drive_current_vjp(u(1, j), u(2, j), u(3, j), &
                        drive, w(7, j), w(8, j), w(9, j), adj_drive(1), &
                        adj_drive(2), adj_drive(3), adj_drive(4))
                    gu(:3, j) = gu(:3, j) + adj_drive(:3)
                end if
                call anisotropic_flux_vjp(u(1, j), u(2, j), u(3, j), u(4, j), &
                    u(5, j), u(6, j), problem%chi_par, problem%chi_perp, &
                    w(4, j), w(5, j), w(6, j), gq(1), gq(2), gq(3), &
                    gq(4), gq(5), gq(6), gq(7), gq(8))
                gu(:6, j) = gu(:6, j) + gq(:6)
                background(:, j, q) = wq/nphi*gu(:3, j)
                ! gpar = g_par times its shape
                transport = transport + wq/nphi*[gq(7:8), dummy(1)*gpar/problem%g_par, dummy(2)]
                gu(1:3, j) = matmul(transpose(pb), gu(1:3, j))
                gu(4:6, j) = matmul(transpose(pq), gu(4:6, j))
                gu(7:9, j) = matmul(transpose(pq), gu(7:9, j))
                gu(10, j) = gu(10, j)*xq(1)/xp(1)
            end do
            do k = 1, 9
                call project(gu(k, :), gm(k, :), plan, work)
            end do
            dpmean = 0; dfmean = 0
            do n = 1, lay%modes
                dpmean(2*n) = -n*lay%period*gm(5, 2*n + 1)
                dpmean(2*n + 1) = n*lay%period*gm(5, 2*n)
                dfmean(2*n) = -n*lay%period*gm(8, 2*n + 1)
                dfmean(2*n + 1) = n*lay%period*gm(8, 2*n)
            end do
            do bk = 1, lay%nb
                rb((bk - 1)*n2 + 1:bk*n2) = rb((bk - 1)*n2 + 1:bk*n2) &
                    + wq*matmul(gm(:3, bk), v2)
                rs((bk - 1)*n0 + 1:bk*n0) = rs((bk - 1)*n0 + 1:bk*n0) &
                    + wq*(grad(1, :)*gm(4, bk) + grad(2, :)*gm(6, bk) &
                          + val*dpmean(bk)/xq(1))
                rs((lay%nb + bk - 1)*n0 + 1:(lay%nb + bk)*n0) = &
                    rs((lay%nb + bk - 1)*n0 + 1:(lay%nb + bk)*n0) &
                    + wq*(grad(1, :)*gm(7, bk) + grad(2, :)*gm(9, bk) &
                          + val*dfmean(bk)/xq(1))
            end do
            rs(size(rs)) = rs(size(rs)) &
                + wq*sum(gu(10, :))/(nphi*2*acos(-1.0_dp)*xq(1))
        end do
        status = 0
    end subroutine

    subroutine synthesize(coeff, values, plan, work, derivative)
        real(dp), intent(in) :: coeff(:)
        real(dp), intent(out) :: values(:)
        type(fortnum_fft_plan_t), intent(in) :: plan
        type(fortnum_fft_workspace_t), intent(inout) :: work
        logical, intent(in), optional :: derivative
        complex(dp) :: z(size(values)), a
        integer :: n
        z = 0
        z(1) = coeff(1)
        if (present(derivative)) then
            if (derivative) z(1) = 0
        end if
        do n = 1, (size(coeff) - 1)/2
            a = cmplx(coeff(2*n), -coeff(2*n + 1), dp)/2
            if (present(derivative)) then
                if (derivative) a = cmplx(0.0_dp, real(n, dp), dp)*a
            end if
            z(n + 1) = a
            z(size(z) - n + 1) = conjg(a)
        end do
        call fft_c2c(z, 1, plan, work)
        values = real(z, dp)
    end subroutine

    subroutine project(values, coeff, plan, work)
        ! Test coefficients are phi means, not Fourier amplitudes: no factor 2.
        real(dp), intent(in) :: values(:)
        real(dp), intent(out) :: coeff(:)
        type(fortnum_fft_plan_t), intent(in) :: plan
        type(fortnum_fft_workspace_t), intent(inout) :: work
        complex(dp) :: z(size(values))
        integer :: n
        z = cmplx(values, 0.0_dp, dp)
        call fft_c2c(z, -1, plan, work)
        z = z/size(values)
        coeff = 0
        coeff(1) = real(z(1), dp)
        do n = 1, (size(coeff) - 1)/2
            coeff(2*n) = real(z(n + 1), dp)
            coeff(2*n + 1) = -aimag(z(n + 1))
        end do
    end subroutine

    subroutine point_series(field, lay, t, q, b, x, values, xq, wq, &
                            v1, v2, val, grad, plan, work, status)
        ! Geometry/basis evaluation belongs to FortFEM. Here we only gather
        ! coefficients and schedule Fourier transforms of B, grad p, grad Phi.
        type(free_b_field_t), intent(in) :: field
        type(nc_layout_t), intent(in) :: lay
        integer, intent(in) :: t, q
        real(dp), intent(in) :: b(:), x(:)
        real(dp), intent(out) :: values(:, :), xq(2), wq
        real(dp), intent(out) :: v1(:, :), v2(:, :), val(:), grad(:, :)
        type(fortnum_fft_plan_t), intent(in) :: plan
        type(fortnum_fft_workspace_t), intent(inout) :: work
        integer, intent(out) :: status
        real(dp) :: bl(field%fs%sp(2)%nloc, lay%nb)
        real(dp) :: pl(field%fs%nl0, lay%nb), fl(field%fs%nl0, lay%nb)
        real(dp) :: bm(3, lay%nb), pg(2, lay%nb), fg(2, lay%nb)
        integer :: bk, k
        call meridian_qpoint(field%fs, 2, t, q, xq, wq, v2, status)
        if (status /= 0) return
        call meridian_qpoint(field%fs, 1, t, q, xq, wq, v1, status)
        if (status /= 0) return
        call meridian_qgrad(field%fs, t, q, xq, wq, val, grad, status)
        if (status /= 0) return
        do bk = 1, lay%nb
            bl(:, bk) = b((bk - 1)*lay%nb2 + field%fs%sp(2)%dof(:, t)) &
                        *field%fs%sp(2)%sgn(:, t)
            pl(:, bk) = x(lay%ip + (bk - 1)*lay%n0 + field%fs%sp(0)%dof(:, t))
            fl(:, bk) = x(lay%iphi + (bk - 1)*lay%n0 + field%fs%sp(0)%dof(:, t))
        end do
        bm = matmul(v2, bl); pg = matmul(grad, pl); fg = matmul(grad, fl)
        do k = 1, 3
            call synthesize(bm(k, :), values(k, :), plan, work)
        end do
        call synthesize(pg(1, :), values(4, :), plan, work)
        call synthesize(matmul(val, pl), values(5, :), plan, work, .true.)
        values(5, :) = lay%period*values(5, :)/xq(1)
        call synthesize(pg(2, :), values(6, :), plan, work)
        call synthesize(fg(1, :), values(7, :), plan, work)
        call synthesize(matmul(val, fl), values(8, :), plan, work, .true.)
        values(8, :) = lay%period*values(8, :)/xq(1)
        call synthesize(fg(2, :), values(9, :), plan, work)
        values(10, :) = x(lay%iv)/(2*acos(-1.0_dp)*xq(1))
    end subroutine

    subroutine jvp_ops(field, problem, ops, x, direction, output, status)
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: problem
        type(nc_ops_t), intent(in) :: ops
        real(dp), intent(in) :: x(:), direction(:)
        real(dp), allocatable, intent(out) :: output(:)
        integer, intent(out) :: status
        type(nc_layout_t) :: lay
        type(fortnum_fft_plan_t) :: plan
        type(fortnum_fft_workspace_t) :: work
        real(dp), allocatable :: b(:), db(:), rl(:, :)
        integer :: t, nt, st, failure
        status = 1
        if (.not. allocated(field%b)) return
        lay = nc_layout(field)
        if (size(x) /= lay%n .or. size(direction) /= lay%n) return
        if (.not. all(ieee_is_finite(x))) return
        if (.not. all(ieee_is_finite(direction))) return
        call fft_c2c_plan_init(plan, ops%nphi)
        call fft_workspace_init(work, plan)
        b = csc_matvec(ops%c, x(:lay%na))
        db = csc_matvec(ops%c, direction(:lay%na))
        allocate (output(lay%n)); output = 0
        output(:lay%na) = csc_matvec(ops%s, direction(:lay%na))/field%mu0 &
                          + csc_matvec(ops%mg, direction(lay%il + 1:lay%ip))
        output(lay%il + 1:lay%ip) = csc_matvec(ops%mgt, direction(:lay%na))
        if (allocated(problem%coil_drive)) output(:lay%na) = output(:lay%na) &
            + csc_matvec(problem%exterior, direction(:lay%na))/field%mu0
        nt = field%fs%mm%topology%n_triangles
        allocate (rl(local_rows(field, lay), nt)); failure = 0
        !$omp parallel do default(shared) private(t, st) firstprivate(work) &
        !$omp& schedule(static) reduction(max:failure)
        do t = 1, nt
            call element_jvp(field, problem, lay, ops%nphi, b, db, x, direction, &
                             t, rl(:, t), plan, work, st)
            failure = max(failure, st)
        end do
        !$omp end parallel do
        status = failure
        if (status /= 0) return
        status = 1
        do t = 1, nt
            call scatter_residual(field, lay, t, rl(:, t), output)
        end do
        where (nc_fixed(field, problem)) output = 0
        call nc_reduce(field, problem, output)
        if (.not. all(ieee_is_finite(output))) return
        status = 0
    end subroutine

    subroutine element_jvp(field, problem, lay, nphi, b, db, x, dx, t, rl, &
                           plan, work, status)
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: problem
        type(nc_layout_t), intent(in) :: lay
        integer, intent(in) :: nphi, t
        real(dp), intent(in) :: b(:), db(:), x(:), dx(:)
        real(dp), intent(out) :: rl(:)
        type(fortnum_fft_plan_t), intent(in) :: plan
        type(fortnum_fft_workspace_t), intent(inout) :: work
        integer, intent(out) :: status
        real(dp) :: v1(3, field%fs%sp(1)%nloc), v2(3, field%fs%sp(2)%nloc)
        real(dp) :: val(field%fs%nl0), grad(2, field%fs%nl0), xq(2), wq
        real(dp) :: u(10, nphi), du(10, nphi), cj(3, nphi), fq(3, nphi), boot(3)
        real(dp) :: cm(3, lay%nb), fm(3, lay%nb), dc(lay%nb), df(lay%nb)
        real(dp) :: rr, phi, gpar, twopi, src, loop
        real(dp) :: source_flux(3), drive, ddrive(3)
        real(dp) :: pb(3, 3), pq(3, 3), jw, xp(2)
        integer :: q, j, k, bk, n1, n0, rp, rf, n
        n1 = field%fs%sp(1)%nloc; n0 = field%fs%nl0
        rp = n1*lay%nb; rf = rp + n0*lay%nb
        twopi = 2*acos(-1.0_dp); rl = 0
        do q = 1, field%fs%nq
            call point_series(field, lay, t, q, b, x, u, xq, wq, &
                              v1, v2, val, grad, plan, work, status)
            if (status /= 0) return
            call point_series(field, lay, t, q, db, dx, du, xq, wq, &
                              v1, v2, val, grad, plan, work, status)
            if (status /= 0) return
            rr = xq(1); u(2, :) = u(2, :) + field%f_vac/rr
            loop = 0
            do j = 1, nphi
                phi = twopi*(j - 1)/(nphi*lay%period)
                call point_frame(field, problem, t, val, grad, xq, phi, pb, pq, jw, &
                    xp, status)
                if (status /= 0) return
                call to_physical(u(:, j)); call to_physical(du(:, j))
                if (allocated(problem%background)) &
                    u(1:3, j) = u(1:3, j) + problem%background(:, j, q, t)
                call point_data(problem, xp, phi, u(:3, j), src, gpar, &
                    source_flux, drive, status)
                if (status /= 0) return
                boot = nc_bootstrap(problem, j, q, t)
                call coupled_current_jvp(u(1, j), u(2, j), u(3, j), u(4, j), u(5, j), &
                    u(6, j), u(7, j), u(8, j), u(9, j), u(10, j), &
                    gpar, problem%g_perp, boot(1), boot(2), boot(3), du(1, j), du(2, j), du(3, j), &
                    du(4, j), du(5, j), du(6, j), du(7, j), &
                    du(8, j), du(9, j), du(10, j), 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
                    cj(1, j), cj(2, j), cj(3, j))
                if (allocated(problem%fitted)) then
                    call parallel_drive_current_jvp(u(1, j), u(2, j), u(3, j), &
                        drive, du(1, j), du(2, j), du(3, j), 0.0_dp, &
                        ddrive(1), ddrive(2), ddrive(3))
                    cj(:, j) = cj(:, j) + ddrive
                end if
                call anisotropic_flux_jvp(u(1, j), u(2, j), u(3, j), u(4, j), u(5, j), &
                    u(6, j), problem%chi_par, problem%chi_perp, du(1, j), du(2, j), &
                    du(3, j), du(4, j), du(5, j), du(6, j), 0.0_dp, 0.0_dp, &
                    fq(1, j), fq(2, j), fq(3, j))
                loop = loop + jw*cj(2, j)/(xp(1)*nphi)
                cj(:, j) = jw*matmul(transpose(pq), cj(:, j))
                fq(:, j) = jw*matmul(transpose(pq), fq(:, j))
            end do
            do k = 1, 3
                call project(cj(k, :), cm(k, :), plan, work)
                call project(fq(k, :), fm(k, :), plan, work)
            end do
            dc = 0; df = 0
            do n = 1, lay%modes
                dc(2*n) = -n*lay%period*cm(2, 2*n + 1)
                dc(2*n + 1) = n*lay%period*cm(2, 2*n)
                df(2*n) = -n*lay%period*fm(2, 2*n + 1)
                df(2*n + 1) = n*lay%period*fm(2, 2*n)
            end do
            do bk = 1, lay%nb
                rl((bk - 1)*n1 + 1:bk*n1) = rl((bk - 1)*n1 + 1:bk*n1) &
                                            - wq*matmul(cm(:, bk), v1)
                rl(rp + (bk - 1)*n0 + 1:rp + bk*n0) = &
                    rl(rp + (bk - 1)*n0 + 1:rp + bk*n0) &
                    + wq*(grad(1, :)*fm(1, bk) + grad(2, :)*fm(3, bk) &
                          + val*df(bk)/rr)
                rl(rf + (bk - 1)*n0 + 1:rf + bk*n0) = &
                    rl(rf + (bk - 1)*n0 + 1:rf + bk*n0) &
                    + wq*(grad(1, :)*cm(1, bk) + grad(2, :)*cm(3, bk) &
                          + val*dc(bk)/rr)
            end do
            rl(size(rl)) = rl(size(rl)) + wq*loop
        end do
        status = 0
    contains
        subroutine to_physical(v)
            ! (B, grad p, grad Phi, ephi) at this point, reference -> physical.
            real(dp), intent(inout) :: v(10)
            v(1:3) = matmul(pb, v(1:3)); v(4:6) = matmul(pq, v(4:6))
            v(7:9) = matmul(pq, v(7:9)); v(10) = v(10)*rr/xp(1)
        end subroutine
    end subroutine

end module milca_nonnested_coupled
