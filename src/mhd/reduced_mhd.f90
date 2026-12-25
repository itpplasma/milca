module milca_reduced_mhd
    ! Reduced MHD in an external field B_v: the declared reduction of the NN2
    ! coupled problem (docs/reduced-mhd-nn2.md) on the NN2 mesh and real
    ! Fourier blocks, for the same nc_problem_t data. Unknowns, each a V0
    ! field in FortFEM's real block layout (block 0, then cos(n phi),
    ! sin(n phi)):
    !     x = [u | j | p | Phi],
    ! with B = B_v + grad u x B_v and B_v = background + F_vac/R e_phi. The
    ! rows, for test functions v with zero trace, are
    !     Ohm      <v, B.grad Phi/|B_v|^2 - (j + k.grad p)/g_par> = 0,
    !     Ampere   <grad v, |B_v|^2 grad_perp u> + <v, |B_v|^2 j> = 0,
    !     pressure <grad v, K grad p> - <v, S> = 0,
    !     current  <grad v, -j B + B_v x grad p/|B_v|^2 - g_perp grad_perp Phi> = 0,
    ! where k is problem%bootstrap, perp is perpendicular to B_v and the integrands are the leaves
    ! reduced_rows of gen/gen_reduced_mhd.f90. u, j, Phi vanish and p = p_b
    ! on the wall; these Dirichlet data come from the seed. With
    ! rm_motion_t%vorticity a fifth field W = -|B_v|^2 div(rho grad_perp Phi/|B_v|^2),
    ! zero on the wall, carries the advection and the viscosity of the flow. The inner
    ! products are those of NN2 (R dR dZ times the phi mean on nphi points).
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortfem_meridian_feec_n, only: meridian_qgrad, meridian_point_basis
    use fortfem_parameter_continuation, only: continuation_options_t, &
        continuation_report_t, continuation_run, continuation_stage_t
    use fortsparse, only: csc_t, csc_from_triplet, sparse_solver_t, sparse_destroy, &
        fortsparse_status_t, status_ok
    use milca_equilibrium_state, only: equilibrium_field_t, EQ_BR, EQ_BZ, EQ_BPHI, &
        EQ_P, EQ_VALUES
    use milca_equilibrium_nonnested, only: free_b_field_t, nn_locate
    use milca_nonnested_mapped, only: nn_vector_field_i
    use milca_nonnested_coupled, only: nc_problem_t, nc_report_t, nc_validate, &
        nc_source_data, nc_trig, newton_system_t, nc_newton, reduced_system, reserve, nc_bootstrap, &
        point_frame
    use milca_island_closure, only: ISLAND_INVALID, ISLAND_NULL_FIELD, ISLAND_BAD_DATA
    use milca_reduced_mhd_leaves, only: reduced_rows, reduced_rows_jvp, &
        reduced_field, reduced_defect, reduced_motion, reduced_motion_jvp, &
        reduced_vorticity, reduced_vorticity_jvp
    implicit none
    private
    public :: rm_layout_t, rm_layout, rm_fixed, rm_validate, rm_residual
    public :: rm_jacobian, rm_solve, rm_continue, rm_exact_load, rm_defect
    public :: rm_field_t, rm_exact_i, rm_motion_t, rm_pencil

    type :: rm_layout_t
        ! Block n holds toroidal mode n*period; phi samples span one period.
        integer :: modes = 0, nb = 1, n0 = 0, nv = 0, period = 1
        integer :: iu = 0, ij = 0, ip = 0, iphi = 0, iw = 0, n = 0, fields = 4
    end type

    ! Density and adiabatic index of the time-dependent rows, and the factor
    ! of the time derivatives in the assembled matrix. vorticity adds the field W with
    ! the advection of W by the drift and the kinematic viscosity.
    type :: rm_motion_t
        real(dp) :: density = 1, gamma = 5.0_dp/3, shift = 0
        real(dp) :: viscosity = 0
        logical :: mass_only = .false., vorticity = .false.
    end type

    type, extends(newton_system_t) :: reduced_system_t
        type(free_b_field_t), pointer :: field => null()
        type(nc_problem_t), pointer :: problem => null()
        real(dp), allocatable :: weak(:) ! optional weak load of rm_residual
    contains
        procedure :: residual => reduced_residual
        procedure :: jacobian => reduced_jacobian
    end type reduced_system_t

    abstract interface
        subroutine rm_exact_i(x, phi, f, g)
            ! Values f and physical gradients g(:, k) = (d_R, d_phi/R, d_Z)
            ! of k = u, j, p, Phi at (R, Z) = x and toroidal angle phi.
            import :: dp
            real(dp), intent(in) :: x(2), phi
            real(dp), intent(out) :: f(4), g(3, 4)
        end subroutine
    end interface

    ! B = B_v + grad u x B_v and p of a reduced state, with B_v from the
    ! sampler that filled problem%background, at any point of the mesh.
    type, extends(equilibrium_field_t) :: rm_field_t
        type(free_b_field_t), pointer :: mesh => null()
        real(dp), allocatable :: x(:)
        procedure(nn_vector_field_i), pointer, nopass :: background => null()
    contains
        procedure :: sample => rm_sample
    end type

    ! One stage of rm_continue: rm_solve at the anisotropy of s.
    type, extends(continuation_stage_t) :: anisotropy_stage_t
        type(free_b_field_t), pointer :: field => null()
        type(nc_problem_t), pointer :: problem => null(), stage => null()
        type(nc_report_t), pointer :: report => null()
        real(dp) :: tol = 0
        integer :: max_steps = 0
    contains
        procedure :: solve => anisotropy_stage_solve
    end type

    ! Element rows and Jacobian columns per assembly batch.
    integer, parameter :: chunk = 64
contains
    function rm_layout(field, motion) result(lay)
        type(free_b_field_t), intent(in) :: field
        type(rm_motion_t), intent(in), optional :: motion
        type(rm_layout_t) :: lay
        lay%modes = ubound(field%b, 2); lay%nb = 2*lay%modes + 1
        lay%period = field%period; lay%n0 = field%fs%n0
        lay%nv = lay%n0*lay%nb
        lay%iu = 0; lay%ij = lay%nv; lay%ip = 2*lay%nv; lay%iphi = 3*lay%nv
        lay%iw = 4*lay%nv
        if (present(motion)) lay%fields = merge(5, 4, motion%vorticity)
        lay%n = lay%fields*lay%nv
    end function

    function rm_fixed(field, motion) result(mask)
        ! Dirichlet dofs: the wall nodes of every field in every block.
        type(free_b_field_t), intent(in) :: field
        type(rm_motion_t), intent(in), optional :: motion
        logical, allocatable :: mask(:)
        type(rm_layout_t) :: lay
        integer :: k
        lay = rm_layout(field, motion)
        allocate (mask(lay%n))
        do k = 0, lay%fields*lay%nb - 1
            mask(k*lay%n0 + 1:(k + 1)*lay%n0) = field%fs%sp(0)%bnd
        end do
    end function

    subroutine rm_validate(field, problem, status, message)
        ! The NN2 data that the reduction keeps: chi, g, the source and the
        ! external field at zero loop voltage, on the mesh or its mapped image.
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: problem
        integer, intent(out) :: status
        character(*), intent(out) :: message
        integer :: nphi
        call nc_validate(problem, status, message)
        if (status /= 0) return
        status = ISLAND_INVALID
        message = 'Reduced MHD takes a declared source, zero loop voltage and no'// &
            ' fit, conductor, coil drive or conductivity shape'
        if (allocated(problem%fitted) .or. allocated(problem%floating)) return
        if (allocated(problem%coil_drive)) return
        if (associated(problem%g_par_shape)) return
        if (associated(problem%g_par_shape_3d)) return
        if (problem%closure%drive /= 'V') return
        if (abs(problem%voltage) > 0) return
        message = 'Reduced MHD needs the NN2 mesh, its phi rule and a background'
        if (.not. allocated(field%b)) return
        if (field%fs%cyl_r0 > 0) return
        nphi = 4*ubound(field%b, 2) + 1
        if (problem%nphi > 0) nphi = problem%nphi
        if (nphi < 2*ubound(field%b, 2) + 1) return
        if (allocated(problem%bootstrap)) then
            if (any(shape(problem%bootstrap) /= [3, nphi, field%fs%nq, &
                    field%fs%mm%topology%n_triangles])) return
        end if
        if (.not. allocated(problem%background)) then
            if (.not. abs(field%f_vac) > 0) return
        else if (any(shape(problem%background) /= [3, nphi, field%fs%nq, &
                field%fs%mm%topology%n_triangles])) then
            return
        end if
        status = 0
        message = 'Reduced-MHD candidate; Dirichlet data supplied in the seed'
    end subroutine

    subroutine rm_residual(field, problem, x, r, status, load, motion)
        ! Weak residual with zero fixed rows, minus the optional weak load. motion adds
        ! the motion of the pressure by the drift, without the time derivatives.
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: problem
        real(dp), intent(in) :: x(:)
        real(dp), allocatable, intent(out) :: r(:)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: load(:)
        type(rm_motion_t), intent(in), optional :: motion
        character(160) :: message
        call rm_validate(field, problem, status, message)
        if (status /= 0) return
        call assemble(field, problem, x, .false., status, r=r, motion=motion)
        if (status /= 0) return
        status = 1
        if (present(load)) then
            if (size(load) /= size(r)) return
            r = r - load
        end if
        where (rm_fixed(field, motion)) r = 0
        if (.not. all(ieee_is_finite(r))) return
        status = 0
    end subroutine

    subroutine rm_jacobian(field, problem, x, jac, status, motion)
        ! Exact Jacobian of the residual before the Dirichlet reduction, plus the matrix
        ! of the time derivatives times motion%shift.
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: problem
        real(dp), intent(in) :: x(:)
        type(csc_t), intent(out) :: jac
        integer, intent(out) :: status
        type(rm_motion_t), intent(in), optional :: motion
        character(160) :: message
        call rm_validate(field, problem, status, message)
        if (status /= 0) return
        call assemble(field, problem, x, .true., status, jac=jac, motion=motion)
    end subroutine

    subroutine rm_pencil(field, problem, x, motion, shifted, mass, massless, status)
        ! Linearisation M dy/dt = -J y about the state x of
        !     du/dt + B.grad Phi/|B_v|^2 - j/g_par = 0,
        !     div(J - rho grad_perp dPhi/dt/|B_v|^2) = 0,
        !     dp/dt + v.grad p + gamma p div v = div(K grad p) + S,
        ! with Ampere unchanged. shifted = J + shift M with unit rows on the wall.
        ! x need not be stationary: its residual acts as a frozen source.
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: problem
        real(dp), intent(in) :: x(:)
        type(rm_motion_t), intent(in) :: motion
        type(csc_t), intent(out) :: shifted, mass
        logical, allocatable, intent(out) :: massless(:)
        integer, intent(out) :: status
        type(rm_layout_t) :: lay
        type(rm_motion_t) :: only
        type(csc_t) :: full
        logical, allocatable :: fixed(:)
        character(160) :: message
        integer :: i
        call rm_validate(field, problem, status, message)
        if (status /= 0) return
        call assemble(field, problem, x, .true., status, jac=full, motion=motion)
        if (status /= 0) return
        lay = rm_layout(field, motion)
        fixed = rm_fixed(field, motion)
        call reduced_system(full, fixed, [(i, i=1, lay%n)], shifted, status)
        if (status /= 0) return
        only = motion
        only%shift = 1; only%mass_only = .true.
        call assemble(field, problem, x, .true., status, jac=mass, motion=only)
        if (status /= 0) return
        massless = fixed
        massless(lay%ij + 1:lay%ip) = .true.
        massless(lay%iw + 1:) = .true.
    end subroutine

    subroutine rm_exact_load(field, problem, exact, load, status)
        ! Weak residual of the exact fields at the quadrature points: the
        ! manufactured load for which exact solves the continuous rows.
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: problem
        procedure(rm_exact_i) :: exact
        real(dp), allocatable, intent(out) :: load(:)
        integer, intent(out) :: status
        type(rm_layout_t) :: lay
        character(160) :: message
        real(dp), allocatable :: x(:)
        call rm_validate(field, problem, status, message)
        if (status /= 0) return
        lay = rm_layout(field)
        allocate (x(lay%n))
        x = 0
        call assemble(field, problem, x, .false., status, r=load, exact=exact)
    end subroutine

    subroutine assemble(field, problem, x, want, status, r, jac, exact, motion)
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: problem
        real(dp), intent(in) :: x(:)
        logical, intent(in) :: want
        integer, intent(out) :: status
        real(dp), allocatable, intent(out), optional :: r(:)
        type(csc_t), intent(out), optional :: jac
        procedure(rm_exact_i), optional :: exact
        type(rm_motion_t), intent(in), optional :: motion
        type(rm_layout_t) :: lay
        type(fortsparse_status_t) :: st
        real(dp), allocatable :: rl(:, :), jl(:, :, :), vals(:), ker(:, :, :, :, :, :, :)
        integer, allocatable :: rows(:), cols(:), gl(:, :)
        integer(int64), allocatable :: off(:)
        integer(int64) :: total
        integer :: t, t0, t1, nt, nr, nc, k, ierr, failure, nphi
        status = 1
        lay = rm_layout(field, motion)
        if (size(x) /= lay%n) return
        if (.not. all(ieee_is_finite(x))) return
        nphi = 4*lay%modes + 1
        if (problem%nphi > 0) nphi = problem%nphi
        nt = field%fs%mm%topology%n_triangles
        nr = lay%fields*field%fs%nl0*lay%nb
        nc = min(chunk, nt)
        allocate (rl(nr, nc), gl(nr, nc), off(nc + 1), rows(16), cols(16), vals(16))
        if (want) then
            allocate (jl(nr, nr, nc), ker(4, 4, lay%nb, lay%nb, lay%fields, lay%fields, nc))
        else
            allocate (jl(1, 1, 1), ker(1, 1, 1, 1, 1, 1, nc))
        end if
        if (present(r)) then
            allocate (r(lay%n))
            r = 0
        end if
        total = 0
        do t0 = 1, nt, nc
            t1 = min(nt, t0 + nc - 1)
            failure = 0
            off = 0
            !$omp parallel do default(none) shared(field, problem, lay, nphi, x, t0, &
            !$omp& t1, want, rl, jl, ker, gl, off, motion) private(t, k, ierr) &
            !$omp& schedule(static) reduction(max:failure)
            do t = t0, t1
                k = t - t0 + 1
                if (want) then
                    call element(field, problem, lay, nphi, x, t, rl(:, k), &
                        ker(:, :, :, :, :, :, k), ierr, jl(:, :, k), exact, motion)
                    off(k + 1) = count(abs(jl(:, :, k)) > 0)
                else
                    call element(field, problem, lay, nphi, x, t, rl(:, k), &
                        ker(:, :, :, :, :, :, k), ierr, exact=exact, motion=motion)
                end if
                call local_map(field, lay, t, gl(:, k))
                failure = max(failure, ierr)
            end do
            !$omp end parallel do
            if (failure /= 0) then
                status = failure
                return
            end if
            if (present(r)) then
                do t = t0, t1
                    k = t - t0 + 1
                    r(gl(:, k)) = r(gl(:, k)) + rl(:, k)
                end do
            end if
            if (.not. want) cycle
            ! Element-ordered offsets: the triplets do not depend on threads.
            off(1) = total
            do k = 1, t1 - t0 + 1
                off(k + 1) = off(k) + off(k + 1)
            end do
            call reserve(rows, cols, vals, off(t1 - t0 + 2))
            do t = t0, t1
                k = t - t0 + 1
                call scatter(jl(:, :, k), gl(:, k), nr, off(k), rows, cols, vals)
            end do
            total = off(t1 - t0 + 2)
        end do
        if (want .and. present(jac)) then
            call csc_from_triplet(lay%n, lay%n, rows(:total), cols(:total), &
                vals(:total), jac, st)
            if (.not. status_ok(st)) return
            if (.not. all(ieee_is_finite(jac%val))) return
        end if
        status = 0
    end subroutine

    subroutine element(field, problem, lay, nphi, x, t, rl, ker, status, jl, exact, &
            motion)
        ! Local rows and columns [u | j | p | Phi | W], each block-major with
        ! n0 = nl0 entries per block. A test or trial function of a block
        ! has the components (value, d_R, d_phi/R, d_Z) = (val tr, grad_R tr,
        ! val dtr/R, grad_Z tr); the phi samples are summed into 4x4 kernels
        ! per field and block pair and contracted once per quadrature point. On a mapped
        ! domain frame turns reference components into physical ones, volume is dV/dV_ref.
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: problem
        type(rm_layout_t), intent(in) :: lay
        integer, intent(in) :: nphi, t
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: rl(:)
        ! Scratch (4, 4, nb, nb, fields, fields) of the Jacobian, used only with jl.
        real(dp), intent(out) :: ker(:, :, :, :, :, :)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: jl(:, :)
        procedure(rm_exact_i), optional :: exact
        type(rm_motion_t), intent(in), optional :: motion
        real(dp) :: val(field%fs%nl0), grad(2, field%fs%nl0), xq(2), wq, rr, w
        real(dp) :: cl(field%fs%nl0, lay%nb, lay%fields), fv(lay%nb, lay%fields), &
            fr(lay%nb, lay%fields), fz(lay%nb, lay%fields), tr(lay%nb), dtr(lay%nb), tw(4, lay%nb), phi, two_pi
        real(dp) :: bv(3), boot(3), f(5), g(3, 5), out(11), dout(11, 10), e(10), src, &
            flux(3), drive, rows(4, 5), m(4, 4), basis(4, field%fs%nl0), &
            acc(4, lay%nb, lay%fields), frame(4, 4), volume, xp(2), pb(3, 3)
        ! Trial component c of field k carried by the state entry sk(c, k).
        integer, parameter :: sk(4, 5) = reshape([0, 1, 2, 3, 4, 0, 0, 0, &
            0, 5, 6, 7, 0, 8, 9, 10, 0, 0, 0, 0], [4, 5])
        integer :: q, j, k, kk, a, c, bk, bl, n0, nb, i
        logical :: jacobian
        real(dp) :: moving(4, 4, 5, 5), moved(8), swirl(7)
        integer :: static
        static = 1
        if (present(motion)) static = merge(0, 1, motion%mass_only)
        status = 1
        rl = 0; ker = 0; cl = 0
        n0 = field%fs%nl0; nb = lay%nb
        jacobian = present(jl)
        if (jacobian) jl = 0
        two_pi = 2*acos(-1.0_dp)
        do k = 1, lay%fields
            do bk = 1, nb
                cl(:, bk, k) = x((k - 1)*lay%nv + (bk - 1)*lay%n0 &
                    + field%fs%sp(0)%dof(:, t))
            end do
        end do
        do q = 1, field%fs%nq
            call meridian_qgrad(field%fs, t, q, xq, wq, val, grad, status)
            if (status /= 0) return
            status = 1
            rr = xq(1)
            do k = 1, lay%fields
                fv(:, k) = matmul(val, cl(:, :, k))
                fr(:, k) = matmul(grad(1, :), cl(:, :, k))
                fz(:, k) = matmul(grad(2, :), cl(:, :, k))
            end do
            w = wq/nphi
            acc = 0
            if (jacobian) ker = 0
            do j = 1, nphi
                phi = two_pi*(j - 1)/(nphi*lay%period)
                call nc_trig(lay%modes, phi, tr, dtr, lay%period)
                frame = 0; frame(1, 1) = 1
                call point_frame(field, problem, t, val, grad, xq, phi, pb, frame(2:, 2:), volume, xp, status)
                if (status /= 0) return
                if (present(exact)) then
                    call exact(xp, phi, f(:4), g(:, :4))
                else
                    do k = 1, lay%fields
                        f(k) = dot_product(fv(:, k), tr)
                        g(:, k) = [dot_product(fr(:, k), tr), &
                            dot_product(fv(:, k), dtr)/rr, dot_product(fz(:, k), tr)]
                        g(:, k) = matmul(frame(2:, 2:), g(:, k))
                    end do
                end if
                bv = 0
                if (allocated(problem%background)) bv = problem%background(:, j, q, t)
                bv(2) = bv(2) + field%f_vac/xp(1)
                status = ISLAND_BAD_DATA
                if (.not. all(ieee_is_finite(bv))) return
                status = ISLAND_NULL_FIELD
                if (dot_product(bv, bv) <= tiny(1.0_dp)) return
                call nc_source_data(problem, xp, phi, src, flux, drive, status)
                if (status /= 0) return
                status = 1
                boot = nc_bootstrap(problem, j, q, t)
                call reduced_rows(bv(1), bv(2), bv(3), g(1, 1), g(2, 1), g(3, 1), &
                    f(2), g(1, 3), g(2, 3), g(3, 3), g(1, 4), g(2, 4), g(3, 4), &
                    problem%chi_par, problem%chi_perp, problem%g_par, problem%g_perp, &
                    boot(1), boot(2), boot(3), out(1), out(2), out(3), out(4), out(5), out(6), out(7), out(8), &
                    out(9), out(10), out(11))
                ! Row integrands (value, R, phi, Z): Ohm, Ampere, pressure, current.
                rows(:, 1) = [out(1), 0.0_dp, 0.0_dp, 0.0_dp]
                rows(:, 2) = out(2:5)
                rows(:, 3) = [-src, out(6:8) - flux]
                rows(:, 4) = [0.0_dp, out(9:11)]
                if (present(motion)) then
                    call reduced_motion(bv(1), bv(2), bv(3), g(1, 3), g(2, 3), g(3, 3), &
                        g(1, 4), g(2, 4), g(3, 4), f(3), 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
                        0.0_dp, motion%density, motion%gamma, moved(1), moved(2), moved(3), &
                        moved(4), moved(5), moved(6), moved(7), moved(8))
                    rows(:, 3) = rows(:, 3) + moved(2:5)
                end if
                if (lay%fields == 5) then
                    call reduced_vorticity(bv(1), bv(2), bv(3), g(1, 4), g(2, 4), g(3, 4), &
                        f(5), g(1, 5), g(2, 5), g(3, 5), motion%density, motion%viscosity, &
                        swirl(1), swirl(2), swirl(3), swirl(4), swirl(5), swirl(6), swirl(7))
                    rows(2:4, 4) = rows(2:4, 4) + swirl(1:3)
                    rows(:, 5) = swirl(4:7)
                end if
                rows = volume*matmul(transpose(frame), rows)
                tw(1, :) = tr; tw(2, :) = tr; tw(3, :) = dtr; tw(4, :) = tr
                do k = 1, lay%fields
                    do a = 1, 4
                        acc(a, :, k) = acc(a, :, k) + w*rows(a, k)*tw(a, :)
                    end do
                end do
                if (.not. jacobian) cycle
                do i = 1, 10
                    e = 0
                    e(i) = 1
                    call reduced_rows_jvp(bv(1), bv(2), bv(3), g(1, 1), g(2, 1), &
                        g(3, 1), f(2), g(1, 3), g(2, 3), g(3, 3), g(1, 4), g(2, 4), &
                        g(3, 4), problem%chi_par, problem%chi_perp, problem%g_par, &
                        problem%g_perp, boot(1), boot(2), boot(3), &
                        0.0_dp, 0.0_dp, 0.0_dp, e(1), e(2), e(3), &
                        e(4), e(5), e(6), e(7), e(8), e(9), e(10), 0.0_dp, 0.0_dp, &
                        0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, dout(1, i), dout(2, i), dout(3, i), &
                        dout(4, i), dout(5, i), dout(6, i), dout(7, i), dout(8, i), &
                        dout(9, i), dout(10, i), dout(11, i))
                end do
                if (present(motion)) call time_terms()
                if (lay%fields == 5 .and. static == 1) call vorticity_terms()
                do kk = 1, lay%fields
                    ! m(a, c): row component a of each row by trial component c.
                    do k = 1, lay%fields
                        m = 0
                        do c = 1, 4
                            if (sk(c, kk) == 0 .or. static == 0) cycle
                            m(:, c) = row_tangent(k, dout(:, sk(c, kk)))
                        end do
                        if (present(motion)) m = m + moving(:, :, k, kk)
                        if (.not. any(abs(m) > 0)) cycle
                        m = volume*matmul(transpose(frame), matmul(m, frame))
                        do bl = 1, nb
                            do bk = 1, nb
                                do c = 1, 4
                                    ker(:, c, bk, bl, k, kk) = ker(:, c, bk, bl, k, kk) &
                                        + w*m(:, c)*tw(:, bk)*tw(c, bl)
                                end do
                            end do
                        end do
                    end do
                end do
            end do
            basis(1, :) = val; basis(2, :) = grad(1, :)
            basis(3, :) = val/rr; basis(4, :) = grad(2, :)
            do k = 1, lay%fields
                do bk = 1, nb
                    i = (k - 1)*n0*nb + (bk - 1)*n0
                    rl(i + 1:i + n0) = rl(i + 1:i + n0) + matmul(acc(:, bk, k), basis)
                end do
            end do
            if (jacobian) call contract()
        end do
        status = 0
    contains
        subroutine time_terms()
            ! moving(a, c, k, kk): tangent of component a of row k by trial
            ! component c of field kk of the time derivatives, times the shift,
            ! and of the advection of p.
            real(dp) :: d(8), dgp(3), dgf(3), dgt(3), dp0, du, dpt
            integer :: kk, c
            moving = 0
            do kk = 1, 4
                if (kk == 2) cycle
                do c = 1, 4
                    if (kk == 1 .and. c > 1 .or. kk == 4 .and. c == 1) cycle
                    dgp = 0; dgf = 0; dgt = 0; dp0 = 0; du = 0; dpt = 0
                    if (kk == 1) du = motion%shift
                    if (kk == 3 .and. c == 1) then
                        dpt = motion%shift; dp0 = static
                    end if
                    if (kk == 3 .and. c > 1) dgp(c - 1) = static
                    if (kk == 4) then
                        dgt(c - 1) = motion%shift; dgf(c - 1) = static
                    end if
                    call reduced_motion_jvp(bv(1), bv(2), bv(3), g(1, 3), g(2, 3), &
                        g(3, 3), g(1, 4), g(2, 4), g(3, 4), f(3), 0.0_dp, 0.0_dp, &
                        0.0_dp, 0.0_dp, 0.0_dp, motion%density, motion%gamma, &
                        0.0_dp, 0.0_dp, 0.0_dp, dgp(1), dgp(2), dgp(3), dgf(1), &
                        dgf(2), dgf(3), dp0, du, dpt, dgt(1), dgt(2), dgt(3), 0.0_dp, &
                        0.0_dp, d(1), d(2), d(3), d(4), d(5), d(6), d(7), d(8))
                    moving(1, c, 1, kk) = d(1)
                    moving(:, c, 3, kk) = d(2:5)
                    moving(2:4, c, 4, kk) = d(6:8)
                end do
            end do
        end subroutine

        subroutine vorticity_terms()
            ! The part of moving with the field W in its row or its column.
            real(dp) :: d(7), dgf(3), dgw(3), dw
            integer :: kk, c
            do kk = 4, 5
                do c = 1, 4
                    dgf = 0; dgw = 0; dw = 0
                    if (c == 1) then
                        if (kk == 4) cycle
                        dw = 1
                    else if (kk == 4) then
                        dgf(c - 1) = 1
                    else
                        dgw(c - 1) = 1
                    end if
                    call reduced_vorticity_jvp(bv(1), bv(2), bv(3), g(1, 4), g(2, 4), &
                        g(3, 4), f(5), g(1, 5), g(2, 5), g(3, 5), motion%density, &
                        motion%viscosity, 0.0_dp, 0.0_dp, 0.0_dp, dgf(1), dgf(2), dgf(3), &
                        dw, dgw(1), dgw(2), dgw(3), 0.0_dp, 0.0_dp, d(1), d(2), d(3), d(4), &
                        d(5), d(6), d(7))
                    moving(2:4, c, 4, kk) = moving(2:4, c, 4, kk) + d(1:3)
                    moving(:, c, 5, kk) = d(4:7)
                end do
            end do
        end subroutine

        pure function row_tangent(k, d) result(v)
            ! Tangent of the row integrand k from the tangent d of the outputs.
            integer, intent(in) :: k
            real(dp), intent(in) :: d(11)
            real(dp) :: v(4)
            select case (k)
            case (1)
                v = [d(1), 0.0_dp, 0.0_dp, 0.0_dp]
            case (2)
                v = d(2:5)
            case (3)
                v = [0.0_dp, d(6:8)]
            case (4)
                v = [0.0_dp, d(9:11)]
            case default
                v = 0
            end select
        end function

        subroutine contract()
            ! jl += basis^T kernel basis for every field and block pair.
            real(dp) :: left(4, field%fs%nl0)
            integer :: r0, c0
            do kk = 1, lay%fields
                do k = 1, lay%fields
                    if (.not. any(abs(ker(:, :, :, :, k, kk)) > 0)) cycle
                    do bl = 1, nb
                        c0 = (kk - 1)*n0*nb + (bl - 1)*n0
                        do bk = 1, nb
                            r0 = (k - 1)*n0*nb + (bk - 1)*n0
                            left = matmul(ker(:, :, bk, bl, k, kk), basis)
                            jl(r0 + 1:r0 + n0, c0 + 1:c0 + n0) = &
                                jl(r0 + 1:r0 + n0, c0 + 1:c0 + n0) &
                                + matmul(transpose(basis), left)
                        end do
                    end do
                end do
            end do
        end subroutine
    end subroutine

    pure subroutine local_map(field, lay, t, gl)
        ! Global index of every local row of triangle t.
        type(free_b_field_t), intent(in) :: field
        type(rm_layout_t), intent(in) :: lay
        integer, intent(in) :: t
        integer, intent(out) :: gl(:)
        integer :: k, bk, n0, o
        gl = 0
        n0 = field%fs%nl0
        do k = 1, lay%fields
            do bk = 1, lay%nb
                o = (k - 1)*n0*lay%nb + (bk - 1)*n0
                gl(o + 1:o + n0) = (k - 1)*lay%nv + (bk - 1)*lay%n0 &
                    + field%fs%sp(0)%dof(:, t)
            end do
        end do
    end subroutine

    subroutine scatter(jl, gl, nr, start, rows, cols, vals)
        real(dp), intent(in) :: jl(:, :)
        integer, intent(in) :: gl(:), nr
        integer(int64), intent(in) :: start
        integer, intent(inout) :: rows(:), cols(:)
        real(dp), intent(inout) :: vals(:)
        integer(int64) :: c
        integer :: i, j
        c = start
        do j = 1, nr
            do i = 1, nr
                if (.not. abs(jl(i, j)) > 0) cycle
                c = c + 1
                rows(c) = gl(i); cols(c) = gl(j); vals(c) = jl(i, j)
            end do
        end do
    end subroutine

    subroutine reduced_residual(self, x, r, status)
        class(reduced_system_t), intent(in) :: self
        real(dp), intent(in) :: x(:)
        real(dp), allocatable, intent(out) :: r(:)
        integer, intent(out) :: status
        call rm_residual(self%field, self%problem, x, r, status, self%weak)
    end subroutine reduced_residual

    subroutine reduced_jacobian(self, x, jac, status)
        class(reduced_system_t), intent(in) :: self
        real(dp), intent(in) :: x(:)
        type(csc_t), intent(out) :: jac
        integer, intent(out) :: status
        call rm_jacobian(self%field, self%problem, x, jac, status)
    end subroutine reduced_jacobian

    subroutine rm_solve(field, problem, x, report, status, tol, max_steps, load)
        ! Newton solution (nc_newton). On entry x is the seed with the
        ! Dirichlet data in its fixed entries. On exit field%p holds p.
        type(free_b_field_t), intent(inout), target :: field
        type(nc_problem_t), intent(in), target :: problem
        real(dp), intent(inout) :: x(:)
        type(nc_report_t), intent(out) :: report
        integer, intent(out) :: status
        real(dp), intent(in), optional :: tol
        integer, intent(in), optional :: max_steps
        real(dp), intent(in), optional :: load(:)
        type(rm_layout_t) :: lay
        type(reduced_system_t) :: system
        real(dp), allocatable :: weak(:)
        logical, allocatable :: mask(:)
        real(dp) :: target
        integer :: steps, st, i
        character(160) :: why
        target = 1.0e-11_dp; steps = 30
        if (present(tol)) target = tol
        if (present(max_steps)) steps = min(max_steps, 40)
        call rm_validate(field, problem, status, report%message)
        if (status /= 0) return
        status = 1
        lay = rm_layout(field)
        if (size(x) /= lay%n) return
        mask = rm_fixed(field)
        allocate (weak(lay%n))
        call source_scale(field, problem, lay, weak, st)
        if (st /= 0) return
        if (present(load)) then
            if (size(load) /= lay%n) return
            weak = weak + abs(load)
        end if
        where (mask) weak = 0
        system%field => field; system%problem => problem
        if (present(load)) system%weak = load
        system%mask = mask; system%load = weak
        system%rep = [(i, i=1, lay%n)]
        system%before = [(i*lay%nv, i=0, 3)]
        system%last = [(i*lay%nv, i=1, 4)]
        call nc_newton(system, x, report, st, target, steps, why)
        if (st == -1) then
            status = 1
            return
        end if
        if (st /= 0) then
            status = st
            select case (st)
            case (ISLAND_NULL_FIELD)
                report%message = 'Null external field: reduced MHD requires |B_v| > 0'
            case (ISLAND_BAD_DATA)
                report%message = 'Nonfinite source or external field'
            case default
                report%message = 'Reduced-MHD assembly or nonlinear solve failed'
                if (len_trim(why) > 0) report%message = why
            end select
            return
        end if
        field%p = x(lay%ip + 1:lay%ip + lay%nv)
        status = 0
    end subroutine

    subroutine source_scale(field, problem, lay, weak, status)
        ! |<v, S>| on the pressure rows: the scale of a seed with p = 0.
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: problem
        type(rm_layout_t), intent(in) :: lay
        real(dp), intent(out) :: weak(:)
        integer, intent(out) :: status
        type(nc_problem_t) :: drive
        real(dp), allocatable :: r0(:), x0(:)
        ! The residual at x = 0 with chi = 0 is the negative source load.
        weak = 0
        drive = problem
        allocate (x0(lay%n))
        x0 = 0
        drive%chi_par = 0; drive%chi_perp = 0
        call assemble(field, drive, x0, .false., status, r=r0)
        if (status /= 0) return
        weak(lay%ip + 1:lay%iphi) = abs(r0(lay%ip + 1:lay%iphi))
    end subroutine

    subroutine rm_continue(field, problem, x, report, status, tol, decades, &
            max_steps)
        ! nc_continue for the reduced model: chi_par/chi_perp = rc^s and
        ! g_par/g_perp = rg^s for s from 0 to 1, each stage rm_solve from
        ! the previous state, steps of at most `decades` (default 1) of the
        ! larger ratio, halved on failure or more than max_steps (default
        ! 12) Newton steps, down to 1/64 decade.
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
        real(dp) :: span, ds_max, target
        integer :: steps, st
        target = 1.0e-11_dp; ds_max = 1; steps = 12
        if (present(tol)) target = tol
        if (present(decades)) ds_max = decades
        if (present(max_steps)) steps = max_steps
        call rm_validate(field, problem, status, report%message)
        if (status /= 0) return
        status = 1
        if (ds_max <= 0) return
        span = max(log10(problem%chi_par/problem%chi_perp), &
            log10(problem%g_par/problem%g_perp))
        stage = problem
        anisotropy_stage%field => field; anisotropy_stage%problem => problem
        anisotropy_stage%stage => stage; anisotropy_stage%report => report
        anisotropy_stage%tol = target; anisotropy_stage%max_steps = steps
        if (span <= 0) then
            call anisotropy_stage%solve(1.0_dp, x, walked%total_steps, st)
            report%stages = 1; report%total_steps = walked%total_steps
            if (st == 0) status = 0
            return
        end if
        path%max_step = min(1.0_dp, ds_max/span)
        path%min_step = 1.0_dp/(64*span)
        call continuation_run(anisotropy_stage, x, path, walked, st)
        report%stages = walked%stages; report%total_steps = walked%total_steps
        if (st == 0) status = 0
    end subroutine

    subroutine anisotropy_stage_solve(self, s, x, steps, status)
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
        call rm_solve(self%field, self%stage, x, self%report, status, tol=self%tol, &
            max_steps=self%max_steps)
        steps = self%report%newton_steps
    end subroutine

    subroutine rm_defect(field, problem, x, defect, status)
        ! Size of the terms the reduction drops, evaluated on the reduced
        ! state x, relative to the kept term of the same row (L2 over the
        ! domain and the phi samples): (1) the |B|^2 - |B_v|^2 part of the
        ! Ohmic current against B.grad Phi/|B_v|^2, (2) B_v.(J_perp + J_reg)
        ! of the current at the lifted B against |B_v|^2 j, (3) the change
        ! of J_perp + J_reg from B_v to B against B_v x grad p/|B_v|^2 - j B.
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: problem
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: defect(3)
        integer, intent(out) :: status
        type(rm_layout_t) :: lay
        real(dp) :: val(field%fs%nl0), grad(2, field%fs%nl0), c(field%fs%nl0), xq(2), &
            wq, rr, w, phi, f(4), g(3, 4), bv(3), boot(3), out(11), d(5), sums(6)
        real(dp), allocatable :: tr(:), dtr(:)
        character(160) :: message
        integer :: t, q, j, k, bk, nphi, modes, period, failure, st
        defect = 0
        call rm_validate(field, problem, status, message)
        if (status /= 0) return
        status = 1
        if (associated(problem%map)) return
        lay = rm_layout(field)
        if (size(x) /= lay%n) return
        nphi = 4*lay%modes + 1
        if (problem%nphi > 0) nphi = problem%nphi
        modes = lay%modes; period = lay%period
        sums = 0; failure = 0
        !$omp parallel default(none) shared(field, problem, lay, nphi, x) &
        !$omp& firstprivate(modes, period) private(t, q, j, k, bk, val, grad, c, xq, &
        !$omp& wq, rr, w, phi, f, g, bv, boot, out, d, tr, dtr, st) reduction(+:sums) &
        !$omp& reduction(max:failure)
        allocate (tr(2*modes + 1), dtr(2*modes + 1))
        !$omp do schedule(static)
        do t = 1, field%fs%mm%topology%n_triangles
            do q = 1, field%fs%nq
                call meridian_qgrad(field%fs, t, q, xq, wq, val, grad, st)
                if (st /= 0) then
                    failure = 1
                    cycle
                end if
                rr = xq(1); w = wq/nphi
                do j = 1, nphi
                    phi = 2*acos(-1.0_dp)*(j - 1)/(nphi*period)
                    call nc_trig(modes, phi, tr, dtr, period)
                    f = 0; g = 0
                    do k = 1, 4
                        do bk = 1, 2*modes + 1
                            c = x((k - 1)*lay%nv + (bk - 1)*lay%n0 &
                                + field%fs%sp(0)%dof(:, t))
                            f(k) = f(k) + tr(bk)*dot_product(val, c)
                            g(:, k) = g(:, k) + [tr(bk)*dot_product(grad(1, :), c), &
                                dtr(bk)*dot_product(val, c)/rr, &
                                tr(bk)*dot_product(grad(2, :), c)]
                        end do
                    end do
                    bv = 0
                    if (allocated(problem%background)) &
                        bv = problem%background(:, j, q, t)
                    bv(2) = bv(2) + field%f_vac/rr
                    boot = nc_bootstrap(problem, j, q, t)
                    call reduced_rows(bv(1), bv(2), bv(3), g(1, 1), g(2, 1), g(3, 1), &
                        f(2), g(1, 3), g(2, 3), g(3, 3), g(1, 4), g(2, 4), g(3, 4), &
                        problem%chi_par, problem%chi_perp, problem%g_par, &
                        problem%g_perp, boot(1), boot(2), boot(3), out(1), out(2), out(3), out(4), out(5), &
                        out(6), out(7), out(8), out(9), out(10), out(11))
                    call reduced_defect(bv(1), bv(2), bv(3), g(1, 1), g(2, 1), &
                        g(3, 1), f(2), g(1, 3), g(2, 3), g(3, 3), g(1, 4), g(2, 4), &
                        g(3, 4), problem%g_par, problem%g_perp, d(1), d(2), d(3), &
                        d(4), d(5))
                    sums(1) = sums(1) + w*d(1)**2
                    sums(2) = sums(2) &
                        + w*(out(1) + (f(2) + dot_product(boot, g(:, 3)))/problem%g_par)**2
                    sums(3) = sums(3) + w*d(2)**2
                    sums(4) = sums(4) + w*out(2)**2
                    sums(5) = sums(5) + w*sum(d(3:5)**2)
                    sums(6) = sums(6) + w*sum(out(9:11)**2)
                end do
            end do
        end do
        !$omp end do
        deallocate (tr, dtr)
        !$omp end parallel
        if (failure /= 0) return
        defect = sqrt(sums([1, 3, 5])/max(tiny(1.0_dp), sums([2, 4, 6])))
        if (.not. all(ieee_is_finite(defect))) return
        status = 0
    end subroutine

    pure function reduced_b(bv, gu) result(b)
        real(dp), intent(in) :: bv(3), gu(3)
        real(dp) :: b(3)
        call reduced_field(bv(1), bv(2), bv(3), gu(1), gu(2), gu(3), b(1), b(2), b(3))
    end function

    subroutine rm_sample(field, points, values, statuses)
        class(rm_field_t), intent(in) :: field
        real(dp), intent(in) :: points(:, :)
        real(dp), intent(out) :: values(:, :)
        integer, intent(out) :: statuses(:)
        integer :: i
        values = 0; statuses = 1
        if (size(points, 1) < 2 .or. size(points, 1) > 3) return
        if (size(values, 1) /= EQ_VALUES) return
        if (size(values, 2) /= size(points, 2)) return
        if (size(statuses) /= size(points, 2)) return
        if (.not. associated(field%mesh)) return
        if (.not. associated(field%background)) return
        if (.not. allocated(field%x)) return
        !$omp parallel do default(none) shared(field, points, values, statuses) &
        !$omp& private(i) schedule(static) if(size(points, 2) > 16)
        do i = 1, size(points, 2)
            call rm_point(field, points(:, i), values(:, i), statuses(i))
        end do
        !$omp end parallel do
    end subroutine

    subroutine rm_point(field, point, value, status)
        type(rm_field_t), intent(in) :: field
        real(dp), intent(in) :: point(:)
        real(dp), intent(out) :: value(EQ_VALUES)
        integer, intent(out) :: status
        type(rm_layout_t) :: lay
        real(dp) :: xi, eta, xy(2), phi, bv(3), gu(3), b(3), p
        real(dp), allocatable :: v0(:, :), g0(:, :), tr(:), dtr(:), cu(:), cp(:)
        integer :: t, bk
        value = 0
        lay = rm_layout(field%mesh)
        phi = 0
        if (size(point) == 3) phi = point(3)
        call nn_locate(field%mesh, point, t, xi, eta, status)
        if (status /= 0) return
        allocate (v0(3, field%mesh%fs%nl0), g0(2, field%mesh%fs%nl0))
        call meridian_point_basis(field%mesh%fs, field%mesh%pb, 0, t, xi, eta, xy, &
            v0, status, grad=g0)
        if (status /= 0) return
        allocate (tr(lay%nb), dtr(lay%nb))
        call nc_trig(lay%modes, phi, tr, dtr, lay%period)
        gu = 0; p = 0
        do bk = 1, lay%nb
            cu = field%x(lay%iu + (bk - 1)*lay%n0 + field%mesh%fs%sp(0)%dof(:, t))
            cp = field%x(lay%ip + (bk - 1)*lay%n0 + field%mesh%fs%sp(0)%dof(:, t))
            gu = gu + [tr(bk)*dot_product(g0(1, :), cu), &
                dtr(bk)*dot_product(v0(1, :), cu)/point(1), &
                tr(bk)*dot_product(g0(2, :), cu)]
            p = p + tr(bk)*dot_product(v0(1, :), cp)
        end do
        call field%background([point(1), point(2), phi], bv)
        bv(2) = bv(2) + field%mesh%f_vac/point(1)
        b = reduced_b(bv, gu)
        value(EQ_BR) = b(1); value(EQ_BPHI) = b(2); value(EQ_BZ) = b(3)
        value(EQ_P) = p
        status = 0
        if (.not. all(ieee_is_finite(value))) status = 1
    end subroutine
end module
