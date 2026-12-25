module milca_reduced_state
    ! State of reduced MHD (docs/reduced-mhd-nn2.md, "Nested equilibrium as initial state") from
    ! an equilibrium on nested surfaces. A disc is mapped onto the surfaces, with their label rho
    ! and angle theta as polar coordinates. The external field is the vacuum field that is
    ! tangential to the edge and has the poloidal current of the equilibrium there,
    !     B_v = F grad phi + grad chi,   <grad v, B_v> = 0 for all v,
    ! and u, j and p are, with u = 0 on the edge,
    !     <grad v x B_v, grad u x B_v> = <grad v x B_v, B>,   <v, |B_v|^2 j> = -<v, J.B_v>,   p.
    ! The two right-hand sides are equal up to sign, so that u and j obey Ampere's law of the model.
    ! In a tokamak chi = 0 and F u is the poloidal flux.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortfem_meridian_feec_n, only: meridian_qgrad, meridian_lagrange_nodes
    use fortsparse, only: csc_t, csc_from_triplet, fortsparse_status_t, status_ok
    use milca_mhd_mesh, only: flux_mesh_t, flux_mesh_build
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t
    use milca_nested_disc, only: disc, nested_disc_set, nested_disc_point, nested_disc_evaluate, &
        nested_disc_position, nested_disc_deviation, nested_disc_field, nested_disc_current
    use milca_equilibrium_nonnested, only: free_b_field_t, nn_build, nn_factor_t, nn_factor, &
        nn_factor_solve_real, nn_factor_free
    use milca_nonnested_mapped, only: nn_map_t, nn_map_build
    use milca_nonnested_coupled, only: nc_problem_t, nc_trig, point_frame
    use milca_reduced_mhd, only: rm_layout_t, rm_layout, rm_jacobian
    implicit none
    private
    public :: rm_nested_state
    real(dp), parameter :: twopi = 2*acos(-1.0_dp)

contains
    subroutine rm_nested_state(eq, unit, rings, degree, modes, field, problem, map, x, status, message)
        !! eq has the magnetic field in units of unit [T] and lengths in m. rings: labels of the
        !! mesh. The caller sets the transport coefficients of problem, before or after.
        class(flux_equilibrium_t), intent(in), target :: eq
        real(dp), intent(in) :: unit, rings(:)
        integer, intent(in) :: degree, modes
        type(free_b_field_t), intent(out) :: field
        type(nc_problem_t), intent(inout) :: problem
        type(nn_map_t), intent(out), target :: map
        real(dp), allocatable, intent(out) :: x(:) ! u, j, p, Phi of rm_layout
        integer, intent(out) :: status
        character(*), intent(out) :: message
        type(flux_mesh_t) :: mesh
        type(nc_problem_t) :: vacuum
        type(rm_layout_t) :: lay
        type(csc_t) :: jac
        type(flux_point_t) :: point
        real(dp), allocatable :: table(:, :, :, :), load(:), zero(:), chi(:), nodes(:, :)
        real(dp) :: rho
        logical, allocatable :: fixed(:)
        integer :: b
        call nested_disc_set(eq, unit)
        message = 'the toroidal angle of the equilibrium is not the geometric one'
        status = merge(0, 1, disc%twist < 1.0e-8_dp)
        if (status /= 0) return
        message = 'the mesh on the flux surfaces is not valid'
        call flux_mesh_build(rings, 8, 4096, degree, nested_disc_point, mesh, status)
        if (status /= 0) return
        message = 'the finite elements could not be built'
        call nn_build(mesh, degree, modes, [disc%r0, 0.0_dp], 1.0_dp, disc%f, 1.0_dp, field, status)
        if (status /= 0) return
        call nn_map_build(field%fs, modes, max(4*modes + 1, 64), nested_disc_position, map, status)
        if (status /= 0) return
        message = 'the harmonics up to modes do not resolve the flux surfaces'
        status = merge(0, 1, nested_disc_deviation(field%fs, map, modes) < 1.0e-3_dp*disc%a)
        if (status /= 0) return

        message = 'the vacuum field inside the edge could not be computed'
        problem%map => map
        vacuum%map => map
        vacuum%g_par = 1; vacuum%g_perp = 1; vacuum%chi_par = 1; vacuum%chi_perp = 1
        vacuum%source => nothing
        vacuum%closure%drive = 'V'
        lay = rm_layout(field)
        allocate (zero(lay%n), source=0.0_dp)
        allocate (chi(lay%nv), fixed(lay%nv))
        call rm_jacobian(field, vacuum, zero, jac, status)
        if (status /= 0) return
        call tabulate(field, vacuum, modes, toroidal, table, status)
        if (status /= 0) return
        call weak_load(field, vacuum, modes, table, load, status)
        if (status /= 0) return
        fixed = .false.; fixed(1) = .true. ! the constant part of chi
        call solve(jac, lay%ip, lay%ip, fixed, -load, chi, status)
        if (status /= 0) return
        call gradient(field, vacuum, modes, chi, vacuum%background, status)
        if (status /= 0) return

        message = 'the field of the plasma current could not be represented'
        call rm_jacobian(field, vacuum, zero, jac, status)
        if (status /= 0) return
        call tabulate(field, vacuum, modes, plasma_moment, table, status)
        if (status /= 0) return
        call weak_load(field, vacuum, modes, table, load, status)
        if (status /= 0) return
        do b = 0, lay%nb - 1
            fixed(b*lay%n0 + 1:(b + 1)*lay%n0) = field%fs%sp(0)%bnd
        end do
        allocate (x(lay%n), source=0.0_dp)
        call solve(jac, lay%ij, lay%iu, fixed, load, x(lay%iu + 1:lay%iu + lay%nv), status)
        if (status /= 0) return
        message = 'the plasma current could not be represented'
        call tabulate(field, vacuum, modes, plasma_current, table, status)
        if (status /= 0) return
        call weak_load(field, vacuum, modes, table, load, status)
        if (status /= 0) return
        fixed = .false.
        call solve(jac, lay%ij, lay%ij, fixed, load, x(lay%ij + 1:lay%ij + lay%nv), status)
        if (status /= 0) return
        call meridian_lagrange_nodes(field%fs, nodes)
        do b = 1, lay%n0
            call nested_disc_evaluate(nodes(:, b), 0.0_dp, point, rho)
            x(lay%ip + b) = point%p*unit**2
        end do
        call move_alloc(vacuum%background, problem%background)
        message = ''
    end subroutine rm_nested_state

    subroutine toroidal(x, phi, xp, bv, v)
        ! F grad phi at the physical point xp
        real(dp), intent(in) :: x(2), phi, xp(2), bv(3)
        real(dp), intent(out) :: v(4)
        v = [0.0_dp, 0.0_dp, disc%f/xp(1), 0.0_dp] + 0*(x(1) + phi + bv(1))
    end subroutine

    subroutine plasma_moment(x, phi, xp, bv, v)
        ! B_v x B
        real(dp), intent(in) :: x(2), phi, xp(2), bv(3)
        real(dp), intent(out) :: v(4)
        type(flux_point_t) :: p
        real(dp) :: rho
        call nested_disc_evaluate(x, phi, p, rho)
        ! The components (R, phi, Z) are right handed.
        v = [0.0_dp, cross(bv + [0.0_dp, disc%f/xp(1), 0.0_dp], nested_disc_field(p, phi))]
    end subroutine

    subroutine plasma_current(x, phi, xp, bv, v)
        ! -J.B_v
        real(dp), intent(in) :: x(2), phi, xp(2), bv(3)
        real(dp), intent(out) :: v(4)
        v = 0
        v(1) = -dot_product(bv + [0.0_dp, disc%f/xp(1), 0.0_dp], nested_disc_current(x, phi))
    end subroutine

    subroutine tabulate(field, problem, modes, sample, table, status)
        ! sample at the quadrature points of rm_residual
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: problem
        integer, intent(in) :: modes
        interface
            subroutine sample(x, phi, xp, bv, v)
                import :: dp
                real(dp), intent(in) :: x(2), phi, xp(2), bv(3)
                real(dp), intent(out) :: v(4) ! factors of v and grad v
            end subroutine
        end interface
        real(dp), allocatable, intent(out) :: table(:, :, :, :)
        integer, intent(out) :: status
        real(dp) :: val(field%fs%nl0), grad(2, field%fs%nl0), xq(2), wq, phi, pb(3, 3), pg(3, 3), &
            volume, xp(2), bv(3)
        integer :: t, q, j, nphi, st
        nphi = 4*modes + 1
        allocate (table(4, nphi, field%fs%nq, field%fs%mm%topology%n_triangles))
        status = 0
        !$omp parallel do default(shared) private(q, j, val, grad, xq, wq, phi, pb, pg, volume, xp, &
        !$omp& bv, st) reduction(max:status) schedule(dynamic, 4)
        do t = 1, size(table, 4)
            do q = 1, field%fs%nq
                call meridian_qgrad(field%fs, t, q, xq, wq, val, grad, st)
                status = max(status, abs(st))
                do j = 1, nphi
                    phi = twopi*(j - 1)/nphi
                    call point_frame(field, problem, t, val, grad, xq, phi, pb, pg, volume, xp, st)
                    status = max(status, abs(st))
                    bv = 0
                    if (allocated(problem%background)) bv = problem%background(:, j, q, t)
                    call sample(xq, phi, xp, bv, table(:, j, q, t))
                end do
            end do
        end do
        !$omp end parallel do
    end subroutine tabulate

    subroutine weak_load(field, problem, modes, table, load, status)
        ! <(v, grad v), table> for the test functions v of all harmonics
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: problem
        integer, intent(in) :: modes
        real(dp), intent(in) :: table(:, :, :, :)
        real(dp), allocatable, intent(out) :: load(:)
        integer, intent(out) :: status
        real(dp) :: val(field%fs%nl0), grad(2, field%fs%nl0), xq(2), wq, phi, pb(3, 3), pg(3, 3), &
            volume, xp(2), tr(2*modes + 1), dtr(2*modes + 1), v(3), w
        integer :: t, q, j, b, n0
        n0 = field%fs%n0
        allocate (load(n0*(2*modes + 1)), source=0.0_dp)
        do t = 1, size(table, 4)
            do q = 1, field%fs%nq
                call meridian_qgrad(field%fs, t, q, xq, wq, val, grad, status)
                if (status /= 0) return
                do j = 1, size(table, 2)
                    phi = twopi*(j - 1)/size(table, 2)
                    call point_frame(field, problem, t, val, grad, xq, phi, pb, pg, volume, xp, status)
                    if (status /= 0) return
                    call nc_trig(modes, phi, tr, dtr)
                    w = wq*volume/size(table, 2)
                    v = w*matmul(table(2:, j, q, t), pg)
                    do b = 0, 2*modes
                        associate (at => b*n0 + field%fs%sp(0)%dof(:, t))
                            load(at) = load(at) + tr(b + 1)*(w*table(1, j, q, t)*val + v(1)*grad(1, :) + v(3)*grad(2, :)) &
                                + dtr(b + 1)*v(2)*val/xq(1)
                        end associate
                    end do
                end do
            end do
        end do
    end subroutine weak_load

    subroutine gradient(field, problem, modes, f, table, status)
        ! grad f at the quadrature points, components (R, phi, Z)
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: problem
        integer, intent(in) :: modes
        real(dp), intent(in) :: f(:)
        real(dp), allocatable, intent(out) :: table(:, :, :, :)
        integer, intent(out) :: status
        real(dp) :: val(field%fs%nl0), grad(2, field%fs%nl0), xq(2), wq, phi, pb(3, 3), pg(3, 3), &
            volume, xp(2), tr(2*modes + 1), dtr(2*modes + 1), local(field%fs%nl0, 2*modes + 1), g(3)
        integer :: t, q, j, b
        allocate (table(3, 4*modes + 1, field%fs%nq, field%fs%mm%topology%n_triangles))
        do t = 1, size(table, 4)
            do b = 0, 2*modes
                local(:, b + 1) = f(b*field%fs%n0 + field%fs%sp(0)%dof(:, t))
            end do
            do q = 1, field%fs%nq
                call meridian_qgrad(field%fs, t, q, xq, wq, val, grad, status)
                if (status /= 0) return
                do j = 1, size(table, 2)
                    phi = twopi*(j - 1)/size(table, 2)
                    call point_frame(field, problem, t, val, grad, xq, phi, pb, pg, volume, xp, status)
                    if (status /= 0) return
                    call nc_trig(modes, phi, tr, dtr)
                    g = [dot_product(grad(1, :), matmul(local, tr)), dot_product(val, matmul(local, dtr))/xq(1), &
                        dot_product(grad(2, :), matmul(local, tr))]
                    table(:, j, q, t) = matmul(pg, g)
                end do
            end do
        end do
    end subroutine gradient

    subroutine solve(a, row, col, fixed, load, y, status)
        ! The symmetric block of a after row and col, with y = 0 where fixed
        type(csc_t), intent(in) :: a
        integer, intent(in) :: row, col
        logical, intent(in) :: fixed(:)
        real(dp), intent(in) :: load(:)
        real(dp), intent(out) :: y(:)
        integer, intent(out) :: status
        type(csc_t) :: block
        type(nn_factor_t) :: factor
        type(fortsparse_status_t) :: st
        integer, allocatable :: rows(:), cols(:)
        real(dp), allocatable :: val(:), rhs(:)
        integer :: n, i, p, count
        n = size(fixed); count = 0; status = 1
        associate (total => a%col_ptr(col + n + 1) - a%col_ptr(col + 1))
            allocate (rows(total), cols(total), val(total))
        end associate
        do i = 1, n
            do p = a%col_ptr(col + i), a%col_ptr(col + i + 1) - 1
                if (a%row_idx(p) <= row .or. a%row_idx(p) > row + n) cycle
                count = count + 1
                rows(count) = a%row_idx(p) - row; cols(count) = i; val(count) = a%val(p)
            end do
        end do
        call csc_from_triplet(n, n, rows(:count), cols(:count), val(:count), block, st)
        if (.not. status_ok(st)) return
        call nn_factor(block, fixed, factor, status)
        if (status /= 0) return
        rhs = merge(0.0_dp, load, fixed)
        call nn_factor_solve_real(factor, rhs, y, status)
        call nn_factor_free(factor)
    end subroutine solve

    real(dp) function nothing(x)
        real(dp), intent(in) :: x(2)
        nothing = 0*x(1)
    end function

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function
end module milca_reduced_state
