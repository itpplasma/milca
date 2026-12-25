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
    use milca_ideal_flux_leaves, only: flux_jets_array
    use milca_equilibrium_nonnested, only: free_b_field_t, nn_build, nn_factor_t, nn_factor, &
        nn_factor_solve_real, nn_factor_free
    use milca_nonnested_mapped, only: nn_map_t, nn_map_build
    use milca_nonnested_coupled, only: nc_problem_t, nc_trig, point_frame
    use milca_reduced_mhd, only: rm_layout_t, rm_layout, rm_jacobian
    implicit none
    private
    public :: rm_nested_state
    real(dp), parameter :: twopi = 2*acos(-1.0_dp)

    ! The equilibrium on the reference disc of centre r0 and radius a. turn is the sense of theta
    ! in the plane (R, Z), sense that of the toroidal field, which is positive in the solver.
    type :: disc_t
        class(flux_equilibrium_t), pointer :: eq => null()
        real(dp) :: unit = 1, r0 = 0, a = 0, turn = 1, sense = 1, f = 0
        real(dp) :: twist = 0 ! largest difference of zeta and the geometric angle [rad]
    end type disc_t
    type(disc_t) :: disc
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
        disc = reference(eq, unit)
        message = 'the toroidal angle of the equilibrium is not the geometric one'
        status = merge(0, 1, disc%twist < 1.0e-8_dp)
        if (status /= 0) return
        message = 'the mesh on the flux surfaces is not valid'
        call flux_mesh_build(rings, 8, 4096, degree, on_disc, mesh, status)
        if (status /= 0) return
        message = 'the finite elements could not be built'
        call nn_build(mesh, degree, modes, [disc%r0, 0.0_dp], 1.0_dp, disc%f, 1.0_dp, field, status)
        if (status /= 0) return
        call nn_map_build(field%fs, modes, max(4*modes + 1, 64), position, map, status)
        if (status /= 0) return
        message = 'the harmonics up to modes do not resolve the flux surfaces'
        status = merge(0, 1, deviation(field, map, modes) < 1.0e-3_dp*disc%a)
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
            call at_disc(nodes(:, b), 0.0_dp, point, rho)
            x(lay%ip + b) = point%p*unit**2
        end do
        call move_alloc(vacuum%background, problem%background)
        message = ''
    end subroutine rm_nested_state

    function reference(eq, unit) result(d)
        class(flux_equilibrium_t), intent(in), target :: eq
        real(dp), intent(in) :: unit
        type(disc_t) :: d
        integer, parameter :: nt = 128, nz = 128
        type(flux_point_t) :: p
        real(dp) :: area, g, b(3), jac
        integer :: i, j
        d%eq => eq; d%unit = unit
        area = 0; g = 0
        do j = 1, nz
            do i = 1, nt
                call eq%evaluate(1.0_dp, twopi*i/nt, twopi*j/nz, p)
                associate (r => norm2(p%x(1:2)))
                    d%r0 = d%r0 + r/(nt*nz)
                    area = area + twopi*r*p%xu(3, 2)/(nt*nz)
                    d%twist = max(d%twist, norm2(p%x(1:2)/r - [cos(twopi*j/nz), sin(twopi*j/nz)]))
                end associate
                jac = dot_product(p%xu(:, 1), cross(p%xu(:, 2), p%xu(:, 3)))
                b = p%psi1/jac*((p%iota - p%lam(2))*p%xu(:, 2) + (1 + p%lam(1))*p%xu(:, 3))
                g = g + unit*dot_product(b, p%xu(:, 3))/(nt*nz)
            end do
        end do
        d%a = sqrt(abs(area)/(twopi/2)); d%turn = sign(1.0_dp, area)
        d%f = abs(g); d%sense = sign(1.0_dp, g)
    end function reference

    subroutine on_disc(u, theta, x)
        real(dp), intent(in) :: u, theta
        real(dp), intent(out) :: x(2)
        x = [disc%r0 + disc%a*u*cos(theta), disc%a*u*sin(theta)]
    end subroutine

    subroutine at_disc(x, phi, p, rho)
        ! The equilibrium at the image of the point x of the disc
        real(dp), intent(in) :: x(2), phi
        type(flux_point_t), intent(out) :: p
        real(dp), intent(out) :: rho
        rho = min(1.0_dp, max(1.0e-6_dp, hypot(x(1) - disc%r0, x(2))/disc%a))
        call disc%eq%evaluate(rho, disc%turn*atan2(x(2), x(1) - disc%r0), phi, p)
    end subroutine

    subroutine position(x, phi, y)
        real(dp), intent(in) :: x(2), phi
        real(dp), intent(out) :: y(2)
        type(flux_point_t) :: p
        real(dp) :: rho
        call at_disc(x, phi, p, rho)
        y = [norm2(p%x(1:2)), p%x(3)]
    end subroutine

    real(dp) function deviation(field, map, modes) result(d)
        ! Largest distance of the mapped nodes from the surfaces between the planes of the map
        type(free_b_field_t), intent(in) :: field
        type(nn_map_t), intent(in) :: map
        integer, intent(in) :: modes
        real(dp), allocatable :: nodes(:, :)
        real(dp) :: tr(2*modes + 1), dtr(2*modes + 1), y(2), phi
        integer :: i, j
        call meridian_lagrange_nodes(field%fs, nodes)
        d = 0
        do j = 1, 7
            phi = twopi*j/7.3_dp
            call nc_trig(modes, phi, tr, dtr)
            do i = 1, field%fs%n0
                call position(nodes(:, i), phi, y)
                d = max(d, norm2(nodes(:, i) + matmul(map%d(i, :, :), tr) - y))
            end do
        end do
    end function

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
        real(dp) :: rho, b(3)
        call at_disc(x, phi, p, rho)
        b = p%psi1/dot_product(p%xu(:, 1), cross(p%xu(:, 2), p%xu(:, 3))) &
            *((p%iota - p%lam(2))*p%xu(:, 2) + (1 + p%lam(1))*p%xu(:, 3))
        ! The components (R, phi, Z) are right handed.
        v = [0.0_dp, cross(bv + [0.0_dp, disc%f/xp(1), 0.0_dp], turned(b, phi))]
    end subroutine

    subroutine plasma_current(x, phi, xp, bv, v)
        ! -J.B_v
        real(dp), intent(in) :: x(2), phi, xp(2), bv(3)
        real(dp), intent(out) :: v(4)
        type(flux_point_t) :: p
        real(dp) :: rho, y(2), jac, b(3), g(3, 3), q(3), t(12, 12)
        y = x - [disc%r0, 0.0_dp]
        ! Second derivatives of a splined equilibrium are too inaccurate next to the axis.
        if (norm2(y) < 1.0e-2_dp*disc%a) y = [1.0e-2_dp*disc%a, 0.0_dp]
        call at_disc(y + [disc%r0, 0.0_dp], phi, p, rho)
        call flux_jets_array(p%xu, p%xuu, p%psi1, p%psi2, p%iota, p%iota1, p%pp, p%lam, jac, b, g, q, t)
        v = 0
        v(1) = -dot_product(bv + [0.0_dp, disc%f/xp(1), 0.0_dp], &
            turned([g(3, 2) - g(2, 3), g(1, 3) - g(3, 1), g(2, 1) - g(1, 2)], phi))
    end subroutine

    pure function turned(b, phi) result(c)
        ! Components (R, phi, Z) in T and m, with a positive toroidal field, of a Cartesian vector
        real(dp), intent(in) :: b(3), phi
        real(dp) :: c(3)
        c = disc%sense*disc%unit*[b(1)*cos(phi) + b(2)*sin(phi), b(2)*cos(phi) - b(1)*sin(phi), b(3)]
    end function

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
