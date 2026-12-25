module milca_nonnested_exterior
    !! NN2 on a coil-free toroidal interior with a full 3D exterior response.
    !! B = B_coil - grad u outside Gamma_c, with single-valued u: zero net
    !! toroidal plasma current. nn_attach_exterior_nystrom adds the harmonic
    !! field of a net current.
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortfem_parametric_laplace_bem_3d, only: bem_surface_t, bem_operators_t, &
                                   bem_exterior_dtn_t, build_exterior_dtn, assignment(=)
    use fortfem_parametric_bem_high_order, only: bem_pair_options_t, &
        bem_pair_report_t, assemble_parametric_bem_p2, assemble_parametric_bem_p2_circulant
    use fortfem_bem_circulant, only: bem_circulant_t, circulant_matrix_t, &
        build_circulant_exterior_dtn
    use fortfem_triangle_duffy_quadrature, only: triangle_duffy_quadrature
    use fortfem_toroidal_nystrom, only: toroidal_nystrom_t, toroidal_nystrom_build, &
        toroidal_nystrom_exterior_neumann, TNYS_OK
    use fortfem_generated_bem_frame, only: bem_frame
    use fortfem_meridian_feec_n, only: meridian_qpoint, meridian_point_basis
    use fortfem_meridian_fourier_curl, only: meridian_fourier_curl
    use fortnum_linalg, only: dense_solve
    use fortnum_quadrature, only: gauss_legendre_ab
    use fortsparse, only: csc_t, csc_matvec, csc_transpose, csc_from_triplet, &
                          fortsparse_status_t, status_ok
    use milca_equilibrium_chart, only: cylindrical_chart_t
    use milca_triangle_basis, only: triangle_basis_jet
    use milca_mhd_mesh, only: flux_mesh_ring_edge, flux_mesh_geometry
    use milca_equilibrium_nonnested, only: free_b_field_t
    use milca_nonnested_mapped, only: nn_map_t
    use milca_nonnested_coupled, only: nc_problem_t, nc_layout_t, nc_layout, nc_trig, &
        nc_validate
    use milca_coils_3d, only: coil_set_t, coil_set_b_cart
    use milca_island_leaves, only: biot_savart_integrand
    implicit none
    private
    public :: nn_exterior_t, nn_attach_exterior, nn_exterior_trace
    public :: nn_attach_exterior_operators, nn_attach_exterior_mapped
    public :: nn_attach_exterior_nystrom
    real(dp), parameter :: pi = acos(-1.0_dp)
    type :: nn_exterior_t
        type(bem_exterior_dtn_t) :: dtn
        real(dp), allocatable :: normal_map(:, :), coil_normal(:), potential_map(:, :)
        real(dp), allocatable :: flux_pairing(:, :)
        ! mu0 times the net toroidal current of the plasma is current_row . a, a the
        ! coefficients of A at magnetic_dofs (nn_attach_exterior_nystrom).
        real(dp), allocatable :: current_row(:)
        integer, allocatable :: magnetic_dofs(:)
        integer :: panels = 0, trace_dofs = 0, flux_dofs = 0
        integer(int64) :: operator_bytes = 0
        real(dp) :: assembly_seconds = 0, dtn_seconds = 0, coupling_seconds = 0
    end type
    type, extends(bem_surface_t) :: coupling_surface_t
        real(dp), allocatable :: edge(:, :, :), parameters(:, :, :)
        integer, allocatable :: panel_edge(:), triangles(:)
        integer :: order = 0
        ! With a map: (R, Z) displacement of the wall at the k0 + 1 equispaced
        ! nodes of each boundary edge, per real Fourier block of the map
        ! (0, cos n P phi, sin n P phi), exact for the V0 trace of degree k0.
        logical :: mapped = .false.
        integer :: k0 = 0, map_modes = 0, map_period = 1
        real(dp), allocatable :: disp(:, :, :, :) ! (2, 0:k0, 0:2 map_modes, edge)
    contains
        procedure :: evaluate => surface_evaluate
    end type
contains
    pure subroutine edge_basis(order, t, w, dw)
        integer, intent(in) :: order
        real(dp), intent(in) :: t
        real(dp), intent(out) :: w(0:order), dw(0:order)
        real(dp) :: values(10), gradient(2, 10)
        integer :: index(4), nloc
        nloc = 6; index = [1, 4, 2, 0]
        if (order == 3) then
            nloc = 10; index = [1, 4, 5, 2]
        end if
        call triangle_basis_jet([t, 0.0_dp], values(:nloc), gradient(:, :nloc))
        w = values(index(:order + 1)); dw = gradient(1, index(:order + 1))
    end subroutine

    pure subroutine surface_evaluate(self, panel, uv, x, a, b, status)
        class(coupling_surface_t), intent(in) :: self
        integer, intent(in) :: panel
        real(dp), intent(in) :: uv(2)
        real(dp), intent(out) :: x(3), a(3), b(3)
        integer, intent(out) :: status
        real(dp) :: p(2), deriv(2, 2)
        deriv(:, 1) = self%parameters(:, 2, panel) - self%parameters(:, 1, panel)
        deriv(:, 2) = self%parameters(:, 3, panel) - self%parameters(:, 1, panel)
        p = self%parameters(:, 1, panel) + matmul(deriv, uv)
        call edge_point(self, self%panel_edge(panel), p, deriv, x, a, b)
        status = 0
    end subroutine

    pure subroutine edge_point(self, e, p, deriv, x, a, b)
        ! Cartesian point x of edge e at p = (s, phi) and the derivatives
        ! a, b along the parameter directions deriv(:, 1), deriv(:, 2).
        class(coupling_surface_t), intent(in) :: self
        integer, intent(in) :: e
        real(dp), intent(in) :: p(2), deriv(2, 2)
        real(dp), intent(out) :: x(3), a(3), b(3)
        type(cylindrical_chart_t) :: chart
        real(dp) :: q(3), qd(3, 2), w(0:3), dw(0:3)
        real(dp) :: d1(3, 3), d2(3, 3, 3), d3(3, 3, 3, 3)
        integer :: k
        call edge_basis(self%order, p(1), w(:self%order), dw(:self%order))
        q(:2) = matmul(self%edge(:, :, e), w(:self%order)); q(3) = p(2)
        do k = 1, 2
            qd(:2, k) = matmul(self%edge(:, :, e), dw(:self%order))*deriv(1, k)
            qd(3, k) = deriv(2, k)
        end do
        if (self%mapped) call displace(self, e, p, q, qd, deriv)
        call chart%jet(q, x, d1, d2, d3)
        a = matmul(d1, qd(:, 1)); b = matmul(d1, qd(:, 2))
    end subroutine

    pure subroutine displace(self, e, p, q, qd, deriv)
        ! Adds the map displacement u(s, phi) of edge e to the reference
        ! point q = (R, Z, phi) and its parameter derivatives qd.
        class(coupling_surface_t), intent(in) :: self
        integer, intent(in) :: e
        real(dp), intent(in) :: p(2), deriv(2, 2)
        real(dp), intent(inout) :: q(3), qd(3, 2)
        real(dp) :: l(0:self%k0), dl(0:self%k0), tr(0:2*self%map_modes)
        real(dp) :: dtr(0:2*self%map_modes), c(2), cp(2), u(2), us(2), up(2), a
        integer :: i, n, k
        call lagrange_equispaced(self%k0, p(1), l, dl)
        tr(0) = 1; dtr(0) = 0
        do n = 1, self%map_modes
            a = n*self%map_period*p(2)
            tr(2*n - 1) = cos(a); tr(2*n) = sin(a)
            dtr(2*n - 1) = -n*self%map_period*sin(a); dtr(2*n) = n*self%map_period*cos(a)
        end do
        u = 0; us = 0; up = 0
        do i = 0, self%k0
            c = matmul(self%disp(:, i, :, e), tr); cp = matmul(self%disp(:, i, :, e), dtr)
            u = u + l(i)*c; us = us + dl(i)*c; up = up + l(i)*cp
        end do
        q(:2) = q(:2) + u
        do k = 1, 2
            qd(:2, k) = qd(:2, k) + us*deriv(1, k) + up*deriv(2, k)
        end do
    end subroutine

    pure subroutine lagrange_equispaced(k, s, l, dl)
        ! Lagrange basis on the nodes i/k, i = 0..k, and its derivative.
        integer, intent(in) :: k
        real(dp), intent(in) :: s
        real(dp), intent(out) :: l(0:k), dl(0:k)
        real(dp) :: t
        integer :: i, j, m
        do i = 0, k
            l(i) = 1; dl(i) = 0
            do j = 0, k
                if (j == i) cycle
                l(i) = l(i)*(s - real(j, dp)/k)/(real(i - j, dp)/k)
                t = 1/(real(i - j, dp)/k)
                do m = 0, k
                    if (m == i .or. m == j) cycle
                    t = t*(s - real(m, dp)/k)/(real(i - m, dp)/k)
                end do
                dl(i) = dl(i) + t
            end do
        end do
    end subroutine

    subroutine make_surface(field, nphi, surface, faces, status, map)
        ! The outer ring edges swept through nphi planes of the full turn;
        ! with map, the wall follows the discrete map of the box.
        type(free_b_field_t), intent(in) :: field
        integer, intent(in) :: nphi
        type(coupling_surface_t), intent(out) :: surface
        integer, allocatable, intent(out) :: faces(:, :)
        integer, intent(out) :: status
        type(nn_map_t), intent(in), optional :: map
        real(dp) :: p0, p1, th0, th1, x(2), jac(2, 2)
        real(dp), allocatable :: v0(:, :)
        integer :: ne, nf, e, j, p, i, t, after, next, ids(4), order, b, k0
        status = 1
        order = field%mesh%mm%geo_order
        if (order < 2 .or. order > 3 .or. nphi < 4) return
        if (field%mesh%tlast(1) == 0) return ! no internal conductor boundary
        ne = field%mesh%nth(field%mesh%nring); nf = 2*ne*nphi
        surface%order = order
        allocate (surface%edge(2, 0:order, ne), surface%parameters(2, 3, nf), &
                  surface%panel_edge(nf), surface%triangles(ne), faces(3, nf))
        do e = 1, ne
            call flux_mesh_ring_edge(field%mesh, field%mesh%nring, e, t, th0, th1)
            surface%triangles(e) = t
            do i = 0, order
                call flux_mesh_geometry(field%mesh, t, real(i, dp)/order, &
                    0.0_dp, x, jac)
                surface%edge(:, i, e) = x
            end do
        end do
        if (present(map)) then
            if (.not. allocated(map%d) .or. allocated(map%chart)) return
            k0 = field%fs%k0
            surface%mapped = .true.; surface%k0 = k0
            surface%map_modes = map%modes; surface%map_period = map%period
            allocate (surface%disp(2, 0:k0, 0:2*map%modes, ne), v0(3, field%fs%nl0))
            do e = 1, ne
                t = surface%triangles(e)
                do i = 0, k0
                    call meridian_point_basis(field%fs, field%pb, 0, t, &
                        real(i, dp)/k0, 0.0_dp, x, v0, status)
                    if (status /= 0) return
                    do b = 0, 2*map%modes
                        surface%disp(:, i, b, e) = matmul(v0(1, :), &
                            map%d(field%fs%sp(0)%dof(:, t), :, b))
                    end do
                end do
            end do
            status = 1
        end if
        p = 0
        do j = 1, nphi
            after = mod(j, nphi) + 1
            p0 = 2*pi*(j - 1)/nphi; p1 = 2*pi*j/nphi
            do e = 1, ne
                next = mod(e, ne) + 1
                ids = [e + (j - 1)*ne, e + (after - 1)*ne, &
                       next + (j - 1)*ne, next + (after - 1)*ne]
                p = p + 1; faces(:, p) = ids([1, 2, 3]); surface%panel_edge(p) = e
                surface%parameters(:, :, p) = &
                    reshape([0.0_dp, p0, 0.0_dp, p1, 1.0_dp, p0], [2, 3])
                p = p + 1; faces(:, p) = ids([2, 4, 3]); surface%panel_edge(p) = e
                surface%parameters(:, :, p) = &
                    reshape([0.0_dp, p1, 1.0_dp, p1, 1.0_dp, p0], [2, 3])
            end do
        end do
        status = 0
    end subroutine

    subroutine nn_attach_exterior(field, problem, coils, currents, nphi, degree, &
                                  options, exterior, report, status)
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(inout) :: problem
        type(coil_set_t), intent(in) :: coils
        real(dp), intent(in) :: currents(:)
        integer, intent(in) :: nphi, degree
        type(bem_pair_options_t), intent(in) :: options
        type(nn_exterior_t), intent(out) :: exterior
        type(bem_pair_report_t), intent(out) :: report
        integer, intent(out) :: status
        type(coupling_surface_t) :: surface
        type(bem_operators_t) :: op
        type(csc_t) :: curl, ct
        type(fortsparse_status_t) :: sparse_status
        type(nc_layout_t) :: lay
        real(dp), allocatable :: moment(:, :), normal(:, :), steklov(:, :), load(:)
        real(dp), allocatable :: coil_normal(:)
        integer, allocatable :: faces(:, :), td(:, :), fd(:, :)
        integer :: j, p, n
        integer(int64) :: tick0, tick1, rate
        status = 1; report = bem_pair_report_t()
        if (.not. allocated(field%b)) return
        if (allocated(problem%coil_drive)) return
        if (allocated(problem%floating)) return
        if (problem%closure%drive /= 'I_phi') return
        if (abs(problem%current) > 0 .or. nphi <= 2*ubound(field%b, 2)) return
        if (size(currents) /= coils%ncoil .or. degree < 2) return
        if (.not. all(ieee_is_finite(currents))) return
        call make_surface(field, nphi, surface, faces, status)
        if (status /= 0) return
        call system_clock(tick0, rate)
        call assemble_parametric_bem_p2(surface, faces, options, op, td, fd, &
                                        report, status)
        call system_clock(tick1)
        exterior%assembly_seconds = real(tick1 - tick0, dp)/rate
        if (status /= 0) return
        call system_clock(tick0)
        call build_exterior_dtn(op, exterior%dtn, status)
        if (status /= 0) return
        call exterior%dtn%matrix(steklov, status)
        if (status /= 0) return
        call system_clock(tick1)
        exterior%dtn_seconds = real(tick1 - tick0, dp)/rate
        exterior%flux_pairing = transpose(op%mass)
        exterior%panels = size(faces, 2); exterior%trace_dofs = size(op%w, 1)
        exterior%flux_dofs = size(op%v, 1)
        exterior%operator_bytes = 8_int64*(size(op%v, kind=int64) &
                               + size(op%k, kind=int64) + size(op%adjoint, kind=int64) &
                                   + size(op%w, kind=int64) + size(op%mass, kind=int64))
        call system_clock(tick0)
        lay = nc_layout(field)
        call trace_moments(field, surface, td, coils, currents, degree, &
                           moment, coil_normal, status)
        if (status /= 0) return
        call meridian_fourier_curl(field%fs, lay%modes, curl, status)
        if (status /= 0) return
        n = size(steklov, 1)
        allocate (normal(n, lay%na)); normal = 0
        !$omp parallel do default(shared) private(j, p) schedule(static)
        do j = 1, lay%na
            do p = curl%col_ptr(j), curl%col_ptr(j + 1) - 1
                normal(:, j) = normal(:, j) + curl%val(p)*moment(:, curl%row_idx(p))
            end do
        end do
        !$omp end parallel do
        deallocate (moment)
        call volume_coil_load(field, coils, currents, nphi, load, status)
        if (status /= 0) return
        call csc_transpose(curl, ct, sparse_status)
        status = 1
        if (.not. status_ok(sparse_status)) return
        load = csc_matvec(ct, load)
        call nn_attach_exterior_operators(field, problem, steklov, normal, &
            coil_normal, load, exterior, status)
        if (status /= 0) return
        call system_clock(tick1)
        exterior%coupling_seconds = real(tick1 - tick0, dp)/rate
        status = 0
    end subroutine

    subroutine nn_attach_exterior_mapped(field, problem, map, nphi, degree, options, &
                                         exterior, report, status)
        ! Free boundary of the field of the plasma currents in a mapped box
        ! of field period P, the coil field being a separate background
        ! (problem%background): it cancels from both interface conditions, so
        ! the exterior carries no coil drive. The wall is the image of the
        ! outer ring under the discrete map, nphi planes per period. For a
        ! P-periodic trace only harmonic k = 0 of the block-circulant Steklov
        ! map enters, S0 = sum_s S(s), and the full-turn energy is P times the
        ! sector energy: H = P T1^T S0^-1 T1/(2 pi), T1 the sector moments.
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(inout) :: problem
        type(nn_map_t), intent(in) :: map
        integer, intent(in) :: nphi, degree
        type(bem_pair_options_t), intent(in) :: options
        type(nn_exterior_t), intent(out) :: exterior
        type(bem_pair_report_t), intent(out) :: report
        integer, intent(out) :: status
        type(coupling_surface_t) :: wall, reference
        type(bem_circulant_t) :: op
        type(circulant_matrix_t) :: steklov
        type(csc_t) :: curl
        type(nc_layout_t) :: lay
        real(dp), allocatable :: moment(:, :), normal(:, :), s0(:, :), drive(:), zero(:)
        integer, allocatable :: faces(:, :), td(:, :), fd(:, :), rows(:)
        integer :: per, j, p, n, r
        integer(int64) :: tick0, tick1, rate
        status = 1; report = bem_pair_report_t()
        if (.not. allocated(field%b)) return
        if (allocated(problem%coil_drive) .or. allocated(problem%floating)) return
        if (problem%closure%drive /= 'I_phi' .or. abs(problem%current) > 0) return
        if (nphi <= 2*ubound(field%b, 2) .or. degree < 2) return
        per = field%period
        if (map%period /= per) return
        call make_surface(field, per*nphi, wall, faces, status, map)
        if (status /= 0) return
        call make_surface(field, per*nphi, reference, faces, status)
        if (status /= 0) return
        call system_clock(tick0, rate)
        call assemble_parametric_bem_p2_circulant(wall, faces, per, options, op, &
            td, fd, report, status)
        call system_clock(tick1)
        exterior%assembly_seconds = real(tick1 - tick0, dp)/rate
        if (status /= 0) return
        call system_clock(tick0)
        call build_circulant_exterior_dtn(op, steklov, status)
        if (status /= 0) return
        s0 = sum(steklov%blocks, dim=3)
        call system_clock(tick1)
        exterior%dtn_seconds = real(tick1 - tick0, dp)/rate
        n = size(s0, 1)
        exterior%panels = size(faces, 2); exterior%trace_dofs = n
        allocate (rows(maxval(steklov%row_dofs)))
        do r = 1, size(steklov%row_dofs, 2)
            rows(steklov%row_dofs(:, r)) = [(j, j=1, n)]
        end do
        call system_clock(tick0)
        lay = nc_layout(field)
        call trace_moments(field, reference, td, degree=degree, moment=moment, &
            coil_normal=drive, status=status, rows=rows)
        if (status /= 0) return
        moment = moment/per
        call meridian_fourier_curl(field%fs, lay%modes, curl, status, per)
        if (status /= 0) return
        allocate (normal(n, lay%na)); normal = 0
        !$omp parallel do default(shared) private(j, p) schedule(static)
        do j = 1, lay%na
            do p = curl%col_ptr(j), curl%col_ptr(j + 1) - 1
                normal(:, j) = normal(:, j) + curl%val(p)*moment(:, curl%row_idx(p))
            end do
        end do
        !$omp end parallel do
        deallocate (moment)
        allocate (zero(lay%na)); zero = 0
        call nn_attach_exterior_operators(field, problem, s0/per, normal, &
            drive, zero, exterior, status)
        if (status /= 0) return
        call system_clock(tick1)
        exterior%coupling_seconds = real(tick1 - tick0, dp)/rate
    end subroutine

    subroutine nn_attach_exterior_nystrom(field, problem, wall, nt, np, exterior, &
                                          status, order)
        ! The free boundary of nn_attach_exterior_mapped with the exterior of
        ! the smooth wall by the high-order Nystrom method of FortFEM.
        ! wall(3, nt np) is the wall on the grid of one field period P,
        ! point i + (j - 1) nt at theta_i = 2 pi (i - 1)/nt, the polar angle
        ! of the outer ring of the mesh, and phi_j = 2 pi (j - 1)/(np P).
        ! With f the normal flux of curl A per d theta d phi, J the area
        ! element and A = (1/2 - K)^-1 S the exterior Neumann-to-Dirichlet
        ! map (u = -A du/dn), the full-turn energy integral of |grad u|^2 is
        ! P h_t h_z f^T A J^-1 f, so H = P h_t h_z sym(F^T A J^-1 F)/(2 pi).
        ! A net toroidal current of the plasma adds the exterior field c h of
        ! nonzero circulation about the torus, h tangential to the wall and
        ! orthogonal to every grad u. With d(A) = int B.h and L = int |h|^2 its
        ! energy is d(A)^2/L, which H takes as d d^T/(2 pi L).
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(inout) :: problem
        real(dp), intent(in) :: wall(:, :)
        integer, intent(in) :: nt, np
        type(nn_exterior_t), intent(out) :: exterior
        integer, intent(out) :: status
        integer, intent(in), optional :: order
        type(coupling_surface_t) :: reference
        type(toroidal_nystrom_t) :: op
        type(csc_t) :: curl
        type(nc_layout_t) :: lay
        real(dp), allocatable :: g(:, :), tr(:, :), normal(:, :), column(:), u(:, :)
        real(dp), allocatable :: h(:, :), zero(:), chi(:), loop(:), d_h(:)
        real(dp) :: circulation, inductance
        integer, allocatable :: faces(:, :), ids(:), slot(:)
        logical, allocatable :: mask(:), touched(:)
        integer :: per, j, p, n, count, failure, st, nb2, r, bk, d, l
        integer(int64) :: tick0, tick1, rate
        problem%net_current = .true.
        call admissible(field, problem, status)
        if (status /= 0) return
        status = 1
        per = field%period
        if (size(wall, 1) /= 3 .or. size(wall, 2) /= nt*np) return
        ! np P points per turn resolve the toroidal harmonics n P, n <= modes.
        if (np <= 2*ubound(field%b, 2)) return
        call make_surface(field, 4, reference, faces, status)
        if (status /= 0) return
        call system_clock(tick0, rate)
        call toroidal_nystrom_build(op, wall, nt, np, per, status, order=order)
        call system_clock(tick1)
        exterior%assembly_seconds = real(tick1 - tick0, dp)/rate
        if (status /= TNYS_OK) return
        call system_clock(tick0)
        lay = nc_layout(field); n = nt*np; nb2 = field%fs%sp(2)%ndof
        call ring_flux(field, reference, nt, g, status)
        if (status /= 0) return
        call meridian_fourier_curl(field%fs, lay%modes, curl, status, per)
        if (status /= 0) return
        allocate (tr(0:2*lay%modes, np))
        do j = 1, np
            call real_modes(lay%modes, 2*pi*(j - 1)/np, tr(:, j))
        end do
        ! Normal flux of curl of each A dof on the grid; only the tangential
        ! boundary dofs carry one, the other columns are checked to vanish.
        mask = boundary_mask(field)
        ids = pack([(j, j=1, lay%na)], mask); count = size(ids)
        if (count < 1) return
        allocate (slot(lay%na), touched(nb2)); slot = 0
        slot(ids) = [(j, j=1, count)]
        touched = any(g /= 0, dim=1)
        allocate (normal(n, count), column(n)); failure = 0
        !$omp parallel do default(shared) private(j, p, r, bk, d, l, column) &
        !$omp& schedule(dynamic, 64) reduction(max:failure)
        do j = 1, lay%na
            column = 0
            do p = curl%col_ptr(j), curl%col_ptr(j + 1) - 1
                r = curl%row_idx(p); bk = (r - 1)/nb2; d = r - bk*nb2
                if (.not. touched(d)) cycle
                do l = 1, np
                    column((l - 1)*nt + 1:l*nt) = column((l - 1)*nt + 1:l*nt) &
                        + curl%val(p)*tr(bk, l)*g(:, d)
                end do
            end do
            if (slot(j) > 0) then
                normal(:, slot(j)) = column
            else if (maxval(abs(column)) > 1.0e-10_dp) then
                failure = 1
            end if
        end do
        !$omp end parallel do
        status = failure
        if (status /= 0) return
        count = size(ids)
        allocate (u(n, count)); failure = 0
        !$omp parallel do default(shared) private(j, st) schedule(dynamic) &
        !$omp& reduction(max:failure)
        do j = 1, count
            call toroidal_nystrom_exterior_neumann(op, normal(:, j)/op%jac, u(:, j), st)
            failure = max(failure, st)
        end do
        !$omp end parallel do
        status = failure
        if (status /= 0) return
        h = -per*op%ht*op%hz*matmul(transpose(normal), u)/(2*pi)
        h = (h + transpose(h))/2
        call harmonic_field(op, chi, circulation, inductance, status)
        if (status /= 0) return
        call toroidal_loop(field, reference, loop, status)
        if (status /= 0) return
        ! d(A) = int A ^ (d chi + c d theta) over the wall. The normal of
        ! ring_flux is d/dtheta x d/dphi, whatever the side it points to.
        d_h = per*op%ht*op%hz*matmul(chi, normal)
        do j = 1, count
            if (ids(j) <= lay%na1) d_h(j) = d_h(j) - 2*pi*circulation*loop(ids(j))
        end do
        do j = 1, count
            h(:, j) = h(:, j) + d_h*d_h(j)/(2*pi*inductance)
        end do
        ! d has the sign of -int B.h for theta counterclockwise in (R, Z), where
        ! a current along phi circulates along theta, and of int B.h otherwise.
        exterior%current_row = -2*pi*circulation/inductance*d_h
        call system_clock(tick1)
        exterior%dtn_seconds = real(tick1 - tick0, dp)/rate
        exterior%trace_dofs = n; exterior%normal_map = normal
        exterior%magnetic_dofs = ids
        allocate (zero(lay%na)); zero = 0
        call attach_energy(field, ids, h, zero(:count), zero, problem, status)
    end subroutine

    subroutine harmonic_field(op, chi, c, inductance, status)
        ! The harmonic field h outside the wall with h.n = 0 and nonzero
        ! circulation about the torus: on the wall h is d chi + c d theta.
        ! It is the field of a current along the mean line of the wall minus
        ! the gradient that takes its normal component. inductance = int h^2.
        type(toroidal_nystrom_t), intent(in) :: op
        real(dp), allocatable, intent(out) :: chi(:)
        real(dp), intent(out) :: c, inductance
        integer, intent(out) :: status
        integer, parameter :: points = 1024
        real(dp), allocatable :: b(:, :), a(:, :), bt(:, :), bz(:, :), w(:), flux(:)
        real(dp), allocatable :: ring(:, :), line(:, :), mean(:)
        real(dp) :: r(3), v(3), dl(3), angle, phase, rz(2), drz(2), wave(2)
        integer :: i, j, k, m, n
        allocate (b(3, op%n1), a(3, op%n1), w(op%n1), ring(2, op%np), line(6, points))
        b = 0; a = 0
        do j = 1, op%np
            ring(:, j) = 0
            do i = 1, op%nt
                r = op%x(:, i + (j - 1)*op%nt)
                ring(:, j) = ring(:, j) + [hypot(r(1), r(2)), r(3)]/op%nt
            end do
        end do
        do k = 1, points
            phase = 2*pi*k/points
            rz = 0; drz = 0
            do j = 1, op%np
                angle = op%nfp*phase - 2*pi*(j - 1)/op%np
                wave = [1.0_dp, 0.0_dp]
                do m = 1, (op%np - 1)/2
                    wave = wave + 2*[cos(m*angle), -m*op%nfp*sin(m*angle)]
                end do
                rz = rz + ring(:, j)*wave(1)/op%np
                drz = drz + ring(:, j)*wave(2)/op%np
            end do
            line(:, k) = [rz(1)*cos(phase), rz(1)*sin(phase), rz(2), &
                drz(1)*cos(phase) - rz(1)*sin(phase), drz(1)*sin(phase) + rz(1)*cos(phase), &
                drz(2)]
            line(4:, k) = line(4:, k)*2*pi/points
        end do
        !$omp parallel do default(shared) private(k, r, dl, v) schedule(static)
        do n = 1, op%n1
            do k = 1, points
                r = op%x(:, n) - line(:3, k); dl = line(4:, k)
                call biot_savart_integrand(r(1), r(2), r(3), dl(1), dl(2), dl(3), &
                    v(1), v(2), v(3))
                b(:, n) = b(:, n) + v
                a(:, n) = a(:, n) + dl/norm2(r)
            end do
        end do
        !$omp end parallel do
        flux = sum(b*op%normal, dim=1)
        call toroidal_nystrom_exterior_neumann(op, flux, w, status)
        if (status /= 0) return
        bt = reshape(sum(b*op%xt, dim=1), [op%nt, op%np])
        bz = reshape(sum(b*op%xz, dim=1), [op%nt, op%np])
        c = sum(bt)/op%n1
        status = 1
        ! Ampere's law; it fails when the mean line leaves the wall.
        if (abs(abs(c) - 2) > 1.0e-3_dp) return
        mean = matmul(periodic_integral(op%np), sum(bz, dim=1)/op%nt)/op%nfp
        bt = matmul(periodic_integral(op%nt), bt)
        do j = 1, op%np
            bt(:, j) = bt(:, j) + mean(j)
        end do
        chi = reshape(bt, [op%n1]) - w
        inductance = op%nfp*op%ht*op%hz*(op%orientation*sum(chi*flux*op%jac) &
            - c*sum(a*op%xz))
        if (.not. inductance > 0) return
        status = 0
    end subroutine

    pure function periodic_integral(n) result(g)
        ! Inverse of the spectral derivative on n equispaced points of
        ! [0, 2 pi) for functions of zero mean.
        integer, intent(in) :: n
        real(dp) :: g(n, n)
        integer :: i, j, m
        g = 0
        do j = 1, n
            do i = 1, n
                do m = 1, (n - 1)/2
                    g(i, j) = g(i, j) + 2*sin(2*pi*m*(i - j)/n)/(n*m)
                end do
            end do
        end do
    end function

    subroutine toroidal_loop(field, surface, loop, status)
        ! loop(d) = int over theta of the covariant toroidal component of
        ! basis d of A on the outer ring, ring edge e as in ring_flux.
        type(free_b_field_t), intent(in) :: field
        type(coupling_surface_t), intent(in) :: surface
        real(dp), allocatable, intent(out) :: loop(:)
        integer, intent(out) :: status
        real(dp) :: basis(3, field%fs%sp(1)%nloc), rz(2), xg(4), wg(4)
        integer :: e, q, l, t, d, ne
        ne = size(surface%triangles)
        allocate (loop(field%fs%sp(1)%ndof)); loop = 0
        call gauss_legendre_ab(4, 0.0_dp, 1.0_dp, xg, wg)
        do e = 1, ne
            t = surface%triangles(e)
            do q = 1, 4
                call meridian_point_basis(field%fs, field%pb, 1, t, xg(q), 0.0_dp, &
                    rz, basis, status)
                if (status /= 0) return
                do l = 1, field%fs%sp(1)%nloc
                    d = field%fs%sp(1)%dof(l, t)
                    loop(d) = loop(d) + 2*pi/ne*wg(q)*rz(1)*basis(2, l) &
                        *field%fs%sp(1)%sgn(l, t)
                end do
            end do
        end do
    end subroutine

    subroutine ring_flux(field, surface, nt, g, status)
        ! g(i, d): normal flux per d theta d phi of 2-form basis d at
        ! theta_i, the same on every plane (times the Fourier block of the
        ! dof). The trace is piecewise
        ! polynomial in theta, so its point values are only first-order
        ! accurate; the grid takes its L2 projection onto the trigonometric
        ! polynomials of degree below nt/2 in theta,
        !     f(theta_i) = int f(theta) D(theta_i - theta) d theta,
        ! D the Dirichlet kernel; in phi the trace is sampled exactly (np >
        ! 2 modes). The reference ring is axisymmetric (the flux of a
        ! reference 2-form is that of its image), so the projection is done
        ! once at phi = 0; ring edge e spans theta in 2 pi [e - 1, e]/ne
        ! linearly in its parameter s.
        type(free_b_field_t), intent(in) :: field
        type(coupling_surface_t), intent(in) :: surface
        integer, intent(in) :: nt
        real(dp), allocatable, intent(out) :: g(:, :)
        integer, intent(out) :: status
        real(dp), parameter :: identity(2, 2) = &
            reshape([1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [2, 2])
        real(dp), allocatable :: xg(:), wg(:)
        real(dp) :: basis(3, field%fs%sp(2)%nloc)
        real(dp) :: x(3), a(3), b(3), normal(3), ncy(3), rz(2), rot(3, 3)
        real(dp) :: jacobian, theta, kernel(nt)
        integer :: ne, nb2, ng, i, m, e, q, t, l, d, failure, ierr
        nb2 = field%fs%sp(2)%ndof; ne = size(surface%triangles)
        ! The kernel turns by pi nt/ne over an edge, the trace has degree order.
        ng = surface%order + 8 + 2*((nt + ne - 1)/ne)
        allocate (xg(ng), wg(ng))
        call gauss_legendre_ab(ng, 0.0_dp, 1.0_dp, xg, wg)
        allocate (g(nt, nb2)); g = 0; failure = 0
        do e = 1, ne
            t = surface%triangles(e)
            do q = 1, ng
                call meridian_point_basis(field%fs, field%pb, 2, t, xg(q), 0.0_dp, &
                    rz, basis, ierr)
                failure = max(failure, ierr)
                if (ierr /= 0) cycle
                call edge_point(surface, e, [xg(q), 0.0_dp], identity, x, a, b)
                call bem_frame(a(1), a(2), a(3), b(1), b(2), b(3), &
                               jacobian, normal(1), normal(2), normal(3))
                call frame(rz, 0.0_dp, x, rot)
                ncy = matmul(transpose(rot), normal)
                theta = 2*pi*(e - 1 + xg(q))/ne
                do i = 1, nt
                    kernel(i) = 1
                    do m = 1, (nt - 1)/2
                        kernel(i) = kernel(i) + 2*cos(m*(2*pi*(i - 1)/nt - theta))
                    end do
                end do
                ! f d theta = jacobian v d s and D = kernel/(2 pi)
                kernel = kernel*wg(q)*jacobian/(2*pi)
                do l = 1, field%fs%sp(2)%nloc
                    d = field%fs%sp(2)%dof(l, t)
                    g(:, d) = g(:, d) + kernel*dot_product(ncy, basis(:, l)) &
                        *field%fs%sp(2)%sgn(l, t)
                end do
            end do
        end do
        status = failure
    end subroutine

    subroutine nn_attach_exterior_operators(field, problem, steklov, normal, &
            coil_normal, volume_drive, exterior, status)
        ! Existing PR47 Schur composition, factored from nn_attach_exterior.
        ! S is the positive exterior energy map, normal=T in the same dual
        ! scalar trace basis and physical full-surface measure. volume_drive
        ! is C^T<V2,B_coil-B_h> in NN2's toroidal-mean volume measure.
        ! This algebraic entry does not construct/qualify a BEM dtn object.
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(inout) :: problem
        real(dp), intent(in) :: steklov(:, :), normal(:, :), coil_normal(:)
        real(dp), intent(in) :: volume_drive(:)
        type(nn_exterior_t), intent(inout) :: exterior
        integer, intent(out) :: status
        type(nc_layout_t) :: lay
        real(dp), allocatable :: rhs(:, :), solution(:, :), h(:, :), drive(:)
        integer, allocatable :: ids(:)
        integer :: n, count
        call admissible(field, problem, status)
        if (status /= 0) return
        status = 1
        lay = nc_layout(field); n = size(steklov, 1)
        if (n < 1 .or. size(steklov, 2) /= n) return
        if (any(shape(normal) /= [n, lay%na])) return
        if (size(coil_normal) /= n .or. size(volume_drive) /= lay%na) return
        if (.not. all(ieee_is_finite(steklov))) return
        if (.not. all(ieee_is_finite(normal))) return
        if (.not. all(ieee_is_finite(coil_normal))) return
        if (.not. all(ieee_is_finite(volume_drive))) return
        if (maxval(abs(steklov - transpose(steklov))) &
            > 1.0e-11_dp*max(1.0_dp, maxval(abs(steklov)))) return
        call boundary_columns(field, normal, ids, status)
        if (status /= 0) return
        count = size(ids)
        allocate (rhs(n, count + 1), solution(n, count + 1))
        rhs(:, :count) = normal(:, ids); rhs(:, count + 1) = coil_normal
        call dense_solve(steklov, rhs, solution, status)
        if (status /= 0) return
        exterior%normal_map = normal(:, ids); exterior%magnetic_dofs = ids
        exterior%potential_map = solution; exterior%coil_normal = coil_normal
        exterior%trace_dofs = n
        ! Exactly one full-turn/phi-mean conversion; not a fitted multiplier.
        h = matmul(transpose(exterior%normal_map), solution(:, :count))/(2*pi)
        drive = matmul(transpose(exterior%normal_map), solution(:, count + 1))/(2*pi)
        call attach_energy(field, ids, h, drive, volume_drive, problem, status)
    end subroutine

    subroutine admissible(field, problem, status)
        ! Without the harmonic field the exterior response is a single-valued
        ! scalar gradient: zero net toroidal current. No floating conductors,
        ! one attachment.
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: problem
        integer, intent(out) :: status
        character(160) :: message
        call nc_validate(problem, status, message)
        if (status /= 0) return
        status = 1
        if (.not. allocated(field%b)) return
        if (field%fs%cyl_r0 > 0) return
        if (.not. ieee_is_finite(field%mu0)) return
        if (field%mu0 <= 0) return
        if (allocated(problem%coil_drive)) return
        if (allocated(problem%floating)) return
        if (.not. problem%net_current) then
            if (problem%closure%drive /= 'I_phi') return
            if (abs(problem%current) > 0) return
        end if
        status = 0
    end subroutine

    subroutine boundary_columns(field, normal, ids, status)
        ! curl A has a normal trace determined solely by tangential A: the
        ! columns of the other dofs vanish, the rest are returned.
        type(free_b_field_t), intent(in) :: field
        real(dp), intent(in) :: normal(:, :)
        integer, allocatable, intent(out) :: ids(:)
        integer, intent(out) :: status
        type(nc_layout_t) :: lay
        logical, allocatable :: mask(:)
        integer :: j
        status = 1
        lay = nc_layout(field)
        mask = boundary_mask(field)
        do j = 1, lay%na
            if (mask(j)) cycle
            if (maxval(abs(normal(:, j))) > 1.e-10_dp) return
        end do
        ids = pack([(j, j=1, lay%na)], mask)
        if (size(ids) < 1) return
        status = 0
    end subroutine

    function boundary_mask(field) result(mask)
        ! The tangential boundary dofs of A in every Fourier block.
        type(free_b_field_t), intent(in) :: field
        logical, allocatable :: mask(:)
        type(nc_layout_t) :: lay
        integer :: j
        lay = nc_layout(field)
        allocate (mask(lay%na))
        do j = 0, lay%nb - 1
            mask(j*lay%na1 + 1:(j + 1)*lay%na1) = field%fs%sp(1)%bnd
        end do
    end function

    subroutine attach_energy(field, ids, h, drive, volume_drive, problem, status)
        ! problem%exterior = H on the boundary columns ids, problem%coil_drive
        ! = volume_drive + drive there.
        type(free_b_field_t), intent(in) :: field
        integer, intent(in) :: ids(:)
        real(dp), intent(in) :: h(:, :), drive(:), volume_drive(:)
        type(nc_problem_t), intent(inout) :: problem
        integer, intent(out) :: status
        type(nc_layout_t) :: lay
        type(fortsparse_status_t) :: sparse_status
        integer, allocatable :: rows(:), cols(:)
        integer :: count, i, j, k
        lay = nc_layout(field); count = size(ids)
        allocate (rows(count*count), cols(count*count)); k = 0
        do j = 1, count
            do i = 1, count
                k = k + 1; rows(k) = ids(i); cols(k) = ids(j)
            end do
        end do
        call csc_from_triplet(lay%na, lay%na, rows, cols, reshape(h, [count*count]), &
            problem%exterior, sparse_status)
        status = 1
        if (.not. status_ok(sparse_status)) return
        problem%coil_drive = volume_drive
        problem%coil_drive(ids) = problem%coil_drive(ids) + drive
        status = 0
    end subroutine

    subroutine frame(rz, phi, x, rotation)
        real(dp), intent(in) :: rz(2), phi
        real(dp), intent(out) :: x(3), rotation(3, 3)
        type(cylindrical_chart_t) :: chart
        real(dp) :: d1(3, 3), d2(3, 3, 3), d3(3, 3, 3, 3)
        call chart%jet([rz, phi], x, d1, d2, d3)
        rotation(:, 1) = d1(:, 1)
        rotation(:, 2) = d1(:, 3)/rz(1)
        rotation(:, 3) = d1(:, 2)
    end subroutine

    subroutine real_modes(modes, angle, tr)
        integer, intent(in) :: modes
        real(dp), intent(in) :: angle
        real(dp), intent(out) :: tr(0:2*modes)
        real(dp) :: derivative(2*modes + 1)
        call nc_trig(modes, angle, tr, derivative)
    end subroutine

    subroutine trace_moments(field, surface, td, coils, currents, degree, &
                             moment, coil_normal, status, rows)
        ! T = int psi_row tr_bk(P phi) n . b_j dS on the reference surface:
        ! the flux of a reference 2-form is that of its physical image. With
        ! rows, trace dof d accumulates into row rows(d) (the sector-zero
        ! copy of a P-periodic trace); the caller divides by the copies.
        type(free_b_field_t), intent(in) :: field
        type(coupling_surface_t), intent(in) :: surface
        integer, intent(in) :: td(:, :), degree
        type(coil_set_t), intent(in), optional :: coils
        real(dp), intent(in), optional :: currents(:)
        real(dp), allocatable, intent(out) :: moment(:, :), coil_normal(:)
        integer, intent(out) :: status
        integer, intent(in), optional :: rows(:)
        real(dp), allocatable :: xi(:), eta(:), weights(:)
        real(dp) :: local(6, field%fs%sp(2)%nloc, 0:2*ubound(field%b, 2)), drive(6)
        integer :: p, a, j, bk, row, col, t, ierr, failure, nb2, nl, nrow
        call triangle_duffy_quadrature(degree, xi, eta, weights, status)
        if (status /= 0) return
        nb2 = field%fs%sp(2)%ndof; nl = field%fs%sp(2)%nloc
        nrow = maxval(td)
        if (present(rows)) nrow = maxval(rows)
        allocate (moment(nrow, nb2*(2*ubound(field%b, 2) + 1)), coil_normal(nrow))
        moment = 0; coil_normal = 0; failure = 0
        !$omp parallel do default(shared) private(p, a, j, bk, row, col, t, ierr, &
        !$omp& local, drive) schedule(static) reduction(max:failure)
        do p = 1, size(td, 2)
            call panel_moments(p, local, drive, ierr)
            failure = max(failure, ierr)
            if (ierr /= 0) cycle
            t = surface%triangles(surface%panel_edge(p))
            do a = 1, 6
                row = td(a, p)
                if (present(rows)) row = rows(row)
                !$omp atomic update
                coil_normal(row) = coil_normal(row) + drive(a)
                do bk = 0, 2*ubound(field%b, 2)
                    do j = 1, nl
                        col = bk*nb2 + field%fs%sp(2)%dof(j, t)
                        !$omp atomic update
                        moment(row, col) = moment(row, col) + local(a, j, bk)
                    end do
                end do
            end do
        end do
        !$omp end parallel do
        status = failure
    contains
        subroutine panel_moments(p, local, drive, status)
            integer, intent(in) :: p
            real(dp), intent(out) :: local(:, :, 0:), drive(:)
            integer, intent(out) :: status
            real(dp) :: x(3), a(3), b(3), normal(3), ncy(3), jacobian, bc(3)
            real(dp) :: par(2), rz(2), basis(3, nl), v(6), grad(2, 6)
            real(dp) :: rot(3, 3), unused(3), tr(0:2*ubound(field%b, 2)), w
            integer :: q, t, i, j, bk
            t = surface%triangles(surface%panel_edge(p)); local = 0; drive = 0
            status = 0
            do q = 1, size(weights)
                call surface%evaluate(p, [xi(q), eta(q)], x, a, b, status)
                if (status /= 0) return
                call bem_frame(a(1), a(2), a(3), b(1), b(2), b(3), &
                               jacobian, normal(1), normal(2), normal(3))
                par = surface%parameters(:, 1, p) &
                    + xi(q)*(surface%parameters(:, 2, p) - surface%parameters(:, 1, p)) &
                    + eta(q)*(surface%parameters(:, 3, p) - surface%parameters(:, 1, p))
                call meridian_point_basis(field%fs, field%pb, 2, t, par(1), &
                                          0.0_dp, rz, basis, status)
                if (status /= 0) return
                call frame(rz, par(2), unused, rot)
                ncy = matmul(transpose(rot), normal)
                call triangle_basis_jet([xi(q), eta(q)], v, grad)
                call real_modes(ubound(field%b, 2), field%period*par(2), tr)
                w = weights(q)*jacobian
                if (present(coils)) then
                    call coil_set_b_cart(coils, currents, x, bc)
                    drive = drive + w*v*dot_product(normal, bc)
                end if
                do bk = 0, ubound(tr, 1)
                    do j = 1, nl
                        do i = 1, 6
                            local(i, j, bk) = local(i, j, bk) + w*v(i)*tr(bk) &
                                 *dot_product(ncy, basis(:, j))*field%fs%sp(2)%sgn(j, t)
                        end do
                    end do
                end do
            end do
        end subroutine
    end subroutine

    subroutine volume_coil_load(field, coils, currents, nphi, load, status)
        type(free_b_field_t), intent(in) :: field
        type(coil_set_t), intent(in) :: coils
        real(dp), intent(in) :: currents(:)
        integer, intent(in) :: nphi
        integer, intent(out) :: status
        real(dp), allocatable, intent(out) :: load(:)
        real(dp), allocatable :: local(:, :, :)
        real(dp) :: x(3), rz(2), bc(3), b(3), rotation(3, 3), w, phi
        real(dp) :: basis(3, field%fs%sp(2)%nloc), tr(0:2*ubound(field%b, 2))
        integer :: t, q, j, bk, i, nl, nb2, nt, failure, ierr
        nl = field%fs%sp(2)%nloc; nb2 = field%fs%sp(2)%ndof
        nt = field%fs%mm%topology%n_triangles
        allocate (local(nl, 0:2*ubound(field%b, 2), nt))
        local = 0; failure = 0
        !$omp parallel do default(shared) private(t, q, j, bk, i, x, rz, bc, b, &
        !$omp& rotation, w, phi, basis, tr, ierr) schedule(static) &
        !$omp& reduction(max:failure)
        do t = 1, nt
            do q = 1, field%fs%nq
                call meridian_qpoint(field%fs, 2, t, q, rz, w, basis, ierr)
                failure = max(failure, ierr)
                if (ierr /= 0) cycle
                do j = 1, nphi
                    phi = 2*pi*(j - 1)/nphi
                    call frame(rz, phi, x, rotation)
                    call coil_set_b_cart(coils, currents, x, bc)
                    b = matmul(transpose(rotation), bc)
                    b(2) = b(2) - field%f_vac/rz(1)
                    call real_modes(ubound(field%b, 2), phi, tr)
                    do bk = 0, ubound(tr, 1)
                        do i = 1, nl
                            local(i, bk, t) = local(i, bk, t) + w/nphi*tr(bk) &
                                   *dot_product(basis(:, i), b)*field%fs%sp(2)%sgn(i, t)
                        end do
                    end do
                end do
            end do
        end do
        !$omp end parallel do
        status = failure
        if (status /= 0) return
        allocate (load(nb2*(2*ubound(field%b, 2) + 1))); load = 0
        do t = 1, nt
            do bk = 0, 2*ubound(field%b, 2)
                load(bk*nb2 + field%fs%sp(2)%dof(:, t)) = &
                    load(bk*nb2 + field%fs%sp(2)%dof(:, t)) + local(:, bk, t)
            end do
        end do
    end subroutine

    subroutine nn_exterior_trace(exterior, magnetic, potential, flux, load, &
                                 interface_defect, status, physical_defect)
        !! The algebraic weak normal defect uses S u and is distinct from a
        !! continuous field/trace error or a virtual-casing comparison.
        type(nn_exterior_t), intent(in) :: exterior
        real(dp), intent(in) :: magnetic(:)
        real(dp), allocatable, intent(out) :: potential(:), flux(:), load(:)
        real(dp), intent(out), optional :: physical_defect
        real(dp), intent(out) :: interface_defect
        integer, intent(out) :: status
        real(dp), allocatable :: normal(:)
        status = 1; interface_defect = huge(1.0_dp)
        if (.not. allocated(exterior%potential_map)) return
        if (size(magnetic) < maxval(exterior%magnetic_dofs)) return
        if (.not. all(ieee_is_finite(magnetic))) return
        potential = matmul(exterior%potential_map(:, :size(exterior%magnetic_dofs)), &
                           magnetic(exterior%magnetic_dofs)) &
                    - exterior%potential_map(:, size(exterior%magnetic_dofs) + 1)
        allocate (flux(exterior%flux_dofs), load(exterior%trace_dofs))
        call exterior%dtn%apply(potential, flux, load, status)
        if (status /= 0) return
        normal = matmul(exterior%normal_map, magnetic(exterior%magnetic_dofs)) &
                 - exterior%coil_normal
        interface_defect = norm2(load - normal)/max(norm2(normal), tiny(1.0_dp))
        if (present(physical_defect)) physical_defect = &
            norm2(normal + matmul(exterior%flux_pairing, flux)) &
            /max(norm2(exterior%coil_normal), tiny(1.0_dp))
    end subroutine
end module
