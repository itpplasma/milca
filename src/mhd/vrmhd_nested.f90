module milca_vrmhd_nested
    !! State of visco-resistive full MHD from an equilibrium on nested surfaces (docs/vrmhd-torus.md, "Mapped
    !! torus"). The torus of circular section is mapped onto the surfaces. On it, with the label rho and the
    !! angle theta as polar coordinates, the vector potential needs no geometry of the image,
    !!     A = psi grad(theta + lambda) - chi grad phi,  psi, chi the toroidal and poloidal flux over 2 pi.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortfem_meridian_feec_n, only: meridian_lagrange_nodes
    use fortsparse, only: csc_t, csc_from_triplet, sparse_solver_t, sparse_factor, sparse_solve, &
        fortsparse_status_t, status_ok
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t
    use milca_gs_symmetry, only: gs_symmetry_t, GS_ROTATION, GS_CHART_RZ
    use milca_mhd_mesh, only: flux_mesh_t, flux_mesh_build
    use milca_nested_disc, only: disc, nested_disc_set, nested_disc_point, nested_disc_evaluate, &
        nested_disc_position, nested_disc_deviation, nested_disc_current
    use milca_nonnested_mapped, only: nn_map_t, nn_map_build
    use milca_vrmhd_fourier, only: vrmhd_fourier_t, vrmhd_fourier_build, vrmhd_fourier_map
    use milca_vrmhd_section, only: vrmhd_section_basis
    implicit none
    private
    public :: vrmhd_nested_state
    real(dp), parameter :: twopi = 2*acos(-1.0_dp)
    integer, parameter :: cells = 2000
contains
    subroutine vrmhd_nested_state(eq, unit, rings, sectors, degree, modes, period, pressure, op, u, status, message)
        !! eq has the field in units of unit [T] and lengths in m. Units of the state: m, T, mu0 = 1, mass
        !! density 1. rings: labels of the mesh, with at most sectors
        !! edges on each. Harmonics 0, period, 2 period, ... up to modes. pressure:
        !! added to that of eq [T^2]. Scalars have the degree of the argument, v, A and J one more.
        class(flux_equilibrium_t), intent(in), target :: eq
        real(dp), intent(in) :: unit, rings(:), pressure
        integer, intent(in) :: sectors, degree, modes, period
        type(vrmhd_fourier_t), intent(out) :: op
        real(dp), allocatable, intent(out) :: u(:)
        integer, intent(out) :: status
        character(*), intent(out) :: message
        type(flux_mesh_t) :: mesh
        type(nn_map_t) :: map
        type(flux_point_t) :: point
        real(dp), allocatable :: nodes(:, :)
        real(dp) :: flux(2, 0:cells), rho
        integer :: k, shape_modes
        call nested_disc_set(eq, unit)
        message = 'the toroidal angle of the equilibrium is not the geometric one'
        status = merge(0, 1, disc%twist < 1.0e-8_dp)
        if (status /= 0) return
        message = 'the mesh on the flux surfaces is not valid'
        call flux_mesh_build(rings, 8, sectors, degree + 1, nested_disc_point, mesh, status)
        if (status /= 0) return
        message = 'the finite elements could not be built'
        call vrmhd_fourier_build(mesh%mm, gs_symmetry_t(GS_ROTATION, GS_CHART_RZ, 0.0_dp), degree + 1, &
            [(k*period, k=0, modes/period)], 1.0_dp, op, status, scalar_degree=degree, velocity_degree=degree + 1)
        if (status /= 0) return
        ! The shape has its own harmonics, as many as it needs.
        message = 'the flux surfaces need too many toroidal harmonics'
        do shape_modes = modes, 64
            call nn_map_build(op%section%fs, shape_modes, 4*shape_modes + 1, nested_disc_position, map, status)
            if (status /= 0) return
            status = merge(0, 1, nested_disc_deviation(op%section%fs, map, shape_modes) < 1.0e-4_dp*disc%a)
            if (status == 0) exit
        end do
        if (status /= 0) return
        message = 'the image of the mesh is folded'
        call vrmhd_fourier_map(op, map, 4*shape_modes + 1, status)
        if (status /= 0) return
        ! Without them the state loses the field that the shape brings about.
        message = 'modes has to reach the number of field periods of the equilibrium'
        status = merge(0, 1, modes >= op%periods)
        if (status /= 0) return
        allocate (u(op%ndof), source=0.0_dp)
        call meridian_lagrange_nodes(op%section%scalar_fs, nodes)
        do k = 1, size(nodes, 2)
            call nested_disc_evaluate(nodes(:, k), 0.0_dp, point, rho)
            u(op%section%offset(1) + k) = 1
            u(op%section%offset(5) + k) = (point%p*unit**2 + pressure)/2
            u(op%section%offset(6) + k) = u(op%section%offset(5) + k)
        end do
        message = 'the field could not be represented'
        call fluxes(flux)
        call project(op, flux, u, status)
        if (status == 0) message = ''
    end subroutine

    subroutine fluxes(flux)
        ! psi and chi at the labels j/cells, by Simpson's rule
        real(dp), intent(out) :: flux(2, 0:cells)
        real(dp) :: slope(2, 3)
        type(flux_point_t) :: p
        real(dp) :: rho
        integer :: j, k
        flux(:, 0) = 0
        do j = 1, cells
            do k = 1, 3
                call nested_disc_evaluate([disc%r0 + disc%a*(j - 1 + (k - 1)/2.0_dp)/cells, 0.0_dp], 0.0_dp, p, rho)
                slope(:, k) = disc%sense*disc%unit*p%psi1*[1.0_dp, p%iota]
            end do
            flux(:, j) = flux(:, j - 1) + (slope(:, 1) + 4*slope(:, 2) + slope(:, 3))/(6*cells)
        end do
    end subroutine

    function potential(flux, x, phi) result(a)
        ! Components (R, phi, Z) of A on the torus
        real(dp), intent(in) :: flux(2, 0:cells), x(2), phi
        real(dp) :: a(3), rho, w, now(2), slope(2), radial(3), poloidal(3)
        type(flux_point_t) :: p
        integer :: j
        call nested_disc_evaluate(x, phi, p, rho)
        j = min(int(rho*cells), cells - 1)
        ! The fluxes are nearly parabolas in rho. Their slopes at rho are known.
        w = rho*cells - j
        slope = disc%sense*disc%unit*p%psi1*[1.0_dp, p%iota]
        if (j == 0) then
            now = slope*rho/2
        else
            now = (1 - w)*flux(:, j) + w*flux(:, j + 1) - w*(1 - w)/2*(flux(:, j + 1) + flux(:, j - 1) - 2*flux(:, j))
        end if
        radial = [x(1) - disc%r0, 0.0_dp, x(2)]/(rho*disc%a)
        poloidal = disc%turn*[-radial(3), 0.0_dp, radial(1)]/(rho*disc%a)
        a = now(1)*(p%lam0(2)*radial/disc%a + (1 + p%lam(1))*poloidal)
        a(2) = (now(1)*p%lam(2) - now(2))/x(1)
    end function

    subroutine project(op, flux, u, status)
        ! A and J, closest in the mean square on the torus. The current J of the equilibrium is pulled back
        ! with the map.
        type(vrmhd_fourier_t), intent(in) :: op
        real(dp), intent(in) :: flux(2, 0:cells)
        real(dp), intent(inout) :: u(:)
        integer, intent(out) :: status
        type(csc_t) :: mass
        type(sparse_solver_t) :: solver
        type(fortsparse_status_t) :: st
        integer, allocatable :: rows(:), cols(:)
        real(dp), allocatable :: values(:), load(:, :, :), b(:), y(:)
        real(dp) :: basis(36, op%section%nlocal), x(2), weight, phi, data(3, 2), wave
        integer :: t, q, a, i, j, k, c, h, n1, nl, lo, pos, fail, angles
        n1 = op%section%fs%sp(1)%ndof; nl = op%section%fs%sp(1)%nloc; lo = op%section%local_offset(7)
        angles = size(op%frame, 1)
        associate (nt => op%section%fs%mm%topology%n_triangles, dof => op%section%fs%sp(1)%dof)
            allocate (rows(nl*nl*nt), cols(nl*nl*nt))
            allocate (values(nl*nl*nt), source=0.0_dp)
            allocate (load(n1, sum(op%copies), 2), source=0.0_dp)
            fail = 0
            !$omp parallel do default(shared) schedule(dynamic, 4) reduction(max:fail) reduction(+:load) &
            !$omp private(q, a, i, j, k, c, h, pos, basis, x, weight, phi, data, wave, status)
            do t = 1, nt
                do j = 1, nl
                    pos = (t - 1)*nl*nl + (j - 1)*nl
                    rows(pos + 1:pos + nl) = dof(:, t); cols(pos + 1:pos + nl) = dof(j, t)
                end do
                do q = 1, op%section%fs%nq
                    call vrmhd_section_basis(op%section, t, q, x, weight, basis, status)
                    fail = max(fail, abs(status))
                    if (status /= 0) cycle
                    do j = 1, nl
                        pos = (t - 1)*nl*nl + (j - 1)*nl
                        values(pos + 1:pos + nl) = values(pos + 1:pos + nl) &
                            + weight*matmul(basis(5:7, lo + j), basis(5:7, lo + 1:lo + nl))
                    end do
                    do a = 1, angles
                        phi = twopi*(a - 1)/angles
                        data(:, 1) = potential(flux, x, phi)
                        data(:, 2) = matmul(nested_disc_current(x, phi), op%frame(a, q, t)%f)
                        k = 0
                        do h = 1, size(op%harmonic)
                            do c = 1, op%copies(h)
                                k = k + 1
                                wave = op%copies(h)*merge(cos(op%harmonic(h)*phi), sin(op%harmonic(h)*phi), c == 1)
                                do i = 1, nl
                                    load(dof(i, t), k, :) = load(dof(i, t), k, :) &
                                        + weight*wave/angles*matmul(basis(5:7, lo + i), data)
                                end do
                            end do
                        end do
                    end do
                end do
            end do
            !$omp end parallel do
        end associate
        status = fail
        if (status /= 0) return
        call csc_from_triplet(n1, n1, rows, cols, values, mass, st)
        if (status_ok(st)) call sparse_factor(solver, mass, st)
        allocate (y(n1))
        k = 0
        do h = 1, size(op%harmonic)
            do c = 1, op%copies(h)
                k = k + 1
                do j = 1, 2
                    b = load(:, k, j)
                    if (status_ok(st)) call sparse_solve(solver, b, y, st)
                    pos = op%offset(h) + (c - 1)*op%section%ndof + op%section%offset(6 + j)
                    u(pos + 1:pos + n1) = y
                end do
            end do
        end do
        status = merge(0, 1, status_ok(st))
    end subroutine
end module milca_vrmhd_nested
