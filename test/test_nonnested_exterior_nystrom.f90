module nn_exterior_nystrom_case
    ! A ring of vertical dipoles of density 1 + cos(P phi) on the circle
    ! R = r0, Z = 0 inside a torus wall of minor radius 0.5. Outside the ring
    ! B = -grad u, u = sum m.r/|r|^3; the trace of A on the wall is exact, the
    ! potential is cut off about the ring (only the wall trace enters H).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), r0 = 3.0_dp, minor = 0.5_dp
    integer, parameter :: per = 3, nring = 256
    logical :: warped = .false.
contains
    subroutine mapping(u, theta, x)
        real(dp), intent(in) :: u, theta
        real(dp), intent(out) :: x(2)
        x = [r0 + minor*u*cos(theta), minor*u*sin(theta)]
    end subroutine
    subroutine warp(x, phi, y)
        ! Ellipse rotating once per field period about (r0, 0), or identity.
        real(dp), intent(in) :: x(2), phi
        real(dp), intent(out) :: y(2)
        real(dp) :: q(2, 2), d(2)
        y = x
        if (.not. warped) return
        q = reshape([cos(per*phi), sin(per*phi), -sin(per*phi), cos(per*phi)], [2, 2])
        d = matmul(transpose(q), x - [r0, 0.0_dp])
        y = [r0, 0.0_dp] + matmul(q, [1.15_dp*d(1), 0.87_dp*d(2)])
    end subroutine
    function source(x) result(s)
        real(dp), intent(in) :: x(2)
        real(dp) :: s
        s = 0*x(1)
    end function
    subroutine dipoles(x, u, b, a)
        ! Scalar potential u, field b and vector potential a (Cartesian).
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: u, b(3), a(3)
        real(dp) :: y(3), r(3), m(3), d, phi
        integer :: q
        u = 0; b = 0; a = 0
        do q = 0, nring - 1
            phi = 2*pi*q/nring
            y = [r0*cos(phi), r0*sin(phi), 0.0_dp]
            m = [0.0_dp, 0.0_dp, (1 + cos(per*phi))*2*pi*r0/nring]
            r = x - y; d = norm2(r)
            u = u + dot_product(m, r)/d**3
            b = b + (3*dot_product(m, r)*r/d**2 - m)/d**3
            a = a + [m(2)*r(3) - m(3)*r(2), m(3)*r(1) - m(1)*r(3), &
                     m(1)*r(2) - m(2)*r(1)]/d**3
        end do
    end subroutine
    subroutine potential(x, a)
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: a(3)
        real(dp) :: u, b(3), rho, z
        call dipoles(x, u, b, a)
        rho = hypot(hypot(x(1), x(2)) - r0, x(3))
        z = min(max((rho - 0.15_dp)/0.15_dp, 0.0_dp), 1.0_dp)
        a = a*z**3*(10 - 15*z + 6*z*z)
    end subroutine
    subroutine wall(nt, np, x)
        ! The wall on the Nystrom grid of one period.
        integer, intent(in) :: nt, np
        real(dp), allocatable, intent(out) :: x(:, :)
        real(dp) :: rz(2), phi
        integer :: i, j
        allocate (x(3, nt*np))
        do j = 1, np
            phi = 2*pi*(j - 1)/(np*per)
            do i = 1, nt
                call mapping(1.0_dp, 2*pi*(i - 1)/nt, rz)
                call warp(rz, phi, rz)
                x(:, i + (j - 1)*nt) = [rz(1)*cos(phi), rz(1)*sin(phi), rz(2)]
            end do
        end do
    end subroutine
    real(dp) function exact_energy() result(q)
        ! int_ext |B|^2 = int u n.B dS on the circular wall, trapezoidal.
        integer, parameter :: n = 256
        real(dp) :: th, phi, x(3), nrm(3), u, b(3), a(3), area
        integer :: i, j
        q = 0
        do j = 0, n - 1
            phi = 2*pi*j/n
            do i = 0, n - 1
                th = 2*pi*i/n
                x = [(r0 + minor*cos(th))*cos(phi), (r0 + minor*cos(th))*sin(phi), &
                     minor*sin(th)]
                nrm = [cos(th)*cos(phi), cos(th)*sin(phi), sin(th)]
                area = minor*(r0 + minor*cos(th))*(2*pi/n)**2
                call dipoles(x, u, b, a)
                q = q + u*dot_product(nrm, b)*area
            end do
        end do
    end function
end module

program test_nonnested_exterior_nystrom
    ! Exterior energy a^T H a = int_ext |B|^2/(2 pi) of the high-order Nystrom
    ! wall (X2): against the exact energy of a dipole ring inside a circular
    ! torus, its convergence in the Nystrom grid, and against the Galerkin
    ! panel map (X3) on a wall rotating with the field period.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use nn_exterior_nystrom_case
    use milca_mhd_mesh, only: flux_mesh_t, flux_mesh_build
    use milca_coils_3d, only: coil_mu0
    use milca_equilibrium_nonnested, only: free_b_field_t, nn_build
    use milca_nonnested_mapped, only: nn_map_t, nn_map_build, nn_mapped_cartesian_data
    use milca_nonnested_coupled, only: nc_problem_t
    use milca_nonnested_exterior, only: nn_exterior_t, nn_attach_exterior_mapped, &
        nn_attach_exterior_nystrom
    use fortfem_parametric_bem_high_order, only: bem_pair_options_t, bem_pair_report_t
    use fortsparse, only: csc_matvec
    implicit none
    integer, parameter :: modes = 1, nphi = 8
    integer, parameter :: grids(2, 4) = &
        reshape([24, 48, 32, 64, 48, 96, 64, 128], [2, 4])
    type(free_b_field_t) :: field
    type(nn_map_t), target :: map
    real(dp), allocatable :: a(:)
    real(dp) :: exact, energy(4), error(4), galerkin, difference
    integer :: status, g
    call build(8, 64)
    exact = exact_energy()/(2*pi)
    print '(a,es16.8)', 'exact energy ', exact
    do g = 1, size(grids, 2)
        energy(g) = nystrom_energy(grids(1, g), grids(2, g))
        error(g) = abs(energy(g) - exact)/exact
        print '(a,2i4,a,es16.8,a,es10.2)', 'Nystrom grid ', grids(:, g), &
            ' energy ', energy(g), ' relative error ', error(g)
    end do
    call require(maxval(error) < 1.0e-3_dp, 'dipole-ring exterior energy')
    do g = 2, size(grids, 2) - 1
        call require(abs(energy(g) - energy(4)) &
            < 0.5_dp*abs(energy(g - 1) - energy(4)), 'convergence in the Nystrom grid')
    end do
    warped = .true.
    call build(4, 16)
    energy(1) = nystrom_energy(grids(1, 3), grids(2, 3))
    galerkin = panel_energy()
    difference = abs(energy(1) - galerkin)/galerkin
    print '(a,2es16.8,a,es10.2)', 'rotating wall: Nystrom, Galerkin ', energy(1), &
        galerkin, ' relative difference ', difference
    call require(difference < 1.0e-3_dp, 'Nystrom against Galerkin exterior')
    print '(a)', 'PASS: Nystrom exterior of the mapped wall'
contains
    subroutine build(nrings, nwall)
        ! Mesh of nrings rings with nwall edges on the wall, field of period
        ! P, map and the projected dipole potential a.
        integer, intent(in) :: nrings, nwall
        type(flux_mesh_t) :: mesh
        call flux_mesh_build([(real(g, dp)/nrings, g=1, nrings)], 8, nwall, 2, &
            mapping, mesh, status)
        call require(status == 0, 'mesh')
        call nn_build(mesh, 2, modes, [r0, 0.0_dp], minor, 0.0_dp, coil_mu0, field, &
            status)
        call require(status == 0, 'field')
        field%period = per
        call nn_map_build(field%fs, 2, 8, warp, map, status, period=per)
        call require(status == 0, 'map')
        call nn_mapped_cartesian_data(field, map, nphi, potential, a, status)
        call require(status == 0, 'trace of the dipole potential')
    end subroutine
    real(dp) function nystrom_energy(nt, np) result(e)
        integer, intent(in) :: nt, np
        type(nc_problem_t) :: problem
        type(nn_exterior_t) :: exterior
        real(dp), allocatable :: x(:, :)
        problem%source => source; problem%map => map
        call wall(nt, np, x)
        call nn_attach_exterior_nystrom(field, problem, x, nt, np, exterior, status)
        call require(status == 0, 'Nystrom exterior')
        e = dot_product(a, csc_matvec(problem%exterior, a))
    end function
    real(dp) function panel_energy() result(e)
        type(nc_problem_t) :: problem
        type(nn_exterior_t) :: exterior
        type(bem_pair_options_t) :: options
        type(bem_pair_report_t) :: report
        problem%source => source; problem%map => map
        options%maximum_degree = 40
        call nn_attach_exterior_mapped(field, problem, map, nphi, 10, options, &
            exterior, report, status)
        call require(status == 0, 'Galerkin exterior')
        e = dot_product(a, csc_matvec(problem%exterior, a))
    end function
    subroutine require(ok, label)
        logical, intent(in) :: ok
        character(*), intent(in) :: label
        if (ok) return
        print '(2a,i0)', trim(label), ': status ', status
        error stop 'Nystrom exterior gate'
    end subroutine
end program
