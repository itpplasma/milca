!> Steady anisotropic heat transport in a fixed field with a 2/1 island, the
!! MILCA side of benchmarks/island-heat-jorek (README.md there):
!!   div(chi_perp grad T + (chi_par - chi_perp) b b.grad T) + S = 0,
!!   S = exp(-(r/0.3)^2), T = 0 at r = 1,
!! B = grad(phi) x grad(psi_h) + F grad(phi),
!! psi_h = F/(2 R0 q2) log(1 + q2 r^2/q0) + eps r^2 cos(2 theta + phi).
!! Prints T at phi = 0 along Z = 0 and along R = R0.
!! usage: island_heat CHI_PAR/CHI_PERP NR ORDER MODES NPHI
module island_heat_case
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_equilibrium_state, only: equilibrium_field_t, EQ_BR, EQ_BZ, EQ_BPHI
    use fortfem_meridian_fourier_scalar, only: meridian_fourier_source_t
    implicit none
    real(dp), parameter :: r0 = 3, ftor = 3, q0 = 1.5_dp, q2 = 1, eps = 1e-3_dp, sigma = 0.3_dp

    type, extends(equilibrium_field_t) :: island_field_t
    contains
        procedure :: sample => island_sample
    end type

    type, extends(meridian_fourier_source_t) :: gauss_source_t
    contains
        procedure :: source => gauss_source
    end type
contains
    subroutine circle_map(u, theta, x)
        real(dp), intent(in) :: u, theta
        real(dp), intent(out) :: x(2)
        x = [r0 + u*cos(theta), u*sin(theta)]
    end subroutine

    subroutine island_sample(field, points, values, statuses)
        class(island_field_t), intent(in) :: field
        real(dp), intent(in) :: points(:, :)
        real(dp), intent(out) :: values(:, :)
        integer, intent(out) :: statuses(:)
        real(dp) :: r, x, z, phi, d0, psi_r, psi_z
        integer :: i
        values = 0; statuses = 1
        if (size(points, 1) /= 3) return
        do i = 1, size(points, 2)
            r = points(1, i); z = points(2, i); phi = points(3, i); x = r - r0
            d0 = ftor/(r0*q0)/(1 + q2*(x*x + z*z)/q0)
            psi_r = d0*x + eps*(2*x*cos(phi) - 2*z*sin(phi))
            psi_z = d0*z - eps*(2*z*cos(phi) + 2*x*sin(phi))
            values(EQ_BR, i) = psi_z/r
            values(EQ_BZ, i) = -psi_r/r
            values(EQ_BPHI, i) = ftor/r
            statuses(i) = 0
        end do
    end subroutine

    subroutine gauss_source(self, t, x, f0, f, status)
        class(gauss_source_t), intent(in) :: self
        integer, intent(in) :: t
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: f0(:), f(:, :)
        integer, intent(out) :: status
        status = 1
        f = 0
        f0 = exp(-((x(1, :) - r0)**2 + x(2, :)**2)/sigma**2)
        if (t >= 1) status = 0
    end subroutine
end module

program island_heat
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use island_heat_case
    use milca_mhd_mesh, only: flux_mesh_t, flux_mesh_build, flux_mesh_locate
    use fortfem_meridian_feec_n, only: meridian_feec_t, meridian_feec_build, &
        meridian_point_basis_t, meridian_point_basis_init, meridian_point_basis
    use fortfem_meridian_fourier_scalar, only: meridian_fourier_value
    use milca_nonnested_transport, only: nt_conductivity_t, nt_report_t, nt_solve
    implicit none
    integer, parameter :: npts = 99
    type(flux_mesh_t) :: fm
    type(meridian_feec_t) :: fs
    type(meridian_point_basis_t) :: pb
    type(island_field_t), target :: field
    type(nt_conductivity_t) :: cond
    type(gauss_source_t) :: src
    type(nt_report_t) :: report
    real(dp), allocatable :: p(:), bc(:), rings(:), basis(:, :)
    real(dp) :: ratio, u, xp(2), xi, eta, th, tv(4)
    character(32) :: arg
    integer :: nr, order, modes, nphi, i, k, st, t
    call get_command_argument(1, arg); read (arg, *) ratio
    call get_command_argument(2, arg); read (arg, *) nr
    call get_command_argument(3, arg); read (arg, *) order
    call get_command_argument(4, arg); read (arg, *) modes
    call get_command_argument(5, arg); read (arg, *) nphi
    rings = [(real(i, dp)/nr, i=1, nr)]
    call flux_mesh_build(rings, 8, 4096, min(order, 3), circle_map, fm, st)
    if (st /= 0) error stop 'mesh'
    call meridian_feec_build(fm%mm, order, fs, st)
    if (st /= 0) error stop 'space'
    cond%field => field
    cond%chi_par = ratio; cond%chi_perp = 1
    allocate (bc(fs%n0*(2*modes + 1)))
    bc = 0
    call nt_solve(fs, modes, nphi, cond, src, bc, p, report, st)
    if (st /= 0) error stop 'solve'
    print '(a, es10.3, a, i0, a, i0, a, i0, a, i0, a, es10.3)', '# ratio ', ratio, ' nr ', nr, &
        ' order ', order, ' modes ', modes, ' ndof ', report%ndof, ' residual ', report%residual
    print '(a)', '# u  T(theta=0)  T(theta=pi/2)  T(theta=pi)  T(theta=3pi/2), phi = 0, u = r/a'
    call meridian_point_basis_init(fs, pb, st)
    allocate (basis(3, fs%nl0))
    do i = 0, npts
        u = 0.99_dp*i/npts
        do k = 1, 4
            th = (k - 1)*acos(-1.0_dp)/2
            call flux_mesh_locate(fm, [r0 + u*cos(th), u*sin(th)], max(u, 1e-12_dp), th, t, xi, eta, st)
            if (st /= 0) error stop 'locate'
            call meridian_point_basis(fs, pb, 0, t, xi, eta, xp, basis, st)
            tv(k) = meridian_fourier_value(fs%n0, modes, p, fs%sp(0)%dof(:, t), basis(1, :), 0.0_dp)
        end do
        print '(f8.5, 4es17.9)', u, tv
    end do
end program
