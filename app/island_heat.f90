!> Steady anisotropic heat transport in a fixed field with a 2/1 island, the
!! MILCA side of benchmarks/island-heat-jorek (README.md there):
!!   div(chi_perp grad T + (chi_par - chi_perp) b b.grad T) + S = 0,
!!   S = exp(-(r/0.3)^2), T = 0 at r = 1,
!! B = grad(phi) x grad(psi_h) + F grad(phi),
!! psi_h = F/(2 R0 q2) log(1 + q2 r^2/q0) + eps r^2 cos(2 theta + phi).
!! Prints T at phi = 0 along Z = 0 and along R = R0.
!! usage: island_heat CHI_PAR/CHI_PERP NR ORDER MODES NPHI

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
    if (st /= 0) error stop 'point basis'
    allocate (basis(3, fs%nl0))
    do i = 0, npts
        u = 0.99_dp*i/npts
        do k = 1, 4
            th = (k - 1)*acos(-1.0_dp)/2
            call flux_mesh_locate(fm, [r0 + u*cos(th), u*sin(th)], max(u, 1e-12_dp), th, t, xi, eta, st)
            if (st /= 0) error stop 'locate'
            call meridian_point_basis(fs, pb, 0, t, xi, eta, xp, basis, st)
            if (st /= 0) error stop 'basis'
            tv(k) = meridian_fourier_value(fs%n0, modes, p, fs%sp(0)%dof(:, t), basis(1, :), 0.0_dp)
        end do
        print '(f8.5, 4es17.9)', u, tv
    end do
end program
