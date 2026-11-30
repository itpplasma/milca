module nn_exterior_mapped_case
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), r0 = 3.0_dp, minor = 0.5_dp
    integer, parameter :: per = 3
contains
    subroutine mapping(u, theta, x)
        real(dp), intent(in) :: u, theta
        real(dp), intent(out) :: x(2)
        x = [r0 + minor*u*cos(theta), minor*u*sin(theta)]
    end subroutine
    subroutine warp(x, phi, y)
        ! Ellipse rotating once per field period about (r0, 0).
        real(dp), intent(in) :: x(2), phi
        real(dp), intent(out) :: y(2)
        real(dp) :: q(2, 2), d(2)
        q = reshape([cos(per*phi), sin(per*phi), -sin(per*phi), cos(per*phi)], [2, 2])
        d = matmul(transpose(q), x - [r0, 0.0_dp])
        y = [r0, 0.0_dp] + matmul(q, [1.15_dp*d(1), 0.87_dp*d(2)])
    end subroutine
    function source(x) result(s)
        real(dp), intent(in) :: x(2)
        real(dp) :: s
        s = 0*x(1)
    end function
end module

program test_nonnested_exterior_mapped
    ! The exterior energy a^T H a of one P-periodic field, represented with
    ! field period P (P circulant sectors, harmonic 0) and with period 1
    ! (modes n P, one sector), on the same mapped wall: equal to roundoff.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use nn_exterior_mapped_case, only: pi, r0, minor, per, mapping, warp, source
    use milca_mhd_mesh, only: flux_mesh_t, flux_mesh_build
    use milca_coils_3d, only: coil_mu0
    use milca_equilibrium_nonnested, only: free_b_field_t, nn_build
    use milca_nonnested_mapped, only: nn_map_t, nn_map_build
    use milca_nonnested_coupled, only: nc_problem_t, nc_layout_t, nc_layout, nc_fixed
    use milca_nonnested_exterior, only: nn_exterior_t, nn_attach_exterior_mapped
    use fortfem_parametric_bem_high_order, only: bem_pair_options_t, bem_pair_report_t
    use fortsparse, only: csc_matvec
    implicit none
    type(flux_mesh_t) :: mesh
    type(free_b_field_t) :: fp, f1
    type(nn_map_t), target :: mp, m1
    type(nc_problem_t) :: pp, p1
    type(nc_layout_t) :: lp, l1
    type(nn_exterior_t) :: ep, e1
    type(bem_pair_options_t) :: options
    type(bem_pair_report_t) :: report
    real(dp), allocatable :: ap(:), a1(:)
    real(dp) :: energy_p, energy_1, error
    integer, parameter :: modes = 1, nphi = 6, degree = 10
    integer :: status, b, n, i
    call flux_mesh_build([1.0_dp], 4, 24, 2, mapping, mesh, status)
    call require(status == 0, 'mesh')
    call nn_build(mesh, 2, modes, [r0, 0.0_dp], minor, 0.0_dp, coil_mu0, fp, status)
    call require(status == 0, 'period-P field')
    fp%period = per
    call nn_build(mesh, 2, per*modes, [r0, 0.0_dp], minor, 0.0_dp, coil_mu0, f1, status)
    call require(status == 0, 'period-1 field')
    call nn_map_build(fp%fs, 2, 8, warp, mp, status, period=per)
    call require(status == 0, 'period-P map')
    call nn_map_build(f1%fs, 2*per, 8*per, warp, m1, status, period=1)
    call require(status == 0, 'period-1 map')
    pp%source => source; pp%map => mp
    p1%source => source; p1%map => m1
    options%maximum_degree = 40
    call nn_attach_exterior_mapped(fp, pp, mp, nphi, degree, options, ep, report, status)
    call require(status == 0, 'period-P exterior')
    call nn_attach_exterior_mapped(f1, p1, m1, per*nphi, degree, options, e1, report, &
        status)
    call require(status == 0, 'period-1 exterior')
    lp = nc_layout(fp); l1 = nc_layout(f1)
    ! The same field: block b of mode n in period P is mode n P in period 1.
    allocate (ap(lp%na), a1(l1%na)); a1 = 0
    ap = [(sin(1.7_dp*i) + 0.3_dp*cos(0.4_dp*i), i=1, lp%na)]
    a1(1:lp%na1) = ap(1:lp%na1)
    do n = 1, modes
        do b = 0, 1
            a1((2*n*per - 1 + b)*l1%na1 + 1:(2*n*per + b)*l1%na1) = &
                ap((2*n - 1 + b)*lp%na1 + 1:(2*n + b)*lp%na1)
        end do
    end do
    energy_p = dot_product(ap, csc_matvec(pp%exterior, ap))
    energy_1 = dot_product(a1, csc_matvec(p1%exterior, a1))
    error = abs(energy_p - energy_1)/abs(energy_1)
    print '(a,3es16.8)', 'exterior energy period P, period 1, relative difference ', &
        energy_p, energy_1, error
    call require(energy_1 > 0, 'positive exterior energy')
    call require(error < 1.0e-10_dp, 'period-P circulant energy')
    call require(count(nc_fixed(fp, pp)) < count(nc_fixed(fp)), 'boundary A dofs free')
    print '(a)', 'PASS: mapped period-P exterior'
contains
    subroutine require(ok, label)
        logical, intent(in) :: ok
        character(*), intent(in) :: label
        if (ok) return
        print '(2a,i0)', trim(label), ': status ', status
        error stop 'mapped exterior gate'
    end subroutine
end program
