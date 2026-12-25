program test_reduced_state
    ! The state of reduced MHD from a nested equilibrium, here a rotating ellipse without pressure:
    ! the total field is tangential to the flux surfaces, u from the field and j from the
    ! current of the equilibrium obey Ampere's law.
    ! Usage: test_reduced_state WOUT
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortfem_meridian_feec_n, only: meridian_lagrange_nodes
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_equilibrium_nonnested, only: free_b_field_t
    use milca_nonnested_coupled, only: nc_problem_t
    use milca_nonnested_mapped, only: nn_map_t
    use milca_reduced_mhd, only: rm_layout_t, rm_layout, rm_residual
    use milca_reduced_state, only: rm_nested_state
    implicit none
    integer, parameter :: rings(2) = [4, 8]
    type(vmec_flux_t), target :: eq
    character(1024) :: path
    character(256) :: reason
    real(dp) :: normal(2), ampere(2)
    integer :: status, k
    call get_command_argument(1, path)
    call vmec_flux_read(trim(path), 1.0_dp, eq, status, reason)
    if (status /= 0) error stop 'equilibrium'
    do k = 1, 2
        call errors(rings(k), normal(k), ampere(k))
        print '(a, i0, a, 2es10.2)', 'rings ', rings(k), ', field across the surfaces, error of Ampere''s law ', &
            normal(k), ampere(k)
    end do
    ! The model drops the change of B along B_v, of relative size (a/(q R0))^2 = 1e-2, which the
    ! tilt of B_v against the surfaces, 0.05, turns into 5e-4 across them.
    if (normal(2) > 5.0e-4_dp) error stop 'the field crosses the surfaces'
    if (ampere(2) > 2.0e-4_dp .or. ampere(2) > 0.5_dp*ampere(1)) error stop 'Ampere''s law'
contains
    subroutine errors(n, normal, ampere)
        ! normal: |B.grad rho^2|/(|B| |grad rho^2|). ampere: residual over its part with u.
        integer, intent(in) :: n
        real(dp), intent(out) :: normal, ampere
        type(free_b_field_t), target :: field
        type(nc_problem_t) :: problem
        type(nn_map_t), target :: map
        type(rm_layout_t) :: lay
        real(dp), allocatable :: x(:), r(:), part(:), stiff(:), nodes(:, :), label(:)
        real(dp) :: along, across
        integer :: i
        problem%g_par = 1; problem%g_perp = 1; problem%closure%drive = 'V'
        problem%source => nothing
        call rm_nested_state(eq, eq%b0, [(i/real(n, dp), i=1, n)], 2, 3, field, problem, map, x, status, reason)
        if (status /= 0) error stop 'state'
        lay = rm_layout(field)
        problem%chi_par = 1; problem%chi_perp = 1
        call rm_residual(field, problem, x, r, status)
        if (status /= 0) error stop 'residual'
        part = x; part(lay%ij + 1:lay%ip) = 0
        call rm_residual(field, problem, part, stiff, status)
        ampere = norm2(r(lay%ij + 1:lay%ip))/norm2(stiff(lay%ij + 1:lay%ip))
        ! The conduction of rho^2 - 1 along B and in all directions
        call meridian_lagrange_nodes(field%fs, nodes)
        label = sum((nodes - spread(field%centre, 2, lay%n0))**2, 1)
        label = label/maxval(label) - 1
        x(lay%ip + 1:lay%iphi) = 0; x(lay%ip + 1:lay%ip + lay%n0) = label
        problem%chi_perp = 1.0e-12_dp
        call rm_residual(field, problem, x, r, status)
        along = dot_product(label, r(lay%ip + 1:lay%ip + lay%n0))
        problem%chi_perp = 1
        call rm_residual(field, problem, x, r, status)
        across = dot_product(label, r(lay%ip + 1:lay%ip + lay%n0))
        normal = sqrt(along/across)
    end subroutine

    real(dp) function nothing(x)
        real(dp), intent(in) :: x(2)
        nothing = 0*x(1)
    end function
end program test_reduced_state
