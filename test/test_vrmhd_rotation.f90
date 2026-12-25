program test_vrmhd_rotation
    ! Rotation of a section by 2 pi/3 on a mesh with three-fold symmetry, against fields whose
    ! rotation is known, and the basis of the fields that repeat after it.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_vrmhd_cylinder
    use milca_vrmhd_rotation, only: vrmhd_rotation, vrmhd_rotation_reduction
    use milca_vrmhd_section, only: vrmhd_section_t, vrmhd_section_build
    use fortfem_meridian_curved_mesh, only: meridian_mesh_t
    use fortfem_meridian_feec_n, only: meridian_lagrange_nodes
    use fortsparse, only: csc_t, csc_matvec
    implicit none
    integer, parameter :: m = 3
    real(dp), parameter :: c = cos(2*acos(-1.0_dp)/m), s = sin(2*acos(-1.0_dp)/m)
    type(vrmhd_cylinder_case_t) :: case
    type(vrmhd_cylinder_profile_t) :: prof
    type(meridian_mesh_t) :: mesh
    type(vrmhd_section_t) :: op
    type(csc_t) :: rotation, reduction
    real(dp), allocatable :: u(:), v(:), nodes(:, :), y(:)
    integer, allocatable :: representative(:)
    logical, allocatable :: free(:)
    integer :: i, k, n, st
    case%mode = [m, 1]
    case%q_width = 0.7_dp
    call vrmhd_cylinder_profiles(case, prof, st)
    call check(st == 0, 'profiles')
    call vrmhd_cylinder_mesh([0.3_dp, 0.6_dp, 1.0_dp], 9, 3.0_dp, mesh, st)
    call check(st == 0, 'mesh')
    call vrmhd_section_build(mesh, vrmhd_cylinder_symmetry(case), 3, 1, op, st, scalar_degree=2, &
        velocity_degree=3, coordinate_coframe=.true.)
    call check(st == 0, 'section')
    call vrmhd_rotation(op, m, rotation, st)
    call check(st == 0, 'rotation')
    ! A symmetric state has vector fields A and J around and along the axis.
    allocate (u(op%ndof), v(op%ndof))
    call vrmhd_cylinder_state(op, prof, u, st)
    call check(st == 0, 'state')
    call check(maxval(abs(csc_matvec(rotation, u) - u)) < 1.0e-10_dp*maxval(abs(u)), 'axisymmetric state')
    ! The uniform velocity (1, 0, 0) and the density x turn with the angle.
    u = 0; v = 0
    n = op%offset(3) - op%offset(2)
    u(op%offset(2) + 1:op%offset(3)) = 1
    v(op%offset(2) + 1:op%offset(3)) = c
    v(op%offset(3) + 1:op%offset(4)) = s
    call meridian_lagrange_nodes(op%scalar_fs, nodes)
    u(op%offset(1) + 1:op%offset(2)) = nodes(1, :)
    v(op%offset(1) + 1:op%offset(2)) = c*nodes(1, :) + s*nodes(2, :)
    call check(maxval(abs(csc_matvec(rotation, u) - v)) < 1.0e-10_dp, 'uniform velocity and density x')
    call check(n > 0, 'velocity')
    ! Three rotations are none, for the vector potential and the current too.
    call random_seed(put=[(17*i, i=1, 64)])
    call random_number(u)
    v = u
    do k = 1, m
        v = csc_matvec(rotation, v)
    end do
    call check(maxval(abs(v - u)) < 1.0e-9_dp, 'full turn')
    free = .not. op%fixed
    call vrmhd_rotation_reduction(op, m, free, reduction, representative, st)
    call check(st == 0, 'reduction')
    ! The mean over the rotations of any field is one of the fields of the basis.
    where (op%fixed) u = 0
    v = u
    do k = 1, m - 1
        v = csc_matvec(rotation, v)
        u = u + v
    end do
    y = u(representative)
    call check(maxval(abs(csc_matvec(reduction, y) - u)) < 1.0e-9_dp, 'basis of the symmetric fields')
    call check(abs(real(size(y), dp)*m/count(free) - 1) < 0.02_dp, 'size of the basis')
    print '(a, 2i7)', 'PASS rotation, unknowns ', count(free), size(y)
contains
    subroutine check(ok, name)
        logical, intent(in) :: ok
        character(*), intent(in) :: name
        if (ok) return
        print '(a)', 'FAIL '//name
        error stop 1
    end subroutine
end program test_vrmhd_rotation
