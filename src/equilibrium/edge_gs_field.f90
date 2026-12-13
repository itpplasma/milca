!> Free-boundary Grad-Shafranov field for the divertor layer
!> (docs/edge-divertor.md, Free-boundary equilibria): the flux of a gs_free
!> mesh file, sampled on a rectangular grid inside the FEM-BEM interface and
!> interpolated by the cubic spline of milca_edge_grid_field, with
!> B_phi = F/R.
module milca_edge_gs_field
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_grad_shafranov, only: gs_state_t, read_gs_mesh
    use milca_gs_field_readback, only: sample_gs_many
    use milca_edge_grid_field, only: edge_grid_field_t, grid_field_from_rz
    implicit none
    private
    public :: gs_mesh_read, gs_mesh_sample, gs_mesh_grid_field

contains

    subroutine gs_mesh_read(path, gs, status)
        character(*), intent(in) :: path
        type(gs_state_t), intent(out) :: gs
        integer, intent(out) :: status
        call read_gs_mesh(gs, path, status)
    end subroutine gs_mesh_read

    !> v(:, k) = (psi, B_R, B_Z, B_phi) at p(:, k) = (R, Z) [m]; psi is
    !> measured from the separatrix. status /= 0 if a point lies outside.
    subroutine gs_mesh_sample(gs, p, f, v, status)
        type(gs_state_t), intent(in) :: gs
        real(dp), intent(in) :: p(:, :), f
        real(dp), intent(out) :: v(:, :)
        integer, intent(out) :: status
        integer, allocatable :: sts(:)
        allocate (sts(size(p, 2)))
        call sample_gs_many(gs, p, f, v, sts)
        status = count(sts /= 0)
    end subroutine gs_mesh_sample

    !> Field on nr x nz nodes of box = (R1, R2, Z1, Z2) [m], B_phi = f/R.
    subroutine gs_mesh_grid_field(gs, box, nr, nz, f, g, status)
        type(gs_state_t), intent(in) :: gs
        real(dp), intent(in) :: box(4), f
        integer, intent(in) :: nr, nz
        type(edge_grid_field_t), intent(out) :: g
        integer, intent(out) :: status
        real(dp), allocatable :: p(:, :), v(:, :), bc(:, :, :)
        integer :: i, k
        allocate (p(2, nr*nz), v(4, nr*nz), bc(3, nr, nz))
        do k = 1, nz
            do i = 1, nr
                p(:, i + (k - 1)*nr) = [box(1) + (box(2) - box(1))*(i - 1)/real(nr - 1, dp), &
                    box(3) + (box(4) - box(3))*(k - 1)/real(nz - 1, dp)]
            end do
        end do
        call gs_mesh_sample(gs, p, f, v, status)
        if (status /= 0) return
        do k = 1, nz
            do i = 1, nr
                bc(:, i, k) = v([2, 4, 3], i + (k - 1)*nr)
            end do
        end do
        call grid_field_from_rz(g, box(1:2), box(3:4), bc, status)
    end subroutine gs_mesh_grid_field
end module milca_edge_gs_field
