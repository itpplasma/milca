!> Free-boundary Grad-Shafranov field for the divertor layer
!> (docs/edge-divertor.md, Free-boundary equilibria): the flux of a gs_free
!> mesh file, sampled on a rectangular grid inside the FEM-BEM interface and
!> interpolated by the cubic spline of milca_edge_grid_field, with
!> B_phi = F/R. The flux may also come from a G-EQDSK file.
module milca_edge_gs_field
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_status, only: fortnum_status_t, FORTNUM_OK
    use fortnum_tensor_bspline, only: tensor_bspline_t, tensor_bspline_init, &
        tensor_bspline_eval_grad
    use milca_grad_shafranov, only: gs_state_t, read_gs_mesh
    use milca_gs_field_readback, only: sample_gs_many
    use milca_edge_grid_field, only: edge_grid_field_t, grid_field_from_rz
    implicit none
    private
    public :: gs_mesh_read, gs_mesh_sample, gs_mesh_grid_field, geqdsk_grid_field

    real(dp), parameter :: pi = acos(-1.0_dp)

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

    !> Field of the flux in a G-EQDSK file on the nodes of its grid, with B_phi = f/R as
    !> outside of the plasma. axis is the magnetic axis of the file. per_turn: the flux is
    !> that of the whole torus [Wb] instead of [Wb/rad]. The sign of the flux follows from the
    !> plasma current in the file, because files differ in it. status /= 0 if the file is not readable.
    subroutine geqdsk_grid_field(path, per_turn, f, g, axis, status)
        character(*), intent(in) :: path
        logical, intent(in) :: per_turn
        real(dp), intent(in) :: f
        type(edge_grid_field_t), intent(out) :: g
        real(dp), intent(out) :: axis(2)
        integer, intent(out) :: status
        character(48) :: header
        type(tensor_bspline_t) :: spline
        type(fortnum_status_t) :: fs
        real(dp), allocatable :: psi(:, :), bc(:, :, :), profile(:)
        real(dp) :: size1(5), axis1(5), rest(10), r(2), z(2), value(1, 1), slope(3, 1, 1), x
        integer :: unit, k, nr, nz, i, unused
        axis = 0
        open (newunit=unit, file=path, status='old', action='read', iostat=status)
        if (status /= 0) return
        read (unit, '(a48,3i4)', iostat=status) header, unused, nr, nz
        if (status == 0) read (unit, '(5e16.9)', iostat=status) size1, axis1, rest
        if (status == 0 .and. min(nr, nz) < 4) status = 1
        if (status == 0) then
            allocate (psi(nr, nz), profile(nr), bc(3, nr, nz))
            do k = 1, 4
                read (unit, '(5e16.9)', iostat=status) profile
                if (status /= 0) exit
            end do
        end if
        if (status == 0) read (unit, '(5e16.9)', iostat=status) psi
        close (unit)
        if (status /= 0) return
        if (per_turn) psi = psi/(2*pi)
        ! Ampere: with B_R = -psi_Z/R the flux falls outwards for a positive current
        if (rest(1)*(axis1(3) - axis1(4)) < 0) psi = -psi
        axis = axis1(:2)
        r = [size1(4), size1(4) + size1(1)]
        z = size1(5) + [-0.5_dp, 0.5_dp]*size1(2)
        call tensor_bspline_init(spline, [(r(1) + (r(2) - r(1))*i/(nr - 1), i=0, nr - 1)], &
            [(real(i, dp), i=0, 3)], [(z(1) + (z(2) - z(1))*i/(nz - 1), i=0, nz - 1)], &
            reshape(spread(psi, 2, 4), [1, nr, 4, nz]), 3, [.false., .true., .false.], &
            [0.0_dp, 4.0_dp, 0.0_dp], fs)
        status = 1
        if (fs%code /= FORTNUM_OK) return
        do k = 1, nz
            do i = 1, nr
                x = r(1) + (r(2) - r(1))*(i - 1)/(nr - 1)
                call tensor_bspline_eval_grad(spline, reshape([x, 0.0_dp, &
                    z(1) + (z(2) - z(1))*(k - 1)/(nz - 1)], [3, 1]), value, slope, fs)
                if (fs%code /= FORTNUM_OK) return
                bc(:, i, k) = [-slope(3, 1, 1), f, slope(1, 1, 1)]/x
            end do
        end do
        call grid_field_from_rz(g, r, z, bc, status)
    end subroutine geqdsk_grid_field
end module milca_edge_gs_field
