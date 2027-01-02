!> Interpolated field (docs/edge-divertor.md): cubic tensor B-spline of the
!> cylindrical components (B_R, B_phi, B_Z) of another field on a grid
!> (R, phi, Z) over one field period, periodic in phi. Its Jacobian is the
!> exact derivative of the spline (cyl_to_cart); div B vanishes only up to
!> the interpolation error.
module milca_edge_grid_field
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_status, only: fortnum_status_t, FORTNUM_OK
    use fortnum_tensor_bspline, only: tensor_bspline_t, tensor_bspline_init, &
        tensor_bspline_eval, tensor_bspline_eval_grad
    use milca_edge_field, only: edge_field_t, edge_field_cyl, FIELD_OK, FIELD_OUTSIDE
    use milca_edge_divertor_leaves, only: cyl_to_cart
    implicit none
    private
    public :: edge_grid_field_t, grid_field_build, grid_field_from_rz, grid_field_from_values

    real(dp), parameter :: pi = acos(-1.0_dp)

    type, extends(edge_field_t) :: edge_grid_field_t
        real(dp) :: lo(2) = 0, hi(2) = 0, period = 2*pi
        type(tensor_bspline_t) :: spline
    contains
        procedure :: eval => grid_eval
    end type
contains

    !> Tabulate field on nr x nphi x nz nodes of [r1, r2] x [0, 2 pi/periods)
    !> x [z1, z2].
    subroutine grid_field_build(g, field, r, z, nr, nphi, nz, status)
        type(edge_grid_field_t), intent(out) :: g
        class(edge_field_t), intent(in) :: field
        real(dp), intent(in) :: r(2), z(2)
        integer, intent(in) :: nr, nphi, nz
        integer, intent(out) :: status
        real(dp), allocatable :: y(:, :, :, :)
        integer :: i, j, k, bad, st
        status = 1
        if (nr < 4 .or. nphi < 4 .or. nz < 4) return
        allocate (y(3, nr, nphi, nz))
        bad = 0
        !$omp parallel do collapse(2) private(i, st) reduction(+:bad)
        do k = 1, nz
            do j = 1, nphi
                do i = 1, nr
                    call edge_field_cyl(field, r(1) + (r(2) - r(1))*(i - 1)/(nr - 1), &
                        2*pi/max(field%periods, 1)*(j - 1)/nphi, &
                        z(1) + (z(2) - z(1))*(k - 1)/(nz - 1), y(:, i, j, k), st)
                    if (st /= FIELD_OK) bad = bad + 1
                end do
            end do
        end do
        !$omp end parallel do
        if (bad == 0) call grid_field_from_values(g, field%periods, r, z, y, status)
    end subroutine grid_field_build

    !> Axisymmetric field from (B_R, B_phi, B_Z) = bc(:, i, k) on the nodes
    !> of [r1, r2] x [z1, z2].
    subroutine grid_field_from_rz(g, r, z, bc, status)
        type(edge_grid_field_t), intent(out) :: g
        real(dp), intent(in) :: r(2), z(2), bc(:, :, :)
        integer, intent(out) :: status
        call grid_field_from_values(g, 0, r, z, spread(bc, 3, 4), status)
    end subroutine grid_field_from_rz

    !> Field from (B_R, B_phi, B_Z) = bc(:, i, j, k) on the nodes of
    !> [r1, r2] x [0, 2 pi/periods) x [z1, z2].
    subroutine grid_field_from_values(g, periods, r, z, bc, status)
        type(edge_grid_field_t), intent(out) :: g
        integer, intent(in) :: periods
        real(dp), intent(in) :: r(2), z(2), bc(:, :, :, :)
        integer, intent(out) :: status
        integer :: i, n(4)
        type(fortnum_status_t) :: fs
        status = 1
        n = shape(bc)
        if (n(1) /= 3 .or. any(n(2:) < 4)) return
        g%periods = periods
        g%period = 2*pi/max(periods, 1)
        g%lo = [r(1), z(1)]
        g%hi = [r(2), z(2)]
        if (maxval(abs(bc - spread(bc(:, :, 1, :), 3, n(3)))) <= 0) then
            ! Equal planes: the spline along them would cost four times as much for nothing.
            call tensor_bspline_init(g%spline, &
                [(r(1) + (r(2) - r(1))*i/real(n(2) - 1, dp), i=0, n(2) - 1)], &
                [(z(1) + (z(2) - z(1))*i/real(n(4) - 1, dp), i=0, n(4) - 1)], bc(:, :, 1, :), 3, &
                [.false., .false.], [0.0_dp, 0.0_dp], fs)
            if (fs%code == FORTNUM_OK) status = 0
            return
        end if
        call tensor_bspline_init(g%spline, &
            [(r(1) + (r(2) - r(1))*i/real(n(2) - 1, dp), i=0, n(2) - 1)], &
            [(g%period*i/real(n(3), dp), i=0, n(3) - 1)], &
            [(z(1) + (z(2) - z(1))*i/real(n(4) - 1, dp), i=0, n(4) - 1)], bc, 3, &
            [.false., .true., .false.], [0.0_dp, g%period, 0.0_dp], fs)
        if (fs%code == FORTNUM_OK) status = 0
    end subroutine grid_field_from_values

    subroutine grid_eval(self, x, b, status, jac)
        class(edge_grid_field_t), intent(in) :: self
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: b(3)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: jac(3, 3)
        real(dp) :: p(3, 1), f(3, 1), d(3, 3, 1), d2(2, 3, 1), r, j(9)
        type(fortnum_status_t) :: fs
        r = sqrt(x(1)**2 + x(2)**2)
        b = 0
        status = FIELD_OUTSIDE
        if (r < self%lo(1) .or. r > self%hi(1) .or. x(3) < self%lo(2) .or. &
            x(3) > self%hi(2)) return
        if (self%spline%ndim == 2) then
            p(:2, 1) = [r, x(3)]
            d = 0
            if (present(jac)) then
                call tensor_bspline_eval_grad(self%spline, p(:2, :), f, d2, fs)
                d(1, :, 1) = d2(1, :, 1); d(3, :, 1) = d2(2, :, 1)
            else
                call tensor_bspline_eval(self%spline, p(:2, :), f, fs)
            end if
        else
            p(:, 1) = [r, modulo(atan2(x(2), x(1)), self%period), x(3)]
            call tensor_bspline_eval_grad(self%spline, p, f, d, fs)
        end if
        ! d(derivative R, phi, Z; component)
        call cyl_to_cart(x(1), x(2), f(1, 1), f(2, 1), f(3, 1), d(1, 1, 1), d(2, 1, 1), &
            d(3, 1, 1), d(1, 2, 1), d(2, 2, 1), d(3, 2, 1), d(1, 3, 1), d(2, 3, 1), &
            d(3, 3, 1), b(1), b(2), b(3), j(1), j(2), j(3), j(4), j(5), j(6), j(7), j(8), j(9))
        if (present(jac)) jac = transpose(reshape(j, [3, 3]))
        status = FIELD_OK
    end subroutine grid_eval
end module milca_edge_grid_field
