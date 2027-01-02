!> Cells along the surfaces of a single-null Solov'ev tokamak above a flat floor, for the tests of
!> cells_file in edge_transport. The sides across the surfaces follow the gradient of the flux, in the
!> legs they have equal steps in height.
module edge_cells_grid
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_solovev, only: edge_solovev_t, solovev_psin
    use milca_aligned_mesh, only: aligned_cells_t
    implicit none
    private
    public :: single_null_cells, CLOSED_CELL, OUTER_CELL, PRIVATE_CELL

    integer, parameter :: CLOSED_CELL = 1, OUTER_CELL = 2, PRIVATE_CELL = 3
contains

    !> around cells follow the closed surfaces and leg cells each leg. layers and width, the change of
    !> the normalised flux, belong to the closed, the outer and the private region. kind and layer,
    !> counted from the separatrix, describe each cell.
    subroutine single_null_cells(sv, floor_z, around, leg, layers, width, cells, kind, layer)
        type(edge_solovev_t), intent(in) :: sv
        real(dp), intent(in) :: floor_z, width(3)
        integer, intent(in) :: around, leg, layers(3)
        type(aligned_cells_t), intent(out) :: cells
        integer, allocatable, intent(out) :: kind(:), layer(:)
        real(dp), allocatable :: line(:, :, :)
        real(dp) :: angle, near(2)
        integer :: j, k
        allocate (cells%corner(2, 0), cells%cell(4, 0), kind(0), layer(0))
        ! Places on the separatrix from one side of the X-point around the axis to the other.
        allocate (line(2, 0:maxval(layers), 0:around + 2*leg))
        angle = atan2(sv%xpoint(2) - sv%axis(2), sv%xpoint(1) - sv%axis(1))
        do k = 1, 2
            do j = 0, around
                if (modulo(j, around) == 0) then
                    line(:, 0, j) = sv%xpoint
                    call across(k, merge([0.0_dp, 1.0_dp], [merge(1.0_dp, -1.0_dp, j == 0), 0.0_dp], &
                        k == 1), line(:, :layers(k), j))
                else
                    associate (way => [cos(angle + 8*atan(1.0_dp)*j/around), &
                            sin(angle + 8*atan(1.0_dp)*j/around)])
                        near = sv%axis
                        do while (solovev_psin(sv, near + way/50) < 1)
                            near = near + way/50
                        end do
                        line(:, 0, j) = root(near, near + way/50, 1.0_dp)
                    end associate
                    call across(k, [0.0_dp, 0.0_dp], line(:, :layers(k), j))
                end if
            end do
            if (k == 1) then
                call add(line(:, :layers(1), 0:around), CLOSED_CELL)
            else
                line(:, :, leg:leg + around) = line(:, :, 0:around)
                call down(line(:, :layers(2), leg:0:-1), -1)
                call down(line(:, :layers(2), leg + around:around + 2*leg), 1)
                call add(line(:, :layers(2), :), OUTER_CELL)
            end if
        end do
        line(:, 0, leg) = sv%xpoint
        call across(3, [0.0_dp, -1.0_dp], line(:, :layers(3), leg))
        call down(line(:, :layers(3), leg:0:-1), -1)
        call down(line(:, :layers(3), leg:2*leg), 1)
        call add(line(:, :layers(3), :2*leg), PRIVATE_CELL)
    contains
        !> Along the gradient of the flux from p(:, 0), at the X-point first a little way along start.
        subroutine across(region, start, p)
            integer, intent(in) :: region
            real(dp), intent(in) :: start(2)
            real(dp), intent(inout) :: p(:, 0:)
            real(dp) :: x(2), g(2), step, psi
            integer :: i, n, way
            way = merge(1, -1, region == 2)
            x = p(:, 0) + 1e-3_dp*start
            psi = solovev_psin(sv, x)
            do i = 1, ubound(p, 2)
                step = 1 + way*width(region)*i/ubound(p, 2) - psi
                do n = 1, 200
                    g = slope(x)
                    g = slope(x + g/sum(g**2)*step/400)
                    x = x + g/sum(g**2)*step/200
                end do
                psi = psi + step
                p(:, i) = x
            end do
        end subroutine across

        function slope(x) result(g)
            real(dp), intent(in) :: x(2)
            real(dp) :: g(2)
            real(dp), parameter :: h = 1e-5_dp
            g = [solovev_psin(sv, x + [h, 0.0_dp]) - solovev_psin(sv, x - [h, 0.0_dp]), &
                solovev_psin(sv, x + [0.0_dp, h]) - solovev_psin(sv, x - [0.0_dp, h])]/(2*h)
        end function slope

        !> Down the leg on the left, way = 1, or the right of the X-point from p(:, :, 1) to the floor.
        subroutine down(p, way)
            real(dp), intent(inout) :: p(:, 0:, 0:)
            integer, intent(in) :: way
            real(dp) :: x(2), z, level
            integer :: i, n
            do i = 0, ubound(p, 2)
                level = solovev_psin(sv, p(:, i, 0))
                if (i == 0) level = 1
                do n = 1, ubound(p, 3)
                    z = p(2, i, 0) + (floor_z - p(2, i, 0))*n/ubound(p, 3)
                    ! From the lowest flux at this height outwards.
                    x = [sv%xpoint(1), z]
                    do while (solovev_psin(sv, x - [way*1e-3_dp, 0.0_dp]) < solovev_psin(sv, x) .or. &
                        solovev_psin(sv, x) < level)
                        x(1) = x(1) - way*1e-3_dp
                        if (abs(x(1) - sv%xpoint(1)) > 1) error stop 'leg'
                    end do
                    p(:, i, n) = root(x + [way*1e-3_dp, 0.0_dp], x, level)
                end do
            end do
        end subroutine down

        !> Where the flux between a and b takes the value level.
        function root(a, b, level) result(x)
            real(dp), intent(in) :: a(2), b(2), level
            real(dp) :: x(2), lo(2), hi(2)
            integer :: n
            lo = a; hi = b
            do n = 1, 60
                x = (lo + hi)/2
                if (solovev_psin(sv, x) < level) then
                    lo = x
                else
                    hi = x
                end if
            end do
        end function root

        subroutine add(p, region)
            real(dp), intent(in) :: p(:, 0:, 0:)
            integer, intent(in) :: region
            integer :: id(0:ubound(p, 2), 0:ubound(p, 3)), i, n, c(4)
            real(dp) :: q(2, 4)
            do n = 0, ubound(p, 3)
                do i = 0, ubound(p, 2)
                    id(i, n) = place(p(:, i, n))
                end do
            end do
            do n = 1, ubound(p, 3)
                do i = 1, ubound(p, 2)
                    c = [id(i - 1, n - 1), id(i - 1, n), id(i, n), id(i, n - 1)]
                    q = cells%corner(:, c)
                    if ((q(1, 3) - q(1, 1))*(q(2, 4) - q(2, 2)) < &
                        (q(2, 3) - q(2, 1))*(q(1, 4) - q(1, 2))) c = c([2, 1, 4, 3])
                    cells%cell = reshape([cells%cell, c], [4, size(kind) + 1])
                    kind = [kind, region]; layer = [layer, i]
                end do
            end do
        end subroutine add

        !> Corner at x, a new one if there is none.
        integer function place(x)
            real(dp), intent(in) :: x(2)
            do place = 1, size(cells%corner, 2)
                if (norm2(cells%corner(:, place) - x) < 1e-7_dp) return
            end do
            cells%corner = reshape([cells%corner, x], [2, place])
        end function place
    end subroutine single_null_cells
end module edge_cells_grid
