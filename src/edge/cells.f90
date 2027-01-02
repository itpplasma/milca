!> Cells of a cylindrical grid on which volume sources are given and Monte
!> Carlo tallies are returned (docs/wall-loads.md). They cover the full
!> torus; planes = 1 is an axisymmetric quantity.
module milca_edge_cells
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_rng, only: rng_t, rng_uniform
    implicit none
    private
    public :: edge_cells_t, cells_build, cell_of, cell_empty, cell_volume, cell_centre, cells_draw

    real(dp), parameter :: pi = acos(-1.0_dp)

    !> Cells between the edges r(1:nr+1), z(1:nz+1) [m] and planes sectors
    !> of the torus; cell index i + nr ((k - 1) + planes (j - 1)).
    type :: edge_cells_t
        integer :: nr = 0, nz = 0, planes = 1, n = 0
        real(dp), allocatable :: r(:), z(:)
        !> Cells beyond the surfaces that end the plasma. None are empty if it is not allocated.
        logical, allocatable :: empty(:)
    end type
contains

    subroutine cells_build(c, r, z, nr, nz, planes)
        type(edge_cells_t), intent(out) :: c
        real(dp), intent(in) :: r(2), z(2)
        integer, intent(in) :: nr, nz, planes
        integer :: i
        c%nr = nr; c%nz = nz; c%planes = planes; c%n = nr*nz*planes
        c%r = [(r(1) + (r(2) - r(1))*i/nr, i=0, nr)]
        c%z = [(z(1) + (z(2) - z(1))*i/nz, i=0, nz)]
    end subroutine cells_build

    !> Cell of the Cartesian point x, 0 outside of the grid.
    pure integer function cell_of(c, x) result(n)
        type(edge_cells_t), intent(in) :: c
        real(dp), intent(in) :: x(3)
        integer :: i, j, k
        n = 0
        i = floor((hypot(x(1), x(2)) - c%r(1))/(c%r(2) - c%r(1)))
        j = floor((x(3) - c%z(1))/(c%z(2) - c%z(1)))
        if (i < 0 .or. i >= c%nr .or. j < 0 .or. j >= c%nz) return
        k = 0
        if (c%planes > 1) &
            k = min(c%planes - 1, int(modulo(atan2(x(2), x(1)), 2*pi)/(2*pi)*c%planes))
        n = 1 + i + c%nr*(k + c%planes*j)
    end function cell_of

    !> Whether the Cartesian point x lies beyond the plasma.
    pure logical function cell_empty(c, x) result(empty)
        type(edge_cells_t), intent(in) :: c
        real(dp), intent(in) :: x(3)
        integer :: n
        empty = .false.
        if (.not. allocated(c%empty)) return
        n = cell_of(c, x)
        if (n > 0) empty = c%empty(n)
    end function cell_empty

    pure subroutine cell_split(c, n, i, k, j)
        type(edge_cells_t), intent(in) :: c
        integer, intent(in) :: n
        integer, intent(out) :: i, k, j
        i = mod(n - 1, c%nr) + 1
        k = mod((n - 1)/c%nr, c%planes) + 1
        j = (n - 1)/(c%nr*c%planes) + 1
    end subroutine cell_split

    pure real(dp) function cell_volume(c, n) result(v)
        type(edge_cells_t), intent(in) :: c
        integer, intent(in) :: n
        integer :: i, k, j
        call cell_split(c, n, i, k, j)
        v = pi*(c%r(i + 1)**2 - c%r(i)**2)*(c%z(j + 1) - c%z(j))/c%planes
    end function cell_volume

    !> Cartesian centre of a cell.
    pure function cell_centre(c, n) result(x)
        type(edge_cells_t), intent(in) :: c
        integer, intent(in) :: n
        real(dp) :: x(3), r, phi
        integer :: i, k, j
        call cell_split(c, n, i, k, j)
        r = (c%r(i) + c%r(i + 1))/2
        phi = 2*pi*(k - 0.5_dp)/c%planes
        x = [r*cos(phi), r*sin(phi), (c%z(j) + c%z(j + 1))/2]
    end function cell_centre

    !> Uniform point in the volume of a cell.
    subroutine cells_draw(c, n, g, x)
        type(edge_cells_t), intent(in) :: c
        integer, intent(in) :: n
        type(rng_t), intent(inout) :: g
        real(dp), intent(out) :: x(3)
        real(dp) :: a(3), r, phi
        integer :: i, k, j
        do i = 1, 3
            call rng_uniform(g, a(i))
        end do
        call cell_split(c, n, i, k, j)
        r = sqrt(c%r(i)**2 + a(1)*(c%r(i + 1)**2 - c%r(i)**2))
        phi = 2*pi*(k - 1 + a(2))/c%planes
        x = [r*cos(phi), r*sin(phi), c%z(j) + a(3)*(c%z(j + 1) - c%z(j))]
    end subroutine cells_draw
end module milca_edge_cells
