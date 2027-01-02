!> Lines of a neutral beam from a rectangular grid of beamlets with focus and divergence, and the
!> triangles of a wall that they meet (docs/beam-loads.md, equation numbers from there).
module milca_beam_source
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use fortnum_rng, only: rng_t, rng_seed, rng_normal, rng_uniform
    use fortnum_status, only: fortnum_status_t
    use milca_edge_targets, only: edge_mesh_t, mesh_segment_hit
    implicit none
    private
    public :: beam_grid_t, grid_axes, grid_lines, line_on_wall

    !> Horizontal and vertical values: full size of the grid [m], distance [m] at which the axes of
    !> the beamlets cross, 0 for parallel ones, and angle [rad] of a beamlet at which its intensity
    !> is 1/e of the centre
    type :: beam_grid_t
        integer :: lines = 0 !! random lines, 0: no grid
        integer :: seed = 1
        real(dp) :: width(2) = 0, focus(2) = 0, divergence(2) = 0
    end type beam_grid_t
contains
    pure subroutine grid_axes(direction, across, up)
        !! Unit vectors perpendicular to the direction, across horizontal
        real(dp), intent(in) :: direction(3)
        real(dp), intent(out) :: across(3), up(3)
        real(dp) :: axis(3)
        axis = direction/norm2(direction)
        across = [-axis(2), axis(1), 0.0_dp]
        if (norm2(across) < 1.0e-9_dp) across = [1.0_dp, 0.0_dp, 0.0_dp]
        across = across/norm2(across)
        up = [axis(2)*across(3) - axis(3)*across(2), axis(3)*across(1) - axis(1)*across(3), &
            axis(1)*across(2) - axis(2)*across(1)]
    end subroutine grid_axes

    subroutine grid_lines(grid, position, direction, weight, x0, d0, status)
        !! (1), (2): independent lines of equal weight from the grid centred at position
        type(beam_grid_t), intent(in) :: grid
        real(dp), intent(in) :: position(3), direction(3)
        real(dp), allocatable, intent(out) :: weight(:), x0(:, :), d0(:, :)
        integer, intent(out) :: status
        type(rng_t) :: g
        type(fortnum_status_t) :: seeded
        real(dp) :: e(3, 2), axis(3), place, tilt
        integer :: i, k
        allocate (weight(grid%lines), source=1.0_dp/grid%lines)
        allocate (x0(3, grid%lines), d0(3, grid%lines))
        call rng_seed(g, int(grid%seed, int64), seeded)
        status = seeded%code
        if (status /= 0) return
        axis = direction/norm2(direction)
        call grid_axes(axis, e(:, 1), e(:, 2))
        do k = 1, grid%lines
            x0(:, k) = position; d0(:, k) = axis
            do i = 1, 2
                call rng_uniform(g, place)
                call rng_normal(g, tilt)
                place = grid%width(i)*(place - 0.5_dp)
                tilt = tilt*grid%divergence(i)/sqrt(2.0_dp)
                if (abs(grid%focus(i)) > 0) tilt = tilt - place/grid%focus(i)
                x0(:, k) = x0(:, k) + place*e(:, i)
                d0(:, k) = d0(:, k) + tilt*e(:, i)
            end do
            d0(:, k) = d0(:, k)/norm2(d0(:, k))
        end do
    end subroutine grid_lines

    pure subroutine line_on_wall(mesh, from, along, port, length, triangle)
        !! First triangle on the line from + l along with l > port, 0 if there is none, and its
        !! distance l, huge if there is none. port < 0: the line comes from outside of a closed
        !! wall and enters through the first surface that it meets
        type(edge_mesh_t), intent(in) :: mesh
        real(dp), intent(in) :: from(3), along(3), port
        real(dp), intent(out) :: length
        integer, intent(out) :: triangle
        real(dp) :: start, far, part, size
        size = norm2(mesh%nc*mesh%h)
        start = max(port, 0.0_dp)
        far = start + norm2(from + start*along - mesh%lo) + size
        length = huge(1.0_dp)
        if (port < 0) then
            call mesh_segment_hit(mesh, from, from + far*along, part, triangle)
            if (triangle == 0) return
            start = part*far + 1.0e-7_dp*size
        end if
        call mesh_segment_hit(mesh, from + start*along, from + far*along, part, triangle)
        if (triangle > 0) length = start + part*(far - start)
    end subroutine line_on_wall
end module milca_beam_source
