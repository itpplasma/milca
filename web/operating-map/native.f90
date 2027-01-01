!> Native side of check.mjs: reads density, heating and changes of the quantities until the
!> end of the input and writes the results of the same interface that the browser calls.
!> Working directory: case.nml and knowledge/, here the tables as they are in the repository.
program operating_map_native
    use, intrinsic :: iso_c_binding, only: c_int
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use operating_map_browser
    implicit none
    integer, parameter :: points = 12, draws = 200
    character(*), parameter :: numbers = '(*(es24.16e3,1x))'
    real(dp), allocatable :: delta(:), used(:, :), grid(:, :, :), grid_used(:, :, :), best_used(:), &
        value(:), sigma(:)
    integer(c_int), allocatable :: given(:)
    real(dp) :: options(6), density, heating, n(points), t(points), states(STATE_SIZE, MOST_STATES), &
        best(STATE_SIZE), fusion(draws)
    integer(c_int) :: status, nodes, limits, count, found, ignited
    integer :: io

    call map_open(status)
    if (status /= 0) error stop 'map_open'
    call map_sizes(nodes, limits, options)
    allocate (delta(nodes), used(limits, MOST_STATES), grid(2, points, points), value(nodes), &
        sigma(nodes), given(nodes), grid_used(limits, points, points), best_used(limits))
    call map_nodes(value, sigma, given)
    do
        read (*, *, iostat=io) density, heating, n, t, delta
        if (io /= 0) exit
        call map_grid(delta, int(points, c_int), int(points, c_int), n, t, grid, grid_used)
        call map_states(delta, density, heating, count, states, used)
        call map_best(delta, found, ignited, best, best_used)
        call map_draw(1_c_int, int(draws, c_int), delta, density, heating, fusion)
        write (*, '(3(i0,1x))') count, found, ignited
        write (*, numbers) value, sigma
        write (*, numbers) grid
        write (*, numbers) grid_used
        write (*, numbers) states(:, :count), used(:, :count)
        write (*, numbers) best, best_used
        write (*, numbers) fusion
    end do
end program operating_map_native
