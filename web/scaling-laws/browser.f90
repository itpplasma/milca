!> Calls of the scaling laws for the page: one table of measurements is kept, everything else is computed from it with
!> the procedures of the program scaling_law. Logarithms of the nine inputs of the tokamak set in the order of `role`.
module milca_scaling_browser
    use, intrinsic :: iso_c_binding, only: c_int, c_double
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortinfer_random_effects, only: random_effects_t, RANDOM_EFFECTS_OK
    use milca_scaling_law, only: similarity_constraint
    use milca_scaling_diagnosis, only: trend_t, distance_t, find_trends, device_slopes, slopes_disagree, &
        find_distance, dimensionless_map, device_means
    implicit none
    private
    public :: sl_load, sl_trends, sl_slopes, sl_fit, sl_predict, sl_distance
    integer, parameter :: inputs = 9
    character(10), parameter :: role(inputs) = [character(10) :: 'current', 'field', 'density', 'power', 'size', &
        '', 'elongation', 'aspect', 'mass']
    real(dp), allocatable :: x(:, :), y(:), z(:, :), map(:, :)
    integer, allocatable :: at(:), discharge(:)
    type(random_effects_t), allocatable :: law(:)
        !! law(1): all devices, law(g + 1): without device g

contains

    subroutine sl_load(n, values, device, shot, devices, numbers) bind(C, name='sl_load')
        integer(c_int), value :: n
        real(c_double), intent(in) :: values(inputs + 1, n)
            !! ln of the nine inputs and of the confinement time
        integer(c_int), intent(in) :: device(n), shot(n)
        integer(c_int), intent(out) :: devices, numbers
            !! Number of devices and of dimensionless numbers
        character(32), allocatable :: label(:)
        character(10) :: name(inputs)
        logical :: valid
        integer :: k, j
        if (allocated(x)) deallocate (x, y, z, map, at, discharge, law)
        name = role
        call dimensionless_map(role, name, map, label, valid)
        allocate (x(n, inputs), y(n), z(n, size(map, 1)), at(n), discharge(n))
        do k = 1, n
            do j = 1, inputs
                x(k, j) = values(j, k)
            end do
            y(k) = values(inputs + 1, k); at(k) = device(k); discharge(k) = shot(k)
            do j = 1, size(map, 1)
                z(k, j) = dot_product(map(j, :), values(:, k))
            end do
        end do
        devices = maxval(at); numbers = size(map, 1)
        allocate (law(devices + 1))
    end subroutine sl_load

    subroutine sl_trends(input, out, disagree) bind(C, name='sl_trends')
        !! input = 0: all nine together. Else this one alone, in the first column
        integer(c_int), value :: input
        real(c_double), intent(out) :: out(10, inputs)
            !! Slope and error over all rows, between and inside the devices, scatter, smallest visible difference,
            !! probability, verdict
        integer(c_int), intent(out) :: disagree
        type(trend_t), allocatable :: trend(:)
        real(dp), allocatable :: column(:, :), slope(:), error(:)
        integer, allocatable :: points(:)
        logical :: good
        integer :: k
        out = 0; disagree = 0
        if (input == 0) then
            call find_trends(x, y, at, trend, good)
        else
            allocate (column(size(y), 1)); column(:, 1) = x(:, input)
            call find_trends(column, y, at, trend, good)
            call device_slopes(column(:, 1), y, at, discharge, slope, error, points)
            if (slopes_disagree(slope, error, points)) disagree = 1
        end if
        do k = 1, size(trend)
            out(1, k) = trend(k)%all; out(2, k) = trend(k)%all_error
            out(3, k) = trend(k)%between; out(4, k) = trend(k)%between_error
            out(5, k) = trend(k)%inside; out(6, k) = trend(k)%inside_error
            out(7, k) = trend(k)%scatter; out(8, k) = min(trend(k)%visible, 1e9_dp)
            out(9, k) = trend(k)%tail; out(10, k) = trend(k)%verdict
        end do
    end subroutine sl_trends

    subroutine sl_slopes(input, slope, error, points) bind(C, name='sl_slopes')
        !! Slope inside each device, one point per discharge. error < 0: unknown
        integer(c_int), value :: input
        real(c_double), intent(out) :: slope(*), error(*)
        integer(c_int), intent(out) :: points(*)
        real(dp), allocatable :: s(:), e(:)
        integer, allocatable :: m(:)
        integer :: k
        call device_slopes(x(:, input), y, at, discharge, s, e, m)
        do k = 1, size(s)
            slope(k) = s(k); error(k) = e(k); points(k) = m(k)
        end do
    end subroutine sl_slopes

    subroutine sl_fit(without, out, status) bind(C, name='sl_fit')
        !! Power law with the similarity constraint, without one device (0: with all)
        integer(c_int), value :: without
        real(c_double), intent(out) :: out(5)
            !! For the left-out device: mean ln of the measured time, of the predicted one, its standard deviation,
            !! scatter of rows, scatter between devices
        integer(c_int), intent(out) :: status
        real(dp), allocatable :: constraint(:, :), value(:), part(:, :), rest(:), point(:)
        integer, allocatable :: owner(:)
        real(dp) :: predicted, sigma
        logical :: valid
        integer :: k, n, rows
        call similarity_constraint(role, 0, constraint, value, valid)
        n = count(at /= without); rows = size(at) - n
        allocate (part(n, inputs), rest(n), owner(n), point(inputs))
        n = 0; point = 0; out = 0
        do k = 1, size(at)
            if (at(k) == without) then
                point = point + x(k, :)/rows; out(1) = out(1) + y(k)/rows
            else
                n = n + 1; part(n, :) = x(k, :); rest(n) = y(k); owner(n) = at(k)
                if (without > 0 .and. at(k) > without) owner(n) = at(k) - 1
            end if
        end do
        call law(without + 1)%fit(part, rest, owner, constraint, value)
        status = law(without + 1)%status
        if (status /= RANDOM_EFFECTS_OK) return
        out(4) = law(without + 1)%sigma_row; out(5) = law(without + 1)%sigma_device(1)
        if (without == 0) return
        call law(without + 1)%predict(point, predicted, sigma)
        ! The mean of few rows scatters as well
        out(2) = predicted; out(3) = sqrt(sigma**2 + law(without + 1)%sigma_row**2/rows)
    end subroutine sl_fit

    subroutine sl_predict(point, out) bind(C, name='sl_predict')
        !! Law of all devices at a point: ln of the time, standard deviation for a new device, and the
        !! same for a device with the mean inputs of the devices
        real(c_double), intent(in) :: point(inputs)
        real(c_double), intent(out) :: out(3)
        real(dp), allocatable :: mean(:, :)
        real(dp) :: middle(inputs), value, sigma
        integer :: j
        call law(1)%predict(point, value, sigma)
        out(1) = value; out(2) = sigma
        call device_means(x, at, mean)
        do j = 1, inputs
            middle(j) = sum(mean(:, j))/size(mean, 1)
        end do
        call law(1)%predict(middle, value, sigma)
        out(3) = sigma
    end subroutine sl_predict

    subroutine sl_distance(kind, point, time, variable, whole, means) bind(C, name='sl_distance')
        !! Distance of a point with this ln of the time. kind 0: inputs, 1: rho_*, beta, nu_*, q and the
        !! dimensionless inputs
        integer(c_int), value :: kind
        real(c_double), intent(in) :: point(inputs)
        real(c_double), value :: time
        real(c_double), intent(out) :: variable(10, inputs)
            !! Value, distance alone with its probability, distance at given others with its probability, nearest
            !! rows below and above (+-1e9: none), step to the nearest row, smallest and largest row
        real(c_double), intent(out) :: whole(6)
            !! Square of the distance, probability, distance to the nearest row, its rank, device of this row, number of variables
        real(c_double), intent(out) :: means(*)
            !! Mean of each device, variable by variable
        type(distance_t) :: d
        real(dp), allocatable :: mean(:, :), from(:, :), at_point(:)
        integer :: k, g
        if (kind == 0) then
            from = x; at_point = point
        else
            from = z; at_point = matmul(map(:, :inputs), point) + map(:, inputs + 1)*time
        end if
        call find_distance(from, at, at_point, d)
        call device_means(from, at, mean)
        variable = 0
        do k = 1, size(at_point)
            variable(1, k) = at_point(k)
            variable(2, k) = d%alone(k); variable(3, k) = d%alone_tail(k)
            variable(4, k) = d%given(k); variable(5, k) = d%given_tail(k)
            variable(6, k) = max(d%low(k), -1e9_dp); variable(7, k) = min(d%high(k), 1e9_dp)
            variable(8, k) = d%step(k)
            variable(9, k) = minval(from(:, k)); variable(10, k) = maxval(from(:, k))
            do g = 1, size(mean, 1)
                means((k - 1)*size(mean, 1) + g) = mean(g, k)
            end do
        end do
        whole = [d%square, d%tail, d%nearest, d%nearest_tail, real(at(d%row), dp), real(size(at_point), dp)]
    end subroutine sl_distance
end module milca_scaling_browser
