module milca_operation_contract
    !! Shared parts of the C contract fortad.op.v1 of MILCA's operations: the
    !! status codes, the message and description buffers and the checks of a
    !! closed input contour.
    use, intrinsic :: iso_c_binding, only: c_char, c_null_char, c_size_t
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: put_message, put_description, contour_error, inside_polygon
    public :: segments_meet
    integer, parameter, public :: OP_OK = 0, OP_INVALID_INPUT = 1, &
        OP_NOT_CONVERGED = 2, OP_SINGULAR = 3, OP_DERIVATIVE_UNAVAILABLE = 4, &
        OP_INTERNAL = 5

contains

    subroutine put_message(message, capacity, text)
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        character(*), intent(in) :: text
        integer :: k, n
        if (capacity < 1) return
        n = int(min(int(len_trim(text), c_size_t), capacity - 1))
        do k = 1, n
            message(k) = text(k:k)
        end do
        message(n + 1) = c_null_char
    end subroutine put_message

    integer function put_description(text, buffer, capacity, required) result(code)
        !! 0 when text fits into buffer with its terminating null.
        character(*), intent(in) :: text
        character(kind=c_char), intent(out) :: buffer(*)
        integer(c_size_t), value :: capacity
        integer(c_size_t), intent(out) :: required
        integer :: k
        required = len(text) + 1
        code = 1
        if (capacity < required) return
        do k = 1, len(text)
            buffer(k) = text(k:k)
        end do
        buffer(len(text) + 1) = c_null_char
        code = 0
    end function put_description

    function contour_error(contour, label) result(message)
        !! Empty for a counter-clockwise simple closed polygon in R > 0 without
        !! repeated points, otherwise the reason.
        real(dp), intent(in) :: contour(:, :)
        character(*), intent(in) :: label
        character(:), allocatable :: message
        character(160) :: text
        real(dp) :: scale, area, a(2), b(2), c(2), d(2)
        integer :: n, i, j
        message = ''
        n = size(contour, 2)
        if (minval(contour(1, :)) <= 0) then
            message = label//': R must be positive'
            return
        end if
        scale = maxval(abs(contour))
        area = 0
        do i = 1, n
            a = contour(:, i); b = contour(:, mod(i, n) + 1)
            area = area + (a(1)*b(2) - b(1)*a(2))/2
            if (norm2(b - a) <= 1.0e-10_dp*scale) then
                write (text, '(a,a,i0,a)') label, ': point ', i, ' repeats its successor'
                message = trim(text)
                return
            end if
        end do
        if (.not. area > 0) then
            message = label//' must be counter-clockwise'
            return
        end if
        ! A self-intersecting contour has no interior; the mesher stops on it.
        do i = 1, n
            a = contour(:, i); b = contour(:, mod(i, n) + 1)
            do j = i + 2, n
                if (i == 1 .and. j == n) cycle
                c = contour(:, j); d = contour(:, mod(j, n) + 1)
                if (segments_meet(a, b, c, d)) then
                    write (text, '(a,a,i0,a,i0,a)') label, ': segments ', i, ' and ', &
                        j, ' intersect'
                    message = trim(text)
                    return
                end if
            end do
        end do
    end function contour_error

    pure logical function inside_polygon(polygon, point) result(inside)
        !! Crossing-number test; a point on the polygon counts as either side.
        real(dp), intent(in) :: polygon(:, :), point(2)
        real(dp) :: a(2), b(2)
        integer :: i, n
        n = size(polygon, 2)
        inside = .false.
        do i = 1, n
            a = polygon(:, i); b = polygon(:, mod(i, n) + 1)
            if ((a(2) > point(2)) .neqv. (b(2) > point(2))) then
                if (point(1) < a(1) + (point(2) - a(2))*(b(1) - a(1))/(b(2) - a(2))) &
                    inside = .not. inside
            end if
        end do
    end function inside_polygon

    pure logical function segments_meet(a, b, c, d) result(meet)
        real(dp), intent(in) :: a(2), b(2), c(2), d(2)
        real(dp) :: o1, o2, o3, o4
        o1 = cross(b - a, c - a); o2 = cross(b - a, d - a)
        o3 = cross(d - c, a - c); o4 = cross(d - c, b - c)
        meet = o1*o2 <= 0 .and. o3*o4 <= 0
        if (meet .and. o1 == 0 .and. o2 == 0) then
            ! Collinear: they meet only if their extents overlap.
            meet = max(min(a(1), b(1)), min(c(1), d(1))) <= &
                    min(max(a(1), b(1)), max(c(1), d(1))) .and. &
                max(min(a(2), b(2)), min(c(2), d(2))) <= &
                    min(max(a(2), b(2)), max(c(2), d(2)))
        end if
    end function segments_meet

    pure real(dp) function cross(u, v)
        real(dp), intent(in) :: u(2), v(2)
        cross = u(1)*v(2) - u(2)*v(1)
    end function cross
end module milca_operation_contract
