program test_edge_background_file
    ! Reads the wall of a B1 background file back: every triangle indexes
    ! existing vertices, and its area from the vertices equals wall_area.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use netcdf, only: nf90_open, nf90_close, nf90_inq_varid, nf90_get_var, &
        nf90_inquire_variable, nf90_inquire_dimension, NF90_NOWRITE, NF90_NOERR
    implicit none
    character(len=512) :: path
    integer :: ncid, nv, nt, k
    real(dp), allocatable :: vertex(:, :), triangle(:, :), area(:)
    real(dp) :: a(3), b(3), c(3)

    call get_command_argument(1, path)
    if (nf90_open(trim(path), NF90_NOWRITE, ncid) /= NF90_NOERR) error stop 'open'
    nv = extent('wall_vertex', 2)
    nt = extent('wall_triangle', 2)
    allocate (vertex(3, nv), triangle(3, nt), area(nt))
    call get('wall_vertex', vertex)
    call get('wall_triangle', triangle)
    call get1('wall_area', area)
    if (nf90_close(ncid) /= NF90_NOERR) error stop 'close'
    if (any(triangle < 1) .or. any(triangle > nv)) error stop 'triangle index out of range'
    do k = 1, nt
        a = vertex(:, nint(triangle(1, k)))
        b = vertex(:, nint(triangle(2, k))) - a
        c = vertex(:, nint(triangle(3, k))) - a
        a = [b(2)*c(3) - b(3)*c(2), b(3)*c(1) - b(1)*c(3), b(1)*c(2) - b(2)*c(1)]
        if (abs(norm2(a)/2 - area(k)) > 1e-12_dp*area(k)) error stop 'triangle area'
    end do
    print '(a,i0,a,i0,a)', 'B1 wall read back: ', nv, ' vertices, ', nt, ' triangles'

contains

    integer function extent(name, dim) result(n)
        character(*), intent(in) :: name
        integer, intent(in) :: dim
        integer :: varid, ids(2)
        if (nf90_inq_varid(ncid, name, varid) /= NF90_NOERR) error stop name
        if (nf90_inquire_variable(ncid, varid, dimids=ids) /= NF90_NOERR) error stop name
        if (nf90_inquire_dimension(ncid, ids(dim), len=n) /= NF90_NOERR) error stop name
    end function extent

    subroutine get(name, x)
        character(*), intent(in) :: name
        real(dp), intent(out) :: x(:, :)
        integer :: varid
        if (nf90_inq_varid(ncid, name, varid) /= NF90_NOERR) error stop name
        if (nf90_get_var(ncid, varid, x) /= NF90_NOERR) error stop name
    end subroutine get

    subroutine get1(name, x)
        character(*), intent(in) :: name
        real(dp), intent(out) :: x(:)
        integer :: varid
        if (nf90_inq_varid(ncid, name, varid) /= NF90_NOERR) error stop name
        if (nf90_get_var(ncid, varid, x) /= NF90_NOERR) error stop name
    end subroutine get1
end program test_edge_background_file
