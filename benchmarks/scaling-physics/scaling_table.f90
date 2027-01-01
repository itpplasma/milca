module scaling_table
    !! Comma-separated table with names of the columns in the first line
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine read_table(source, names, lines, v)
        character(*), intent(in) :: source, names(:)
        character(4096), allocatable, intent(out) :: lines(:)
            !! The first one is that of the names
        real(dp), allocatable, intent(out) :: v(:, :)
            !! v(name, row)
        character(4096) :: line
        character(32), allocatable :: cell(:)
        integer :: column(size(names)), io, st, k
        open (newunit=io, file=source, status='old', action='read'); k = 0
        do
            read (io, '(a)', iostat=st) line
            if (st /= 0) exit
            k = k + 1
        end do
        allocate (lines(k)); rewind (io); read (io, '(a)') lines
        do k = 1, size(lines)
            ! Lines may end with a carriage return
            if (lines(k)(max(1, len_trim(lines(k))):) == achar(13)) lines(k)(len_trim(lines(k)):) = ''
        end do
        close (io)
        cell = split(lines(1)); column = [(findloc(cell, names(k), 1), k=1, size(names))]
        if (any(column == 0)) error stop 'a column is missing'
        allocate (v(size(names), size(lines) - 1))
        do k = 1, size(v, 2)
            cell = split(lines(k + 1)); cell = cell(column); read (cell, *) v(:, k)
        end do
    end subroutine read_table

    function number_of(name, lines) result(number)
        !! Equal entries of the column `name` get the same number, 1, 2, ... in order of appearance
        character(*), intent(in) :: name, lines(:)
        integer :: number(size(lines) - 1)
        character(32) :: entry(size(lines) - 1)
        character(32), allocatable :: cell(:)
        integer :: k, place, first, used
        cell = split(lines(1)); place = findloc(cell, name, 1); used = 0
        if (place == 0) error stop 'a column is missing'
        do k = 1, size(number)
            cell = split(lines(k + 1)); entry(k) = cell(place); first = findloc(entry(:k), entry(k), 1)
            if (first == k) then
                used = used + 1; number(k) = used
            else
                number(k) = number(first)
            end if
        end do
    end function number_of

    pure function split(text) result(cell)
        character(*), intent(in) :: text
        character(32), allocatable :: cell(:)
        integer :: i, first, k
        allocate (cell(1 + count([(text(i:i) == ',', i=1, len_trim(text))]))); first = 1
        do k = 1, size(cell)
            i = index(text(first:), ',')
            if (i == 0) i = len_trim(text) - first + 2
            cell(k) = text(first:first + i - 2); first = first + i
        end do
    end function split
end module scaling_table
