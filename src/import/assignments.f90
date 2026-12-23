module milca_assignments
    ! Values "name = value" of a Fortran namelist whose set of names is not known here, as
    ! the inputs of M3D-C1 and JOREK. The last assignment counts.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: assignments_t, assignments_read

    type :: assignments_t
        character(:), allocatable :: text
    contains
        procedure :: number
        procedure :: word
        procedure :: holds
    end type assignments_t
    character(*), parameter :: space = ' '//achar(9)//achar(10)//','
contains
    subroutine assignments_read(path, a, status)
        character(*), intent(in) :: path
        type(assignments_t), intent(out) :: a
        integer, intent(out) :: status
        character(1024) :: line
        character(1) :: quote
        integer :: unit, k, ios
        a%text = achar(10)
        open(newunit=unit, file=path, status='old', action='read', iostat=status)
        if (status /= 0) return
        do
            read(unit, '(a)', iostat=ios) line
            if (ios /= 0) exit
            quote = ' '
            do k = 1, len_trim(line)
                if (quote == ' ' .and. line(k:k) == '!') exit
                if (quote == line(k:k)) then
                    quote = ' '
                else if (quote == ' ' .and. scan(line(k:k), '"''') == 1) then
                    quote = line(k:k)
                end if
            end do
            a%text = a%text//line(:min(k - 1, len_trim(line)))//achar(10)
        end do
        close(unit)
    end subroutine assignments_read

    pure function word(self, name) result(value)
        ! First value of the last assignment, without quotes, empty if there is none.
        class(assignments_t), intent(in) :: self
        character(*), intent(in) :: name
        character(:), allocatable :: value
        integer :: at, from, to, eq, last
        character(1) :: quote
        value = ''; eq = 0; last = 0
        do
            at = index(self%text(eq + 1:), '=')
            if (at == 0) exit
            eq = eq + at
            to = verify(self%text(:eq - 1), space, back=.true.)
            from = scan(self%text(:to), space, back=.true.) + 1
            if (from <= to) then
                if (lower(self%text(from:to)) == lower(name)) last = eq
            end if
        end do
        if (last == 0) return
        from = verify(self%text(last + 1:), space)
        if (from == 0) return
        from = last + from
        quote = self%text(from:from)
        if (scan(quote, '"''') == 1) then
            to = index(self%text(from + 1:), quote)
            value = self%text(from + 1:from + to - 1)
        else
            to = scan(self%text(from:), space)
            value = self%text(from:from + to - 2)
        end if
    end function word

    real(dp) function number(self, name, default) result(value)
        class(assignments_t), intent(in) :: self
        character(*), intent(in) :: name
        real(dp), intent(in) :: default
        integer :: status
        character(:), allocatable :: found
        value = default
        found = self%word(name)
        if (len(found) == 0) return
        read(found, *, iostat=status) value
        if (status /= 0) error stop 'an input value is not a number'
    end function number

    logical function holds(self, name, default)
        class(assignments_t), intent(in) :: self
        character(*), intent(in) :: name
        logical, intent(in) :: default
        character(:), allocatable :: found
        holds = default
        found = lower(self%word(name))
        if (len(found) > 0) holds = scan(found(:min(2, len(found))), 't') > 0
    end function holds

    pure function lower(text) result(small)
        character(*), intent(in) :: text
        character(len(text)) :: small
        integer :: k
        small = text
        do k = 1, len(text)
            if (text(k:k) >= 'A' .and. text(k:k) <= 'Z') &
                small(k:k) = achar(iachar(text(k:k)) + 32)
        end do
    end function lower
end module milca_assignments
