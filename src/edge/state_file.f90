!> File from which a long run goes on (docs/transport-3d.md).
!>
!> The same calls of pass write the state and read it back, so that neither can lack what the
!> other has. Only a complete state replaces the last one.
module milca_edge_state_file
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: iso_c_binding, only: c_int, c_char, c_null_char
    implicit none
    private
    public :: state_file_t

    character(len=*), parameter :: tag = 'MILCA state 1'

    type :: state_file_t
        logical :: writing = .false.
        !> Every call so far found or wrote what it was to.
        logical :: ok = .false.
        integer, private :: unit = 0
        character(len=:), allocatable, private :: name
    contains
        procedure :: open => state_open
        procedure, private :: pass_integer, pass_values, pass_line, pass_table
        !> An integer, an array of given size, an allocatable one of any or none.
        generic :: pass => pass_integer, pass_line, pass_table
        procedure :: pass_fixed => pass_values
        procedure :: close => state_close
    end type

    interface
        integer(c_int) function c_rename(from, to) bind(c, name='rename')
            import :: c_int, c_char
            character(kind=c_char), intent(in) :: from(*), to(*)
        end function c_rename
    end interface
contains

    subroutine state_open(self, name, writing)
        class(state_file_t), intent(out) :: self
        character(len=*), intent(in) :: name
        logical, intent(in) :: writing
        character(len=len(tag)) :: found
        integer :: io
        self%writing = writing; self%name = name
        if (writing) then
            open (newunit=self%unit, file=name//'.new', form='unformatted', access='stream', &
                status='replace', action='write', iostat=io)
            if (io == 0) write (self%unit, iostat=io) tag
            self%ok = io == 0
        else
            open (newunit=self%unit, file=name, form='unformatted', access='stream', &
                status='old', action='read', iostat=io)
            if (io == 0) read (self%unit, iostat=io) found
            if (io == 0) self%ok = found == tag
        end if
    end subroutine state_open

    subroutine state_close(self)
        class(state_file_t), intent(inout) :: self
        integer :: io
        close (self%unit, iostat=io)
        self%ok = self%ok .and. io == 0
        if (self%ok .and. self%writing) self%ok = &
            c_rename(self%name//'.new'//c_null_char, self%name//c_null_char) == 0
    end subroutine state_close

    subroutine pass_integer(self, i)
        class(state_file_t), intent(inout) :: self
        integer, intent(inout) :: i
        integer :: io
        if (.not. self%ok) return
        if (self%writing) then
            write (self%unit, iostat=io) i
        else
            read (self%unit, iostat=io) i
        end if
        self%ok = io == 0
    end subroutine pass_integer

    subroutine pass_values(self, a)
        class(state_file_t), intent(inout) :: self
        real(dp), intent(inout) :: a(:)
        integer :: io
        if (.not. self%ok) return
        if (self%writing) then
            write (self%unit, iostat=io) a
        else
            read (self%unit, iostat=io) a
        end if
        self%ok = io == 0
    end subroutine pass_values

    subroutine pass_table(self, a)
        class(state_file_t), intent(inout) :: self
        real(dp), allocatable, intent(inout) :: a(:, :)
        integer :: n(2), io
        n = -1
        if (self%writing .and. allocated(a)) n = shape(a)
        call self%pass(n(1)); call self%pass(n(2))
        if (.not. self%ok) return
        if (.not. self%writing) then
            ! An array of the right shape keeps its bounds, which may start at the charge 0.
            if (allocated(a)) then
                if (any(shape(a) /= n)) deallocate (a)
            end if
            if (n(1) >= 0 .and. .not. allocated(a)) allocate (a(n(1), n(2)))
        end if
        if (n(1) < 0) return
        if (self%writing) then
            write (self%unit, iostat=io) a
        else
            read (self%unit, iostat=io) a
        end if
        self%ok = io == 0
    end subroutine pass_table

    subroutine pass_line(self, a)
        class(state_file_t), intent(inout) :: self
        real(dp), allocatable, intent(inout) :: a(:)
        real(dp), allocatable :: b(:, :)
        if (self%writing .and. allocated(a)) b = reshape(a, [size(a), 1])
        call self%pass(b)
        if (self%writing .or. .not. self%ok) return
        if (allocated(a)) deallocate (a)
        if (allocated(b)) a = b(:, 1)
    end subroutine pass_line
end module milca_edge_state_file
