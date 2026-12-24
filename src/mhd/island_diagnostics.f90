module milca_island_diagnostics
    ! Field lines of an equilibrium_field_t for neo_island_measure of libneo, which
    ! traces them and measures periodic points, island width and phase.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_equilibrium_state, only: equilibrium_field_t, EQ_VALUES, EQ_BR, EQ_BZ, EQ_BPHI
    use neo_island_measure, only: line_field_t
    implicit none
    private
    public :: equilibrium_lines_t, equilibrium_lines

    type, extends(line_field_t) :: equilibrium_lines_t
        class(equilibrium_field_t), pointer :: field => null()
    contains
        procedure :: sample => equilibrium_sample
    end type equilibrium_lines_t
contains
    function equilibrium_lines(field) result(lines)
        ! field has to outlive lines.
        class(equilibrium_field_t), intent(in), target :: field
        type(equilibrium_lines_t) :: lines
        lines%field => field
    end function equilibrium_lines

    subroutine equilibrium_sample(self, x, b, status)
        class(equilibrium_lines_t), intent(in) :: self
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: b(3)
        integer, intent(out) :: status
        real(dp) :: points(3, 1), values(EQ_VALUES, 1)
        integer :: statuses(1)
        points(:, 1) = x([1, 3, 2])
        call self%field%sample(points, values, statuses)
        b = values([EQ_BR, EQ_BPHI, EQ_BZ], 1)
        status = statuses(1)
    end subroutine equilibrium_sample
end module milca_island_diagnostics
