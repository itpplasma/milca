!> Named material and boundary surface regions.
!>
!> A region is a symbolic tag that the spatial discretization resolves to
!> facets; the tag namespace belongs to the case, not to one geometry class,
!> so no divertor layout is built in. Unknown tags resolve to 0 so that a
!> misspelt boundary fails when the case is set up.
module milca_edge_surfaces
    implicit none
    private
    public :: surface_set_t

    integer, parameter, public :: SURFACE_OK = 0, SURFACE_INVALID = 1, &
        SURFACE_DUPLICATE = 2

    type :: surface_set_t
        character(32), allocatable :: tags(:)
    contains
        procedure :: register => surface_register
        procedure :: resolve => surface_resolve
    end type
contains
    subroutine surface_register(self, tag, status)
        class(surface_set_t), intent(inout) :: self
        character(*), intent(in) :: tag
        integer, intent(out) :: status
        character(32) :: entry
        status = SURFACE_INVALID
        if (len_trim(tag) == 0 .or. len_trim(tag) > len(entry)) return
        status = SURFACE_DUPLICATE
        if (self%resolve(tag) > 0) return
        if (.not. allocated(self%tags)) allocate (self%tags(0))
        entry = tag
        self%tags = [self%tags, entry]
        status = SURFACE_OK
    end subroutine

    !> Index of the region, 0 for an unknown tag.
    pure integer function surface_resolve(self, tag) result(idx)
        class(surface_set_t), intent(in) :: self
        character(*), intent(in) :: tag
        integer :: i
        idx = 0
        if (.not. allocated(self%tags)) return
        do i = 1, size(self%tags)
            if (self%tags(i) == tag) then
                idx = i
                return
            end if
        end do
    end function
end module milca_edge_surfaces
