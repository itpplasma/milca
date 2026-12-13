program test_edge_surfaces
    ! Surface tags: registered tags resolve to their regions, unknown, empty
    ! and duplicate tags are rejected.
    use milca_edge_surfaces
    implicit none
    type(surface_set_t) :: surfaces
    integer :: status

    call require(surfaces%resolve('wall') == 0, 'empty set resolves nothing')
    call surfaces%register('inner_target', status)
    call require(status == SURFACE_OK, 'inner target registered')
    call surfaces%register('wall', status)
    call require(status == SURFACE_OK, 'wall registered')
    call surfaces%register('wall', status)
    call require(status == SURFACE_DUPLICATE, 'duplicate tag rejected')
    call surfaces%register('', status)
    call require(status == SURFACE_INVALID, 'empty tag rejected')
    call require(surfaces%resolve('inner_target') == 1 .and. &
        surfaces%resolve('wall') == 2, 'tags resolve to their regions')
    call require(surfaces%resolve('not_a_region') == 0, 'unknown tag rejected')
    print '(a)', 'edge surface tags resolve as registered'

contains

    subroutine require(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (.not. ok) then
            print '(a)', 'FAILED: '//what
            error stop 1
        end if
    end subroutine
end program test_edge_surfaces
