!> Writes the cells of a case of edge_transport with a single null for cells_file.
!> Usage: make_edge_cells CASE FILE
program make_edge_cells
    use edge_cells_grid, only: single_null_cells
    use milca_aligned_mesh, only: aligned_cells_t
    use milca_edge_case, only: geometry_read, geometry_setup, sv
    implicit none
    type(aligned_cells_t) :: cells
    integer, allocatable :: kind(:), layer(:)
    character(len=256) :: case_file, file, message
    integer :: unit, status
    call get_command_argument(1, case_file)
    call get_command_argument(2, file)
    message = ''
    open (newunit=unit, file=case_file, status='old', action='read')
    call geometry_read(unit, status, message)
    if (status /= 0) error stop 'case'
    close (unit)
    call geometry_setup(trim(case_file))
    call single_null_cells(sv, -1.10d0, 48, 6, [8, 8, 4], [0.15d0, 0.04d0, 0.01d0], cells, kind, layer)
    open (newunit=unit, file=file, status='replace', action='write')
    write (unit, '(a)') '# Solovev tokamak with one X-point'
    write (unit, '(2i7)') size(cells%corner, 2), size(cells%cell, 2)
    write (unit, '(2es24.16)') cells%corner
    write (unit, '(4i7)') cells%cell
    close (unit)
end program make_edge_cells
