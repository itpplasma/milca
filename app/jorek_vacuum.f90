program jorek_vacuum
    ! Writes JOREK's starwall-response.dat from its boundary.txt
    ! (docs/jorek-vacuum-response.md). Arguments key=value:
    !   boundary=boundary.txt  out=starwall-response.dat  modes=1[,2,...]
    !   ppe=4 (panels per boundary element)  n_w=64 (decoupled wall modes, at
    !   least the number of MPI tasks of the JOREK run)
    !   wall=b with optional wall_r=, wall_z=: circular ideal wall of radius b
    !   about (wall_r, wall_z), by default the centroid of the boundary nodes.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_jorek_vacuum, only: jorek_boundary_t, jorek_boundary_read, &
        jorek_response, jorek_response_write
    implicit none
    real(dp), parameter :: pi = 3.14159265358979323846_dp
    type(jorek_boundary_t) :: bnd
    character(len=512) :: arg, key, val, boundary, out, modes
    real(dp), allocatable :: ee(:, :), wall(:, :)
    integer, allocatable :: n(:), i_tor(:)
    real(dp) :: b, centre(2), perimeter
    integer :: i, k, st, ppe, n_w, np, nmode
    logical :: have_centre(2)

    boundary = 'boundary.txt'
    out = 'starwall-response.dat'
    modes = '1'
    ppe = 4
    n_w = 64
    b = 0
    have_centre = .false.
    do i = 1, command_argument_count()
        call get_command_argument(i, arg)
        k = index(arg, '=')
        if (k == 0) error stop 'jorek_vacuum: arguments are key=value'
        key = arg(:k - 1)
        val = arg(k + 1:)
        select case (trim(key))
        case ('boundary')
            boundary = val
        case ('out')
            out = val
        case ('modes')
            modes = val
        case ('ppe')
            read (val, *) ppe
        case ('n_w')
            read (val, *) n_w
        case ('wall')
            read (val, *) b
        case ('wall_r')
            read (val, *) centre(1)
            have_centre(1) = .true.
        case ('wall_z')
            read (val, *) centre(2)
            have_centre(2) = .true.
        case default
            error stop 'jorek_vacuum: unknown argument'
        end select
    end do
    nmode = count([(modes(i:i) == ',', i=1, len_trim(modes))]) + 1
    allocate (n(nmode))
    read (modes, *) n
    i_tor = [(2*n(i/2 + 1) + mod(i, 2), i=0, 2*nmode - 1)]

    call jorek_boundary_read(trim(boundary), bnd, st)
    if (st /= 0) error stop 'jorek_vacuum: cannot read the boundary'
    if (b > 0) then
        call wall_circle()
        call jorek_response(bnd, i_tor, ppe, ee, st, wall=wall)
    else
        call jorek_response(bnd, i_tor, ppe, ee, st)
    end if
    if (st /= 0) error stop 'jorek_vacuum: response failed'
    call jorek_response_write(trim(out), bnd%nel, i_tor, ee, st, n_w=n_w)
    if (st /= 0) error stop 'jorek_vacuum: cannot write the response'
    print '(a,i0,a,i0,a,*(1x,i0))', 'jorek_vacuum: n_bnd = ', bnd%nel, &
        ', nd_bez = ', size(ee, 1), ', i_tor =', i_tor
    if (b > 0) print '(a,es12.5,a,2es12.5,a,i0,a)', 'ideal wall radius', b, &
        ' about', centre, ' (', np, ' panels)'

contains

    subroutine wall_circle()
        ! P2 nodes of the wall, panels about as long as on the boundary.
        perimeter = sum(norm2(bnd%x(:, 2, :) - bnd%x(:, 1, :), dim=1))
        if (.not. have_centre(1)) centre(1) = sum(bnd%x(1, 1, :))/bnd%nel
        if (.not. have_centre(2)) centre(2) = sum(bnd%x(2, 1, :))/bnd%nel
        np = max(16, nint(bnd%nel*ppe*2*pi*b/perimeter))
        allocate (wall(2, 2*np))
        do i = 1, 2*np
            wall(:, i) = centre + b*[cos(pi*(i - 1)/np), sin(pi*(i - 1)/np)]
        end do
    end subroutine wall_circle

end program jorek_vacuum
