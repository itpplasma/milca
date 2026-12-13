!> Prescribed edge background file (schema milca-edge-background-v1,
!> docs/edge-background.md) of slab geometry, read into the background of
!> the trace-impurity transport (docs/edge-impurities.md).
!>
!> The slab field is uniform along +z, so a field line at chart position x
!> runs from the low target (z = -L, zeta = 0) to the high target (z = L,
!> zeta = 2L) with zeta = z + L. Per x node the line carries n, T (T_e =
!> T_i), the flow u_par along b and the potential phi; they are tabulated
!> on the z nodes (imp_table_set: cubic splines on each half of the line).
!> The slab is invariant in y; the first y node is used. Target triangles
!> are grouped into strips of equal x extent, each with its area and
!> area-weighted ion flux density; the side wall receives no background
!> ions. The file stores the normalised floating drop e dphi/T_e; the
!> transport uses its magnitude.
module milca_edge_impurity_file
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortio, only: fortio_file_t, fortio_status_t, hdf5_attribute_t
    use milca_edge_impurity_background, only: imp_background_t, imp_table_set, TABLE_FIELDS, &
        TABLE_N, TABLE_TE, TABLE_TI, TABLE_U, TABLE_PHI
    implicit none
    private
    public :: imp_file_t, imp_file_read

    character(len=*), parameter :: schema = 'milca-edge-background-v1', &
        tags = 'target_low,target_high,wall'
    integer, parameter :: TAG_LOW = 1, TAG_HIGH = 2, TAG_SIDE = 3

    type :: imp_file_t
        type(imp_background_t) :: background
        ! cross-field extent of the grid (m): x_low at the open boundary, x_high
        ! at the side wall; extent in y (m); half connection length (m)
        real(dp) :: x_low = 0, x_high = 0, height = 0, half_length = 0
        ! normalised floating sheath drop e dphi/T_e as stored; field
        ! magnitude (T), uniform in the slab
        real(dp) :: sheath_drop = 0, b_field = 0
        ! target strips: [x0, x1], end (1 low, 2 high), area (m^2) and
        ! area-weighted ion flux density (m^-2 s^-1)
        real(dp), allocatable :: strip_x0(:), strip_x1(:), strip_area(:), strip_flux(:)
        integer, allocatable :: strip_end(:)
        ! background ions on the side wall (s^-1), zero for B1
        real(dp) :: side_ion_rate = 0
    end type

contains

    !> status 0 ok, 1 file or variable missing, 2 not a slab background of
    !> this schema, 3 inconsistent content; message says which.
    subroutine imp_file_read(path, f, status, message)
        character(len=*), intent(in) :: path
        type(imp_file_t), intent(out) :: f
        integer, intent(out) :: status
        character(len=:), allocatable, intent(out) :: message
        type(fortio_file_t) :: file
        type(fortio_status_t) :: st
        type(hdf5_attribute_t), allocatable :: attributes(:)
        real(dp), allocatable :: c1(:), c2(:), c3(:), bx(:, :, :), by(:, :, :), bz(:, :, :), &
            dens(:, :, :), temp(:, :, :), upar(:, :, :), phi(:, :, :), half(:, :, :), &
            closed(:, :, :), vertex(:, :), triangle(:, :), tag(:), area(:), flux(:), values(:, :, :)
        real(dp) :: drop, l, x0, x1
        integer :: n1, n3, k, j, ns, e
        logical :: ok

        status = 1
        message = ''
        call file%open(path, st)
        if (.not. st%ok()) then
            message = 'cannot open '//path//': '//st%message
            return
        end if
        call file%get_attributes('/', attributes, st)
        if (.not. st%ok()) then
            message = 'no global attributes: '//st%message
            call file%close(st)
            return
        end if
        status = 2
        if (text(attributes, 'background_schema') /= schema) then
            message = 'background_schema is not '//schema
        else if (text(attributes, 'geometry') /= 'slab') then
            message = 'geometry is not slab'
        else if (text(attributes, 'wall_tags') /= tags) then
            message = 'wall_tags are not '//tags
        else
            status = 0
        end if
        if (status /= 0) then
            call file%close(st)
            return
        end if

        status = 1
        ok = .true.
        call file%read('chart1', c1, st); call need('chart1')
        call file%read('chart2', c2, st); call need('chart2')
        call file%read('chart3', c3, st); call need('chart3')
        call file%read('bx', bx, st); call need('bx')
        call file%read('by', by, st); call need('by')
        call file%read('bz', bz, st); call need('bz')
        call file%read('density', dens, st); call need('density')
        call file%read('temperature', temp, st); call need('temperature')
        call file%read('u_par', upar, st); call need('u_par')
        call file%read('phi', phi, st); call need('phi')
        call file%read('half_length', half, st); call need('half_length')
        call file%read('closed', closed, st); call need('closed')
        call file%read('wall_vertex', vertex, st); call need('wall_vertex')
        call file%read('wall_triangle', triangle, st); call need('wall_triangle')
        call file%read('wall_tag', tag, st); call need('wall_tag')
        call file%read('wall_area', area, st); call need('wall_area')
        call file%read('wall_ion_flux', flux, st); call need('wall_ion_flux')
        call file%read('sheath_drop', drop, st); call need('sheath_drop')
        call file%close(st)
        if (.not. ok) return

        status = 3
        n1 = size(c1); n3 = size(c3)
        if (any(shape(dens) /= [n1, size(c2), n3])) then
            message = 'field shape differs from the chart axes'
            return
        end if
        ! the field direction b = +e_z: u_par along b is along +z
        if (any(bz <= 0) .or. any(abs(bx) > 0) .or. any(abs(by) > 0)) then
            message = 'field not along +z'
            return
        end if
        if (any(abs(bz - bz(1, 1, 1)) > 1e-12_dp*bz(1, 1, 1))) then
            message = 'field not uniform'
            return
        end if
        f%b_field = bz(1, 1, 1)
        if (any(closed /= 0)) then
            message = 'closed field lines in a slab background'
            return
        end if
        l = half(1, 1, 1)
        if (any(abs(half - l) > 1e-12_dp*l)) then
            message = 'half_length not uniform'
            return
        end if
        f%half_length = l
        f%x_low = c1(1); f%x_high = c1(n1)
        f%height = maxval(vertex(2, :)) - minval(vertex(2, :))
        f%sheath_drop = drop
        f%background%length = 2*l
        f%background%two_targets = .true.
        allocate (values(n1, n3, TABLE_FIELDS))
        values(:, :, TABLE_N) = dens(:, 1, :)
        values(:, :, TABLE_TE) = temp(:, 1, :)
        values(:, :, TABLE_TI) = temp(:, 1, :)
        values(:, :, TABLE_U) = upar(:, 1, :)
        values(:, :, TABLE_PHI) = phi(:, 1, :)
        call imp_table_set(f%background, c1, c3 + l, values, k)
        if (k /= 0) then
            message = 'z nodes: need -L..L with z = 0 and four nodes per half'
            return
        end if

        ! target strips
        allocate (f%strip_x0(0), f%strip_x1(0), f%strip_area(0), f%strip_flux(0), f%strip_end(0))
        do k = 1, size(tag)
            select case (nint(tag(k)))
            case (TAG_LOW, TAG_HIGH)
                e = nint(tag(k))
                x0 = minval(vertex(1, nint(triangle(:, k))))
                x1 = maxval(vertex(1, nint(triangle(:, k))))
                ns = 0
                do j = 1, size(f%strip_end)
                    if (f%strip_end(j) == e .and. abs(f%strip_x0(j) - x0) <= 1e-12_dp*f%x_high &
                        .and. abs(f%strip_x1(j) - x1) <= 1e-12_dp*f%x_high) ns = j
                end do
                if (ns == 0) then
                    f%strip_x0 = [f%strip_x0, x0]; f%strip_x1 = [f%strip_x1, x1]
                    f%strip_area = [f%strip_area, 0.0_dp]; f%strip_flux = [f%strip_flux, 0.0_dp]
                    f%strip_end = [f%strip_end, e]
                    ns = size(f%strip_end)
                end if
                f%strip_area(ns) = f%strip_area(ns) + area(k)
                f%strip_flux(ns) = f%strip_flux(ns) + area(k)*flux(k)
            case (TAG_SIDE)
                f%side_ion_rate = f%side_ion_rate + area(k)*flux(k)
            case default
                message = 'unknown wall tag'
                return
            end select
        end do
        if (size(f%strip_end) == 0 .or. any(.not. f%strip_area > 0)) then
            message = 'no target elements'
            return
        end if
        f%strip_flux = f%strip_flux/f%strip_area
        status = 0

    contains

        subroutine need(name)
            character(len=*), intent(in) :: name
            if (.not. ok) return
            if (.not. st%ok()) then
                ok = .false.
                message = 'variable '//name//': '//st%message
            end if
        end subroutine
    end subroutine imp_file_read

    function text(attributes, name) result(value)
        type(hdf5_attribute_t), intent(in) :: attributes(:)
        character(len=*), intent(in) :: name
        character(len=:), allocatable :: value
        integer :: n
        value = ''
        do n = 1, size(attributes)
            if (attributes(n)%name /= name) cycle
            if (allocated(attributes(n)%value_text)) value = attributes(n)%value_text
            return
        end do
    end function
end module milca_edge_impurity_file
