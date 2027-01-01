!> Readers that map atomic-data source formats onto milca_edge_atomic_data.
!>
!> milca:      the MILCA atomic table (docs/edge-physics.md): "# key: value"
!>             header lines, then rows "x y" or "x y_1 ... y_m" for the
!>             declared second values.
!> collisiondb: one record of an IAEA CollisionDB release, a JSON header
!>             line, a dashed line and rows "E y" (rate or cross section).
!> pwidb:      one normal- or oblique-incidence yield series of an IAEA
!>             pwiDB psi JSON export, selected by process, surface,
!>             projectile and angle.
!> adf11:      one charge block of an ADAS ADF11 iso-nuclear master file
!>             (unresolved), log10 coefficients on log10 n_e [cm^-3] and
!>             log10 T_e [eV]. Layout taken from Aurora (MIT,
!>             github.com/fsciortino/Aurora, commit 4c53ee2f, aurora/atomic.py).
!> amjuel:     one single or double polynomial block of the AMJUEL/HYDHEL
!>             data files, section H.1 to H.4 or H.10, as defined in their section
!>             "Numerical Fits to sigma and <sigma v>".
!>
!> Each reader fills the provenance from the record and, when the file's
!> directory holds a PROVENANCE.tsv written by the fetch script
!> (tools/fetch_atomic_data.sh), its dataset, version, SHA-256, source and
!> licence columns.
module milca_edge_atomic_readers
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_atomic_data, only: atomic_data_t, atomic_provenance_t, atomic_table, &
        atomic_log_poly, ATOMIC_RATE, ATOMIC_CROSS_SECTION, ATOMIC_YIELD, ATOMIC_POWER, &
        ATOMIC_REFLECTION_N, ATOMIC_REFLECTION_E, ATOMIC_OK, ATOMIC_INVALID, ATOMIC_UNREADABLE, ATOMIC_UNSUPPORTED, ATOMIC_NOT_FOUND
    use milca_species, only: qe => elementary_charge_si
    implicit none
    private
    public :: atomic_read_milca, atomic_read_collisiondb, atomic_read_pwidb, &
        atomic_read_adf11, atomic_read_amjuel

    character(*), parameter :: nl = new_line('a')
contains
    subroutine atomic_read_milca(path, data, status)
        character(*), intent(in) :: path
        type(atomic_data_t), intent(out) :: data
        integer, intent(out) :: status
        character(:), allocatable :: text, line, key, value
        type(atomic_provenance_t) :: p
        real(dp), allocatable :: x(:), second(:), flat(:), row(:)
        real(dp) :: x_factor, y_factor, s_factor
        integer :: pos, quantity, ns, colon, io

        call read_text(path, text, status)
        if (status /= ATOMIC_OK) return
        status = ATOMIC_INVALID
        quantity = 0; x_factor = 1; y_factor = 0; s_factor = 1
        allocate (second(1), x(0), flat(0)); second = 1; ns = 1
        pos = 1
        do while (next_line(text, pos, line))
            if (len_trim(line) == 0) cycle
            if (line(1:1) == '#') then
                colon = index(line, ':')
                if (colon == 0) cycle
                key = trim(adjustl(line(2:colon - 1)))
                value = trim(adjustl(line(colon + 1:)))
                select case (key)
                case ('quantity')
                    select case (value)
                    case ('rate_coefficient'); quantity = ATOMIC_RATE
                    case ('cross_section'); quantity = ATOMIC_CROSS_SECTION
                    case ('sputtering_yield'); quantity = ATOMIC_YIELD
                    case ('power_coefficient'); quantity = ATOMIC_POWER
                    case ('particle_reflection'); quantity = ATOMIC_REFLECTION_N
                    case ('energy_reflection'); quantity = ATOMIC_REFLECTION_E
                    end select
                case ('x'); x_factor = unit_factor(value)
                case ('y')
                    y_factor = unit_factor(value)
                    p%y_unit = canonical_unit(value)
                case ('second')
                    s_factor = unit_factor(value)
                    p%second_unit = canonical_unit(value)
                case ('second_values')
                    ns = count_numbers(value)
                    if (ns < 1) return
                    deallocate (second)
                    allocate (second(ns))
                    read (value, *, iostat=io) second
                    if (io /= 0) return
                case ('process'); p%process = value
                case ('dataset'); p%dataset = value
                case ('version'); p%version = value
                case ('source'); p%source = value
                case ('licence'); p%licence = value
                case ('isotope'); p%isotope = value
                case ('fit'); p%fit = value
                case ('uncertainty'); p%uncertainty = value
                end select
                cycle
            end if
            allocate (row(ns + 1))
            read (line, *, iostat=io) row
            if (io /= 0) return
            x = [x, row(1)*x_factor]
            flat = [flat, row(2:)*y_factor]
            deallocate (row)
        end do
        if (quantity == 0 .or. .not. (x_factor > 0 .and. y_factor > 0 .and. s_factor > 0)) return
        call apply_manifest(path, p)
        call atomic_table(data, quantity, x, second*s_factor, &
            transpose(reshape(flat, [ns, size(x)])), p, status)
    end subroutine

    subroutine atomic_read_collisiondb(path, data, status)
        character(*), intent(in) :: path
        type(atomic_data_t), intent(out) :: data
        integer, intent(out) :: status
        character(:), allocatable :: text, header, line, data_type, x_unit, y_unit, columns
        type(atomic_provenance_t) :: p
        real(dp), allocatable :: x(:), y(:)
        real(dp) :: pair(2), x_factor, y_factor, unc
        integer :: pos, quantity, io, at
        logical :: found

        call read_text(path, text, status)
        if (status /= ATOMIC_OK) return
        status = ATOMIC_UNREADABLE
        pos = 1
        if (.not. next_line(text, pos, header)) return
        if (index(header, '"qid"') == 0) return
        data_type = json_string(header, 'data_type')
        select case (data_type)
        case ('rate coefficient'); quantity = ATOMIC_RATE
        case ('cross section'); quantity = ATOMIC_CROSS_SECTION
        case default
            status = ATOMIC_UNSUPPORTED
            return
        end select
        at = index(header, '"columns"')
        if (at == 0) return
        columns = header(at:)
        x_unit = json_string(columns, 'units')
        at = index(columns, '"units"')
        y_unit = json_string(columns(at + 7:), 'units')
        x_factor = unit_factor(x_unit); y_factor = unit_factor(y_unit)
        status = ATOMIC_UNSUPPORTED
        if (.not. (x_factor > 0 .and. y_factor > 0)) return
        p%dataset = 'IAEA CollisionDB '//json_string(header, 'qid')
        p%process = json_string(header, 'reaction')
        p%source = json_string(header, 'doi')
        if (p%source == '') p%source = json_string(header, 'note')
        p%fit = json_string(header, 'func')
        if (p%fit /= '') p%fit = 'values tabulated from CollisionDB fit '//trim(p%fit)
        call json_number(header, 'unc_perc', unc, found)
        if (found) write (p%uncertainty, '(g0,a)') unc, ' % (record unc_perc)'
        if (found .and. unc > 0) p%uncertainty_factor = 1 + unc/100
        p%isotope = 'as in process'
        p%y_unit = canonical_unit(y_unit)
        p%licence = 'CC BY 4.0 unless the record states otherwise'
        status = ATOMIC_UNREADABLE
        allocate (x(0), y(0))
        do while (next_line(text, pos, line))
            if (len_trim(line) == 0 .or. index(line, '---') > 0) cycle
            read (line, *, iostat=io) pair
            if (io /= 0) return
            ! A zero at threshold has no logarithm; the table starts after it.
            if (.not. pair(2) > 0) cycle
            x = [x, pair(1)*x_factor]
            y = [y, pair(2)*y_factor]
        end do
        call apply_manifest(path, p)
        call atomic_table(data, quantity, x, [1.0_dp], reshape(y, [size(y), 1]), p, status)
    end subroutine

    !> process e.g. 'Sputtering', surface e.g. 'W', projectile e.g. 'D+',
    !> angle of incidence from the normal in degrees; match, when not empty,
    !> must occur in the record (a DOI or author).
    subroutine atomic_read_pwidb(path, process, surface, projectile, angle, match, data, status)
        character(*), intent(in) :: path, process, surface, projectile, match
        real(dp), intent(in) :: angle
        type(atomic_data_t), intent(out) :: data
        integer, intent(out) :: status
        character(:), allocatable :: text, record, refs
        type(atomic_provenance_t) :: p
        real(dp), allocatable :: x(:), y(:), unc(:)
        integer :: start, finish, depth
        integer :: order(1000)

        call read_text(path, text, status)
        if (status /= ATOMIC_OK) return
        status = ATOMIC_NOT_FOUND
        start = index(text, '[') + 1
        do
            depth = index(text(start:), '{')
            if (depth == 0) return
            start = start + depth - 1
            finish = object_end(text, start)
            if (finish == 0) then
                status = ATOMIC_UNREADABLE
                return
            end if
            record = text(start:finish)
            start = finish + 1
            if (json_string(record, 'process') /= process) cycle
            if (json_string(record, 'surface') /= surface) cycle
            if (index(record, '"species"') == 0) cycle
            if (json_string(record(index(record, '"species"'):), 'text') /= projectile) cycle
            if (len(match) > 0) then
                if (index(record, match) == 0) cycle
            end if
            call pwidb_series(record, angle, x, y, unc)
            if (size(x) < 4 .or. size(x) > size(order)) cycle
            exit
        end do
        call sort_index(x, order(:size(x)))
        x = x(order(:size(x))); y = y(order(:size(x))); unc = unc(order(:size(x)))
        refs = record(max(1, index(record, '"refs"')):)
        p%dataset = 'IAEA pwiDB psi'
        p%process = trim(projectile)//' -> '//trim(surface)//' '//trim(process)
        p%source = json_string(refs, 'authors')
        if (json_string(refs, 'doi') /= '') p%source = trim(p%source)//', '//json_string(refs, 'doi')
        p%isotope = projectile
        p%licence = 'CC BY 4.0 unless the record states otherwise'
        p%y_unit = 'atoms/ion'
        p%fit = json_string(record, 'comment')
        if (any(unc > 0)) then
            write (p%uncertainty, '(a,es9.2)') 'record unc, max relative ', maxval(unc/y)
            p%uncertainty_factor = 1 + maxval(unc/y)
        else
            p%uncertainty = 'not stated in the record'
        end if
        call apply_manifest(path, p)
        call atomic_table(data, ATOMIC_YIELD, x, [1.0_dp], reshape(y, [size(y), 1]), p, status)
    end subroutine

    !> charge is Z1, the charge of the recombining or ionising ion of the
    !> file's block header. Metastable-resolved files are not supported.
    subroutine atomic_read_adf11(path, charge, data, status)
        character(*), intent(in) :: path
        integer, intent(in) :: charge
        type(atomic_data_t), intent(out) :: data
        integer, intent(out) :: status
        character(:), allocatable :: text, line, name
        type(atomic_provenance_t) :: p
        real(dp), allocatable :: grid(:), block(:)
        real(dp), allocatable :: rate(:, :)
        integer :: pos, header(3), io, nd, nt, quantity, z, at, slash, i

        call read_text(path, text, status)
        if (status /= ATOMIC_OK) return
        status = ATOMIC_UNREADABLE
        pos = 1
        if (.not. next_line(text, pos, line)) return
        read (line, *, iostat=io) header
        if (io /= 0) return
        nd = header(2); nt = header(3)
        if (nd < 1 .or. nt < 4) return
        slash = index(path, '/', back=.true.)
        name = path(slash + 1:)
        select case (name(1:min(3, len(name))))
        case ('acd', 'scd', 'ccd', 'qcd', 'xcd'); quantity = ATOMIC_RATE
        case ('plt', 'prb', 'prc', 'pls'); quantity = ATOMIC_POWER
        case default
            status = ATOMIC_UNSUPPORTED
            return
        end select
        allocate (grid(0))
        do while (size(grid) < nd + nt)
            if (.not. next_line(text, pos, line)) return
            if (index(line, '-') == 1 .or. len_trim(line) == 0) cycle
            if (count_numbers(line) == 0) cycle
            call append_numbers(line, grid, io)
            if (io /= 0) then
                ! Metastable index lines are integers above the grids.
                status = ATOMIC_UNSUPPORTED
                return
            end if
        end do
        if (size(grid) /= nd + nt) return
        status = ATOMIC_NOT_FOUND
        do while (next_line(text, pos, line))
            at = index(line, 'Z1=')
            if (at == 0) cycle
            read (line(at + 3:), *, iostat=io) z
            if (io /= 0) then
                status = ATOMIC_UNREADABLE
                return
            end if
            if (z /= charge) cycle
            allocate (block(0))
            do while (size(block) < nd*nt)
                if (.not. next_line(text, pos, line)) exit
                call append_numbers(line, block, io)
                if (io /= 0) exit
            end do
            status = ATOMIC_UNREADABLE
            if (size(block) /= nd*nt) return
            ! Temperatures are the outer index, densities run fastest.
            allocate (rate(nt, nd))
            do i = 1, nt
                rate(i, :) = 10.0_dp**block((i - 1)*nd + 1:i*nd)*1.0e-6_dp
            end do
            p%dataset = 'ADAS ADF11 '//name
            p%process = adjustl(text(1:index(text, nl) - 1))
            write (p%isotope, '(a,i0)') 'Z1 = ', charge
            p%fit = 'log10 table, interpolated as ln K on (ln T_e, ln n_e)'
            p%uncertainty = 'not stated in the file'
            p%licence = 'as granted to the user by the data owner'
            p%second_unit = 'm-3'
            p%y_unit = merge('m3/s', 'W m3', quantity == ATOMIC_RATE)
            call apply_manifest(path, p)
            call atomic_table(data, quantity, 10.0_dp**grid(nd + 1:), &
                10.0_dp**grid(:nd)*1.0e6_dp, rate, p, status)
            return
        end do
    end subroutine

    !> section 'H.1' (sigma(E)), 'H.2' (<sigma v>(T)), 'H.3' (<sigma v>(T, E_0))
    !> 'H.4' (<sigma v>(T, n)) or 'H.10' (<sigma v E>(T, n), a power per pair
    !> [W m^3]); reaction the label after "Reaction", e.g.
    !> '2.1.5'. The validity range is taken from T1MIN/T1MAX and N2MIN/N2MAX
    !> lines of the block where present, otherwise the data file's general
    !> range 0.1 eV to 20 keV and 1e8 to 1e16 cm^-3.
    subroutine atomic_read_amjuel(path, section, reaction, data, status)
        character(*), intent(in) :: path, section, reaction
        type(atomic_data_t), intent(out) :: data
        integer, intent(out) :: status
        character(:), allocatable :: text, line, body, label
        type(atomic_provenance_t) :: p
        real(dp) :: coef(0:8, 0:8), value, scale
        integer :: pos, start, finish, quantity, io, cols(3), row, k, at
        logical :: double, in_section, found
        character(8) :: token

        call read_text(path, text, status)
        if (status /= ATOMIC_OK) return
        select case (section)
        case ('H.1'); quantity = ATOMIC_CROSS_SECTION
        case ('H.2', 'H.3', 'H.4'); quantity = ATOMIC_RATE
        case ('H.10'); quantity = ATOMIC_POWER
        case default
            status = ATOMIC_UNSUPPORTED
            return
        end select
        status = ATOMIC_NOT_FOUND
        pos = 1; in_section = .false.; start = 0
        do while (next_line(text, pos, line))
            if (index(line, '\section{') == 1) then
                at = 10
                do while (at <= len(line))
                    if (line(at:at) /= ' ') exit
                    at = at + 1
                end do
                in_section = section_matches(line(at:), section)
                cycle
            end if
            if (.not. in_section) cycle
            at = index(line, 'Reaction ')
            if (at == 0) cycle
            label = line(at + 9:)
            label = adjustl(label)
            k = scan(label, ' $')
            if (k > 0) label = label(:k - 1)
            if (label == reaction) then
                start = pos
                exit
            end if
        end do
        if (start == 0) return
        finish = len(text) + 1
        at = index(text(start:), '\subsection{')
        if (at > 0) finish = start + at - 1
        at = index(text(start:finish - 1), '\section{')
        if (at > 0) finish = start + at - 1
        body = text(start:finish - 1)

        status = ATOMIC_UNREADABLE
        coef = 0
        double = index(body, 'E-Index') > 0
        pos = 1
        if (double) then
            cols = -1
            do while (next_line(body, pos, line))
                at = index(line, 'E-Index:')
                if (at > 0) then
                    cols = -1
                    read (line(at + 8:), *, iostat=io) cols
                    cycle
                end if
                if (any(cols < 0) .or. count_numbers(line) /= 4) cycle
                read (line, *, iostat=io) value
                if (io /= 0) cycle
                row = nint(value)
                if (row < 0 .or. row > 8) return
                block
                    real(dp) :: entries(4)
                    read (line, *, iostat=io) entries
                    if (io /= 0) return
                    coef(row, cols) = entries(2:4)
                end block
            end do
        else
            found = .false.
            do while (next_line(body, pos, line))
                do k = 0, 8
                    write (token, '(a,i0,a)') ' ', k, ' '
                    at = max(index(line, ' a'//trim(adjustl(token))//' '), &
                        index(line, ' b'//trim(adjustl(token))//' '))
                    if (at == 0) cycle
                    read (line(at + 3:), *, iostat=io) coef(k, 0)
                    if (io /= 0) return
                    found = .true.
                end do
            end do
            if (.not. found) return
        end if

        p%dataset = 'AMJUEL/HYDHEL '//trim(path(index(path, '/', back=.true.) + 1:))
        p%process = trim(section)//' reaction '//trim(reaction)
        if (double) then
            p%fit = 'ln y = sum_ij c_ij (ln T)^i (ln s)^j'
        else
            p%fit = 'ln y = sum_i c_i (ln x)^i'
        end if
        p%uncertainty = trim(after_key(body, 'Max. rel. Error:'))
        if (p%uncertainty /= '') p%uncertainty = 'max relative fit error '//trim(p%uncertainty)
        p%licence = 'as granted to the user by the data owner'
        select case (quantity)
        case (ATOMIC_CROSS_SECTION); p%y_unit = 'm2'; scale = 1e-4_dp
        case (ATOMIC_POWER); p%y_unit = 'W m3'; scale = 1e-6_dp*qe
        case default; p%y_unit = 'm3/s'; scale = 1e-6_dp
        end select
        p%x_range = [range_value(body, 'T1MIN', 0.1_dp), range_value(body, 'T1MAX', 2.0e4_dp)]
        select case (section)
        case ('H.3')
            p%second_unit = 'eV'
            p%second_range = [0.1_dp, 2.0e4_dp]
        case ('H.4', 'H.10')
            p%second_unit = 'm-3'
            p%second_range = [range_value(body, 'N2MIN', 1.0e8_dp), &
                range_value(body, 'N2MAX', 1.0e16_dp)]*1.0e6_dp
        end select
        call apply_manifest(path, p)
        call atomic_log_poly(data, quantity, coef, scale, &
            merge(1.0e-14_dp, 1.0_dp, p%second_unit == 'm-3'), p, status)
    end subroutine

    ! --- pwiDB series ---------------------------------------------------

    !> Points (E, P, unc) at the requested angle, from either orientation of
    !> the json_data entries (x1 = angle with E keys, or x1 = E with angle keys).
    subroutine pwidb_series(record, angle, x, y, unc)
        character(*), intent(in) :: record
        real(dp), intent(in) :: angle
        real(dp), allocatable, intent(out) :: x(:), y(:), unc(:)
        integer :: at, entry_end, x1, x2, data_at, data_end, key_at, key_end, obj_end
        real(dp) :: x1_value, key_value, pv, uv
        character(:), allocatable :: x1_name, x2_name
        logical :: found
        integer :: io

        allocate (x(0), y(0), unc(0))
        at = index(record, '"json_data"')
        if (at == 0) return
        do
            x1 = index(record(at:), '"x1"')
            if (x1 == 0) exit
            x1 = at + x1 - 1
            x2 = x1 + index(record(x1:), '"x2"') - 1
            x1_name = json_string(record(x1:x2), 'name')
            call json_number(record(x1:x2), 'value', x1_value, found)
            if (.not. found) exit
            x2_name = json_string(record(x2:), 'name')
            data_at = x2 + index(record(x2:), '"data"') - 1
            data_at = data_at + index(record(data_at:), '{') - 1
            data_end = object_end(record, data_at)
            if (data_end == 0) exit
            entry_end = data_end
            key_at = data_at + 1
            do
                key_end = index(record(key_at:data_end), '"')
                if (key_end == 0) exit
                key_at = key_at + key_end
                key_end = key_at + index(record(key_at:), '"') - 2
                read (record(key_at:key_end), *, iostat=io) key_value
                if (io /= 0) exit
                obj_end = object_end(record, key_end + index(record(key_end:), '{') - 1)
                call json_number(record(key_end:obj_end), 'P', pv, found)
                if (.not. found) exit
                call json_number(record(key_end:obj_end), 'unc', uv, found)
                if (.not. found) uv = 0
                if (x1_name == 'angle' .and. x2_name == 'E' .and. abs(x1_value - angle) < 1e-9_dp) then
                    x = [x, key_value]; y = [y, pv]; unc = [unc, uv]
                else if (x1_name == 'E' .and. x2_name == 'angle' .and. abs(key_value - angle) < 1e-9_dp) then
                    x = [x, x1_value]; y = [y, pv]; unc = [unc, uv]
                end if
                key_at = obj_end + 1
            end do
            at = entry_end + 1
        end do
        ! A zero at threshold has no logarithm; the table starts after it.
        unc = pack(unc, y > 0); x = pack(x, y > 0); y = pack(y, y > 0)
    end subroutine

    ! --- text and JSON scanning ------------------------------------------

    subroutine read_text(path, text, status)
        character(*), intent(in) :: path
        character(:), allocatable, intent(out) :: text
        integer, intent(out) :: status
        integer :: unit, io, length
        status = ATOMIC_UNREADABLE
        open (newunit=unit, file=path, access='stream', form='unformatted', status='old', &
            action='read', iostat=io)
        if (io /= 0) return
        inquire (unit=unit, size=length)
        allocate (character(length) :: text)
        read (unit, iostat=io) text
        close (unit)
        if (io /= 0) return
        status = ATOMIC_OK
    end subroutine

    !> Next line of text from pos on, without its end-of-line characters.
    logical function next_line(text, pos, line) result(ok)
        character(*), intent(in) :: text
        integer, intent(inout) :: pos
        character(:), allocatable, intent(out) :: line
        integer :: eol
        ok = pos <= len(text)
        if (.not. ok) then
            line = ''
            return
        end if
        eol = index(text(pos:), nl)
        if (eol == 0) then
            line = text(pos:)
            pos = len(text) + 1
        else
            line = text(pos:pos + eol - 2)
            pos = pos + eol
        end if
        if (len(line) > 0) then
            if (line(len(line):) == achar(13)) line = line(:len(line) - 1)
        end if
    end function

    !> Index of the brace closing the object that opens at start, 0 if none.
    pure integer function object_end(text, start) result(finish)
        character(*), intent(in) :: text
        integer, intent(in) :: start
        integer :: i, depth
        logical :: in_string, escaped
        finish = 0
        depth = 0; in_string = .false.; escaped = .false.
        do i = start, len(text)
            if (in_string) then
                if (escaped) then
                    escaped = .false.
                else if (text(i:i) == '\') then
                    escaped = .true.
                else if (text(i:i) == '"') then
                    in_string = .false.
                end if
                cycle
            end if
            select case (text(i:i))
            case ('"'); in_string = .true.
            case ('{'); depth = depth + 1
            case ('}')
                depth = depth - 1
                if (depth == 0) then
                    finish = i
                    return
                end if
            end select
        end do
    end function

    !> String value of the first "key": "value" pair, '' when absent.
    function json_string(text, key) result(value)
        character(*), intent(in) :: text, key
        character(:), allocatable :: value
        integer :: at, q1, q2
        value = ''
        at = index(text, '"'//key//'"')
        if (at == 0) return
        at = at + len(key) + 2
        q1 = index(text(at:), ':')
        if (q1 == 0) return
        at = at + q1
        do while (at <= len(text))
            if (text(at:at) /= ' ') exit
            at = at + 1
        end do
        if (at > len(text)) return
        if (text(at:at) /= '"') return
        q2 = index(text(at + 1:), '"')
        if (q2 == 0) return
        value = text(at + 1:at + q2 - 1)
    end function

    subroutine json_number(text, key, value, found)
        character(*), intent(in) :: text, key
        real(dp), intent(out) :: value
        logical, intent(out) :: found
        integer :: at, finish, io
        value = 0; found = .false.
        at = index(text, '"'//key//'"')
        if (at == 0) return
        at = at + len(key) + 2
        at = at + index(text(at:), ':')
        finish = at + scan(text(at:), ',}]') - 2
        if (finish < at) return
        read (text(at:finish), *, iostat=io) value
        found = io == 0
    end subroutine

    !> Factor to MILCA units for a source unit, 0 when unknown.
    pure real(dp) function unit_factor(unit) result(f)
        character(*), intent(in) :: unit
        select case (trim(unit))
        case ('eV', 'm-3', 'm2', 'm3/s', 'm3.s-1', 'W m3', 'W.m3', '1', 'atoms/ion', 'deg')
            f = 1
        case ('keV'); f = 1.0e3_dp
        case ('cm-3', 'cm3/s', 'cm3.s-1', 'W cm3', 'W.cm3'); f = 1.0e-6_dp
        case ('cm2'); f = 1.0e-4_dp
        case default; f = 0
        end select
    end function

    function canonical_unit(unit) result(c)
        character(*), intent(in) :: unit
        character(:), allocatable :: c
        select case (trim(unit))
        case ('cm-3', 'm-3'); c = 'm-3'
        case ('cm2', 'm2'); c = 'm2'
        case ('cm3/s', 'cm3.s-1', 'm3/s', 'm3.s-1'); c = 'm3/s'
        case ('W cm3', 'W.cm3', 'W m3', 'W.m3'); c = 'W m3'
        case ('keV', 'eV'); c = 'eV'
        case default; c = trim(unit)
        end select
    end function

    integer function count_numbers(line) result(n)
        character(*), intent(in) :: line
        real(dp) :: v(64)
        integer :: io, k
        n = 0
        do k = 1, 64
            read (line, *, iostat=io) v(:k)
            if (io /= 0) exit
            n = k
        end do
    end function

    !> Append the reals of a line; io /= 0 for a line with non-numeric text
    !> or integer-only metastable counts.
    subroutine append_numbers(line, values, io)
        character(*), intent(in) :: line
        real(dp), allocatable, intent(inout) :: values(:)
        integer, intent(out) :: io
        integer :: n
        real(dp), allocatable :: v(:)
        io = 0
        n = count_numbers(line)
        if (n == 0) then
            io = 1
            return
        end if
        if (index(line, '.') == 0) then
            io = 2
            return
        end if
        allocate (v(n))
        read (line, *, iostat=io) v
        if (io == 0) values = [values, v]
    end subroutine

    logical function section_matches(rest, section) result(ok)
        character(*), intent(in) :: rest, section
        integer :: n
        n = len(section)
        ok = .false.
        if (len(rest) <= n) return
        ok = rest(:n) == section .and. scan(rest(n + 1:n + 1), ' :') == 1
    end function

    function after_key(text, key) result(value)
        character(*), intent(in) :: text, key
        character(:), allocatable :: value
        integer :: at, eol
        value = ''
        at = index(text, key)
        if (at == 0) return
        at = at + len(key)
        eol = index(text(at:), nl)
        if (eol == 0) eol = len(text) - at + 2
        value = trim(adjustl(text(at:at + eol - 2)))
    end function

    !> Value of "KEY =   0.10000D 00 ..." lines, default when absent.
    real(dp) function range_value(text, key, default) result(v)
        character(*), intent(in) :: text, key
        real(dp), intent(in) :: default
        character(:), allocatable :: rest
        character(32) :: mantissa, exponent
        integer :: io, e
        real(dp) :: m
        v = default
        rest = after_key(text, key)
        if (len(rest) == 0) return
        if (rest(1:1) == '=') rest = adjustl(rest(2:))
        ! AMJUEL writes "0.10000D 00" with a blank after D.
        read (rest, *, iostat=io) mantissa, exponent
        if (io /= 0) return
        e = scan(mantissa, 'Dd')
        if (e > 0) then
            read (mantissa(:e - 1), *, iostat=io) m
            if (io /= 0) return
            if (len_trim(mantissa) > e) then
                read (mantissa(e + 1:), *, iostat=io) e
            else
                read (exponent, *, iostat=io) e
            end if
            if (io /= 0) return
            v = m*10.0_dp**e
        else
            read (mantissa, *, iostat=io) m
            if (io == 0) v = m
        end if
    end function

    !> Columns file, sha256, dataset, version, source, licence of the
    !> PROVENANCE.tsv beside path, for the row naming its file.
    subroutine apply_manifest(path, p)
        character(*), intent(in) :: path
        type(atomic_provenance_t), intent(inout) :: p
        character(:), allocatable :: text, line, name, manifest
        character(256) :: fields(6)
        integer :: slash, pos, status, k, tab, start
        slash = index(path, '/', back=.true.)
        manifest = path(:slash)//'PROVENANCE.tsv'
        name = path(slash + 1:)
        call read_text(manifest, text, status)
        if (status /= ATOMIC_OK) return
        pos = 1
        do while (next_line(text, pos, line))
            fields = ''
            start = 1
            do k = 1, 6
                tab = index(line(start:), achar(9))
                if (tab == 0) then
                    fields(k) = line(start:)
                    exit
                end if
                fields(k) = line(start:start + tab - 2)
                start = start + tab
            end do
            if (fields(1) /= name) cycle
            p%sha256 = fields(2)
            if (fields(3) /= '') p%dataset = trim(fields(3))//'; '//trim(p%dataset)
            p%version = fields(4)
            if (fields(5) /= '') p%source = trim(p%source)//'; retrieved from '//trim(fields(5))
            if (fields(6) /= '') p%licence = fields(6)
            return
        end do
    end subroutine

    pure subroutine sort_index(x, order)
        real(dp), intent(in) :: x(:)
        integer, intent(out) :: order(:)
        integer :: i, j, t
        order = [(i, i = 1, size(x))]
        do i = 2, size(x)
            t = order(i)
            j = i - 1
            do while (j >= 1)
                if (x(order(j)) <= x(t)) exit
                order(j + 1) = order(j)
                j = j - 1
            end do
            order(j + 1) = t
        end do
    end subroutine
end module milca_edge_atomic_readers
