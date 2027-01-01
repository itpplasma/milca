module milca_bundle_results
    !! Results of all models for one plasma with the errors of each, written, read, reported and
    !! compared (docs/plasma-bundle.md#results). Another code can write the same file.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_power_ledger, only: power_ledger_t, entry_t, entry_of, entries, origin_name, &
        ORIGIN_UNKNOWN, ORIGIN_NEGLECTED, ORIGIN_CONTAINED
    use milca_bundle, only: integer_text
    implicit none
    private
    public :: results_t, model_t, value_t, curve_t, results_write, results_read, results_report, &
        results_compare

    integer, parameter :: most = 1001
    real(dp), parameter :: unset = -huge(1.0_dp)

    type :: model_t
        character(24) :: name = ''
        character(32) :: item = '' !! which beam, launcher or wall
        character(16) :: state = '' !! done, failed, prepared or not applicable
        character(256) :: reason = ''
        real(dp) :: seconds = 0
    end type model_t
    type :: value_t
        character(24) :: model = ''
        character(32) :: item = ''
        character(48) :: name = ''
        character(16) :: unit = ''
        !> Standard deviations from grids and samples, from the errors of the bundle and from what
        !! the model leaves out. Negative if not known
        real(dp) :: value = 0, numerical = -1, input = -1, model_error = -1
    end type value_t
    type :: curve_t
        !! Over rho, the root of the toroidal flux normalised at the boundary of the plasma
        character(24) :: model = ''
        character(32) :: item = ''
        character(48) :: name = ''
        character(16) :: unit = ''
        real(dp), allocatable :: rho(:), y(:)
    end type curve_t
    type :: results_t
        character(256) :: title = '', code = ''
        real(dp) :: time = 0
        type(model_t), allocatable :: models(:)
        type(value_t), allocatable :: values(:)
        type(curve_t), allocatable :: curves(:)
        type(power_ledger_t) :: ledger
        logical :: has_ledger = .false.
    end type results_t
contains
    subroutine results_write(directory, self, message)
        !! results.nml and ledger.txt
        character(*), intent(in) :: directory
        type(results_t), intent(in) :: self
        character(:), allocatable, intent(out) :: message
        integer :: io, status, k
        message = ''
        open (newunit=io, file=directory//'/results.nml', status='replace', action='write', &
            iostat=status)
        if (status /= 0) then
            message = 'cannot write '//directory//'/results.nml'
            return
        end if
        write (io, '(a)') '&run', '  version = 1', '  title = '//quoted(self%title), &
            '  code = '//quoted(self%code)
        write (io, '(a, es24.16e3)') '  time = ', self%time
        write (io, '(a)') '/'
        do k = 1, size(self%models)
            associate (o => self%models(k))
                write (io, '(a)') '&program', '  name = '//quoted(o%name), '  item = '//quoted(o%item), &
                    '  state = '//quoted(o%state), '  reason = '//quoted(o%reason)
                write (io, '(a, f0.3, a)') '  seconds = ', o%seconds, ' /'
            end associate
        end do
        do k = 1, size(self%values)
            associate (o => self%values(k))
                write (io, '(a)') '&result', '  model = '//quoted(o%model)//' item = '//quoted(o%item), &
                    '  name = '//quoted(o%name)//' unit = '//quoted(o%unit)
                write (io, '(a, es24.16e3)') '  value = ', o%value
                if (o%numerical >= 0) write (io, '(a, es12.4e3)') '  numerical = ', o%numerical
                if (o%input >= 0) write (io, '(a, es12.4e3)') '  input = ', o%input
                if (o%model_error >= 0) write (io, '(a, es12.4e3)') '  model_error = ', o%model_error
                write (io, '(a)') '/'
            end associate
        end do
        do k = 1, size(self%curves)
            associate (o => self%curves(k))
                write (io, '(a)') '&curve', '  model = '//quoted(o%model)//' item = '//quoted(o%item), &
                    '  name = '//quoted(o%name)//' unit = '//quoted(o%unit)
                write (io, '(a, *(4es17.8e3, :, /, 8x))') '  rho = ', o%rho
                write (io, '(a, *(4es17.8e3, :, /, 8x))') '  y =   ', o%y
                write (io, '(a)') '/'
            end associate
        end do
        close (io)
        if (.not. self%has_ledger) return
        open (newunit=io, file=directory//'/ledger.txt', status='replace', action='write', &
            iostat=status)
        if (status /= 0) then
            message = 'cannot write '//directory//'/ledger.txt'
            return
        end if
        call self%ledger%write(io)
        close (io)
    end subroutine results_write

    subroutine results_read(directory, self, message)
        character(*), intent(in) :: directory
        type(results_t), intent(out) :: self
        character(:), allocatable, intent(out) :: message
        character(256) :: title, code, reason, trouble
        character(48) :: name
        character(32) :: item
        character(24) :: model
        character(16) :: unit, state
        real(dp) :: time, seconds, value, numerical, input, model_error, rho(most), y(most)
        integer :: io, status, version
        logical :: found
        namelist /run/ version, title, code, time
        namelist /program/ name, item, state, reason, seconds
        namelist /result/ model, item, name, unit, value, numerical, input, model_error
        namelist /curve/ model, item, name, unit, rho, y
        message = ''
        allocate (self%models(0), self%values(0), self%curves(0))
        open (newunit=io, file=directory//'/results.nml', status='old', action='read', iostat=status)
        if (status /= 0) then
            message = 'cannot open '//directory//'/results.nml. Is this the directory of a run?'
            return
        end if
        version = 0; title = ''; code = ''; time = 0
        read (io, nml=run, iostat=status, iomsg=trouble)
        if (status /= 0) then
            message = directory//'/results.nml: &run: '//trim(trouble)
        else if (version /= 1) then
            message = directory//'/results.nml: &run version must be 1'
        end if
        if (message /= '') return
        self%title = title; self%code = code; self%time = time
        rewind (io)
        do
            name = ''; item = ''; state = ''; reason = ''; seconds = 0
            read (io, nml=program, iostat=status, iomsg=trouble)
            if (status /= 0) exit
            self%models = [self%models, model_t(name(:24), item, state, reason, seconds)]
        end do
        if (.not. is_iostat_end(status)) message = directory//'/results.nml: &program: '//trim(trouble)
        rewind (io)
        do
            model = ''; item = ''; name = ''; unit = ''; value = unset
            numerical = -1; input = -1; model_error = -1
            read (io, nml=result, iostat=status, iomsg=trouble)
            if (status /= 0) exit
            if (.not. value > unset) message = directory//'/results.nml: &result '//trim(name)// &
                ' has no value'
            self%values = [self%values, value_t(model, item, name, unit, value, numerical, input, &
                model_error)]
        end do
        if (.not. is_iostat_end(status)) message = directory//'/results.nml: &result: '//trim(trouble)
        rewind (io)
        do
            model = ''; item = ''; name = ''; unit = ''; rho = unset; y = unset
            read (io, nml=curve, iostat=status, iomsg=trouble)
            if (status /= 0) exit
            if (count(rho > unset) /= count(y > unset) .or. count(rho > unset) < 2) then
                message = directory//'/results.nml: &curve '//trim(name)//' needs rho and y of equal length'
                exit
            end if
            self%curves = [self%curves, curve_t(model, item, name, unit, pack(rho, rho > unset), &
                pack(y, y > unset))]
        end do
        if (message == '' .and. .not. is_iostat_end(status)) message = directory// &
            '/results.nml: &curve: '//trim(trouble)
        close (io)
        if (message /= '') return
        inquire (file=directory//'/ledger.txt', exist=found)
        if (.not. found) return
        open (newunit=io, file=directory//'/ledger.txt', status='old', action='read')
        call self%ledger%read(io, message)
        close (io)
        if (message /= '') message = directory//'/ledger.txt: '//message
        self%has_ledger = .true.
    end subroutine results_read

    function quoted(text) result(word)
        !! Fortran string with doubled quotes
        character(*), intent(in) :: text
        character(:), allocatable :: word
        integer :: k
        word = "'"
        do k = 1, len_trim(text)
            word = word//text(k:k)
            if (text(k:k) == "'") word = word//"'"
        end do
        word = word//"'"
    end function quoted

    subroutine results_report(io, self, notes)
        !! Markdown
        integer, intent(in) :: io
        type(results_t), intent(in) :: self
        character(*), intent(in) :: notes(:)
        type(entry_t) :: e
        real(dp) :: defect, relative
        integer :: k, status
        character(8), parameter :: verdict(0:3) = [character(8) :: 'closed', 'VIOLATED', 'open', 'trivial']
        write (io, '(a)') '# '//trim(self%title), '', 'Written by '//trim(self%code)// &
            '. Errors are one standard deviation: of grids and samples, from the errors stated in'// &
            ' the bundle, and from what a model leaves out. A missing one is not known, not zero.'
        if (size(notes) > 0) write (io, '(a)') '', '## Notes on the input', ''
        do k = 1, size(notes)
            write (io, '(a)') '- '//trim(notes(k))
        end do
        write (io, '(a)') '', '## Models', '', '| Model | For | State | Seconds | Reason |', &
            '|---|---|---|---|---|'
        do k = 1, size(self%models)
            associate (o => self%models(k))
                write (io, '(a)') '| '//trim(o%name)//' | '//trim(o%item)//' | '//trim(o%state)// &
                    ' | '//integer_text(nint(o%seconds))//' | '//trim(o%reason)//' |'
            end associate
        end do
        write (io, '(a)') '', '## Results', '', &
            '| Model | For | Quantity | Unit | Value | Numerical | Input | Model |', &
            '|---|---|---|---|---|---|---|---|'
        do k = 1, size(self%values)
            associate (o => self%values(k))
                write (io, '(a)') '| '//trim(o%model)//' | '//trim(o%item)//' | '//trim(o%name)// &
                    ' | '//trim(o%unit)//' | '//number(o%value)//' | '//known(o%numerical)//' | '// &
                    known(o%input)//' | '//known(o%model_error)//' |'
            end associate
        end do
        if (self%has_ledger) then
            write (io, '(a)') '', '## Account of power and particles', '', &
                'Definitions: docs/power-ledger.md. Entries without a value are not calculated by any model here.', &
                '', '| Entry | Value | Unit | Origin |', '|---|---|---|---|'
            do k = 1, entries
                if (any(self%ledger%origin(k) == [ORIGIN_UNKNOWN, ORIGIN_NEGLECTED, &
                    ORIGIN_CONTAINED])) cycle
                e = entry_of(k)
                write (io, '(a)') '| '//trim(e%name)//' | '//number(self%ledger%value(k))//' | '// &
                    trim(e%unit)//' | '//trim(origin_name(self%ledger%origin(k)))//' |'
            end do
            write (io, '(a)') '', '| Balance | Defect over sources | Verdict |', '|---|---|---|'
            call balances()
        end if
        write (io, '(a)') '', 'Profiles are in results.nml.'
    contains
        subroutine balances()
            use milca_power_ledger, only: BALANCE_EXTERNAL, BALANCE_FAST, BALANCE_THERMAL, &
                balance_name
            integer, parameter :: shown(3) = [BALANCE_EXTERNAL, BALANCE_FAST, BALANCE_THERMAL]
            integer :: i
            do i = 1, 3
                call self%ledger%balance(shown(i), defect, relative, status)
                if (verdict(status) == 'open') then
                    write (io, '(a)') '| '//trim(balance_name(shown(i)))//' | | open, a term is missing |'
                else
                    write (io, '(a)') '| '//trim(balance_name(shown(i)))//' | '//number(relative)//' | '// &
                        trim(verdict(status))//' |'
                end if
            end do
        end subroutine balances
    end subroutine results_report

    function number(x) result(text)
        !! Five digits
        real(dp), intent(in) :: x
        character(:), allocatable :: text
        character(16) :: buffer, form
        text = '0'
        if (.not. abs(x) > 0) return
        if (abs(x) >= 1.0e-2_dp .and. abs(x) < 1.0e5_dp) then
            write (form, '(a, i0, a)') '(f14.', max(4 - floor(log10(abs(x))), 0), ')'
            write (buffer, form) x
        else
            write (buffer, '(es12.4)') x
        end if
        text = trim(adjustl(buffer))
    end function number

    function known(x) result(text)
        real(dp), intent(in) :: x
        character(:), allocatable :: text
        text = '?'
        if (x >= 0) text = number(x)
    end function known

    subroutine results_compare(io, a, b, same_input)
        !! Difference against the sum of the errors of both sides. Errors from the input count only
        !! if the inputs differ, since equal inputs have equal errors, and errors of the models only
        !! if the codes differ. Agreement means a difference and errors of at most 1 %. A small
        !! difference within large errors stays undecided.
        integer, intent(in) :: io
        type(results_t), intent(in) :: a, b
        logical, intent(in) :: same_input
        real(dp), parameter :: bound = 0.01_dp
        character(:), allocatable :: verdict
        real(dp) :: scale, change, allowed
        integer :: k, j, counts(3)
        character(:), allocatable :: counted
        logical :: complete, same_code
        type(entry_t) :: e
        counts = 0
        same_code = a%code == b%code
        counted = 'Counted are the errors of grids and samples'
        if (.not. same_input) counted = counted//', of the stated input'
        if (.not. same_code) counted = counted//', of what the models leave out'
        write (io, '(a)') '', counted//'.'
        write (io, '(a)') '', '## Results', '', '| Model | For | Quantity | Unit | First | Second | '// &
            'Difference [%] | Errors of both [%] | Verdict |', '|---|---|---|---|---|---|---|---|---|'
        do k = 1, size(a%values)
            associate (u => a%values(k))
                j = partner(u)
                if (j == 0) cycle
                associate (v => b%values(j))
                    if (u%unit /= v%unit) then
                        write (io, '(a)') '| '//trim(u%model)//' | '//trim(u%item)//' | '// &
                            trim(u%name)//' | '//trim(u%unit)//' and '//trim(v%unit)// &
                            ' | | | | | units differ |'
                        cycle
                    end if
                    scale = max(abs(u%value), abs(v%value), tiny(1.0_dp))
                    change = abs(u%value - v%value)/scale
                    allowed = (max(u%numerical, 0.0_dp) + max(v%numerical, 0.0_dp))/scale
                    complete = min(u%numerical, v%numerical) >= 0
                    if (.not. same_code) then
                        allowed = allowed + (max(u%model_error, 0.0_dp) + max(v%model_error, 0.0_dp))/scale
                        complete = complete .and. min(u%model_error, v%model_error) >= 0
                    end if
                    if (.not. same_input) then
                        allowed = allowed + (max(u%input, 0.0_dp) + max(v%input, 0.0_dp))/scale
                        complete = complete .and. min(u%input, v%input) >= 0
                    end if
                    if (complete .and. max(change, allowed) <= bound .and. change <= &
                        max(allowed, 4*epsilon(1.0_dp))) then
                        verdict = 'agree'; counts(1) = counts(1) + 1
                    else if (complete .and. change > allowed) then
                        verdict = 'DIFFER'; counts(3) = counts(3) + 1
                    else
                        verdict = 'undecided'; counts(2) = counts(2) + 1
                        if (.not. complete) verdict = 'undecided, an error is not known'
                    end if
                    write (io, '(a)') '| '//trim(u%model)//' | '//trim(u%item)//' | '//trim(u%name)// &
                        ' | '//trim(u%unit)//' | '//number(u%value)//' | '//number(v%value)//' | '// &
                        number(100*change)//' | '//number(100*allowed)//' | '//verdict//' |'
                end associate
            end associate
        end do
        write (io, '(a, i0, a, i0, a, i0, a)') ''//new_line('a')//'Agreement in ', counts(1), &
            ', undecided ', counts(2), ', different ', counts(3), '.'
        call alone('first', a, b); call alone('second', b, a)
        call curves()
        if (.not. (a%has_ledger .and. b%has_ledger)) return
        write (io, '(a)') '', '## Account of power and particles', ''
        if (abs(a%ledger%boundary - b%ledger%boundary) > 1.0e-3_dp) then
            write (io, '(a)') 'Not compared, the accounts end at rho = '//number(a%ledger%boundary)// &
                ' and '//number(b%ledger%boundary)//'.'
            return
        end if
        write (io, '(a)') '| Entry | Unit | First | Second | Difference [%] |', '|---|---|---|---|---|'
        do k = 1, entries
            if (any([a%ledger%origin(k), b%ledger%origin(k)] == ORIGIN_UNKNOWN)) cycle
            if (any([a%ledger%origin(k), b%ledger%origin(k)] == ORIGIN_CONTAINED)) cycle
            if (all([a%ledger%origin(k), b%ledger%origin(k)] == ORIGIN_NEGLECTED)) cycle
            e = entry_of(k)
            scale = max(abs(a%ledger%value(k)), abs(b%ledger%value(k)), tiny(1.0_dp))
            write (io, '(a)') '| '//trim(e%name)//' | '//trim(e%unit)//' | '// &
                number(a%ledger%value(k))//' | '//number(b%ledger%value(k))//' | '// &
                number(100*abs(a%ledger%value(k) - b%ledger%value(k))/scale)//' |'
        end do
    contains
        integer function partner(u) result(at)
            type(value_t), intent(in) :: u
            do at = 1, size(b%values)
                if (b%values(at)%model == u%model .and. b%values(at)%item == u%item .and. &
                    b%values(at)%name == u%name) return
            end do
            at = 0
        end function partner

        subroutine alone(which, x, y)
            character(*), intent(in) :: which
            type(results_t), intent(in) :: x, y
            integer :: i, m
            character(:), allocatable :: list
            list = ''
            do i = 1, size(x%values)
                do m = 1, size(y%values)
                    if (y%values(m)%model == x%values(i)%model .and. y%values(m)%item == &
                        x%values(i)%item .and. y%values(m)%name == x%values(i)%name) exit
                end do
                if (m > size(y%values)) list = list//', '//trim(x%values(i)%model)//' '// &
                    trim(x%values(i)%item)//' '//trim(x%values(i)%name)
            end do
            if (list /= '') write (io, '(a)') '', 'Only in the '//which//': '//list(3:)//'.'
        end subroutine alone

        subroutine curves()
            !! Mean of the difference over rho against the root mean square of the first. Curves
            !! carry no errors, so that no verdict follows
            integer :: i, m, n
            real(dp), allocatable :: other(:)
            if (size(a%curves) == 0 .or. size(b%curves) == 0) return
            write (io, '(a)') '', '## Profiles', '', &
                '| Model | For | Quantity | Root mean square difference [%] | Largest at rho |', &
                '|---|---|---|---|---|'
            do i = 1, size(a%curves)
                associate (u => a%curves(i))
                    do m = 1, size(b%curves)
                        associate (v => b%curves(m))
                            if (u%model /= v%model .or. u%item /= v%item .or. u%name /= v%name .or. &
                                u%unit /= v%unit) cycle
                            other = [(between(v%rho, v%y, u%rho(n)), n=1, size(u%rho))]
                            write (io, '(a)') '| '//trim(u%model)//' | '//trim(u%item)//' | '// &
                                trim(u%name)//' | '//number(100*norm2(other - u%y)/max(norm2(u%y), &
                                norm2(other), tiny(1.0_dp)))//' | '// &
                                number(u%rho(maxloc(abs(other - u%y), 1)))//' |'
                        end associate
                    end do
                end associate
            end do
        end subroutine curves
    end subroutine results_compare

    pure real(dp) function between(x, y, at) result(value)
        real(dp), intent(in) :: x(:), y(:), at
        integer :: k
        k = min(max(count(x <= at), 1), size(x) - 1)
        value = y(k) + min(max((at - x(k))/(x(k + 1) - x(k)), 0.0_dp), 1.0_dp)*(y(k + 1) - y(k))
    end function between
end module milca_bundle_results
