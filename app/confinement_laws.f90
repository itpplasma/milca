program confinement_laws
    !! Published laws of confinement at the rows of a table (docs/confinement-laws.md):
    !!   confinement_laws TABLE.csv KNOWLEDGE_DIRECTORY LAW[+TERM+TERM] ...
    !! TABLE.csv: the header names quantities of knowledge/ in their units, other columns are ignored.
    !! A blank or 0 means missing. LAW: a relation for the confinement time, for a sum with the
    !! relations of its terms. Prints one line per row and law: row, law, value, distance from the
    !! tested range in half widths of its logarithm. Rows that lack an input of the law are left out.
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use milca_knowledge, only: knowledge_t, name_length, topics
    use milca_model_chain, only: model_chain_t, given_t, chosen_t, NODE_USUAL
    implicit none
    type(knowledge_t) :: tables
    character(1024) :: file, directory
    character(256) :: law
    character(name_length), allocatable :: column(:)
    real(dp), allocatable :: value(:, :), result(:), outside(:)
    character(:), allocatable :: device
    type(chosen_t), allocatable :: chosen(:)
    integer :: k, row, at

    if (command_argument_count() < 3) &
        call fail('usage: confinement_laws TABLE.csv KNOWLEDGE_DIRECTORY LAW[+TERM] ...')
    call get_command_argument(1, file)
    call get_command_argument(2, directory)
    call tables%read(trim(directory), topics)
    if (tables%message /= '') call fail(tables%message)
    call read_table()
    allocate (result(size(value, 2)), outside(size(value, 2)))
    print '(a)', 'row,law,value,outside'
    do k = 3, command_argument_count()
        call get_command_argument(k, law)
        call split(law, chosen)
        at = findloc(tables%relation%name, chosen(1)%name, 1)
        if (at == 0) call fail('no relation '//trim(chosen(1)%name))
        device = trim(tables%relation(at)%configuration)
        !$omp parallel do schedule(dynamic, 16)
        do row = 1, size(value, 2)
            call evaluate(value(:, row), result(row), outside(row))
        end do
        do row = 1, size(value, 2)
            if (result(row) > 0) print '(i0, a, es14.6, a, f0.3)', row, ','//trim(law)//',', &
                result(row), ',', outside(row)
        end do
    end do

contains

    subroutine fail(message)
        character(*), intent(in) :: message
        write (error_unit, '(a)') 'confinement_laws: '//message
        error stop 1
    end subroutine fail

    subroutine split(text, chosen)
        character(*), intent(in) :: text
        type(chosen_t), allocatable, intent(out) :: chosen(:)
        character(:), allocatable :: rest
        integer :: cut
        allocate (chosen(0))
        rest = trim(text)//'+'
        do while (rest /= '')
            cut = index(rest, '+')
            chosen = [chosen, chosen_t(rest(:cut - 1))]
            rest = rest(cut + 1:)
        end do
    end subroutine split

    subroutine evaluate(input, tau, distance)
        real(dp), intent(in) :: input(:)
        real(dp), intent(out) :: tau, distance
        type(model_chain_t) :: chain
        type(given_t), allocatable :: given(:)
        real(dp), allocatable :: x(:)
        integer :: i
        tau = 0; distance = 0
        given = [(given_t(column(i), input(i)), i=1, size(column))]
        given = pack(given, given%value > 0)
        call chain%init(tables, device, ['confinement_time'], given, chosen)
        if (chain%message /= '') return
        ! A usual range in place of an input is no test of a law
        if (any(chain%node%kind == NODE_USUAL)) return
        call chain%settle(x)
        if (chain%message /= '') return
        tau = exp(x(1)); distance = maxval(chain%node%outside)
    end subroutine evaluate

    subroutine read_table()
        character(4096) :: line
        character(64) :: field(64)
        integer, allocatable :: place(:)
        real(dp), allocatable :: row(:)
        integer :: io, status, i
        open (newunit=io, file=file, status='old', action='read', iostat=status)
        if (status /= 0) call fail('cannot open '//trim(file))
        read (io, '(a)') line
        call cut(line, field)
        allocate (column(0), place(0))
        do i = 1, size(field)
            if (field(i) == '' .or. field(i) == 'confinement_time') cycle
            if (tables%find(field(i)) == 0) cycle
            column = [column, field(i) (:name_length)]; place = [place, i]
        end do
        allocate (value(size(column), 0), row(size(column)))
        do
            read (io, '(a)', iostat=status) line
            if (status /= 0) exit
            call cut(line, field)
            row = 0
            do i = 1, size(column)
                if (field(place(i)) /= '') read (field(place(i)), *, iostat=status) row(i)
            end do
            value = reshape([value, row], [size(column), size(value, 2) + 1])
        end do
        close (io)
    end subroutine read_table

    subroutine cut(line, field)
        character(*), intent(in) :: line
        character(*), intent(out) :: field(:)
        integer :: i, from, to
        field = ''; from = 1
        do i = 1, size(field)
            to = index(line(from:), ',')
            if (to == 0) then
                field(i) = adjustl(line(from:))
                return
            end if
            field(i) = adjustl(line(from:from + to - 2)); from = from + to
        end do
    end subroutine cut
end program confinement_laws
