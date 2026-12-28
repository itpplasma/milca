program test_verification_table
    !! The table of model pairs against the registered tests and the graded models:
    !!   test_verification_table KNOWLEDGE_DIRECTORY REGISTERED_TESTS CONFIDENCE_TABLE
    use milca_knowledge, only: knowledge_t, pair_t, topics
    implicit none
    integer, parameter :: long = 256
    type(knowledge_t) :: tables, broken
    type(pair_t) :: pair
    character(long), allocatable :: tests(:), models(:)
    character(long) :: argument
    integer :: k

    call get_command_argument(1, argument)
    call tables%read(trim(argument), topics)
    call get_command_argument(2, argument)
    tests = lines(argument)
    call get_command_argument(3, argument)
    models = graded(lines(argument))
    print '(3(i0, a))', size(tables%pair), ' pairs, ', size(tests), ' tests, ', size(models), &
        ' graded models'
    if (size(models) < 25) error stop 'graded models not found'
    call tables%check_pairs(tests, models)
    if (tables%message /= '') then
        print '(a)', tables%message
        error stop 'table of model pairs'
    end if

    ! Defects that the checks must find
    broken = tables; broken%pair(1)%test(1) = 'no_such_test'
    call broken%check_pairs(tests, models)
    if (index(broken%message, 'no_such_test') == 0) error stop 'unknown test passes'
    broken = tables
    call broken%check_pairs(tests, [character(long) :: models, 'model of tomorrow'])
    if (index(broken%message, 'model of tomorrow') == 0) error stop 'model without rung passes'
    broken = tables; broken%pair(1)%second = 'nothing'
    call broken%check()
    if (broken%message == '') error stop 'pair with an unknown model passes'
    broken = tables; k = findloc(broken%rung%gap /= '', .false., 1)
    broken%pair = pack(broken%pair, broken%pair%first /= broken%rung(k)%name &
        .and. broken%pair%second /= broken%rung(k)%name)
    call broken%check()
    if (broken%message == '') error stop 'unchecked model without a reason passes'

    pair%neglected = 0.004; pair%error = [0.001, 0.002]; pair%deviation = 0.006
    if (pair%status() /= 'verified') error stop 'verified'
    pair%deviation = 0.008
    if (pair%status() /= 'open') error stop 'difference larger than explained'
    pair%neglected = 0.03
    if (pair%status() /= 'undecided') error stop 'wide band without a cause'
    pair%cause = 'known'
    if (pair%status() /= 'accepted') error stop 'accepted'
contains
    function lines(file) result(text)
        character(*), intent(in) :: file
        character(long), allocatable :: text(:)
        character(long) :: line
        integer :: io, status
        allocate (text(0))
        open (newunit=io, file=trim(file), status='old', action='read')
        do
            read (io, '(a)', iostat=status) line
            if (status /= 0) exit
            text = [text, line]
        end do
        close (io)
    end function lines

    function graded(text) result(names)
        !! First column of the tables with the heading Model, Experiment
        character(*), intent(in) :: text(:)
        character(long), allocatable :: names(:)
        logical :: inside
        integer :: i
        allocate (names(0)); inside = .false.
        do i = 1, size(text)
            if (index(text(i), '| Model | Experiment |') == 1) then
                inside = .true.
            else if (text(i)(1:1) /= '|') then
                inside = .false.
            else if (inside .and. text(i)(2:2) /= '-') then
                names = [character(long) :: names, adjustl(text(i)(2:index(text(i)(2:), '|')))]
            end if
        end do
    end function graded
end program test_verification_table
