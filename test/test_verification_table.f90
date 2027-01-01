program test_verification_table
    !! The table of model pairs against the registered tests and the graded models:
    !!   test_verification_table KNOWLEDGE_DIRECTORY REGISTERED_TESTS CONFIDENCE_TABLE
    use milca_knowledge, only: knowledge_t, pair_t, evidence_t, rung_t, topics
    implicit none
    integer, parameter :: long = 256
    type(knowledge_t) :: tables, broken
    type(pair_t) :: pair
    character(long), allocatable :: tests(:), models(:)
    character(long) :: argument
    integer :: k
    logical :: there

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

    broken = tables; broken%evidence(1)%rung = 'nothing'
    call broken%check()
    if (broken%message == '') error stop 'evidence for an unknown model passes'
    broken = tables; broken%evidence(1)%link = ''; broken%evidence(1)%test = ''
    call broken%check()
    if (broken%message == '') error stop 'evidence without a source passes'
    broken = tables; broken%evidence(1)%test(1) = 'no_such_test'
    call broken%check_pairs(tests, models)
    if (index(broken%message, 'no_such_test') == 0) error stop 'evidence with an unknown test passes'
    broken = tables
    broken%evidence = pack(tables%evidence, tables%evidence%rung /= 'grad_shafranov' .or. &
        tables%evidence%step /= 'measurements')
    call broken%check()
    if (index(broken%message, 'nothing said about its measurements') == 0) &
        error stop 'model of the chain without a word on measurements passes'
    call get_command_argument(1, argument)
    do k = 1, size(tables%evidence)
        associate (link => tables%evidence(k)%link)
            if (link == '') cycle
            if (index(link, '#') > 0) then
                inquire (file=trim(argument)//'/../'//link(:index(link, '#') - 1), exist=there)
            else
                inquire (file=trim(argument)//'/../'//trim(link), exist=there)
            end if
            if (.not. there) then
                print '(a)', trim(link)
                error stop 'source of evidence does not exist'
            end if
        end associate
    end do
    call states()

    pair%neglected = 0.004; pair%error = [0.001, 0.002]; pair%deviation = 0.006
    if (pair%status() /= 'verified') error stop 'verified'
    pair%deviation = 0.008
    if (pair%status() /= 'open') error stop 'difference larger than explained'
    pair%neglected = 0.03
    if (pair%status() /= 'undecided') error stop 'wide band without a cause'
    pair%cause = 'known'
    if (pair%status() /= 'accepted') error stop 'accepted'
contains
    subroutine states()
        !! State of a model whose comparisons are known: an exact one counts as a limit, and the
        !! worst comparison decides
        type(knowledge_t) :: small
        type(evidence_t) :: good, bad
        small%rung = [rung_t(name='solution', level='exact'), rung_t(name='solver', level='principles'), &
            rung_t(name='law', level='empirical')]
        small%pair = [pair_t(name='p', first='solution', second='solver', error=[0.001, 0.001], &
            deviation=0.001), pair_t(name='q', first='law', second='solver', error=[0.1, 0.1], &
            deviation=0.3)]
        good = evidence_t(rung='solver', step='codes', deviation=0.002, error=[0.002, 0.003])
        bad = good; bad%deviation = 0.02
        small%evidence = [good]
        if (small%step_status('solver', 'limits') /= 'verified') error stop 'state of the limits'
        if (small%step_status('solver', 'models') /= 'open') error stop 'state of the models'
        if (small%step_status('law', 'limits') /= 'missing') error stop 'limit of another model'
        if (small%step_status('solver', 'codes') /= 'verified') error stop 'state of the codes'
        if (small%step_status('solver', 'measurements') /= 'missing') error stop 'no measurement'
        small%evidence = [good, bad]
        if (small%step_status('solver', 'codes') /= 'open') error stop 'success hides a failure'
        bad%error(2) = -1; small%evidence = [bad, good]
        if (small%step_status('solver', 'codes') /= 'undecided') error stop 'error not stated'
        bad%blocked = 'no data'; small%evidence = [bad]
        if (small%step_status('solver', 'codes') /= 'blocked') error stop 'blocked'
        bad%blocked = ''; bad%needed = 'a run'; small%evidence = [bad]
        if (small%step_status('solver', 'codes') /= 'missing') error stop 'planned comparison counts'
    end subroutine states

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
