program plasma_chain
    !! Expected values and errors of a chain of models for one device (doc/user/quantities/index.md):
    !!   plasma_chain CASE.nml [KNOWLEDGE_DIRECTORY]
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64, error_unit
    use milca_knowledge, only: knowledge_t, topics
    use milca_model_budget, only: accuracy_sigma, model_budget_t
    use milca_model_chain, only: model_chain_t, given_t, NODE_GIVEN, NODE_RELATION, NODE_USUAL
    implicit none
    integer, parameter :: samples = 20000
    type(knowledge_t) :: tables
    type(model_chain_t) :: chain
    type(model_budget_t) :: budget
    type(given_t), allocatable :: given(:), state(:)
    character(32), allocatable :: target(:), chosen(:), kind(:)
    character(256) :: file, directory, title
    character(16) :: configuration
    logical :: exists

    if (command_argument_count() < 1) &
        call fail('usage: plasma_chain CASE.nml [KNOWLEDGE_DIRECTORY]')
    call get_command_argument(1, file)
    directory = 'knowledge'
    if (command_argument_count() > 1) call get_command_argument(2, directory)
    call read_case(trim(file))
    call tables%read(trim(directory), topics)
    if (tables%message /= '') call fail(tables%message)
    call chain%init(tables, configuration, target, given, chosen)
    if (chain%message /= '') call fail(chain%message)
    call chain%sample(samples, 1_int64, start_values())
    if (chain%message /= '') call fail(chain%message)
    call chain%budget(budget)
    call print_values()
    call print_warnings()
    call print_sources()
    call print_graph()

contains

    subroutine fail(message)
        character(*), intent(in) :: message
        write (error_unit, '(a)') 'plasma_chain: '//message
        error stop 1
    end subroutine fail

    subroutine read_case(file)
        character(*), intent(in) :: file
        character(32) :: targets(16), name, relation, basis
        character(256) :: note
        real(dp) :: value, lower, upper, error
        integer :: io, status
        namelist /case/ title, configuration, exists, targets
        namelist /given_value/ name, value, lower, upper, error, basis
        namelist /choose/ relation
        namelist /state_near/ name, value
        open (newunit=io, file=file, status='old', action='read', iostat=status, iomsg=note)
        if (status /= 0) call fail(trim(note))
        title = ''; configuration = ''; exists = .true.; targets = ''
        read (io, nml=case, iostat=status, iomsg=note)
        if (status /= 0) call fail('case: '//trim(note))
        if (.not. any(configuration == [character(16) :: 'tokamak', 'stellarator'])) &
            call fail('configuration is tokamak or stellarator')
        target = pack(targets, targets /= '')
        if (size(target) < 1) call fail('no targets')
        allocate (given(0), kind(0), chosen(0))
        rewind (io)
        do
            name = ''; value = 0; lower = 0; upper = 0; error = 0; basis = 'design'
            read (io, nml=given_value, iostat=status, iomsg=note)
            if (status /= 0) exit
            if (.not. any(basis == [character(32) :: 'design', 'measured', 'assumed'])) &
                call fail(trim(name)//': basis is design, measured or assumed')
            if (basis == 'measured' .and. .not. exists) &
                call fail(trim(name)//': nothing is measured on a device that does not exist')
            if (upper > lower .and. lower > 0) then
                ! A range holds two standard deviations of the logarithm on each side
                value = sqrt(lower*upper); error = log(upper/lower)/4
            end if
            given = [given, given_t(name, value, error, basis == 'measured')]
            kind = [kind, basis]
        end do
        if (.not. is_iostat_end(status)) call fail('given_value: '//trim(note))
        rewind (io)
        do
            relation = ''
            read (io, nml=choose, iostat=status, iomsg=note)
            if (status /= 0) exit
            chosen = [chosen, relation]
        end do
        if (.not. is_iostat_end(status)) call fail('choose: '//trim(note))
        allocate (state(0))
        rewind (io)
        do
            name = ''; value = 0
            read (io, nml=state_near, iostat=status, iomsg=note)
            if (status /= 0) exit
            if (value <= 0) call fail('state_near: '//trim(name)//' needs a positive value')
            state = [state, given_t(name, value, 0.0_dp, .false.)]
        end do
        if (.not. is_iostat_end(status)) call fail('state_near: '//trim(note))
        close (io)
    end subroutine read_case

    function start_values() result(start)
        ! Per node of the chain the value of the wanted steady state, 0 where the case names none
        real(dp) :: start(size(chain%node))
        integer :: i, at
        start = 0
        do i = 1, size(state)
            at = chain%position(tables%find(trim(state(i)%name)))
            if (at == 0) call fail('state_near: '//trim(state(i)%name)//' is not in this chain')
            start(at) = state(i)%value
        end do
    end function start_values

    function number(x) result(text)
        real(dp), intent(in) :: x
        character(:), allocatable :: text
        character(24) :: buffer
        if (x >= 0.01_dp .and. x < 9999.5_dp) then
            write (buffer, '(f0.4)') x
            if (x >= 1) write (buffer, '(f0.2)') x
            if (x >= 10) write (buffer, '(f0.1)') x
            if (x >= 100) write (buffer, '(i0)') nint(x)
            if (buffer(1:1) == '.') buffer = '0'//buffer
        else
            write (buffer, '(es9.2)') x
        end if
        text = trim(adjustl(buffer))
    end function number

    function in_words(sigma) result(words)
        real(dp), intent(in) :: sigma
        character(:), allocatable :: words
        character(32) :: buffer
        if (sigma < 0.005_dp) then
            words = 'exact'
        else if (sigma < 0.3_dp) then
            write (buffer, '(i0, a)') nint(100*sigma), ' %'
            words = trim(buffer)
        else
            write (buffer, '(a, f0.1)') 'factor ', exp(sigma)
            words = trim(buffer)
        end if
    end function in_words

    function label(i) result(text)
        integer, intent(in) :: i
        character(:), allocatable :: text
        text = trim(tables%quantity(chain%node(i)%quantity)%label)
    end function label

    function origin(i) result(text)
        integer, intent(in) :: i
        character(:), allocatable :: text
        integer :: g
        select case (chain%node(i)%kind)
        case (NODE_RELATION)
            associate (r => tables%relation(chain%node(i)%relation))
                text = trim(r%label)//' | '//trim(r%evidence)
            end associate
        case (NODE_USUAL)
            text = 'usual range of present and planned devices | assumed'
        case default
            g = findloc(given%name, tables%quantity(chain%node(i)%quantity)%name, 1)
            text = 'constant of nature | definition'
            if (g > 0) text = 'input | '//trim(kind(g))
        end select
    end function origin

    logical function constant(i)
        integer, intent(in) :: i
        constant = tables%quantity(chain%node(i)%quantity)%constant > 0
    end function constant

    subroutine print_values()
        integer :: i
        character(:), allocatable :: unit
        print '(a)', '# '//trim(title), '', &
            '| Quantity | Value | 68 % band | Unit | From | Evidence | Error of this step |', &
            '|---|---|---|---|---|---|---|'
        do i = 1, size(chain%node)
            if (constant(i)) cycle
            associate (n => chain%node(i))
                unit = trim(tables%quantity(n%quantity)%unit)
                if (unit == '1') unit = '-'
                print '(a)', '| '//trim(merge('**', '  ', i <= size(target)))//label(i) &
                    //trim(merge('**', '  ', i <= size(target)))//' | '//number(n%middle)//' | ' &
                    //number(n%low)//' to '//number(n%high)//' | '//unit//' | '//origin(i)//' | ' &
                    //in_words(n%sigma)//' |'
            end associate
        end do
    end subroutine print_values

    subroutine print_warnings()
        integer :: i, k
        real(dp) :: range(2)
        print '(a)', '', '## Weak points', ''
        do i = 1, size(chain%node)
            associate (n => chain%node(i))
                if (n%kind == NODE_USUAL) print '(a)', '- '//label(i) &
                    //': no relation or input, only the usual range.'
                if (n%kind /= NODE_RELATION) cycle
                associate (q => tables%quantity(n%quantity))
                    range = q%tokamak
                    if (configuration == 'stellarator') range = q%stellarator
                    if (range(2) > range(1) .and. (n%middle < range(1) .or. n%middle > range(2))) &
                        print '(a)', '- '//label(i)//': outside of the range '//number(range(1)) &
                            //' to '//number(range(2))//' of present and planned devices.'
                end associate
                associate (r => tables%relation(n%relation))
                    if (n%excess > 0) print '(a)', '- '//trim(r%label) &
                        //': used '//number(n%excess)//' half widths outside of its tested range, error enlarged.'
                    if (n%unknown) print '(a)', '- '//trim(r%label) &
                        //': error unknown, a factor of 10 assumed.'
                    if (r%link == 'correlation') print '(a)', '- '//trim(r%label) &
                        //': a correlation. It need not hold when a design changes one input alone.'
                    if (r%contradiction /= '') print '(a)', '- '//trim(r%label) &
                        //': disagreement, '//trim(r%contradiction)//'.'
                    do k = 1, size(tables%adjustment)
                        if (.not. any(tables%adjustment(k)%quantity == r%source) .and. &
                            tables%adjustment(k)%quantity /= r%target) cycle
                        if (tables%adjustment(k)%model /= r%model) cycle
                        if (tables%adjustment(k)%sensitivity == 'none') cycle
                        print '(a)', '- '//trim(r%label)//': simulations adjust ' &
                            //trim(tables%adjustment(k)%quantity)//', ' &
                            //trim(tables%adjustment(k)%text)//'.'
                    end do
                end associate
            end associate
        end do
        if (chain%unsolved > 0) print '(a)', '- In '//number(100*chain%unsolved) &
            //' % of the samples no steady state with positive values exists, mostly because of the ' &
            //trim(tables%quantity(chain%node(maxloc(chain%reversed, 1))%quantity)%label) &
            //'. The bands hold for the others.'
        if (chain%several > 0) print '(a)', '- In '//number(100*chain%several) &
            //' % of the samples other start values lead to another steady state, such as a cold and a ' &
            //'burning plasma. The values belong to the one next to the medians.'
        if (size(chain%measured) > 0) print '(a, i0, a, i0, a)', '- ', nint(chain%effective), &
            ' of ', samples, ' samples carry the result after the measurements.'
    end subroutine print_warnings

    subroutine print_sources()
        !! Shares of the variance of each target, and what to do about the largest ones
        real(dp), allocatable :: part(:)
        integer :: i, k, at, n
        character(:), allocatable :: action
        n = size(chain%node)
        if (budget%status /= 0) return
        print '(a)', '', '## Where the error comes from', '', &
            '| Result | Source of error | Share | What reduces it |', '|---|---|---|---|'
        do i = 1, size(target)
            part = (budget%own_part(i, :)*budget%own)**2
            do k = 1, min(4, n)
                at = maxloc(part, 1)
                if (part(at) < 0.05_dp*budget%sigma(i)**2) exit
                action = advice(at)
                print '(a, i0, a)', '| '//label(i)//' | '//label(at)//' | ', &
                    nint(100*part(at)/budget%sigma(i)**2), ' % | '//action//' |'
                part(at) = 0
            end do
        end do
    end subroutine print_sources

    function advice(i) result(text)
        integer, intent(in) :: i
        character(:), allocatable :: text
        associate (q => tables%quantity(chain%node(i)%quantity))
            text = 'a relation for it'
            if (chain%node(i)%kind == NODE_GIVEN) text = 'a tighter input'
            if (chain%node(i)%kind == NODE_RELATION) then
                text = trim(tables%relation(chain%node(i)%relation)%limit)
                if (.not. exists) text = text//'. Test on existing devices at similar conditions'
            end if
            if (exists .and. q%measured /= ' ') text = text//'. Measurement to ' &
                //in_words(accuracy_sigma(q%measured))//': '//trim(q%how)
        end associate
    end function advice

    subroutine print_graph()
        integer :: i, k, j
        real(dp) :: sigma
        character(8) :: ground, power
        print '(a)', '', '## Chain', '', '```mermaid', 'flowchart LR', &
            '    classDef firm fill:#cfe8d5,stroke:#2e7d4f,color:#111111', &
            '    classDef fair fill:#fbeec2,stroke:#a67c00,color:#111111', &
            '    classDef sand fill:#f6cfc4,stroke:#b5452c,color:#111111'
        do i = 1, size(chain%node)
            if (constant(i)) cycle
            sigma = log(chain%node(i)%high/chain%node(i)%low)/2
            ground = 'sand'
            ! Limits between the classes B and C, and C and D, at their geometric means
            if (sigma < sqrt(accuracy_sigma('C')*accuracy_sigma('D'))) ground = 'fair'
            if (sigma < sqrt(accuracy_sigma('B')*accuracy_sigma('C'))) ground = 'firm'
            print '(a)', '    '//trim(tables%quantity(chain%node(i)%quantity)%name)//'["' &
                //label(i)//'<br/>'//number(chain%node(i)%middle)//', '//in_words(sigma)//'"]:::' &
                //trim(ground)
        end do
        do i = 1, size(chain%node)
            do k = 1, size(chain%node(i)%source)
                j = chain%node(i)%source(k)
                if (j == 0) cycle
                if (constant(j)) cycle
                write (power, '(f6.2)') chain%power(i, j)
                print '(a)', '    '//trim(tables%quantity(chain%node(j)%quantity)%name)//' -->|"' &
                    //trim(adjustl(power))//'"| ' &
                    //trim(tables%quantity(chain%node(i)%quantity)%name)
            end do
        end do
        print '(a)', '```'
    end subroutine print_graph
end program plasma_chain
