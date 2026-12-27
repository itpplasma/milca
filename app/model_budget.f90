!! Error budget of a chain of models: where it rests on uncertain ground and which better model or
!! measurement gains most (docs/model-budget.md).
!!
!! Usage: model_budget INPUT [mermaid|choose]. INPUT: a namelist &budget with title and target, then one
!! &node per quantity (chains). `accuracy` is the class of the model or input that gives
!! the quantity, `typical` the scatter of its value in other experiments. A prediction combines the
!! two. `fitted` is the class of the model after a fit to the experiment at hand, `measured` that
!! of a measurement of the quantity. Only an experiment has the last two. `evidence` is the kind of
!! this measurement in knowledge/costs/evidence_cost.csv, which gives its cost.
!!
!! choose: every &option is another model for a node with its own accuracy, typical and cost. A
!! model fitted to the experiments that gave the typical value must leave typical empty, since the
!! two are then not independent. Printed are the
!! chains of models that no other chain beats in both cost and error of the target, each with the
!! measurement that would reduce this error most.
program model_budget
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use milca_model_budget, only: model_budget_t, accuracy_sigma
    use milca_next_measurement, only: price_of
    implicit none
    integer, parameter :: inputs = 8
    character(*), parameter :: classes = 'ABCDE?'
    type :: node_t
        character(24) :: name = ''
        character(64) :: label = ''
        character :: accuracy = ' ', typical = ' ', fitted = ' ', measured = ' '
        logical :: input = .false.
        character(24) :: source(inputs) = ''
        real(dp) :: power(inputs) = 0
        character(48) :: model = ''
        real(dp) :: cost = 0
        character(48) :: evidence = ''
    end type node_t
    type :: option_t
        integer :: node = 0
        character(48) :: model = ''
        character :: accuracy = ' ', typical = ' '
        real(dp) :: cost = 0
    end type option_t
    type(node_t), allocatable :: nodes(:)
    type(option_t), allocatable :: options(:)
    type(model_budget_t) :: prediction, experiment
    real(dp), allocatable :: power(:, :)
    character(1024) :: path
    character(16) :: mode
    character(128) :: title
    integer :: goal

    if (command_argument_count() < 1) call fail('usage: model_budget INPUT [mermaid|choose]')
    call get_command_argument(1, path)
    call read_chain(trim(path))
    call evaluate(nodes, .false., prediction)
    call evaluate(nodes, .true., experiment)
    mode = ''
    if (command_argument_count() > 1) call get_command_argument(2, mode)
    select case (mode)
    case ('')
        call print_table()
        call print_gains()
    case ('mermaid')
        call print_graph()
    case ('choose')
        call print_choices()
    case default
        call fail('unknown mode '//trim(mode))
    end select

contains

    subroutine fail(message)
        character(*), intent(in) :: message
        write (error_unit, '(a)') 'model_budget: '//message
        error stop 1
    end subroutine fail

    subroutine read_chain(file)
        character(*), intent(in) :: file
        character(24) :: name, target, source(inputs)
        character(64) :: label
        character(256) :: reason
        character :: accuracy, typical, fitted, measured
        logical :: input
        character(48) :: model, evidence
        real(dp) :: exponent(inputs), cost
        integer :: io, st, i, j, k
        namelist /budget/ title, target
        namelist /node/ name, label, input, accuracy, typical, fitted, measured, source, &
            exponent, model, cost, evidence
        namelist /option/ name, model, accuracy, typical, cost
        title = ''; target = ''
        open (newunit=io, file=file, status='old', action='read', iostat=st)
        if (st /= 0) call fail('cannot open '//file)
        read (io, nml=budget, iostat=st, iomsg=reason)
        if (st /= 0) call fail('namelist budget: '//trim(reason))
        allocate (nodes(0))
        do
            name = ''; label = ''; input = .false.; accuracy = ' '; typical = ' '; fitted = ' '
            measured = ' '; source = ''; exponent = 0; model = ''; cost = 0
            evidence = ''
            read (io, nml=node, iostat=st, iomsg=reason)
            if (is_iostat_end(st)) exit
            if (st /= 0) call fail('namelist node: '//trim(reason))
            if (name == '' .or. accuracy_sigma(accuracy) < 0) call fail('a node needs name and accuracy')
            if (verify(typical//fitted//measured, classes//' ') > 0) &
                call fail(trim(name)//': unknown accuracy class')
            nodes = [nodes, node_t(name, label, accuracy, typical, fitted, measured, input, source, &
                exponent, model, cost, evidence)]
        end do
        rewind (io)
        allocate (options(0))
        do
            name = ''; model = ''; accuracy = ' '; typical = ' '; cost = 0
            read (io, nml=option, iostat=st, iomsg=reason)
            if (is_iostat_end(st)) exit
            if (st /= 0) call fail('namelist option: '//trim(reason))
            if (accuracy_sigma(accuracy) < 0 .or. verify(typical, classes//' ') > 0) &
                call fail('an option needs name and accuracy')
            options = [options, option_t(position(name), model, accuracy, typical, cost)]
        end do
        close (io)
        allocate (power(size(nodes), size(nodes)), source=0.0_dp)
        do i = 1, size(nodes)
            do k = 1, inputs
                if (nodes(i)%source(k) == '') cycle
                j = position(nodes(i)%source(k))
                power(i, j) = power(i, j) + nodes(i)%power(k)
            end do
        end do
        goal = position(target)
    end subroutine read_chain

    integer function position(name)
        character(*), intent(in) :: name
        do position = 1, size(nodes)
            if (nodes(position)%name == name) return
        end do
        call fail('no node '//trim(name))
    end function position

    subroutine evaluate(chain, with_experiment, budget)
        type(node_t), intent(in) :: chain(:)
        logical, intent(in) :: with_experiment
        type(model_budget_t), intent(out) :: budget
        real(dp) :: own(size(chain))
        integer :: i
        own = [(accuracy_sigma(chain(i)%accuracy), i=1, size(chain))]
        if (with_experiment) then
            do i = 1, size(chain)
                if (chain(i)%fitted /= ' ') own(i) = accuracy_sigma(chain(i)%fitted)
            end do
        end if
        call budget%init(power, own)
        if (budget%status == 2) call fail('a feedback loop has no steady state')
        do i = 1, size(chain)
            if (chain(i)%typical /= ' ') call budget%measure(i, accuracy_sigma(chain(i)%typical))
        end do
        if (.not. with_experiment) return
        do i = 1, size(chain)
            if (chain(i)%measured /= ' ') call budget%measure(i, accuracy_sigma(chain(i)%measured))
        end do
    end subroutine evaluate

    function in_words(sigma) result(words)
        real(dp), intent(in) :: sigma
        character(:), allocatable :: words
        character(32) :: buffer
        if (sigma > 5) then
            words = 'unknown'
        else if (sigma < 0.3_dp) then
            write (buffer, '(i0, a)') max(1, nint(100*sigma)), ' %'
            words = trim(buffer)
        else
            write (buffer, '(a, f0.1)') 'factor ', exp(sigma)
            words = trim(buffer)
        end if
    end function in_words

    subroutine print_table()
        integer :: i, top, share
        real(dp), allocatable :: part(:)
        character(8) :: source
        print '(a)', trim(title), '', &
            '| Quantity | own error | prediction | with experiment | main source in a prediction |', &
            '|---|---|---|---|---|'
        do i = 1, size(nodes)
            ! Typical values follow the models
            part = [(prediction%own_part(i, :)*prediction%own)**2, &
                (prediction%measured_part(i, :)*prediction%measured)**2]
            top = maxloc(part, 1)
            source = ''
            if (top > size(nodes)) source = 'typical '
            share = nint(100*part(top)/prediction%sigma(i)**2)
            if (top > size(nodes)) top = prediction%measured_node(top - size(nodes))
            print '(a, i0, a)', '| '//trim(nodes(i)%label)//' | ' &
                //in_words(accuracy_sigma(nodes(i)%accuracy))//' | '//in_words(prediction%sigma(i)) &
                //' | '//in_words(experiment%sigma(i))//' | '//trim(source)//repeat(' ', min(1, len_trim(source))) &
                //trim(nodes(top)%label)//', ', share, ' % |'
        end do
    end subroutine print_table

    subroutine print_gains()
        ! Error of the target after one step alone: the own error one class smaller, or one measurement
        type(node_t), allocatable :: changed(:)
        type(model_budget_t) :: trial
        character(160) :: action(2*size(nodes)), swap
        character(:), allocatable :: message
        character(48) :: price
        real(dp) :: sigma(2*size(nodes)), least, cost, months
        integer :: i, j, n
        n = 0
        do i = 1, size(nodes)
            if (i /= goal .and. nodes(i)%measured /= ' ') then
                trial = prediction
                call trial%measure(i, accuracy_sigma(nodes(i)%measured))
                n = n + 1; sigma(n) = trial%sigma(goal)
                price = ''
                if (nodes(i)%evidence /= '') then
                    message = ''
                    call price_of('knowledge', nodes(i)%evidence, cost, months, message)
                    if (message /= '') call fail(message)
                    write (price, '(a, es7.1, a, f0.0, a)') ', ', cost, ' MEUR, ', months, ' months'
                end if
                action(n) = 'measure '//trim(nodes(i)%label)//' to ' &
                    //in_words(accuracy_sigma(nodes(i)%measured))//trim(price)
            end if
            j = index(classes, nodes(i)%accuracy)
            if (j < 2) cycle
            changed = nodes
            changed(i)%accuracy = classes(j - 1:j - 1)
            call evaluate(changed, .false., trial)
            n = n + 1; sigma(n) = trial%sigma(goal)
            action(n) = trim(merge('better input:', 'better model:', nodes(i)%input))//' '//trim(nodes(i)%label) &
                //' to '//in_words(accuracy_sigma(changed(i)%accuracy))
        end do
        print '(a)', '', 'Largest gains for '//trim(nodes(goal)%label)//', from ' &
            //in_words(prediction%sigma(goal)), '', '| One step alone | error after it |', '|---|---|'
        do i = 1, min(n, 6)
            j = i - 1 + minloc(sigma(i:n), 1)
            least = sigma(j); sigma(j) = sigma(i); sigma(i) = least
            swap = action(j); action(j) = action(i); action(i) = swap
            if (sigma(i) > 0.95_dp*prediction%sigma(goal)) exit
            print '(a)', '| '//trim(action(i))//' | '//in_words(sigma(i))//' |'
        end do
    end subroutine print_gains

    subroutine print_choices()
        ! All combinations of the models, sorted by cost
        integer, parameter :: most = 200000
        type(node_t), allocatable :: chain(:)
        type(model_budget_t) :: budget, trial
        integer, allocatable :: choice(:, :), numbers(:), order(:)
        real(dp), allocatable :: cost(:), sigma(:)
        character(:), allocatable :: models, label
        real(dp) :: best, reached
        integer :: n, c, i, k, total, digits, helper
        n = size(nodes)
        numbers = [(1 + count_options(i), i=1, n)]
        if (product(real(numbers, dp)) > most) call fail('too many combinations of models')
        total = product(numbers)
        allocate (choice(n, total), cost(total), sigma(total))
        do c = 1, total
            digits = c - 1
            do i = 1, n
                choice(i, c) = mod(digits, numbers(i)); digits = digits/numbers(i)
            end do
            chain = chosen(choice(:, c))
            call evaluate(chain, .false., budget)
            cost(c) = sum(chain%cost); sigma(c) = budget%sigma(goal)
        end do
        print '(a)', '', 'Best chains of models for '//trim(nodes(goal)%label), '', &
            '| Cost | Models | error | best measurement | error with it |', '|---|---|---|---|---|'
        order = [(c, c=1, total)]
        best = huge(best)
        do k = 1, total
            c = k - 1 + minloc(cost(order(k:)) + 1e-9_dp*(1 + maxval(cost))*sigma(order(k:)), 1)
            helper = order(c); order(c) = order(k); order(k) = helper
            c = order(k)
            if (.not. sigma(c) < 0.95_dp*best) cycle
            best = sigma(c)
            chain = chosen(choice(:, c)); models = '-'
            call evaluate(chain, .false., budget)
            label = 'none'; reached = best
            do i = 1, n
                if (chain(i)%model /= '' .and. models /= '-') models = models//', '//trim(chain(i)%model)
                if (chain(i)%model /= '' .and. models == '-') models = trim(chain(i)%model)
                if (i == goal .or. chain(i)%measured == ' ') cycle
                trial = budget
                call trial%measure(i, accuracy_sigma(chain(i)%measured))
                if (trial%sigma(goal) >= reached) cycle
                reached = trial%sigma(goal); label = trim(chain(i)%label)
            end do
            print '(a, es7.0, a)', '| ', cost(c), ' | '//models//' | '//in_words(best) &
                //' | '//label//' | '//in_words(reached)//' |'
        end do
    end subroutine print_choices

    pure integer function count_options(i)
        integer, intent(in) :: i
        count_options = count(options%node == i)
    end function count_options

    function chosen(choice) result(chain)
        ! The nodes with option choice(i) of node i, 0 for the model in its own entry
        integer, intent(in) :: choice(:)
        type(node_t), allocatable :: chain(:)
        integer :: i, k, seen
        chain = nodes
        do i = 1, size(nodes)
            seen = 0
            do k = 1, size(options)
                if (options(k)%node /= i) cycle
                seen = seen + 1
                if (seen /= choice(i)) cycle
                chain(i)%model = options(k)%model; chain(i)%typical = options(k)%typical
                chain(i)%accuracy = options(k)%accuracy; chain(i)%cost = options(k)%cost
            end do
        end do
    end function chosen

    subroutine print_graph()
        integer :: i, k
        character(8) :: number
        print '(a)', '```mermaid', 'flowchart LR', &
            '    classDef firm fill:#cfe8d5,stroke:#2e7d4f,color:#111111', &
            '    classDef fair fill:#fbeec2,stroke:#a67c00,color:#111111', &
            '    classDef sand fill:#f6cfc4,stroke:#b5452c,color:#111111'
        do i = 1, size(nodes)
            print '(a)', '    '//trim(nodes(i)%name)//'["'//trim(nodes(i)%label)//'<br/>own ' &
                //in_words(accuracy_sigma(nodes(i)%accuracy))//', total '//in_words(prediction%sigma(i)) &
                //'"]:::'//ground(prediction%sigma(i))
        end do
        do i = 1, size(nodes)
            do k = 1, inputs
                if (nodes(i)%source(k) == '') cycle
                write (number, '(f8.2)') nodes(i)%power(k)
                print '(a)', '    '//trim(nodes(i)%source(k))//' -->|"'//trim(adjustl(number)) &
                    //'"| '//trim(nodes(i)%name)
            end do
        end do
        print '(a)', '```'
    end subroutine print_graph

    character(4) function ground(sigma)
        ! Limits between the classes B and C, and C and D, at their geometric means
        real(dp), intent(in) :: sigma
        ground = 'sand'
        if (sigma < sqrt(accuracy_sigma('C')*accuracy_sigma('D'))) ground = 'fair'
        if (sigma < sqrt(accuracy_sigma('B')*accuracy_sigma('C'))) ground = 'firm'
    end function ground
end program model_budget
