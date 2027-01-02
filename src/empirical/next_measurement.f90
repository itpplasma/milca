module milca_next_measurement
    !! Which measurement narrows a prediction most, and at which cost (docs/next-measurement.md).
    !! In a linear chain with Gaussian errors milca_model_budget gives the answer in closed form.
    !! Here the prediction is any function of the errors, known at samples of them.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_chain_case, only: chain_case_t
    use milca_knowledge, only: knowledge_t, name_length
    use milca_model_budget, only: model_budget_t
    use milca_model_chain, only: model_chain_t, NODE_GIVEN
    implicit none
    private
    public :: candidate_t, candidates_read, price_of, learned

    type :: candidate_t
        character(64) :: label = ''
        character(name_length) :: quantity = ''
        character(256) :: device = '' !! case of the device where it is measured, '' for the own one
        character(48) :: evidence = '' !! kind of knowledge/costs/evidence_cost.csv
        real(dp) :: error = 0 !! standard deviation of the measured logarithm
        real(dp) :: common = 1
            !! Share of the variance of a law or assumed value that both devices have in common
        real(dp) :: cost = 0, months = 0 !! million euro, from the kind of evidence if 0
    end type candidate_t

contains

    subroutine candidates_read(file, knowledge, candidate, message)
        !! Namelists candidate of a case. message is empty on success
        character(*), intent(in) :: file, knowledge
        type(candidate_t), allocatable, intent(out) :: candidate(:)
        character(:), allocatable, intent(out) :: message
        character(64) :: label
        character(name_length) :: quantity
        character(256) :: device, note
        character(48) :: evidence
        real(dp) :: error, common, cost, months
        integer :: io, status
        namelist /candidate_measurement/ label, quantity, device, evidence, error, common, &
            cost, months
        message = ''; allocate (candidate(0))
        open (newunit=io, file=file, status='old', action='read', iostat=status, iomsg=note)
        if (status /= 0) then
            message = trim(note)
            return
        end if
        do
            label = ''; quantity = ''; device = ''; evidence = ''; error = 0; common = 1
            cost = 0; months = 0
            read (io, nml=candidate_measurement, iostat=status, iomsg=note)
            if (status /= 0) exit
            if (error <= 0 .or. common <= 0 .or. common > 1) &
                message = trim(label)//': error has to be positive, common between 0 and 1'
            if (device /= '') device = file(:index(file, '/', back=.true.))//device
            candidate = [candidate, candidate_t(label, quantity, device, evidence, error, common, &
                cost, months)]
            associate (c => candidate(size(candidate)))
                if (c%cost <= 0 .and. message == '') &
                    call price_of(knowledge, evidence, c%cost, c%months, message)
            end associate
        end do
        if (.not. is_iostat_end(status)) message = 'candidate_measurement: '//trim(note)
        close (io)
    end subroutine candidates_read

    subroutine price_of(knowledge, evidence, cost, months, message)
        !! Middle values of the cost model without AI: money and work [million euro], duration
        character(*), intent(in) :: knowledge, evidence
        real(dp), intent(out) :: cost, months
        character(:), allocatable, intent(inout) :: message
        character(128) :: field(12)
        real(dp) :: days, money, day
        logical :: found
        cost = 0; months = 0
        call row('prices.csv', 'person day', field, found)
        if (found) read (field(3), *) day
        if (found) call row('evidence_cost.csv', evidence, field, found)
        if (.not. found) then
            message = 'no kind of evidence '//trim(evidence)//' in knowledge/costs'
            return
        end if
        read (field(4), *) days; read (field(7), *) money; read (field(10), *) months
        cost = (days*day + money)/1.0e6_dp
    contains
        subroutine row(table, key, field, found)
            character(*), intent(in) :: table, key
            character(*), intent(out) :: field(:)
            logical, intent(out) :: found
            character(2048) :: line
            integer :: io, status, k, comma
            found = .false.; field = ''
            open (newunit=io, file=knowledge//'/costs/'//table, status='old', action='read', &
                iostat=status)
            if (status /= 0) return
            do while (.not. found)
                read (io, '(a)', iostat=status) line
                if (status /= 0) exit
                found = index(line, trim(key)//',') == 1
            end do
            close (io)
            do k = 1, size(field)
                comma = index(line, ',')
                if (comma == 0) exit
                field(k) = line(:comma - 1); line = line(comma + 1:)
            end do
        end subroutine row
    end subroutine price_of

    subroutine learned(tables, candidate, chain, errors, m, sigma, message)
        !! Measured logarithm m at the samples errors of the own chain and its error sigma. In
        !! another device only laws and assumed values with the same name carry over, with the
        !! common part of their variance. The rest and the inputs of that device add to sigma.
        type(knowledge_t), intent(in) :: tables
        type(candidate_t), intent(in) :: candidate
        type(model_chain_t), intent(in) :: chain
        real(dp), intent(in) :: errors(:, :) !! node of the chain, sample
        real(dp), intent(out) :: m(:), sigma
        character(:), allocatable, intent(out) :: message
        type(chain_case_t) :: case
        type(model_chain_t) :: other
        type(model_budget_t) :: budget
        real(dp), allocatable :: middle(:)
        real(dp) :: part
        integer :: at, i, j
        m = 0; sigma = candidate%error; message = ''
        call case%read(trim(candidate%device))
        if (case%message == '') then
            call other%init(tables, case%configuration, [candidate%quantity], case%given, &
                case%chosen)
            case%message = other%message
        end if
        if (case%message == '') then
            call other%settle(middle); case%message = other%message
        end if
        if (case%message /= '') then
            message = trim(candidate%device)//': '//case%message
            return
        end if
        call other%budget(budget)
        do i = 1, size(other%node)
            part = budget%own_part(1, i)*other%node(i)%sigma
            if (.not. abs(part) > 0) cycle
            at = 0
            do j = 1, size(chain%node)
                if (chain%node(j)%quantity /= other%node(i)%quantity) cycle
                if (chain%node(j)%kind /= other%node(i)%kind) cycle
                if (chain%node(j)%relation /= other%node(i)%relation) cycle
                if (chain%node(j)%sigma > 0) at = j
            end do
            if (other%node(i)%kind == NODE_GIVEN) then
                j = findloc(case%given%name, tables%quantity(other%node(i)%quantity)%name, 1)
                if (j == 0) at = 0
                if (j > 0) then
                    if (case%kind(j) /= 'assumed') at = 0
                end if
            end if
            if (at == 0) then
                sigma = hypot(sigma, part)
            else
                m = m + sqrt(candidate%common)*part*errors(at, :)/chain%node(at)%sigma
                sigma = hypot(sigma, sqrt(1 - candidate%common)*part)
            end if
        end do
        if (.not. maxval(abs(m)) > 0) &
            message = trim(candidate%label)//' shares no law with this device'
    end subroutine learned
end module milca_next_measurement
