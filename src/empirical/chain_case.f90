module milca_chain_case
    !! Input of a chain of relations for one device: the namelists case, given_value, choose,
    !! correlated and state_near (doc/user/quantities/index.md)
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_knowledge, only: name_length, plasma_kinds
    use milca_model_chain, only: given_t, chosen_t, correlated_t
    implicit none
    private
    public :: chain_case_t

    type :: chain_case_t
        character(256) :: title = ''
        character(16) :: configuration = ''
        character(name_length) :: plasma = '' !! kind of plasma whose usual ranges hold
        character(name_length) :: regime = '' !! of confinement, as in the published laws
        logical :: exists = .true.
        character(name_length), allocatable :: target(:), kind(:) !! kind: basis of each given value
        type(given_t), allocatable :: given(:), state(:)
        type(chosen_t), allocatable :: chosen(:)
        type(correlated_t), allocatable :: correlated(:)
        character(:), allocatable :: message !! empty on success
    contains
        procedure :: read => case_read
    end type chain_case_t

contains

    subroutine case_read(self, file)
        class(chain_case_t), intent(out) :: self
        character(*), intent(in) :: file
        character(name_length) :: targets(16), name, relation, basis, names(2), plasma, regime
        character(256) :: title, note
        character(16) :: configuration
        real(dp) :: value, lower, upper, error
        logical :: exists
        integer :: io, status
        namelist /case/ title, configuration, plasma, regime, exists, targets
        namelist /given_value/ name, value, lower, upper, error, basis
        namelist /choose/ relation, error
        namelist /correlated/ names, value
        namelist /state_near/ name, value
        self%message = ''
        allocate (self%given(0), self%kind(0), self%chosen(0), self%state(0), self%correlated(0))
        open (newunit=io, file=file, status='old', action='read', iostat=status, iomsg=note)
        if (status /= 0) then
            self%message = trim(note)
            return
        end if
        title = ''; configuration = ''; plasma = plasma_kinds(1); regime = ''; exists = .true.; targets = ''
        read (io, nml=case, iostat=status, iomsg=note)
        if (status /= 0) call fail('case: '//trim(note))
        if (.not. any(configuration == [character(16) :: 'tokamak', 'stellarator'])) &
            call fail('configuration is tokamak or stellarator')
        if (.not. any(plasma_kinds == plasma)) call fail('no kind of plasma '//trim(plasma))
        self%plasma = plasma
        self%title = title; self%configuration = configuration; self%exists = exists
        self%regime = regime
        self%target = pack(targets, targets /= '')
        if (size(self%target) < 1) call fail('no targets')
        rewind (io)
        do
            name = ''; value = 0; lower = 0; upper = 0; error = 0; basis = 'design'
            read (io, nml=given_value, iostat=status, iomsg=note)
            if (status /= 0) exit
            if (.not. any(basis == [character(name_length) :: 'design', 'measured', 'assumed'])) &
                call fail(trim(name)//': basis is design, measured or assumed')
            if (basis == 'measured' .and. .not. exists) &
                call fail(trim(name)//': nothing is measured on a device that does not exist')
            if (upper > lower .and. lower > 0) then
                ! A range holds two standard deviations of the logarithm on each side
                value = sqrt(lower*upper); error = log(upper/lower)/4
            end if
            self%given = [self%given, given_t(name, value, error, basis == 'measured')]
            self%kind = [character(name_length) :: self%kind, basis]
        end do
        if (.not. is_iostat_end(status)) call fail('given_value: '//trim(note))
        rewind (io)
        do
            relation = ''; error = 0
            read (io, nml=choose, iostat=status, iomsg=note)
            if (status /= 0) exit
            self%chosen = [self%chosen, chosen_t(relation, error)]
        end do
        if (.not. is_iostat_end(status)) call fail('choose: '//trim(note))
        rewind (io)
        do
            names = ''; value = 0
            read (io, nml=correlated, iostat=status, iomsg=note)
            if (status /= 0) exit
            if (abs(value) >= 1) call fail('correlated: value has to lie between -1 and 1')
            self%correlated = [self%correlated, correlated_t(names, value)]
        end do
        if (.not. is_iostat_end(status)) call fail('correlated: '//trim(note))
        rewind (io)
        do
            name = ''; value = 0
            read (io, nml=state_near, iostat=status, iomsg=note)
            if (status /= 0) exit
            if (value <= 0) call fail('state_near: '//trim(name)//' needs a positive value')
            self%state = [self%state, given_t(name, value, 0.0_dp, .false.)]
        end do
        if (.not. is_iostat_end(status)) call fail('state_near: '//trim(note))
        close (io)
    contains
        subroutine fail(text)
            character(*), intent(in) :: text
            if (self%message == '') self%message = text
        end subroutine fail
    end subroutine case_read
end module milca_chain_case
