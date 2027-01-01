module milca_knowledge
    !! Tables of physical quantities and of the relations between them (knowledge/FORMAT.md).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: quantity_t, relation_t, claim_t, model_t, adjustment_t, knowledge_t, reference_t, &
        rung_t, pair_t, evidence_t, plasma_t, law_t, printed_t, factor_t, unit_of

    integer, parameter, public :: name_length = 32, max_sources = 16, max_ranges = 8, &
        max_parts = 4
    integer, parameter :: text_length = 1024
    !> Files of the tables in knowledge/
    character(name_length), parameter, public :: topics(*) = [character(name_length) :: 'core', &
        'mhd', 'neoclassical', 'transport', 'edge', 'sources', 'verification', 'evidence', 'plasmas']
    !> Kinds of plasma with usual ranges of their own. The first one is that of the quantities
    character(name_length), parameter, public :: plasma_kinds(*) = [character(name_length) :: &
        'large', 'small', 'startup']
    !> Fields of physics of the implemented models and their rungs from first principles down
    character(name_length), parameter, public :: fields(*) = [character(name_length) :: &
        'equilibrium', 'stability', 'islands', 'neoclassical', 'turbulence', 'waves', 'fast', &
        'edge', 'burn', 'disruption', 'engineering', 'foundation'], &
        levels(*) = [character(name_length) :: 'exact', 'principles', 'reduced', 'empirical']
    !> Links of the prediction of a discharge and the kinds of evidence that each of their models needs
    character(name_length), parameter, public :: chain_links(*) = [character(name_length) :: &
        'beam', 'wave', 'fuelling', 'fusion', 'transport', 'turbulence', 'current', &
        'equilibrium', 'stability', 'edge', 'scaling'], &
        steps(*) = [character(name_length) :: 'limits', 'models', 'codes', 'measurements']
    integer, parameter :: STEP_LIMITS = 1, STEP_MODELS = 2

    type :: quantity_t
        character(name_length) :: name = ''
        character(text_length) :: label = '', symbol = '', unit = '', how = ''
        character :: measured = ' '
        real(dp) :: tokamak(2) = 0, stellarator(2) = 0
        real(dp) :: constant = 0 !! value of a constant of nature, else 0
        real(dp) :: scale = 1, dimension(4) = 0 !! unit in SI, powers of m, kg, s, A
        character(name_length) :: topic = '' !! file that defines it
    end type quantity_t

    type :: relation_t
        character(name_length) :: name = '', target = '', kind = '', source(max_sources) = '', &
            link = '', evidence = '', configuration = '', range_of(max_ranges) = '', model = '', &
            shared = '', derivation = '', topic = ''
        character(text_length) :: label = '', formula = '', valid = '', milca = '', codes = '', &
            limit = '', contradiction = ''
        character :: accuracy = ' '
        real(dp) :: exponent(max_sources) = 0, coefficient = 0
        real(dp) :: sigma = 0 !! Measured standard deviation of the logarithm, replaces the class
        real(dp) :: curvature = 0, about = 0 !! factor exp(curvature ln(source/about)^2), one source
        !> Kind `bump`: 1 + height*exp(-((u - centre)/width)**order), u the power law of the sources
        real(dp) :: height = 0, centre = 0, width = 0
        integer :: order = 1
        real(dp) :: range_lo(max_ranges) = 0, range_hi(max_ranges) = 0
        logical :: dimensional = .false., default = .false.
    end type relation_t

    type :: claim_t
        character(name_length) :: supports = '', stance = '', kind = '', design = '', errors = '', &
            test = ''
        character(text_length) :: reference = '', devices = '', text = ''
        character :: read = ' '
        integer :: points = 0
        logical :: independent = .false.
        real(dp) :: deviation = 0
    end type claim_t

    type :: model_t
        character(name_length) :: name = ''
        character(text_length) :: label = '', topic = '', limit = '', argument = '', &
            contradiction = '', next = ''
    end type model_t

    type :: adjustment_t
        character(name_length) :: name = '', model = '', quantity = '', reason = '', &
            sensitivity = ''
        character(text_length) :: text = '', consequence = ''
        real(dp) :: factor(2) = 0, exponent = 0
    end type adjustment_t

    type :: reference_t
        character(text_length) :: doi = '', short = '', title = ''
    end type reference_t

    !> A model as implemented here
    type :: rung_t
        character(name_length) :: name = '', field = '', level = '', configuration = '', &
            chain = '' !! link of the prediction of a discharge, blank outside of it
        character(text_length) :: label = '', confidence(max_ranges) = '', milca = '', gap = ''
    end type rung_t

    !> Two implemented models in their common range. Differences and errors are relative
    type :: pair_t
        character(name_length) :: name = '', first = '', second = '', kind = '', &
            configuration = '', parameter(max_ranges) = ''
        character(text_length) :: test(max_ranges) = '', quantity = '', term = ''
        character(text_length) :: cause = '', shared = ''
        real(dp) :: range_lo(max_ranges) = 0, range_hi(max_ranges) = 0
        real(dp) :: neglected = 0 !! size of the neglected term
        real(dp) :: error(2) = 0 !! numerical errors of both models
        real(dp) :: deviation = -1 !! largest one found in the range
    contains
        procedure :: allowed => pair_allowed
        procedure :: status => pair_status
    end type pair_t

    !> Comparison of a model with a limit, another code or a measurement. Two models of ours are a pair
    type :: evidence_t
        character(name_length) :: rung = '', step = ''
        character(text_length) :: against = '', quantity = '', cause = '', shared = '', link = '', &
            blocked = '', needed = '', test(max_ranges) = ''
        real(dp) :: deviation = -1 !! largest one found, relative
        real(dp) :: error(2) = -1 !! of the model and of the reference, negative if not stated
    contains
        procedure :: status => evidence_status
    end type evidence_t

    !> Published values of one device in one kind of plasma
    type :: plasma_t
        character(name_length) :: kind = '', configuration = '', quantity(max_sources) = ''
        character(text_length) :: device = '', reference = '', text = ''
        character :: read = ' '
        real(dp) :: low(max_sources) = 0, high(max_sources) = 0
    end type plasma_t

    !> What a published law of confinement means by its variables, and the data behind it
    type :: law_t
        character(name_length) :: relation = '', regime = '', density = '', energy = '', &
            elongation = ''
        character(text_length) :: data = '', power = '', overlap = ''
        integer :: year = 0
        real(dp) :: published = 0 !! coefficient as printed, in MA, T, MW, m, s and density_unit
        real(dp) :: density_unit = 0
        real(dp) :: last_digit = 0 !! of the printed coefficient
        real(dp) :: step = 0 !! last digit of the printed exponents
    end type law_t

    !> Value that a publication prints for a law, or a point read from one of its figures
    type :: printed_t
        character(name_length) :: relation = '', part(max_parts) = '', source(max_sources) = ''
        character(text_length) :: reference = '', place = ''
        real(dp) :: value(max_sources) = 0, result = 0
        real(dp) :: last_digit = 0 !! of the printed result
        real(dp) :: reading = 0 !! relative error of inputs or of the reading from a figure
    end type printed_t

    !> Measured confinement of one magnetic configuration over one law. No law contains it
    type :: factor_t
        character(name_length) :: configuration = '', law = ''
        character(text_length) :: reference = '', place = ''
        character :: read = ' '
        real(dp) :: value = 0, error = 0
    end type factor_t

    type :: knowledge_t
        type(quantity_t), allocatable :: quantity(:)
        type(relation_t), allocatable :: relation(:)
        type(claim_t), allocatable :: claim(:)
        type(model_t), allocatable :: model(:)
        type(adjustment_t), allocatable :: adjustment(:)
        type(reference_t), allocatable :: reference(:)
        type(rung_t), allocatable :: rung(:)
        type(pair_t), allocatable :: pair(:)
        type(evidence_t), allocatable :: evidence(:)
        type(plasma_t), allocatable :: plasma(:)
        type(law_t), allocatable :: law(:)
        type(printed_t), allocatable :: printed(:)
        type(factor_t), allocatable :: factors(:)
        character(:), allocatable :: message !! first defect found, empty if there is none
    contains
        procedure :: read => knowledge_read
        procedure :: check => knowledge_check
        procedure :: check_pairs => knowledge_check_pairs
        procedure :: step_status => knowledge_step_status
        procedure :: plasma_range => knowledge_plasma_range
        procedure :: use_plasma => knowledge_use_plasma
        procedure :: find => find_quantity
        procedure :: factor => si_factor
        procedure :: law_of => find_law
    end type knowledge_t

contains

    subroutine knowledge_read(self, directory, topics)
        !! Reads directory/TOPIC.nml for all topics and checks them, message is empty on success
        class(knowledge_t), intent(out) :: self
        character(*), intent(in) :: directory, topics(:)
        integer :: k
        allocate (self%quantity(0), self%relation(0), self%claim(0), self%model(0), &
            self%adjustment(0), self%reference(0), self%rung(0), self%pair(0), self%evidence(0), &
            self%plasma(0), self%law(0), self%printed(0), self%factors(0))
        self%message = ''
        do k = 1, size(topics)
            call read_topic(self, directory//'/'//trim(topics(k))//'.nml', topics(k))
            if (self%message /= '') return
        end do
        call self%check()
    end subroutine knowledge_read

    subroutine read_topic(self, file, topic)
        class(knowledge_t), intent(inout) :: self
        character(*), intent(in) :: file, topic
        character(256) :: note
        integer :: io, status
        open (newunit=io, file=file, status='old', action='read', iostat=status, iomsg=note)
        if (status /= 0) then
            self%message = file//': '//trim(note)
            return
        end if
        call read_quantities(self%quantity, io, topic, status, note)
        if (is_iostat_end(status)) call read_relations(self%relation, io, topic, status, note)
        if (is_iostat_end(status)) call read_claims(self%claim, io, status, note)
        if (is_iostat_end(status)) call read_models(self%model, io, status, note)
        if (is_iostat_end(status)) call read_adjustments(self%adjustment, io, status, note)
        if (is_iostat_end(status)) call read_references(self%reference, io, status, note)
        if (is_iostat_end(status)) call read_rungs(self%rung, io, status, note)
        if (is_iostat_end(status)) call read_pairs(self%pair, io, status, note)
        if (is_iostat_end(status)) call read_evidence(self%evidence, io, status, note)
        if (is_iostat_end(status)) call read_plasmas(self%plasma, io, status, note)
        if (is_iostat_end(status)) call read_laws(self%law, io, status, note)
        if (is_iostat_end(status)) call read_printed(self%printed, io, status, note)
        if (is_iostat_end(status)) call read_factors(self%factors, io, status, note)
        if (.not. is_iostat_end(status)) self%message = file//': '//trim(note)
        close (io)
    end subroutine read_topic

    subroutine read_quantities(table, io, topic, status, note)
        type(quantity_t), allocatable, intent(inout) :: table(:)
        integer, intent(in) :: io
        character(*), intent(in) :: topic
        integer, intent(out) :: status
        character(*), intent(inout) :: note
        character(name_length) :: name
        character(text_length) :: label, symbol, unit, how
        character :: measured
        real(dp) :: tokamak(2), stellarator(2), constant
        namelist /quantity/ name, label, symbol, unit, how, measured, tokamak, stellarator, &
            constant
        rewind (io)
        do
            name = ''; label = ''; symbol = ''; unit = ''; how = ''; measured = ' '
            tokamak = 0; stellarator = 0; constant = 0
            read (io, nml=quantity, iostat=status, iomsg=note)
            if (status /= 0) return
            table = [table, quantity_t(name=name, label=label, symbol=symbol, unit=unit, &
                how=how, measured=measured, tokamak=tokamak, stellarator=stellarator, &
                constant=constant, topic=topic)]
        end do
    end subroutine read_quantities

    subroutine read_relations(table, io, topic, status, note)
        type(relation_t), allocatable, intent(inout) :: table(:)
        integer, intent(in) :: io
        character(*), intent(in) :: topic
        integer, intent(out) :: status
        character(*), intent(inout) :: note
        character(name_length) :: name, target, kind, source(max_sources), link, evidence, &
            configuration, range_of(max_ranges), model, shared, derivation
        character(text_length) :: label, formula, valid, milca, codes, limit, contradiction
        character :: accuracy
        real(dp) :: exponent(max_sources), coefficient, range_lo(max_ranges), &
            range_hi(max_ranges), curvature, about, sigma, height, centre, width
        integer :: order
        logical :: dimensional, default
        namelist /relation/ name, target, kind, source, link, evidence, configuration, &
            range_of, model, shared, derivation, label, formula, valid, milca, codes, limit, &
            contradiction, accuracy, exponent, coefficient, range_lo, range_hi, dimensional, &
            default, curvature, about, sigma, height, centre, width, order
        rewind (io)
        do
            name = ''; target = ''; kind = ''; source = ''; link = ''
            evidence = ''; configuration = ''; range_of = ''; model = ''
            shared = ''; derivation = ''; label = ''; formula = ''; valid = ''
            milca = ''; codes = ''; limit = ''; contradiction = ''; accuracy = ' '
            exponent = 0; coefficient = 0; range_lo = 0; range_hi = 0
            dimensional = .false.; default = .false.; curvature = 0; about = 0; sigma = 0
            height = 0; centre = 0; width = 0; order = 1
            read (io, nml=relation, iostat=status, iomsg=note)
            if (status /= 0) return
            table = [table, relation_t(name=name, target=target, kind=kind, source=source, &
                link=link, evidence=evidence, configuration=configuration, range_of=range_of, &
                model=model, shared=shared, derivation=derivation, label=label, &
                formula=formula, valid=valid, milca=milca, codes=codes, limit=limit, &
                contradiction=contradiction, accuracy=accuracy, exponent=exponent, &
                coefficient=coefficient, range_lo=range_lo, range_hi=range_hi, &
                dimensional=dimensional, default=default, curvature=curvature, about=about, &
                sigma=sigma, height=height, centre=centre, width=width, order=order, &
                topic=topic)]
        end do
    end subroutine read_relations

    subroutine read_claims(table, io, status, note)
        type(claim_t), allocatable, intent(inout) :: table(:)
        integer, intent(in) :: io
        integer, intent(out) :: status
        character(*), intent(inout) :: note
        character(name_length) :: supports, stance, kind, design, errors, test
        character(text_length) :: reference, devices, text
        character :: read
        integer :: points
        logical :: independent
        real(dp) :: deviation
        namelist /claim/ supports, stance, kind, design, errors, test, reference, devices, &
            text, read, points, independent, deviation
        rewind (io)
        do
            supports = ''; stance = ''; kind = ''; design = ''; errors = ''
            test = ''; reference = ''; devices = ''; text = ''; read = ' '
            points = 0; independent = .false.; deviation = 0
            read (io, nml=claim, iostat=status, iomsg=note)
            if (status /= 0) return
            table = [table, claim_t(supports=supports, stance=stance, kind=kind, &
                design=design, errors=errors, test=test, reference=reference, &
                devices=devices, text=text, read=read, points=points, &
                independent=independent, deviation=deviation)]
        end do
    end subroutine read_claims

    subroutine read_models(table, io, status, note)
        type(model_t), allocatable, intent(inout) :: table(:)
        integer, intent(in) :: io
        integer, intent(out) :: status
        character(*), intent(inout) :: note
        character(name_length) :: name
        character(text_length) :: label, topic, limit, argument, contradiction, next
        namelist /model/ name, label, topic, limit, argument, contradiction, next
        rewind (io)
        do
            name = ''; label = ''; topic = ''; limit = ''; argument = ''
            contradiction = ''; next = ''
            read (io, nml=model, iostat=status, iomsg=note)
            if (status /= 0) return
            table = [table, model_t(name=name, label=label, topic=topic, limit=limit, &
                argument=argument, contradiction=contradiction, next=next)]
        end do
    end subroutine read_models

    subroutine read_adjustments(table, io, status, note)
        type(adjustment_t), allocatable, intent(inout) :: table(:)
        integer, intent(in) :: io
        integer, intent(out) :: status
        character(*), intent(inout) :: note
        character(name_length) :: name, model, quantity, reason, sensitivity
        character(text_length) :: text, consequence
        real(dp) :: factor(2), exponent
        namelist /adjustment/ name, model, quantity, reason, sensitivity, text, consequence, &
            factor, exponent
        rewind (io)
        do
            name = ''; model = ''; quantity = ''; reason = ''; sensitivity = ''
            text = ''; consequence = ''; factor = 0; exponent = 0
            read (io, nml=adjustment, iostat=status, iomsg=note)
            if (status /= 0) return
            table = [table, adjustment_t(name=name, model=model, quantity=quantity, &
                reason=reason, sensitivity=sensitivity, text=text, consequence=consequence, &
                factor=factor, exponent=exponent)]
        end do
    end subroutine read_adjustments

    subroutine read_references(table, io, status, note)
        type(reference_t), allocatable, intent(inout) :: table(:)
        integer, intent(in) :: io
        integer, intent(out) :: status
        character(*), intent(inout) :: note
        character(text_length) :: doi, short, title
        namelist /reference/ doi, short, title
        rewind (io)
        do
            doi = ''; short = ''; title = ''
            read (io, nml=reference, iostat=status, iomsg=note)
            if (status /= 0) return
            table = [table, reference_t(doi=doi, short=short, title=title)]
        end do
    end subroutine read_references

    subroutine read_rungs(table, io, status, note)
        type(rung_t), allocatable, intent(inout) :: table(:)
        integer, intent(in) :: io
        integer, intent(out) :: status
        character(*), intent(inout) :: note
        character(name_length) :: name, field, level, configuration, chain
        character(text_length) :: label, confidence(max_ranges), milca, gap
        namelist /rung/ name, field, level, configuration, chain, label, confidence, milca, gap
        rewind (io)
        do
            name = ''; field = ''; level = ''; configuration = ''; chain = ''
            label = ''; confidence = ''; milca = ''; gap = ''
            read (io, nml=rung, iostat=status, iomsg=note)
            if (status /= 0) return
            table = [table, rung_t(name=name, field=field, level=level, &
                configuration=configuration, label=label, confidence=confidence, milca=milca, &
                gap=gap, chain=chain)]
        end do
    end subroutine read_rungs

    subroutine read_pairs(table, io, status, note)
        type(pair_t), allocatable, intent(inout) :: table(:)
        integer, intent(in) :: io
        integer, intent(out) :: status
        character(*), intent(inout) :: note
        character(name_length) :: name, first, second, kind, configuration, &
            parameter(max_ranges)
        character(text_length) :: test(max_ranges), quantity, term, cause, shared
        real(dp) :: range_lo(max_ranges), range_hi(max_ranges), neglected, error(2), deviation
        namelist /pair/ name, first, second, kind, configuration, parameter, test, quantity, &
            term, cause, shared, range_lo, range_hi, neglected, error, deviation
        rewind (io)
        do
            name = ''; first = ''; second = ''; kind = ''; configuration = ''; parameter = ''
            test = ''; quantity = ''; term = ''; cause = ''; shared = ''
            range_lo = 0; range_hi = 0; neglected = 0; error = 0; deviation = -1
            read (io, nml=pair, iostat=status, iomsg=note)
            if (status /= 0) return
            table = [table, pair_t(name=name, first=first, second=second, kind=kind, &
                configuration=configuration, parameter=parameter, test=test, quantity=quantity, &
                term=term, cause=cause, shared=shared, range_lo=range_lo, range_hi=range_hi, &
                neglected=neglected, error=error, deviation=deviation)]
        end do
    end subroutine read_pairs

    subroutine read_evidence(table, io, status, note)
        type(evidence_t), allocatable, intent(inout) :: table(:)
        integer, intent(in) :: io
        integer, intent(out) :: status
        character(*), intent(inout) :: note
        character(name_length) :: rung, step
        character(text_length) :: against, quantity, cause, shared, link, blocked, needed, &
            test(max_ranges)
        real(dp) :: deviation, error(2)
        namelist /evidence/ rung, step, against, quantity, cause, shared, link, blocked, needed, &
            test, deviation, error
        rewind (io)
        do
            rung = ''; step = ''; against = ''; quantity = ''; cause = ''; shared = ''
            link = ''; blocked = ''; needed = ''; test = ''; deviation = -1; error = -1
            read (io, nml=evidence, iostat=status, iomsg=note)
            if (status /= 0) return
            table = [table, evidence_t(rung=rung, step=step, against=against, quantity=quantity, &
                cause=cause, shared=shared, link=link, blocked=blocked, needed=needed, &
                test=test, deviation=deviation, error=error)]
        end do
    end subroutine read_evidence

    subroutine read_plasmas(table, io, status, note)
        type(plasma_t), allocatable, intent(inout) :: table(:)
        integer, intent(in) :: io
        integer, intent(out) :: status
        character(*), intent(inout) :: note
        character(name_length) :: kind, configuration, quantity(max_sources)
        character(text_length) :: device, reference, text
        character :: read
        real(dp) :: low(max_sources), high(max_sources)
        namelist /plasma/ device, kind, configuration, reference, read, quantity, low, high, text
        rewind (io)
        do
            kind = ''; configuration = ''; quantity = ''; device = ''; reference = ''; text = ''
            read = ' '; low = 0; high = 0
            read (io, nml=plasma, iostat=status, iomsg=note)
            if (status /= 0) return
            table = [table, plasma_t(kind=kind, configuration=configuration, quantity=quantity, &
                device=device, reference=reference, text=text, read=read, low=low, high=high)]
        end do
    end subroutine read_plasmas

    pure function knowledge_plasma_range(self, kind, configuration, quantity) result(range)
        !! Outer limits of the published values of one kind of plasma. Zero unless two devices differ,
        !! because one device does not show how far others lie apart
        class(knowledge_t), intent(in) :: self
        character(*), intent(in) :: kind, configuration, quantity
        real(dp) :: range(2)
        character(text_length) :: first
        logical :: two
        integer :: i, k
        range = 0; first = ''; two = .false.
        do i = 1, size(self%plasma)
            associate (p => self%plasma(i))
                if (p%kind /= kind .or. p%configuration /= configuration) cycle
                k = findloc(p%quantity == quantity, .true., 1)
                if (k == 0) cycle
                if (first == '') then
                    first = p%device; range = [p%low(k), p%high(k)]
                else
                    two = two .or. p%device /= first
                    range = [min(range(1), p%low(k)), max(range(2), p%high(k))]
                end if
            end associate
        end do
        if (.not. two .or. .not. range(2) > range(1)) range = 0
    end function knowledge_plasma_range

    subroutine knowledge_use_plasma(self, kind, configuration)
        !! Replaces the usual ranges by those of another kind of plasma. A quantity that depends on the
        !! kind, which is one with published values of any plasma, loses its range if this kind has none
        class(knowledge_t), intent(inout) :: self
        character(*), intent(in) :: kind, configuration
        real(dp) :: range(2)
        integer :: i, k
        if (kind == plasma_kinds(1)) return
        if (.not. any(self%plasma%kind == kind .and. self%plasma%configuration == configuration)) then
            self%message = 'no published '//trim(kind)//' plasmas of a '//trim(configuration)
            return
        end if
        do i = 1, size(self%quantity)
            associate (q => self%quantity(i))
                if (.not. any([(any(self%plasma(k)%quantity == q%name), k=1, size(self%plasma))])) cycle
                range = self%plasma_range(kind, configuration, trim(q%name))
                if (configuration == 'stellarator') then
                    q%stellarator = range
                else
                    q%tokamak = range
                end if
            end associate
        end do
    end subroutine knowledge_use_plasma

    pure function evidence_status(self) result(status)
        !! Verdict of docs/error-control-strategy.md#comparison-of-two-results. Without the errors of
        !! both sides a comparison decides nothing
        class(evidence_t), intent(in) :: self
        character(:), allocatable :: status
        if (self%needed /= '') then
            status = 'missing'
        else if (self%blocked /= '') then
            status = 'blocked'
        else if (any(self%error < 0)) then
            status = 'undecided'
        else
            status = verdict(self%deviation, sum(self%error), self%cause)
        end if
    end function evidence_status

    pure function knowledge_step_status(self, rung, step) result(status)
        !! State of one model at one kind of evidence: the worst verdict of its comparisons, so that
        !! a success does not hide a failure. missing: no comparison. Pairs with an exact solution
        !! are limits, all others comparisons of two models.
        class(knowledge_t), intent(in) :: self
        character(*), intent(in) :: rung, step
        character(name_length) :: status
        character(name_length), parameter :: worst(*) = [character(name_length) :: 'open', &
            'undecided', 'blocked', 'accepted', 'verified']
        logical :: found(size(worst))
        integer :: i, k, kind
        found = .false.
        do i = 1, size(self%pair)
            associate (p => self%pair(i))
                if (p%first /= rung .and. p%second /= rung) cycle
                kind = STEP_MODELS
                do k = 1, size(self%rung)
                    if (self%rung(k)%name /= p%first .and. self%rung(k)%name /= p%second) cycle
                    if (self%rung(k)%level == 'exact') kind = STEP_LIMITS
                end do
                if (steps(kind) == step) found = found .or. worst == p%status()
            end associate
        end do
        do i = 1, size(self%evidence)
            associate (e => self%evidence(i))
                if (e%rung == rung .and. e%step == step) found = found .or. worst == e%status()
            end associate
        end do
        status = 'missing'
        k = findloc(found, .true., 1)
        if (k > 0) status = worst(k)
    end function knowledge_step_status

    subroutine read_laws(table, io, status, note)
        type(law_t), allocatable, intent(inout) :: table(:)
        integer, intent(in) :: io
        integer, intent(out) :: status
        character(*), intent(inout) :: note
        character(name_length) :: relation, regime, density, energy, elongation
        character(text_length) :: data, power, overlap
        integer :: year
        real(dp) :: published, density_unit, last_digit, step
        namelist /law/ relation, regime, data, power, density, energy, elongation, overlap, &
            year, published, density_unit, last_digit, step
        rewind (io)
        do
            relation = ''; regime = ''; density = ''; energy = ''; elongation = ''
            data = ''; power = ''; overlap = ''; year = 0
            published = 0; density_unit = 1e19_dp; last_digit = 0; step = 0.01_dp
            read (io, nml=law, iostat=status, iomsg=note)
            if (status /= 0) return
            table = [table, law_t(relation=relation, regime=regime, density=density, &
                energy=energy, elongation=elongation, data=data, power=power, overlap=overlap, &
                year=year, published=published, density_unit=density_unit, &
                last_digit=last_digit, step=step)]
        end do
    end subroutine read_laws

    subroutine read_printed(table, io, status, note)
        type(printed_t), allocatable, intent(inout) :: table(:)
        integer, intent(in) :: io
        integer, intent(out) :: status
        character(*), intent(inout) :: note
        character(name_length) :: relation, part(max_parts), source(max_sources)
        character(text_length) :: reference, place
        real(dp) :: value(max_sources), result, last_digit, reading
        namelist /printed/ relation, part, source, value, reference, place, result, &
            last_digit, reading
        rewind (io)
        do
            relation = ''; part = ''; source = ''; reference = ''; place = ''
            value = 0; result = 0; last_digit = 0; reading = 0
            read (io, nml=printed, iostat=status, iomsg=note)
            if (status /= 0) return
            table = [table, printed_t(relation=relation, part=part, source=source, &
                reference=reference, place=place, value=value, result=result, &
                last_digit=last_digit, reading=reading)]
        end do
    end subroutine read_printed

    subroutine read_factors(table, io, status, note)
        type(factor_t), allocatable, intent(inout) :: table(:)
        integer, intent(in) :: io
        integer, intent(out) :: status
        character(*), intent(inout) :: note
        character(name_length) :: configuration, law
        character(text_length) :: reference, place
        character :: read
        real(dp) :: value, error
        namelist /factor/ configuration, law, reference, place, read, value, error
        rewind (io)
        do
            configuration = ''; law = ''; reference = ''; place = ''; read = ' '
            value = 0; error = 0
            read (io, nml=factor, iostat=status, iomsg=note)
            if (status /= 0) return
            table = [table, factor_t(configuration=configuration, law=law, reference=reference, &
                place=place, read=read, value=value, error=error)]
        end do
    end subroutine read_factors

    pure real(dp) function pair_allowed(self) result(d)
        !! D of docs/error-control-strategy.md: deviation that is explained at most
        class(pair_t), intent(in) :: self
        d = self%neglected + sum(self%error)
    end function pair_allowed

    pure function pair_status(self) result(status)
        !! Verdict of docs/error-control-strategy.md#comparison-of-two-results
        class(pair_t), intent(in) :: self
        character(:), allocatable :: status
        status = verdict(self%deviation, self%allowed(), self%cause)
    end function pair_status

    pure function verdict(deviation, allowed, cause) result(status)
        real(dp), intent(in) :: deviation, allowed
        character(*), intent(in) :: cause
        character(:), allocatable :: status
        ! Decimal inputs add up to 0.01 with rounding
        if (deviation > allowed*(1 + 1.0e-12_dp)) then
            status = 'open'
        else if (allowed <= 0.01_dp*(1 + 1.0e-12_dp)) then
            status = 'verified'
        else if (cause /= '') then
            status = 'accepted'
        else
            status = 'undecided'
        end if
    end function verdict

    subroutine knowledge_check_pairs(self, tests, confidence)
        !! Every test of a pair is among the registered ones, and every model of the confidence
        !! table belongs to an implemented model. The first defect goes into message.
        class(knowledge_t), intent(inout) :: self
        character(*), intent(in) :: tests(:), confidence(:)
        integer :: i, k
        if (self%message /= '') return
        do i = 1, size(self%pair)
            do k = 1, max_ranges
                if (self%pair(i)%test(k) == '' .or. any(tests == self%pair(i)%test(k))) cycle
                self%message = 'pair '//trim(self%pair(i)%name)//': no test ' &
                    //trim(self%pair(i)%test(k))
                return
            end do
        end do
        do i = 1, size(self%evidence)
            do k = 1, max_ranges
                if (self%evidence(i)%test(k) == '') cycle
                if (any(tests == self%evidence(i)%test(k))) cycle
                self%message = 'evidence of '//trim(self%evidence(i)%rung)//': no test ' &
                    //trim(self%evidence(i)%test(k))
                return
            end do
        end do
        do i = 1, size(confidence)
            if (any([(any(self%rung(k)%confidence == confidence(i)), k=1, size(self%rung))])) cycle
            self%message = 'no rung for the graded model '//trim(confidence(i))
            return
        end do
        do i = 1, size(self%rung)
            do k = 1, max_ranges
                if (self%rung(i)%confidence(k) == '') cycle
                if (any(confidence == self%rung(i)%confidence(k))) cycle
                self%message = 'rung '//trim(self%rung(i)%name)//': no graded model ' &
                    //trim(self%rung(i)%confidence(k))
                return
            end do
        end do
    end subroutine knowledge_check_pairs

    subroutine knowledge_check(self)
        !! Names, units, dimensions and evidence. The first defect goes into message.
        class(knowledge_t), intent(inout) :: self
        integer :: i, k, target, source
        real(dp) :: dimension(4), usual(2)
        logical :: valid
        character(name_length), parameter :: kinds(*) = [character(name_length) :: 'equations', &
            'limit', 'fit'], configurations(*) = [character(name_length) :: 'both', 'tokamak', &
            'symmetric', 'stellarator']
        do i = 1, size(self%quantity)
            associate (q => self%quantity(i))
                if (find_quantity(self, q%name) /= i) &
                    call defect('quantity '//trim(q%name)//' twice')
                call unit_of(q%unit, q%scale, q%dimension, valid)
                if (.not. valid) call defect('quantity '//trim(q%name)//': unit '//trim(q%unit))
            end associate
        end do
        do i = 1, size(self%relation)
            associate (r => self%relation(i))
                target = find_quantity(self, r%target)
                if (target == 0) call defect(trim(r%name)//': target '//trim(r%target))
                if (count(self%relation%name == r%name) > 1) &
                    call defect('relation '//trim(r%name)//' twice')
                if (.not. any(r%kind == [character(8) :: 'power', 'sum', 'function', 'bump'])) &
                    call defect(trim(r%name)//': kind '//trim(r%kind))
                if (r%kind == 'bump' .and. .not. (r%height > 0 .and. r%width > 0 .and. r%order > 0)) &
                    call defect(trim(r%name)//': height, width or order of the bump')
                if (index('ABCDE?0', r%accuracy) == 0) call defect(trim(r%name)//': accuracy')
                if (any(r%source == '' .and. abs(r%exponent) > 0)) &
                    call defect(trim(r%name)//': exponent without source')
                dimension = 0
                do k = 1, max_sources
                    if (r%source(k) == '') cycle
                    source = find_quantity(self, r%source(k))
                    if (source == 0) then
                        call defect(trim(r%name)//': source '//trim(r%source(k)))
                        cycle
                    end if
                    dimension = dimension + r%exponent(k)*self%quantity(source)%dimension
                    if (r%kind == 'sum' .and. target > 0) then
                        if (any(abs(self%quantity(source)%dimension &
                            - self%quantity(target)%dimension) > 1e-9_dp)) &
                            call defect(trim(r%name)//': units of the sum')
                    end if
                end do
                if (r%dimensional .and. target > 0) then
                    if (any(abs(dimension - self%quantity(target)%dimension) > 1e-3_dp)) &
                        call defect(trim(r%name)//': dimensions')
                end if
                if (r%evidence /= 'definition' .and. .not. any(self%claim%supports == r%name)) &
                    call defect(trim(r%name)//': no evidence')
            end associate
        end do
        do i = 1, size(self%law)
            associate (l => self%law(i))
                if (.not. any(self%relation%name == l%relation)) &
                    call defect('law of no relation '//trim(l%relation))
                if (count(self%law%relation == l%relation) > 1) &
                    call defect('law '//trim(l%relation)//' twice')
                if (l%regime == '' .or. l%data == '' .or. l%power == '' .or. l%density == '' .or. &
                    l%energy == '' .or. l%overlap == '' .or. l%year == 0) &
                    call defect('law '//trim(l%relation)//': data or definitions missing')
            end associate
        end do
        do i = 1, size(self%printed)
            associate (p => self%printed(i))
                if (find_law(self, p%relation) == 0) &
                    call defect('printed value of no law '//trim(p%relation))
                do k = 1, max_parts
                    if (p%part(k) /= '' .and. .not. any(self%relation%name == p%part(k))) &
                        call defect('printed value with no part '//trim(p%part(k)))
                end do
                do k = 1, max_sources
                    if (p%source(k) == '') cycle
                    if (find_quantity(self, p%source(k)) == 0 .or. .not. p%value(k) > 0) &
                        call defect('printed '//trim(p%relation)//': source '//trim(p%source(k)))
                end do
                if (.not. p%result > 0 .or. .not. p%last_digit + p%reading > 0) &
                    call defect('printed '//trim(p%relation)//': result or its error missing')
            end associate
        end do
        do i = 1, size(self%factors)
            associate (f => self%factors(i))
                if (find_law(self, f%law) == 0) &
                    call defect('factor '//trim(f%configuration)//': law '//trim(f%law))
                if (.not. f%value > 0 .or. .not. f%error > 0 .or. f%reference == '') &
                    call defect('factor '//trim(f%configuration)//': value, error or reference')
            end associate
        end do
        do i = 1, size(self%rung)
            associate (r => self%rung(i))
                if (count(self%rung%name == r%name) > 1) &
                    call defect('rung '//trim(r%name)//' twice')
                if (.not. any(fields == r%field) .or. .not. any(levels == r%level) &
                    .or. .not. any(configurations == r%configuration)) &
                    call defect('rung '//trim(r%name)//': field, level or configuration')
                if (r%gap == '' .and. .not. any(self%pair%first == r%name) &
                    .and. .not. any(self%pair%second == r%name)) &
                    call defect('rung '//trim(r%name)//': neither a pair nor a reason in gap')
            end associate
        end do
        do i = 1, size(self%rung)
            associate (r => self%rung(i))
                if (r%chain == '') cycle
                if (.not. any(chain_links == r%chain)) &
                    call defect('rung '//trim(r%name)//': chain '//trim(r%chain))
                do k = 1, size(steps)
                    if (k == STEP_MODELS) then
                        if (r%gap /= '') cycle
                    else if (any(self%evidence%rung == r%name .and. self%evidence%step == steps(k))) then
                        cycle
                    end if
                    if (self%step_status(r%name, steps(k)) == 'missing') &
                        call defect('rung '//trim(r%name)//': nothing said about its '//trim(steps(k)))
                end do
            end associate
        end do
        do i = 1, size(self%evidence)
            associate (e => self%evidence(i))
                if (.not. any(self%rung%name == e%rung)) &
                    call defect('evidence of '//trim(e%rung)//': no such rung')
                if (.not. any(steps == e%step) .or. e%step == steps(STEP_MODELS)) &
                    call defect('evidence of '//trim(e%rung)//': step '//trim(e%step))
                if (e%against == '' .or. e%quantity == '' .and. e%blocked//e%needed == '') &
                    call defect('evidence of '//trim(e%rung)//': against or quantity missing')
                if (e%blocked//e%needed == '' .and. (e%deviation < 0 .or. e%link == '' .and. e%test(1) == '')) &
                    call defect('evidence of '//trim(e%rung)//': deviation, link or test missing')
            end associate
        end do
        do i = 1, size(self%plasma)
            associate (p => self%plasma(i))
                if (.not. any(plasma_kinds == p%kind) .or. .not. any(p%configuration &
                    == [character(name_length) :: 'tokamak', 'stellarator'])) &
                    call defect('plasma of '//trim(p%device)//': kind or configuration')
                if (p%device == '' .or. p%reference == '' .or. index('FA', p%read) == 0) &
                    call defect('plasma of '//trim(p%device)//': device or source missing')
                do k = 1, max_sources
                    if (p%quantity(k) == '') cycle
                    target = find_quantity(self, p%quantity(k))
                    if (target == 0) then
                        call defect('plasma of '//trim(p%device)//': quantity '//trim(p%quantity(k)))
                        cycle
                    end if
                    if (.not. (p%low(k) > 0 .and. p%high(k) >= p%low(k))) &
                        call defect('plasma of '//trim(p%device)//': values of '//trim(p%quantity(k)))
                    if (p%kind /= plasma_kinds(1)) cycle
                    usual = self%quantity(target)%tokamak
                    if (p%configuration == 'stellarator') usual = self%quantity(target)%stellarator
                    if (p%low(k) < usual(1) .or. p%high(k) > usual(2)) &
                        call defect('plasma of '//trim(p%device)//': '//trim(p%quantity(k)) &
                            //' outside of its usual range')
                end do
            end associate
        end do
        do i = 1, size(self%pair)
            associate (p => self%pair(i))
                if (count(self%pair%name == p%name) > 1) &
                    call defect('pair '//trim(p%name)//' twice')
                if (p%first == p%second .or. .not. any(self%rung%name == p%first) &
                    .or. .not. any(self%rung%name == p%second)) &
                    call defect('pair '//trim(p%name)//': rungs')
                if (.not. any(kinds == p%kind) .or. .not. any(configurations == p%configuration)) &
                    call defect('pair '//trim(p%name)//': kind or configuration')
                if (p%quantity == '' .or. p%test(1) == '' .or. p%parameter(1) == '') &
                    call defect('pair '//trim(p%name)//': quantity, range or test missing')
                if (any(p%parameter /= '' .and. p%range_lo > p%range_hi)) &
                    call defect('pair '//trim(p%name)//': range')
                if (p%kind /= 'equations' .and. p%term == '') &
                    call defect('pair '//trim(p%name)//': neglected term missing')
                if (p%deviation < 0 .or. p%neglected < 0 .or. any(p%error < 0)) &
                    call defect('pair '//trim(p%name)//': deviation or errors')
            end associate
        end do
    contains
        subroutine defect(text)
            character(*), intent(in) :: text
            if (self%message == '') self%message = text
        end subroutine defect
    end subroutine knowledge_check

    pure integer function find_quantity(self, name) result(at)
        !! Position of a quantity, 0 if there is none
        class(knowledge_t), intent(in) :: self
        character(*), intent(in) :: name
        do at = 1, size(self%quantity)
            if (self%quantity(at)%name == name) return
        end do
        at = 0
    end function find_quantity

    pure integer function find_law(self, relation) result(at)
        !! Position of the data and definitions of a relation, 0 if it is no published law
        class(knowledge_t), intent(in) :: self
        character(*), intent(in) :: relation
        do at = 1, size(self%law)
            if (self%law(at)%relation == relation) return
        end do
        at = 0
    end function find_law

    pure real(dp) function si_factor(self, r) result(factor)
        !! Coefficient of a power law for the quantities in the units of the tables. That of a
        !! relation with `dimensional` holds in SI units.
        class(knowledge_t), intent(in) :: self
        type(relation_t), intent(in) :: r
        integer :: k
        factor = r%coefficient
        if (.not. r%dimensional) return
        factor = factor/self%quantity(find_quantity(self, r%target))%scale
        do k = 1, max_sources
            if (r%source(k) == '') cycle
            factor = factor*self%quantity(find_quantity(self, r%source(k)))%scale**r%exponent(k)
        end do
    end function si_factor

    pure subroutine unit_of(text, scale, dimension, valid)
        !! Unit as a product such as `kg m^2 s^-2`: its value in SI and its powers of m, kg, s, A
        character(*), intent(in) :: text
        real(dp), intent(out) :: scale, dimension(4)
        logical, intent(out) :: valid
        character(:), allocatable :: rest, factor
        real(dp) :: power, part, part_dimension(4)
        integer :: at, status
        scale = 1; dimension = 0; valid = .true.
        rest = trim(adjustl(text))//' '
        do while (rest /= '')
            at = index(rest, ' ')
            factor = rest(:at - 1); rest = adjustl(rest(at + 1:))//' '
            at = index(factor, '^'); power = 1
            if (at > 0) then
                read (factor(at + 1:), *, iostat=status) power
                valid = valid .and. status == 0
                factor = factor(:at - 1)
            end if
            call named_unit(factor, part, part_dimension, valid)
            if (.not. valid) return
            scale = scale*part**power; dimension = dimension + power*part_dimension
        end do
    end subroutine unit_of

    pure subroutine named_unit(name, scale, dimension, valid)
        character(*), intent(in) :: name
        real(dp), intent(out) :: scale, dimension(4)
        logical, intent(inout) :: valid
        type :: named_t
            character(4) :: name
            real(dp) :: scale
            integer :: power(4)
        end type named_t
        real(dp), parameter :: ev = 1.602176634e-19_dp
        integer, parameter :: joule(4) = [2, 1, -2, 0], watt(4) = [2, 1, -3, 0], &
            ampere(4) = [0, 0, 0, 1], volt(4) = [2, 1, -3, -1], none(4) = 0
        type(named_t), parameter :: known(*) = [named_t('m', 1.0_dp, [1, 0, 0, 0]), &
            named_t('kg', 1.0_dp, [0, 1, 0, 0]), named_t('s', 1.0_dp, [0, 0, 1, 0]), &
            named_t('A', 1.0_dp, ampere), named_t('N', 1.0_dp, [1, 1, -2, 0]), &
            named_t('MN', 1e6_dp, [1, 1, -2, 0]), named_t('J', 1.0_dp, joule), &
            named_t('W', 1.0_dp, watt), &
            named_t('Pa', 1.0_dp, [-1, 1, -2, 0]), named_t('C', 1.0_dp, [0, 0, 1, 1]), &
            named_t('V', 1.0_dp, volt), named_t('T', 1.0_dp, [0, 1, -2, -1]), &
            named_t('Wb', 1.0_dp, [2, 1, -2, -1]), named_t('F', 1.0_dp, [-2, -1, 4, 2]), &
            named_t('H', 1.0_dp, [2, 1, -2, -2]), named_t('ohm', 1.0_dp, [2, 1, -3, -2]), &
            named_t('Hz', 1.0_dp, [0, 0, -1, 0]), named_t('eV', ev, joule), &
            named_t('keV', 1e3_dp*ev, joule), named_t('MeV', 1e6_dp*ev, joule), &
            named_t('MJ', 1e6_dp, joule), named_t('kJ', 1e3_dp, joule), &
            named_t('kW', 1e3_dp, watt), named_t('MW', 1e6_dp, watt), named_t('GW', 1e9_dp, watt), &
            named_t('kA', 1e3_dp, ampere), named_t('MA', 1e6_dp, ampere), &
            named_t('kV', 1e3_dp, volt), named_t('cm', 1e-2_dp, [1, 0, 0, 0]), &
            named_t('mm', 1e-3_dp, [1, 0, 0, 0]), named_t('ms', 1e-3_dp, [0, 0, 1, 0]), &
            named_t('e19', 1e19_dp, none), named_t('e20', 1e20_dp, none), &
            named_t('rad', 1.0_dp, none), named_t('1', 1.0_dp, none), &
            named_t('mol', 6.02214076e23_dp, none), named_t('K', 1.380649e-23_dp, joule)]
        integer :: k
        scale = 1; dimension = 0
        do k = 1, size(known)
            if (known(k)%name /= name) cycle
            scale = known(k)%scale; dimension = known(k)%power(:)
            return
        end do
        valid = .false.
    end subroutine named_unit
end module milca_knowledge
