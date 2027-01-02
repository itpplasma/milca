program plasma_tables
    !! Pages of the documentation from the tables in knowledge/ (doc/user/quantities/index.md):
    !!   plasma_tables PAGE [KNOWLEDGE_DIRECTORY]
    !! PAGE: a topic, `codes`, `models`, `literature`, `verification` or `confinement`
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use milca_knowledge, only: knowledge_t, name_length, relation_t, pair_t, evidence_t, topics, fields, &
        levels, chain_links, steps, plasma_kinds, max_sources, max_ranges
    implicit none
    type(knowledge_t) :: tables
    character(256) :: page, directory

    if (command_argument_count() < 1) call fail('usage: plasma_tables PAGE [KNOWLEDGE_DIRECTORY]')
    call get_command_argument(1, page)
    directory = 'knowledge'
    if (command_argument_count() > 1) call get_command_argument(2, directory)
    call tables%read(trim(directory), topics)
    if (tables%message /= '') call fail(tables%message)
    select case (page)
    case ('codes'); call print_codes()
    case ('models'); call print_models()
    case ('literature'); call print_literature()
    case ('verification'); call print_verification()
    case ('confidence'); call print_confidence()
    case ('plasmas'); call print_plasmas()
    case ('confinement'); call print_confinement()
    case default
        if (.not. any(topics == page)) call fail('no page '//trim(page))
        call print_topic()
    end select

contains

    subroutine fail(message)
        character(*), intent(in) :: message
        write (error_unit, '(a)') 'plasma_tables: '//message
        error stop 1
    end subroutine fail

    subroutine head(title)
        character(*), intent(in) :: title
        print '(a)', '---', 'title: '//title, '---', '', &
            '<!-- Written by plasma_tables from knowledge/, do not edit. -->', ''
    end subroutine head

    function heading() result(text)
        character(:), allocatable :: text
        select case (page)
        case ('core'); text = 'Shared quantities'
        case ('mhd'); text = 'Equilibrium and stability'
        case ('neoclassical'); text = 'Collisional transport, orbits and rotation'
        case ('transport'); text = 'Turbulence and confinement'
        case ('edge'); text = 'Edge and operational limits'
        case default; text = 'Basic parameters, fusion power, heating and technology'
        end select
    end function heading

    subroutine print_topic()
        integer :: i
        call head(heading())
        if (any(tables%relation%topic == page)) call print_map()
        if (any(tables%quantity%topic == page)) then
            print '(a)', '', '## Quantities', '', &
                '| Quantity | Symbol | Unit | Tokamak | Stellarator | Measured to | By |', &
                '|---|---|---|---|---|---|---|'
            do i = 1, size(tables%quantity)
                associate (q => tables%quantity(i))
                    if (q%topic /= page) cycle
                    print '(a)', '| '//trim(q%label)//' | '//math(q%symbol)//' | '//trim(q%unit) &
                        //' | '//range_text(q%tokamak, q%constant)//' | ' &
                        //range_text(q%stellarator, q%constant)//' | '//accuracy_text(q%measured) &
                        //' | '//trim(q%how)//' |'
                end associate
            end do
        end if
        if (.not. any(tables%relation%topic == page)) return
        print '(a)', '', '## Relations', '', &
            '| Relation | Formula | Holds as | Evidence | Error | Valid for | Limited by |', &
            '|---|---|---|---|---|---|---|'
        do i = 1, size(tables%relation)
            associate (r => tables%relation(i))
                if (r%topic /= page) cycle
                print '(a)', '| '//trim(r%label)//device(r)//' | '//formula(r)//' | ' &
                    //trim(r%link)//' | '//trim(r%evidence)//claims(r%name)//' | ' &
                    //error_text(r)//' | '//tested(r)//trim(r%valid)//' | ' &
                    //trim(r%limit)//disagreement(r)//' |'
            end associate
        end do
    end subroutine print_topic

    function math(symbol) result(text)
        character(*), intent(in) :: symbol
        character(:), allocatable :: text
        text = '\('//trim(symbol)//'\)'
    end function math

    function device(r) result(text)
        type(relation_t), intent(in) :: r
        character(:), allocatable :: text
        text = ''
        if (r%configuration /= 'both') text = ' ('//trim(r%configuration)//')'
    end function device

    function disagreement(r) result(text)
        type(relation_t), intent(in) :: r
        character(:), allocatable :: text
        text = ''
        if (r%contradiction /= '') text = '. **Disagreement:** '//trim(r%contradiction)
    end function disagreement

    function error_text(r) result(text)
        type(relation_t), intent(in) :: r
        character(:), allocatable :: text
        character(16) :: buffer
        text = accuracy_text(r%accuracy)
        if (r%sigma <= 0) return
        write (buffer, '(f0.2)') exp(r%sigma)
        text = 'factor '//trim(buffer)//', measured'
    end function error_text

    function accuracy_text(letter) result(text)
        character, intent(in) :: letter
        character(:), allocatable :: text
        select case (letter)
        case ('0'); text = 'exact'
        case ('A'); text = '1 %'
        case ('B'); text = '5 %'
        case ('C'); text = '20 %'
        case ('D'); text = 'factor 2'
        case ('E'); text = 'factor 10'
        case ('?'); text = 'unknown'
        case default; text = '-'
        end select
    end function accuracy_text

    function number(x) result(text)
        !! Two or three significant digits, as KaTeX beyond four digits
        real(dp), intent(in) :: x
        character(:), allocatable :: text
        character(24) :: buffer
        integer :: power
        if (.not. abs(x) > 0) then
            text = '0'
            return
        end if
        power = floor(log10(abs(x)*(1 + 1e-12_dp)))
        if (power >= -2 .and. power <= 3) then
            write (buffer, '(f0.4)') x
            if (power >= 0) write (buffer, '(f0.3)') x
            buffer = adjustl(buffer)
            do while (buffer(len_trim(buffer):len_trim(buffer)) == '0')
                buffer(len_trim(buffer):) = ' '
            end do
            if (buffer(len_trim(buffer):len_trim(buffer)) == '.') buffer(len_trim(buffer):) = ' '
            if (buffer(1:1) == '.') buffer = '0'//buffer
            if (buffer(1:2) == '-.') buffer = '-0'//buffer(2:)
            text = trim(buffer)
        else
            write (buffer, '(f6.2)') x/10.0_dp**power
            text = trim(adjustl(buffer))//'\cdot10^{'
            write (buffer, '(i0)') power
            text = text//trim(buffer)//'}'
        end if
    end function number

    function range_text(range, constant) result(text)
        real(dp), intent(in) :: range(2), constant
        character(:), allocatable :: text
        text = '-'
        if (constant > 0) text = math(number(constant))
        if (any(abs(range) > 0)) text = math(number(range(1)))//' to '//math(number(range(2)))
    end function range_text

    function symbol_of(name) result(text)
        character(*), intent(in) :: name
        character(:), allocatable :: text
        text = trim(tables%quantity(tables%find(name))%symbol)
    end function symbol_of

    function formula(r) result(text)
        type(relation_t), intent(in) :: r
        character(:), allocatable :: text, above, below, factor
        integer :: k
        if (r%formula /= '') then
            text = '`'//trim(r%formula)//'`'
            if (index(r%formula, '\') > 0) text = math(r%formula)
            return
        end if
        text = symbol_of(r%target); above = ''; below = ''
        if (r%kind == 'bump') then
            text = math(text//' = 1+'//bump_text(r))
            return
        end if
        do k = 1, max_sources
            if (r%source(k) == '') cycle
            factor = symbol_of(r%source(k))
            if (r%kind == 'sum') then
                if (above /= '' .and. r%exponent(k) > 0) above = above//'+'
                if (abs(r%exponent(k) + 1) < 1e-9_dp) above = above//'-'
                if (abs(abs(r%exponent(k)) - 1) > 1e-9_dp) above = above//number(r%exponent(k))//'\,'
                above = above//factor
                cycle
            end if
            if (abs(abs(r%exponent(k)) - 1) > 1e-9_dp) &
                factor = '{'//factor//'}^{'//number(abs(r%exponent(k)))//'}'
            if (r%exponent(k) > 0) above = above//'\,'//factor
            if (r%exponent(k) < 0) below = below//'\,'//factor
        end do
        if (r%kind /= 'sum' .and. abs(r%coefficient - 1) > 1e-12_dp .and. r%coefficient > 0) &
            above = number(r%coefficient)//above
        if (above == '') above = '1'
        if (below /= '') above = '\frac{'//above//'}{'//below//'}'
        text = math(text//trim(merge('\propto', '=      ', &
            r%kind /= 'sum' .and. .not. r%coefficient > 0))//' '//above)
    end function formula

    function bump_text(r) result(text)
        type(relation_t), intent(in) :: r
        character(:), allocatable :: text
        character(4) :: order
        integer :: k
        text = ''
        do k = 1, max_sources
            if (r%source(k) /= '') text = text//'{'//symbol_of(r%source(k))//'}^{' &
                //number(r%exponent(k))//'}'
        end do
        if (abs(r%centre) > 0) text = text//'-'//number(r%centre)
        write (order, '(i0)') r%order
        text = '\exp\left[-\left(\frac{'//text//'}{'//number(r%width)//'}\right)^'//trim(order)//'\right]'
        if (abs(r%height - 1) > 1e-9_dp) text = number(r%height)//text
    end function bump_text

    function tested(r) result(text)
        type(relation_t), intent(in) :: r
        character(:), allocatable :: text
        integer :: k
        text = ''
        do k = 1, size(r%range_of)
            if (r%range_of(k) == '') cycle
            text = text//math(symbol_of(r%range_of(k)))//' '//math(number(r%range_lo(k)))//' to ' &
                //math(number(r%range_hi(k)))//', '
        end do
    end function tested

    function claims(name) result(text)
        !! Links to the literature, with the grade of reading
        character(*), intent(in) :: name
        character(:), allocatable :: text
        integer :: k
        text = ''
        do k = 1, size(tables%claim)
            associate (c => tables%claim(k))
                if (c%supports /= name) cycle
                text = text//', '//source_of(c%reference)
                if (c%stance == 'contradicts') text = text//' against'
            end associate
        end do
    end function claims

    function source_of(doi) result(text)
        character(*), intent(in) :: doi
        character(:), allocatable :: text
        integer :: k
        text = 'common knowledge'
        if (doi == '') return
        text = '[source]('//link(doi)//')'
        do k = 1, size(tables%reference)
            if (tables%reference(k)%doi == doi) &
                text = '['//trim(tables%reference(k)%short)//']('//link(doi)//')'
        end do
    end function source_of

    function link(doi) result(text)
        character(*), intent(in) :: doi
        character(:), allocatable :: text
        text = trim(doi)
        if (index(doi, 'http') /= 1) text = 'https://doi.org/'//trim(doi)
    end function link

    subroutine print_map()
        !! Relations of the topic: default ones, and the only ones of their target
        logical :: seen(size(tables%quantity))
        integer :: i, k, at
        character(8) :: ground
        print '(a)', '', '## Map', '', 'An arrow runs from a quantity to one that depends on it, with the exponent. ' &
            //'Colour of the arrow head''s box: error of the relation, green below 10 %, yellow below 40 %, red above.', '', &
            '```mermaid', 'flowchart LR', &
            '    classDef firm fill:#cfe8d5,stroke:#2e7d4f,color:#111111', &
            '    classDef fair fill:#fbeec2,stroke:#a67c00,color:#111111', &
            '    classDef sand fill:#f6cfc4,stroke:#b5452c,color:#111111', &
            '    classDef input fill:#ffffff,stroke:#777777,color:#111111'
        seen = .false.
        do i = 1, size(tables%relation)
            associate (r => tables%relation(i))
                if (.not. shown(i)) cycle
                at = tables%find(r%target)
                if (seen(at)) cycle
                seen(at) = .true.
                ground = 'sand'
                if (index('0AB', r%accuracy) > 0) ground = 'firm'
                if (r%accuracy == 'C') ground = 'fair'
                print '(a)', '    '//trim(r%target)//'["'//trim(tables%quantity(at)%label)//'"]:::' &
                    //trim(ground)
            end associate
        end do
        do i = 1, size(tables%relation)
            if (.not. shown(i)) cycle
            associate (r => tables%relation(i))
                do k = 1, max_sources
                    if (r%source(k) == '') cycle
                    at = tables%find(r%source(k))
                    if (tables%quantity(at)%constant > 0) cycle
                    if (.not. seen(at)) print '(a)', '    '//trim(r%source(k))//'["' &
                        //trim(tables%quantity(at)%label)//'"]:::input'
                    seen(at) = .true.
                    if (r%kind == 'sum') print '(a)', '    '//trim(r%source(k))//' -->|"+"| ' &
                        //trim(r%target)
                    if (r%kind /= 'sum') print '(a)', '    '//trim(r%source(k))//' -->|"' &
                        //number(r%exponent(k))//'"| '//trim(r%target)
                end do
            end associate
        end do
        print '(a)', '```'
    end subroutine print_map

    logical function shown(i)
        integer, intent(in) :: i
        associate (r => tables%relation(i))
            shown = r%topic == page .and. (r%default .or. count(tables%relation%target == r%target) == 1)
        end associate
    end function shown

    subroutine print_codes()
        integer :: i
        call head('Codes and the quantities they deliver')
        print '(a)', '| Quantity | Relation | Model | MILCA | Other codes |', '|---|---|---|---|---|'
        do i = 1, size(tables%relation)
            associate (r => tables%relation(i))
                if (r%milca == '' .and. r%codes == '') cycle
                print '(a)', '| '//trim(tables%quantity(tables%find(r%target))%label)//' | ' &
                    //trim(r%label)//device(r)//' | '//trim(r%model)//' | '//trim(r%milca)//' | ' &
                    //trim(r%codes)//' |'
            end associate
        end do
    end subroutine print_codes

    subroutine print_models()
        integer :: i
        call head('Use and limits of the models')
        do i = 1, size(tables%model)
            associate (m => tables%model(i))
                print '(a)', '## '//trim(m%label)//': '//trim(m%topic), '', '- **Used because:** ' &
                    //trim(m%argument)//claims(m%name), '- **Limited by** '//trim(m%limit)
                if (m%contradiction /= '') print '(a)', '- **Disagreement:** '//trim(m%contradiction)
                print '(a)', '- **Next:** '//trim(m%next), ''
            end associate
        end do
        print '(a)', '## Adjusted inputs', '', 'Inputs that calculations set away from their physical value.', '', &
            '| Model | Input | Used over physical value | Reason | Effect on the result | What remains valid |', &
            '|---|---|---|---|---|---|'
        do i = 1, size(tables%adjustment)
            associate (a => tables%adjustment(i))
                print '(a)', '| '//trim(a%model)//' | ' &
                    //trim(tables%quantity(tables%find(a%quantity))%label)//' | ' &
                    //range_text(a%factor, 0.0_dp)//' | '//trim(a%reason)//': '//trim(a%text) &
                    //claims(a%name)//' | '//trim(a%sensitivity)//' | '//trim(a%consequence)//' |'
            end associate
        end do
    end subroutine print_models

    subroutine print_plasmas()
        !! Usual ranges of each kind of plasma and the published values behind them
        character(name_length), parameter :: devices(2) = [character(name_length) :: 'tokamak', 'stellarator']
        character(:), allocatable :: row, line
        integer :: i, k, m, n
        call head('Usual ranges of small, starting and large plasmas')
        print '(a)', 'A chain takes the range of its kind of plasma for a quantity without input and warns outside ' &
            //'of it, `plasma = ''small''` in the group `case`. The default is `large`.', '', &
            '| Kind | Plasmas |', '|---|---|', &
            '| small | density below about \(10^{19}\) m\(^{-3}\) or heating below 0.5 MW |', &
            '| startup | from breakdown to the first closed flux surfaces |', &
            '| large | present large devices and planned reactors |', '', '## Ranges', '', &
            'Outer limits of the values below, for the large plasmas [the usual ranges](core.md). No entry: ' &
            //'fewer than two devices, a chain needs an input.', ''
        row = '| Quantity | Unit |'; line = '|---|---|'
        do k = 2, size(plasma_kinds)
            do m = 1, 2
                if (.not. published(plasma_kinds(k), devices(m))) cycle
                row = row//' '//trim(plasma_kinds(k))//' '//trim(devices(m))//' |'
                line = line//'---|'
            end do
        end do
        print '(a)', row//' large tokamak | large stellarator |', line//'---|---|'
        do i = 1, size(tables%quantity)
            associate (q => tables%quantity(i))
                if (.not. any([(any(tables%plasma(n)%quantity == q%name), n=1, size(tables%plasma))])) cycle
                row = '| '//trim(q%label)//' | '//trim(q%unit)//' |'
                do k = 2, size(plasma_kinds)
                    do m = 1, 2
                        if (published(plasma_kinds(k), devices(m))) row = row//' '//range_text(tables%plasma_range( &
                            trim(plasma_kinds(k)), trim(devices(m)), trim(q%name)), 0.0_dp)//' |'
                    end do
                end do
                print '(a)', row//' '//range_text(q%tokamak, 0.0_dp)//' | '//range_text(q%stellarator, 0.0_dp)//' |'
            end associate
        end do
        print '(a)', '', '## Published values', '', &
            '| Kind | Device | Values | Source | Read | Remark |', '|---|---|---|---|---|---|'
        do n = 1, size(tables%plasma)
            associate (p => tables%plasma(n))
                row = ''
                do i = 1, max_sources
                    if (p%quantity(i) == '') cycle
                    associate (q => tables%quantity(tables%find(trim(p%quantity(i)))))
                        if (row /= '') row = row//', '
                        row = row//math(trim(q%symbol)//' = '//number(p%low(i)))
                        if (p%high(i) > p%low(i)) row = row//' to '//math(number(p%high(i)))
                        if (q%unit /= '1') row = row//' '//trim(q%unit)
                    end associate
                end do
                print '(a)', '| '//trim(p%kind)//' | '//trim(p%device)//' | '//row//' | ' &
                    //source_of(p%reference)//' | '//p%read//' | '//trim(p%text)//' |'
            end associate
        end do
    end subroutine print_plasmas

    logical function published(kind, configuration)
        character(*), intent(in) :: kind, configuration
        published = any(tables%plasma%kind == kind .and. tables%plasma%configuration == configuration)
    end function published

    subroutine print_literature()
        integer :: i
        call head('Published results and their quality')
        print '(a)', 'Read: F in part or full, A abstract only, K common knowledge without a source.', '', &
            '| Relation or model | Source | Read | Stance | Kind | Devices | Points | Design | Error bars | Test ' &
            //'| Independent | Measured over calculated | Result |', &
            '|---|---|---|---|---|---|---|---|---|---|---|---|---|'
        do i = 1, size(tables%claim)
            associate (c => tables%claim(i))
                print '(a, i0, a)', '| '//trim(c%supports)//' | '//source_of(c%reference)//' | '//c%read &
                    //' | '//trim(c%stance)//' | '//trim(c%kind)//' | '//trim(c%devices)//' | ', c%points, &
                    ' | '//trim(c%design)//' | '//trim(c%errors)//' | '//trim(c%test)//' | ' &
                    //trim(merge('yes', 'no ', c%independent))//' | '//dash(c%deviation)//' | ' &
                    //trim(c%text)//' |'
            end associate
        end do
    end subroutine print_literature

    subroutine print_confinement()
        integer :: i, k
        call head('Published laws of energy confinement')
        print '(a)', 'Every law is used only inside its regime and range. `plasma_chain` warns outside. ' &
            //'The definitions of power, density and energy belong to the law: a value with another ' &
            //'definition is another quantity. Formulas and evidence are on the page of ' &
            //'[turbulence and confinement](transport.html), density in m\(^{-3}\).', '', &
            '## Laws', '', '| Law | Relation | Regime | Year | Printed prefactor in MA, T, MW, m, s | Data | Scatter | ' &
            //'Tested for | Power | Density | Energy | Elongation | Overlap with | Compared with |', &
            '|---|---|---|---|---|---|---|---|---|---|---|---|---|---|'
        do i = 1, size(tables%law)
            associate (l => tables%law(i))
                k = findloc(tables%relation%name, l%relation, 1)
                print '(a, i0, a)', '| '//trim(tables%relation(k)%label)//claims(l%relation)//' | `' &
                    //trim(l%relation)//'` | '//trim(l%regime)//' | ', l%year, ' | ' &
                    //prefactor(i)//' | '//trim(l%data)//' | '//scatter(l%relation)//' | ' &
                    //tested(tables%relation(k))//trim(tables%relation(k)%valid)//' | ' &
                    //trim(l%power)//' | '//trim(l%density)//' | '//trim(l%energy)//' | ' &
                    //trim(l%elongation)//' | '//trim(l%overlap)//' | '//compared(l%relation)//' |'
            end associate
        end do
        print '(a)', '', '## Printed values', '', 'The test `confinement_laws` calculates each of them from ' &
            //'the law, within the rounding of the printed numbers and the error of reading.', '', &
            '| Law | Source | Place | Printed value in s |', '|---|---|---|---|'
        do i = 1, size(tables%printed)
            associate (p => tables%printed(i))
                print '(a)', '| `'//trim(p%relation)//'` | '//source_of(p%reference)//' | ' &
                    //trim(p%place)//' | '//math(number(p%result))//' |'
            end associate
        end do
        print '(a)', '', '## Configuration factors of stellarators', '', 'Measured confinement time over the ' &
            //'law named in the row. No law contains them. A prediction with a factor is fitted to the ' &
            //'configuration, one without is not, and the two are never mixed. Every version of ISS04 has ' &
            //'its own factors.', '', '| Configuration | Over the law | Factor | Source | Read | Place |', &
            '|---|---|---|---|---|---|'
        do i = 1, size(tables%factors)
            associate (f => tables%factors(i))
                print '(a)', '| '//trim(f%configuration)//' | `'//trim(f%law)//'` | ' &
                    //math(number(f%value)//' \pm '//number(f%error))//' | '//source_of(f%reference) &
                    //' | '//f%read//' | '//trim(f%place)//' |'
            end associate
        end do
    end subroutine print_confinement

    function compared(name) result(text)
        !! Kind of the numerical check of a law in the test confinement_laws
        character(*), intent(in) :: name
        character(:), allocatable :: text
        integer :: k
        text = '[its prefactor, a ratio or printed exponents](../../../docs/confinement-laws.md#each-law-against-its-source)'
        do k = 1, size(tables%printed)
            if (tables%printed(k)%relation == name .or. any(tables%printed(k)%part == name)) &
                text = 'printed values'
        end do
    end function compared

    function prefactor(i) result(text)
        !! Printed coefficient and its unit of the density
        integer, intent(in) :: i
        character(:), allocatable :: text
        text = '-'
        if (.not. tables%law(i)%published > 0) return
        text = math(number(tables%law(i)%published))
        if (.not. any(tables%relation(findloc(tables%relation%name, tables%law(i)%relation, 1))%source &
            == 'density')) return
        text = text//' with '//math(number(tables%law(i)%density_unit))//' m\(^{-3}\)'
    end function prefactor

    function scatter(name) result(text)
        !! Scatter of the data of the fit around the law, from the first claim that states it
        character(*), intent(in) :: name
        character(:), allocatable :: text
        character(8) :: buffer
        integer :: k
        text = 'not stated'
        do k = 1, size(tables%claim)
            associate (c => tables%claim(k))
                if (c%supports /= name .or. c%independent .or. .not. c%deviation > 1) cycle
                write (buffer, '(i0)') nint(100*(c%deviation - 1))
                text = trim(buffer)//' %'
                return
            end associate
        end do
    end function scatter

    subroutine print_verification()
        integer :: i, k
        call head('Models that check each other')
        print '(a)', 'Two models with a common range of validity must agree there within their ' &
            //'errors. [Method, limits and gaps](https://github.com/itpplasma/milca/blob/main/' &
            //'docs/verification-chain.md). All differences are relative.', '', &
            '| Colour of the line | Verdict |', '|---|---|', &
            '| green | verified: difference found and explained difference at most 1 % |', &
            '| yellow | accepted: difference inside the explained one, with known cause |', &
            '| grey | undecided: explained difference above 1 % without shown cause |', &
            '| red | open: difference larger than explained |', '', &
            'Numbers at the lines: largest difference found. Dashed boxes: models without a check.'
        do i = 1, size(fields)
            if (.not. any(tables%rung%field == fields(i))) cycle
            print '(a)', '', '## '//field_title(fields(i))
            if (any(tables%pair%configuration /= 'both' &
                .and. field_of(tables%pair) == fields(i))) then
                call print_chain(fields(i), 'tokamak')
                call print_chain(fields(i), 'stellarator')
            else
                call print_chain(fields(i), '')
            end if
            if (.not. any(field_of(tables%pair) == fields(i))) cycle
            print '(a)', '', '| Models | Common quantity | Range | Found | Explained | ' &
                //'Neglected term, cause | Shared, not checked | Tests |', &
                '|---|---|---|---|---|---|---|---|'
            do k = 1, size(tables%pair)
                associate (p => tables%pair(k))
                    if (field_of(p) /= fields(i)) cycle
                    print '(a)', '| '//rung_label(p%first)//' and '//rung_label(p%second)//' | ' &
                        //trim(p%quantity)//' | '//ranges(p)//' | '//share(p%deviation)//', ' &
                        //p%status()//' | '//share(p%allowed())//' | '//reason(p)//' | ' &
                        //trim(p%shared)//' | '//tests(p)//' |'
                end associate
            end do
        end do
        print '(a)', '', '## Gaps', '', '| Model | Missing |', '|---|---|'
        do i = 1, size(tables%rung)
            if (tables%rung(i)%gap /= '') print '(a)', '| '//trim(tables%rung(i)%label)//' | ' &
                //trim(tables%rung(i)%gap)//' |'
        end do
    end subroutine print_verification

    subroutine print_confidence()
        !! State of every model of the chain at the four kinds of evidence, gaps first
        character(*), parameter :: states(*) = [character(9) :: 'missing', 'open', 'undecided', &
            'blocked', 'accepted', 'verified']
        character(24) :: counted
        character(9) :: state
        logical :: used(size(tables%rung))
        integer :: i, k, n
        used = tables%rung%chain /= ''
        call head('Evidence for the models of a predicted discharge')
        print '(a)', 'Every model on the way from launched power and fuel to fusion power and loads has ' &
            //'to pass four rungs. [Rules](https://github.com/itpplasma/milca/blob/main/docs/' &
            //'verification-chain.md#evidence-of-a-predicted-discharge).', '', &
            '| Rung | Evidence |', '|---|---|', &
            '| a | exact limits, conservation |', '| b | a second model of MILCA |', &
            '| c | other codes, run by us or published |', '| d | measurements |', '', &
            '| State | Meaning |', '|---|---|', &
            '| verified | difference found and explained at most 1 % |', &
            '| accepted | difference inside the stated errors, with known cause |', &
            '| undecided | errors of one side not stated, or above 1 % without cause. No agreement |', &
            '| open | difference larger than the stated errors |', &
            '| blocked | cannot be done, reason given |', '| missing | no comparison, what it needs is given |', '', &
            'The worst comparison decides a rung. Passed are verified and accepted. All differences are relative.'
        print '(a)', '', '## Gaps', '', '| Link | Model | Rung | State | Found or needed |', '|---|---|---|---|---|'
        do n = 1, 4
            do i = 1, size(chain_links)
                do k = 1, size(tables%rung)
                    if (tables%rung(k)%chain /= chain_links(i)) cycle
                    call print_gaps(k, trim(states(n)))
                end do
            end do
        end do
        print '(a)', '', '## State', '', 'Number: largest difference among the comparisons that decide the state, with a link to ' &
            //'them.', '', '| Link | Model | a | b | c | d | passed |', &
            '|---|---|---|---|---|---|---|'
        do i = 1, size(chain_links)
            do k = 1, size(tables%rung)
                if (tables%rung(k)%chain /= chain_links(i)) cycle
                print '(a)', '| '//trim(chain_links(i))//' | '//trim(tables%rung(k)%label) &
                    //row_of(k)
            end do
        end do
        n = 0
        do k = 1, size(used)
            if (.not. used(k)) cycle
            do i = 1, size(steps)
                state = tables%step_status(tables%rung(k)%name, steps(i))
                if (passed(state)) n = n + 1
            end do
        end do
        write (counted, '(i0, a, i0)') n, ' of ', count(used)*size(steps)
        print '(a)', '', trim(counted)//' rungs are passed.'
        print '(a)', '', '## Comparisons', '', 'Comparisons of two models are on the page [models ' &
            //'that check each other](verification.md).', '', &
            '| Model | Against | Quantity | Found | Stated errors, model and reference | State | ' &
            //'Cause or reason | Shared, not checked | Source |', '|---|---|---|---|---|---|---|---|---|'
        do i = 1, size(chain_links)
            do k = 1, size(tables%evidence)
                associate (e => tables%evidence(k))
                    if (tables%rung(findloc(tables%rung%name == e%rung, .true., 1))%chain &
                        /= chain_links(i) .or. e%needed /= '') cycle
                    print '(a)', '| '//rung_label(e%rung)//' | '//trim(e%against)//' | ' &
                        //trim(e%quantity)//' | '//found(e)//' | '//stated(e)//' | '//e%status() &
                        //' | '//trim(e%cause)//trim(e%blocked)//' | '//trim(e%shared)//' | ' &
                        //source(e)//' |'
                end associate
            end do
        end do
    end subroutine print_confidence

    subroutine print_gaps(k, state)
        !! Lines of model k for the rungs in this state
        integer, intent(in) :: k
        character(*), intent(in) :: state
        character(:), allocatable :: text
        integer :: i, j
        do i = 1, size(steps)
            if (tables%step_status(tables%rung(k)%name, steps(i)) /= state) cycle
            text = ''
            do j = 1, size(tables%evidence)
                associate (e => tables%evidence(j))
                    if (e%rung /= tables%rung(k)%name .or. e%step /= steps(i)) cycle
                    if (e%status() /= state) cycle
                    if (text /= '') text = text//'. '
                    text = text//trim(e%against)//': '
                    if (e%blocked//e%needed /= '') then
                        text = text//trim(e%blocked)//trim(e%needed)
                    else
                        text = text//found(e)//' in '//trim(e%quantity)
                    end if
                end associate
            end do
            do j = 1, size(tables%pair)
                associate (p => tables%pair(j))
                    if (p%first /= tables%rung(k)%name .and. p%second /= tables%rung(k)%name) cycle
                    if (p%status() /= state .or. step_of(p) /= i) cycle
                    if (text /= '') text = text//'. '
                    text = text//rung_label(merge(p%second, p%first, &
                        p%first == tables%rung(k)%name))//': '//share(p%deviation)//' in ' &
                        //trim(p%quantity)
                end associate
            end do
            if (state == 'missing' .and. i == 2) text = trim(tables%rung(k)%gap)
            print '(a)', '| '//trim(tables%rung(k)%chain)//' | '//trim(tables%rung(k)%label) &
                //' | '//letter(i)//' | '//state//' | '//text//' |'
        end do
    end subroutine print_gaps

    integer function step_of(p) result(step)
        type(pair_t), intent(in) :: p
        step = 2
        if (any((tables%rung%name == p%first .or. tables%rung%name == p%second) &
            .and. tables%rung%level == 'exact')) step = 1
    end function step_of

    pure character function letter(i)
        integer, intent(in) :: i
        letter = 'abcd'(i:i)
    end function letter

    pure logical function passed(state)
        character(*), intent(in) :: state
        passed = state == 'verified' .or. state == 'accepted'
    end function passed

    function row_of(k) result(text)
        integer, intent(in) :: k
        character(:), allocatable :: text
        character(9) :: state
        character(8) :: counted
        integer :: i, n
        text = ''; n = 0
        do i = 1, size(steps)
            state = tables%step_status(tables%rung(k)%name, steps(i))
            text = text//' | '//cell(k, i, trim(state))
            if (passed(state)) n = n + 1
        end do
        write (counted, '(i0, a, i0)') n, '/', size(steps)
        text = text//' | '//trim(counted)//' |'
    end function row_of

    function cell(k, i, state) result(text)
        !! State of model k at rung i with the largest difference of the comparisons in this state
        integer, intent(in) :: k, i
        character(*), intent(in) :: state
        character(:), allocatable :: text
        real(dp) :: largest
        integer :: j
        text = state; largest = -1
        do j = 1, size(tables%pair)
            associate (p => tables%pair(j))
                if (p%first /= tables%rung(k)%name .and. p%second /= tables%rung(k)%name) cycle
                if (p%status() /= state .or. step_of(p) /= i .or. p%deviation <= largest) cycle
                largest = p%deviation
                text = '['//state//' '//share(largest)//'](verification.md#' &
                    //anchor(field_title(field_of(p)))//')'
            end associate
        end do
        do j = 1, size(tables%evidence)
            associate (e => tables%evidence(j))
                if (e%rung /= tables%rung(k)%name .or. e%step /= steps(i)) cycle
                if (e%status() /= state .or. e%deviation <= largest) cycle
                largest = e%deviation
                text = state//' '//share(largest)
                if (e%link /= '') text = '['//text//'](https://github.com/itpplasma/milca/blob/main/' &
                    //trim(e%link)//')'
            end associate
        end do
    end function cell

    pure function anchor(title) result(text)
        !! Name of a heading in a link: lower case, hyphens for blanks, no punctuation
        character(*), intent(in) :: title
        character(:), allocatable :: text
        integer :: i
        text = ''
        do i = 1, len_trim(title)
            select case (title(i:i))
            case ('A':'Z'); text = text//achar(iachar(title(i:i)) + 32)
            case (' '); text = text//'-'
            case ('a':'z', '0':'9', '-'); text = text//title(i:i)
            end select
        end do
    end function anchor

    function found(e) result(text)
        type(evidence_t), intent(in) :: e
        character(:), allocatable :: text
        text = '-'
        if (e%deviation >= 0) text = share(e%deviation)
    end function found

    function stated(e) result(text)
        type(evidence_t), intent(in) :: e
        character(:), allocatable :: text
        text = part(e%error(1))//', '//part(e%error(2))
        if (e%blocked /= '') text = '-'
    end function stated

    function part(x) result(text)
        real(dp), intent(in) :: x
        character(:), allocatable :: text
        text = 'not stated'
        if (x >= 0) text = share(x)
    end function part

    function source(e) result(text)
        type(evidence_t), intent(in) :: e
        character(:), allocatable :: text
        integer :: k
        text = ''
        if (e%link /= '') text = '[page](https://github.com/itpplasma/milca/blob/main/'//trim(e%link)//')'
        do k = 1, max_ranges
            if (e%test(k) /= '') text = text//' `'//trim(e%test(k))//'`'
        end do
        text = trim(adjustl(text))
    end function source

    subroutine print_chain(field, device)
        !! Models of the field and the lines between them. device: blank for both
        character(*), intent(in) :: field, device
        character(24), parameter :: title(size(levels)) = [character(24) :: 'exact solutions', &
            'first principles', 'reduced models', 'empirical laws']
        character(24), parameter :: colour(4) = [character(24) :: '#2e7d4f', '#c99a00', '#888888', &
            '#b5452c']
        character(9), parameter :: verdict(4) = [character(9) :: 'verified', 'accepted', &
            'undecided', 'open']
        logical :: line(size(tables%pair)), box(size(tables%rung))
        integer :: i, k, count_lines
        character(8) :: number_text
        do k = 1, size(line)
            line(k) = field_of(tables%pair(k)) == field &
                .and. holds(tables%pair(k)%configuration, device)
        end do
        do i = 1, size(box)
            associate (r => tables%rung(i))
                box(i) = any(line .and. (tables%pair%first == r%name &
                    .or. tables%pair%second == r%name)) &
                    .or. (r%field == field .and. holds(r%configuration, device) &
                    .and. lonely(r%name))
            end associate
        end do
        if (.not. any(box)) return
        if (device == 'tokamak') print '(a)', '', '### Tokamak'
        if (device == 'stellarator') print '(a)', '', '### Stellarator'
        print '(a)', '', '```mermaid', 'flowchart TB', &
            '    classDef default fill:#ffffff,stroke:#777777,color:#111111', &
            '    classDef lonely fill:#ffffff,stroke:#b5452c,stroke-dasharray:4 4,color:#111111'
        do k = 1, size(levels)
            if (.not. any(box .and. tables%rung%level == levels(k))) cycle
            print '(a)', '    subgraph '//trim(levels(k))//'["'//trim(title(k))//'"]'
            do i = 1, size(box)
                associate (r => tables%rung(i))
                    if (box(i) .and. r%level == levels(k)) print '(a)', '        ' &
                        //trim(r%name)//'["'//trim(r%label)//'"]' &
                        //trim(merge(':::lonely', '         ', lonely(r%name)))
                end associate
            end do
            print '(a)', '    end'
        end do
        count_lines = 0
        do k = 1, size(line)
            if (.not. line(k)) cycle
            associate (p => tables%pair(k))
                print '(a)', '    '//trim(p%first)//' ---|"'//share(p%deviation)//'"| ' &
                    //trim(p%second)
                write (number_text, '(i0)') count_lines
                print '(a)', '    linkStyle '//trim(number_text)//' stroke:' &
                    //trim(colour(findloc(verdict == p%status(), .true., 1)))//',stroke-width:3px'
            end associate
            count_lines = count_lines + 1
        end do
        print '(a)', '```'
    end subroutine print_chain

    pure logical function holds(configuration, device)
        character(*), intent(in) :: configuration, device
        holds = device == '' .or. configuration == 'both' .or. configuration == 'symmetric' &
            .or. configuration == device
    end function holds

    pure logical function lonely(name)
        character(*), intent(in) :: name
        lonely = .not. any(tables%pair%first == name .or. tables%pair%second == name)
    end function lonely

    elemental function field_of(p) result(field)
        type(pair_t), intent(in) :: p
        character(len(tables%rung%field)) :: field
        field = tables%rung(findloc(tables%rung%name == p%first, .true., 1))%field
    end function field_of

    function field_title(field) result(text)
        character(*), intent(in) :: field
        character(:), allocatable :: text
        select case (field)
        case ('equilibrium'); text = 'Equilibrium'
        case ('stability'); text = 'Stability'
        case ('islands'); text = 'Islands and nonlinear magnetohydrodynamics'
        case ('neoclassical'); text = 'Collisional transport and orbits'
        case ('turbulence'); text = 'Turbulence and confinement'
        case ('waves'); text = 'Waves'
        case ('fast'); text = 'Fast particles'
        case ('edge'); text = 'Edge and wall'
        case ('burn'); text = 'Burn and power balance'
        case ('disruption'); text = 'Disruptions'
        case ('engineering'); text = 'Coils, blanket and power plant'
        case default; text = 'Foundations and other fields of physics'
        end select
    end function field_title

    function rung_label(name) result(text)
        character(*), intent(in) :: name
        character(:), allocatable :: text
        text = trim(tables%rung(findloc(tables%rung%name == name, .true., 1))%label)
    end function rung_label

    function ranges(p) result(text)
        type(pair_t), intent(in) :: p
        character(:), allocatable :: text
        integer :: k
        text = ''
        do k = 1, max_ranges
            if (p%parameter(k) == '') cycle
            if (k > 1) text = text//', '
            text = text//math(p%parameter(k))//' '//math(number(p%range_lo(k)))
            if (p%range_hi(k) > p%range_lo(k)) text = text//' to '//math(number(p%range_hi(k)))
        end do
    end function ranges

    function reason(p) result(text)
        type(pair_t), intent(in) :: p
        character(:), allocatable :: text
        text = trim(p%term)
        if (p%kind == 'equations') text = 'none, equal equations'
        if (p%cause /= '') text = text//'. Cause: '//trim(p%cause)
    end function reason

    function tests(p) result(text)
        type(pair_t), intent(in) :: p
        character(:), allocatable :: text
        integer :: k
        text = '`'//trim(p%test(1))//'`'
        do k = 2, max_ranges
            if (p%test(k) /= '') text = text//' `'//trim(p%test(k))//'`'
        end do
    end function tests

    function share(x) result(text)
        !! In percent, small numbers with an exponent
        real(dp), intent(in) :: x
        character(:), allocatable :: text
        character(16) :: buffer
        integer :: power
        if (x >= 1.0e-3_dp) then
            write (buffer, '(f0.1)') 100*x
            if (x >= 0.0995_dp) write (buffer, '(i0)') nint(100*x)
            text = trim(buffer)//' %'
            if (text(1:1) == '.') text = '0'//text
        else if (x > 0) then
            power = floor(log10(x) + 1.0e-9_dp)
            write (buffer, '(i0, a, i0)') nint(x/10.0_dp**power), 'e', power
            text = trim(buffer)
        else
            text = '0'
        end if
    end function share

    function dash(x) result(text)
        real(dp), intent(in) :: x
        character(:), allocatable :: text
        text = '-'
        if (x > 0) text = math(number(x))
    end function dash
end program plasma_tables
