program plasma_tables
    !! Pages of the documentation from the tables in knowledge/ (doc/user/quantities/index.md):
    !!   plasma_tables PAGE [KNOWLEDGE_DIRECTORY]
    !! PAGE: a topic, `codes`, `models` or `literature`
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use milca_knowledge, only: knowledge_t, relation_t, topics, max_sources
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

    function dash(x) result(text)
        real(dp), intent(in) :: x
        character(:), allocatable :: text
        text = '-'
        if (x > 0) text = math(number(x))
    end function dash
end program plasma_tables
