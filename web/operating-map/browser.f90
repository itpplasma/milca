!> Interface of milca_operating_map for the browser. The case is read from case.nml and the
!> tables from knowledge/. delta holds the changes of the logarithms of all quantities.
module operating_map_browser
    use, intrinsic :: iso_c_binding, only: c_char, c_double, c_int
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use fortnum_rng, only: rng_t, rng_seed
    use fortnum_status, only: fortnum_status_t
    use milca_chain_case, only: chain_case_t
    use milca_model_chain, only: NODE_GIVEN
    use milca_operating_map, only: limit_t, map_input, map_options_t, moments_t, operating_t, &
        operating_map_t
    implicit none
    private
    public :: map_open, map_sizes, map_names, map_nodes, map_change, map_grid, map_states, map_best, map_draw

    integer, parameter, public :: STATE_SIZE = 13, MOST_STATES = 8, NAME_SIZE = 80
    type(operating_map_t), save, target :: map, coarse, moved
    type(chain_case_t), save :: input
    type(rng_t), save :: random
    character(:), allocatable, save :: message

contains

    subroutine map_open(status) bind(C, name='milca_map_open')
        integer(c_int), intent(out) :: status !! 0 on success, otherwise map_names(0, 0) tells
        type(map_options_t) :: options
        type(limit_t), allocatable :: limit(:)
        status = 1
        call input%read('case.nml')
        message = input%message
        if (message /= '') return
        call map_input('case.nml', options, limit, message)
        if (message /= '') return
        call map%init('knowledge', input, options, limit)
        message = map%message
        if (message == '') status = 0
    end subroutine map_open

    subroutine map_sizes(nodes, limits, options) bind(C, name='milca_map_sizes')
        integer(c_int), intent(out) :: nodes, limits
        real(c_double), intent(out) :: options(6)
            !! range of the density over that of the case and of the temperature [keV], gain and
            !! heating [MW] of the design
        nodes = size(map%middle); limits = size(map%limit)
        options = [map%options%density, map%options%temperature, map%options%design_gain, &
            map%options%design_heating]
    end subroutine map_sizes

    subroutine map_names(kind, k, text) bind(C, name='milca_map_names')
        !! kind 0: message, 1: name and 2: label of node k, 3: quantity and 4: bound of limit k
        integer(c_int), value, intent(in) :: kind, k
        character(kind=c_char), intent(out) :: text(NAME_SIZE)
        character(NAME_SIZE) :: line
        integer :: i
        line = ''
        select case (kind)
        case (0); line = message
        case (1); line = map%tables%quantity(map%chain%node(k)%quantity)%name
        case (2); line = map%tables%quantity(map%chain%node(k)%quantity)%label
        case (3); line = map%limit(k)%quantity
        case (4); line = map%limit(k)%bound
        end select
        do i = 1, NAME_SIZE
            text(i) = line(i:i)
        end do
    end subroutine map_names

    subroutine map_nodes(value, sigma, given) bind(C, name='milca_map_nodes')
        real(c_double), intent(out) :: value(size(map%middle)), sigma(size(map%middle))
        integer(c_int), intent(out) :: given(size(map%middle))
        integer :: k
        do k = 1, size(map%middle)
            value(k) = exp(map%middle(k))
            sigma(k) = map%chain%node(k)%sigma
            given(k) = merge(1, 0, map%chain%node(k)%kind == NODE_GIVEN)
        end do
    end subroutine map_nodes

    subroutine map_change(length, field, delta) bind(C, name='milca_map_change')
        !! Another size and field with the same shape and safety factor
        real(c_double), value, intent(in) :: length, field
        real(c_double), intent(out) :: delta(size(map%middle))
        delta = map%scaled(length, field)
    end subroutine map_change

    subroutine map_grid(delta, nn, nt, density, temperature, values, used) bind(C, name='milca_map_grid')
        real(c_double), intent(in) :: delta(size(map%middle))
        integer(c_int), value, intent(in) :: nn, nt
        real(c_double), intent(in) :: density(nn), temperature(nt) !! [m^-3], [keV]
        real(c_double), intent(out) :: values(2, nn, nt)
            !! external heating and fusion power [MW], negative without a state
        real(c_double), intent(out) :: used(size(map%limit), nn, nt)
        real(dp), allocatable :: base(:)
        type(moments_t) :: m
        type(operating_t) :: op
        integer :: i, j
        base = map%base(delta)
        values = -1; used = 0
        do j = 1, nt
            call map%moments(base, temperature(j), m, .false.)
            do i = 1, nn
                call map%evaluate(base, density(i), temperature(j), m, op, .false.)
                if (.not. op%exists) cycle
                values(1, i, j) = op%needed; values(2, i, j) = op%fusion
                used(:, i, j) = op%used
            end do
        end do
    end subroutine map_grid

    subroutine map_states(delta, density, heating, count, values, used) bind(C, name='milca_map_states')
        !! All steady states at a density [m^-3] and heating [MW], from cold to hot
        real(c_double), intent(in) :: delta(size(map%middle))
        real(c_double), value, intent(in) :: density, heating
        integer(c_int), intent(out) :: count
        real(c_double), intent(out) :: values(STATE_SIZE, MOST_STATES), used(size(map%limit), MOST_STATES)
        type(operating_t), allocatable :: op(:)
        real(dp), allocatable :: base(:)
        integer :: k
        values = 0; used = 0
        base = map%base(delta)
        call map%states(base, density, heating, op, .true.)
        count = min(size(op), MOST_STATES)
        do k = 1, count
            call put(op(k), values(:, k), used(:, k))
        end do
        if (count > 0) call map%chain%widen(op(size(op))%y)
    end subroutine map_states

    subroutine map_best(delta, found, ignited, values, used) bind(C, name='milca_map_best')
        !! The range of the density moves with the change of the density, as in the program
        real(c_double), intent(in) :: delta(size(map%middle))
        integer(c_int), intent(out) :: found, ignited
        real(c_double), intent(out) :: values(STATE_SIZE), used(size(map%limit))
        type(operating_t) :: op
        real(dp), allocatable :: base(:)
        logical :: burns
        values = 0; used = 0
        base = map%base(delta)
        moved = map
        moved%options%density = map%options%density*exp(delta(map%position('density')))
        call moved%best(base, op, burns, 6)
        found = merge(1, 0, op%allowed); ignited = merge(1, 0, burns)
        if (op%exists) call put(op, values, used)
    end subroutine map_best

    subroutine map_draw(first, count, delta, density, heating, fusion) bind(C, name='milca_map_draw')
        !! Fusion power [MW] of the hot state with drawn errors of all inputs and relations, 0
        !! without a state. The draws are those of the program operating_map.
        integer(c_int), value, intent(in) :: first, count
        real(c_double), intent(in) :: delta(size(map%middle))
        real(c_double), value, intent(in) :: density, heating
        real(c_double), intent(out) :: fusion(count)
        type(operating_t), allocatable :: op(:)
        type(fortnum_status_t) :: status
        real(dp), allocatable :: errors(:), base(:)
        integer :: s
        if (first /= 0) then
            call rng_seed(random, 1_int64, status)
            coarse = map
            coarse%options%points = min([20, 32], map%options%points)
        end if
        allocate (errors(size(map%middle)))
        fusion = 0
        do s = 1, count
            call map%chain%draw(random, errors)
            base = coarse%base(delta + errors)
            call coarse%states(base, density, heating, op, .false.)
            if (size(op) > 0) fusion(s) = op(size(op))%fusion
        end do
    end subroutine map_draw

    subroutine put(op, values, used)
        type(operating_t), intent(in) :: op
        real(dp), intent(out) :: values(STATE_SIZE), used(:)
        values = [op%density, op%temperature, op%needed, op%fusion, op%energy, op%confinement, op%helium, &
            op%zeff, op%beta, op%bremsstrahlung, op%line, op%synchrotron, op%growth]
        used = op%used
    end subroutine put
end module operating_map_browser
