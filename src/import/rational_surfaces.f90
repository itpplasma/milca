module milca_rational_surfaces
    !! Rational surfaces of a solved equilibrium with the derivatives of their positions, the
    !! saturated islands on them, and both along a sequence of states
    !! (docs/steady-plasma.md, "Rational surfaces and islands").
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t
    use milca_spline_fourier_free_boundary, only: sf_vacuum_t
    use milca_spline_fourier_sensitivity, only: sf_linear_t, sf_data_t
    use milca_spline_fourier_surfaces, only: sf_surfaces_t, sf_to_surfaces, sf_profile_basis
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_set
    use milca_flux_chart, only: flux_point_t
    use milca_flux_sfl, only: sfl_flux_t, sfl_flux_init, SFL_BOOZER
    use milca_ideal_families, only: family_harmonics
    use milca_bootstrap_current, only: bootstrap_plasma_t, bootstrap_surface_t, &
        bootstrap_chart_surfaces, bootstrap_parallel
    use milca_island_width, only: saturated_island_t, saturated_islands, ISLAND_OK, &
        ISLAND_IDEAL_UNSTABLE
    use milca_state_stability, only: state_slope_t, state_slopes
    implicit none
    private
    public :: rational_surface_t, rational_state_t, island_input_t, rational_surfaces, &
        rational_islands, follow_surfaces

    type :: rational_surface_t
        !> m iota + n = 0 for exp(i(m theta + n phi)), m > 0
        integer :: m = 0, n = 0
        !> Number that a surface keeps along a sequence, 0 before follow_surfaces
        integer :: track = 0
        !> Toroidal flux over that of the edge, and d iota/ds
        real(dp) :: s = 0, shear = 0
        !> Derivatives of s (state_slope_t)
        type(state_slope_t) :: slope
        !> Full width of the saturated island in rho = sqrt(s) and its range, -1 without an answer,
        !! and the width from which it grows
        real(dp) :: width = -1, range(2) = -1, seed = 0
        logical :: overlapping = .false., narrow = .false.
        !> Derivatives of width in the logarithms of pressure, current and flux at given ratio of
        !! bootstrap current and field, and their errors
        real(dp) :: width_ln(3) = 0, width_ln_error(3) = 0
    end type rational_surface_t

    type :: rational_state_t
        real(dp) :: iota_axis = 0, iota_edge = 0
        type(rational_surface_t), allocatable :: surface(:)
    end type rational_state_t

    !> Resolution and plasma of saturated_islands
    type :: island_input_t
        !> Toroidal numbers n + k nfp, |k| <= sidebands, harmonics m beside the resonant ones
        integer :: sidebands = 0, margin = 5
        !> Radial cells, width in rho of the relaxed shells, harmonics m and n/nfp of the
        !! Boozer angles, 0 for n/nfp in a tokamak
        integer :: cells = 16, boozer(2) = [24, 0]
        real(dp) :: shell = 0.01_dp
        !> Heat diffusivity across over along the field
        real(dp) :: conduction = 0
        !> Plasma of the bootstrap current, none without a density
        type(bootstrap_plasma_t) :: plasma
        !> Derivatives of the widths
        logical :: slopes = .true.
    end type island_input_t

    real(dp), parameter :: mu0 = 16e-7_dp*atan(1.0_dp), twopi = 8*atan(1.0_dp)
    integer, parameter :: ns = 201, nodes = 40
contains
    subroutine rational_surfaces(map, n, m_max, found, status, linear, vac)
        !! Surfaces with m iota = -n or n for the toroidal numbers n(:) > 0 and m <= m_max, from the
        !! axis outwards. Of the same surface in several n that with the lowest. linear: of map, for
        !! the derivatives of s, with the exterior vac in free boundary.
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: n(:), m_max
        type(rational_state_t), intent(out) :: found
        integer, intent(out) :: status
        type(sf_linear_t), intent(inout), optional :: linear
        type(sf_vacuum_t), intent(inout), optional :: vac
        integer, parameter :: samples = 400
        real(dp), allocatable :: x(:)
        type(rational_surface_t) :: one
        real(dp) :: left, right, at, slope, before, other, unused
        integer :: i, j, k, m, side
        status = 0
        allocate (found%surface(0))
        call iota_at(0.0_dp, found%iota_axis); call iota_at(1.0_dp, found%iota_edge)
        ! Between two points iota is monotonic: those where its slope vanishes are among them
        x = [0.0_dp]
        call iota_at(0.0_dp, other, before)
        do i = 1, samples
            right = i/real(samples, dp)
            call iota_at(right, other, slope)
            if (before*slope < 0) then
                left = (i - 1)/real(samples, dp); at = right
                do j = 1, 60
                    unused = (left + at)/2
                    call iota_at(unused, other, slope)
                    if (before*slope > 0) then
                        left = unused
                    else
                        at = unused
                    end if
                end do
                x = [x, at]
                call iota_at(right, other, slope)
            end if
            x = [x, right]; before = slope
        end do
        do i = 2, size(x)
            do k = 1, size(n)
                do m = 1, m_max
                    if (repeated(m, n(k))) cycle
                    do side = -1, 1, 2
                        call root(x(i - 1), x(i), m, side*n(k), one%s)
                        if (one%s < 0) cycle
                        one%m = m; one%n = side*n(k)
                        call iota_at(one%s, other, one%shear)
                        found%surface = [found%surface, one]
                    end do
                end do
            end do
        end do
        call sort(found%surface)
        if (.not. present(linear)) return
        do i = 1, size(found%surface)
            call position_slope(linear, found%surface(i), status, vac)
            if (status /= 0) return
        end do
    contains
        subroutine iota_at(s, iota, slope)
            real(dp), intent(in) :: s
            real(dp), intent(out) :: iota
            real(dp), intent(out), optional :: slope
            real(dp) :: pressure, integral
            call map%profile%evaluate(s, iota, pressure, integral, iota_slope=slope)
        end subroutine iota_at

        logical function repeated(m, n_of)
            integer, intent(in) :: m, n_of
            integer :: d
            repeated = .false.
            do d = 2, min(m, n_of)
                if (mod(m, d) == 0 .and. mod(n_of, d) == 0 .and. any(n == n_of/d)) repeated = .true.
            end do
        end function repeated

        subroutine root(from, to, m, n, s)
            ! s in (from, to], -1 without one or where iota jumps over the value
            real(dp), intent(in) :: from, to
            integer, intent(in) :: m, n
            real(dp), intent(out) :: s
            real(dp) :: a, b, fa, fb, f
            integer :: i
            a = from; b = to; s = -1
            call iota_at(a, fa); call iota_at(b, fb)
            fa = m*fa + n; fb = m*fb + n
            if (abs(fa) <= 0) return
            if (fa*fb > 0) return
            do i = 1, 60
                s = (a + b)/2
                call iota_at(s, f); f = m*f + n
                if (f*fa > 0) then
                    a = s
                else
                    b = s
                end if
            end do
            call iota_at(a, fa); call iota_at(b, fb)
            if (abs(fb - fa)*m > 1e-9_dp*abs(n)) s = -1
        end subroutine root
    end subroutine rational_surfaces

    subroutine position_slope(linear, surface, status, vac)
        ! iota(s, data) is held, so ds = -d iota/iota'. The adjoint of iota at s gives all of them
        type(sf_linear_t), intent(inout) :: linear
        type(rational_surface_t), intent(inout) :: surface
        integer, intent(out) :: status
        type(sf_vacuum_t), intent(inout), optional :: vac
        type(sf_data_t) :: data
        real(dp), allocatable :: iota(:, :), pressure(:, :), y(:, :, :)
        allocate (y, mold=linear%map%y)
        y = 0
        call sf_profile_basis(linear%map%profile, [surface%s], iota, pressure)
        data%iota = -iota(1, :)/surface%shear
        data%pressure = 0*pressure(1, :)
        allocate (data%edge(linear%map%nmode, 2), source=0.0_dp)
        call linear%adjoint(y, data, status)
        if (status /= 0) return
        call state_slopes(linear%map, data, surface%slope, status, vac)
    end subroutine position_slope

    subroutine rational_islands(map, input, found, reason, linear)
        !! Widths of the saturated islands on the surfaces of found. Each toroidal number is a
        !! family of its own. linear: of map with a fixed boundary, for the derivatives.
        type(sf_map_t), intent(in) :: map
        type(island_input_t), intent(in) :: input
        type(rational_state_t), intent(inout) :: found
        character(:), allocatable, intent(out) :: reason
        type(sf_linear_t), intent(inout), optional :: linear
        real(dp), parameter :: step = 1e-3_dp
        type(sf_surfaces_t) :: base, change
        type(sf_map_t) :: response
        type(sf_data_t) :: data
        type(saturated_island_t), allocatable :: islands(:)
        integer, allocatable :: m(:), n(:), at(:)
        real(dp), allocatable :: value(:, :), slope(:, :), current(:)
        real(dp) :: lowest, highest, flux
        integer :: k, i, j, family, parameter, status
        integer, parameter :: shift(4) = [-2, -1, 1, 2]
        logical :: differentiate
        reason = ''
        if (size(found%surface) == 0) return
        if (allocated(map%hot)) then
            reason = 'islands need an isotropic pressure'
            return
        end if
        differentiate = present(linear) .and. input%slopes
        call sf_to_surfaces(map, ns, base)
        lowest = minval(base%iota); highest = maxval(base%iota)
        do family = minval(abs(found%surface%n)), maxval(abs(found%surface%n))
            at = pack([(k, k=1, size(found%surface))], abs(found%surface%n) == family)
            if (size(at) == 0) cycle
            call family_harmonics(map%nfp, family, input%sidebands, lowest, highest, input%margin, &
                200, m, n, status)
            if (status /= 0) then
                reason = 'islands: iota changes its sign'
                return
            end if
            if (allocated(current)) deallocate (current)
            call widths(0.0_dp, change, islands, status)
            if (status == ISLAND_IDEAL_UNSTABLE) then
                reason = 'islands: ideally unstable with its resonances shielded'
                return
            end if
            if (status /= ISLAND_OK) then
                reason = 'islands: no solution'
                return
            end if
            do i = 1, size(at)
                associate (o => found%surface(at(i)))
                    k = closest(islands, o)
                    if (k == 0) cycle
                    o%width = islands(k)%width; o%range = islands(k)%range; o%seed = islands(k)%seed
                    o%overlapping = islands(k)%overlapping; o%narrow = islands(k)%narrow
                end associate
            end do
            if (.not. differentiate) cycle
            allocate (value(size(at), 4))
            do parameter = 1, 3
                call direction(linear%map, parameter, data)
                call linear%tangent(data, response, status)
                if (status /= 0) then
                    reason = 'islands: change of the state'
                    return
                end if
                call sf_to_surfaces(response, ns, change); flux = response%phiedge
                do j = 1, 4
                    call widths(shift(j)*step, change, islands, status)
                    if (status /= ISLAND_OK) then
                        reason = 'islands: derivative of the width'
                        return
                    end if
                    do i = 1, size(at)
                        k = closest(islands, found%surface(at(i)))
                        value(i, j) = -1
                        if (k > 0) value(i, j) = islands(k)%width
                    end do
                end do
                slope = reshape([(value(:, 3) - value(:, 2))/(2*step), &
                    (value(:, 4) - value(:, 1))/(4*step)], [size(at), 2])
                do i = 1, size(at)
                    found%surface(at(i))%width_ln(parameter) = (4*slope(i, 1) - slope(i, 2))/3
                    found%surface(at(i))%width_ln_error(parameter) = abs(slope(i, 1) - slope(i, 2))
                end do
            end do
            deallocate (value)
        end do
    contains
        subroutine widths(h, change, islands, status)
            ! Islands of the state displaced by h times change
            real(dp), intent(in) :: h
            type(sf_surfaces_t), intent(in) :: change
            type(saturated_island_t), allocatable, intent(out) :: islands(:)
            integer, intent(out) :: status
            type(vmec_flux_t) :: eq
            type(sfl_flux_t) :: chart
            type(bootstrap_surface_t), allocatable :: surfaces(:)
            type(sf_surfaces_t) :: now
            real(dp) :: rho(0:nodes), psi
            integer :: angles(2), i
            now = base; psi = map%phiedge
            if (abs(h) > 0) then
                now%c = now%c + h*change%c; now%iota = now%iota + h*change%iota
                now%pres = now%pres + h*change%pres; psi = psi + h*flux
            end if
            call vmec_flux_set(eq, map%nfp, real(map%m, dp), real(map%n*map%nfp, dp), now%c, &
                now%iota, now%pres, -psi/twopi, map%odd)
            associate (b => input%boozer)
                call sfl_flux_init(chart, eq, SFL_BOOZER, map%nfp, 101, b(1), b(2), 4*b(1) + 8, &
                    4*b(2) + 1, status)
                if (status /= 0) return
                angles = [4*maxval(abs(m)) + 8, &
                    merge(1, 8*(b(2) + input%sidebands) + 8, b(2) == 0)]
                if (.not. allocated(current)) then
                    allocate (current(0:nodes), source=0.0_dp)
                    if (allocated(input%plasma%density) .or. allocated(input%plasma%knots)) then
                        rho = [(max(i/real(nodes, dp), 1e-3_dp), i=0, nodes)]
                        call bootstrap_chart_surfaces(eq, map%nfp, 1.0_dp, rho, 64, &
                            merge(1, 64, b(2) == 0), surfaces, status)
                        if (status /= 0) return
                        current = mu0*bootstrap_parallel(surfaces, input%plasma, map%nfp)/surfaces%b2
                        ! The trapped fraction vanishes on the axis, the formula has no limit there
                        current(0) = 0
                    end if
                end if
            end associate
            call saturated_islands(chart, map%nfp, m, n, angles, input%cells, 1.0_dp, input%shell, &
                islands, status, aligned=.true., bootstrap=current, conduction=input%conduction)
        end subroutine widths
    end subroutine rational_islands

    integer function closest(islands, surface)
        ! The island with the resonance of surface, 0 without one
        type(saturated_island_t), intent(in) :: islands(:)
        type(rational_surface_t), intent(in) :: surface
        real(dp) :: distance
        integer :: k
        closest = 0; distance = 0.05_dp
        do k = 1, size(islands)
            if (islands(k)%m*surface%n /= islands(k)%n*surface%m) cycle
            if (abs(islands(k)%rho - sqrt(surface%s)) >= distance) cycle
            distance = abs(islands(k)%rho - sqrt(surface%s)); closest = k
        end do
    end function closest

    subroutine direction(map, parameter, data)
        ! Unit change of ln pressure, ln current (iota without a prescribed one) and ln flux
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: parameter
        type(sf_data_t), intent(out) :: data
        real(dp) :: scale(3)
        scale = merge(1.0_dp, 0.0_dp, [1, 2, 3] == parameter)
        allocate (data%edge(map%nmode, 2), source=0.0_dp)
        associate (p => map%profile)
            if (allocated(p%pressure_values)) then
                data%pressure = scale(1)*[p%pressure_values, p%pressure_slopes]
            else
                data%pressure = scale(1)*p%pressure
            end if
            if (allocated(p%iota_values)) then
                data%iota = [p%iota_values, p%iota_slopes]
            else
                data%iota = p%iota
            end if
            if (allocated(map%current_target)) then
                data%current = scale(2)*map%current_target; data%iota = 0*data%iota
            else
                data%iota = scale(2)*data%iota
            end if
        end associate
        data%phiedge = scale(3)*map%phiedge
    end subroutine direction

    subroutine follow_surfaces(before, now, last, events)
        !! Gives the surfaces of now the tracks of those of before. Two surfaces with the same m and n
        !! next to each other have shear of opposite sign and cannot pass each other, so
        !! each sign keeps its order. last: highest track in use, raised for new surfaces. events:
        !! one line for each surface that came or went.
        type(rational_state_t), intent(in) :: before
        type(rational_state_t), intent(inout) :: now
        integer, intent(inout) :: last
        character(:), allocatable, intent(out) :: events(:)
        integer, allocatable :: old(:), new(:)
        logical :: kept(size(before%surface)), is_new(size(now%surface))
        integer :: i, sense
        allocate (character(96) :: events(0))
        now%surface%track = 0; kept = .false.
        do i = 1, size(now%surface)
            if (now%surface(i)%track /= 0) cycle
            do sense = -1, 1, 2
                old = members(before%surface, now%surface(i), sense)
                new = members(now%surface, now%surface(i), sense)
                call in_order(old, new)
            end do
        end do
        is_new = now%surface%track == 0
        do i = 1, size(now%surface)
            if (.not. is_new(i)) cycle
            last = last + 1; now%surface(i)%track = last
            events = [character(96) :: events, text('new', now%surface, i, is_new)]
        end do
        do i = 1, size(before%surface)
            if (.not. kept(i)) events = [character(96) :: events, &
                text('gone', before%surface, i, .not. kept)]
        end do
    contains
        subroutine in_order(old, new)
            ! Pairs of old and new in order with the smallest sum of distances
            integer, intent(in) :: old(:), new(:)
            real(dp) :: cost(0:size(old), 0:size(new)), paired
            integer :: a, b
            cost = 0
            ! A pair is worth more than any distance
            do a = 1, size(old)
                do b = 1, size(new)
                    paired = cost(a - 1, b - 1) - 2 + distance(old(a), new(b))
                    cost(a, b) = min(paired, cost(a - 1, b), cost(a, b - 1))
                end do
            end do
            a = size(old); b = size(new)
            do while (a > 0 .and. b > 0)
                if (cost(a, b) >= cost(a - 1, b)) then
                    a = a - 1
                else if (cost(a, b) >= cost(a, b - 1)) then
                    b = b - 1
                else
                    now%surface(new(b))%track = before%surface(old(a))%track
                    kept(old(a)) = .true.
                    a = a - 1; b = b - 1
                end if
            end do
        end subroutine in_order

        real(dp) function distance(a, b)
            integer, intent(in) :: a, b
            distance = abs(before%surface(a)%s - now%surface(b)%s)
        end function distance

        function text(what, list, i, single) result(line)
            ! Where iota on the axis or at the edge passed the value, the surface went through there
            character(*), intent(in) :: what
            type(rational_surface_t), intent(in) :: list(:)
            integer, intent(in) :: i
            logical, intent(in) :: single(:)
            character(96) :: line
            character(24) :: place
            integer, allocatable :: others(:)
            integer :: k
            others = pack([(k, k=1, size(list))], single .and. list%m == list(i)%m .and. &
                list%n == list(i)%n)
            place = 'extremum of iota'
            if (passed(list(i), before%iota_edge, now%iota_edge) .and. i == others(size(others))) &
                place = 'edge'
            if (passed(list(i), before%iota_axis, now%iota_axis) .and. i == others(1) .and. &
                .not. (place == 'edge' .and. list(i)%s > 0.5_dp)) place = 'axis'
            write (line, '(a, i0, 2a, i0, a, i0, a, f7.4, 2a)') 'surface ', list(i)%track, ' '//what, &
                ': m ', list(i)%m, ', n ', list(i)%n, ', s ', list(i)%s, ', at the ', trim(place)
        end function text

        logical function passed(one, first, second)
            type(rational_surface_t), intent(in) :: one
            real(dp), intent(in) :: first, second
            passed = (one%m*first + one%n)*(one%m*second + one%n) <= 0
        end function passed
    end subroutine follow_surfaces

    pure function members(list, like, sense) result(at)
        type(rational_surface_t), intent(in) :: list(:), like
        integer, intent(in) :: sense
        integer, allocatable :: at(:)
        integer :: k
        at = pack([(k, k=1, size(list))], list%m == like%m .and. list%n == like%n .and. &
            sense*list%shear > 0)
    end function members

    subroutine sort(list)
        type(rational_surface_t), intent(inout) :: list(:)
        type(rational_surface_t) :: one
        integer :: i, k
        do i = 2, size(list)
            one = list(i)
            k = i - 1
            do while (k > 0)
                if (list(k)%s <= one%s) exit
                list(k + 1) = list(k); k = k - 1
            end do
            list(k + 1) = one
        end do
    end subroutine sort
end module milca_rational_surfaces
