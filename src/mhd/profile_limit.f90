module milca_profile_limit
    !! Largest density with a steady state of milca_profile_transport (docs/density-limit.md). The
    !! hot state is followed in the logarithm of a factor on the density by its arc length to the
    !! turning point, beyond which the radiation exceeds the heating of any profile.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use milca_profile_evolution, only: profile_content, profile_step
    use milca_profile_geometry, only: profile_geometry_t
    use milca_profile_transport, only: profile_model_t, profile_input_t, profile_state_t, &
        profile_solve, profile_fluxes, balances, inputs, rows, band, terms
    implicit none
    private
    public :: profile_limit_t, profile_limit, profile_dense

    !> None: steady up to the highest factor. Start: no steady state within a factor 64 below the
    !! input. Lost: the path ended without a turning point. Unstable: the state followed grows away
    integer, parameter, public :: LIMIT_FOUND = 0, LIMIT_NONE = 1, LIMIT_START = 2, LIMIT_LOST = 3, &
        LIMIT_UNSTABLE = 4

    type :: profile_limit_t
        integer :: status = LIMIT_START
        real(dp) :: factor = 0 !! density at the limit over that of the input
        !> The same where the radiation first equals the heating, so that no heat crosses the edge. 0 if
        !! that does not happen before the limit
        real(dp) :: dark = 0
        !> Factor at the first turning point. If it is below the limit, the plasma jumps there to a
        !! colder edge, still radiates less than its heating and is steady up to the limit
        real(dp) :: first = 0
        !> Derivatives of the logarithm of the density at the limit in the logarithms of the inputs
        !! and of the density of input%impurity
        real(dp) :: change(inputs) = 0, impurity = 0
        !> A density above the limit by the small part d is left after passage/sqrt(d) [s], if the
        !! plasma comes from far above the last steady state and ends far below
        real(dp) :: passage = 0
        type(profile_state_t) :: state !! at the limit, without derivatives
        type(profile_input_t) :: input
        integer :: steps = 0
        !> Factor and central T_e [eV] of the states on the way, those after the limit are unstable
        real(dp), allocatable :: path(:, :)
    end type profile_limit_t

    !> Point of the branch and its direction, with the unit length of norm
    type :: point_t
        real(dp), allocatable :: u(:), du(:)
        real(dp) :: scale = 0, dscale = 0
        real(dp) :: out = 0 !! heat through the edge [W]
    end type point_t

    !> Factorised derivatives of the balances in the unknowns next to the matrix itself
    type :: system_t
        real(dp), allocatable :: matrix(:, :), factor(:, :), by_density(:)
        integer, allocatable :: pivot(:)
    end type system_t

    interface
        subroutine dgbtrf(m, n, kl, ku, ab, ldab, ipiv, info)
            import :: dp
            integer, intent(in) :: m, n, kl, ku, ldab
            real(dp), intent(inout) :: ab(ldab, *)
            integer, intent(out) :: ipiv(*), info
        end subroutine dgbtrf
        subroutine dgbtrs(trans, n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
            import :: dp
            character, intent(in) :: trans
            integer, intent(in) :: n, kl, ku, nrhs, ldab, ipiv(*), ldb
            real(dp), intent(in) :: ab(ldab, *)
            real(dp), intent(inout) :: b(ldb, *)
            integer, intent(out) :: info
        end subroutine dgbtrs
    end interface
contains
    pure function profile_dense(input, factor) result(now)
        !! Input at another density of the same shape, with its particle source
        type(profile_input_t), intent(in) :: input
        real(dp), intent(in) :: factor
        type(profile_input_t) :: now
        now = input
        now%density(:) = factor*now%density; now%particles(:) = factor*now%particles
    end function profile_dense

    subroutine profile_limit(g, model, input, centre, limit, highest)
        !! centre: as for profile_solve. highest: factor on the density where the search ends
        type(profile_geometry_t), intent(in) :: g
        type(profile_model_t), intent(in) :: model
        type(profile_input_t), intent(in) :: input
        real(dp), intent(in) :: centre
        type(profile_limit_t), intent(out) :: limit
        real(dp), intent(in), optional :: highest
        integer, parameter :: most = 400
        real(dp), parameter :: longest = 0.3_dp, shortest = 1.0e-7_dp
        !> Density above a turning point at which the plasma is followed in time
        real(dp), parameter :: step = 1.0e-3_dp
        type(profile_state_t) :: state
        type(point_t) :: here, next, at
        type(system_t) :: s
        real(dp) :: length, top, factor
        integer :: m, k, tries
        logical :: ok
        m = 3*g%n
        top = 1.0e2_dp
        if (present(highest)) top = highest
        ! Above the limit the solver may find a cold plasma that the edge heats
        factor = 2; ok = .false.
        do k = 0, 6
            factor = factor/2
            call profile_solve(g, model, profile_dense(input, factor), centre, state)
            if (state%status /= 0) cycle
            here%u = reshape(state%u(:, :g%n - 1), [m]); here%scale = log(factor)
            here%out = surplus(here); ok = .true.
            if (here%out > 0) exit
        end do
        if (.not. ok) return
        allocate (here%du(m), source=0.0_dp)
        here%dscale = 1
        call direct(here, ok)
        limit%status = LIMIT_LOST
        allocate (limit%path(2, 0))
        length = 0.05_dp
        do k = 1, most
            limit%steps = k
            limit%path = reshape([limit%path, exp(here%scale), exp(here%u(1))], [2, k])
            if (here%scale > log(top)) then
                limit%status = LIMIT_NONE; limit%factor = exp(here%scale)
                return
            end if
            do
                call advance(here, length, next, tries, ok)
                if (ok) exit
                length = length/2
                if (length < shortest) return
            end do
            if (next%dscale > 0) then
                if (.not. limit%dark > 0) call dark(here, next)
                here = next
                if (tries <= 4) length = min(longest, 1.5_dp*length)
                cycle
            end if
            call root(here, length, next, .false., at, ok)
            if (.not. ok) return
            if (.not. limit%dark > 0) call dark(here, at)
            if (.not. limit%first > 0) limit%first = exp(at%scale)
            call jump(at, here, ok)
            if (.not. ok) exit
            length = 0.05_dp
        end do
        if (k <= most) call evaluate(at)
    contains
        real(dp) function dot(a, b)
            !! Product of the unknowns that makes the length independent of the cells
            real(dp), intent(in) :: a(m), b(m)
            dot = dot_product(a, b)/m
        end function dot

        subroutine linear(u, scale, r, ok, partial)
            !! Balances r at (u, scale) and the system s of their derivatives
            real(dp), intent(in) :: u(m), scale
            real(dp), intent(out) :: r(m)
            logical, intent(out) :: ok
            real(dp), intent(out), optional :: partial(m, inputs)
            type(profile_input_t) :: now
            real(dp) :: full(3, 0:g%n), residual(3, 0:g%n - 1), all(3, 0:g%n - 1, inputs)
            integer :: info
            integer, parameter :: density = 3
            now = profile_dense(input, exp(scale))
            full(:, :g%n - 1) = reshape(u, [3, g%n])
            full(:, g%n) = log([now%edge_te, now%edge_ti, now%density(g%n)])
            if (.not. allocated(s%matrix)) allocate (s%matrix(rows, m), s%pivot(m))
            call balances(g, model, now, full, residual, s%matrix, all)
            r = reshape(residual, [m]); s%by_density = reshape(all(:, :, density), [m])
            if (present(partial)) partial = reshape(all, [m, inputs])
            s%factor = s%matrix
            call dgbtrf(m, m, band, band, s%factor, rows, s%pivot, info)
            ok = info == 0 .and. all_finite(r)
        end subroutine linear

        pure logical function all_finite(x)
            real(dp), intent(in) :: x(:)
            all_finite = all(ieee_is_finite(x))
        end function all_finite

        subroutine solve(transposed, x)
            character, intent(in) :: transposed
            real(dp), intent(inout) :: x(m)
            integer :: info
            call dgbtrs(transposed, m, band, band, 1, s%factor, rows, s%pivot, x, m, info)
        end subroutine solve

        pure function product_of(x) result(y)
            !! Derivatives of the balances times x
            real(dp), intent(in) :: x(m)
            real(dp) :: y(m)
            integer :: j, low, high
            y = 0
            do j = 1, m
                low = max(1, j - band); high = min(m, j + band)
                y(low:high) = y(low:high) + x(j)*s%matrix(2*band + 1 + low - j:2*band + 1 + high - j, j)
            end do
        end function product_of

        subroutine bordered(row, last, f, e, x, y)
            !! Matrix x + by_density y = f, dot(row, x) + last y = e, regular at the turning point where
            !! the matrix is not. The second pass takes back the rounding of a nearly singular matrix
            real(dp), intent(in) :: row(m), last, f(m), e
            real(dp), intent(out) :: x(m), y
            real(dp) :: border(m), part(m), dy
            integer :: pass
            border = s%by_density
            call solve('N', border)
            x = 0; y = 0
            do pass = 1, 2
                part = f - product_of(x) - y*s%by_density
                call solve('N', part)
                dy = (e - dot(row, x) - last*y - dot(row, part))/(last - dot(row, border))
                x = x + part - dy*border; y = y + dy
            end do
        end subroutine bordered

        subroutine direct(p, ok)
            !! Direction of the branch at the point p, within a right angle of the one before
            type(point_t), intent(inout) :: p
            logical, intent(out) :: ok
            real(dp) :: r(m), zero(m), du(m), dscale, size
            zero = 0
            call linear(p%u, p%scale, r, ok)
            call bordered(p%du, p%dscale, zero, 1.0_dp, du, dscale)
            size = sqrt(dot(du, du) + dscale**2)
            p%du = du/size; p%dscale = dscale/size
            ok = ok .and. ieee_is_finite(size)
        end subroutine direct

        subroutine advance(from, length, to, tries, ok)
            !! Point at the length along the direction of from
            type(point_t), intent(in) :: from
            real(dp), intent(in) :: length
            type(point_t), intent(out) :: to
            integer, intent(out) :: tries
            logical, intent(out) :: ok
            integer, parameter :: newton = 12
            real(dp) :: r(m), du(m), dscale, largest, last
            to = from
            to%u = from%u + length*from%du; to%scale = from%scale + length*from%dscale
            last = huge(1.0_dp)
            do tries = 1, newton
                call linear(to%u, to%scale, r, ok)
                if (.not. ok) return
                call bordered(from%du, from%dscale, -r, length - dot(from%du, to%u - from%u) &
                    - from%dscale*(to%scale - from%scale), du, dscale)
                largest = max(maxval(abs(du)), abs(dscale))
                ok = .false.
                if (.not. ieee_is_finite(largest) .or. largest > 2*last .or. largest > 1) return
                last = largest
                to%u = to%u + du; to%scale = to%scale + dscale
                ! The steps converge quadratically, so what is left is at the level of rounding
                if (largest < 1.0e-8_dp) exit
            end do
            if (tries > newton) return
            call direct(to, ok)
            ! A sharp bend is another branch or a step too long
            if (ok) ok = dot(from%du, to%du) + from%dscale*to%dscale > 0.8_dp
            to%out = surplus(to)
        end subroutine advance

        real(dp) function surplus(p) result(out)
            !! Heating less radiation [W], the heat through the edge in a steady state
            type(point_t), intent(in) :: p
            out = surplus_of(profile_dense(input, exp(p%scale)), reshape(p%u, [3, g%n]))
        end function surplus

        real(dp) function surplus_of(now, u) result(out)
            type(profile_input_t), intent(in) :: now
            real(dp), intent(in) :: u(3, 0:g%n - 1)
            type(profile_state_t) :: state
            real(dp) :: flux(3, terms, g%n), source(2, 0:g%n), radiated
            allocate (state%u(3, 0:g%n))
            state%u(:, :g%n - 1) = u
            state%u(:, g%n) = log([now%edge_te, now%edge_ti, now%density(g%n)])
            call profile_fluxes(g, model, now, state, flux, source, radiated)
            out = sum(source)
        end function surplus_of

        subroutine jump(from, to, hot)
            !! Where the plasma goes in time just above the density of a turning point. It is lost once
            !! it radiates more than its heating, as the collapses of experiments are defined
            type(point_t), intent(in) :: from
            type(point_t), intent(inout) :: to
            logical, intent(out) :: hot
            integer, parameter :: most = 5000
            real(dp), parameter :: change = 0.05_dp !! of a temperature over the largest in one step
            real(dp), parameter :: shortest_step = 1.0e-12_dp !! [s], below it a temperature falls to zero
            type(profile_input_t) :: now
            type(profile_state_t) :: state
            real(dp) :: before(3, 0:g%n), dt, largest
            integer :: i
            hot = from%out > 0
            if (.not. hot) return
            to%scale = from%scale + log(1 + step)
            now = profile_dense(input, exp(to%scale))
            allocate (state%u(3, 0:g%n))
            state%u(:, :g%n - 1) = reshape(from%u, [3, g%n])
            state%u(:, g%n) = log([now%edge_te, now%edge_ti, now%density(g%n)])
            dt = 1.0e-4_dp; state%status = 0; hot = .false.
            do i = 1, most
                before = state%u
                call profile_step(g, model, now, now, dt, state)
                largest = maxval(abs(exp(state%u(:2, :)) - exp(before(:2, :))))/maxval(exp(before(:2, :)))
                if (state%status /= 0 .or. largest > 2*change) then
                    state%u = before; dt = dt/4
                    if (dt < shortest_step) return
                    cycle
                end if
                if (surplus_of(now, state%u(:, :g%n - 1)) < 0) return
                if (maxval(abs(state%u - before)) < 1.0e-6_dp .and. dt > 1.0e6_dp) exit
                dt = min(1.0e10_dp, dt*min(2.0_dp, change/max(largest, tiny(1.0_dp))))
            end do
            if (i > most) return
            to%u = reshape(state%u(:, :g%n - 1), [m]); to%du = 0; to%dscale = 1
            call direct(to, hot)
            to%out = surplus(to)
        end subroutine jump

        subroutine dark(from, to)
            !! Density without heat through the edge, if it lies between both points
            type(point_t), intent(in) :: from, to
            type(point_t) :: between
            logical :: ok
            if (.not. (from%out > 0 .and. to%out <= 0)) return
            call root(from, sqrt(dot(to%u - from%u, to%u - from%u) + (to%scale - from%scale)**2), to, &
                .true., between, ok)
            if (ok) limit%dark = exp(between%scale)
        end subroutine dark

        subroutine root(from, length, beyond, edge, at, ok)
            !! Point between from and beyond without heat through the edge, or the turning point with
            !! dscale = 0, by the rule of Illinois
            type(point_t), intent(in) :: from, beyond
            real(dp), intent(in) :: length
            logical, intent(in) :: edge
            type(point_t), intent(out) :: at
            logical, intent(out) :: ok
            real(dp) :: low, high, f_low, f_high, f, x, unit
            integer :: k, side, unused
            unit = merge(from%out, 1.0_dp, edge)
            low = 0; high = length; side = 0
            f_low = merge(from%out, from%dscale, edge)/unit
            f_high = merge(beyond%out, beyond%dscale, edge)/unit
            do k = 1, 60
                x = (low*f_high - high*f_low)/(f_high - f_low)
                call advance(from, x, at, unused, ok)
                if (.not. ok) return
                f = merge(at%out, at%dscale, edge)/unit
                if (abs(f) < 1.0e-8_dp .or. high - low < 1.0e-9_dp) exit
                if (f > 0) then
                    low = x; f_low = f
                    if (side == 1) f_high = f_high/2
                    side = 1
                else
                    high = x; f_high = f
                    if (side == -1) f_low = f_low/2
                    side = -1
                end if
            end do
        end subroutine root

        subroutine evaluate(at)
            !! With w the left null vector of the derivatives, w F_u = 0, each input p changes the scale
            !! by -(w F_p)/(w F_scale). On the slow motion u = u_0 + a du next to the limit the contents
            !! obey (w C_u du) da/dt = -(w F_scale) (d + bend a^2/2), d the scale above the limit
            type(point_t), intent(in) :: at
            integer, parameter :: density = 3
            real(dp), parameter :: near = 1.0e-3_dp
            real(dp) :: r(m), partial(m, inputs), w(m), by_scale, bend, speed, du(3, 0:g%n - 1), &
                left(3, 0:g%n - 1), rise(3, 0:g%n - 1), content(3, 0:g%n - 1), side(m, 2)
            type(point_t) :: around
            integer :: unused, i
            type(profile_input_t) :: now
            call linear(at%u, at%scale, r, ok, partial)
            if (.not. ok) return
            ! Inverse iteration, the smallest singular value is far below the others
            w = at%du
            do i = 1, 3
                call solve('N', w)
                w = w/norm2(w)
                call solve('T', w)
                w = w/norm2(w)
            end do
            by_scale = dot_product(w, partial(:, density))
            limit%factor = exp(at%scale)
            limit%change = -matmul(w, partial)/by_scale
            limit%change(density) = 0
            limit%input = profile_dense(input, limit%factor)
            allocate (limit%state%u(3, 0:g%n), limit%state%change(3, 0:g%n, inputs), source=0.0_dp)
            limit%state%u(:, :g%n - 1) = reshape(at%u, [3, g%n])
            limit%state%u(:, g%n) = log([input%edge_te, input%edge_ti, limit%input%density(g%n)])
            limit%state%status = 0
            if (allocated(input%impurity)) then
                do i = 1, 2
                    now = limit%input
                    now%impurity%fraction(:) = now%impurity%fraction*(1 + merge(near, -near, i == 1))
                    call balances(g, model, now, limit%state%u, left, s%matrix)
                    side(:, i) = reshape(left, [m])
                end do
                limit%impurity = -dot_product(w, side(:, 1) - side(:, 2))/(2*near*by_scale)
            end if
            bend = 0
            do i = 1, 2
                call advance(at, merge(near, -near, i == 1), around, unused, ok)
                if (.not. ok) return
                bend = bend + merge(-1, 1, i == 1)*around%dscale/(2*near)
            end do
            du = reshape(at%du, [3, g%n]); left = reshape(w, [3, g%n])
            content = profile_content(g, model, limit%input, limit%state%u)
            rise(1, :) = content(1, :)*(du(1, :) + du(3, :))
            rise(2, :) = content(2, :)*(du(2, :) + du(3, :))
            rise(3, :) = merge(content(3, :)*du(3, :), 0.0_dp, input%solve_density)
            speed = by_scale/sum(left*rise)
            limit%status = LIMIT_UNSTABLE
            ! Against the direction of the path the slow motion comes back to the steady state
            if (.not. (bend > 0 .and. speed < 0)) return
            limit%passage = acos(-1.0_dp)/(-speed*sqrt(bend/2))
            limit%status = LIMIT_FOUND
        end subroutine evaluate
    end subroutine profile_limit
end module milca_profile_limit
