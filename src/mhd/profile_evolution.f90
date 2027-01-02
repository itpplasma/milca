module milca_profile_evolution
    !! T_e, T_i and n_e of milca_profile_transport in time (docs/profile-evolution.md). The energy and
    !! the particles of each cell change by what its faces and sources bring, in an L-stable method
    !! of order 2 with two implicit stages. Its steady state is that of profile_solve.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use milca_profile_geometry, only: profile_geometry_t
    use milca_profile_transport, only: profile_model_t, profile_input_t, profile_state_t, &
        composition, composition_t, balances, edge_change, inputs, rows, band
    implicit none
    private
    public :: profile_step_t, profile_step, profile_step_adjoint, profile_blend, profile_content
    public :: profile_begin

    !> What the adjoint of a step needs: duration [s], states at its start, its stage and its end
    type :: profile_step_t
        real(dp) :: duration = 0
        real(dp), allocatable :: u(:, :, :) !! (quantity, node 0:n, 0:2)
    end type profile_step_t

    real(dp), parameter :: stage = 1 - sqrt(0.5_dp), again = (1 - stage)/stage
    real(dp), parameter :: qe = 1.602176634e-19_dp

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
    pure subroutine profile_begin(g, input, electrons, ions, state)
        !! Start from temperatures [eV] at the nodes and the density of the input, without derivatives
        !! in anything but the density and the edge
        type(profile_geometry_t), intent(in) :: g
        type(profile_input_t), intent(in) :: input
        real(dp), intent(in) :: electrons(0:g%n), ions(0:g%n)
        type(profile_state_t), intent(out) :: state
        integer :: i
        allocate (state%u(3, 0:g%n), state%change(3, 0:g%n, inputs), source=0.0_dp)
        state%u(1, :) = log(electrons); state%u(2, :) = log(ions); state%u(3, :) = log(input%density)
        state%u(1:2, g%n) = log([input%edge_te, input%edge_ti])
        do i = 1, inputs
            state%change(:, g%n, i) = edge_change(i)
            state%change(3, :, i) = state%change(3, g%n, i)
        end do
        state%status = 0
    end subroutine profile_begin

    pure function profile_blend(from, to, weight) result(now)
        !! Sources, density and edge between two times, linear. All else is that of to
        type(profile_input_t), intent(in) :: from, to
        real(dp), intent(in) :: weight
        type(profile_input_t) :: now
        integer :: i
        now = to
        call mix(now%heat_e, from%heat_e); call mix(now%heat_i, from%heat_i)
        call mix(now%loss, from%loss); call mix(now%density, from%density)
        call mix(now%particles, from%particles)
        now%edge_te = weight*to%edge_te + (1 - weight)*from%edge_te
        now%edge_ti = weight*to%edge_ti + (1 - weight)*from%edge_ti
        if (.not. allocated(now%beam)) return
        do i = 1, size(now%beam)
            call mix(now%beam(i)%births, from%beam(i)%births)
        end do
    contains
        pure subroutine mix(value, before)
            real(dp), intent(inout) :: value(:)
            real(dp), intent(in) :: before(:)
            value = weight*value + (1 - weight)*before
        end subroutine mix
    end function profile_blend

    pure function profile_content(g, model, input, u) result(w)
        !! Energy of the electrons and of the ions [J] and particles times the elementary charge
        !! [C] of the cells 0:n-1
        type(profile_geometry_t), intent(in) :: g
        type(profile_model_t), intent(in) :: model
        type(profile_input_t), intent(in) :: input
        real(dp), intent(in) :: u(3, 0:g%n)
        real(dp) :: w(3, 0:g%n - 1)
        real(dp) :: main, ions, pair
        integer :: k
        do k = 0, g%n - 1
            call composition(model, main, ions, pair, input=input, nodes=[k])
            w(3, k) = qe*g%volume(k)*exp(u(3, k))
            w(1:2, k) = 1.5_dp*w(3, k)*[1.0_dp, ions]*exp(u(1:2, k))
        end do
    end function profile_content

    pure function content_change(g, model, input, w, du) result(dw)
        !! Change of the content w along du and, with the third index, the logarithms of the inputs
        type(profile_geometry_t), intent(in) :: g
        type(profile_model_t), intent(in) :: model
        type(profile_input_t), intent(in) :: input
        real(dp), intent(in) :: w(3, 0:g%n - 1), du(3, 0:g%n - 1, inputs)
        real(dp) :: dw(3, 0:g%n - 1, inputs)
        integer :: i
        do i = 1, inputs
            dw(1, :, i) = w(1, :)*(du(1, :, i) + du(3, :, i))
            dw(2, :, i) = w(2, :)*(du(2, :, i) + du(3, :, i) + dilution(g, model, input, i))
            dw(3, :, i) = w(3, :)*du(3, :, i)
        end do
    end function content_change

    pure function dilution(g, model, input, i) result(change)
        !! Derivative of the logarithm of the ions per electron in the logarithm of input i
        type(profile_geometry_t), intent(in) :: g
        type(profile_model_t), intent(in) :: model
        type(profile_input_t), intent(in) :: input
        integer, intent(in) :: i
        real(dp) :: change(0:g%n - 1)
        type(composition_t) :: d
        real(dp) :: main, ions, pair, dk(inputs)
        integer :: k
        dk = 0; dk(i) = 1
        do k = 0, g%n - 1
            call composition(model, main, ions, pair, input=input, nodes=[k], dk=dk, change=d)
            change(k) = d%ions/ions
        end do
    end function dilution

    pure function content_transpose(w, seed) result(back)
        !! Transpose of the derivative of the content in u
        real(dp), intent(in) :: w(:, :), seed(:, :)
        real(dp) :: back(size(w, 1), size(w, 2))
        back(1:2, :) = w(1:2, :)*seed(1:2, :)
        back(3, :) = sum(w*seed, 1)
    end function content_transpose

    subroutine system_of(g, model, input, u, before, h, r, matrix, content, partial)
        !! r = content(u) - before + h outflow, matrix: its derivatives in u. partial: in the inputs.
        !! A given density takes the place of its balance
        type(profile_geometry_t), intent(in) :: g
        type(profile_model_t), intent(in) :: model
        type(profile_input_t), intent(in) :: input
        real(dp), intent(in) :: u(3, 0:g%n), before(3, 0:g%n - 1), h
        real(dp), intent(out) :: r(3, 0:g%n - 1), matrix(rows, 3*g%n), content(3, 0:g%n - 1)
        real(dp), intent(out), optional :: partial(3, 0:g%n - 1, inputs)
        real(dp) :: scale(3)
        integer :: k, i, column, flows
        call balances(g, model, input, u, r, matrix, partial)
        content = profile_content(g, model, input, u)
        flows = merge(3, 2, input%solve_density)
        scale = h
        if (flows == 2) scale(3) = 1
        do column = 1, 3*g%n
            do i = max(1, column - band), min(3*g%n, column + band)
                associate (at => matrix(2*band + 1 + i - column, column))
                    at = at*scale(mod(i - 1, 3) + 1)
                end associate
            end do
        end do
        do k = 0, g%n - 1
            r(:, k) = scale*r(:, k)
            r(:flows, k) = r(:flows, k) + content(:flows, k) - before(:flows, k)
            do i = 1, flows
                if (i < 3) call add(i, i)
                call add(i, 3)
            end do
        end do
        if (.not. present(partial)) return
        do i = 1, inputs
            partial(:, :, i) = spread(scale, 2, g%n)*partial(:, :, i)
            partial(2, :, i) = partial(2, :, i) + content(2, :)*dilution(g, model, input, i)
        end do
    contains
        subroutine add(row, col)
            integer, intent(in) :: row, col
            associate (at => matrix(2*band + 1 + row - col, 3*k + col))
                at = at + content(row, k)
            end associate
        end subroutine add
    end subroutine system_of

    subroutine solve_stage(g, model, input, before, h, u, content, status)
        !! Newton steps from u
        type(profile_geometry_t), intent(in) :: g
        type(profile_model_t), intent(in) :: model
        type(profile_input_t), intent(in) :: input
        real(dp), intent(in) :: before(3, 0:g%n - 1), h
        real(dp), intent(inout) :: u(3, 0:g%n)
        real(dp), intent(out) :: content(3, 0:g%n - 1)
        integer, intent(out) :: status
        integer, parameter :: most = 60
        real(dp) :: r(3, 0:g%n - 1), matrix(rows, 3*g%n), du(3*g%n), largest
        integer :: pivot(3*g%n), step, m
        m = 3*g%n; status = 1
        u(:, g%n) = log([input%edge_te, input%edge_ti, input%density(g%n)])
        do step = 1, most
            call system_of(g, model, input, u, before, h, r, matrix, content)
            du = -reshape(r, [m])
            call dgbtrf(m, m, band, band, matrix, rows, pivot, status)
            if (status /= 0) return
            call dgbtrs('N', m, band, band, 1, matrix, rows, pivot, du, m, status)
            largest = maxval(abs(du)); status = 1
            if (.not. ieee_is_finite(largest)) return
            u(:, :g%n - 1) = u(:, :g%n - 1) + min(1.0_dp, 0.5_dp/max(largest, 0.5_dp))*reshape(du, [3, g%n])
            if (largest < 1.0e-11_dp) exit
        end do
        if (step > most) return
        content = profile_content(g, model, input, u); status = 0
    end subroutine solve_stage

    subroutine profile_step(g, model, from, to, duration, state, step)
        !! state, with its derivatives in the logarithms of the inputs, after duration [s], while the
        !! inputs go from from to to. state%status is 0 if the step was done, otherwise the state
        !! stays. step: for the adjoint
        type(profile_geometry_t), intent(in) :: g
        type(profile_model_t), intent(in) :: model
        type(profile_input_t), intent(in) :: from, to
        real(dp), intent(in) :: duration
        type(profile_state_t), intent(inout) :: state
        type(profile_step_t), intent(out), optional :: step
        type(profile_input_t) :: now
        real(dp) :: u(3, 0:g%n, 0:2)
        real(dp), dimension(3, 0:g%n - 1) :: start, first, last, before
        real(dp), allocatable :: dstart(:, :, :), dfirst(:, :, :), change(:, :, :)
        real(dp) :: h
        integer :: status
        h = stage*duration
        u(:, :, 0) = state%u; u(:, :, 1) = state%u
        now = profile_blend(from, to, stage)
        start = profile_content(g, model, from, state%u)
        call solve_stage(g, model, now, start, h, u(:, :, 1), first, status)
        state%status = status
        if (status /= 0) return
        before = start + again*(first - start)
        u(:, :, 2) = u(:, :, 1)
        call solve_stage(g, model, to, before, h, u(:, :, 2), last, status)
        state%status = status
        if (status /= 0) return
        if (allocated(state%change)) then
            associate (n => g%n)
                dstart = content_change(g, model, from, start, state%change(:, :n - 1, :))
                call tangent(now, u(:, :, 1), start, dstart, change)
                dfirst = content_change(g, model, now, first, change)
                call tangent(to, u(:, :, 2), before, dstart + again*(dfirst - dstart), change)
                state%change(:, :n - 1, :) = change
            end associate
        end if
        state%u = u(:, :, 2)
        if (.not. present(step)) return
        step%duration = duration
        allocate (step%u(3, 0:g%n, 0:2), source=u)
    contains
        subroutine tangent(input, u, before, dbefore, du)
            type(profile_input_t), intent(in) :: input
            real(dp), intent(in) :: u(3, 0:g%n), before(3, 0:g%n - 1), dbefore(:, :, :)
            real(dp), allocatable, intent(out) :: du(:, :, :)
            real(dp) :: r(3, 0:g%n - 1), matrix(rows, 3*g%n), content(3, 0:g%n - 1), &
                partial(3, 0:g%n - 1, inputs)
            integer :: pivot(3*g%n), info, flows
            call system_of(g, model, input, u, before, h, r, matrix, content, partial)
            flows = merge(3, 2, input%solve_density)
            partial = -partial
            partial(:flows, :, :) = partial(:flows, :, :) + dbefore(:flows, :, :)
            call dgbtrf(3*g%n, 3*g%n, band, band, matrix, rows, pivot, info)
            call dgbtrs('N', 3*g%n, band, band, inputs, matrix, rows, pivot, partial, 3*g%n, info)
            allocate (du(3, g%n, inputs), source=partial)
        end subroutine tangent
    end subroutine profile_step

    subroutine profile_step_adjoint(g, model, from, to, step, seed, in_inputs, in_from, in_to)
        !! seed: derivatives of a number in ln T_e, ln T_i, ln n_e of the nodes 0:n-1 at the end of the
        !! step, on return at its start. Added: those in the logarithms of the inputs, and in the
        !! heating (electrons, ions) of each node [1/(W/m^3)] and the particles born there
        !! [1/(m^-3 s^-1)] of from and to
        type(profile_geometry_t), intent(in) :: g
        type(profile_model_t), intent(in) :: model
        type(profile_input_t), intent(in) :: from, to
        type(profile_step_t), intent(in) :: step
        real(dp), intent(inout) :: seed(3, 0:g%n - 1), in_inputs(inputs), in_from(3, 0:g%n - 1), &
            in_to(3, 0:g%n - 1)
        real(dp), dimension(3, 0:g%n - 1) :: late, early, start, first, into
        real(dp) :: h
        h = stage*step%duration
        start = profile_content(g, model, from, step%u(:, :, 0))
        call transposed(to, step%u(:, :, 2), seed, late, first)
        in_to = in_to + sourced(late)
        call transposed(profile_blend(from, to, stage), step%u(:, :, 1), &
            content_transpose(profile_content(g, model, to, step%u(:, :, 1)), again*flowing(late)), &
            early, first)
        in_to = in_to + stage*sourced(early); in_from = in_from + (1 - stage)*sourced(early)
        into = flowing(early) + (1 - again)*flowing(late)
        seed = content_transpose(start, into)
        call diluted(first, again*flowing(late)); call diluted(start, into)
    contains
        pure function flowing(weight) result(only)
            !! Without the rows of a given density
            real(dp), intent(in) :: weight(3, 0:g%n - 1)
            real(dp) :: only(3, 0:g%n - 1)
            only = weight
            if (.not. to%solve_density) only(3, :) = 0
        end function flowing

        pure function sourced(weight) result(back)
            real(dp), intent(in) :: weight(3, 0:g%n - 1)
            real(dp) :: back(3, 0:g%n - 1)
            back = h*flowing(weight)*spread(g%volume(:g%n - 1), 1, 3)
            back(3, :) = qe*back(3, :)
        end function sourced

        subroutine diluted(content, weight)
            real(dp), intent(in) :: content(3, 0:g%n - 1), weight(3, 0:g%n - 1)
            integer :: i
            do i = 1, inputs
                in_inputs(i) = in_inputs(i) + sum(weight(2, :)*content(2, :)*dilution(g, model, to, i))
            end do
        end subroutine diluted

        subroutine transposed(input, u, right, weight, content)
            type(profile_input_t), intent(in) :: input
            real(dp), intent(in) :: u(3, 0:g%n), right(3, 0:g%n - 1)
            real(dp), intent(out) :: weight(3, 0:g%n - 1), content(3, 0:g%n - 1)
            real(dp) :: r(3, 0:g%n - 1), matrix(rows, 3*g%n), partial(3, 0:g%n - 1, inputs)
            integer :: pivot(3*g%n), info, i
            call system_of(g, model, input, u, 0*right, h, r, matrix, content, partial)
            call dgbtrf(3*g%n, 3*g%n, band, band, matrix, rows, pivot, info)
            weight = right
            call dgbtrs('T', 3*g%n, band, band, 1, matrix, rows, pivot, weight, 3*g%n, info)
            do i = 1, inputs
                in_inputs(i) = in_inputs(i) - sum(weight*partial(:, :, i))
            end do
        end subroutine transposed
    end subroutine profile_step_adjoint
end module milca_profile_evolution
