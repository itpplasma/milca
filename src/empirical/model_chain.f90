module milca_model_chain
    !! Values and error bands of quantities from a chain of relations (doc/user/quantities/index.md).
    !! Every quantity is given, or follows from a relation of the tables, or has only its usual
    !! range. With x the logarithms of all quantities the chain is
    !!   x_i = ln f_i(x) + e_i,
    !! loops included, with the errors e_i of the relations and inputs. Samples of e give
    !! samples of x, and measurements weight the samples with their likelihood.
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortnum_status, only: fortnum_status_t
    use fortnum_rng, only: rng_t, rng_seed, rng_normal
    use milca_knowledge, only: knowledge_t, relation_t, name_length, max_sources, max_ranges
    use milca_model_budget, only: accuracy_sigma, model_budget_t
    implicit none
    private
    public :: given_t, chosen_t, correlated_t, node_t, model_chain_t

    integer, parameter, public :: NODE_GIVEN = 1, NODE_RELATION = 2, NODE_USUAL = 3
    ! Errors of relations with the same cause share this part of their variance, an assumption
    ! between independence and one common error
    real(dp), parameter :: shared_part = 0.5_dp

    ! Largest share of samples without a solution for which bands of the others are given
    real(dp), parameter :: most_unsolved = 0.5_dp

    type :: given_t
        !! Value of a quantity in the unit of the tables. A measured value corrects the relation
        !! for this quantity, any other value replaces it.
        character(name_length) :: name = ''
        real(dp) :: value = 0, sigma = 0
        logical :: measured = .false.
    end type given_t

    type :: chosen_t
        !! Relation instead of the default one. sigma > 0: its error in ln x for this very device,
        !! which replaces the class and its growth outside of the tested range
        character(name_length) :: name = ''
        real(dp) :: sigma = 0
    end type chosen_t

    type :: correlated_t
        !! Correlation of the errors of two given values
        character(name_length) :: name(2) = ''
        real(dp) :: value = 0
    end type correlated_t

    type :: node_t
        integer :: quantity = 0, relation = 0, kind = 0
        integer :: source(max_sources) = 0 !! positions among the nodes
        real(dp) :: constant = 0 !! ln of the coefficient, or ln of the value of an input
        real(dp) :: sigma = 0 !! error of the relation or input in ln x
        real(dp) :: excess = 0
            !! Distance from the tested range in half widths of this range, both logarithmic
        real(dp) :: outside = 0 !! the same distance, also where the error is given for this device
        logical :: unknown = .false. !! no published error, factor 10 assumed
        logical :: stated = .false. !! error given for this device
        real(dp) :: middle = 0, low = 0, high = 0 !! median and 16 % and 84 % quantiles
    end type node_t

    type :: model_chain_t
        type(node_t), allocatable :: node(:)
        type(given_t), allocatable :: measured(:)
        real(dp), allocatable :: power(:, :) !! local exponents d ln x_i/d ln x_j without errors
        real(dp) :: effective = 0 !! number of samples that the weighted ones are worth
        real(dp) :: unsolved = 0
            !! Share of samples without a solution in positive quantities, such as a reversed flow
        real(dp) :: several = 0
            !! Share of samples in which other start values lead to another solution
        integer, allocatable :: reversed(:)
            !! Per quantity: samples without a solution in which it is the difference that vanishes
        character(:), allocatable :: message !! empty on success
        type(relation_t), allocatable, private :: relation(:)
        real(dp), allocatable, private :: scale(:, :)
        real(dp), allocatable, private :: mixing(:, :) !! Cholesky factor of the correlations
        integer, allocatable, private :: measured_node(:), range_node(:, :)
        real(dp), allocatable, private :: range_given(:, :) !! ln of a given value that no relation uses
    contains
        procedure :: init => chain_init
        procedure :: correlate => chain_correlate
        procedure :: solve => chain_solve
        procedure :: residual
        procedure :: draw => chain_draw
        procedure :: settle => chain_settle
        procedure :: sample => chain_sample
        procedure :: budget => chain_budget
        procedure :: widen
        procedure :: position => node_position
    end type model_chain_t

contains

    subroutine chain_init(self, tables, configuration, targets, given, chosen)
        !! Collects all quantities that the targets need. chosen: relations that replace the
        !! default ones. configuration: tokamak or stellarator.
        class(model_chain_t), intent(out) :: self
        type(knowledge_t), intent(in) :: tables
        character(*), intent(in) :: configuration, targets(:)
        type(given_t), intent(in) :: given(:)
        type(chosen_t), intent(in) :: chosen(:)
        integer :: k, at, next
        self%message = ''
        allocate (self%node(0), self%relation(0), self%scale(max_sources, 0))
        self%measured = pack(given, given%measured)
        do k = 1, size(given)
            if (tables%find(given(k)%name) == 0) self%message = 'no quantity '//trim(given(k)%name)
            if (.not. given(k)%value > 0) self%message = trim(given(k)%name)//' has to be positive'
        end do
        do k = 1, size(chosen)
            if (.not. any(tables%relation%name == chosen(k)%name)) &
                self%message = 'no relation '//trim(chosen(k)%name)
        end do
        if (self%message /= '') return
        do k = 1, size(targets)
            at = add(targets(k))
            if (self%message /= '') return
        end do
        allocate (self%measured_node(size(self%measured)))
        do k = 1, size(self%measured)
            if (.not. self%measured(k)%sigma > 0) &
                self%message = 'the measurement of '//trim(self%measured(k)%name)//' has no error'
            self%measured_node(k) = add(self%measured(k)%name)
        end do
        next = 0
        do while (next < size(self%node))
            next = next + 1
            call expand(next)
            if (self%message /= '') return
        end do
        allocate (self%range_node(max_ranges, size(self%node)), source=0)
        allocate (self%range_given(max_ranges, size(self%node)), source=0.0_dp)
        do next = 1, size(self%node)
            do k = 1, max_ranges
                at = tables%find(self%relation(next)%range_of(k))
                if (at == 0 .or. .not. (self%relation(next)%range_lo(k) > 0 .and. &
                    self%relation(next)%range_hi(k) > self%relation(next)%range_lo(k))) cycle
                self%range_node(k, next) = self%position(at)
                if (self%range_node(k, next) > 0) cycle
                ! A law of one device holds for its size, which is none of its inputs
                at = findloc(given%name == self%relation(next)%range_of(k), .true., 1)
                if (at == 0) cycle
                self%range_node(k, next) = -1; self%range_given(k, next) = log(given(at)%value)
            end do
        end do
    contains
        integer function add(name) result(at)
            character(*), intent(in) :: name
            integer :: q
            q = tables%find(name); at = 0
            if (q == 0) self%message = 'no quantity '//trim(name)
            if (q == 0) return
            at = findloc(self%node%quantity, q, 1)
            if (at > 0) return
            self%node = [self%node, node_t(quantity=q)]
            at = size(self%node)
        end function add

        subroutine expand(i)
            integer, intent(in) :: i
            type(node_t) :: new
            type(relation_t) :: r
            real(dp) :: scale(max_sources), range(2)
            integer :: k, g
            new = self%node(i); scale = 0; r = relation_t()
            associate (q => tables%quantity(new%quantity))
                g = findloc(given%name == q%name .and. .not. given%measured, .true., 1)
                if (g > 0) then
                    new%kind = NODE_GIVEN
                    new%constant = log(given(g)%value); new%sigma = given(g)%sigma
                else if (q%constant > 0) then
                    new%kind = NODE_GIVEN; new%constant = log(q%constant)
                else
                    new%relation = selected(q%name)
                    if (new%relation > 0) then
                        r = tables%relation(new%relation); new%kind = NODE_RELATION
                        new%constant = 0
                        if (r%kind /= 'sum') new%constant = log(tables%factor(r))
                        call error_of(r%accuracy, new)
                        if (r%sigma > 0) new%sigma = r%sigma
                        k = findloc(chosen%name, r%name, 1)
                        if (k > 0) new%stated = chosen(k)%sigma > 0
                        if (new%stated) new%sigma = chosen(k)%sigma
                        do k = 1, max_sources
                            if (r%source(k) == '') cycle
                            new%source(k) = add(r%source(k))
                            scale(k) = r%exponent(k)
                            if (r%kind == 'sum') scale(k) = r%exponent(k)/q%scale &
                                *tables%quantity(tables%find(r%source(k)))%scale
                        end do
                    else
                        range = q%tokamak
                        if (configuration == 'stellarator') range = q%stellarator
                        if (.not. (range(1) > 0 .and. range(2) >= range(1))) then
                            self%message = 'no value, relation or usual range for '//trim(q%name)
                            return
                        end if
                        ! Standard deviation of a uniform distribution of the logarithm
                        new%kind = NODE_USUAL; new%constant = sum(log(range))/2
                        new%sigma = log(range(2)/range(1))/sqrt(12.0_dp)
                    end if
                end if
            end associate
            self%node(i) = new
            self%relation = [self%relation, r]
            self%scale = reshape([self%scale, scale], [max_sources, i])
        end subroutine expand

        integer function selected(name) result(best)
            ! Chosen relation, else the default one, else the only one with a coefficient
            character(*), intent(in) :: name
            integer :: r, usable
            best = 0; usable = 0
            do r = 1, size(tables%relation)
                associate (t => tables%relation(r))
                    if (t%target /= name) cycle
                    if (any(chosen%name == t%name)) then
                        best = r
                        if (.not. (t%coefficient > 0 .or. t%kind == 'sum')) &
                            self%message = trim(t%name)//' has no coefficient'
                        return
                    end if
                    if (t%configuration /= 'both' .and. t%configuration /= configuration) cycle
                    if (.not. (t%coefficient > 0 .or. t%kind == 'sum')) cycle
                    if (t%default) best = r
                    usable = usable + 1
                    if (usable == 1 .and. best == 0) best = -r
                end associate
            end do
            if (best < 0) best = merge(-best, 0, usable == 1)
        end function selected
    end subroutine chain_init

    subroutine chain_correlate(self, tables, pair)
        class(model_chain_t), intent(inout) :: self
        type(knowledge_t), intent(in) :: tables
        type(correlated_t), intent(in) :: pair(:)
        integer :: k, i, j, info
        interface
            subroutine dpotrf(uplo, n, a, lda, info)
                import :: dp
                character, intent(in) :: uplo
                integer, intent(in) :: n, lda
                real(dp), intent(inout) :: a(lda, *)
                integer, intent(out) :: info
            end subroutine dpotrf
        end interface
        if (size(pair) == 0) return
        allocate (self%mixing(size(self%node), size(self%node)), source=0.0_dp)
        do i = 1, size(self%node)
            self%mixing(i, i) = 1
        end do
        do k = 1, size(pair)
            i = self%position(tables%find(pair(k)%name(1)))
            j = self%position(tables%find(pair(k)%name(2)))
            if (i == 0 .or. j == 0) then
                self%message = 'correlated: no '//trim(pair(k)%name(merge(1, 2, i == 0)))//' here'
                return
            end if
            if (self%node(i)%kind == NODE_RELATION .or. self%node(j)%kind == NODE_RELATION) then
                self%message = 'correlated: only values without a relation'
                return
            end if
            self%mixing(i, j) = pair(k)%value; self%mixing(j, i) = pair(k)%value
        end do
        call dpotrf('L', size(self%node), self%mixing, size(self%node), info)
        if (info /= 0) self%message = 'the correlations contradict each other'
        do i = 1, size(self%node) - 1
            self%mixing(i, i + 1:) = 0
        end do
    end subroutine chain_correlate

    subroutine chain_draw(self, random, e)
        !! Errors of all relations and inputs, with their common causes and correlations
        class(model_chain_t), intent(in) :: self
        type(rng_t), intent(inout) :: random
        real(dp), intent(out) :: e(:)
        real(dp) :: common(size(self%node)), z
        integer :: i, first
        do i = 1, size(self%node)
            call rng_normal(random, common(i))
        end do
        do i = 1, size(self%node)
            call rng_normal(random, z)
            first = 0
            if (self%relation(i)%shared /= '') &
                first = findloc(self%relation%shared, self%relation(i)%shared, 1)
            if (first > 0) z = sqrt(shared_part)*common(first) + sqrt(1 - shared_part)*z
            e(i) = z
        end do
        if (allocated(self%mixing)) e = matmul(self%mixing, e)
        e = self%node%sigma*e
    end subroutine chain_draw

    pure subroutine error_of(accuracy, node)
        character, intent(in) :: accuracy
        type(node_t), intent(inout) :: node
        node%unknown = accuracy == '?'
        node%sigma = accuracy_sigma(accuracy)
        if (accuracy == '0') node%sigma = 0
        if (node%unknown) node%sigma = accuracy_sigma('E')
    end subroutine error_of

    subroutine chain_solve(self, e, x, power, status, most, lowest)
        !! Newton iteration for x_i = ln f_i(x) + e_i from the start value x. power: d ln f_i/dx_j
        class(model_chain_t), intent(in) :: self
        real(dp), intent(in) :: e(:)
        real(dp), intent(inout) :: x(:)
        real(dp), intent(out) :: power(:, :)
        integer, intent(out) :: status
        integer, intent(in) :: most !! Largest number of iterations
        real(dp), intent(in), optional :: lowest(:) !! A value below ends the search
        ! Accuracy of the logarithms, far below every error of a relation
        real(dp), parameter :: tolerance = 1e-10_dp, longest = 2
        real(dp) :: a(size(x), size(x)), step(size(x))
        integer :: pivot(size(x)), n, i, iteration, info
        interface
            subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
                import :: dp
                integer, intent(in) :: n, nrhs, lda, ldb
                real(dp), intent(inout) :: a(lda, *), b(ldb, *)
                integer, intent(out) :: ipiv(*), info
            end subroutine dgesv
        end interface
        n = size(x); status = 1
        do iteration = 1, most
            do i = 1, n
                call residual(self, i, x, e(i), step(i), power(i, :), info)
                if (info /= 0) return
            end do
            if (maxval(abs(step)) < tolerance) exit
            a = -power
            call dgesv(n, 1, a, n, pivot, step, n, info)
            if (info /= 0 .or. .not. all(ieee_is_finite(step))) return
            x = x + step*min(1.0_dp, longest/maxval(abs(step)))
            if (present(lowest)) then
                if (any(x < lowest)) return
            end if
        end do
        if (iteration > most) return
        call exponents(self, x, power)
        status = 0
    end subroutine chain_solve

    pure subroutine residual(self, i, x, e, r, slope, status)
        ! ln f_i(x) + e - x_i and its derivatives. The negative terms of a sum join its result on
        ! the other side, P = exp(x_i - e) + N, so that both sides stay positive for every x.
        class(model_chain_t), intent(in) :: self
        integer, intent(in) :: i
        real(dp), intent(in) :: x(:), e
        real(dp), intent(out) :: r, slope(:)
        integer, intent(out) :: status
        real(dp) :: plus, minus, part, rest(size(x)), power(size(x))
        integer :: k, j
        slope = 0; slope(i) = -1; status = 0
        r = self%node(i)%constant + e - x(i)
        if (self%node(i)%kind /= NODE_RELATION) return
        if (self%relation(i)%kind == 'bump') then
            call bump(self, i, x, part, power)
            r = log(part) + e - x(i); slope = slope + power
            return
        end if
        if (self%relation(i)%kind /= 'sum') then
            do k = 1, max_sources
                j = self%node(i)%source(k)
                if (j == 0) cycle
                r = r + self%scale(k, i)*x(j); slope(j) = slope(j) + self%scale(k, i)
            end do
            if (abs(self%relation(i)%curvature) > 0) then
                j = self%node(i)%source(1); part = x(j) - log(self%relation(i)%about)
                r = r + self%relation(i)%curvature*part**2
                slope(j) = slope(j) + 2*self%relation(i)%curvature*part
            end if
            return
        end if
        minus = exp(x(i) - e); plus = 0
        rest = 0; rest(i) = minus; slope = 0
        do k = 1, max_sources
            j = self%node(i)%source(k)
            if (j == 0) cycle
            part = self%scale(k, i)*exp(x(j))
            if (part > 0) then
                plus = plus + part; slope(j) = slope(j) + part
            else
                minus = minus - part; rest(j) = rest(j) - part
            end if
        end do
        status = merge(0, 1, plus > 0 .and. minus > 0)
        if (status /= 0) return
        r = log(plus/minus); slope = slope/plus - rest/minus
    end subroutine residual

    pure subroutine exponents(self, x, power)
        ! d ln f_i/dx_j at a solution x
        class(model_chain_t), intent(in) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: power(:, :)
        real(dp) :: total
        integer :: i, k, j
        power = 0
        do i = 1, size(x)
            if (self%node(i)%kind /= NODE_RELATION) cycle
            if (self%relation(i)%kind == 'bump') then
                call bump(self, i, x, total, power(i, :))
                cycle
            end if
            total = 0
            do k = 1, max_sources
                j = self%node(i)%source(k)
                if (j == 0) cycle
                if (self%relation(i)%kind /= 'sum') then
                    power(i, j) = power(i, j) + self%scale(k, i)
                else
                    total = total + self%scale(k, i)*exp(x(j))
                    power(i, j) = power(i, j) + self%scale(k, i)*exp(x(j))
                end if
            end do
            if (self%relation(i)%kind == 'sum') power(i, :) = power(i, :)/total
            if (abs(self%relation(i)%curvature) > 0) then
                j = self%node(i)%source(1)
                power(i, j) = power(i, j) &
                    + 2*self%relation(i)%curvature*(x(j) - log(self%relation(i)%about))
            end if
        end do
    end subroutine exponents

    pure subroutine bump(self, i, x, f, power)
        ! f = 1 + height*exp(-z**order), z = (u - centre)/width, and d ln f/dx_j
        class(model_chain_t), intent(in) :: self
        integer, intent(in) :: i
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: f, power(:)
        real(dp) :: u, z
        integer :: k, j
        associate (r => self%relation(i), n => self%node(i))
            u = n%constant
            do k = 1, max_sources
                if (n%source(k) > 0) u = u + self%scale(k, i)*x(n%source(k))
            end do
            u = exp(u); z = (u - r%centre)/r%width
            f = 1 + r%height*exp(-z**r%order)
            power = 0
            do k = 1, max_sources
                j = n%source(k)
                if (j > 0) power(j) = power(j) &
                    - (f - 1)/f*r%order*z**(r%order - 1)*u/r%width*self%scale(k, i)
            end do
        end associate
    end subroutine bump

    subroutine chain_settle(self, middle, start)
        !! Logarithms of all quantities without errors, their local exponents and the growth of
        !! the errors outside of the tested ranges
        class(model_chain_t), intent(inout) :: self
        real(dp), allocatable, intent(out) :: middle(:)
        real(dp), intent(in), optional :: start(:)
        type(node_t), allocatable :: free(:)
        real(dp), allocatable :: e(:), power(:, :)
        integer :: n, status
        n = size(self%node)
        allocate (e(n), source=0.0_dp)
        allocate (power(n, n))
        middle = self%node%constant
        where (self%node%kind == NODE_RELATION) middle = 0
        if (present(start)) then
            ! The start values are held first, then released
            free = self%node
            where (start > 0)
                self%node%kind = NODE_GIVEN
                self%node%constant = log(max(start, tiny(1.0_dp)))
            end where
            call self%solve(e, middle, power, status, 200)
            self%node = free
        end if
        call self%solve(e, middle, power, status, 200)
        if (status /= 0) then
            self%message = 'the relations have no common solution: '//loop_text(self)
            return
        end if
        self%power = power
        call self%widen(middle)
    end subroutine chain_settle

    subroutine chain_sample(self, samples, seed, start)
        !! Medians and bands of all quantities. The error of a relation outside its tested range
        !! grows with the distance, by its own size per half width of the range.
        class(model_chain_t), intent(inout) :: self
        integer, intent(in) :: samples
        integer(int64), intent(in) :: seed
        real(dp), intent(in), optional :: start(:)
            !! Per node: value near the wanted one of several steady states, 0 if left free
        real(dp), allocatable :: x(:), e(:), middle(:), draws(:, :), weight(:), logarithm(:)
        logical, allocatable :: falls(:) !! sums with negative terms
        real(dp), allocatable :: power(:, :)
        type(rng_t) :: random
        type(fortnum_status_t) :: seeded
        integer :: n, i, s, status, failed, part, step
        ! Logarithm of a factor below the median at which a quantity counts as vanished
        real(dp), parameter :: gone = 14
        n = size(self%node)
        allocate (e(n), power(n, n))
        call self%settle(middle, start)
        if (self%message /= '') return
        allocate (draws(n, samples), logarithm(samples))
        call rng_seed(random, seed, seeded)
        failed = 0
        self%reversed = spread(0, 1, n)
        do s = 1, samples
            call self%draw(random, e)
            ! Large errors are switched on in steps where Newton's method fails from the median
            do part = 1, 8, 7
                x = middle
                do step = 1, part
                    call self%solve(e*step/part, x, power, status, 30, middle - gone)
                    if (status /= 0) exit
                end do
                if (status == 0) exit
            end do
            logarithm(s) = -huge(1.0_dp)
            draws(:, s) = middle
            if (status /= 0) then
                failed = failed + 1
                falls = [(any(self%scale(:, i) < 0) .and. self%relation(i)%kind == 'sum', i = 1, n)]
                i = minloc(x - middle, 1, falls)
                if (i > 0) self%reversed(i) = self%reversed(i) + 1
                cycle
            end if
            draws(:, s) = x; logarithm(s) = 0
            do i = 1, size(self%measured)
                logarithm(s) = logarithm(s) - ((x(self%measured_node(i)) &
                    - log(self%measured(i)%value))/self%measured(i)%sigma)**2/2
            end do
        end do
        self%unsolved = real(failed, dp)/samples
        call count_solutions(self, draws, logarithm)
        if (self%unsolved > most_unsolved) then
            self%message = 'too many samples have no solution with positive quantities'
            return
        end if
        weight = exp(logarithm - maxval(logarithm)); weight = weight/sum(weight)
        self%effective = 1/sum(weight**2)
        do i = 1, n
            call quantiles(draws(i, :), weight, self%node(i))
        end do
    end subroutine chain_sample

    subroutine count_solutions(self, draws, logarithm)
        ! Repeats a part of the samples from values far below and above their solutions. A burning
        ! plasma can have a cold and a hot steady state for the same input.
        class(model_chain_t), intent(inout) :: self
        real(dp), intent(in) :: draws(:, :), logarithm(:)
        integer, parameter :: every = 20
        real(dp), parameter :: far = 2, distinct = 0.01_dp
        real(dp), allocatable :: power(:, :)
        real(dp) :: e(size(self%node)), x(size(self%node)), side
        integer :: s, i, status, tried, other
        logical :: differs
        allocate (power(size(self%node), size(self%node)))
        tried = 0; other = 0
        do s = 1, size(logarithm), every
            if (logarithm(s) <= -huge(1.0_dp)) cycle
            ! The errors of the sample follow from its solution
            e = 0
            do i = 1, size(e)
                e(i) = error_at(self, i, draws(:, s))
            end do
            differs = .false.
            side = -far
            do i = 1, 2
                x = draws(:, s)
                where (self%node%kind == NODE_RELATION) x = x + side
                call self%solve(e, x, power, status, 30)
                if (status == 0) differs = differs .or. any(abs(x - draws(:, s)) > distinct)
                side = far
            end do
            tried = tried + 1
            if (differs) other = other + 1
        end do
        if (tried > 0) self%several = real(other, dp)/tried
    end subroutine count_solutions

    pure real(dp) function error_at(self, i, x) result(e)
        ! Error e of relation i with which x solves it, x_i = ln f_i(x) + e
        class(model_chain_t), intent(in) :: self
        integer, intent(in) :: i
        real(dp), intent(in) :: x(:)
        real(dp) :: slope(size(x)), total
        integer :: k, status
        if (self%relation(i)%kind == 'sum' .and. self%node(i)%kind == NODE_RELATION) then
            total = 0
            do k = 1, count(self%node(i)%source > 0)
                total = total + self%scale(k, i)*exp(x(self%node(i)%source(k)))
            end do
            e = x(i) - log(total)
        else
            call residual(self, i, x, 0.0_dp, e, slope, status)
            e = -e
        end if
    end function error_at

    subroutine widen(self, x)
        ! Errors outside of the tested range, at the medians x of the first solution
        class(model_chain_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp) :: lo, hi, distance, used
        integer :: i, k, j
        do i = 1, size(self%node)
            self%node(i)%sigma = self%node(i)%sigma/(1 + self%node(i)%excess)
            self%node(i)%excess = 0; self%node(i)%outside = 0
            do k = 1, max_ranges
                j = self%range_node(k, i)
                if (j == 0) cycle
                lo = log(self%relation(i)%range_lo(k)); hi = log(self%relation(i)%range_hi(k))
                used = self%range_given(k, i)
                if (j > 0) used = x(j)
                distance = max(lo - used, used - hi, 0.0_dp)/((hi - lo)/2)
                self%node(i)%outside = max(self%node(i)%outside, distance)
                if (self%node(i)%stated) distance = 0
                self%node(i)%excess = max(self%node(i)%excess, distance)
            end do
            self%node(i)%sigma = self%node(i)%sigma*(1 + self%node(i)%excess)
        end do
    end subroutine widen

    pure function loop_text(self) result(text)
        ! Relations between quantities that all depend on each other: what no input feeds
        class(model_chain_t), intent(in) :: self
        character(:), allocatable :: text
        logical :: known(size(self%node))
        integer :: i, pass
        known = self%node%kind /= NODE_RELATION
        do pass = 1, size(known)
            do i = 1, size(known)
                known(i) = known(i) .or. &
                    all(known(pack(self%node(i)%source, self%node(i)%source > 0)))
            end do
        end do
        text = 'loop of'
        do i = 1, size(known)
            if (.not. known(i)) text = text//' '//trim(self%relation(i)%name)
        end do
    end function loop_text

    pure subroutine quantiles(sample, weight, node)
        real(dp), intent(in) :: sample(:), weight(:)
        type(node_t), intent(inout) :: node
        integer, allocatable :: order(:)
        real(dp) :: total, after
        integer :: k
        order = sorted(sample)
        total = 0; node%low = 0; node%middle = 0; node%high = 0
        do k = 1, size(order)
            after = total + weight(order(k))
            if (total < 0.16_dp .and. after >= 0.16_dp) node%low = exp(sample(order(k)))
            if (total < 0.5_dp .and. after >= 0.5_dp) node%middle = exp(sample(order(k)))
            if (total < 0.84_dp .and. after >= 0.84_dp) node%high = exp(sample(order(k)))
            total = after
        end do
    end subroutine quantiles

    pure function sorted(value) result(order)
        ! Merge sort from runs of length one
        real(dp), intent(in) :: value(:)
        integer :: order(size(value)), next(size(value))
        integer :: width, lo, mid, hi, i, j, k
        order = [(k, k=1, size(value))]
        width = 1
        do while (width < size(value))
            do lo = 1, size(value), 2*width
                mid = min(lo + width, size(value) + 1); hi = min(lo + 2*width, size(value) + 1)
                i = lo; j = mid
                do k = lo, hi - 1
                    if (i < mid) then
                        if (j >= hi) then
                            next(k) = order(i); i = i + 1
                            cycle
                        else if (value(order(i)) <= value(order(j))) then
                            next(k) = order(i); i = i + 1
                            cycle
                        end if
                    end if
                    next(k) = order(j); j = j + 1
                end do
            end do
            order = next; width = 2*width
        end do
    end function sorted

    subroutine chain_budget(self, budget)
        !! Linear error budget at the medians, with the measurements, for the shares of the errors
        class(model_chain_t), intent(in) :: self
        type(model_budget_t), intent(out) :: budget
        integer :: k
        call budget%init(self%power, self%node%sigma)
        do k = 1, size(self%measured)
            if (budget%status == 0) &
                call budget%measure(self%measured_node(k), self%measured(k)%sigma)
        end do
    end subroutine chain_budget

    pure integer function node_position(self, quantity) result(at)
        !! Position of the quantity with this number in the tables, 0 if the chain does not need it
        class(model_chain_t), intent(in) :: self
        integer, intent(in) :: quantity
        at = findloc(self%node%quantity, quantity, 1)
    end function node_position
end module milca_model_chain
