module milca_scaling_posterior
    !! Posterior distribution of a power law over groups of measurements (docs/scaling-laws.md). In
    !! logarithms, row k reads
    !!   y_k = z_k b + sum_l r_lk (s_l eta_lg) + d_k + e_k,   z = (1, x - mean),
    !! with the group g of row k at level l (class, device, configuration), r_lk = (1, x - mean of the
    !! group), eta ~ N(0, 1), the discharge d ~ N(0, s_d^2) and the scatter e of one row. Parameters are
    !!   theta = (ln of the standard deviations, [ln(degrees of freedom - 1)], w, eta),
    !! b = center + map w, w ~ N(0, 1), which holds the constraint on b exactly.
    !!
    !! Normal errors: w and eta are integrated out exactly, `marginal` is a density of the few
    !! standard deviations. Student errors: `joint` is the density of all parameters, and all rows
    !! of one discharge share one weight. Given the weights the errors are normal and `marginal` holds.
    !!
    !! Errors of the inputs: the true inputs of one group of the lowest level are normal about their mean
    !! with the covariance T = (observed covariance) - (covariance of the errors), cut at zero.
    !! Given the observed x the true x and the error of y are normal, which changes z, y and the
    !! variance of a row.
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use fortnum_blas3, only: dsyrk => fortnum_dsyrk
    use fortnum_ad_interfaces, only: fortnum_ad_status_t
    use fortnum_lapack_chol, only: dpotri => fortnum_dpotri
    use fortnum_cholesky, only: cholesky_factorization_t
    use fortnum_rng, only: rng_t, rng_seed, rng_split, rng_normal, rng_uniform
    use fortnum_special_gamma, only: digamma_complex
    use fortnum_status, only: fortnum_status_t, status_set, FORTNUM_OK, FORTNUM_DOMAIN_ERROR
    use fortinfer_nuts, only: nuts_sample, nuts_options_t, nuts_result_t
    use fortinfer_psis, only: psis_smooth
    use fortopt_bfgs, only: bfgs_minimize, bfgs_options_t, bfgs_result_t
    use milca_posterior_checks, only: split_rhat, effective_size
    implicit none
    private
    public :: scaling_posterior_t, hierarchy_level_t, scaling_prior_t, sampling_t
    integer, parameter, public :: POSTERIOR_OK = 0, POSTERIOR_INVALID = 1, POSTERIOR_NO_MODE = 2, &
        POSTERIOR_UNRELIABLE = 3
    real(dp), parameter :: ln_2pi = 1.8378770664093454836_dp, pi = acos(-1.0_dp)

    type :: hierarchy_level_t
        integer, allocatable :: at(:)
            !! Group of each row, 1 to the number of groups
        logical :: slopes = .false.
            !! The exponents differ between the groups as well, not only the value
        integer, allocatable :: only(:)
            !! The inputs to which this applies, default all
    end type hierarchy_level_t

    type :: scaling_prior_t
        real(dp) :: level = 5, exponent = 1.5_dp
            !! Standard deviations of the normal priors on ln of the value and on the exponents
        real(dp) :: group = 0.5_dp, slope = 0.5_dp, row = 0.5_dp
            !! Scales of the standard deviations of values between groups, of exponents between groups
            !! and of discharges and rows
        real(dp) :: degrees = 3
            !! Degrees of freedom of these half-t priors. 0: half-normal
        real(dp) :: student(2) = [2, 1]
            !! Mean and standard deviation of ln(degrees of freedom of the errors - 1)
        real(dp), allocatable :: widths(:)
            !! Instead of `exponent`, one for each input. 0 holds the exponent at zero
        real(dp), allocatable :: known(:, :), known_value(:), known_width(:)
            !! Further knowledge: sum_i known(k, i) b_i = known_value(k) +- known_width(k), normal and
            !! independent of the others
    end type scaling_prior_t

    type :: sampling_t
        integer :: chains = 4, warmup = 500, draws = 1000
        integer(int64) :: seed = 1
        real(dp) :: accept = 0.95_dp
        logical :: explicit = .false.
            !! Sample all parameters from `joint` also without errors of the inputs
    end type sampling_t

    type :: cell_t
        !! Rows with equal groups and equal covariance of the errors
        integer, allocatable :: group(:), count(:)
            !! count(k): discharges with lengths(k) rows
        real(dp), allocatable :: square(:, :), sums(:, :, :)
            !! Sum of (z, y)(z, y)' over the rows, only the columns `lead` that differ between groups.
            !! sums(:, :, k) of the same of the totals of discharges with lengths(k) rows
        real(dp), allocatable :: error(:, :)
            !! Covariance of (true x, error of y) at given observed x
        real(dp) :: extra = 0
            !! Variance of a row from the errors, at the last conditional mean of the exponents
        integer :: rows = 0
    end type cell_t

    type :: pool_t
        !! The same sums with all columns, lower triangles column by column, of all cells with equal variance of a
        !! row: square in column 1, sums for lengths(k) in column k + 1
        real(dp), allocatable :: sums(:, :)
    end type pool_t

    type :: scaling_posterior_t
        integer :: n = 0, p = 0, free = 0, scales = 0, parameters = 0, status = POSTERIOR_INVALID
        logical :: student = .false., discharges = .false., errors = .false.
        type(hierarchy_level_t), allocatable :: level(:)
        type(scaling_prior_t) :: prior
        real(dp), allocatable :: mean(:), center(:), map(:, :)
        ! Results of `approximate` and `sample`, one column of theta per draw
        real(dp), allocatable :: theta(:, :), mode(:), covariance(:, :), rhat(:), bulk(:), tail(:)
        real(dp) :: log_evidence = 0, log_evidence_error = 0, khat = 0
        integer :: divergent = 0, evaluations = 0
        real(dp), allocatable, private :: z(:, :), y(:), shift(:, :, :), scale(:)
        integer, allocatable, private :: cell_of(:), order(:), first(:), offset(:), columns(:), part(:, :)
            !! part(i, l): coefficient that differs in column i of level l
        type(cell_t), allocatable, private :: cell(:)
        type(pool_t), allocatable, private :: pool(:)
            !! One for all cells, or with errors of the inputs one for each
        integer, allocatable, private :: lead(:), lengths(:)
            !! lengths: the different numbers of rows of a discharge
        real(dp), allocatable, private :: information(:)
        integer, private :: most = 1
        logical, private :: held = .false., diagonal = .false.
            !! diagonal: map has one element per column, b_i = center_i + map(i, i) w_i
    contains
        procedure :: setup, marginal, joint, approximate, sample, predict, update, coefficients, around
        procedure :: scale_index
    end type scaling_posterior_t

contains

    subroutine setup(self, x, y, level, discharge, constraint, value, prior, student, errors, &
            which, mean)
        class(scaling_posterior_t), intent(out) :: self
        real(dp), intent(in) :: x(:, :), y(:)
            !! Logarithms, x(row, input)
        type(hierarchy_level_t), intent(in) :: level(:)
            !! From the largest groups to the smallest, each group inside one of the level above
        integer, intent(in) :: discharge(:)
            !! Any number per row, equal for the rows of one discharge inside a smallest group. No
            !! elements: no discharges
        real(dp), intent(in) :: constraint(:, :), value(:)
            !! constraint(k, input)
        type(scaling_prior_t), intent(in) :: prior
        logical, intent(in) :: student
        real(dp), intent(in), optional :: errors(:, :, :)
            !! Covariances of the errors of (ln x, ln y)
        integer, intent(in), optional :: which(:)
            !! Covariance of each row, default 1. Equal for the rows of one discharge
        real(dp), intent(in), optional :: mean(:)
            !! Reference point of the inputs, default their mean
        integer :: n, p, i, k, l, g, groups, nt, covariance_of(size(y))
        logical :: good
        n = size(y); p = size(x, 2); self%n = n; self%p = p; self%level = level; self%prior = prior
        self%student = student; self%discharges = size(discharge) > 0; self%errors = present(errors)
        good = n > 0 .and. size(x, 1) == n .and. size(constraint, 2) == p &
            .and. size(constraint, 1) == size(value) .and. size(value) <= p &
            .and. (size(discharge) == n .or. size(discharge) == 0)
        covariance_of = 1
        if (present(which)) covariance_of = which
        if (self%errors) good = good .and. size(errors, 1) == p + 1 .and. size(errors, 2) == p + 1 &
            .and. minval(covariance_of) >= 1 .and. maxval(covariance_of) <= size(errors, 3)
        if (.not. good) return
        groups = 0
        do l = 1, size(level)
            if (size(level(l)%at) /= n) return
            if (minval(level(l)%at) < 1) return
            groups = max(groups, maxval(level(l)%at))
        end do
        self%mean = sum(x, 1)/n
        if (present(mean)) self%mean = mean
        call free_coefficients(self, constraint, value, good)
        if (.not. good) return

        allocate (self%z(n, p + 1)); self%y = y; self%z(:, 1) = 1
        do i = 1, p
            self%z(:, i + 1) = x(:, i) - self%mean(i)
        end do
        ! Means of the groups, the centres of their own exponents
        allocate (self%shift(p, groups, size(level)), self%columns(size(level)), &
            self%offset(size(level) + 1), self%part(p + 1, size(level)))
        self%shift = 0; self%offset(1) = 0; nt = 0
        do l = 1, size(level)
            do g = 1, maxval(level(l)%at)
                k = count(level(l)%at == g)
                if (k > 0) self%shift(:, g, l) = sum(self%z(:, 2:), 1, &
                    spread(level(l)%at == g, 2, p))/k
            end do
            self%columns(l) = merge(p + 1, 1, level(l)%slopes)
            self%part(:, l) = [(i, i=1, p + 1)]
            if (level(l)%slopes .and. allocated(level(l)%only)) then
                if (any(level(l)%only < 1 .or. level(l)%only > p)) return
                self%columns(l) = 1 + size(level(l)%only)
                self%part(2:self%columns(l), l) = level(l)%only + 1
            end if
            self%offset(l + 1) = self%offset(l) + self%columns(l)*maxval(level(l)%at)
            nt = nt + self%columns(l)
        end do
        self%scales = nt + 1 + merge(1, 0, self%discharges) + merge(1, 0, student)
        self%parameters = self%scales + self%free + self%offset(size(level) + 1)
        allocate (self%scale(self%scales)); self%scale = prior%row; k = 0
        do l = 1, size(level)
            self%scale(k + 1) = prior%group; self%scale(k + 2:k + self%columns(l)) = prior%slope
            k = k + self%columns(l)
        end do

        self%lead = pack([(i, i=1, p + 1)], [(i == 1 .or. any([(any(self%part(:self%columns(l), l) == i), &
            l=1, size(level))]), i=1, p + 1)])
        call find_cells(self, covariance_of)
        if (self%errors) call correct_inputs(self, errors, covariance_of, good)
        if (.not. good) return
        call find_discharges(self, discharge, good)
        if (good) self%status = POSTERIOR_OK
    end subroutine setup

    subroutine free_coefficients(self, constraint, value, good)
        ! Prior of b under the constraint: with v = b/s ~ N(0, 1) and the rows of C s orthonormal
        ! as Q, v = Q'd' + N w with the columns of N orthogonal to those of Q'
        class(scaling_posterior_t), intent(inout) :: self
        real(dp), intent(in) :: constraint(:, :), value(:)
        logical, intent(out) :: good
        real(dp) :: q(size(constraint, 2) + 1, size(constraint, 2) + 1), s(size(constraint, 2) + 1)
        real(dp) :: rhs(size(value)), v(size(s)), before, part
        integer :: found, k, i, pass, m
        m = size(s); s = self%prior%exponent; found = 0; rhs = value
        good = .false.
        if (allocated(self%prior%widths)) then
            if (size(self%prior%widths) /= m - 1) return
            s(2:) = self%prior%widths
        end if
        s(1) = self%prior%level
        do k = 1, size(value) + m
            if (k <= size(value)) then
                v = [0.0_dp, constraint(k, :)]*s
            else
                v = 0; v(k - size(value)) = 1
            end if
            before = norm2(v)
            do pass = 1, 2
                do i = 1, found
                    part = dot_product(q(:, i), v); v = v - part*q(:, i)
                    if (k <= size(value)) rhs(k) = rhs(k) - part*rhs(i)
                end do
            end do
            if (k <= size(value)) then
                ! Dependent rows of the constraint
                if (.not. norm2(v) > 1e-10_dp*before) return
                rhs(k) = rhs(k)/norm2(v)
            else if (.not. norm2(v) > 0.5_dp/sqrt(real(m, dp))) then
                cycle
            end if
            found = found + 1; q(:, found) = v/norm2(v)
            if (found == m) exit
        end do
        self%free = m - size(value); good = found == m
        self%center = s*matmul(q(:, :size(value)), rhs)
        self%map = spread(s, 2, self%free)*q(:, size(value) + 1:)
        self%diagonal = size(value) == 0 .and. .not. allocated(self%prior%known)
        if (allocated(self%prior%known) .and. good) call add_knowledge(self, good)
    end subroutine free_coefficients

    subroutine add_knowledge(self, good)
        ! With b = c + M w and w ~ N(0, 1), the statements K b = k +- s make w normal with the precision
        ! P = 1 + A'A = L L', A = K M/s, and the mean P^-1 A'(k - K c)/s. Again b = c' + M' w, w ~ N(0, 1)
        class(scaling_posterior_t), intent(inout) :: self
        logical, intent(out) :: good
        real(dp), allocatable :: a(:, :), precision(:, :), shift(:), turned(:, :)
        type(cholesky_factorization_t) :: factor
        type(fortnum_status_t) :: status
        integer :: i
        associate (k => self%prior%known, v => self%prior%known_value, s => self%prior%known_width)
            good = size(k, 2) == self%p .and. size(k, 1) == size(v) .and. size(v) == size(s)
            if (good) good = all(s > 0)
            if (.not. good) return
            a = matmul(k, self%map(2:, :))/spread(s, 2, self%free)
            shift = matmul((v - matmul(k, self%center(2:)))/s, a)
        end associate
        precision = matmul(transpose(a), a)
        do i = 1, self%free
            precision(i, i) = precision(i, i) + 1
        end do
        call factor%factorize(precision, status); good = status%code == FORTNUM_OK
        if (.not. good) return
        call factor%solve(shift, status)
        self%center = self%center + matmul(self%map, shift)
        ! M' L' = M
        turned = self%map
        do i = 1, self%free
            turned(:, i) = (turned(:, i) - matmul(turned(:, :i - 1), factor%lower(i, :i - 1)))/factor%lower(i, i)
        end do
        self%map = turned
    end subroutine add_knowledge

    subroutine find_cells(self, covariance_of)
        class(scaling_posterior_t), intent(inout) :: self
        integer, intent(in) :: covariance_of(:)
        integer :: key(size(self%level) + 1, self%n), chosen(size(self%level) + 1, self%n), k, l, c, cells
        do l = 1, size(self%level)
            key(l, :) = self%level(l)%at
        end do
        key(size(self%level) + 1, :) = covariance_of
        allocate (self%cell_of(self%n)); cells = 0
        do k = 1, self%n
            do c = cells, 1, -1
                if (all(chosen(:, c) == key(:, k))) exit
            end do
            if (c == 0) then
                cells = cells + 1; c = cells; chosen(:, c) = key(:, k)
            end if
            self%cell_of(k) = c
        end do
        allocate (self%cell(cells))
        do c = 1, cells
            self%cell(c)%group = chosen(:size(self%level), c)
            self%cell(c)%rows = count(self%cell_of == c)
        end do
    end subroutine find_cells

    subroutine correct_inputs(self, errors, covariance_of, good)
        ! Errors S, true inputs T = S V max(L - 1, 0) V'S from the observed covariance W of one
        ! smallest group with W V = S V L, V'S V = 1. That T maximises the likelihood.
        class(scaling_posterior_t), intent(inout) :: self
        real(dp), intent(in) :: errors(:, :, :)
        integer, intent(in) :: covariance_of(:)
        logical, intent(out) :: good
        real(dp) :: w(self%p, self%p), s(self%p, self%p), v(self%p, self%p), l(self%p), work(40*self%p)
        real(dp) :: t(self%p, self%p), inverse(self%p, self%p), gain(self%p + 1, self%p)
        real(dp) :: cross(self%p + 1, self%p), mean(self%p), ridge(self%p), delta(self%p)
        integer, allocatable :: rows(:), lowest(:)
        integer :: g, k, c, i, j, p, info
        interface
            subroutine dsygv(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, info)
                import :: dp
                integer, intent(in) :: itype, n, lda, ldb, lwork
                character, intent(in) :: jobz, uplo
                real(dp), intent(inout) :: a(lda, *), b(ldb, *)
                real(dp), intent(out) :: w(*), work(*)
                integer, intent(out) :: info
            end subroutine dsygv
        end interface
        p = self%p; good = .true.
        allocate (lowest(self%n)); lowest = 1
        if (size(self%level) > 0) lowest = self%level(size(self%level))%at
        do i = 1, p
            ! Inputs without error keep a negligible one, so that S can be factorised
            ridge(i) = 1e-8_dp*sum(self%z(:, i + 1)**2)/self%n + 1e-30_dp
        end do
        do g = 1, maxval(lowest)
            rows = pack([(k, k=1, self%n)], lowest == g)
            if (size(rows) == 0) cycle
            mean = sum(self%z(rows, 2:), 1)/size(rows)
            do j = 1, p
                do i = 1, p
                    w(i, j) = sum((self%z(rows, i + 1) - mean(i))*(self%z(rows, j + 1) - mean(j))) &
                        /max(1, size(rows) - 1)
                    s(i, j) = sum(errors(i, j, covariance_of(rows)))/size(rows)
                end do
                s(j, j) = s(j, j) + ridge(j)
            end do
            v = w; inverse = s
            call dsygv(1, 'V', 'U', p, v, p, inverse, p, l, work, size(work), info)
            if (info /= 0) then
                good = .false.; return
            end if
            v = matmul(s, v)
            t = matmul(v*spread(max(l - 1, 0.0_dp), 1, p), transpose(v))
            do c = 1, size(self%cell)
                k = findloc(self%cell_of, c, 1)
                if (lowest(k) /= g) cycle
                ! Regression of (true x, error of y) on the observed x
                associate (e => errors(:, :, covariance_of(k)))
                    cross(:p, :) = t; cross(p + 1, :) = e(p + 1, :p)
                    call invert(t + e(:p, :p), ridge, inverse, good)
                    if (.not. good) return
                    gain = matmul(cross, inverse)
                    allocate (self%cell(c)%error(p + 1, p + 1))
                    associate (rest => self%cell(c)%error)
                        rest = 0; rest(:p, :p) = t; rest(p + 1, p + 1) = e(p + 1, p + 1)
                        rest = rest - matmul(gain, transpose(cross))
                    end associate
                end associate
                do k = 1, self%n
                    if (self%cell_of(k) /= c) cycle
                    delta = self%z(k, 2:) - mean
                    self%z(k, 2:) = mean + matmul(gain(:p, :), delta)
                    self%y(k) = self%y(k) - dot_product(gain(p + 1, :), delta)
                end do
            end do
        end do
    end subroutine correct_inputs

    subroutine invert(a, ridge, inverse, good)
        real(dp), intent(in) :: a(:, :), ridge(:)
        real(dp), intent(out) :: inverse(:, :)
        logical, intent(out) :: good
        real(dp) :: scaled(size(a, 1), size(a, 1)), d(size(a, 1))
        type(cholesky_factorization_t) :: factor
        type(fortnum_status_t) :: status
        integer :: i
        d = [(1/sqrt(a(i, i) + ridge(i)), i=1, size(d))]
        scaled = a
        do i = 1, size(d)
            scaled(i, i) = scaled(i, i) + ridge(i)
        end do
        scaled = spread(d, 2, size(d))*scaled*spread(d, 1, size(d))
        call factor%factorize(scaled, status); good = status%code == FORTNUM_OK
        if (.not. good) return
        inverse = 0
        do i = 1, size(d)
            inverse(i, i) = 1
        end do
        call factor%solve(inverse, status)
        inverse = spread(d, 2, size(d))*inverse*spread(d, 1, size(d))
    end subroutine invert

    subroutine find_discharges(self, discharge, good)
        ! Rows ordered by cell and discharge, and the sums over them
        class(scaling_posterior_t), intent(inout) :: self
        integer, intent(in) :: discharge(:)
        logical, intent(out) :: good
        integer, allocatable :: rows(:)
        logical :: taken(self%n)
        integer :: c, k, i, found, filled, q
        good = .true.; q = self%p + 2
        allocate (self%order(self%n), self%first(self%n + 1))
        taken = .false.; found = 0; filled = 0
        do k = 1, self%n
            if (taken(k)) cycle
            found = found + 1; self%first(found) = filled + 1
            if (self%discharges) then
                rows = pack([(i, i=k, self%n)], self%cell_of(k:) == self%cell_of(k) &
                    .and. discharge(k:) == discharge(k))
            else
                rows = [k]
            end if
            self%order(filled + 1:filled + size(rows)) = rows
            filled = filled + size(rows); taken(rows) = .true.; self%most = max(self%most, size(rows))
        end do
        self%first(found + 1) = filled + 1; self%first = self%first(:found + 1)
        associate (long => self%first(2:) - self%first(:found))
            self%lengths = pack([(i, i=1, self%most)], [(any(long == i), i=1, self%most)])
        end associate
        allocate (self%pool(merge(size(self%cell), 1, self%errors)))
        call add_rows(self)
    end subroutine find_discharges

    subroutine add_rows(self, weight)
        ! Sums over the rows with one weight per discharge, default 1
        class(scaling_posterior_t), intent(inout) :: self
        real(dp), intent(in), optional :: weight(:)
        real(dp), allocatable :: rows(:, :), totals(:, :), full(:, :)
        integer :: shots(size(self%first) - 1), cell_of(size(self%first) - 1), c, d, k, i, j, m, q, n, found, at
        q = self%p + 2; cell_of = self%cell_of(self%order(self%first(:size(shots))))
        if (.not. allocated(self%pool(1)%sums)) then
            do c = 1, size(self%pool)
                allocate (self%pool(c)%sums(q*(q + 1)/2, size(self%lengths) + 1))
            end do
        end if
        do c = 1, size(self%pool)
            self%pool(c)%sums = 0
        end do
        allocate (full(q, q))
        do c = 1, size(self%cell)
            associate (cell => self%cell(c), pool => self%pool(min(c, size(self%pool))))
                if (.not. allocated(cell%square)) allocate (cell%square(q, size(self%lead)), &
                    cell%sums(q, size(self%lead), size(self%lengths)), cell%count(size(self%lengths)))
                cell%square = 0
                do k = 1, size(self%lengths)
                    m = self%lengths(k); found = 0
                    do d = 1, size(shots)
                        if (cell_of(d) /= c .or. self%first(d + 1) - self%first(d) /= m) cycle
                        found = found + 1; shots(found) = d
                    end do
                    cell%count(k) = found; cell%sums(:, :, k) = 0
                    if (found == 0) cycle
                    allocate (rows(q, found*m), totals(q, found)); totals = 0; n = 0
                    do d = 1, found
                        do i = self%first(shots(d)), self%first(shots(d) + 1) - 1
                            n = n + 1; rows(:q - 1, n) = self%z(self%order(i), :); rows(q, n) = self%y(self%order(i))
                            if (present(weight)) rows(:, n) = rows(:, n)*sqrt(weight(shots(d)))
                            totals(:, d) = totals(:, d) + rows(:, n)
                        end do
                    end do
                    cell%square = cell%square + matmul(rows, transpose(rows(self%lead, :)))
                    cell%sums(:, :, k) = matmul(totals, transpose(totals(self%lead, :)))
                    do i = 1, 2
                        if (i == 1) call dsyrk('L', 'N', q, n, 1.0_dp, rows, q, 0.0_dp, full, q)
                        if (i == 2) call dsyrk('L', 'N', q, found, 1.0_dp, totals, q, 0.0_dp, full, q)
                        at = 0
                        do j = 1, q
                            associate (to => pool%sums(at + 1:at + q - j + 1, merge(1, k + 1, i == 1)))
                                to = to + full(j:, j)
                            end associate
                            at = at + q - j + 1
                        end do
                    end do
                    deallocate (rows, totals)
                end do
            end associate
        end do
    end subroutine add_rows

    pure integer function scale_index(self, level, column) result(k)
        !! Position in theta of ln of the standard deviation of the value (column = 1) or of exponent
        !! column - 1 between the groups of `level`. level = 0: of rows (1), of discharges (2), of
        !! ln(degrees of freedom - 1) (3)
        class(scaling_posterior_t), intent(in) :: self
        integer, intent(in) :: level, column
        k = sum(self%columns)
        if (level > 0) then
            k = sum(self%columns(:level - 1)) + column
        else if (column == 1) then
            k = k + 1
        else if (column == 2) then
            k = k + 2
        else
            k = self%scales
        end if
    end function scale_index

    pure subroutine prior_of_scales(self, t, f, g)
        ! ln of the density of t = ln(standard deviation), and of ln(degrees of freedom - 1)
        class(scaling_posterior_t), intent(in) :: self
        real(dp), intent(in) :: t(:)
        real(dp), intent(out) :: f, g(:)
        real(dp) :: d, r
        integer :: i, last
        f = 0; d = self%prior%degrees; last = self%scales - merge(1, 0, self%student)
        do i = 1, min(last, size(t))
            r = (exp(t(i))/self%scale(i))**2
            if (d > 0) then
                f = f + log(2.0_dp) + log_gamma((d + 1)/2) - log_gamma(d/2) - 0.5_dp*log(d*pi) &
                    - log(self%scale(i)) - 0.5_dp*(d + 1)*log(1 + r/d) + t(i)
                g(i) = 1 - (d + 1)*r/(d + r)
            else
                f = f + log(2.0_dp) - 0.5_dp*(ln_2pi + r) - log(self%scale(i)) + t(i)
                g(i) = 1 - r
            end if
        end do
        if (size(t) > last) then
            r = (t(size(t)) - self%prior%student(1))/self%prior%student(2)
            f = f - 0.5_dp*(r**2 + ln_2pi) - log(self%prior%student(2))
            g(size(t)) = -r/self%prior%student(2)
        end if
    end subroutine prior_of_scales

    pure subroutine local_columns(self, c, t, index, matrix)
        ! Coefficients `lead` of z in cell c: common law + matrix (w, eta)(index). The index ascends
        class(scaling_posterior_t), intent(in) :: self
        integer, intent(in) :: c
        real(dp), intent(in) :: t(:)
        integer, intent(out) :: index(:)
        real(dp), intent(out) :: matrix(:, :)
        integer :: l, i, k, g
        matrix = 0; k = 0
        do l = 1, size(self%level)
            g = self%cell(c)%group(l)
            do i = 1, self%columns(l)
                k = k + 1
                index(k) = merge(0, self%free, self%held) + self%offset(l) + (g - 1)*self%columns(l) + i
                matrix(findloc(self%lead, self%part(i, l), 1), k) = exp(t(k))
                if (i > 1) matrix(1, k) = -exp(t(k))*self%shift(self%part(i, l) - 1, g, l)
            end do
        end do
    end subroutine local_columns

    subroutine marginal(self, t, f, gradient, good, mean, factor)
        !! ln of the density of t and the data for normal errors, all other parameters integrated out,
        !! with every constant. Given t the others are normal with `mean` and the precision `factor`.
        class(scaling_posterior_t), intent(in) :: self
        real(dp), intent(in) :: t(:)
        real(dp), intent(out) :: f, gradient(:)
        logical, intent(out) :: good
        real(dp), intent(out), allocatable, optional :: mean(:)
        type(cholesky_factorization_t), intent(out), optional :: factor
        call evaluate(self, t, f, good, gradient, mean, factor)
    end subroutine marginal

    subroutine evaluate(self, t, f, good, gradient, mean, factor)
        ! `marginal`, without the gradient at a third of the cost. The coefficients are center + map w + E eta,
        ! E has only the rows `lead`. So the block of w needs the sums over all cells, and only the blocks with
        ! eta those of each cell
        class(scaling_posterior_t), intent(in) :: self
        real(dp), intent(in) :: t(:)
        real(dp), intent(out) :: f
        logical, intent(out) :: good
        real(dp), intent(out), optional :: gradient(:)
        real(dp), intent(out), allocatable, optional :: mean(:)
        type(cholesky_factorization_t), intent(out), optional :: factor
        real(dp), allocatable :: a(:, :), rhs(:), m(:), inverse(:, :), packed(:), columns(:, :), local(:, :)
        real(dp), dimension(size(self%lead), sum(self%columns)) :: matrix
        real(dp) :: strip(self%p + 2, size(self%lead)), common(self%p + 2), slope(self%scales)
        real(dp) :: bent(size(self%lead), size(self%lead)), own(size(self%lead))
        real(dp) :: h, ratio, dh, dd, t2, constant, of_sums(size(self%lengths) + 1)
        real(dp), dimension(size(self%lengths) + 1, size(self%pool)) :: value, in_h, in_t
        real(dp) :: lost(size(self%lengths))
        integer :: index(size(matrix, 2)), c, q, i, j, k, l, g, unknown, row_at, n, at, info
        type(cholesky_factorization_t) :: chol
        type(fortnum_status_t) :: status
        q = self%p + 1; n = merge(0, self%free, self%held); unknown = self%offset(size(self%offset)) + n
        allocate (a(unknown, unknown), rhs(unknown), columns(size(index), q), local(size(index), q + 1))
        call prior_of_scales(self, t(:size(t)), f, slope(:size(t)))
        row_at = self%scale_index(0, 1); t2 = 0
        if (self%discharges) t2 = exp(2*t(row_at + 1))
        a = 0; rhs = 0; constant = self%n*ln_2pi
        do i = 1, unknown
            a(i, i) = 1
        end do
        do c = 1, size(self%pool)
            ! Sum over discharges of (z, y)' V^-1 (z, y), V = h + t2 11', from the sums, and its derivatives
            ! with respect to h and t2
            h = exp(2*t(row_at)) + self%cell(c)%extra; ratio = t2/h
            lost = 1/(1 + ratio*self%lengths)
            value(:, c) = [1.0_dp, -ratio*lost]/h
            in_h(:, c) = [-1.0_dp, ratio*lost*(1 + lost)]/h**2; in_t(:, c) = [0.0_dp, -lost**2]/h**2
            packed = matmul(self%pool(c)%sums, value(:, c))
            common = times_packed(packed, [self%center, -1.0_dp])
            constant = constant + dot_product(common, [self%center, -1.0_dp])
            if (self%held) cycle
            rhs(:n) = rhs(:n) - matmul(common(:q), self%map)
            at = 0
            if (self%diagonal) then
                do j = 1, n
                    a(j:n, j) = a(j:n, j) + packed(at + 1:at + n - j + 1)*self%map(j, j)*[(self%map(i, i), i=j, n)]
                    at = at + q + 2 - j
                end do
            else
                a(:n, :n) = a(:n, :n) + matmul(transpose(self%map), matmul(unpacked(packed, q), self%map))
            end if
        end do
        do c = 1, size(self%cell)
            associate (cell => self%cell(c), v => value(:, min(c, size(self%pool))))
                h = exp(2*t(row_at)) + cell%extra
                constant = constant + cell%rows*log(h) + sum(cell%count*log(1 + t2/h*self%lengths))
                call local_columns(self, c, t, index, matrix)
                strip = v(1)*cell%square
                do k = 1, size(self%lengths)
                    if (cell%count(k) > 0) strip = strip + v(k + 1)*cell%sums(:, :, k)
                end do
                local = matmul(transpose(matrix), transpose(strip))
                rhs(index) = rhs(index) - matmul(local, [self%center, -1.0_dp])
                if (.not. self%held) then
                    call times_map(self, local, columns)
                    do j = 1, n
                        a(index, j) = a(index, j) + columns(:, j)
                    end do
                end if
                a(index, index) = a(index, index) + matmul(local(:, self%lead), matrix)
            end associate
        end do
        m = rhs; good = .true.
        if (unknown > 0) then
            call chol%factorize(a, status); good = status%code == FORTNUM_OK
            if (.not. good) return
            call chol%solve(m, status)
            constant = constant + 2*sum(log([(chol%lower(i, i), i=1, unknown)]))
        end if
        f = f - 0.5_dp*(constant - dot_product(rhs, m))
        if (present(gradient)) then
            ! Mean of (coefficients, -1)(coefficients, -1)' times the derivatives of the sums
            inverse = a
            if (unknown > 0) then
                inverse = chol%lower
                call dpotri('L', unknown, inverse, unknown, info)
            end if
            dh = 0; dd = 0
            if (.not. self%held) then
                common = [self%center + matmul(self%map, m(:n)), -1.0_dp]
                packed = mean_square(self, inverse(:n, :n), common)
            else
                common = [self%center, -1.0_dp]; packed = mean_square(self, inverse(:0, :0), common)
            end if
            do c = 1, size(self%pool)
                of_sums = matmul(packed, self%pool(c)%sums)
                dh = dh - 0.5_dp*dot_product(of_sums, in_h(:, c)); dd = dd - 0.5_dp*dot_product(of_sums, in_t(:, c))
            end do
            do c = 1, size(self%cell)
                associate (cell => self%cell(c), at_pool => min(c, size(self%pool)))
                    call local_columns(self, c, t, index, matrix)
                    h = exp(2*t(row_at)) + cell%extra; lost = 1/(1 + t2/h*self%lengths)
                    dh = dh - 0.5_dp*(cell%rows - sum(cell%count*t2/h*self%lengths*lost))/h
                    dd = dd - 0.5_dp*sum(cell%count*self%lengths*lost)/h
                    own = matmul(matrix, m(index))
                    strip = spread(common, 2, size(own))*spread(own, 1, q + 1)
                    if (.not. self%held) strip(:q, :) = strip(:q, :) &
                        + matmul(self%map, matmul(transpose(inverse(index, :n)), transpose(matrix)))
                    bent = symmetric(inverse, index, matrix) + spread(own, 2, size(own))*spread(own, 1, size(own))
                    strip = 2*strip
                    strip(self%lead, :) = strip(self%lead, :) + bent
                    of_sums = [sum(strip*cell%square), (sum(strip*cell%sums(:, :, k)), k=1, size(self%lengths))]
                    dh = dh - 0.5_dp*dot_product(of_sums, in_h(:, at_pool))
                    dd = dd - 0.5_dp*dot_product(of_sums, in_t(:, at_pool))
                end associate
            end do
            k = 0
            do l = 1, size(self%level)
                do i = 1, self%columns(l)
                    k = k + 1
                    do g = n + self%offset(l) + i, n + self%offset(l + 1), self%columns(l)
                        slope(k) = slope(k) + m(g)**2 + inverse(g, g) - 1
                    end do
                end do
            end do
            slope(row_at) = slope(row_at) + 2*exp(2*t(row_at))*dh
            if (self%discharges) slope(row_at + 1) = slope(row_at + 1) + 2*t2*dd
            gradient = slope(:size(gradient))
        end if
        if (present(mean)) mean = m
        if (present(factor)) factor = chol
    end subroutine evaluate

    pure subroutine times_map(self, a, product)
        ! a map, whose columns hold one element each without constraint
        class(scaling_posterior_t), intent(in) :: self
        real(dp), intent(in) :: a(:, :)
        real(dp), intent(out) :: product(:, :)
        integer :: i
        product = 0
        if (self%diagonal) then
            do i = 1, self%free
                product(:, i) = a(:, i)*self%map(i, i)
            end do
        else
            product(:, :self%free) = matmul(a(:, :self%p + 1), self%map)
        end if
    end subroutine times_map

    pure function mean_square(self, covariance, common) result(packed)
        ! Lower triangle of map covariance map' + common common', elements beside the diagonal twice, so that the sum
        ! over the triangle is the one over the matrix. Only the lower triangle of `covariance` is used
        class(scaling_posterior_t), intent(in) :: self
        real(dp), intent(in) :: covariance(:, :), common(:)
        real(dp) :: packed(size(common)*(size(common) + 1)/2)
        real(dp), allocatable :: full(:, :)
        integer :: i, j, n, q, at
        n = size(covariance, 1); q = size(common) - 1; at = 0
        if (n > 0 .and. .not. self%diagonal) then
            full = covariance
            do j = 2, n
                full(:j - 1, j) = full(j, :j - 1)
            end do
            full = matmul(self%map, matmul(full, transpose(self%map)))
        end if
        do j = 1, q + 1
            associate (column => packed(at + 1:at + q + 2 - j))
                column = common(j)*common(j:)
                if (n > 0 .and. j <= q) then
                    if (self%diagonal) then
                        column(:n - j + 1) = column(:n - j + 1) + self%map(j, j)*covariance(j:, j)*[(self%map(i, i), i=j, n)]
                    else
                        column(:q - j + 1) = column(:q - j + 1) + full(j:, j)
                    end if
                end if
                column(2:) = 2*column(2:)
            end associate
            at = at + q + 2 - j
        end do
    end function mean_square

    pure function symmetric(inverse, index, matrix) result(product)
        ! matrix inverse(index, index) matrix' from the lower triangle, index ascending
        real(dp), intent(in) :: inverse(:, :), matrix(:, :)
        integer, intent(in) :: index(:)
        real(dp) :: product(size(matrix, 1), size(matrix, 1)), part(size(index), size(index))
        integer :: j
        part = inverse(index, index)
        do j = 2, size(index)
            part(:j - 1, j) = part(j, :j - 1)
        end do
        product = matmul(matrix, matmul(part, transpose(matrix)))
    end function symmetric

    pure function times_packed(packed, x) result(y)
        real(dp), intent(in) :: packed(:), x(:)
        real(dp) :: y(size(x))
        integer :: j, at, n
        y = 0; at = 0; n = size(x)
        do j = 1, n
            y(j:) = y(j:) + packed(at + 1:at + n - j + 1)*x(j)
            y(j) = y(j) + dot_product(packed(at + 2:at + n - j + 1), x(j + 1:))
            at = at + n - j + 1
        end do
    end function times_packed

    pure function unpacked(packed, n) result(full)
        ! The leading n x n part of a matrix with n + 1 rows
        real(dp), intent(in) :: packed(:)
        integer, intent(in) :: n
        real(dp) :: full(n, n)
        integer :: j, at
        at = 0
        do j = 1, n
            full(j:, j) = packed(at + 1:at + n - j + 1); full(j, j:) = full(j:, j)
            at = at + n - j + 2
        end do
    end function unpacked

    subroutine around(self, curve, t, f, in_t, in_curve, good)
        !! ln of the density of t and the data if the common law is the given `curve` of ln y at the rows,
        !! linear or not, with the deviations of the groups and discharges integrated out. Normal errors
        class(scaling_posterior_t), intent(inout) :: self
        real(dp), intent(in) :: curve(:), t(:)
        real(dp), intent(out) :: f, in_t(:), in_curve(:)
        logical, intent(out) :: good
        real(dp), allocatable :: m(:), total(:)
        real(dp) :: r(self%n), gamma(size(self%lead), size(self%cell)), matrix(size(self%lead), sum(self%columns)), h, t2, shared
        integer :: index(size(matrix, 2)), c, k, i, j, q, last
        logical :: was_held
        q = self%p + 2; r = self%y - curve; was_held = self%held; self%held = .true.
        self%center = 0
        allocate (total(size(self%lead) + 1)); last = size(self%pool(1)%sums, 1)
        ! With center = 0 and no common law only the columns `lead` and r enter
        do c = 1, size(self%cell)
            self%cell(c)%square(q, :) = 0; self%cell(c)%sums(q, :, :) = 0
        end do
        do c = 1, size(self%pool)
            self%pool(c)%sums(last, :) = 0
        end do
        do k = 1, size(self%first) - 1
            total = 0; c = self%cell_of(self%order(self%first(k)))
            j = findloc(self%lengths, self%first(k + 1) - self%first(k), 1)
            associate (cell => self%cell(c), pool => self%pool(min(c, size(self%pool))), lead => self%lead, &
                    rows => self%order(self%first(k):self%first(k + 1) - 1))
                do i = 1, size(rows)
                    cell%square(q, :) = cell%square(q, :) + self%z(rows(i), lead)*r(rows(i))
                    total = total + [self%z(rows(i), lead), r(rows(i))]
                end do
                associate (sum_r => total(size(total)))
                    cell%sums(q, :, j) = cell%sums(q, :, j) + total(:size(lead))*sum_r
                    pool%sums(last, 1) = pool%sums(last, 1) + sum(r(rows)**2)
                    pool%sums(last, j + 1) = pool%sums(last, j + 1) + sum_r**2
                end associate
            end associate
        end do
        call self%marginal(t, f, in_t, good, m)
        if (.not. good) then
            self%held = was_held
            return
        end if
        ! V^-1 r = D^-1 (r - deviations at their mean), D: rows and discharges
        h = exp(2*t(self%scale_index(0, 1))); t2 = 0
        if (self%discharges) t2 = exp(2*t(self%scale_index(0, 2)))
        do c = 1, size(self%cell)
            call local_columns(self, c, t, index, matrix)
            gamma(:, c) = matmul(matrix, m(index))
        end do
        self%held = was_held
        do k = 1, size(self%first) - 1
            associate (rows => self%order(self%first(k):self%first(k + 1) - 1))
                in_curve(rows) = r(rows) - matmul(self%z(rows, self%lead), gamma(:, self%cell_of(rows(1))))
                shared = t2*sum(in_curve(rows))/(h + t2*size(rows))
                in_curve(rows) = (in_curve(rows) - shared)/h
            end associate
        end do
    end subroutine around

    pure subroutine cell_coefficients(self, c, theta, gamma)
        class(scaling_posterior_t), intent(in) :: self
        integer, intent(in) :: c
        real(dp), intent(in) :: theta(:)
        real(dp), intent(out) :: gamma(:)
        integer :: l, i, k, at, g
        real(dp) :: part
        gamma = self%center + matmul(self%map, theta(self%scales + 1:self%scales + self%free)); k = 0
        do l = 1, size(self%level)
            g = self%cell(c)%group(l)
            at = self%scales + self%free + self%offset(l) + (g - 1)*self%columns(l)
            do i = 1, self%columns(l)
                k = k + 1; part = exp(theta(k))*theta(at + i)
                gamma(self%part(i, l)) = gamma(self%part(i, l)) + part
                if (i > 1) gamma(1) = gamma(1) - part*self%shift(self%part(i, l) - 1, g, l)
            end do
        end do
    end subroutine cell_coefficients

    subroutine joint(self, theta, f, gradient)
        !! ln of the density of all parameters and the data, with every constant
        class(scaling_posterior_t), intent(in) :: self
        real(dp), intent(in) :: theta(:)
        real(dp), intent(out) :: f, gradient(:)
        real(dp) :: gamma(self%p + 1, size(self%cell)), h(size(self%cell))
        real(dp) :: slope(self%p + 1, size(self%cell)), dh(size(self%cell)), bend(self%p + 1)
        real(dp) :: value(self%most), dvalue(self%most), r(self%most), s, a, q, t2, c, nu, w, dd, dnu, u, part
        integer :: k, i, j, l, m, at, g, n, row_at, cell, last
        n = self%p; row_at = self%scale_index(0, 1); last = self%scales + self%free
        gradient = 0
        call prior_of_scales(self, theta(:self%scales), f, gradient(:self%scales))
        f = f - 0.5_dp*(sum(theta(self%scales + 1:)**2) + (size(theta) - self%scales)*ln_2pi)
        gradient(self%scales + 1:) = -theta(self%scales + 1:)
        t2 = 0; nu = 0; dd = 0; dnu = 0; dh = 0; slope = 0
        if (self%discharges) t2 = exp(2*theta(row_at + 1))
        value = -0.5_dp*ln_2pi*[(m, m=1, self%most)]
        if (self%student) then
            nu = 1 + exp(theta(self%scales))
            do m = 1, self%most
                value(m) = log_gamma((nu + m)/2) - log_gamma(nu/2) - 0.5_dp*m*log(nu*pi)
                dvalue(m) = 0.5_dp*(real(digamma_complex(cmplx((nu + m)/2, 0, dp)), dp) &
                    - real(digamma_complex(cmplx(nu/2, 0, dp)), dp) - m/nu)
            end do
        end if
        do cell = 1, size(self%cell)
            call cell_coefficients(self, cell, theta, gamma(:, cell))
            h(cell) = exp(2*theta(row_at))
            if (self%errors) then
                associate (e => self%cell(cell)%error, v => gamma(2:, cell))
                    h(cell) = h(cell) + dot_product(v, matmul(e(:n, :n), v)) &
                        + 2*dot_product(v, e(:n, n + 1)) + e(n + 1, n + 1)
                end associate
            end if
        end do
        do k = 1, size(self%first) - 1
            m = self%first(k + 1) - self%first(k); cell = self%cell_of(self%order(self%first(k)))
            do i = 1, m
                j = self%order(self%first(k) + i - 1)
                r(i) = (self%y(j) - dot_product(self%z(j, :), gamma(:, cell)))/h(cell)
            end do
            s = sum(r(:m)); a = m/h(cell); c = t2/(1 + t2*a)
            q = h(cell)*sum(r(:m)**2) - c*s**2
            f = f + value(m) - 0.5_dp*(m*log(h(cell)) + log(1 + t2*a))
            if (self%student) then
                f = f - 0.5_dp*(nu + m)*log(1 + q/nu); w = 0.5_dp*(nu + m)/(nu + q)
                dnu = dnu + dvalue(m) - 0.5_dp*log(1 + q/nu) + w*q/nu
            else
                f = f - 0.5_dp*q; w = 0.5_dp
            end if
            do i = 1, m
                u = r(i) - c*s/h(cell); j = self%order(self%first(k) + i - 1)
                slope(:, cell) = slope(:, cell) + 2*w*u*self%z(j, :)
                dh(cell) = dh(cell) - 0.5_dp*(1/h(cell) - c/h(cell)**2) + w*u**2
            end do
            dd = dd - 0.5_dp*a/(1 + t2*a) + w*(s/(1 + t2*a))**2
        end do
        do cell = 1, size(self%cell)
            bend = slope(:, cell)
            if (self%errors) bend(2:) = bend(2:) + 2*dh(cell)*( &
                matmul(self%cell(cell)%error(:n, :n), gamma(2:, cell)) + self%cell(cell)%error(:n, n + 1))
            gradient(self%scales + 1:last) = gradient(self%scales + 1:last) + matmul(bend, self%map)
            k = 0
            do l = 1, size(self%level)
                g = self%cell(cell)%group(l); at = last + self%offset(l) + (g - 1)*self%columns(l)
                do i = 1, self%columns(l)
                    k = k + 1; part = bend(self%part(i, l))
                    if (i > 1) part = part - bend(1)*self%shift(self%part(i, l) - 1, g, l)
                    part = part*exp(theta(k))
                    gradient(at + i) = gradient(at + i) + part
                    gradient(k) = gradient(k) + part*theta(at + i)
                end do
            end do
        end do
        gradient(row_at) = gradient(row_at) + 2*exp(2*theta(row_at))*sum(dh)
        if (self%discharges) gradient(row_at + 1) = gradient(row_at + 1) + 2*t2*dd
        if (self%student) gradient(self%scales) = gradient(self%scales) + (nu - 1)*dnu
    end subroutine joint

    subroutine approximate(self, draws, seed, start_at)
        !! Normal approximation of `marginal` at its maximum, corrected by importance sampling with
        !! `draws` points, repeated with the mean and covariance found if the weights are uneven. Gives the
        !! evidence, draws of all parameters and khat, above 0.7 of which the result is unreliable.
        !! Student errors are treated as normal here. Without draws only the evidence of the normal approximation
        !! and `mode`, from where `start_at` can take up the search again.
        class(scaling_posterior_t), intent(inout) :: self
        integer, intent(in) :: draws
        integer(int64), intent(in) :: seed
        real(dp), intent(in), optional :: start_at(:)
        integer, parameter :: tail_degrees = 5
        type(scaling_posterior_t) :: normal
        type(bfgs_result_t) :: result
        type(cholesky_factorization_t) :: chol, precision
        type(fortnum_status_t) :: status
        type(rng_t) :: generator
        real(dp), allocatable :: start(:), best(:), up(:), points(:, :), m(:)
        real(dp), allocatable :: kept(:, :), share(:)
        real(dp), allocatable :: weight(:), smooth(:), gamma(:), noise(:), all(:), centred(:, :), inverse(:, :)
        real(dp) :: f, top, chi, u, total
        integer :: k, i, j, s, c, pass
        logical :: good, found
        logical, allocatable :: valid(:)
        if (self%status == POSTERIOR_INVALID) return
        select type (self)
        type is (scaling_posterior_t)
            normal = self
        end select
        normal%student = .false.; normal%scales = self%scales - merge(1, 0, self%student)
        normal%parameters = self%parameters - merge(1, 0, self%student)
        s = normal%scales; self%status = POSTERIOR_NO_MODE
        allocate (up(s), points(s, draws), weight(draws), smooth(draws), noise(s), valid(draws))
        allocate (gamma(self%p + 1), all(normal%parameters))
        ! The errors of the inputs enter the variance of a row with the exponents of the last pass
        do pass = 1, merge(6, 1, self%errors)
            top = -huge(top); found = .false.
            do k = 1, 3
                ! The density can have several maxima
                allocate (start(s)); start = log(0.1_dp*5.0_dp**(k - 2))
                if (pass > 1) start = best
                if (present(start_at) .and. pass == 1) start = start_at
                call bfgs_minimize(negative, start, normal, result, &
                    bfgs_options_t(gradient_tolerance=1e-8_dp))
                if (result%gradient_norm < 1e-5_dp .and. -result%value > top) then
                    top = -result%value; self%mode = start; found = .true.
                end if
                deallocate (start)
                if (pass > 1 .or. present(start_at)) exit
            end do
            if (.not. found) return
            best = self%mode
            call refine(normal, best, chol, good)
            if (.not. good) return
            self%mode = best
            call normal%marginal(best, f, up, good, m, precision)
            self%log_evidence = f + 0.5_dp*s*ln_2pi - sum(log([(chol%lower(i, i), i=1, s)]))
            if (.not. self%errors) exit
            all = [best, m]
            do c = 1, size(normal%cell)
                call cell_coefficients(normal, c, all, gamma)
                associate (e => normal%cell(c)%error, v => gamma(2:), n => self%p)
                    normal%cell(c)%extra = dot_product(v, matmul(e(:n, :n), v)) &
                        + 2*dot_product(v, e(:n, n + 1)) + e(n + 1, n + 1)
                end associate
            end do
        end do
        if (draws == 0) then
            self%status = POSTERIOR_OK
            return
        end if
        self%cell = normal%cell
        ! Precision i that the data give each deviation s eta: eta has the variance 1/(1 + i s^2)
        allocate (inverse(size(m), size(m))); inverse = 0
        do i = 1, size(m)
            inverse(i, i) = 1
        end do
        if (size(m) > 0) call precision%solve(inverse, status)
        self%information = [(1/max(inverse(i, i), 1e-12_dp) - 1, i=self%free + 1, size(m))]
        k = 0; j = 0
        do c = 1, size(self%level)
            do i = 1, self%columns(c)
                k = k + 1
                self%information(j + i:self%offset(c + 1):self%columns(c)) = exp(-2*best(k)) &
                    *max(self%information(j + i:self%offset(c + 1):self%columns(c)), 0.0_dp)
            end do
            j = self%offset(c + 1)
        end do
        ! Inverse of the second derivatives, the covariance of the first proposal
        self%covariance = spread(0*best, 2, s)
        do i = 1, s
            self%covariance(i, i) = 1
        end do
        call chol%solve(self%covariance, status)
        call rng_seed(generator, seed, status)
        deallocate (up)
        do pass = 1, 4
            call chol%factorize(self%covariance, status)
            if (status%code /= FORTNUM_OK .and. pass == 1) return
            if (status%code /= FORTNUM_OK) exit
            ! Student proposal: wider than the posterior in all directions
            do k = 1, draws
                do i = 1, s
                    call rng_normal(generator, noise(i))
                end do
                chi = 0
                do i = 1, tail_degrees
                    call rng_normal(generator, u); chi = chi + u**2
                end do
                noise = noise/sqrt(chi/tail_degrees); smooth(k) = sum(noise**2)
                points(:, k) = best + matmul(chol%lower, noise)
            end do
            !$omp parallel do private(f) schedule(static)
            do k = 1, draws
                call evaluate(normal, points(:, k), f, valid(k))
                weight(k) = f + 0.5_dp*(tail_degrees + s)*log(1 + smooth(k)/tail_degrees)
            end do
            !$omp end parallel do
            ! Among many draws a few have a standard deviation near e^20, with which the matrix has no factor in
            ! double precision. The prior leaves them no weight
            good = count(.not. valid) <= draws/1000
            if (.not. good .and. pass == 1) return
            ! Uneven weights can give a proposal too wide to evaluate: the pass before it stays, with its khat
            if (.not. good) exit
            where (.not. valid) weight = minval(weight, valid)
            weight = weight - (log_gamma(0.5_dp*(tail_degrees + s)) - log_gamma(0.5_dp*tail_degrees) &
                - 0.5_dp*s*log(tail_degrees*pi) - sum(log([(chol%lower(i, i), i=1, s)])))
            top = maxval(weight); total = sum(exp(weight - top))/draws
            self%log_evidence = top + log(total)
            self%log_evidence_error = sqrt(sum((exp(weight - top)/total - 1)**2)/draws/(draws - 1))
            self%evaluations = pass*draws
            call psis_smooth(weight, smooth, self%khat, status)
            smooth = exp(smooth - maxval(smooth)); smooth = smooth/sum(smooth)
            kept = points; share = smooth
            if (self%khat < 0.5_dp .or. pass == 4) exit
            ! The next proposal has the mean and the covariance of the weighted points
            best = matmul(points, smooth); centred = points - spread(best, 2, draws)
            self%covariance = matmul(centred*spread(smooth, 1, s), transpose(centred))
        end do
        ! Systematic resampling, then the other parameters from their normal distribution
        if (allocated(self%theta)) deallocate (self%theta)
        allocate (self%theta(self%parameters, draws))
        call rng_uniform(generator, u); total = share(1); j = 1
        do k = 1, draws
            do while (total < (k - 1 + u)/draws .and. j < draws)
                j = j + 1; total = total + share(j)
            end do
            self%theta(:s, k) = kept(:, j)
        end do
        call complete(self, normal, generator)
        do k = 1, draws
            if (.not. self%student) exit
            call rng_normal(generator, chi)
            self%theta(s + 1, k) = self%prior%student(1) + self%prior%student(2)*chi
        end do
        self%status = merge(POSTERIOR_OK, POSTERIOR_UNRELIABLE, self%khat < 0.7_dp)
    end subroutine approximate

    subroutine complete(self, normal, generator)
        ! Draws of w and eta from their normal distribution at the given standard deviations
        class(scaling_posterior_t), intent(inout) :: self
        type(scaling_posterior_t), intent(in) :: normal
        type(rng_t), intent(inout) :: generator
        type(cholesky_factorization_t) :: precision
        real(dp), allocatable :: m(:)
        real(dp) :: f
        integer :: k, i, first
        logical :: good
        first = self%scales + 1
        do k = 1, size(self%theta, 2)
            do i = first, self%parameters
                call rng_normal(generator, self%theta(i, k))
            end do
        end do
        !$omp parallel do private(f, good, m, precision, i) schedule(static)
        do k = 1, size(self%theta, 2)
            call evaluate(normal, self%theta(:normal%scales, k), f, good, mean=m, factor=precision)
            ! precision = L L', so L^-T times independent normal numbers has the covariance
            associate (v => self%theta(first:, k), low => precision%lower)
                do i = size(v), 1, -1
                    v(i) = (v(i) - dot_product(low(i + 1:, i), v(i + 1:)))/low(i, i)
                end do
                v = m + v
            end associate
        end do
        !$omp end parallel do
    end subroutine complete

    subroutine refine(problem, t, factor, good)
        ! Newton steps to the maximum of `marginal`, where the line search stops at the rounding error of
        ! the density, and the factor of the negative second derivatives there
        type(scaling_posterior_t), intent(in) :: problem
        real(dp), intent(inout) :: t(:)
        type(cholesky_factorization_t), intent(out) :: factor
        logical, intent(out) :: good
        real(dp), parameter :: h = 1e-4_dp
        real(dp) :: hessian(size(t), size(t)), g(size(t)), step(size(t)), f
        real(dp) :: slope(size(t), size(t), 2)
        type(fortnum_status_t) :: status
        integer :: pass, i, side
        logical :: valid
        do pass = 1, 20
            good = .true.
            !$omp parallel do collapse(2) private(step, f, valid) reduction(.and.: good) schedule(static)
            do side = 1, 2
                do i = 1, size(t)
                    step = t; step(i) = t(i) + merge(h, -h, side == 1)
                    call problem%marginal(step, f, slope(:, i, side), valid); good = good .and. valid
                end do
            end do
            !$omp end parallel do
            if (.not. good) return
            hessian = (slope(:, :, 2) - slope(:, :, 1))/(2*h)
            hessian = 0.5_dp*(hessian + transpose(hessian))
            call factor%factorize(hessian, status); good = status%code == FORTNUM_OK
            if (.not. good) return
            call problem%marginal(t, f, g, good)
            step = g
            call factor%solve(step, status)
            ! In units of the width of the posterior
            good = dot_product(step, g) < 1e-12_dp
            if (good) return
            t = t + step/max(1.0_dp, maxval(abs(step)))
        end do
    end subroutine refine

    subroutine negative(n, x, f, g, ctx, status)
        integer, intent(in) :: n
        real(dp), intent(in) :: x(n)
        real(dp), intent(out) :: f, g(n)
        class(*), intent(inout) :: ctx
        type(fortnum_ad_status_t), intent(out) :: status
        logical :: good
        f = 0; g = 0; good = .false.
        select type (ctx)
        type is (scaling_posterior_t)
            ! Per row, so that the first step of the search stays of order 1
            call ctx%marginal(x, f, g, good); f = -f/ctx%n; g = -g/ctx%n
        end select
        call status_set(status%status, merge(FORTNUM_OK, FORTNUM_DOMAIN_ERROR, good), '')
    end subroutine negative

    subroutine density(n, x, f, g, context, status)
        integer, intent(in) :: n
        real(dp), intent(in) :: x(n)
        real(dp), intent(out) :: f, g(n)
        class(*), intent(inout) :: context
        type(fortnum_status_t), intent(out) :: status
        logical :: good
        real(dp) :: y(n), c
        integer :: at, k, l, i, j
        f = 0; g = 0; good = .true.
        select type (context)
        type is (scaling_posterior_t)
            if (n == context%parameters) then
                call moved(context, x, .false., y)
                call context%joint(y, f, g)
                at = context%scales + context%free; k = 0
                do l = 1, size(context%level)
                    do i = 1, context%columns(l)
                        k = k + 1
                        do j = at + i, at + context%offset(l + 1) - context%offset(l), context%columns(l)
                            c = context%information(j - context%scales - context%free)*exp(2*x(k))
                            f = f - 0.5_dp*log(1 + c); g(k) = g(k) - c/(1 + c)*(y(j)*g(j) + 1)
                            g(j) = g(j)/sqrt(1 + c)
                        end do
                    end do
                    at = at + context%offset(l + 1) - context%offset(l)
                end do
            else
                call context%marginal(x, f, g, good)
            end if
        end select
        call status_set(status, merge(FORTNUM_OK, FORTNUM_DOMAIN_ERROR, good), '')
    end subroutine density

    pure subroutine moved(self, x, forward, y)
        ! eta to eta sqrt(1 + i s^2) and back, with the information i of the data on s eta. Data that fix s eta
        ! let eta vary as 1/s, a narrow curved ridge. The new variable has about the same width at
        ! every s: it is eta for small s and proportional to s eta for large s.
        type(scaling_posterior_t), intent(in) :: self
        real(dp), intent(in) :: x(:)
        logical, intent(in) :: forward
        real(dp), intent(out) :: y(:)
        integer :: at, k, l, i, j, width
        y = x; at = self%scales + self%free; k = 0
        do l = 1, size(self%level)
            width = self%offset(l + 1) - self%offset(l)
            do i = 1, self%columns(l)
                k = k + 1
                do j = at + i, at + width, self%columns(l)
                    y(j) = x(j)*sqrt(1 + self%information(j - self%scales - self%free)*exp(2*x(k))) &
                        **merge(1, -1, forward)
                end do
            end do
            at = at + width
        end do
    end subroutine moved

    subroutine sample(self, options)
        !! Draws by the No-U-Turn sampler: from `marginal` for normal errors, with the other parameters
        !! drawn from their normal distribution, else from `joint`. The metric comes from
        !! `approximate`, then from first sets of chains. Any divergent steps, R-hat above 1.01 or
        !! fewer than 400 effective draws give the status POSTERIOR_UNRELIABLE.
        class(scaling_posterior_t), intent(inout) :: self
        type(sampling_t), intent(in) :: options
        type(scaling_posterior_t) :: problem
        type(nuts_result_t), allocatable :: chain(:)
        type(fortnum_status_t), allocatable :: status(:)
        type(cholesky_factorization_t) :: metric
        type(fortnum_status_t) :: info
        type(rng_t) :: root, generator
        real(dp), allocatable :: start(:, :), covariance(:, :), mean(:), pooled(:, :)
        integer :: k, i, n, stage, pass, kept, count(3)
        integer, parameter :: proposals = 1000, order(3) = [1, 3, 2]
        if (allocated(self%rhat)) deallocate (self%rhat, self%bulk, self%tail)
        call self%approximate(proposals, options%seed)
        if (self%status == POSTERIOR_INVALID .or. self%status == POSTERIOR_NO_MODE) return
        if (self%student .and. .not. (self%errors .or. options%explicit)) then
            call sample_weights(self, options)
            return
        end if
        n = self%scales; if (self%student .or. options%explicit) n = self%parameters
        pooled = self%theta(:n, :)
        do k = 1, size(pooled, 2)
            if (n == self%parameters) call moved(self, self%theta(:, k), .true., pooled(:, k))
        end do
        allocate (start(n, options%chains), chain(options%chains), status(options%chains))
        do k = 1, options%chains
            start(:, k) = pooled(:, 1 + (k - 1)*(proposals/options%chains))
        end do
        call rng_seed(root, options%seed + 1, info)
        count = [max(300, 2*n/options%chains), options%draws, 10*n/options%chains]
        do pass = 1, 3
            ! The first pass has too few draws for a good metric of many parameters. These get another
            ! one before the draws that count
            stage = order(pass)
            if (stage == 3 .and. count(3) <= count(1)) cycle
            kept = size(pooled, 2); mean = sum(pooled, 2)/kept
            covariance = pooled - spread(mean, 2, kept)
            covariance = matmul(covariance, transpose(covariance))/(kept + 4)
            do i = 1, n
                ! Few draws underestimate the spread in some directions
                covariance(:i - 1, i) = 0.95_dp*covariance(:i - 1, i)
                covariance(i + 1:, i) = 0.95_dp*covariance(i + 1:, i)
            end do
            call metric%factorize(covariance, info)
            self%status = POSTERIOR_UNRELIABLE
            if (info%code /= FORTNUM_OK) return
            !$omp parallel do private(problem, generator, info) schedule(dynamic)
            do k = 1, options%chains
                select type (self)
                type is (scaling_posterior_t)
                    problem = self
                end select
                call rng_split(root, int(10*k + stage, int64), generator, info)
                call nuts_sample(density, n, start(:, k), metric%lower, nuts_options_t( &
                    n_warmup=options%warmup, n_samples=count(stage), &
                    target_accept=options%accept), generator, problem, chain(k), status(k))
            end do
            !$omp end parallel do
            if (any([(status(k)%code /= FORTNUM_OK, k=1, size(status))])) return
            kept = size(chain(1)%x, 2)
            deallocate (pooled); allocate (pooled(n, kept*options%chains))
            do k = 1, options%chains
                pooled(:, (k - 1)*kept + 1:k*kept) = chain(k)%x; start(:, k) = chain(k)%x(:, kept)
            end do
            self%evaluations = self%evaluations + sum([(chain(k)%n_evaluations, k=1, size(chain))])
        end do
        deallocate (self%theta); allocate (self%theta(self%parameters, size(pooled, 2)))
        if (n == self%parameters) then
            do k = 1, size(pooled, 2)
                call moved(self, pooled(:, k), .false., self%theta(:, k))
            end do
        else
            self%theta(:n, :) = pooled
            call rng_split(root, 1_int64, generator, info)
            select type (self)
            type is (scaling_posterior_t)
                problem = self
            end select
            call complete(self, problem, generator)
        end if
        self%divergent = sum([(chain(k)%n_divergent, k=1, size(chain))])
        call diagnose(self, options%chains)
    end subroutine sample

    subroutine diagnose(self, chains)
        ! theta holds the draws of one chain after the other
        class(scaling_posterior_t), intent(inout) :: self
        integer, intent(in) :: chains
        integer :: i, kept
        kept = size(self%theta, 2)/chains
        allocate (self%rhat(self%parameters), self%bulk(self%parameters), self%tail(self%parameters))
        do i = 1, self%parameters
            self%rhat(i) = split_rhat(reshape(self%theta(i, :), [kept, chains]))
            call effective_size(reshape(self%theta(i, :), [kept, chains]), self%bulk(i), self%tail(i))
        end do
        self%status = POSTERIOR_UNRELIABLE
        if (self%divergent == 0 .and. maxval(self%rhat) < 1.01_dp &
            .and. min(minval(self%bulk), minval(self%tail)) > 400) self%status = POSTERIOR_OK
    end subroutine diagnose

    subroutine sample_weights(self, options)
        ! Student errors of a discharge are normal ones with the variance over a weight, weight ~
        ! chi^2(nu)/nu. By turns: nu with the weights integrated out, the weights, the standard deviations
        ! from `marginal` with these weights, and the other parameters from their normal distribution.
        ! `joint` has a long curved ridge instead, where a chain can stay in one place.
        class(scaling_posterior_t), intent(inout) :: self
        type(sampling_t), intent(in) :: options
        type(scaling_posterior_t) :: normal
        type(cholesky_factorization_t) :: metric
        type(fortnum_status_t) :: info
        type(rng_t) :: root
        real(dp), allocatable :: covariance(:, :), draws(:, :, :), last(:, :)
        integer :: divergent(options%chains), evaluations(options%chains), k, n, kept, pass
        logical :: good(options%chains)
        select type (self)
        type is (scaling_posterior_t)
            normal = self
        end select
        normal%student = .false.; normal%scales = self%scales - 1; normal%parameters = self%parameters - 1
        n = normal%scales; allocate (last(self%parameters, options%chains))
        do k = 1, options%chains
            last(:, k) = self%theta(:, 1 + (k - 1)*(size(self%theta, 2)/options%chains))
        end do
        call rng_seed(root, options%seed + 1, info)
        do pass = 1, 2
            kept = size(self%theta, 2)
            associate (t => self%theta(:n, :) - spread(sum(self%theta(:n, :), 2)/kept, 2, kept))
                covariance = matmul(t, transpose(t))/kept
            end associate
            call metric%factorize(covariance, info)
            self%status = POSTERIOR_UNRELIABLE
            if (info%code /= FORTNUM_OK) return
            kept = options%draws; if (pass == 1) kept = max(300, options%warmup)
            if (allocated(draws)) deallocate (draws)
            allocate (draws(self%parameters, kept, options%chains))
            !$omp parallel do schedule(dynamic)
            do k = 1, options%chains
                call weighted_chain(self, normal, metric%lower, options, int(10*k + pass, int64), root, &
                    last(:, k), draws(:, :, k), divergent(k), evaluations(k), good(k))
            end do
            !$omp end parallel do
            self%evaluations = self%evaluations + sum(evaluations)
            if (.not. all(good)) return
            self%theta = reshape(draws, [self%parameters, kept*options%chains])
        end do
        self%divergent = sum(divergent)
        call diagnose(self, options%chains)
    end subroutine sample_weights

    subroutine weighted_chain(self, start, metric, options, stream, root, last, draws, divergent, evaluations, good)
        class(scaling_posterior_t), intent(in) :: self
        type(scaling_posterior_t), intent(in) :: start
        real(dp), intent(in) :: metric(:, :)
        type(sampling_t), intent(in) :: options
        integer(int64), intent(in) :: stream
        type(rng_t), intent(in) :: root
        real(dp), intent(inout) :: last(:)
        real(dp), intent(out) :: draws(:, :)
        integer, intent(out) :: divergent, evaluations
        logical, intent(out) :: good
        type(scaling_posterior_t) :: normal, given
        type(nuts_result_t) :: step
        type(nuts_options_t) :: move
        type(fortnum_status_t) :: info
        type(rng_t) :: generator
        real(dp) :: q(size(self%first) - 1), weight(size(self%first) - 1), nu
        integer :: k, j, n, m, rows(size(self%first) - 1)
        normal = start; n = normal%scales; divergent = 0; evaluations = 0; good = .false.
        rows = self%first(2:) - self%first(:size(rows))
        given%scales = n; given%parameters = normal%parameters; allocate (given%theta(given%parameters, 1))
        call rng_split(root, stream, generator, info)
        move = nuts_options_t(n_warmup=options%warmup, n_samples=1, target_accept=options%accept)
        do k = 1 - options%warmup, size(draws, 2)
            q = squares(self, last)
            last(n + 1) = degrees(last(n + 1)); nu = 1 + exp(last(n + 1))
            do j = 1, size(weight)
                m = rows(j); weight(j) = (nu + m)/(inverse_chi(generator, nu + m)*(nu + q(j)))
            end do
            call add_rows(normal, weight)
            ! The step is adapted once in the middle of the warm-up, at typical weights, and then kept
            if (k == 1 - options%warmup/2) move = nuts_options_t(n_warmup=options%warmup, n_samples=1, &
                target_accept=options%accept)
            call nuts_sample(density, n, last(:n), metric, move, generator, normal, step, info)
            if (info%code /= FORTNUM_OK) return
            move = nuts_options_t(n_warmup=0, n_samples=1, step_size=step%step_size)
            evaluations = evaluations + step%n_evaluations
            given%theta(:n, 1) = step%x(:, 1)
            call complete(given, normal, generator)
            last(:n) = given%theta(:n, 1); last(n + 2:) = given%theta(n + 1:, 1)
            if (k < 1) cycle
            draws(:, k) = last; divergent = divergent + step%n_divergent
        end do
        good = .true.
    contains
        real(dp) function degrees(x) result(v)
            ! ln(nu - 1) from its density with the weights integrated out: slice sampling, Neal (2003)
            real(dp), intent(in) :: x
            real(dp) :: level, low, high, u
            call rng_uniform(generator, u); level = ln_density(x) + log(max(u, tiny(u)))
            call rng_uniform(generator, u); low = x - u; high = low + 1
            do while (ln_density(low) > level)
                low = low - 1
            end do
            do while (ln_density(high) > level)
                high = high + 1
            end do
            do
                call rng_uniform(generator, u); v = low + u*(high - low)
                if (ln_density(v) >= level) exit
                if (v < x) low = v
                if (v >= x) high = v
            end do
        end function degrees

        real(dp) function ln_density(v) result(f)
            real(dp), intent(in) :: v
            real(dp) :: nu
            integer :: m
            nu = 1 + exp(v)
            f = -0.5_dp*((v - self%prior%student(1))/self%prior%student(2))**2 - 0.5_dp*sum((nu + rows)*log(1 + q/nu))
            do m = 1, self%most
                f = f + count(rows == m)*(log_gamma((nu + m)/2) - log_gamma(nu/2) - 0.5_dp*m*log(nu))
            end do
        end function ln_density
    end subroutine weighted_chain

    function squares(self, theta) result(q)
        ! r' V^-1 r of the residuals r of each discharge, V = h + t2 11'
        class(scaling_posterior_t), intent(in) :: self
        real(dp), intent(in) :: theta(:)
        real(dp) :: q(size(self%first) - 1), gamma(self%p + 1, size(self%cell)), r(self%most), h, t2
        integer :: k, i, j, m, cell
        do cell = 1, size(self%cell)
            call cell_coefficients(self, cell, theta, gamma(:, cell))
        end do
        h = exp(2*theta(self%scale_index(0, 1))); t2 = 0
        if (self%discharges) t2 = exp(2*theta(self%scale_index(0, 2)))
        do k = 1, size(q)
            m = self%first(k + 1) - self%first(k)
            do i = 1, m
                j = self%order(self%first(k) + i - 1)
                r(i) = self%y(j) - dot_product(self%z(j, :), gamma(:, self%cell_of(j)))
            end do
            q(k) = (sum(r(:m)**2) - t2/(h + t2*m)*sum(r(:m))**2)/h
        end do
    end function squares

    function coefficients(self) result(b)
        !! Draws of ln of the value at the mean of the inputs and of the exponents, b(:, draw)
        class(scaling_posterior_t), intent(in) :: self
        real(dp), allocatable :: b(:, :)
        b = spread(self%center, 2, size(self%theta, 2)) &
            + matmul(self%map, self%theta(self%scales + 1:self%scales + self%free, :))
    end function coefficients

    subroutine predict(self, x, group, rows, seed, mean, variance, discharges)
        !! ln of the value at the logarithms x of the inputs, for each draw normal with `mean` and
        !! `variance`. group(level): a group of the fit, or 0 for a new one, whose own mean of the
        !! inputs is x. rows = 0: mean of the group. rows = n > 0: mean of n rows of `discharges`
        !! discharges with equal numbers of rows, default n
        class(scaling_posterior_t), intent(in) :: self
        real(dp), intent(in) :: x(:)
        integer, intent(in) :: group(:), rows
        integer(int64), intent(in) :: seed
        real(dp), intent(out), allocatable :: mean(:), variance(:)
        integer, intent(in), optional :: discharges
        type(rng_t) :: generator
        type(fortnum_status_t) :: status
        real(dp) :: z(self%p + 1), b(self%p + 1), u, scatter
        integer :: k, i, j, l, at, draws, shots
        draws = size(self%theta, 2); z = [1.0_dp, x - self%mean]
        allocate (mean(draws), variance(draws)); variance = 0
        shots = rows
        if (present(discharges)) shots = discharges
        call rng_seed(generator, seed, status)
        do k = 1, draws
            associate (t => self%theta(:, k))
                b = self%center + matmul(self%map, t(self%scales + 1:self%scales + self%free))
                mean(k) = dot_product(z, b); i = 0
                do l = 1, size(self%level)
                    if (group(l) == 0) then
                        variance(k) = variance(k) + exp(2*t(i + 1))
                    else
                        at = self%scales + self%free + self%offset(l) + (group(l) - 1)*self%columns(l)
                        mean(k) = mean(k) + exp(t(i + 1))*t(at + 1)
                        do j = 2, self%columns(l)
                            mean(k) = mean(k) + exp(t(i + j))*t(at + j) &
                                *(z(self%part(j, l)) - self%shift(self%part(j, l) - 1, group(l), l))
                        end do
                    end if
                    i = i + self%columns(l)
                end do
                if (rows == 0) cycle
                scatter = exp(2*t(i + 1))/rows
                if (self%discharges) scatter = scatter + exp(2*t(i + 2))/shots
                if (self%student) then
                    ! Mean of the weights of the discharges
                    u = 0
                    do j = 1, shots
                        u = u + inverse_chi(generator, 1 + exp(t(self%scales)))
                    end do
                    scatter = scatter*u/shots
                end if
                variance(k) = variance(k) + scatter
            end associate
        end do
    end subroutine predict

    real(dp) function inverse_chi(generator, nu) result(w)
        ! nu/chi^2(nu) by the method of Marsaglia and Tsang (2000) for shapes a > 1/2
        type(rng_t), intent(inout) :: generator
        real(dp), intent(in) :: nu
        real(dp) :: d, c, v, normal, uniform
        d = nu/2 + 1 - 1.0_dp/3; c = 1/sqrt(9*d)
        do
            call rng_normal(generator, normal); v = (1 + c*normal)**3
            if (.not. v > 0) cycle
            call rng_uniform(generator, uniform)
            if (log(max(uniform, tiny(v))) < 0.5_dp*normal**2 + d*(1 - v + log(v))) exit
        end do
        call rng_uniform(generator, uniform)
        w = nu/(2*d*v*max(uniform, tiny(v))**(2/nu))
    end function inverse_chi

    subroutine update(self, new, smoothed, khat, good)
        !! Weights that turn the draws of this posterior into those of the joint posterior with the
        !! rows of `new`, groups that this fit does not hold. `new` is set up with the same levels,
        !! constraint, prior and `mean`. khat above 0.7: the two disagree too much, fit them together
        class(scaling_posterior_t), intent(in) :: self, new
        real(dp), intent(out), allocatable :: smoothed(:)
        real(dp), intent(out) :: khat
        logical, intent(out) :: good
        type(scaling_posterior_t) :: part
        type(fortnum_status_t) :: status
        real(dp), allocatable :: weight(:), g(:)
        real(dp) :: f, f0
        integer :: k
        good = .not. (self%student .or. new%student .or. new%errors) .and. self%scales == new%scales &
            .and. self%free == new%free
        khat = huge(khat); allocate (weight(size(self%theta, 2)), g(self%scales))
        if (.not. good) return
        select type (new)
        type is (scaling_posterior_t)
            part = new
        end select
        part%held = .true.
        do k = 1, size(weight)
            part%center = self%center &
                + matmul(self%map, self%theta(self%scales + 1:self%scales + self%free, k))
            call part%marginal(self%theta(:self%scales, k), f, g, good)
            if (.not. good) return
            ! The prior of the standard deviations is already in the draws
            call prior_of_scales(self, self%theta(:self%scales, k), f0, g)
            weight(k) = f - f0
        end do
        allocate (smoothed(size(weight)))
        call psis_smooth(weight, smoothed, khat, status); good = status%code == FORTNUM_OK
        smoothed = exp(smoothed - maxval(smoothed)); smoothed = smoothed/sum(smoothed)
    end subroutine update
end module milca_scaling_posterior
