module milca_two_term_law
    !! Confinement time as the sum of the energies of edge barrier and core over the power
    !! (docs/scaling-laws.md#edge-barrier-and-core):
    !!   ln tau = ln(exp(A) + exp(C)) + deviations of groups, discharges and rows,
    !!   A = a_0 + a x,  C = c_0 + c x,  x = ln of the inputs - their mean.
    !! Every coefficient is mean + width w with w ~ N(0, 1), width 0 holds it. Where the energy of the
    !! edge is measured, ln tau_edge = A + deviations of the devices + scatter of the rows. Exchanging
    !! the two terms changes nothing else, so without such data only a prior tells which one is the edge.
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use fortnum_cholesky, only: cholesky_factorization_t
    use fortnum_rng, only: rng_t, rng_seed, rng_split, rng_normal
    use fortnum_status, only: fortnum_status_t, status_set, FORTNUM_OK, FORTNUM_DOMAIN_ERROR
    use fortinfer_nuts, only: nuts_sample, nuts_options_t, nuts_result_t
    use milca_posterior_checks, only: split_rhat, effective_size
    use milca_scaling_posterior, only: scaling_posterior_t, hierarchy_level_t, scaling_prior_t, POSTERIOR_OK
    implicit none
    private
    public :: two_term_t

    type :: two_term_t
        type(scaling_posterior_t) :: total, edge
            !! Groups and standard deviations of ln tau and of ln tau_edge
        logical :: measured = .false., good = .false.
        integer :: p = 0, scales = 0, parameters = 0
        real(dp), allocatable :: x(:, :), middle(:), mean(:), width(:)
            !! mean and width of (a_0, a, c_0, c)
        integer, allocatable :: free(:), rows(:)
            !! Coefficients with a width, rows with a measured edge
        real(dp), allocatable :: theta(:, :), rhat(:), bulk(:), tail(:)
            !! ln of the standard deviations, then w of the free coefficients. One column per draw
        integer :: divergent = 0
    contains
        procedure :: setup, density, sample, coefficients
    end type two_term_t

contains

    subroutine setup(self, x, y, level, discharge, prior, mean, width, ln_edge, rows)
        class(two_term_t), intent(out) :: self
        real(dp), intent(in) :: x(:, :), y(:)
            !! Logarithms, x(row, input), y of tau
        type(hierarchy_level_t), intent(in) :: level(:)
        integer, intent(in) :: discharge(:)
        type(scaling_prior_t), intent(in) :: prior
            !! That of the standard deviations counts
        real(dp), intent(in) :: mean(:), width(:)
            !! Of (a_0, a, c_0, c), the constants at the mean of the inputs
        real(dp), intent(in), optional :: ln_edge(:)
            !! ln of tau_edge at `rows`
        integer, intent(in), optional :: rows(:)
        type(hierarchy_level_t) :: device(1)
        integer :: k, l
        self%p = size(x, 2)
        if (size(mean) /= 2*(self%p + 1) .or. size(width) /= size(mean)) return
        self%middle = sum(x, 1)/size(y); self%x = x - spread(self%middle, 1, size(y))
        self%mean = mean; self%width = width; self%free = pack([(k, k=1, size(width))], width > 0)
        call self%total%setup(x, y, level, discharge, x(:0, :), y(:0), prior, .false.)
        self%good = self%total%status == POSTERIOR_OK
        self%scales = self%total%scales
        if (present(ln_edge) .and. self%good) then
            self%measured = .true.; self%rows = rows
            ! Groups of the smallest devices found in these rows, numbered anew
            l = findloc([(level(k)%slopes, k=1, size(level))], .true., 1)
            if (l == 0) l = size(level)
            device(1)%at = numbered(level(l)%at(rows))
            call self%edge%setup(x(rows, :), ln_edge, device, [integer ::], x(:0, :), y(:0), prior, .false.)
            self%good = self%edge%status == POSTERIOR_OK
            self%scales = self%scales + self%edge%scales
        end if
        self%parameters = self%scales + size(self%free)
    end subroutine setup

    pure function numbered(group) result(number)
        !! The groups as 1, 2, ... in the order of their first rows
        integer, intent(in) :: group(:)
        integer :: number(size(group)), k, first, used
        used = 0
        do k = 1, size(group)
            first = findloc(group, group(k), 1)
            if (first == k) then
                used = used + 1; number(k) = used
            else
                number(k) = number(first)
            end if
        end do
    end function numbered

    subroutine density(self, theta, f, gradient, good)
        class(two_term_t), intent(inout) :: self
        real(dp), intent(in) :: theta(:)
        real(dp), intent(out) :: f, gradient(:)
        logical, intent(out) :: good
        real(dp) :: b(size(self%mean)), db(size(self%mean)), part
        real(dp), dimension(size(self%x, 1)) :: a, c, curve, share, slope
        real(dp), allocatable :: of_edge(:)
        integer :: p, s
        p = self%p; s = self%total%scales
        b = self%mean; b(self%free) = b(self%free) + self%width(self%free)*theta(self%scales + 1:)
        a = b(1) + matmul(self%x, b(2:p + 1)); c = b(p + 2) + matmul(self%x, b(p + 3:))
        share = 1/(1 + exp(c - a)); curve = max(a, c) + log(1 + exp(-abs(a - c)))
        call self%total%around(curve, theta(:s), f, gradient(:s), slope, good)
        if (.not. good) return
        db(1) = sum(slope*share); db(2:p + 1) = matmul(slope*share, self%x)
        db(p + 2) = sum(slope*(1 - share)); db(p + 3:) = matmul(slope*(1 - share), self%x)
        if (self%measured) then
            allocate (of_edge(size(self%rows)))
            call self%edge%around(a(self%rows), theta(s + 1:self%scales), part, gradient(s + 1:self%scales), of_edge, good)
            if (.not. good) return
            f = f + part; db(1) = db(1) + sum(of_edge)
            db(2:p + 1) = db(2:p + 1) + matmul(of_edge, self%x(self%rows, :))
        end if
        f = f - 0.5_dp*sum(theta(self%scales + 1:)**2)
        gradient(self%scales + 1:) = self%width(self%free)*db(self%free) - theta(self%scales + 1:)
    end subroutine density

    subroutine sample(self, start, chains, draws, seed)
        !! No-U-Turn sampler from around `start`, with the metric of the second derivatives at the next
        !! maximum and then of a first set of draws. good: no divergent step, R-hat < 1.01, 400 effective draws
        class(two_term_t), intent(inout) :: self
        real(dp), intent(in) :: start(:)
        integer, intent(in) :: chains, draws
        integer(int64), intent(in) :: seed
        type(two_term_t) :: problem
        type(nuts_result_t) :: chain(chains)
        type(fortnum_status_t) :: status(chains), info
        type(cholesky_factorization_t) :: factor
        type(rng_t) :: root, generator
        real(dp), allocatable :: at(:), hessian(:, :), up(:), down(:), g(:), covariance(:, :), from(:, :), pooled(:, :), m(:)
        real(dp) :: f, high, ridge
        real(dp), parameter :: h = 1e-4_dp
        integer :: n, k, i, pass, kept, step
        logical :: fine
        n = self%parameters; at = start; self%good = .false.
        select type (self)
        type is (two_term_t)
            problem = self
        end select
        allocate (hessian(n, n), up(n), down(n), g(n), from(n, chains), covariance(n, n))
        ! Newton steps, damped where the density is not concave
        call problem%density(at, f, g, fine)
        if (.not. fine) return
        do step = 1, 100
            do i = 1, n
                at(i) = at(i) + h; call problem%density(at, high, up, fine)
                at(i) = at(i) - 2*h; call problem%density(at, high, down, fine)
                at(i) = at(i) + h; hessian(:, i) = (down - up)/(2*h)
            end do
            hessian = 0.5_dp*(hessian + transpose(hessian)); ridge = 0
            do
                covariance = hessian
                do i = 1, n
                    covariance(i, i) = covariance(i, i) + ridge
                end do
                call factor%factorize(covariance, info)
                if (info%code == FORTNUM_OK) then
                    up = g; call factor%solve(up, info)
                    call problem%density(at + up, high, down, fine)
                    if (fine .and. high >= f - 1e-9_dp*abs(f) .and. maxval(abs(up)) < 2) exit
                end if
                ridge = max(4*ridge, 1.0_dp)
                if (ridge > 1e12_dp) return
            end do
            at = at + up; f = high; g = down
            if (maxval(abs(up)) < 1e-4_dp .and. ridge <= 1) exit
        end do
        if (step > 100) return
        covariance = 0
        do i = 1, n
            covariance(i, i) = 1
        end do
        call factor%solve(covariance, info)
        call rng_seed(root, seed, info)
        do pass = 1, 3
            call factor%factorize(covariance, info)
            if (info%code /= FORTNUM_OK) return
            if (pass == 1) then
                call rng_split(root, 0_int64, generator, info)
                do k = 1, chains
                    do i = 1, n
                        call rng_normal(generator, up(i))
                    end do
                    from(:, k) = at + 0.5_dp*matmul(factor%lower, up)
                end do
            end if
            !$omp parallel do private(problem, generator, info) schedule(dynamic)
            do k = 1, chains
                select type (self)
                type is (two_term_t)
                    problem = self
                end select
                call rng_split(root, int(10*k + pass, int64), generator, info)
                ! With an acceptance of 0.95 up to 27 of 16000 steps diverge on the tokamak set
                call nuts_sample(target, n, from(:, k), factor%lower, nuts_options_t(n_warmup=800, &
                    n_samples=merge(draws, 500, pass == 3), target_accept=0.99_dp), generator, problem, chain(k), status(k))
            end do
            !$omp end parallel do
            if (any(status%code /= FORTNUM_OK)) return
            kept = size(chain(1)%x, 2)
            if (allocated(pooled)) deallocate (pooled)
            allocate (pooled(n, kept*chains))
            do k = 1, chains
                pooled(:, (k - 1)*kept + 1:k*kept) = chain(k)%x; from(:, k) = chain(k)%x(:, kept)
            end do
            m = sum(pooled, 2)/size(pooled, 2)
            covariance = matmul(pooled - spread(m, 2, size(pooled, 2)), transpose(pooled - spread(m, 2, size(pooled, 2)))) &
                /size(pooled, 2)
            do i = 1, n
                covariance(i, i) = covariance(i, i)*1.05_dp
            end do
        end do
        self%theta = pooled; self%divergent = sum(chain%n_divergent)
        allocate (self%rhat(n), self%bulk(n), self%tail(n))
        do i = 1, n
            self%rhat(i) = split_rhat(reshape(pooled(i, :), [kept, chains]))
            call effective_size(reshape(pooled(i, :), [kept, chains]), self%bulk(i), self%tail(i))
        end do
        self%good = self%divergent == 0 .and. maxval(self%rhat) < 1.01_dp .and. min(minval(self%bulk), minval(self%tail)) > 400
    end subroutine sample

    function coefficients(self) result(b)
        !! Draws of (a_0, a, c_0, c)
        class(two_term_t), intent(in) :: self
        real(dp), allocatable :: b(:, :)
        integer :: k
        b = spread(self%mean, 2, size(self%theta, 2))
        do k = 1, size(self%free)
            b(self%free(k), :) = b(self%free(k), :) + self%width(self%free(k))*self%theta(self%scales + k, :)
        end do
    end function coefficients

    subroutine target(n, x, f, g, context, status)
        integer, intent(in) :: n
        real(dp), intent(in) :: x(n)
        real(dp), intent(out) :: f, g(n)
        class(*), intent(inout) :: context
        type(fortnum_status_t), intent(out) :: status
        logical :: good
        f = 0; g = 0; good = .false.
        select type (context)
        type is (two_term_t)
            call context%density(x, f, g, good)
        end select
        call status_set(status, merge(FORTNUM_OK, FORTNUM_DOMAIN_ERROR, good), '')
    end subroutine target
end module milca_two_term_law
