module milca_posterior_checks
    !! Diagnosis of samples from Markov chains and mixtures of normal distributions
    !! (docs/scaling-laws.md). Samples have the shape (draw, chain).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: split_rhat, effective_size, mixture_log_density, mixture_cdf, mixture_quantile
    real(dp), parameter :: ln_2pi = 1.8378770664093454836_dp

contains

    real(dp) function split_rhat(x) result(rhat)
        !! Largest of the rank-normalised split R-hat of x and of its distance from the median (Vehtari
        !! et al. 2021, 10.1214/20-BA1221)
        real(dp), intent(in) :: x(:, :)
        real(dp), allocatable :: half(:, :)
        half = split(x)
        rhat = max(plain(ranked(half)), plain(ranked(abs(half - median(half)))))
    contains
        pure real(dp) function plain(z)
            real(dp), intent(in) :: z(:, :)
            real(dp) :: mean(size(z, 2)), within, between
            integer :: n
            n = size(z, 1); mean = sum(z, 1)/n
            within = sum((z - spread(mean, 1, n))**2)/((n - 1)*size(z, 2))
            between = sum((mean - sum(mean)/size(mean))**2)/(size(mean) - 1)
            plain = sqrt((n - 1.0_dp)/n + between/max(within, tiny(within)))
        end function plain
    end function split_rhat

    subroutine effective_size(x, bulk, tail, mean)
        !! Number of independent draws with the same error of the centre, of the 5 and 95 % quantiles and
        !! of the mean, which is smaller than that of the centre where the distribution has a long tail
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: bulk, tail
        real(dp), intent(out), optional :: mean
        real(dp), allocatable :: half(:, :), sorted(:)
        integer :: n
        half = split(x); bulk = size_of(ranked(half))
        if (present(mean)) mean = size_of(half)
        sorted = pack(x, .true.); call sort(sorted); n = size(sorted)
        tail = min(size_of(merge(1.0_dp, 0.0_dp, half <= sorted(max(1, nint(0.05_dp*n))))), &
            size_of(merge(1.0_dp, 0.0_dp, half <= sorted(nint(0.95_dp*n)))))
    end subroutine effective_size

    pure real(dp) function size_of(z) result(ess)
        ! Initial monotone sequence of Geyer
        real(dp), intent(in) :: z(:, :)
        real(dp) :: mean(size(z, 2)), within, total, rho(2), pair, previous, tau
        integer :: n, m, lag, k
        n = size(z, 1); m = size(z, 2); mean = sum(z, 1)/n
        within = sum((z - spread(mean, 1, n))**2)/((n - 1)*m)
        total = within*(n - 1)/n + sum((mean - sum(mean)/m)**2)/(m - 1)
        ess = 0
        if (.not. within > 0) return
        tau = -1; previous = huge(tau)
        do lag = 0, n - 3, 2
            do k = 0, 1
                rho(k + 1) = 1 - (within - sum((z(:n - lag - k, :) - spread(mean, 1, n - lag - k)) &
                    *(z(lag + k + 1:, :) - spread(mean, 1, n - lag - k)))/(n*m))/total
            end do
            if (lag == 0) rho(1) = 1
            pair = min(sum(rho), previous)
            if (pair < 0) exit
            tau = tau + 2*pair; previous = pair
        end do
        ess = n*m/max(tau, 1/log10(real(n*m, dp)))
    end function size_of

    pure function split(x) result(half)
        real(dp), intent(in) :: x(:, :)
        real(dp), allocatable :: half(:, :)
        integer :: n
        n = size(x, 1)/2
        allocate (half(n, 2*size(x, 2)))
        half(:, :size(x, 2)) = x(:n, :); half(:, size(x, 2) + 1:) = x(size(x, 1) - n + 1:, :)
    end function split

    function ranked(x) result(z)
        ! Normal scores of the ranks. Equal values share their mean rank.
        real(dp), intent(in) :: x(:, :)
        real(dp) :: z(size(x, 1), size(x, 2)), flat(size(x)), score(size(x))
        integer :: order(size(x)), i, j, n
        n = size(x); flat = reshape(x, [n]); order = sorted_index(flat)
        i = 1
        do while (i <= n)
            j = i
            do while (j < n)
                if (flat(order(j + 1)) > flat(order(i))) exit
                j = j + 1
            end do
            score(order(i:j)) = normal_quantile((0.5_dp*(i + j) - 0.375_dp)/(n + 0.25_dp))
            i = j + 1
        end do
        z = reshape(score, shape(z))
    end function ranked

    real(dp) function median(x)
        real(dp), intent(in) :: x(:, :)
        real(dp) :: flat(size(x))
        flat = reshape(x, [size(x)]); call sort(flat)
        median = 0.5_dp*(flat((size(x) + 1)/2) + flat(size(x)/2 + 1))
    end function median

    subroutine sort(x)
        real(dp), intent(inout) :: x(:)
        x = x(sorted_index(x))
    end subroutine sort

    function sorted_index(x) result(order)
        ! Merge sort from runs of length 1 upwards
        real(dp), intent(in) :: x(:)
        integer :: order(size(x)), other(size(x)), width, first, i, j, k, middle, last, n
        n = size(x); order = [(i, i=1, n)]; width = 1
        do while (width < n)
            do first = 1, n, 2*width
                middle = min(first + width, n + 1); last = min(first + 2*width, n + 1)
                i = first; j = middle
                do k = first, last - 1
                    if (i < middle) then
                        if (j >= last) then
                            other(k) = order(i); i = i + 1; cycle
                        else if (x(order(i)) <= x(order(j))) then
                            other(k) = order(i); i = i + 1; cycle
                        end if
                    end if
                    other(k) = order(j); j = j + 1
                end do
            end do
            order = other; width = 2*width
        end do
    end function sorted_index

    pure real(dp) function normal_quantile(p) result(x)
        ! Newton steps on ln of the distribution function of the smaller tail
        real(dp), intent(in) :: p
        real(dp) :: tail, c, step
        integer :: i
        tail = min(p, 1 - p); x = sqrt(max(-2*log(2*tail), 0.0_dp))
        do i = 1, 50
            c = 0.5_dp*erfc(x/sqrt(2.0_dp))
            step = c*log(c/tail)*exp(0.5_dp*(x**2 + ln_2pi))
            x = x + step
            if (abs(step) < 1e-13_dp*(1 + x)) exit
        end do
        if (p < 0.5_dp) x = -x
    end function normal_quantile

    pure real(dp) function mixture_log_density(mean, variance, y) result(f)
        !! ln of the mean density at y of normal distributions of equal weight
        real(dp), intent(in) :: mean(:), variance(:), y
        real(dp) :: term(size(mean)), top
        term = -0.5_dp*((y - mean)**2/variance + log(variance) + ln_2pi)
        top = maxval(term); f = top + log(sum(exp(term - top))/size(term))
    end function mixture_log_density

    pure real(dp) function mixture_cdf(mean, variance, y) result(f)
        real(dp), intent(in) :: mean(:), variance(:), y
        f = sum(0.5_dp*erfc((mean - y)/sqrt(2*variance)))/size(mean)
    end function mixture_cdf

    pure real(dp) function mixture_quantile(mean, variance, p) result(y)
        real(dp), intent(in) :: mean(:), variance(:), p
        real(dp) :: low, high
        integer :: i
        low = minval(mean - 40*sqrt(variance)); high = maxval(mean + 40*sqrt(variance)); y = low
        do i = 1, 200
            y = 0.5_dp*(low + high)
            if (.not. (y > low .and. y < high)) exit
            if (mixture_cdf(mean, variance, y) < p) then
                low = y
            else
                high = y
            end if
        end do
    end function mixture_quantile
end module milca_posterior_checks
