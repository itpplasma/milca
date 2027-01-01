module milca_law_average
    !! Weights of competing laws and their marginal likelihoods (docs/scaling-laws.md)
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use fortnum_cholesky, only: cholesky_factorization_t
    use fortnum_rng, only: rng_t, rng_seed, rng_normal, rng_uniform
    use fortnum_status, only: fortnum_status_t, FORTNUM_OK
    use milca_posterior_checks, only: effective_size
    use milca_scaling_posterior, only: scaling_posterior_t
    implicit none
    private
    public :: stacking_weights, pseudo_weights, bridge_evidence
    real(dp), parameter :: ln_2pi = 1.8378770664093454836_dp

contains

    pure function stacking_weights(log_density) result(w)
        !! Weights, positive with the sum 1, that maximise the sum over the cases of ln(sum_k w_k p_ik) (Yao et
        !! al. 2018, 10.1214/17-BA1091). log_density(case, law): ln of the density that a law gives a
        !! case it has not seen. The problem is concave, and each step of the iteration increases the sum.
        real(dp), intent(in) :: log_density(:, :)
        real(dp) :: w(size(log_density, 2)), p(size(log_density, 1), size(log_density, 2)), slope(size(w))
        integer :: i
        do i = 1, size(p, 1)
            p(i, :) = exp(log_density(i, :) - maxval(log_density(i, :)))
        end do
        w = 1.0_dp/size(w)
        do i = 1, 1000000
            slope = matmul(1/matmul(p, w), p)/size(p, 1)
            w = w*slope; w = w/sum(w)
            ! Distance from the maximum: sum_k w_k ln slope_k <= ln max slope
            if (maxval(slope) - 1 < 1e-10_dp) exit
        end do
    end function stacking_weights

    function pseudo_weights(log_density, draws, seed) result(w)
        !! Mean over Bayesian bootstraps of the cases of exp(sum of ln densities), normalised
        real(dp), intent(in) :: log_density(:, :)
        integer, intent(in) :: draws
        integer(int64), intent(in) :: seed
        real(dp) :: w(size(log_density, 2)), share(size(log_density, 1)), total(size(w)), u
        type(rng_t) :: generator
        type(fortnum_status_t) :: status
        integer :: k, i
        call rng_seed(generator, seed, status); w = 0
        do k = 1, draws
            do i = 1, size(share)
                call rng_uniform(generator, u); share(i) = -log(1 - u)
            end do
            total = size(share)*matmul(share/sum(share), log_density)
            total = exp(total - maxval(total)); w = w + total/sum(total)/draws
        end do
    end function pseudo_weights

    subroutine bridge_evidence(fit, chains, seed, log_evidence, error, good)
        !! ln of the marginal likelihood by bridge sampling (Meng and Wong 1996) between the draws of
        !! `fit%sample` and a normal distribution with the mean and covariance of their first half. `error`:
        !! its relative standard error (Fruehwirth-Schnatter 2004)
        type(scaling_posterior_t), intent(in) :: fit
        integer, intent(in) :: chains
        integer(int64), intent(in) :: seed
        real(dp), intent(out) :: log_evidence, error
        logical, intent(out) :: good
        type(cholesky_factorization_t) :: chol
        type(fortnum_status_t) :: status
        type(rng_t) :: generator
        real(dp), allocatable :: first(:, :), second(:, :), mean(:), centred(:, :), new(:, :), l1(:), l2(:)
        real(dp), allocatable :: f1(:), f2(:), spread_(:)
        real(dp) :: r, last, shift, s1, s2, bulk, tail
        integer :: n, d, per, half, c, i, k
        ! Normal errors leave a density of the standard deviations alone
        d = merge(fit%parameters, fit%scales, fit%student); n = size(fit%theta, 2); per = n/chains; half = per/2
        allocate (first(d, half*chains), second(d, half*chains), new(d, half*chains))
        do c = 1, chains
            first(:, (c - 1)*half + 1:c*half) = fit%theta(:d, (c - 1)*per + 1:(c - 1)*per + half)
            second(:, (c - 1)*half + 1:c*half) = fit%theta(:d, (c - 1)*per + half + 1:(c - 1)*per + 2*half)
        end do
        n = half*chains; mean = sum(first, 2)/n; centred = first - spread(mean, 2, n)
        call chol%factorize(matmul(centred, transpose(centred))/(n - 1), status)
        log_evidence = 0; error = huge(error); good = status%code == FORTNUM_OK
        if (.not. good) return
        call rng_seed(generator, seed, status); allocate (spread_(d), l1(n), l2(n))
        do i = 1, n
            do k = 1, d
                call rng_normal(generator, spread_(k))
            end do
            new(:, i) = mean + matmul(chol%lower, spread_)
        end do
        ! ln(posterior density without its constant/normal density)
        !$omp parallel do schedule(static)
        do i = 1, n
            l1(i) = ratio(second(:, i)); l2(i) = ratio(new(:, i))
        end do
        !$omp end parallel do
        shift = sum(l1)/n; l1 = exp(l1 - shift); l2 = exp(l2 - shift); r = 1; s1 = 0.5_dp; s2 = 0.5_dp
        do i = 1, 10000
            last = r
            r = sum(l2/(s1*l2 + s2*r))/sum(1/(s1*l1 + s2*r))
            if (abs(r/last - 1) < 1e-12_dp) exit
        end do
        good = abs(r/last - 1) < 1e-10_dp
        log_evidence = shift + log(r)
        f1 = (l2/r)/(s1*l2/r + s2); f2 = 1/(s1*l1/r + s2)
        call effective_size(reshape(f2, [half, chains]), bulk, tail)
        error = sqrt(variance(f1)/sum(f1)**2*n + variance(f2)/(sum(f2)/n)**2/bulk)
    contains
        real(dp) function ratio(t)
            real(dp), intent(in) :: t(:)
            real(dp) :: f, g(size(t)), scaled(size(t), 1)
            logical :: valid
            type(fortnum_status_t) :: state
            integer :: j
            if (fit%student) then
                call fit%joint(t, f, g)
            else
                call fit%marginal(t, f, g, valid)
            end if
            scaled(:, 1) = t - mean
            call chol%solve_lower_matrix(scaled, state)
            ratio = f + 0.5_dp*(sum(scaled**2) + d*ln_2pi) + sum(log([(chol%lower(j, j), j=1, d)]))
        end function ratio
        pure real(dp) function variance(v)
            real(dp), intent(in) :: v(:)
            variance = sum((v - sum(v)/size(v))**2)/(size(v) - 1)
        end function variance
    end subroutine bridge_evidence
end module milca_law_average
