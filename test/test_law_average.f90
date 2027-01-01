program test_law_average
    !! Weights of laws against exact solutions and marginal likelihoods against quadrature
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_law_average, only: stacking_weights, pseudo_weights, bridge_evidence
    use milca_scaling_posterior, only: scaling_posterior_t, hierarchy_level_t, scaling_prior_t, sampling_t, &
        POSTERIOR_OK
    implicit none
    logical :: failed = .false.
    call weights()
    call evidence()
    if (failed) error stop 1

contains

    subroutine check(name, error, limit)
        character(*), intent(in) :: name
        real(dp), intent(in) :: error, limit
        print '(a50, 2es10.2)', name, error, limit
        failed = failed .or. .not. error < limit
    end subroutine check

    subroutine weights()
        ! Cases seen by only one of two laws, 6 and 2 of them: the maximum of 6 ln w + 2 ln(1 - w) is 3/4.
        ! A third law that is worse everywhere gets nothing.
        real(dp) :: p(8, 3), w(3), one(1, 2), v(2)
        p(:, 1) = [1, 1, 1, 1, 1, 1, 0, 0]; p(:, 2) = 1 - p(:, 1); p(:, 3) = 0.1_dp
        p = log(max(p, 1e-30_dp)) - 700
        w = stacking_weights(p)
        call check('stacking: two complementary laws', maxval(abs(w - [0.75_dp, 0.25_dp, 0.0_dp])), 1e-5_dp)
        ! Maximum inside: two cases with the densities (2, 1) and (1, 3), d/dw [ln(1 + w) + ln(3 - 2w)] = 0
        w(:2) = stacking_weights(log(reshape([2.0_dp, 1.0_dp, 1.0_dp, 3.0_dp], [2, 2])))
        call check('stacking: maximum inside', abs(w(1) - 0.25_dp), 1e-5_dp)
        one = reshape([0.0_dp, log(3.0_dp)], [1, 2]); v = pseudo_weights(one, 10, 1_8)
        call check('pseudo weights: one case', maxval(abs(v - [0.25_dp, 0.75_dp])), 1e-14_dp)
        ! Two cases (d, 0) and (0, d) for the laws: the share s of the first is uniform, the mean of
        ! 1/(1 + exp(2 d (1 - 2 s))) is 1/2, and with (d, 0), (0, 0) it is ln((1 + e^2d)/2)/(2 d)
        v = pseudo_weights(reshape([1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp], [2, 2]), 200000, 2_8)
        call check('pseudo weights: bootstrap', abs(v(1) - log(0.5_dp*(1 + exp(2.0_dp)))/2), 2e-3_dp)
    end subroutine weights

    subroutine evidence()
        ! Groups with a common mean, m rows each: with the mean and the groups integrated out the density of the
        ! data is known, the two standard deviations are left to a product of trapezoidal rules in
        ! their logarithms
        integer, parameter :: groups = 5, m = 4, points = 400
        type(scaling_posterior_t) :: fit
        type(scaling_prior_t) :: prior
        type(hierarchy_level_t) :: level(1)
        real(dp) :: y(m*groups), none(m*groups, 0), total, within, mean(groups), a, b, s2, t2, f, v, c, reference
        real(dp) :: value, error
        integer :: at(m*groups), i, j
        logical :: good
        do i = 1, m*groups
            at(i) = (i - 1)/m + 1; y(i) = 0.4_dp*sin(2.0_dp*at(i)) + 0.15_dp*sin(7.0_dp*i)
        end do
        mean = sum(reshape(y, [m, groups]), 1)/m; within = sum((y - mean(at))**2); total = 0
        do i = -points, points
            do j = -points, points
                a = 10.0_dp*i/points - 1; b = 10.0_dp*j/points - 1; s2 = exp(2*a); t2 = exp(2*b)
                v = t2 + s2/m; c = 1/(groups/v + 1/25.0_dp)
                f = -0.5_dp*(groups*(m - 1)*(a*2 + log(2*acos(-1.0_dp))) + within/s2 + groups*log(real(m, dp)) &
                    + groups*(log(v) + log(2*acos(-1.0_dp))) + sum(mean**2)/v - c*(sum(mean)/v)**2 + log(25/c))
                total = total + exp(f + half_t(exp(a)) + half_t(exp(b)))*(10.0_dp/points)**2
            end do
        end do
        reference = log(total)
        level(1)%at = at
        call fit%setup(none, y, level, [integer ::], none(:0, :), y(:0), prior, .false.)
        call fit%sample(sampling_t(draws=2000, seed=4))
        call check('evidence: sampler', real(abs(fit%status - POSTERIOR_OK), dp), 0.5_dp)
        call check('evidence: importance sampling/error', abs(fit%log_evidence - reference)/fit%log_evidence_error, 4.0_dp)
        call bridge_evidence(fit, 4, 5_8, value, error, good)
        call check('evidence: bridge/error', abs(value - reference)/error, 4.0_dp)
        call check('evidence: error of the bridge', error, 0.03_dp)
        ! All parameters explicit, as for Student errors. Many degrees of freedom give the same value.
        prior%student = [20, 1]
        call fit%setup(none, y, level, [integer ::], none(:0, :), y(:0), prior, .true.)
        call fit%sample(sampling_t(draws=6000, seed=6))
        call check('evidence: sampler, all parameters', real(abs(fit%status - POSTERIOR_OK), dp), 0.5_dp)
        call bridge_evidence(fit, 4, 7_8, value, error, good)
        call check('evidence: bridge, all parameters/error', abs(value - reference)/error, 4.0_dp)
        call check('evidence: its error', error, 0.05_dp)
    end subroutine evidence

    real(dp) function half_t(s)
        real(dp), intent(in) :: s
        half_t = log(4/(sqrt(3.0_dp)*acos(-1.0_dp)*0.5_dp)) - 2*log(1 + (s/0.5_dp)**2/3) + log(s)
    end function half_t
end program test_law_average
