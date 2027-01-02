program test_two_term_law
    !! Sum of edge and core: the density against a dense normal distribution and differences, the exchange
    !! of the terms, and a known synthetic truth recovered with the energy of the edge measured.
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64, error_unit
    use milca_two_term_law, only: two_term_t
    use fortinfer_hierarchy, only: hierarchy_level_t, hierarchy_prior_t
    implicit none
    integer, parameter :: devices = 10, each = 12, n = devices*each, p = 2
    real(dp), parameter :: edge(3) = [log(0.3_dp), 1.5_dp, -0.3_dp], core(3) = [log(0.7_dp), 2.6_dp, -0.9_dp]
    real(dp) :: x(n, p), y(n), ln_edge(n), a(n), c(n)
    integer :: device(n), shot(n), k, d, rows(40), failures = 0
    type(hierarchy_level_t) :: level(1)
    type(two_term_t) :: both, sum_only
    real(dp), allocatable :: b(:, :)
    real(dp) :: covariance(6, 6), spread_sum(2), spread_both(2), distance(6)

    call synthetic()
    call dense_density()
    call both%setup(x, y, level, shot, hierarchy_prior_t(), [edge(1), 0.0_dp, 0.0_dp, core(1), 0.0_dp, 0.0_dp], &
        spread(3.0_dp, 1, 6), ln_edge(rows), rows)
    call both%sample(start_of(both), 4, 1000, 11_int64)
    call expect('diagnostics', merge(0.0_dp, 1.0_dp, both%good), 0.5_dp)
    b = both%coefficients(); distance = sum(b, 2)/size(b, 2)
    covariance = matmul(b - spread(distance, 2, size(b, 2)), transpose(b - spread(distance, 2, size(b, 2))))/size(b, 2)
    spread_both = [sqrt(covariance(2, 2)), sqrt(covariance(5, 5))]
    write (*, '(a, 6f8.3)') 'mean  ', distance
    write (*, '(a, 6f8.3)') 'error ', [(sqrt(covariance(k, k)), k=1, 6)]
    distance = distance - [edge, core]
    ! Quantile 0.999 of chi squared with 6 degrees of freedom
    call expect('known truth, chi squared', dot_product(distance, solved(covariance, distance)), 22.5_dp)

    ! Without the energy of the edge the same prior for both terms leaves each exponent at either truth
    call sum_only%setup(x, y, level, shot, hierarchy_prior_t(), [-0.7_dp, 2.0_dp, -0.6_dp, -0.7_dp, 2.0_dp, -0.6_dp], &
        spread(1.0_dp, 1, 6))
    call exchange(sum_only)
    call sum_only%setup(x, y, level, shot, hierarchy_prior_t(), [edge(1), 2.0_dp, -0.6_dp, core(1), 2.0_dp, -0.6_dp], &
        [0.3_dp, 1.0_dp, 1.0_dp, 0.3_dp, 1.0_dp, 1.0_dp])
    call sum_only%sample(start_of(sum_only), 2, 400, 12_int64)
    b = sum_only%coefficients()
    spread_sum = [deviation(b(2, :)), deviation(b(5, :))]
    write (*, '(a, 2f8.3, a, 2f8.3, a, l2)') 'errors of the exponents of x1, sum only', spread_sum, ', with the edge', &
        spread_both, ', diagnostics', sum_only%good
    call expect('measured edge narrows both terms', maxval(spread_both/spread_sum), 0.5_dp)
    if (failures > 0) error stop 1
contains
    subroutine synthetic()
        real(dp) :: u(4), of_device, of_shot, of_edge
        integer :: seed(64), i
        seed = [(7919*i, i=1, 64)]; call random_seed(put=seed)
        k = 0
        do d = 1, devices
            call random_number(u); of_device = 0.15_dp*normal(); of_edge = 0.05_dp*normal()
            do i = 1, each
                k = k + 1; device(k) = d; shot(k) = (k + 1)/2
                if (mod(i, 2) == 1) of_shot = 0.05_dp*normal()
                x(k, :) = [1.5_dp*(u(1) - 0.5_dp) + 0.1_dp*normal(), 2*(u(2) - 0.5_dp) + 0.5_dp*normal()]
                y(k) = of_device + of_shot + 0.08_dp*normal(); ln_edge(k) = of_edge + 0.1_dp*normal()
            end do
        end do
        ! Constants at the mean of the inputs, as in the law
        a = edge(1) + matmul(x - spread(sum(x, 1)/n, 1, n), edge(2:))
        c = core(1) + matmul(x - spread(sum(x, 1)/n, 1, n), core(2:))
        y = y + log(exp(a) + exp(c)); ln_edge = ln_edge + a
        level(1)%at = device; rows = [(3*k - 2, k=1, 40)]
    end subroutine synthetic

    subroutine dense_density()
        ! The same with the covariance of all rows written out
        type(two_term_t) :: law
        real(dp), allocatable :: t(:), g(:), up(:)
        real(dp) :: f, high, low, v(n, n), w(40, 40), r(n), s(40), difference, two(2), dense(2), bb(6)
        logical :: good
        integer :: i, j, which
        call law%setup(x, y, level, shot, hierarchy_prior_t(), [edge, core], spread(0.5_dp, 1, 6), ln_edge(rows), rows)
        t = start_of(law); allocate (g(size(t)), up(size(t)))
        do which = 1, 2
            t = log([0.2_dp, 0.1_dp, 0.06_dp, 0.07_dp, 0.12_dp, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp])
            if (which == 1) t(6:) = [0.3_dp, -0.4_dp, 0.8_dp, -0.2_dp, 0.5_dp, 0.1_dp]
            bb = [edge, core] + 0.5_dp*t(6:)
            a = bb(1) + matmul(law%x, bb(2:3)); c = bb(4) + matmul(law%x, bb(5:6))
            r = y - log(exp(a) + exp(c)); s = ln_edge(rows) - a(rows)
            v = 0; w = 0
            do j = 1, n
                v(j, j) = exp(2*t(2))
                where (device == device(j)) v(:, j) = v(:, j) + exp(2*t(1))
                where (shot == shot(j)) v(:, j) = v(:, j) + exp(2*t(3))
            end do
            do j = 1, 40
                w(j, j) = exp(2*t(5))
                where (device(rows) == device(rows(j))) w(:, j) = w(:, j) + exp(2*t(4))
            end do
            call law%density(t, two(which), g, good)
            dense(which) = normal_density(v, r) + normal_density(w, s) - 0.5_dp*sum(t(6:)**2)
        end do
        ! The standard deviations are equal in both, so their prior drops out
        call expect('dense covariance', abs((two(1) - two(2)) - (dense(1) - dense(2)))/abs(dense(1) - dense(2)), 1e-10_dp)
        t(6:) = [0.3_dp, -0.4_dp, 0.8_dp, -0.2_dp, 0.5_dp, 0.1_dp]
        call law%density(t, f, g, good); difference = 0
        do i = 1, size(t)
            t(i) = t(i) + 1e-5_dp; call law%density(t, high, up, good)
            t(i) = t(i) - 2e-5_dp; call law%density(t, low, up, good)
            t(i) = t(i) + 1e-5_dp
            difference = max(difference, abs((high - low)/2e-5_dp - g(i))/max(1.0_dp, abs(g(i))))
        end do
        call expect('gradient against differences', difference, 1e-5_dp)
    end subroutine dense_density

    subroutine exchange(law)
        type(two_term_t), intent(inout) :: law
        real(dp), allocatable :: t(:), g(:)
        real(dp) :: f(2)
        logical :: good
        t = start_of(law); allocate (g(size(t))); t(4:) = [0.3_dp, -0.4_dp, 0.8_dp, -0.2_dp, 0.5_dp, 0.1_dp]
        call law%density(t, f(1), g, good)
        t(4:) = t([7, 8, 9, 4, 5, 6]); call law%density(t, f(2), g, good)
        call expect('exchange of the terms', abs(f(1) - f(2)), 1e-9_dp)
    end subroutine exchange

    function start_of(law) result(t)
        type(two_term_t), intent(in) :: law
        real(dp), allocatable :: t(:)
        allocate (t(law%parameters)); t = 0; t(:law%scales) = log(0.1_dp)
    end function start_of

    real(dp) function normal_density(v, r) result(f)
        real(dp), intent(in) :: v(:, :), r(:)
        real(dp) :: l(size(r), size(r)), z(size(r))
        integer :: i, j
        l = 0; f = 0
        do j = 1, size(r)
            l(j, j) = sqrt(v(j, j) - sum(l(j, :j - 1)**2))
            do i = j + 1, size(r)
                l(i, j) = (v(i, j) - dot_product(l(i, :j - 1), l(j, :j - 1)))/l(j, j)
            end do
            z(j) = (r(j) - dot_product(l(j, :j - 1), z(:j - 1)))/l(j, j)
            f = f - log(l(j, j)) - 0.5_dp*z(j)**2
        end do
    end function normal_density

    function solved(m, v) result(z)
        ! Gauss-Jordan
        real(dp), intent(in) :: m(:, :), v(:)
        real(dp) :: z(size(v)), w(size(v), size(v) + 1)
        integer :: i, j
        w(:, :size(v)) = m; w(:, size(v) + 1) = v
        do i = 1, size(v)
            w(i, :) = w(i, :)/w(i, i)
            do j = 1, size(v)
                if (j /= i) w(j, :) = w(j, :) - w(j, i)*w(i, :)
            end do
        end do
        z = w(:, size(v) + 1)
    end function solved

    real(dp) function deviation(v)
        real(dp), intent(in) :: v(:)
        deviation = sqrt(sum((v - sum(v)/size(v))**2)/size(v))
    end function deviation

    real(dp) function normal()
        real(dp) :: u(2)
        call random_number(u); normal = sqrt(-2*log(1 - u(1)))*cos(2*acos(-1.0_dp)*u(2))
    end function normal

    subroutine expect(what, value, limit)
        character(*), intent(in) :: what
        real(dp), intent(in) :: value, limit
        write (*, '(a, t40, es10.2, a, es10.2)') what, value, ' below ', limit
        if (value <= limit) return
        failures = failures + 1; write (error_unit, '(2a)') 'FAIL: ', what
    end subroutine expect
end program test_two_term_law
