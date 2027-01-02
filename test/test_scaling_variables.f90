program test_scaling_variables
    !! Exponents in engineering and dimensionless variables (docs/scaling-laws.md#dimensionless-variables)
    !! against printed conversions, and statements about exponents as a prior against Gaussian conditioning.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_scaling_law, only: similarity_constraint
    use milca_scaling_posterior, only: scaling_posterior_t, hierarchy_level_t, scaling_prior_t
    use milca_scaling_variables, only: scaling_variables_t, scan_mean, RHO, BETA, NU, SAFETY, LENGTH
    implicit none
    character(10), parameter :: roles(9) = [character(10) :: 'current', 'field', 'density', 'power', 'size', &
        'elongation', 'aspect', 'mass', '']
    integer :: failures = 0
    call printed()
    call inverse()
    call balance()
    call knowledge()
    call restricted_exponents()
    call scans()
    if (failures > 0) error stop 1
contains
    subroutine check(name, error, limit)
        character(*), intent(in) :: name
        real(dp), intent(in) :: error, limit
        print '(a52, 2es10.2)', name, error, limit
        if (.not. error <= limit) failures = failures + 1
    end subroutine check

    subroutine printed()
        ! McDonald et al. (2006), IAEA EX/P3-5: (1) as (2), both terms of (5) as (6). The prints have two
        ! decimals, and the exponents b of the laws have errors of 0.005 that grow by |du/db|
        type(scaling_variables_t) :: v
        real(dp) :: u(9), derivative(9, 9), b(9), limit(9)
        integer :: k
        logical :: good
        real(dp), parameter :: law(8, 3) = reshape([ &
            0.93_dp, 0.15_dp, 0.41_dp, -0.69_dp, 1.97_dp, 0.78_dp, 0.58_dp, 0.19_dp, &
            1.64_dp, 0.0_dp, -0.18_dp, -0.44_dp, 1.03_dp, 0.0_dp, -0.39_dp, 0.0_dp, &
            0.62_dp, 0.0_dp, 0.64_dp, -0.53_dp, 2.12_dp, 0.0_dp, 1.15_dp, 0.0_dp], [8, 3])
        real(dp), parameter :: print(3, 3) = reshape([-2.70_dp, -0.90_dp, -0.01_dp, &
            -2.89_dp, -0.52_dp, -0.59_dp, -2.82_dp, 0.25_dp, -0.02_dp], [3, 3])
        call v%setup(roles)
        do k = 1, 3
            b = [law(:, k), 0.0_dp]
            call v%dimensionless(b, u, derivative, good)
            limit = 0.005_dp + 0.005_dp*sum(abs(derivative(:, :5)), 2)
            call check('printed: rho, beta, nu over rounding', maxval(abs(u(:3) - print(:, k))/limit(:3)), 1.0_dp)
            ! omega tau in (2) holds 1/M more than tau B
            if (k == 1) call check('printed: q, kappa, mass over rounding', maxval(abs([u(4), u(6), u(8) - 1] &
                - [-3.0_dp, 3.3_dp, 0.96_dp])/[0.05_dp, 0.05_dp, limit(8)]), 1.0_dp)
        end do
    end subroutine printed

    subroutine inverse()
        ! Error of central differences h^2 |f'''|/6 + 1e-16/h
        type(scaling_variables_t) :: v
        real(dp) :: u(9), b(9), du(9, 9), db(9, 9), up(9), down(9), at(9), difference(9, 9)
        real(dp), allocatable :: constraint(:, :), value(:), c(:)
        real(dp), parameter :: h = 1e-5_dp
        integer :: i
        logical :: good
        call v%setup(roles)
        u = [-2.7_dp, -0.4_dp, -0.3_dp, -1.5_dp, 0.0_dp, 1.2_dp, 0.3_dp, 1.1_dp, 0.4_dp]
        call v%engineering(u, b, db, good)
        do i = 1, 9
            at = u; at(i) = at(i) + h; call v%engineering(at, up, good=good)
            at(i) = at(i) - 2*h; call v%engineering(at, down, good=good)
            difference(:, i) = (up - down)/(2*h)
        end do
        call check('db/du against differences', maxval(abs(difference - db)), 1e-8_dp)
        call v%dimensionless(b, at, du, good)
        call check('there and back', maxval(abs(at - u)), 1e-13_dp)
        db = matmul(du, db)
        do i = 1, 9
            db(i, i) = db(i, i) - 1
        end do
        call check('du/db db/du = 1', maxval(abs(db)), 1e-12_dp)
        ! No dependence on the size at fixed rho, beta, nu and q is the constraint of Kadomtsev
        call similarity_constraint(roles(:5), 0, constraint, value, good)
        c = matmul(constraint, b(:5)) - value
        call check('similarity constraint holds', abs(c(1)), 1e-13_dp)
        u(LENGTH) = 0.1_dp; call v%engineering(u, b, good=good)
        call check('and breaks with a length', 1e-2_dp/abs(dot_product(constraint(1, :), b(:5)) - value(1)), 1.0_dp)
        u(:4) = [0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp]; call v%engineering(u, b, good=good)
        call check('tau on one side only refused', merge(1.0_dp, 0.0_dp, good), 0.5_dp)
    end subroutine inverse

    subroutine balance()
        ! tau from the law in rho, beta, nu, q, which hold tau themselves, by bisection, against the
        ! converted power law. Constant factors drop out of the ratio of two plasmas.
        type(scaling_variables_t) :: v
        real(dp) :: u(9), b(9), x(2, 9), low, high, t, ln_tau(2), w(2, 4)
        integer :: i, k
        logical :: good
        call v%setup(roles)
        u = [-2.8_dp, -0.3_dp, -0.4_dp, -1.2_dp, 0.0_dp, 0.5_dp, 0.2_dp, 0.6_dp, 0.3_dp]
        call v%engineering(u, b, good=good)
        x(1, :) = log([1.0_dp, 2.5_dp, 5.0_dp, 5.0_dp, 1.65_dp, 1.6_dp, 0.3_dp, 2.0_dp, 1.2_dp])
        x(2, :) = log([15.0_dp, 5.3_dp, 10.0_dp, 87.0_dp, 6.2_dp, 1.7_dp, 0.32_dp, 2.5_dp, 1.5_dp])
        do k = 1, 2
            low = -30; high = 30
            do i = 1, 100
                t = 0.5_dp*(low + high); w = v%values(x, [t, t])
                if (t + x(k, 2) - dot_product(u(:4), w(k, :)) - dot_product(u(6:), x(k, 6:)) > 0) then
                    high = t
                else
                    low = t
                end if
            end do
            ln_tau(k) = t
        end do
        call check('law solved for tau against power law', &
            abs(ln_tau(2) - ln_tau(1) - dot_product(b, x(2, :) - x(1, :))), 1e-12_dp)
    end subroutine balance

    subroutine knowledge()
        ! The prior N(0, S) of b with K b = k +- s has the covariance S - S K' (K S K' + s^2)^-1 K S
        type(scaling_posterior_t) :: fit
        type(scaling_prior_t) :: prior
        type(hierarchy_level_t) :: level(1)
        integer, parameter :: n = 12, p = 3
        real(dp) :: x(n, p), y(n), known(2, p), s(3, 3), ks(2, 3), c(2, 2), inverse(2, 2), at(p), cov(3, 3)
        real(dp) :: v(n, n), z(n, p), t(4), f, g(4), reference
        integer :: i, j
        logical :: good
        do i = 1, n
            x(i, :) = [cos(1.7_dp*i), sin(2.9_dp*i), cos(0.6_dp*i**2)]
            y(i) = 0.3_dp*x(i, 1) - 0.5_dp*x(i, 2) + 0.1_dp*sin(5.1_dp*i)
        end do
        known = reshape([1.0_dp, 0.0_dp, 2.0_dp, 1.0_dp, 0.0_dp, -1.0_dp], [2, p])
        prior%known = known; prior%known_value = [-0.7_dp, 0.4_dp]; prior%known_width = [0.2_dp, 0.05_dp]
        prior%widths = [1.5_dp, 0.7_dp, 0.3_dp]
        level(1)%at = [(1 + (i - 1)/4, i=1, n)]; level(1)%slopes = .true.; level(1)%only = [2]
        call fit%setup(x, y, level, [integer ::], x(:0, :), y(:0), prior, .false.)
        call check('knowledge: parameters', abs(fit%scales - 3.0_dp), 0.5_dp)
        s = 0
        do i = 1, p
            s(i, i) = prior%widths(i)**2
        end do
        ks = matmul(known, s); c = matmul(ks, transpose(known))
        c(1, 1) = c(1, 1) + 0.2_dp**2; c(2, 2) = c(2, 2) + 0.05_dp**2
        inverse = reshape([c(2, 2), -c(2, 1), -c(1, 2), c(1, 1)], [2, 2])/(c(1, 1)*c(2, 2) - c(1, 2)*c(2, 1))
        cov = s - matmul(transpose(ks), matmul(inverse, ks))
        at = matmul(transpose(ks), matmul(inverse, prior%known_value))
        z = x - spread(sum(x, 1)/n, 1, n); t(:3) = [0.3_dp, 0.2_dp, 0.15_dp]
        v = prior%level**2 + matmul(z, matmul(cov, transpose(z)))
        do j = 1, n
            do i = 1, n
                associate (a => (i - 1)/4, b => (j - 1)/4)
                    if (a == b) v(i, j) = v(i, j) + t(1)**2 + t(2)**2*(x(i, 2) - sum(x(4*a + 1:4*a + 4, 2))/4) &
                        *(x(j, 2) - sum(x(4*a + 1:4*a + 4, 2))/4)
                end associate
            end do
            v(j, j) = v(j, j) + t(3)**2
        end do
        reference = density_of(v, y - matmul(z, at))
        call fit%marginal(log(t(:3)), f, g(:3), good)
        do i = 1, 3
            ! Half-t prior of the standard deviations, 3 degrees of freedom, scale 0.5, and dt = t d(ln t)
            reference = reference + log(2*t(i)*gamma(2.0_dp)/(gamma(1.5_dp)*sqrt(3*acos(-1.0_dp))*0.5_dp)) &
                - 2*log(1 + (t(i)/0.5_dp)**2/3)
        end do
        call check('knowledge: ln density', abs(f - reference), 1e-10_dp)
    end subroutine knowledge

    subroutine restricted_exponents()
        ! A width of zero holds the exponent, a narrow statement approaches the exact constraint
        type(scaling_posterior_t) :: hard, narrow
        type(scaling_prior_t) :: prior, knows
        type(hierarchy_level_t) :: level(1)
        integer, parameter :: n = 40
        real(dp) :: x(n, 2), y(n), a(1), b(1), g(2), f(2)
        real(dp), allocatable :: h(:), m(:)
        integer :: i
        logical :: good
        do i = 1, n
            x(i, :) = [cos(1.7_dp*i), sin(2.9_dp*i)]
            y(i) = 0.3_dp*x(i, 1) - 0.5_dp*x(i, 2) + 0.1_dp*sin(5.1_dp*i)
        end do
        level(1)%at = [(1 + (i - 1)/10, i=1, n)]
        knows%known = reshape([1.0_dp, 1.0_dp], [1, 2]); knows%known_value = [0.5_dp]; knows%known_width = [1e-5_dp]
        call hard%setup(x, y, level, [integer ::], knows%known, knows%known_value, prior, .false.)
        call narrow%setup(x, y, level, [integer ::], x(:0, :), y(:0), knows, .false.)
        call hard%marginal(log([0.1_dp, 0.1_dp]), f(1), g, good, h)
        call narrow%marginal(log([0.1_dp, 0.1_dp]), f(2), g, good, m)
        a = hard%center(2) + dot_product(hard%map(2, :), h(:hard%free))
        b = narrow%center(2) + dot_product(narrow%map(2, :), m(:narrow%free))
        ! The information of the data on the sum is below n/s^2 = 4000 against 1e10 of the statement
        call check('narrow statement and constraint: exponent', abs(a(1) - b(1)), 1e-6_dp)
        call check('narrow statement and constraint: ln density', abs(f(1) - f(2)), 1e-4_dp)
        prior%widths = [0.0_dp, 1.5_dp]
        call narrow%setup(x, y, level, [integer ::], x(:0, :), y(:0), prior, .false.)
        call check('exponent of zero width', maxval(abs(narrow%map(2, :))) + abs(narrow%center(2)), 0.0_dp)
    end subroutine restricted_exponents

    subroutine scans()
        ! Equal errors e: closed form at fixed s, integrated by the trapezoidal rule on s itself. Without
        ! scatter prior the weighted mean.
        real(dp) :: mean, width, scatter, s, w, total, part, v, spread2, e
        real(dp), parameter :: value(4) = [0.0_dp, -0.1_dp, -0.6_dp, -0.9_dp]
        integer :: i
        e = 0.1_dp; spread2 = sum((value + 0.4_dp)**2); total = 0; part = 0; w = 0
        do i = 0, 2000000
            s = i*1e-4_dp; v = e**2 + s**2
            s = v**(-1.5_dp)*exp(-spread2/(2*v))/(1 + (s/0.5_dp)**2/3)**2
            total = total + s; part = part + s*v/4
        end do
        call scan_mean(value, spread(e, 1, 4), 0.5_dp, mean, width, scatter)
        call check('scans: mean', abs(mean + 0.4_dp), 1e-12_dp)
        call check('scans: width', abs(width/sqrt(part/total) - 1), 1e-5_dp)
        call check('scans: wider than equal exponents', e/2/width, 0.5_dp)
        call scan_mean(value, [0.1_dp, 0.2_dp, 0.1_dp, 0.3_dp], 1e-6_dp, mean, width, scatter)
        call check('scans: weighted mean', abs(mean - sum(value/[0.01_dp, 0.04_dp, 0.01_dp, 0.09_dp]) &
            /sum(1/[0.01_dp, 0.04_dp, 0.01_dp, 0.09_dp])), 1e-8_dp)
    end subroutine scans

    real(dp) function density_of(v, r) result(f)
        ! ln of the normal density of r with the covariance v by elimination
        real(dp), intent(in) :: v(:, :), r(:)
        real(dp) :: a(size(r), size(r)), b(size(r))
        integer :: i, j
        a = v; b = r; f = -0.5_dp*size(r)*log(2*acos(-1.0_dp))
        do i = 1, size(r)
            f = f - 0.5_dp*(log(a(i, i)) + b(i)**2/a(i, i))
            do j = i + 1, size(r)
                b(j) = b(j) - a(j, i)/a(i, i)*b(i)
                a(j, i + 1:) = a(j, i + 1:) - a(j, i)/a(i, i)*a(i, i + 1:)
            end do
        end do
    end function density_of
end program test_scaling_variables
