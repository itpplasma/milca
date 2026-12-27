program test_scaling_law
    !! Power laws of several devices against the closed estimate of a balanced design, a dense solve
    !! with the full covariance of the rows and confinement times built from dimensionless numbers.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_scaling_law, only: scaling_law_t, similarity_constraint, LAW_OK
    implicit none
    logical :: failed = .false.

    call balanced()
    call unbalanced(.false.)
    call unbalanced(.true.)
    call similarity()
    if (failed) error stop 1

contains

    subroutine check(name, error, limit)
        character(*), intent(in) :: name
        real(dp), intent(in) :: error, limit
        print '(a46, 2es10.2)', name, error, limit
        failed = failed .or. .not. error < limit
    end subroutine check

    pure real(dp) function noise(k)
        ! Reproducible values without a pattern, about -1 to 1
        integer, intent(in) :: k
        noise = 2*modulo(k*0.7548776662466927_dp + 0.3_dp*sin(7.0_dp*k), 1.0_dp) - 1
    end function noise

    subroutine balanced()
        ! No inputs, m rows in each device: sigma_row^2 = M_w, sigma_device^2 = (M_b - M_w)/m with
        ! the mean squares within and between devices (Searle, Casella, McCulloch 1992)
        integer, parameter :: devices = 7, m = 5
        type(scaling_law_t) :: law
        real(dp) :: y(m, devices), mean(devices), within, between, x(m*devices, 0), v, sigma
        integer :: i, j, at(m, devices)
        do j = 1, devices
            do i = 1, m
                y(i, j) = 0.3_dp*noise(100 + j) + 0.1_dp*noise(i + m*j); at(i, j) = j
            end do
        end do
        mean = sum(y, 1)/m
        within = sum((y - spread(mean, 1, m))**2)/(devices*(m - 1))
        between = m*sum((mean - sum(mean)/devices)**2)/(devices - 1)
        call law%fit(x, reshape(y, [m*devices]), reshape(at, [m*devices]), x(:0, :), y(:0, 1))
        call check('balanced: status', real(abs(law%status - LAW_OK), dp), 0.5_dp)
        call check('balanced: scatter in a device', abs(law%sigma_row**2/within - 1), 1e-6_dp)
        call check('balanced: scatter between devices', &
            abs(law%sigma_device(1)**2*m/(between - within) - 1), 1e-6_dp)
        call law%predict(x(1, :), v, sigma)
        call check('balanced: mean', abs(v - sum(mean)/devices), 1e-12_dp)
        call check('balanced: error of a new device', &
            abs(sigma**2/((between - within)/m + between/(m*devices)) - 1), 1e-6_dp)
    end subroutine balanced

    subroutine unbalanced(held)
        ! Generalised least squares with the covariance matrix of all rows written out. The restricted
        ! likelihood from the same matrices is smaller for every other ratio of the variances. held:
        ! the constraint b_2 + 2 b_3 = 1 is eliminated by hand.
        logical, intent(in) :: held
        integer, parameter :: n = 40, devices = 8
        type(scaling_law_t) :: law
        character(6) :: name
        real(dp) :: x(n, 2), y(n), z(n, 3), r(n, 3), best, other, sigma_row, ratio(3), changed(3)
        real(dp), allocatable :: b(:), c(:, :), map(:, :), offset(:)
        integer :: at(n), i, k
        do k = 1, n
            at(k) = 1 + modulo(k*(k + 1)/2, devices)
        end do
        do k = 1, n
            x(k, :) = [noise(k) + 0.5_dp*at(k), noise(3*k + 1)]
            y(k) = 0.7_dp*x(k, 1) - 0.4_dp*x(k, 2) + 0.4_dp*noise(200 + at(k)) &
                + 0.8_dp*noise(220 + at(k))*x(k, 2) + 0.05_dp*noise(400 + k)
        end do
        if (held) then
            name = 'held: '
            call law%fit(x, y, at, reshape([1.0_dp, 2.0_dp], [1, 2]), [1.0_dp])
            map = reshape([1, 0, 0, 0, -2, 1], [3, 2]); offset = [0, 1, 0]
        else
            name = 'free: '
            call law%fit(x, y, at, x(:0, :), y(:0))
            map = reshape([1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3]); offset = [0, 0, 0]
        end if
        z(:, 1) = 1; z(:, 2:) = x - spread(law%mean, 1, n); r = z
        do k = 1, n
            r(k, 2:) = x(k, :) - sum(x, 1, spread(at == at(k), 2, 2))/count(at == at(k))
        end do
        ratio = (law%sigma_device/law%sigma_row)**2
        best = dense(ratio, matmul(z, map), r, y - matmul(z, offset), at, b, c, sigma_row)
        b = offset + matmul(map, b); c = matmul(map, matmul(c, transpose(map)))
        call check(name//'scatter between devices > 0', &
            0.02_dp/law%sigma_device(1) + 0.02_dp/law%sigma_device(3), 1.0_dp)
        call check(name//'exponents', maxval(abs(b - law%b)), 1e-9_dp)
        call check(name//'covariance', maxval(abs(c - law%covariance))/maxval(abs(c)), 1e-9_dp)
        call check(name//'scatter in a device', abs(sigma_row/law%sigma_row - 1), 1e-9_dp)
        do i = 1, 3, 2
            do k = -1, 1, 2
                changed = ratio; changed(i) = ratio(i)*(1 + 0.02_dp*k)
                other = dense(changed, matmul(z, map), r, y - matmul(z, offset), at, b, c, &
                    sigma_row)
                call check(name//'maximum of the likelihood', best - other, 0.0_dp)
            end do
        end do
    end subroutine unbalanced

    real(dp) function dense(ratio, z, r, y, at, b, c, sigma_row) result(f)
        real(dp), intent(in) :: ratio(:), z(:, :), r(:, :), y(:)
        integer, intent(in) :: at(:)
        real(dp), allocatable, intent(out) :: b(:), c(:, :)
        real(dp), intent(out) :: sigma_row
        real(dp) :: v(size(y), size(y)), w(size(y), size(y)), ln_v, ln_a, rest(size(y))
        integer :: i, j, n
        n = size(y)
        do j = 1, n
            do i = 1, n
                v(i, j) = merge(sum(ratio*r(i, :)*r(j, :)), 0.0_dp, at(i) == at(j)) &
                    + merge(1, 0, i == j)
            end do
        end do
        allocate (c(size(z, 2), size(z, 2)))
        call invert(v, w, ln_v)
        call invert(matmul(transpose(z), matmul(w, z)), c, ln_a)
        b = matmul(c, matmul(transpose(z), matmul(w, y)))
        rest = y - matmul(z, b)
        sigma_row = sqrt(dot_product(rest, matmul(w, rest))/(n - size(b)))
        c = c*sigma_row**2
        f = ln_v + ln_a + 2*(n - size(b))*log(sigma_row)
    end function dense

    subroutine invert(a, inverse, ln_det)
        ! Gauss-Jordan for a symmetric positive definite matrix
        real(dp), intent(in) :: a(:, :)
        real(dp), intent(out) :: inverse(:, :), ln_det
        real(dp) :: w(size(a, 1), 2*size(a, 1)), pivot
        integer :: i, j, n
        n = size(a, 1); w = 0; w(:, :n) = a; ln_det = 0
        do i = 1, n
            w(i, n + i) = 1
        end do
        do i = 1, n
            pivot = w(i, i); ln_det = ln_det + log(pivot); w(i, :) = w(i, :)/pivot
            do j = 1, n
                if (j /= i) w(j, :) = w(j, :) - w(j, i)*w(i, :)
            end do
        end do
        inverse = w(:, n + 1:)
    end subroutine invert

    subroutine similarity()
        ! tau = q^s eps^r rho^a beta^d nu^c/B at random n, T, B, R, q and eps. The free fit in the
        ! engineering variables must obey the constraint without being told. Noise of 1e-4 keeps the
        ! likelihood finite.
        integer, parameter :: rows = 40
        character(8), parameter :: role(6) = [character(8) :: 'current', 'field', 'density', &
            'power', 'size', '']
        type(scaling_law_t) :: law
        real(dp), allocatable :: constraint(:, :), value(:)
        real(dp) :: x(rows, 6), y(rows), n, t, b, r, q, eps, power(3), tau
        integer :: k, free, at(rows)
        logical :: valid
        do free = 0, 2
            power = [-2.3_dp, merge(-0.6_dp, 0.0_dp, free < 2), merge(-0.3_dp, 0.0_dp, free < 1)]
            do k = 1, rows
                n = exp(noise(k)); t = exp(noise(50 + k)); b = exp(noise(100 + k))
                r = exp(noise(150 + k)); q = exp(noise(200 + k)); eps = exp(noise(250 + k))
                tau = q**(-1.4_dp)*eps**0.3_dp*(sqrt(t)/(b*r))**power(1)*(n*t/b**2)**power(2) &
                    *(n*r/t**2)**power(3)/b
                x(k, :) = log([b*r/q, b, n, n*t*r**3/tau, r, eps]); y(k) = log(tau) + 1e-4_dp*noise(700 + k)
                at(k) = 1 + modulo(k, 4)
            end do
            call law%fit(x, y, at, x(:0, :), y(:0))
            call check('similarity: status', real(abs(law%status - LAW_OK), dp), 0.5_dp)
            if (law%status /= LAW_OK) cycle
            call similarity_constraint(role, free, constraint, value, valid)
            call check('similarity: number of constraints', abs(size(value) - free - 1.0_dp), 0.5_dp)
            call check('similarity: free fit obeys it', &
                maxval(abs(matmul(constraint, law%b(2:)) - value)), 1e-3_dp)
        end do
        ! Published exponents of IPB98(y,2), rounded to 0.01, high-beta constraint
        call similarity_constraint(role, 0, constraint, value, valid)
        call check('similarity: IPB98(y,2)', abs(dot_product(constraint(1, :), &
            [0.93_dp, 0.15_dp, 0.41_dp, -0.69_dp, 1.97_dp, 0.58_dp]) - value(1)), &
            0.005_dp*sum(abs(constraint(1, :))))
        call similarity_constraint(['nonsense'], 0, constraint, value, valid)
        call check('similarity: unknown role refused', merge(1.0_dp, 0.0_dp, valid), 0.5_dp)
    end subroutine similarity
end program test_scaling_law
