module milca_scaling_law
    !! Power laws y = c prod_i x_i^b_i fitted to several devices (docs/scaling-laws.md). In
    !! logarithms, row k of device g reads
    !!   y_k = z_k b + r_k u_g + e_k,    z = (1, x - mean),   r = (1, x - mean of device g),
    !!   u_gi ~ N(0, sigma_device_i^2),  e ~ N(0, sigma_row^2),   constraint b(2:) = value.
    !! A device deviates from the common law in its level and in its trends about its own mean, so
    !! many rows of one device do not fix the exponents of the common law. The variances maximise the
    !! restricted likelihood.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortopt_bfgs, only: bfgs_minimize, bfgs_options_t, bfgs_result_t
    use fortnum_ad_interfaces, only: fortnum_ad_status_t
    use fortnum_cholesky, only: cholesky_factorization_t
    use fortnum_status, only: fortnum_status_t, status_set, FORTNUM_OK, FORTNUM_DOMAIN_ERROR
    implicit none
    private
    public :: scaling_law_t, similarity_constraint
    integer, parameter, public :: LAW_OK = 0, LAW_INVALID = 1, LAW_SINGULAR = 2, &
        LAW_UNCONVERGED = 3

    type :: scaling_law_t
        real(dp), allocatable :: b(:)
            !! ln of the value at the mean of the inputs, then the exponents
        real(dp), allocatable :: sigma_device(:)
            !! Scatter between devices of the level and of the exponents inside a device
        real(dp), allocatable :: covariance(:, :), mean(:)
        real(dp) :: sigma_row = 0
        integer :: status = LAW_INVALID
    contains
        procedure :: fit => law_fit
        procedure :: predict => law_predict
    end type scaling_law_t

    type :: problem_t
        !! Sums over device g of the products of (z, y), of r and of r with (z, y)
        real(dp), allocatable :: zz(:, :, :), rr(:, :, :), rz(:, :, :), constraint(:, :), value(:)
        integer :: rows = 0
        type(scaling_law_t) :: law
    end type problem_t

contains

    subroutine law_fit(self, x, y, device, constraint, value)
        class(scaling_law_t), intent(out) :: self
        real(dp), intent(in) :: x(:, :), y(:)
            !! Logarithms, x(row, input)
        integer, intent(in) :: device(:)
            !! 1 to the number of devices, at least 2
        real(dp), intent(in) :: constraint(:, :), value(:)
            !! constraint(k, input). No rows for a free fit
        type(problem_t) :: problem
        type(bfgs_result_t) :: result
        real(dp), allocatable :: zy(:, :), local(:, :), start(:, :)
        real(dp) :: best
        integer :: n, p, g, k, chosen, rows(max(1, maxval(device)))
        n = size(y); p = size(x, 2)
        if (size(x, 1) /= n .or. size(device) /= n .or. size(constraint, 2) /= p) return
        if (size(constraint, 1) /= size(value) .or. n - 1 - p + size(value) < 1) return
        if (minval(device) < 1 .or. maxval(device) < 2) return
        rows = [(count(device == g), g=1, size(rows))]
        if (any(rows < 1)) return
        problem%law%mean = sum(x, 1)/n
        problem%constraint = constraint; problem%value = value; problem%rows = n
        allocate (problem%zz(p + 2, p + 2, size(rows)), problem%rr(p + 1, p + 1, size(rows)), &
            problem%rz(p + 1, p + 2, size(rows)))
        do g = 1, size(rows)
            allocate (zy(rows(g), p + 2)); zy(:, 1) = 1; zy(:, p + 2) = pack(y, device == g)
            do k = 1, p
                zy(:, k + 1) = pack(x(:, k), device == g) - problem%law%mean(k)
            end do
            local = zy(:, :p + 1)
            do k = 2, p + 1
                local(:, k) = zy(:, k) - sum(zy(:, k))/rows(g)
            end do
            problem%zz(:, :, g) = matmul(transpose(zy), zy)
            problem%rr(:, :, g) = matmul(transpose(local), local)
            problem%rz(:, :, g) = matmul(transpose(local), zy)
            deallocate (zy)
        end do
        ! The likelihood can have several maxima
        allocate (start(p + 1, 3))
        start(:, 1) = -5; start(:, 2) = 0; start(:, 3) = 4
        best = huge(best); chosen = 0; self%status = LAW_SINGULAR
        do k = 1, size(start, 2)
            call bfgs_minimize(deviance, start(:, k), problem, result, &
                bfgs_options_t(gradient_tolerance=1e-6_dp))
            if (result%status%code == FORTNUM_DOMAIN_ERROR) return
            if (result%value < best .and. result%gradient_norm < 1e-3_dp) then
                best = result%value; chosen = k
            end if
        end do
        self%status = LAW_UNCONVERGED
        if (chosen == 0) return
        call evaluate(problem, start(:, chosen), best)
        self%b = problem%law%b; self%mean = problem%law%mean
        self%covariance = problem%law%covariance; self%sigma_row = problem%law%sigma_row
        self%sigma_device = self%sigma_row*exp(start(:, chosen)/2)
        self%status = LAW_OK
    end subroutine law_fit

    subroutine deviance(n, x, f, g, ctx, status)
        integer, intent(in) :: n
        real(dp), intent(in) :: x(n)
        real(dp), intent(out) :: f, g(n)
        class(*), intent(inout) :: ctx
        type(fortnum_ad_status_t), intent(out) :: status
        f = 0; g = 0
        select type (ctx)
        type is (problem_t)
            call evaluate(ctx, x, f, g)
            call status_set(status%status, FORTNUM_OK, '')
            if (ctx%law%status /= LAW_OK) &
                call status_set(status%status, FORTNUM_DOMAIN_ERROR, 'singular')
        end select
    end subroutine deviance

    subroutine evaluate(problem, t, f, gradient)
        !! -2 ln of the restricted likelihood at sigma_device^2 = exp(t) sigma_row^2 with the best b
        !! and sigma_row, which are stored in problem%law with the covariance of b
        type(problem_t), intent(inout) :: problem
        real(dp), intent(in) :: t(:)
        real(dp), intent(out) :: f
        real(dp), intent(out), optional :: gradient(:)
        real(dp) :: solved(size(t), size(t) + 1, size(problem%zz, 3)), loss(size(t))
        real(dp) :: a(size(t) + 1, size(t) + 1), k(size(t), size(t)), lrz(size(t), size(t) + 1)
        real(dp) :: kkt(size(t) + size(problem%value), size(t) + size(problem%value))
        real(dp) :: scale(size(t)), work(64*size(kkt, 1)), rest, l(size(t))
        type(cholesky_factorization_t) :: factor
        type(fortnum_status_t) :: status
        integer :: pivot(size(kkt, 1)), m, q, g, i, info, freedom
        interface
            subroutine dgetrf(m, n, a, lda, ipiv, info)
                import :: dp
                integer, intent(in) :: m, n, lda
                real(dp), intent(inout) :: a(lda, *)
                integer, intent(out) :: ipiv(*), info
            end subroutine dgetrf
            subroutine dgetri(n, a, lda, ipiv, work, lwork, info)
                import :: dp
                integer, intent(in) :: n, lda, ipiv(*), lwork
                real(dp), intent(inout) :: a(lda, *), work(*)
                integer, intent(out) :: info
            end subroutine dgetri
        end interface
        m = size(t); q = size(problem%value); freedom = problem%rows - m + q
        problem%law%status = LAW_SINGULAR; f = 0
        if (present(gradient)) gradient = 0
        ! a = sum of Z'V^-1 Z over the devices with y as last column of Z. V = 1 + R D R' with
        ! D = l^2 has the inverse 1 - R l K^-1 l R', K = 1 + l R'R l.
        l = exp(t/2); a = sum(problem%zz, 3); loss = 0
        do g = 1, size(solved, 3)
            do i = 1, m
                k(:, i) = l*problem%rr(:, i, g)*l(i)
                k(i, i) = k(i, i) + 1
            end do
            call factor%factorize(k, status)
            if (status%code /= FORTNUM_OK) return
            f = f + 2*sum(log([(factor%lower(i, i), i=1, m)]))
            lrz = spread(l, 2, m + 1)*problem%rz(:, :, g)
            solved(:, :, g) = lrz
            call factor%solve(solved(:, :, g), status)
            a = a - matmul(transpose(lrz), solved(:, :, g))
            k = 0
            do i = 1, m
                k(i, i) = 1
            end do
            call factor%solve(k, status)
            loss = loss + 1 - [(k(i, i), i=1, m)]
        end do
        do i = 1, m
            if (.not. a(i, i) > 0) return
            scale(i) = 1/sqrt(a(i, i))
        end do
        ! Minimum of b.A b - 2 b.r under the constraint. The first block of the inverse is the
        ! covariance of b over sigma_row^2.
        kkt = 0
        do i = 1, m
            kkt(:m, i) = scale*a(:m, i)*scale(i)
        end do
        kkt(m + 1:, 2:m) = problem%constraint
        do i = 2, m
            kkt(m + 1:, i) = kkt(m + 1:, i)*scale(i)
            kkt(i, m + 1:) = kkt(m + 1:, i)
        end do
        call dgetrf(m + q, m + q, kkt, m + q, pivot, info)
        if (info /= 0) return
        if (minval([(abs(kkt(i, i)), i=1, m + q)]) < 1e-12_dp) return
        f = f + sum(log([(abs(kkt(i, i)), i=1, m + q)])) - 2*sum(log(scale))
        call dgetri(m + q, kkt, m + q, pivot, work, size(work), info)
        associate (law => problem%law)
            law%b = scale*(matmul(kkt(:m, :m), scale*a(:m, m + 1)) &
                + matmul(kkt(:m, m + 1:), problem%value))
            rest = a(m + 1, m + 1) - 2*dot_product(law%b, a(:m, m + 1)) &
                + dot_product(law%b, matmul(a(:m, :m), law%b))
            rest = max(rest, 1e-28_dp*max(a(m + 1, m + 1), tiny(rest)))
            f = f + freedom*log(rest)
            law%sigma_row = sqrt(rest/freedom)
            law%covariance = spread(scale, 2, m)*kkt(:m, :m)*spread(scale, 1, m)
            if (present(gradient)) then
                gradient = loss
                do g = 1, size(solved, 3)
                    associate (h => solved(:, :, g))
                        gradient = gradient &
                            - ((h(:, m + 1) - matmul(h(:, :m), law%b))/law%sigma_row)**2 &
                            - sum(matmul(h(:, :m), law%covariance)*h(:, :m), 2)
                    end associate
                end do
            end if
            law%covariance = law%sigma_row**2*law%covariance
            law%status = LAW_OK
        end associate
    end subroutine evaluate

    pure subroutine law_predict(self, x, y, sigma)
        !! ln of the value at the logarithms x of the inputs. sigma: standard deviation of the mean of
        !! a device outside the fit. Single rows scatter about it with sigma_row.
        class(scaling_law_t), intent(in) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: y, sigma
        real(dp) :: z(size(x) + 1)
        z = [1.0_dp, x - self%mean]
        y = dot_product(z, self%b)
        sigma = sqrt(dot_product(z, matmul(self%covariance, z)) + self%sigma_device(1)**2)
    end subroutine law_predict

    pure subroutine similarity_constraint(role, free, constraint, value, valid)
        !! Exponents of an energy confinement time tau that follow from the invariance of
        !! tau B = F(rho_*, beta, nu_*, geometry, q) under changes of density n, temperature T, field
        !! B and size R (Kadomtsev 1975, Connor and Taylor 1977). With I ~ B R and P ~ n T R^3/tau
        !! each row is one change of (n, T, B, R) that keeps every dimensionless number of F.
        character(*), intent(in) :: role(:)
            !! current, field, density, power, size, or aspect, elongation, mass or blank for a
            !! dimensionless input
        integer, intent(in) :: free
            !! 0: F depends on rho_*, beta and nu_*. 1: not on nu_*. 2: neither on nu_* nor on beta
        real(dp), allocatable, intent(out) :: constraint(:, :), value(:)
        logical, intent(out) :: valid
        real(dp), parameter :: change(4, 3) = reshape([ &
            -2.0_dp, -0.5_dp, -1.25_dp, 1.0_dp, &
            0.0_dp, 2.0_dp, 1.0_dp, 0.0_dp, &
            1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp], [4, 3])
        integer :: i, k
        valid = free >= 0 .and. free <= 2
        allocate (constraint(merge(free + 1, 0, valid), size(role)), value(merge(free + 1, 0, valid)))
        do k = 1, size(value)
            associate (n => change(1, k), t => change(2, k), b => change(3, k), r => change(4, k))
                value(k) = -b
                do i = 1, size(role)
                    select case (role(i))
                    case ('current'); constraint(k, i) = b + r
                    case ('field'); constraint(k, i) = b
                    case ('density'); constraint(k, i) = n
                    case ('power'); constraint(k, i) = n + t + 3*r + b
                    case ('size'); constraint(k, i) = r
                    case ('', 'aspect', 'elongation', 'mass'); constraint(k, i) = 0
                    case default; valid = .false.
                    end select
                end do
            end associate
        end do
    end subroutine similarity_constraint
end module milca_scaling_law
