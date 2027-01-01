module milca_scaling_variables
    !! Exponents of a confinement law in engineering and in dimensionless variables, and knowledge of the
    !! second kind as a prior for the first (docs/scaling-laws.md#dimensionless-variables).
    !!
    !! With the temperature from W = tau P, every dimensionless variable v is a power of the inputs x
    !! and of tau, ln v = A_v x + a_v ln tau. The law ln(tau B) = d ln v + g x_shape + h ln R reads in the
    !! engineering exponents b
    !!   K(b) u = b + e_B,  u = (d, g, h),   K = (A + a b)' for d, unit vectors for g and h,
    !! and has the exact derivative du/db = D K^-1, D = 1 - a d.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_scaling_diagnosis, only: dimensionless_map
    implicit none
    private
    public :: scaling_variables_t, scan_mean

    integer, parameter, public :: RHO = 1, BETA = 2, NU = 3, SAFETY = 4, LENGTH = 5
    character(8), parameter, public :: variable_name(5) = [character(8) :: 'rho', 'beta', 'nu', 'q', 'length']

    type :: scaling_variables_t
        integer :: p = 0
        logical :: valid = .false.
        real(dp), allocatable :: a(:, :)
            !! a(v, input): exponents of the inputs in variable v = RHO, BETA, NU, SAFETY
        real(dp) :: own(4) = 0
            !! Exponent of tau in them
        integer :: field = 0, size = 0
        integer, allocatable :: shape(:)
            !! Inputs besides current, field, density, power and size, in the order of u(6:)
    contains
        procedure :: setup, dimensionless, engineering, believe, values
    end type scaling_variables_t

    interface
        subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
            import :: dp
            integer, intent(in) :: n, nrhs, lda, ldb
            real(dp), intent(inout) :: a(lda, *), b(ldb, *)
            integer, intent(out) :: ipiv(*), info
        end subroutine dgesv
    end interface

contains

    subroutine setup(self, roles)
        class(scaling_variables_t), intent(out) :: self
        character(*), intent(in) :: roles(:)
            !! Those of `dimensionless_map`, blank for any other input
        character(10), parameter :: known(8) = [character(10) :: 'current', 'field', 'density', 'power', 'size', &
            'elongation', 'aspect', 'mass']
        real(dp), allocatable :: map(:, :)
        character(32), allocatable :: label(:)
        integer :: i, k
        logical :: valid
        self%p = size(roles)
        do i = 1, self%p
            k = findloc(known, roles(i), 1)
            if (k == 0 .and. roles(i) /= '' .or. k > 0 .and. count(roles == roles(i)) > 1) return
        end do
        call dimensionless_map(roles, roles, map, label, valid)
        if (.not. valid) return
        self%a = map(:4, :self%p); self%own = map(:4, self%p + 1)
        self%field = findloc(roles, 'field', 1); self%size = findloc(roles, 'size', 1)
        self%shape = pack([(i, i=1, self%p)], [(all(roles(i) /= known(:5)), i=1, self%p)])
        self%valid = .true.
    end subroutine setup

    subroutine dimensionless(self, b, u, derivative, good)
        !! u = exponents of tau B in (rho, beta, nu, q), of the size at fixed values of these, which is zero
        !! if the plasma equations decide, and of the shape inputs
        class(scaling_variables_t), intent(in) :: self
        real(dp), intent(in) :: b(:)
        real(dp), intent(out) :: u(:)
        real(dp), intent(out), optional :: derivative(:, :)
            !! du(i)/db(j)
        logical, intent(out) :: good
        real(dp) :: k(self%p, self%p), right(self%p, self%p + 1)
        integer :: i, pivot(self%p), info
        k = 0; right = 0
        k(:, :4) = transpose(self%a) + spread(b, 2, 4)*spread(self%own, 1, self%p)
        k(self%size, LENGTH) = 1
        do i = 1, size(self%shape)
            k(self%shape(i), 5 + i) = 1
        end do
        do i = 1, self%p
            right(i, i) = 1
        end do
        right(:, self%p + 1) = b; right(self%field, self%p + 1) = b(self%field) + 1
        call dgesv(self%p, self%p + 1, k, self%p, pivot, right, self%p, info)
        good = info == 0
        if (.not. good) return
        u = right(:, self%p + 1)
        if (present(derivative)) derivative = (1 - dot_product(self%own, u(:4)))*right(:, :self%p)
    end subroutine dimensionless

    pure subroutine engineering(self, u, b, derivative, good)
        !! Inverse of `dimensionless`. good: a positive power of tau is left, otherwise a small change of the
        !! power has no finite effect
        class(scaling_variables_t), intent(in) :: self
        real(dp), intent(in) :: u(:)
        real(dp), intent(out) :: b(:)
        real(dp), intent(out), optional :: derivative(:, :)
            !! db(i)/du(j)
        logical, intent(out) :: good
        real(dp) :: d
        d = 1 - dot_product(self%own, u(:4)); good = d > 0
        if (.not. good) return
        b = matmul(u(:4), self%a)
        b(self%field) = b(self%field) - 1
        b(self%size) = b(self%size) + u(LENGTH)
        b(self%shape) = b(self%shape) + u(6:)
        b = b/d
        if (.not. present(derivative)) return
        derivative = 0
        derivative(:, :4) = (transpose(self%a) + spread(b, 2, 4)*spread(self%own, 1, self%p))/d
        derivative(self%size, LENGTH) = 1/d
        block
            integer :: i
            do i = 1, size(self%shape)
                derivative(self%shape(i), 5 + i) = 1/d
            end do
        end block
    end subroutine engineering

    subroutine believe(self, variable, mean, width, at, known, value, scatter, good)
        !! The prior u(variable) = mean +- width as a statement known . b = value +- scatter, linear about
        !! the exponents `at`
        class(scaling_variables_t), intent(in) :: self
        integer, intent(in) :: variable
        real(dp), intent(in) :: mean, width, at(:)
        real(dp), intent(out) :: known(:), value, scatter
        logical, intent(out) :: good
        real(dp) :: u(self%p), derivative(self%p, self%p)
        known = 0; value = 0; scatter = width
        call self%dimensionless(at, u, derivative, good)
        if (.not. good) return
        known = derivative(variable, :)
        value = mean - u(variable) + dot_product(known, at)
    end subroutine believe

    pure function values(self, x, ln_tau) result(v)
        !! ln of (rho, beta, nu, q) without their constant factors, v(row, variable)
        class(scaling_variables_t), intent(in) :: self
        real(dp), intent(in) :: x(:, :), ln_tau(:)
        real(dp) :: v(size(x, 1), 4)
        v = matmul(x, transpose(self%a)) + spread(ln_tau, 2, 4)*spread(self%own, 1, size(x, 1))
    end function values

    pure subroutine scan_mean(value, error, scale, mean, width, scatter)
        !! Mean over devices of an exponent measured in single devices, value_i = mean + s eta_i + error_i,
        !! with a flat prior of the mean and a half-t prior with 3 degrees of freedom and `scale` of the
        !! scatter s. Given s all is normal, and the integral over s runs on ln s.
        real(dp), intent(in) :: value(:), error(:), scale
        real(dp), intent(out) :: mean, width
            !! Mean and standard deviation of the posterior of the mean
        real(dp), intent(out) :: scatter
            !! Root of the mean of s^2
        integer, parameter :: n = 2000
        real(dp) :: ln_s, s, v(size(value)), m(n), w(n), variance(n), s2(n), centre
        integer :: i
        do i = 1, n
            ! s/scale from 1e-4 to 1e4: the density of ln s falls as s below and as s^-3 above
            ln_s = log(1e-4_dp) + (i - 0.5_dp)/n*2*log(1e4_dp); s = exp(ln_s)*scale
            v = error**2 + s**2
            variance(i) = 1/sum(1/v); m(i) = variance(i)*sum(value/v); s2(i) = s**2
            w(i) = ln_s - 2*log(1 + exp(2*ln_s)/3) &
                + 0.5_dp*(log(variance(i)) - sum(log(v)) - sum((value - m(i))**2/v))
        end do
        w = exp(w - maxval(w)); w = w/sum(w)
        centre = sum(w*m); mean = centre
        width = sqrt(sum(w*(variance + (m - centre)**2)))
        scatter = sqrt(sum(w*s2))
    end subroutine scan_mean
end module milca_scaling_variables
