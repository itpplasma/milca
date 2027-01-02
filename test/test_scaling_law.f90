program test_scaling_law
    !! Constraints of a power law against confinement times built from dimensionless numbers
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortinfer_random_effects, only: random_effects_t, RANDOM_EFFECTS_OK
    use milca_scaling_law, only: similarity_constraint
    implicit none
    logical :: failed = .false.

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

    subroutine similarity()
        ! tau = q^s eps^r rho^a beta^d nu^c/B at random n, T, B, R, q and eps. The free fit in the
        ! engineering variables must obey the constraint without being told. Noise of 1e-4 keeps the
        ! likelihood finite.
        integer, parameter :: rows = 40
        character(8), parameter :: role(6) = [character(8) :: 'current', 'field', 'density', &
            'power', 'size', '']
        type(random_effects_t) :: law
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
            call check('similarity: status', real(abs(law%status - RANDOM_EFFECTS_OK), dp), 0.5_dp)
            if (law%status /= RANDOM_EFFECTS_OK) cycle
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
