program test_resonance_range
    !! Range of reconnected fluxes against layers solved by milca_kinetic_layer_match, which
    !! shares no code with it: no layer leaves the disc and a coupled one reaches its edge.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_resonance_range, only: resonance_range, RANGE_OK, RANGE_UNSTABLE
    use milca_kinetic_layer_match, only: klm_solve, KLM_OK
    implicit none
    integer, parameter :: n = 3
    real(dp), parameter :: pi = acos(-1.0_dp)
    ! Outer region of three surfaces: -E Hermitian and positive definite
    complex(dp), parameter :: s(n, n) = reshape([ &
        (5.0_dp, 0.0_dp), (1.2_dp, 0.4_dp), (0.3_dp, -0.2_dp), &
        (1.2_dp, -0.4_dp), (7.0_dp, 0.0_dp), (1.9_dp, 0.1_dp), &
        (0.3_dp, 0.2_dp), (1.9_dp, -0.1_dp), (9.0_dp, 0.0_dp)], [n, n])
    complex(dp), parameter :: c(n) = [(2.0_dp, 0.5_dp), (-1.0_dp, 1.0_dp), (0.7_dp, -3.0_dp)]
    logical :: failed = .false.

    call one_surface()
    call three_surfaces(0.0_dp)
    call three_surfaces(pi/8)
    call unstable()
    if (failed) error stop 1

contains

    subroutine check(name, ok)
        character(*), intent(in) :: name
        logical, intent(in) :: ok
        print '(a, 2x, l1)', name, ok
        failed = failed .or. .not. ok
    end subroutine check

    subroutine one_surface()
        ! D = |D| exp(i phase) with the phase of the edge of the sector lies on the circle
        ! through 0 (shielded) and c/S (open)
        complex(dp) :: centre(1), psi(1)
        real(dp) :: radius(1), off, lag
        integer :: status, i, j
        off = 0
        do j = 0, 1
            lag = j*pi/8
            call resonance_range(reshape([(4.0_dp, 0.0_dp)], [1, 1]), [(3.0_dp, 0.0_dp)], &
                reshape([(1.0_dp, 0.0_dp)], [1, 1]), lag, centre, radius, status)
            if (status /= RANGE_OK) off = huge(off)
            do i = -8, 8
                psi = 3/(4 + 4*2.0_dp**i*exp(cmplx(0, pi/2 + lag, dp)))
                off = max(off, abs(abs(psi(1) - centre(1)) - radius(1)))
            end do
        end do
        call check('one surface: edge of the sector on the circle', off < 1e-14_dp)
    end subroutine one_surface

    subroutine three_surfaces(lag)
        real(dp), intent(in) :: lag
        integer, parameter :: trials = 20000
        complex(dp) :: g(n, n + 1), centre(n + 1), psi(n), zero(n)
        real(dp) :: radius(n + 1), u(2*n), nearest(n + 1), torque(n), amplitude, phase
        integer :: status, k, trial
        g = 0
        do k = 1, n
            g(k, k) = 1
        end do
        g(:, n + 1) = c
        zero = 0; nearest = 0
        call random_seed(put=spread(20261227, 1, 64))
        call resonance_range(s, c, g, lag, centre, radius, status)
        do trial = 1, trials
            call random_number(u)
            do k = 1, n
                amplitude = 10**(4*u(k) - 1.5_dp)
                phase = lag + pi*(u(n + k) - 0.5_dp)
                if (u(n + k) > 0.6_dp) phase = lag + pi/2
                zero(k) = amplitude*exp(cmplx(0, phase, dp))
            end do
            call klm_solve(-s, c, zero, zero, spread(1.0_dp, 1, n), [2, 3, 4], 1, 1.0_dp, psi, &
                torque, k)
            if (k /= KLM_OK) status = 1
            nearest = max(nearest, abs(matmul(conjg(transpose(g)), psi) - centre)/radius)
        end do
        print '(a, f6.3, a, 4f9.5)', 'lag', lag, ' largest distance over radius', nearest
        call check('three surfaces: every layer inside', status == RANGE_OK .and. &
            all(nearest <= 1 + 1e-12_dp))
        do k = 1, n
            call klm_solve(-s - extreme_layer(g(:, k), lag), c, 0*zero, 0*zero, &
                spread(1.0_dp, 1, n), [2, 3, 4], 1, 1.0_dp, psi, torque, status)
            nearest(k) = abs(psi(k) - centre(k))/radius(k)
        end do
        call check('three surfaces: a coupled layer reaches the edge', &
            all(abs(nearest(:n) - 1) < 1e-12_dp))
    end subroutine three_surfaces

    function extreme_layer(g, lag) result(d)
        ! D + S = exp(i lag) cos(lag) L (1/2 + U/2)^-1 L^H, S = L L^H, for the unitary U that turns
        ! L^-1 c into the direction of L^-1 g
        complex(dp), intent(in) :: g(n)
        real(dp), intent(in) :: lag
        complex(dp) :: d(n, n), l(n, n), a(n), b(n), w(n), u(n, n), turn, none(n), column(n)
        real(dp) :: unused(n)
        integer :: i, j, status
        l = 0
        do j = 1, n
            l(j, j) = sqrt(real(s(j, j), dp) - sum(abs(l(j, :j - 1))**2))
            do i = j + 1, n
                l(i, j) = (s(i, j) - sum(l(i, :j - 1)*conjg(l(j, :j - 1))))/l(j, j)
            end do
        end do
        a = c; b = g
        do i = 1, n
            a(i) = (a(i) - sum(l(i, :i - 1)*a(:i - 1)))/l(i, i)
            b(i) = (b(i) - sum(l(i, :i - 1)*b(:i - 1)))/l(i, i)
        end do
        a = a/sqrt(sum(abs(a)**2)); b = b/sqrt(sum(abs(b)**2))
        turn = dot_product(b, a)/abs(dot_product(b, a))
        w = a/turn - b
        none = 0
        do j = 1, n
            u(:, j) = -2*w*conjg(w(j))/sum(abs(w)**2)
            u(j, j) = u(j, j) + 1
        end do
        u = u/turn
        do j = 1, n
            u(j, j) = u(j, j) + 1
        end do
        do j = 1, n
            ! Column j of (1/2 + U/2)^-1
            column = 0; column(j) = 2
            call klm_solve(-u, column, none, none, spread(1.0_dp, 1, n), [2, 3, 4], 1, 1.0_dp, &
                d(:, j), unused, status)
        end do
        d = exp(cmplx(0, lag, dp))*cos(lag)*matmul(l, matmul(d, conjg(transpose(l)))) - s
    end function extreme_layer

    subroutine unstable()
        complex(dp) :: centre(1), t(n, n)
        real(dp) :: radius(1)
        integer :: status
        t = s; t(1, 1) = 0.1_dp
        call resonance_range(t, c, reshape(c, [n, 1]), 0.0_dp, centre, radius, status)
        call check('tearing-unstable plasma refused', status == RANGE_UNSTABLE)
    end subroutine unstable
end program test_resonance_range
