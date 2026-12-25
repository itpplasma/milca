module milca_spline_fourier_smooth
    !! Equilibrium of a plasma that is unstable, or nearly so, to modes with the periodicity
    !! of the machine. There the smallest truncation error drives a large ripple, and the
    !! energy has no minimum next to the smooth state. The amplitudes of these soft modes stay
    !! at their values in a coarser state, all others solve the force balance. The force that
    !! holds the soft modes is the error of the state (docs/spline-fourier-map.md#smooth-state).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_report_t, sf_map_solve, sf_map_energy, &
        sf_map_hessian, sf_map_eliminate_lambda, sf_map_dof, sf_map_border_width, &
        sf_map_fold_check, add_step, indefinite_factor_t, indefinite_factor, &
        indefinite_solve, SF_OK, SF_BAD_INPUT, SF_FOLDED, SF_NOT_CONVERGED, SF_SINGULAR, SF_LAMBDA
    implicit none
    private
    public :: sf_smooth_solve

    ! Modes below this ratio of the stiffness to that without pressure are held. Between 0.005
    ! and 0.05 the energy of the precise quasi-axisymmetric state changes by 1e-12.
    real(dp), parameter :: soft = 0.05_dp

    interface
        subroutine dpotrf(uplo, n, a, lda, info)
            import :: dp
            character, intent(in) :: uplo
            integer, intent(in) :: n, lda
            real(dp), intent(inout) :: a(lda, *)
            integer, intent(out) :: info
        end subroutine
        subroutine dpotrs(uplo, n, nrhs, a, lda, b, ldb, info)
            import :: dp
            character, intent(in) :: uplo
            integer, intent(in) :: n, nrhs, lda, ldb
            real(dp), intent(in) :: a(lda, *)
            real(dp), intent(inout) :: b(ldb, *)
            integer, intent(out) :: info
        end subroutine
        subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
            import :: dp
            integer, intent(in) :: n, nrhs, lda, ldb
            real(dp), intent(inout) :: a(lda, *), b(ldb, *)
            integer, intent(out) :: ipiv(*), info
        end subroutine
        subroutine dsygv(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, info)
            import :: dp
            integer, intent(in) :: itype, n, lda, ldb, lwork
            character, intent(in) :: jobz, uplo
            real(dp), intent(inout) :: a(lda, *), b(ldb, *)
            real(dp), intent(out) :: w(*), work(*)
            integer, intent(out) :: info
        end subroutine
    end interface

    ! Hessian of min_lambda W: A - B C^-1 B^T, C as its Cholesky factor
    type :: reduced_t
        real(dp), allocatable :: band(:, :), border(:, :), corner(:, :)
    end type
contains

    subroutine sf_smooth_solve(map, tolerance, max_iterations, report, status, verbose)
        !! map: a state converged with fewer harmonics, the new ones zero, or any state
        !! whose amplitudes of the soft modes are to be kept. Converged when the gradient off
        !! the held directions is below tolerance times that of the start without pressure.
        !! report%held, %held_force: number of held modes and the force on them in the
        !! norm dual to the stiffness without pressure.
        type(sf_map_t), intent(inout) :: map
        real(dp), intent(in) :: tolerance
        integer, intent(in) :: max_iterations
        type(sf_map_report_t), intent(out) :: report
        integer, intent(out) :: status
        logical, intent(in), optional :: verbose
        type(sf_map_t) :: cold
        type(sf_map_report_t) :: cold_report
        type(reduced_t) :: rigid
        type(indefinite_factor_t) :: factor
        real(dp), allocatable :: g(:), d(:), dl(:), modes(:, :), row(:, :), y0(:, :, :), force(:)
        real(dp) :: energy, free, trial, t
        integer :: n, nl, it, halving
        logical :: talk
        talk = .false.
        if (present(verbose)) talk = verbose
        status = SF_BAD_INPUT
        if (.not. map%harmonic) return
        n = map%nbasis*map%nband*map%nmode; nl = sf_map_border_width(map)
        allocate (d(n), dl(nl))
        cold = map; cold%pres = 0
        if (allocated(cold%hot)) deallocate (cold%hot)
        call sf_map_solve(cold, tolerance, max_iterations, cold_report, status)
        if (status /= SF_OK) return
        call stiffness(cold, rigid, status)
        if (status /= SF_OK) return
        report%initial_gradient = cold_report%initial_gradient
        call state(map, energy, g, status)
        if (status /= SF_OK) return
        call factorize()
        if (status /= SF_OK) return
        call soft_modes(rigid, factor, nl, modes, status)
        if (status /= SF_OK) return
        report%held = size(modes, 2)
        call products(rigid, modes, row)
        free = off_held(g)
        do it = 0, max_iterations
            report%iterations = it; report%energy = energy
            force = matmul(transpose(modes), g)
            report%gradient = free; report%held_force = norm2(force)
            if (talk) print '(a,i4,es24.15,2es11.3,2(a,i0))', 'spline-Fourier smooth ', it, energy, &
                free/report%initial_gradient, report%held_force, ', held ', report%held, &
                ', negative directions ', report%negative
            if (free <= tolerance*report%initial_gradient) return
            if (it == max_iterations) exit
            call held_step(factor, row, -g, d, dl, status)
            if (status /= SF_OK) return
            y0 = map%y; t = 1
            do halving = 1, 12
                map%y = y0
                call add_step(map, t*d)
                map%y(1, 2:, SF_LAMBDA) = map%y(1, 2:, SF_LAMBDA) + t*dl(2:map%nmode)
                call state(map, energy, g, status)
                trial = huge(1.0_dp)
                if (status == SF_OK) trial = off_held(g)
                if (trial < free) exit
                t = t/2
            end do
            if (.not. trial < free) then
                status = SF_NOT_CONVERGED
                return
            end if
            free = trial
            call factorize()
            if (status /= SF_OK) return
        end do
        status = SF_NOT_CONVERGED
    contains
        real(dp) function off_held(g) result(rest)
            real(dp), intent(in) :: g(:)
            rest = norm2(g - matmul(row, matmul(transpose(modes), g)))
        end function

        subroutine factorize()
            real(dp), allocatable :: band(:, :), border(:, :), corner(:, :)
            allocate (band((map%degree + 1)*map%nband*map%nmode, n), border(n, nl), corner(nl, nl))
            call sf_map_hessian(map, band, .false., border, corner)
            call indefinite_factor(map, band, factor, status, border, corner)
            report%factorizations = report%factorizations + 1
            report%negative = factor%inertia(1); report%inertia_reliable = factor%reliable
            report%indefinite = factor%inertia(1) > 0
        end subroutine
    end subroutine sf_smooth_solve

    subroutine soft_modes(rigid, factor, nl, modes, status)
        !! Eigenvectors K x = mu K_0 x with mu < soft of the stiffness K behind factor against
        !! that without pressure, x^T K_0 x = 1, by subspace iteration with K^-1 K_0. mu is
        !! 1 where the pressure does not act and does not depend on the mesh.
        type(reduced_t), intent(in) :: rigid
        type(indefinite_factor_t), intent(inout) :: factor
        integer, intent(in) :: nl
        real(dp), allocatable, intent(out) :: modes(:, :)
        integer, intent(out) :: status
        integer, parameter :: sweeps = 40, largest = 320
        real(dp), allocatable :: x(:, :), y(:, :), z(:, :), kz(:, :), a(:, :), b(:, :), mu(:), &
            old(:), work(:), xl(:)
        integer :: n, k, i, j, sweep, info
        n = size(rigid%band, 2); k = 10
        allocate (xl(nl))
        do
            k = 2*k
            ! any start that is not orthogonal to a soft mode, the same in every run
            x = reshape([((modulo(i*(sqrt(5.0_dp) - 1)/2*(2*j - 1), 1.0_dp) - 0.5_dp, i=1, n), &
                j=1, k)], [n, k])
            allocate (mu(k), old(k), work(40*k), z(n, k))
            old = huge(1.0_dp)
            call products(rigid, x, y)
            do sweep = 1, sweeps
                do j = 1, k
                    call indefinite_solve(factor, y(:, j), z(:, j), xl, status)
                    if (status /= SF_OK) return
                end do
                call products(rigid, z, kz)
                a = matmul(transpose(z), y); b = matmul(transpose(z), kz)
                call dsygv(1, 'V', 'U', k, a, k, b, k, mu, work, size(work), info)
                status = SF_SINGULAR
                if (info /= 0) return
                x = matmul(z, a); y = matmul(kz, a)
                if (all(abs(mu - old) < 0.01_dp*abs(mu) .or. mu > 2*soft)) exit
                old = mu
            end do
            status = SF_OK
            j = count(mu < soft)
            if (j < k .or. k >= largest) exit
            deallocate (mu, old, work, z)
        end do
        ! more soft modes than that: the plasma is far beyond a state with this periodicity
        if (j == k) status = SF_NOT_CONVERGED
        modes = x(:, :j)
    end subroutine soft_modes

    subroutine held_step(factor, row, b, d, dl, status)
        !! K d = b + row s with row^T d = 0
        type(indefinite_factor_t), intent(inout) :: factor
        real(dp), intent(in) :: row(:, :), b(:)
        real(dp), intent(out) :: d(:), dl(:)
        integer, intent(out) :: status
        real(dp) :: u(size(row, 1), size(row, 2)), ul(size(dl), size(row, 2))
        real(dp) :: s(size(row, 2), size(row, 2)), q(size(row, 2), 1)
        integer :: pivot(size(row, 2)), k, m
        m = size(row, 2)
        call indefinite_solve(factor, b, d, dl, status)
        do k = 1, m
            if (status == SF_OK) call indefinite_solve(factor, row(:, k), u(:, k), ul(:, k), status)
        end do
        if (status /= SF_OK .or. m == 0) return
        s = matmul(transpose(row), u); q(:, 1) = matmul(transpose(row), d)
        call dgesv(m, 1, s, m, pivot, q, m, k)
        if (k /= 0) status = SF_SINGULAR
        d = d - matmul(u, q(:, 1)); dl = dl - matmul(ul, q(:, 1))
    end subroutine held_step

    subroutine stiffness(map, k, status)
        type(sf_map_t), intent(in) :: map
        type(reduced_t), intent(out) :: k
        integer, intent(out) :: status
        integer :: n, nl
        n = map%nbasis*map%nband*map%nmode; nl = sf_map_border_width(map)
        allocate (k%band((map%degree + 1)*map%nband*map%nmode, n), k%border(n, nl), k%corner(nl, nl))
        call sf_map_hessian(map, k%band, .false., k%border, k%corner)
        call dpotrf('L', nl, k%corner, nl, status)
        status = merge(SF_OK, SF_SINGULAR, status == 0)
    end subroutine stiffness

    subroutine products(k, x, y)
        type(reduced_t), intent(in) :: k
        real(dp), intent(in) :: x(:, :)
        real(dp), allocatable, intent(out) :: y(:, :)
        real(dp), allocatable :: t(:, :)
        integer :: n, i, j, m, info
        n = size(x, 1)
        allocate (y(n, size(x, 2)), source=0.0_dp)
        !$omp parallel do private(j, m)
        do i = 1, size(x, 2)
            do j = 1, n
                m = min(size(k%band, 1) - 1, n - j)
                y(j, i) = y(j, i) + k%band(1, j)*x(j, i) &
                    + dot_product(k%band(2:m + 1, j), x(j + 1:j + m, i))
                y(j + 1:j + m, i) = y(j + 1:j + m, i) + k%band(2:m + 1, j)*x(j, i)
            end do
        end do
        t = matmul(transpose(k%border), x)
        call dpotrs('L', size(t, 1), size(t, 2), k%corner, size(t, 1), t, size(t, 1), info)
        y = y - matmul(k%border, t)
    end subroutine products

    subroutine state(map, energy, g, status)
        !! Energy and gradient in the order of the band with lambda at its minimum
        type(sf_map_t), intent(inout) :: map
        real(dp), intent(out) :: energy
        real(dp), allocatable, intent(out) :: g(:)
        integer, intent(out) :: status
        real(dp) :: field(map%nbasis, map%nmode, 3), bound
        integer :: slot, k, f
        logical :: folded
        allocate (g(map%nbasis*map%nband*map%nmode))
        call sf_map_fold_check(map, folded, bound)
        status = SF_FOLDED
        if (folded) return
        call sf_map_eliminate_lambda(map, status)
        if (status /= SF_OK) return
        call sf_map_energy(map, energy, status, gradient=field)
        do slot = 1, map%nbasis
            do f = 1, map%nband
                do k = 1, map%nmode
                    g(sf_map_dof(map, slot, k, f)) = field(slot, k, f)
                end do
            end do
        end do
    end subroutine state
end module milca_spline_fourier_smooth
