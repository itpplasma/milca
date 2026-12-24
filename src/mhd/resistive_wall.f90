module milca_resistive_wall
    ! Fastest growing mode of an ideal plasma inside a thin resistive wall
    ! (docs/stability-flux-coordinates.md, resistive wall). With the wall currents y
    ! of milca_vacuum_family the energy
    !   Q[x, y] = x^H K x - 2 Re y^H C^H x + y^H (D + gamma) y + gamma^2 x^H M x
    ! is stationary, K the stiffness with the wall made ideal, C the coupling of the
    ! wall currents to the edge and D their decay rates. Above the growth rate with
    ! the ideal wall x follows from y, and gamma is a root of the lowest eigenvalue
    ! of the small matrix gamma + D - C^H (K + gamma^2 M)^(-1) C. Coils whose voltage
    ! follows the flux of sensors add a matrix without symmetry.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use fortsparse, only: csc_z_t, csc_matvec, sparse_solver_t, sparse_factor, &
        sparse_solve_block, sparse_destroy, fortsparse_status_t, FORTSPARSE_OK, &
        FORTSPARSE_BACKEND_NATIVE, FORTSPARSE_SYM_HERMITIAN, FORTSPARSE_SYM_GENERAL
    use fortnum_lapack_syev, only: fortnum_zhegv
    use fortnum_lapack_geev, only: fortnum_zgeev
    use milca_ideal_flux, only: flux_space_t, flux_assemble, flux_equilibrium_t
    use milca_ideal_families, only: family_mode_t, family_lowest
    use milca_coil_circuits, only: feedback_loop_t
    implicit none
    private
    public :: wall_growth, feedback_growth
contains
    subroutine wall_growth(space, equilibrium, gam, mu, delta, mode, growth, change)
        ! growth of the fastest mode in v_A/L, zero if the plasma is stable without
        ! the wall, and its displacement mode%x. mode%below counts the eigenvalues below
        ! -delta with the wall made ideal. change is the relative change of growth in
        ! the last step, whose square estimates its error. A rate within 1e-6 of that with
        ! the ideal wall, next to which the matrix is singular, is not resolved further.
        type(flux_space_t), intent(in) :: space
        class(flux_equilibrium_t), intent(in) :: equilibrium
        real(dp), intent(in) :: gam, mu, delta
        type(family_mode_t), intent(out) :: mode
        real(dp), intent(out) :: growth, change
        integer, parameter :: steps = 60
        type(csc_z_t) :: stiffness, mass
        type(fortsparse_status_t) :: status
        complex(dp), allocatable :: response(:, :), y(:)
        real(dp) :: lowest, m, next
        integer :: step
        integer, allocatable :: edge(:)
        growth = 0; change = huge(1.0_dp)
        if (.not. allocated(space%wall_decay) .or. allocated(space%potential_dof)) return
        call family_lowest(space, equilibrium, gam, mu, delta, mode)
        if (mode%below < 0) return
        if (mode%below > 0) then
            if (mode%status == 1) return
            growth = sqrt(-mode%lambda)*(1 + merge(1e-6_dp, 1e-3_dp, mode%status == 0))
        end if
        mode%status = 1
        call flux_assemble(space, equilibrium, gam, mu, stiffness, mass, status)
        if (status%code /= FORTSPARSE_OK) return
        edge = space%radial_dof(space%nr, :)
        do step = 1, steps
            call wall_mode()
            if (status%code /= FORTSPARSE_OK) return
            ! Stable without a wall, or a wall that acts as an ideal one
            if (step == 1 .and. lowest >= 0) then
                mode%status = 0; change = 0
                if (mode%below == 0) mode%lambda = 0
                return
            end if
            ! The rate at which Q vanishes for this x and the currents
            ! y = C^H x/(D + rate) that minimise it there. It is a lower bound of the
            ! growth rate and rises from step to step (min-max principle). With y kept
            ! instead, a start next to the pole of an unstable plasma in an ideal wall
            ! returns the rate of that pole.
            mode%x = matmul(response, matmul(space%wall_coupling, y))
            m = real(dot_product(mode%x, csc_matvec(mass, mode%x)))
            next = stationary_rate()
            change = abs(next/max(growth, tiny(1.0_dp)) - 1)
            growth = next
            if (change < 1e-6_dp) exit
        end do
        if (step > steps) return
        mode%x = mode%x/sqrt(m)
        mode%lambda = -growth**2; mode%status = 0
    contains
        real(dp) function stationary_rate() result(high)
            ! Q(rate) - Q(growth) has no cancellation, and the eigenvector gives
            ! C^H x = (D + growth - lowest) y and with it Q(growth) < 0.
            real(dp) :: low, middle, start
            real(dp), allocatable :: decay(:), force(:)
            decay = space%wall_decay + growth
            force = ((decay - lowest)*abs(y))**2/decay
            start = lowest*sum((1 - lowest/decay)*abs(y)**2)
            low = growth; high = growth
            if (start < 0) high = sqrt(growth**2 - start/m)
            do while (high - low > 1e-14_dp*high)
                middle = (low + high)/2
                if (middle <= low .or. middle >= high) exit
                if (start + (middle**2 - growth**2)*m &
                    + (middle - growth)*sum(force/(decay + middle - growth)) < 0) then
                    low = middle
                else
                    high = middle
                end if
            end do
        end function stationary_rate

        subroutine wall_mode()
            ! Lowest eigenvalue and unit eigenvector y of the small matrix
            complex(dp), allocatable :: small(:, :), one(:, :), work(:)
            real(dp), allocatable :: values(:), rwork(:)
            integer :: n, j, info
            n = size(space%wall_decay)
            call edge_response(space, stiffness, mass, cmplx(growth**2, 0, dp), response, status)
            if (status%code /= FORTSPARSE_OK) return
            small = -matmul(conjg(transpose(space%wall_coupling)), &
                matmul(response(edge, :), space%wall_coupling))
            small = (small + conjg(transpose(small)))/2
            allocate(one(n, n), source=(0.0_dp, 0.0_dp))
            allocate(values(n), rwork(3*n), work(33*n))
            do j = 1, n
                small(j, j) = small(j, j) + space%wall_decay(j) + growth
                one(j, j) = 1
            end do
            call fortnum_zhegv(1, 'V', 'U', n, small, n, one, n, values, work, size(work), &
                rwork, info)
            if (info /= 0) status%code = FORTSPARSE_OK + 1
            lowest = values(1); y = small(:, 1)
        end subroutine wall_mode
    end subroutine wall_growth

    subroutine feedback_growth(space, equilibrium, gam, mu, delta, loop, gain, below, growth, &
            change)
        ! growth(k): rate of the fastest growing or slowest decaying mode, in v_A/L, with the
        ! voltage -gain(k) times the flux of its sensor in each driven coil. below: number of
        ! eigenvalues below -delta with all conductors made ideal, < 0 if not found. Only a
        ! plasma with below = 0 is treated, and otherwise nothing is computed. change: relative
        ! residual of growth, 1 if a rate did not converge. The rate is the root
        ! of growth = rightmost eigenvalue of (S3.49), whose dependence on growth by the
        ! inertia is weak away from the limit of the ideal wall.
        type(flux_space_t), intent(in) :: space
        class(flux_equilibrium_t), intent(in) :: equilibrium
        real(dp), intent(in) :: gam, mu, delta
        type(feedback_loop_t), intent(in) :: loop
        complex(dp), intent(in) :: gain(:)
        integer, intent(out) :: below
        complex(dp), intent(out) :: growth(size(gain))
        real(dp), intent(out) :: change(size(gain))
        integer, parameter :: steps = 40
        real(dp), parameter :: accuracy = 1e-8_dp
        type(csc_z_t) :: stiffness, mass
        type(fortsparse_status_t) :: status
        type(family_mode_t) :: mode
        complex(dp), allocatable :: response(:, :), static(:, :), basis(:, :), &
            coupling(:, :), decay(:, :), edge_flux(:, :), wall_flux(:, :)
        complex(dp) :: right, other
        real(dp) :: slowest, last, left_out, left
        integer, allocatable :: edge(:)
        integer :: k, n
        growth = 0; change = 1; below = -1
        if (.not. allocated(space%wall_decay) .or. allocated(space%potential_dof)) return
        if (size(loop%drive, 1) /= size(space%wall_decay)) return
        call family_lowest(space, equilibrium, gam, mu, delta, mode)
        below = mode%below
        if (below /= 0) return
        call flux_assemble(space, equilibrium, gam, mu, stiffness, mass, status)
        if (status%code /= FORTSPARSE_OK) return
        edge = space%radial_dof(space%nr, :)
        call edge_response(space, stiffness, mass, (0.0_dp, 0.0_dp), response, status)
        if (status%code /= FORTSPARSE_OK) return
        static = response(edge, :)
        call small_basis()
        slowest = minval(space%wall_decay)
        do k = 1, size(gain)
            left = 0
            call follow(next_to(static, gain(k)), growth(k), right, change(k))
            ! Another mode that is faster at its own rate. The conjugate partner of an
            ! axisymmetric mode is not.
            do while (change(k) < accuracy .and. &
                real(right - growth(k)) > accuracy*max(abs(growth(k)), slowest))
                call follow((right), other, right, last)
                if (.not. last < accuracy) then
                    change(k) = 1; exit
                end if
                if (.not. real(other - growth(k)) > accuracy*max(abs(other), slowest)) exit
                growth(k) = other; change(k) = last
            end do
            change(k) = max(change(k), left)
        end do
    contains
        subroutine small_basis()
            ! Eigenvectors (rate + D)^(-1) [C^H, drive] y of the few edge and coil unknowns y
            ! lie close to the span of these columns at a few rates > 0 across those of the
            ! decay. next_to measures what is left.
            integer, parameter :: per_decade = 3
            complex(dp), allocatable :: sources(:, :), candidate(:)
            real(dp) :: low, high, length
            integer :: j, l, found, shifts, pass
            n = size(space%wall_decay)
            low = log10(minval(space%wall_decay)) - 1; high = log10(maxval(space%wall_decay)) + 1
            shifts = ceiling(per_decade*(high - low)) + 1
            sources = reshape([conjg(transpose(space%wall_coupling)), loop%drive], &
                [n, size(edge) + size(loop%drive, 2)])
            allocate (basis(n, min(n, shifts*size(sources, 2))))
            found = 0
            do l = 0, shifts - 1
                do j = 1, size(sources, 2)
                    if (found == n) exit
                    candidate = sources(:, j) &
                        /(10**(low + l*(high - low)/(shifts - 1)) + space%wall_decay)
                    candidate = candidate/norm2(abs(candidate))
                    do pass = 1, 2
                        candidate = candidate - matmul(basis(:, :found), &
                            matmul(conjg(transpose(basis(:, :found))), candidate))
                    end do
                    length = norm2(abs(candidate))
                    if (length < 1e-9_dp) cycle
                    found = found + 1; basis(:, found) = candidate/length
                end do
            end do
            basis = basis(:, :found)
            coupling = matmul(space%wall_coupling, basis)
            decay = spread(space%wall_decay, 2, found)*basis
            edge_flux = loop%edge - matmul(loop%pickup, conjg(transpose(space%wall_coupling)))
            wall_flux = matmul(loop%pickup, decay)
        end subroutine small_basis

        subroutine follow(start, rate, right, error)
            ! Root of rate = eigenvalue next to it from start by secant steps, and the
            ! rightmost eigenvalue there
            complex(dp), intent(in) :: start
            complex(dp), intent(out) :: rate, right
            real(dp), intent(out) :: error
            complex(dp) :: old, now, next, f, f_old
            integer :: step
            error = 1; right = 0
            rate = start; now = start; old = 0; f_old = 0
            do step = 1, steps
                if (.not. ieee_is_finite(abs(now))) exit
                call edge_response(space, stiffness, mass, now**2, response, status)
                if (status%code /= FORTSPARSE_OK) exit
                f = next_to(response(edge, :), gain(k), now, right) - now
                rate = now + f
                error = abs(f)/max(abs(rate), slowest)
                if (error < accuracy) then
                    left = max(left, left_out)
                    return
                end if
                next = rate
                if (step > 1 .and. abs(f - f_old) > 0) next = now - f*(now - old)/(f - f_old)
                old = now; f_old = f; now = next
            end do
            error = 1
        end subroutine follow

        complex(dp) function next_to(compliance, k, point, right) result(rate)
            ! Eigenvalue of the closed loop next to point, or the rightmost one. compliance:
            ! edge displacement of unit forces on the edge
            complex(dp), intent(in) :: compliance(:, :), k
            complex(dp), intent(in), optional :: point
            complex(dp), intent(out), optional :: right
            complex(dp), allocatable :: a(:, :), full(:, :), moved(:, :), w(:), work(:), z(:, :)
            complex(dp) :: none(1, 1)
            real(dp), allocatable :: rwork(:)
            integer :: r, at, info
            r = size(basis, 2)
            moved = matmul(compliance, coupling)
            full = matmul(conjg(transpose(space%wall_coupling)), moved) - decay &
                - k*matmul(loop%drive, matmul(edge_flux, moved) + wall_flux)
            a = matmul(conjg(transpose(basis)), full)
            allocate (w(r), z(r, r), work(4*r), rwork(2*r))
            call fortnum_zgeev('N', 'V', r, a, r, w, none, 1, z, r, work, size(work), rwork, info)
            rate = ieee_value(1.0_dp, ieee_quiet_nan)
            if (present(right)) right = rate
            if (info /= 0) return
            at = maxloc(real(w), 1)
            if (present(right)) right = w(at)
            if (present(point)) at = minloc(abs(w - point), 1)
            rate = w(at)
            left_out = norm2(abs(matmul(full, z(:, at)) - rate*matmul(basis, z(:, at)))) &
                /(max(abs(rate), slowest)*norm2(abs(z(:, at))))
        end function next_to
    end subroutine feedback_growth

    subroutine edge_response(space, stiffness, mass, square, response, status)
        ! (K + square M)^(-1) for unit forces on the edge values of the radial unknown, the
        ! only ones on which currents outside the plasma act
        type(flux_space_t), intent(in) :: space
        type(csc_z_t), intent(in) :: stiffness, mass
        complex(dp), intent(in) :: square
        complex(dp), allocatable, intent(out) :: response(:, :)
        type(fortsparse_status_t), intent(out) :: status
        type(csc_z_t) :: shifted
        type(sparse_solver_t) :: factor
        complex(dp), allocatable :: unit(:, :)
        integer :: h
        allocate (unit(space%ndof, space%nh), source=(0.0_dp, 0.0_dp))
        allocate (response(space%ndof, space%nh))
        do h = 1, space%nh
            unit(space%radial_dof(space%nr, h), h) = 1
        end do
        shifted = stiffness
        shifted%val = stiffness%val + square*mass%val
        factor%backend_id = FORTSPARSE_BACKEND_NATIVE
        factor%options%symmetry = merge(FORTSPARSE_SYM_GENERAL, FORTSPARSE_SYM_HERMITIAN, &
            abs(aimag(square)) > 0)
        factor%refine = .true.
        call sparse_factor(factor, shifted, status)
        if (status%code /= FORTSPARSE_OK) return
        call sparse_solve_block(factor, unit, response, status)
        call sparse_destroy(factor)
    end subroutine edge_response
end module milca_resistive_wall
