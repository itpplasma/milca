module milca_resistive_wall
    ! Fastest growing mode of an ideal plasma inside a thin resistive wall
    ! (docs/stability-flux-coordinates.md, resistive wall). With the wall currents y
    ! of milca_vacuum_family the energy
    !   Q[x, y] = x^H K x - 2 Re y^H C^H x + y^H (D + gamma) y + gamma^2 x^H M x
    ! is stationary, K the stiffness with the wall made ideal, C the coupling of the
    ! wall currents to the edge and D their decay rates. Above the growth rate with
    ! the ideal wall x follows from y, and gamma is a root of the lowest eigenvalue
    ! of the small matrix gamma + D - C^H (K + gamma^2 M)^(-1) C.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortsparse, only: csc_z_t, csc_matvec, sparse_solver_t, sparse_factor, &
        sparse_solve_block, sparse_destroy, fortsparse_status_t, FORTSPARSE_OK, &
        FORTSPARSE_BACKEND_NATIVE, FORTSPARSE_SYM_HERMITIAN
    use fortnum_lapack_syev, only: fortnum_zhegv
    use milca_ideal_flux, only: flux_space_t, flux_assemble, flux_equilibrium_t
    use milca_ideal_families, only: family_mode_t, family_lowest
    implicit none
    private
    public :: wall_growth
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
        type(csc_z_t) :: stiffness, mass, shifted
        type(fortsparse_status_t) :: status
        type(sparse_solver_t) :: factor
        complex(dp), allocatable :: unit(:, :), response(:, :), y(:)
        real(dp) :: lowest, m, next
        integer :: step, h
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
        ! The wall currents act on the edge values of the radial unknown only.
        edge = space%radial_dof(space%nr, :)
        allocate(unit(space%ndof, space%nh), source=(0.0_dp, 0.0_dp))
        allocate(response(space%ndof, space%nh))
        do h = 1, space%nh
            unit(edge(h), h) = 1
        end do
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
            ! Lowest eigenvalue and unit eigenvector y of the small matrix, and the
            ! response (K + growth^2 M)^(-1) to unit forces on the edge.
            complex(dp), allocatable :: small(:, :), one(:, :), work(:)
            real(dp), allocatable :: values(:), rwork(:)
            integer :: n, j, info
            n = size(space%wall_decay)
            shifted = stiffness
            shifted%val = stiffness%val + growth**2*mass%val
            call sparse_destroy(factor)
            factor%backend_id = FORTSPARSE_BACKEND_NATIVE
            factor%options%symmetry = FORTSPARSE_SYM_HERMITIAN
            factor%refine = .true.
            call sparse_factor(factor, shifted, status)
            if (status%code /= FORTSPARSE_OK) return
            call sparse_solve_block(factor, unit, response, status)
            call sparse_destroy(factor)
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
end module milca_resistive_wall
