!> The surface solver on a GPU against the CPU: transport matrix, its derivative in the electric rate
!> and solutions of the transposed equation.
!> Usage: test_dk_surface_gpu BITS [MEMORY], with the memory of the card for the matrices in GB, or
!> test_dk_surface_gpu absent: a build without GPU must refuse one, not solve on the CPU instead
program test_dk_surface_gpu
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_dk_collop, only: collop_species_t, collop_grid_t, collop_make_grid, COLLOP_FULL
    use milca_dk_surface, only: surface_transport, SURFACE_OK, SURFACE_NO_GPU
    use milca_dk_surface_gpu, only: surface_device_t
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), q = 1.15_dp, i_over_g = 0.02_dp, kappa = 0.13_dp, &
        rates(3) = [0.0_dp, 2.0e4_dp, 2.0e4_dp]
    ! The solver stops at a relative residual of 1e-10. The largest factor from there to an
    ! entry of d is the norm of the adjoint times the source over the entry, below 1e3 here.
    real(dp), parameter :: bound = 2.0e-8_dp
    type(collop_species_t) :: species(2)
    type(collop_grid_t) :: grid
    character(16) :: argument
    real(dp), allocatable :: b(:, :), h(:, :, :, :, :), adjoint(:, :, :, :, :), mean(:, :), &
        host(:, :, :, :), card(:, :, :, :), rate_host(:, :, :, :), rate_card(:, :, :, :), &
        weights(:, :, :)
    integer, parameter :: nt = 11, nz = 9, nl = 24
    type(surface_device_t) :: device
    integer :: st, i, j, k, its(2), nm
    integer(8) :: t0, t1, t2, hz
    logical :: good, absent
    call get_command_argument(1, argument)
    absent = argument == 'absent'
    device%bits = 32
    if (.not. absent) read (argument, *) device%bits
    if (command_argument_count() == 2) then
        call get_command_argument(2, argument)
        read (argument, *) device%memory
    end if
    species(1) = collop_species_t(n=8.0e19_dp, t=2.0e3_dp*1.602176634e-19_dp, m=9.1093837e-31_dp, z=-1.0_dp)
    species(2) = collop_species_t(n=8.0e19_dp, t=2.5e3_dp*1.602176634e-19_dp, m=3.3435838e-27_dp, z=1.0_dp)
    call collop_make_grid(5.0_dp, 3, 4, grid, st)
    allocate (b(nt, nz))
    do j = 1, nz
        do i = 1, nt
            associate (t => 2*pi*(i - 1)/nt, z => 2*pi*(j - 1)/nz)
                b(i, j) = 1 - 0.1_dp*cos(t) - 0.05_dp*cos(t - z) + 0.03_dp*cos(z) + 0.02_dp*sin(2*t - z)
            end associate
        end do
    end do
    nm = 2*(grid%n - 1)
    ! mean vanishes here, for no flux has a moment of a constant density
    allocate (h(nt*nz, nl, nm, 2, 3), adjoint(nt*nz, nl, nm, 2, 2), mean(nm, 2), host(2, 2, 3, 3), &
        card(2, 2, 3, 3), rate_host(2, 2, 3, 3), rate_card(2, 2, 3, 3), weights(3, 2, 2))
    weights(:, :, 1) = reshape([1.0_dp, 0.3_dp, 0.0_dp, -0.2_dp, 0.0_dp, 0.7_dp], [3, 2])
    weights(:, :, 2) = reshape([0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.4_dp, 0.0_dp], [3, 2])
    good = .true.
    do k = 1, 3
        ! At the lower collisionality of the first two the elimination stalls in single precision and is
        ! repeated in double precision, at the higher one it must serve on its own
        if (k == 3) species%t = species%t/5
        call system_clock(t0, hz)
        call surface_transport(b, 5, q, i_over_g, kappa, species, spread(spread(17.0_dp, 1, 2), 2, 2), &
            grid, COLLOP_FULL, nl, host, its(1), st, electric_rate=rates(k), d_drate=rate_host, &
            weights=weights, adjoint=adjoint(:, :, :, :, 1), adjoint_mean=mean)
        if (st /= SURFACE_OK) error stop 'CPU'
        call system_clock(t1)
        call surface_transport(b, 5, q, i_over_g, kappa, species, spread(spread(17.0_dp, 1, 2), 2, 2), &
            grid, COLLOP_FULL, nl, card, its(2), st, electric_rate=rates(k), d_drate=rate_card, &
            weights=weights, adjoint=adjoint(:, :, :, :, 2), adjoint_mean=mean, gpu=device)
        if (absent) then
            if (st /= SURFACE_NO_GPU) error stop 'solved without GPU'
            stop
        end if
        if (st /= SURFACE_OK) then
            print *, 'status', st
            error stop 'GPU'
        end if
        call system_clock(t2)
        print '(a, es9.1, a, 2i5, a, 2f8.2)', 'rate', rates(k), ', iterations CPU, GPU', its, ', s', &
            real([t1 - t0, t2 - t1], dp)/hz
        call compare('transport matrix', host, card)
        ! Without drift this derivative is singular in the limit of weak collisions
        if (k > 1) call compare('derivative in the rate', rate_host, rate_card)
        if (k == 3) good = good .and. 2*its(2) < 3*its(1)
        call compare_columns('transposed solution', adjoint(:, :, :, :, 1), adjoint(:, :, :, :, 2))
    end do
    if (.not. good) error stop 'difference'
contains
    subroutine compare(name, x, y)
        character(*), intent(in) :: name
        real(dp), intent(in) :: x(:, :, :, :), y(:, :, :, :)
        real(dp) :: worst
        integer :: a, c
        ! Relative to the row and column of the matrix, for some entries vanish by symmetry
        worst = 0
        do c = 1, 3
            do a = 1, 3
                worst = max(worst, maxval(abs(x(:, :, a, c) - y(:, :, a, c)))/maxval(abs(x(:, :, a, c))))
            end do
        end do
        print '(2x, a, es10.2)', name, worst
        good = good .and. worst < bound
    end subroutine compare

    subroutine compare_columns(name, x, y)
        character(*), intent(in) :: name
        real(dp), intent(in) :: x(:, :, :, :), y(:, :, :, :)
        real(dp) :: worst
        integer :: c
        worst = maxval([(norm2(x(:, :, :, c) - y(:, :, :, c))/norm2(x(:, :, :, c)), c=1, size(x, 4))])
        print '(2x, a, es10.2)', name, worst
        good = good .and. worst < bound
    end subroutine compare_columns
end program test_dk_surface_gpu
