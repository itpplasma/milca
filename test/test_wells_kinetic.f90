!> Bounce-averaged equation of milca_wells_kinetic.
!! Mode 'onu' (fast), a five-period surface with several wells per period:
!! without binormal drift the lines decouple and nu F approaches
!! <sum int H^2/(lambda I) dlambda> with H in closed form (the 1/nu limit)
!! to 1e-2 for 32 and 64 levels. With the E x B drift alone the flux stays
!! positive for nu = 1e-2 .. 1e-5.
!! Mode 'resonance' (slow), B = B0 (1 - 0.1 cos theta + 1e-3 cos(theta - 3 phi)),
!! near axisymmetry: the magnetic precession reverses at lambda_r, and as
!! nu -> 0 the flux reaches the superbanana plateau
!! F_res = iota^2 pi sum_k |d_k|^2/(|k| |dR/dlambda|) at lambda_r, d_k the
!! Fourier coefficients of the bounce radial drift in the toroidal position
!! of the wells. F = A + B sqrt(nu) from the two smallest nu gives A.
program test_wells_kinetic
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_boozer_file, only: boozer_surface_t
    use milca_wells_kinetic, only: level_rate, wells_grid_t, wells_grid_build, wells_bounce_solve, &
        wells_onu_reference
    implicit none
    real(dp), parameter :: b0 = 2, nu = 1e3_dp
    type(boozer_surface_t) :: surf
    type(wells_grid_t) :: grid
    real(dp) :: f, ref, dev(2)
    integer :: st, k, nl
    character(32) :: mode
    if (command_argument_count() > 0) then
        call get_command_argument(1, mode)
        if (trim(mode) == 'resonance') then
            level_rate = .true.
            call resonance(1e-3_dp, 1024, 256, [1e-6_dp, 3e-7_dp])
            print '(a)', 'All tests passed!'
            stop
        end if
    end if
    call surface(surf)
    do k = 1, 2
        nl = 32*k
        call wells_grid_build(surf, 0.0_dp, 8, nl, 48, grid, st)
        if (st /= 0) error stop 'grid'
        call wells_bounce_solve(grid, 0.0_dp, nu, .false., f, st)
        if (st /= 0) error stop 'solve'
        ref = wells_onu_reference(grid)
        dev(k) = abs(nu*f/ref - 1)
        print '(a, i4, i7, 2es15.7, es10.2)', '1/nu limit: levels, cells, nu F, reference', &
            nl, size(grid%cell), nu*f, ref, dev(k)
    end do
    if (maxval(dev) > 1e-2_dp) error stop 'FAIL 1/nu limit'
    ! With the E x B drift the advection is skew and chain ends absorb, so
    ! the flux is a sum of squares: positive at every nu.
    call wells_grid_build(surf, 0.0_dp, 64, 64, 48, grid, st)
    if (st /= 0) error stop 'grid'
    do k = 1, 4
        call wells_bounce_solve(grid, 1.0_dp, 10.0_dp**(-k - 1), .false., f, st)
        if (st /= 0) error stop 'solve'
        print '(a, 2es15.7)', 'E x B: nu, F', 10.0_dp**(-k - 1), f
        if (.not. f > 0) error stop 'FAIL: E x B flux not positive'
    end do
    print '(a)', 'All tests passed!'
contains
    subroutine resonance(delta, nl, na, nus)
        real(dp), intent(in) :: delta, nus(2)
        integer, intent(in) :: nl, na
        type(boozer_surface_t) :: s
        type(wells_grid_t) :: gr
        real(dp) :: f(2), r(nl), cnt(nl), t, slope, fres, plateau, wsum(2), fsum
        complex(dp) :: dk(-12:12, 2)
        integer :: st, k, j, jr, kk, side
        call tokamak(s, delta)
        call wells_grid_build(s, 0.0_dp, na, nl, 48, gr, st)
        if (st /= 0) error stop 'grid'
        r = 0; cnt = 0
        do k = 1, size(gr%cell)
            j = gr%cell(k)%level
            r(j) = r(j) + gr%cell(k)%b; cnt(j) = cnt(j) + 1
        end do
        where (cnt > 0) r = r/cnt
        jr = 0
        do j = 1, nl - 1
            if (r(j)*r(j + 1) <= 0 .and. cnt(j) > 0 .and. cnt(j + 1) > 0) jr = j
        end do
        if (jr == 0) error stop 'no reversal of the precession'
        t = r(jr)/(r(jr) - r(jr + 1))
        slope = (r(jr + 1) - r(jr))/gr%dlambda(jr)
        dk = 0; wsum = 0
        do k = 1, size(gr%cell)
            side = gr%cell(k)%level - jr + 1
            if (side < 1 .or. side > 2) cycle
            wsum(side) = wsum(side) + gr%weight(gr%cell(k)%line)
            do kk = -12, 12
                dk(kk, side) = dk(kk, side) + gr%weight(gr%cell(k)%line)*gr%cell(k)%d &
                    *exp(cmplx(0, -kk*gr%cell(k)%phi_c, dp))
            end do
        end do
        fsum = 0
        do kk = -12, 12
            if (kk == 0) cycle
            fsum = fsum + ((1 - t)*abs(dk(kk, 1)/wsum(1))**2 + t*abs(dk(kk, 2)/wsum(2))**2)/abs(kk)
        end do
        fres = s%iota**2*4*atan(1.0_dp)*fsum/abs(slope)
        do k = 1, 2
            call wells_bounce_solve(gr, 0.0_dp, nus(k), .true., f(k), st)
            if (st /= 0) error stop 'solve'
            print '(a, 2es14.6)', 'nu, F', nus(k), f(k)
        end do
        plateau = f(2) - (f(1) - f(2))/(sqrt(nus(1)) - sqrt(nus(2)))*sqrt(nus(2))
        print '(a, 3es14.6)', 'plateau, F_res, ratio - 1', plateau, fres, plateau/fres - 1
        if (abs(plateau/fres - 1) > 5e-2_dp) error stop 'FAIL: superbanana plateau'
    end subroutine resonance

    subroutine tokamak(surf, delta)
        type(boozer_surface_t), intent(out) :: surf
        real(dp), intent(in) :: delta
        integer, parameter :: k = 3
        surf%s = 0.5_dp; surf%iota = 1.3_dp + sqrt(2.0_dp)/20; surf%g_cov = 6; surf%i_cov = 0.1_dp
        surf%psi_prime = 0.25_dp; surf%nper = 1; surf%chart = 1
        surf%diota_ds = 0.3_dp; surf%g_cov_s = 0; surf%i_cov_s = 0
        surf%m = [0, 1, 1]; surf%n = [0, 0, 3]
        surf%bmn = b0*[1.0_dp, -0.1_dp, delta]
        allocate (surf%rmn(k), surf%zmn(k), surf%vmn(k), surf%rmn_s(k), surf%zmn_s(k), &
            surf%vmn_s(k), surf%bmn_s(k), surf%rma(k), surf%zma(k), surf%vma(k), &
            surf%bma(k), surf%rma_s(k), surf%zma_s(k), surf%vma_s(k), surf%bma_s(k))
        surf%rmn = 0; surf%zmn = 0; surf%vmn = 0; surf%rmn_s = 0; surf%zmn_s = 0
        surf%vmn_s = 0; surf%rma = 0; surf%zma = 0; surf%vma = 0
        surf%bma = 0; surf%rma_s = 0; surf%zma_s = 0; surf%vma_s = 0; surf%bma_s = 0
        surf%bmn_s = b0*[0.0_dp, -0.1_dp, 0.0_dp]
    end subroutine tokamak
    subroutine surface(surf)
        type(boozer_surface_t), intent(out) :: surf
        integer, parameter :: k = 4
        surf%s = 0.5_dp; surf%iota = 0.87_dp; surf%g_cov = 6; surf%i_cov = 0.1_dp
        surf%psi_prime = 0.25_dp; surf%nper = 5; surf%chart = 1
        surf%diota_ds = 0.05_dp; surf%g_cov_s = 0; surf%i_cov_s = 0
        surf%m = [0, 1, 0, 1]; surf%n = [0, 0, 5, 5]
        surf%bmn = b0*[1.0_dp, -0.05_dp, 0.06_dp, -0.03_dp]
        allocate (surf%rmn(k), surf%zmn(k), surf%vmn(k), surf%rmn_s(k), surf%zmn_s(k), &
            surf%vmn_s(k), surf%bmn_s(k), surf%rma(k), surf%zma(k), surf%vma(k), &
            surf%bma(k), surf%rma_s(k), surf%zma_s(k), surf%vma_s(k), surf%bma_s(k))
        surf%rmn = 0; surf%zmn = 0; surf%vmn = 0; surf%rmn_s = 0; surf%zmn_s = 0
        surf%vmn_s = 0; surf%bmn_s = 0; surf%rma = 0; surf%zma = 0; surf%vma = 0
        surf%bma = 0; surf%rma_s = 0; surf%zma_s = 0; surf%vma_s = 0; surf%bma_s = 0
        surf%bmn_s = b0*[0.0_dp, -0.05_dp, 0.06_dp, -0.03_dp]
    end subroutine surface
end program test_wells_kinetic
