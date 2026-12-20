!> Bounce-averaged equation of milca_wells_kinetic on an analytic Boozer
!! surface with five periods and several wells per period:
!! - without binormal drift the lines decouple and nu F approaches
!!   <sum int H^2/(lambda I) dlambda> with H in closed form (the 1/nu limit)
!!   as the level spacing shrinks.
program test_wells_kinetic
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_boozer_file, only: boozer_surface_t
    use milca_wells_kinetic, only: end_sink, level_rate, wells_grid_t, wells_grid_build, wells_bounce_solve, &
        wells_onu_reference
    implicit none
    real(dp), parameter :: b0 = 2, nu = 1e3_dp
    type(boozer_surface_t) :: surf
    type(wells_grid_t) :: grid
    real(dp) :: f, ref, dev(2)
    integer :: st, k, nl
    if (command_argument_count() > 0) then
        level_rate = .true.
        call resonance(1e-3_dp, 1024, 256, 0.0_dp, [1e-5_dp, 3e-6_dp, 1e-6_dp, 3e-7_dp])



        stop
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
    if (dev(2) > 3e-2_dp .or. dev(2) > 0.6_dp*dev(1)) error stop 'FAIL 1/nu limit'
    print '(a)', 'All tests passed!'
contains
    subroutine resonance(delta, nl, na, e, nus)
        real(dp), intent(in) :: delta, e, nus(:)
        integer, intent(in) :: nl, na
        type(boozer_surface_t) :: s
        type(wells_grid_t) :: gr
        real(dp) :: f, r(nl), d2(nl), cnt(nl), t
        real(dp), allocatable :: gdbg(:)
        integer :: st, k, j
        call tokamak(s, delta)
        call wells_grid_build(s, 0.0_dp, na, nl, 48, gr, st)
        r = 0; d2 = 0; cnt = 0
        do k = 1, size(gr%cell)
            j = gr%cell(k)%level
            r(j) = r(j) + e*gr%cell(k)%tau + gr%cell(k)%b
            d2(j) = d2(j) + gr%cell(k)%d**2; cnt(j) = cnt(j) + 1
        end do
        where (cnt > 0) r = r/cnt; where (cnt > 0) d2 = d2/cnt
        do j = 1, nl - 1
            if (r(j)*r(j + 1) <= 0 .and. cnt(j) > 0 .and. cnt(j + 1) > 0) then
                t = r(j)/(r(j) - r(j + 1))
                block
                    complex(dp) :: dk(-12:12, 2)
                    real(dp) :: wsum(2), fsum
                    integer :: q4, kk, side
                    dk = 0; wsum = 0
                    do q4 = 1, size(gr%cell)
                        side = gr%cell(q4)%level - j + 1
                        if (side < 1 .or. side > 2) cycle
                        wsum(side) = wsum(side) + gr%weight(gr%cell(q4)%line)
                        do kk = -12, 12
                            dk(kk, side) = dk(kk, side) + gr%weight(gr%cell(q4)%line)*gr%cell(q4)%d &
                                *exp(cmplx(0, -kk*gr%cell(q4)%phi_c, dp))
                        end do
                    end do
                    fsum = 0
                    do kk = -12, 12
                        if (kk == 0) cycle
                        fsum = fsum + ((1 - t)*abs(dk(kk, 1)/wsum(1))**2 + t*abs(dk(kk, 2)/wsum(2))**2)/abs(kk)
                    end do
                    print '(a, es14.6)', 'F_res from the Fourier content of d', s%iota**2*4*atan(1.0_dp)*fsum &
                        /abs((r(j + 1) - r(j))/gr%dlambda(j))
                end block
                print '(a, 4es14.6)', 'lambda_r, dR/dlambda, <d^2>, F_res', &
                    gr%lambda(j) + t*gr%dlambda(j), (r(j + 1) - r(j))/gr%dlambda(j), &
                    (1 - t)*d2(j) + t*d2(j + 1), s%iota**2*4*atan(1.0_dp)* &
                    ((1 - t)*d2(j) + t*d2(j + 1))/(3*abs((r(j + 1) - r(j))/gr%dlambda(j)))
            end if
        end do
        block
            integer, allocatable :: indeg(:)
            allocate (indeg(size(gr%cell))); indeg = 0
            do k = 1, size(gr%cell)
                if (gr%cell(k)%next_p > 0) indeg(gr%cell(k)%next_p) = indeg(gr%cell(k)%next_p) + 1
            end do
            block
                integer :: a1, a2, shown
                shown = 0
                do a1 = 1, size(gr%cell)
                    if (shown >= 3) exit
                    do a2 = a1 + 1, size(gr%cell)
                        if (gr%cell(a1)%next_p > 0 .and. gr%cell(a1)%next_p == gr%cell(a2)%next_p) then
                            shown = shown + 1
                            print '(a, 3(2i5, 3f10.5))', 'DUP', gr%cell(a1)%line, gr%cell(a1)%level, &
                                gr%cell(a1)%phi_c, gr%cell(a1)%theta_a, gr%cell(a1)%theta_b, &
                                gr%cell(a2)%line, gr%cell(a2)%level, gr%cell(a2)%phi_c, gr%cell(a2)%theta_a, &
                                gr%cell(a2)%theta_b, gr%cell(gr%cell(a1)%next_p)%line, &
                                gr%cell(gr%cell(a1)%next_p)%level, gr%cell(gr%cell(a1)%next_p)%phi_c, &
                                gr%cell(gr%cell(a1)%next_p)%theta_a, gr%cell(gr%cell(a1)%next_p)%theta_b
                            exit
                        end if
                    end do
                end do
                print *, 'n_alpha', gr%n_alpha
            end block
            block
                integer :: hist(nl), q3
                hist = 0
                do q3 = 1, size(gr%cell)
                    if (gr%cell(q3)%next_p == 0) hist(gr%cell(q3)%level) = hist(gr%cell(q3)%level) + 1
                end do
                print '(a, 32i4)', 'ends by level (first 32)', hist(1:min(32, nl))
                do q3 = 1, size(gr%cell)
                    if (gr%cell(q3)%level == 50 .and. gr%cell(q3)%next_p == 0) print '(a, i5, 4f10.4)', &
                        'END line, alpha, phi_c, theta_a, theta_b', gr%cell(q3)%line, gr%alpha(gr%cell(q3)%line), &
                        gr%cell(q3)%phi_c, gr%cell(q3)%theta_a, gr%cell(q3)%theta_b
                end do
                print '(a, 32i4)', 'ends by level (last 32) ', hist(max(1, nl - 31):nl)
            end block
            print '(a, 6i8)', 'chain in-degree 0,1,2+, no successor, no predecessor link, cells', &
                count(indeg == 0), count(indeg == 1), count(indeg >= 2), &
                count(gr%cell%next_p == 0), count(gr%cell%next_m == 0), size(gr%cell)
        end block
        do k = 1, size(nus)
            call wells_bounce_solve(gr, e, nus(k), .true., f, st)
            print '(a, 2es14.6, i3)', 'nu, F magnetic', nus(k), f, st
            call wells_bounce_solve(gr, 100.0_dp, nus(k), .false., f, st)
            print '(a, 2es14.6, i3)', 'nu, F ExB only', nus(k), f, st
        end do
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
