!> Wells of thin trapped orbits on 3D Boozer surfaces (milca_orbit_wells):
!! - axisymmetric B = B0 (1 - eps cos theta): one well per period, zero
!!   bounce-averaged radial drift, and the deeply trapped limit
!!   v tau = 2 pi ((G + iota I)/(iota B_min)) sqrt(2/(eta B0 eps));
!! - quasi-helical B = B0 (1 - eps cos(theta - N phi)): zero radial drift;
!! - generic 3D B: the bounce-averaged radial drift equals the derivative of
!!   the second invariant across field lines,
!!   <s_dot> tau = (1/(Z e psi')) dJ/dalpha, B = psi' grad s x grad alpha,
!!   alpha = theta - iota phi_B (Northrop), i.e. drift_hat =
!!   -(2 q/psi') d action_hat/d phi0 on phi_B = phi0 + q theta, and the
!!   bounce-averaged binormal drift with its secular shear part equals
!!   <alpha_dot> tau = -(1/(Z e psi')) dJ/ds at fixed alpha = -iota phi0,
!!   i.e. binormal_hat = -(2/psi') d action_hat/ds.
program test_orbit_wells
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_boozer_file, only: boozer_surface_t
    use milca_orbit_wells
    implicit none
    real(dp), parameter :: pi = 4*atan(1.0_dp)
    real(dp), parameter :: b0 = 2.0_dp, g0 = 6.0_dp, i0 = 0.1_dp, iota0 = 0.37_dp, &
        psip = 0.25_dp
    integer :: failures = 0

    call axisymmetric()
    call far_turn()
    call quasi_helical()
    call invariant_identity()
    call binormal_identity()
    call sampled_line()
    call coverage()
    if (failures > 0) error stop 'FAIL'
    print '(a)', 'All tests passed!'
contains

    subroutine axisymmetric()
        type(boozer_surface_t) :: surf
        type(well_t), allocatable :: wells(:)
        real(dp) :: eps, eta, expect
        integer :: k
        eps = 0.1_dp
        call surface(surf, [0, 1], [0, 0], [b0, -b0*eps])
        ! Deeply trapped: eta B_min = 1 + 1e-6 below the bottom.
        eta = (1 - 1e-6_dp)/(b0*(1 - eps))
        call orbit_wells_find(surf, 0.3_dp, eta, -pi, 3*pi, 256, wells)
        call check(size(wells) == 2, 'wells about theta = 0 and 2 pi')
        if (size(wells) < 1) return
        call orbit_well_integrals(surf, 0.3_dp, eta, 64, wells(1))
        expect = 2*pi*(g0 + iota0*i0)/(iota0*b0*(1 - eps))*sqrt(2/(eta*b0*eps))
        print '(a,2es16.8)', 'axisymmetric deeply trapped v tau, limit', wells(1)%tau_hat, expect
        call check(abs(wells(1)%tau_hat/expect - 1) < 1e-4_dp, 'deeply trapped bounce time')
        eta = 0.9_dp/(b0*(1 - eps)) + 0.08_dp/b0
        call orbit_wells_find(surf, 0.3_dp, eta, -pi, 3*pi, 256, wells)
        do k = 1, size(wells)
            call orbit_well_integrals(surf, 0.3_dp, eta, 64, wells(k))
            print '(a,es12.4)', 'axisymmetric radial drift', wells(k)%drift_hat
            call check(abs(wells(k)%drift_hat) < 1e-10_dp*wells(k)%tau_hat/psip, &
                'axisymmetric radial drift vanishes')
        end do
    end subroutine axisymmetric

    !> The wells of an axisymmetric field are the same on every turn, also where the
    !> outermost of many points lie closer to the turning point than rounding.
    subroutine far_turn()
        type(boozer_surface_t) :: surf
        type(well_t), allocatable :: near(:), far(:)
        real(dp) :: eta, worst
        integer :: k
        call surface(surf, [0, 1], [0, 0], [b0, -0.1_dp*b0])
        worst = 0
        do k = 1, 40
            eta = 1/(b0*(0.9_dp + 0.2_dp*(k - 0.5_dp)/40))
            call orbit_wells_find(surf, 0.0_dp, eta, -pi, pi, 256, near)
            call orbit_wells_find(surf, 0.0_dp, eta, 299*pi, 301*pi, 256, far)
            if (size(near) /= 1 .or. size(far) /= 1) then
                call check(.false., 'one well per turn')
                return
            end if
            call orbit_well_integrals(surf, 0.0_dp, eta, 64, near(1))
            call orbit_well_integrals(surf, 0.0_dp, eta, 8192, far(1))
            worst = max(worst, abs(far(1)%tau_hat/near(1)%tau_hat - 1))
            call check(far(1)%tau_hat > 0, 'finite bounce time on a far turn')
        end do
        print '(a,es12.4)', 'bounce time on turn 150 against turn 0', worst
        ! Rounding of theta moves 1 - eta B by 1e-13, whose root is 3e-7.
        call check(worst < 1e-5_dp, 'bounce time on a far turn')
    end subroutine far_turn

    !> Turning points and integrals of a sampled line against the harmonics themselves, with short
    !> waves of 2 %: 16 steps per shortest wave leave 1e-9 of their amplitude
    subroutine sampled_line()
        type(boozer_surface_t) :: surf
        type(orbit_line_t) :: line
        type(well_t), allocatable :: wells(:)
        type(well_t) :: exact
        real(dp) :: eta, worst(5)
        integer :: k, j
        call surface(surf, [0, 1, 2, 1, 3], [0, 0, 1, 50, 10], b0*[1.0_dp, -0.1_dp, 0.02_dp, 0.02_dp, 0.01_dp])
        surf%bmn_s = [0.1_dp, -0.3_dp, 0.05_dp, 0.06_dp, 0.02_dp]
        call orbit_line(surf, 0.3_dp, 0.0_dp, 20*pi, 1, line)
        worst = 0; j = 0
        eta = 1/(1.03_dp*b0)
        call orbit_wells_find(line, eta, wells)
        do k = 1, size(wells)
            exact = wells(k)
            call orbit_well_integrals(surf, line, eta, 200, wells(k))
            call orbit_well_integrals(surf, 0.3_dp, eta, 200, exact)
            worst = max(worst, abs([wells(k)%tau_hat - exact%tau_hat, wells(k)%action_hat - exact%action_hat, &
                wells(k)%drift_hat - exact%drift_hat, wells(k)%binormal_hat - exact%binormal_hat, 0.0_dp] &
                /[exact%tau_hat, exact%action_hat, exact%tau_hat, exact%tau_hat, 1.0_dp]))
            j = j + 1
        end do
        print '(a, i0, a, 4es10.2)', 'sampled line, ', j, ' wells, deviations', worst(:4)
        call check(j > 20 .and. maxval(worst) < 1.0e-6_dp, 'sampled line')
        ! Extrema on steps of the line, whose points then are fewer
        call surface(surf, [0, 1], [0, 0], [b0, -0.1_dp*b0])
        do k = 1, 64
            call orbit_line(surf, 0.0_dp, -pi, (2*k + 1)*pi, 128, line)
            call check(lbound(line%th, 1) == 0 .and. ubound(line%th, 1) == ubound(line%at, 1) .and. &
                line%th(0) == -pi .and. all(line%th(1:) > line%th(:ubound(line%th, 1) - 1)), 'points of a line')
            call orbit_wells_find(line, 1/(1.02_dp*b0), wells)
            call check(size(wells) == k + 1, 'one well per turn of a line')
        end do
    end subroutine sampled_line

    !> iota = 3/7 + 1e-4: 3 poloidal turns shift the line by 7e-4 of a turn and the seven passes are
    !> 1/7 apart, which takes 612 turns. The golden ratio keeps q |q iota - p| above 1/sqrt(5)
    subroutine coverage()
        call check(abs(orbit_line_turns(3/7.0_dp + 1.0e-4_dp)/(3/49.0_dp*1.0e4_dp) - 1) < 1.0e-9_dp, &
            'turns next to a rational')
        call check(orbit_line_turns((sqrt(5.0_dp) - 1)/2) < 30*sqrt(5.0_dp), 'turns of the golden ratio')
    end subroutine coverage

    subroutine quasi_helical()
        type(boozer_surface_t) :: surf
        type(well_t), allocatable :: wells(:)
        real(dp) :: eta
        integer :: k
        call surface(surf, [0, 1], [0, 4], [b0, -0.08_dp*b0])
        eta = 1/(b0*1.02_dp)
        call orbit_wells_find(surf, 0.7_dp, eta, 0.0_dp, 4*pi, 256, wells)
        call check(size(wells) >= 1, 'quasi-helical wells')
        do k = 1, size(wells)
            call orbit_well_integrals(surf, 0.7_dp, eta, 64, wells(k))
            print '(a,es12.4)', 'quasi-helical radial drift', wells(k)%drift_hat
            call check(abs(wells(k)%drift_hat) < 1e-10_dp*wells(k)%tau_hat/psip, &
                'quasi-helical radial drift vanishes')
        end do
    end subroutine quasi_helical

    subroutine invariant_identity()
        type(boozer_surface_t) :: surf
        type(well_t), allocatable :: w0(:), wp(:), wm(:)
        type(well_t) :: a, b
        real(dp) :: eta, phi0, d, didphi, rel
        integer :: k, nchecked
        ! Tokamak ripple plus a helical and a mirror term: several wells per
        ! poloidal turn, none symmetric.
        call surface(surf, [0, 1, 1, 0, 2], [0, 0, 5, 5, 5], &
            b0*[1.0_dp, -0.1_dp, 0.03_dp, 0.02_dp, 0.01_dp])
        eta = 1/(b0*1.05_dp)
        phi0 = 0.4_dp
        d = 1e-4_dp
        call orbit_wells_find(surf, phi0, eta, 0.0_dp, 8*pi, 512, w0)
        call orbit_wells_find(surf, phi0 + d, eta, 0.0_dp, 8*pi, 512, wp)
        call orbit_wells_find(surf, phi0 - d, eta, 0.0_dp, 8*pi, 512, wm)
        call check(size(w0) >= 3, 'several wells on the generic line')
        nchecked = 0
        do k = 1, size(w0)
            call orbit_well_integrals(surf, phi0, eta, 512, w0(k))
            if (.not. (match(w0(k), wp, a) .and. match(w0(k), wm, b))) cycle
            call orbit_well_integrals(surf, phi0 + d, eta, 512, a)
            call orbit_well_integrals(surf, phi0 - d, eta, 512, b)
            didphi = (a%action_hat - b%action_hat)/(2*d)
            rel = abs(w0(k)%drift_hat + 2/(iota0*psip)*didphi) &
                /max(abs(w0(k)%drift_hat), 1e-30_dp)
            print '(a,3es14.6)', 'drift_hat, -(2 q/psi'') dJ/dphi0, rel', w0(k)%drift_hat, &
                -2/(iota0*psip)*didphi, rel
            call check(rel < 1e-5_dp, 'bounce-averaged radial drift equals dJ/dalpha')
            nchecked = nchecked + 1
        end do
        call check(nchecked >= 3, 'identity checked on several wells')
    end subroutine invariant_identity

    subroutine binormal_identity()
        type(boozer_surface_t) :: s0, sp, sm
        type(well_t), allocatable :: w0(:), wp(:), wm(:)
        type(well_t) :: a, b
        real(dp) :: eta, alpha, ds, dids, rel
        integer, parameter :: m(5) = [0, 1, 1, 0, 2], n(5) = [0, 0, 5, 5, 5]
        real(dp), parameter :: bm(5) = [1.0_dp, -0.1_dp, 0.03_dp, 0.02_dp, 0.01_dp], &
            bm_s(5) = [0.05_dp, -0.2_dp, 0.04_dp, -0.03_dp, 0.02_dp]
        integer :: k, nchecked
        ds = 1e-5_dp
        call shifted(s0, 0.0_dp, m, n, bm, bm_s)
        call shifted(sp, ds, m, n, bm, bm_s)
        call shifted(sm, -ds, m, n, bm, bm_s)
        eta = 1/(b0*1.05_dp)
        alpha = -0.4_dp*iota0
        call orbit_wells_find(s0, -alpha/s0%iota, eta, 0.0_dp, 8*pi, 512, w0)
        call orbit_wells_find(sp, -alpha/sp%iota, eta, 0.0_dp, 8*pi, 512, wp)
        call orbit_wells_find(sm, -alpha/sm%iota, eta, 0.0_dp, 8*pi, 512, wm)
        nchecked = 0
        do k = 1, size(w0)
            call orbit_well_integrals(s0, -alpha/s0%iota, eta, 512, w0(k))
            if (.not. (match(w0(k), wp, a) .and. match(w0(k), wm, b))) cycle
            call orbit_well_integrals(sp, -alpha/sp%iota, eta, 512, a)
            call orbit_well_integrals(sm, -alpha/sm%iota, eta, 512, b)
            dids = (a%action_hat - b%action_hat)/(2*ds)
            rel = abs(w0(k)%binormal_hat + 2/psip*dids)/max(abs(w0(k)%binormal_hat), 1e-30_dp)
            print '(a,3es14.6)', 'binormal_hat, -(2/psi'') dJ/ds, rel', w0(k)%binormal_hat, &
                -2/psip*dids, rel
            call check(rel < 1e-5_dp, 'bounce-averaged binormal drift equals -dJ/ds')
            nchecked = nchecked + 1
        end do
        call check(nchecked >= 3, 'binormal identity checked on several wells')
    end subroutine binormal_identity

    !> The surface at s + d with B, G, I and iota linear in s.
    subroutine shifted(surf, d, m, n, bm, bm_s)
        type(boozer_surface_t), intent(out) :: surf
        real(dp), intent(in) :: d, bm(:), bm_s(:)
        integer, intent(in) :: m(:), n(:)
        call surface(surf, m, n, b0*(bm + d*bm_s))
        surf%bmn_s = b0*bm_s
        surf%iota = iota0 + 0.3_dp*d; surf%diota_ds = 0.3_dp
        surf%g_cov = g0 - 0.02_dp*d; surf%g_cov_s = -0.02_dp
        surf%i_cov = i0 + 0.15_dp*d; surf%i_cov_s = 0.15_dp
    end subroutine shifted

    !> The well of ws whose turning points lie within 0.01 of w's.
    logical function match(w, ws, found)
        type(well_t), intent(in) :: w, ws(:)
        type(well_t), intent(out) :: found
        integer :: k
        match = .false.
        do k = 1, size(ws)
            if (abs(ws(k)%theta_a - w%theta_a) < 1e-2_dp .and. &
                abs(ws(k)%theta_b - w%theta_b) < 1e-2_dp) then
                found = ws(k); match = .true.; return
            end if
        end do
    end function match

    !> A surface whose |B| has the cosine harmonics bmn of (m, n) and the flux
    !> functions above; geometry is not needed for the wells.
    subroutine surface(surf, m, n, bmn)
        type(boozer_surface_t), intent(out) :: surf
        integer, intent(in) :: m(:), n(:)
        real(dp), intent(in) :: bmn(:)
        integer :: k
        k = size(m)
        surf%s = 0.5_dp; surf%iota = iota0; surf%g_cov = g0; surf%i_cov = i0
        surf%psi_prime = psip; surf%nper = 1; surf%chart = 1
        surf%m = m; surf%n = n; surf%bmn = bmn
        allocate (surf%rmn(k), surf%zmn(k), surf%vmn(k), surf%rmn_s(k), surf%zmn_s(k), &
            surf%vmn_s(k), surf%bmn_s(k), surf%rma(k), surf%zma(k), surf%vma(k), &
            surf%bma(k), surf%rma_s(k), surf%zma_s(k), surf%vma_s(k), surf%bma_s(k))
        surf%rmn = 0; surf%zmn = 0; surf%vmn = 0; surf%rmn_s = 0; surf%zmn_s = 0
        surf%vmn_s = 0; surf%bmn_s = 0; surf%rma = 0; surf%zma = 0; surf%vma = 0
        surf%bma = 0; surf%rma_s = 0; surf%zma_s = 0; surf%vma_s = 0; surf%bma_s = 0
    end subroutine surface

    subroutine check(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (.not. ok) then
            print '(2a)', 'FAIL: ', what
            failures = failures + 1
        end if
    end subroutine check
end program test_orbit_wells
