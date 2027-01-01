program test_ideal_families
    ! Mode families of the 3D ideal spectrum and the VMEC chart
    ! (docs/stability-flux-coordinates.md, stage S3).
    !   count      1 + floor(nfp/2) families (Schwab 1993, Sec. III; Fu et
    !              al. 2000, Sec. II; Redi et al. 2000, p. 2510)
    !   harmonics  the resonant windows of one family, and their acceptance
    !              by flux_space_init with nfp field periods
    !   cylinder   a straight cylinder read as an nfp-period chart: the lowest
    !              eigenvalue and inertia of each family are those of its
    !              uncoupled single harmonics, and the mode identification
    !              finds the dominant harmonic and its analytic resonance
    !   vmec_chart a synthetic wout file of an analytic 3D chart: the VMEC
    !              adapter reproduces the chart, flux, transform and pressure
    !   sfl_chart  Boozer and Hamada charts: Mercier terms of the wout chart
    !              unchanged, and on a cylinder in a slid toroidal angle the
    !              Boozer covariant B_theta, B_zeta and the Hamada sqrt(g)
    !              constant on surfaces
    !   chart_invariance  the lowest eigenvalue of one family in the source,
    !              PEST, Boozer and Hamada charts of the slid cylinder
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use netcdf, only: nf90_create, nf90_def_dim, nf90_def_var, nf90_enddef, &
        nf90_put_var, nf90_close, NF90_CLOBBER, NF90_DOUBLE, NF90_INT, NF90_NOERR
    use milca_ideal_flux, only: flux_space_t, flux_space_init, flux_point_t
    use milca_ideal_families, only: family_count, family_harmonics, family_table, &
        family_mode_t, family_lowest, family_near, family_identify
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_ideal_flux_leaves, only: flux_jets_array
    use ideal_flux_charts, only: cylinder_t, twisted_t, slid_t
    use milca_flux_sfl, only: sfl_flux_t, sfl_flux_init, SFL_BOOZER, SFL_HAMADA, &
        SFL_PEST
    use milca_ideal_flux_leaves, only: flux_covariant
    use milca_ideal_mercier, only: mercier_t, flux_mercier
    use milca_ideal_cylinder, only: cylinder_space_t, cylinder_space_init, &
        cylinder_assemble
    use milca_ideal_flux, only: flux_assemble
    use fortsparse, only: csc_z_t, csc_matvec, fortsparse_status_t, FORTSPARSE_OK
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4e-7_dp*pi
    ! Analytic chart of vmec_chart.
    real(dp), parameter :: r0 = 3, a = 1, d = 0.15_dp, k = 0.2_dp, &
        iota0 = 0.4_dp, iota2 = 0.3_dp, p0 = 2e4_dp, phi_e = 1.3_dp
    character(32) :: mode
    mode = 'all'
    if (command_argument_count() > 0) call get_command_argument(1, mode)
    if (mode == 'all' .or. mode == 'count') call family_counts()
    if (mode == 'all' .or. mode == 'harmonics') call harmonics()
    if (mode == 'all' .or. mode == 'cylinder') call cylinder()
    if (mode == 'all' .or. mode == 'slow_modes') call slow_modes()
    if (mode == 'all' .or. mode == 'vmec_chart') call vmec_chart()
    if (mode == 'all' .or. mode == 'twisted') call twisted()
    if (mode == 'all' .or. mode == 'hard_core') call hard_core()
    if (mode == 'all' .or. mode == 'gamma_bound') call gamma_bound()
    if (mode == 'all' .or. mode == 'sfl_chart') call sfl_chart()
    if (mode == 'all' .or. mode == 'chart_invariance') call chart_invariance()
    print '(a)', 'PASS ideal families ('//trim(mode)//')'
contains
    subroutine family_counts()
        ! N_P = 2: odd and even n (Patil et al. 2026); 3: two families (Redi
        ! et al. 2000); 4 and 5: three (Schwab 1993); 10 (LHD): six.
        integer, parameter :: nfps(6) = [1, 2, 3, 4, 5, 10], expected(6) = [1, 2, 2, &
            3, 3, 6]
        integer :: k
        do k = 1, size(nfps)
            if (family_count(nfps(k)) /= expected(k)) error stop 'family count'
        end do
        print '(a)', 'count: 1, 2, 2, 3, 3, 6 families for nfp = 1, 2, 3, 4, 5, 10'
    end subroutine family_counts

    subroutine harmonics()
        ! nfp = 10, n0 = 2, |k| <= 1, iota in [0.4, 1.2], two extra m on each
        ! side: n = -8 resonant for m in [6.67, 20], n = 2 for [-5, -1.67],
        ! n = 12 for [-30, -10].
        integer, allocatable :: m(:), n(:)
        type(flux_space_t) :: space
        real(dp), allocatable :: edges(:)
        integer :: ok, j
        call family_harmonics(10, 2, 1, 0.4_dp, 1.2_dp, 2, 40, m, n, ok)
        if (ok /= 0) error stop 'harmonics'
        if (size(m) /= 19 + 9 + 25) error stop 'harmonic count'
        if (any(n(1:19) /= -8) .or. m(1) /= 4 .or. m(19) /= 22) error stop 'n = -8'
        if (any(n(20:28) /= 2) .or. m(20) /= -7 .or. m(28) /= 1) error stop 'n = 2'
        if (any(n(29:) /= 12) .or. m(29) /= -32 .or. m(53) /= -8) error stop 'n = 12'
        edges = [(real(j, dp)/4, j = 0, 4)]
        call flux_space_init(space, edges, 2, m, n, 10, 8, 8, ok)
        if (ok /= 0) error stop 'one family rejected'
        ! Clipping and invalid transform ranges.
        call family_harmonics(10, 2, 1, 0.4_dp, 1.2_dp, 2, 10, m, n, ok)
        if (ok /= 0 .or. maxval(abs(m)) > 10) error stop 'clipping'
        call family_harmonics(10, 2, 1, -0.4_dp, 1.2_dp, 2, 10, m, n, ok)
        if (ok == 0) error stop 'transform range through zero accepted'
        ! Table of a search: resonant and shifted windows, each harmonic once
        call family_table(10, 2, 1, 0.4_dp, 1.2_dp, 2, 40, 2, m, n, ok)
        if (ok /= 0) error stop 'table'
        if (count(n == -8 .and. m >= 4 .and. m <= 22) /= 19) error stop 'resonant sideband -8'
        if (count(n == 12 .and. m >= -32 .and. m <= -8) /= 25) error stop 'resonant sideband 12'
        if (count(n == 12 .and. m >= -5 .and. m <= 3) /= 9) error stop 'shifted sideband 12'
        if (any([(count(m == m(j) .and. n == n(j)) /= 1, j=1, size(m))])) error stop 'repeated harmonic'
        print '(a)', 'harmonics: windows of family 2 of nfp = 10, accepted as one family'
    end subroutine harmonics

    subroutine cylinder()
        ! Cylinder a = 2, R0 = 2.5 with iota = R0/sqrt(1/4 + r^2) in [1.21, 5]
        ! read as a 3-period chart: harmonics do not couple, so each family's
        ! lowest eigenvalue is the minimum and its inertia the sum over its
        ! single harmonics.
        type(cylinder_t) :: cyl
        type(flux_space_t) :: space
        type(family_mode_t) :: fam, single
        real(dp), allocatable :: edges(:), share(:)
        integer, allocatable :: m(:), n(:)
        real(dp) :: lowest, rres
        integer :: n0, h, ok, below, j, hbest
        cyl = cylinder_t(a=2.0_dp, r0=2.5_dp, profile=1)
        edges = [(real(j, dp)/12, j = 0, 12)]
        do n0 = 0, 1
            call family_harmonics(3, n0, 1, 1.2_dp, 5.0_dp, 1, 6, m, n, ok)
            if (ok /= 0) error stop 'cylinder harmonics'
            call flux_space_init(space, edges, 3, m, n, 3, 16, 4, ok)
            if (ok /= 0) error stop 'cylinder space'
            call family_lowest(space, cyl, 0.0_dp, 1.0_dp, 1e-4_dp, fam)
            if (fam%status /= 0) error stop 'family solve'
            lowest = huge(1.0_dp); below = 0; hbest = 0
            do h = 1, size(m)
                call flux_space_init(space, edges, 3, [m(h)], [n(h)], 3, 16, 4, ok)
                call family_lowest(space, cyl, 0.0_dp, 1.0_dp, 1e-4_dp, single)
                if (single%status /= 0) error stop 'single solve'
                below = below + single%below
                if (single%lambda < lowest) then
                    lowest = single%lambda; hbest = h
                end if
            end do
            call flux_space_init(space, edges, 3, m, n, 3, 16, 4, ok)
            allocate(share(size(m)))
            call family_identify(space, cyl, fam, share)
            print '(a,i2,a,i4,a,2es18.10,a,2i4,f8.4)', 'cylinder family', n0, &
                ': below', fam%below, ', lowest family/singles', fam%lambda, lowest, &
                ', dominant (m, n), share', fam%m_dom, fam%n_dom, fam%share
            print '(a,es10.2)', '  relative solver error', fam%error/abs(fam%lambda)
            if (.not. fam%error < 1e-9_dp*abs(fam%lambda)) error stop 'solver error'
            if (fam%below /= below) error stop 'family inertia'
            if (abs(fam%lambda - lowest) > 1e-9_dp*abs(lowest)) error stop 'family lowest'
            ! Family 0 holds (m, n) and (-m, -n), whose eigenvalues coincide in
            ! the cylinder, so its lowest mode is degenerate.
            if (n0 == 0) then
                deallocate(share); cycle
            end if
            if (fam%m_dom /= m(hbest) .or. fam%n_dom /= n(hbest)) error stop 'dominant'
            if (fam%share < 1 - 1e-12_dp) error stop 'uncoupled share'
            ! Resonance m iota + n = 0: sqrt(1/4 + r^2) = -m R0/n.
            if (fam%n_dom /= 0 .and. -fam%m_dom*2.5_dp/fam%n_dom > 0.5_dp) then
                rres = sqrt((fam%m_dom*2.5_dp/fam%n_dom)**2 - 0.25_dp)/2
                if (rres < 1) then
                    print '(a,2f10.6)', '  resonance rho, analytic', fam%rho_res, rres
                    if (abs(fam%rho_res - rres) > 1e-4_dp) error stop 'resonance'
                end if
            end if
            deallocate(share)
        end do
    end subroutine cylinder

    subroutine slow_modes()
        ! The search for a marginal state meets ever slower modes. The period 2 pi R0 of
        ! the cylinder a = 2 is halved towards the point where its last kink n = -1
        ! vanishes, until -lambda is some 1e-10 of the fastest mode, next to the cluster at
        ! zero. Each unstable state needs its mode. Sylvester's inertia brackets the
        ! eigenvalue without the mode, and the displacement is that of the state before.
        type(cylinder_t) :: cyl
        type(flux_space_t) :: space
        type(family_mode_t) :: fam, above, under
        type(csc_z_t) :: k1, m1
        type(fortsparse_status_t) :: st
        complex(dp), allocatable :: before(:), mx(:)
        real(dp) :: lo, hi, overlap
        integer :: j, ok
        call flux_space_init(space, [(real(j, dp)/96, j = 0, 96)], 3, [1, 2, 3], [-1, -1, -1], 1, 16, 1, ok)
        if (ok /= 0) error stop 'slow mode space'
        lo = 0.14_dp; hi = 0.144_dp
        do j = 1, 32
            cyl = cylinder_t(a=2.0_dp, r0=(lo + hi)/2, profile=1)
            call family_lowest(space, cyl, 0.0_dp, 1.0_dp, 1e-10_dp, fam, .true.)
            if (fam%below == 0) then
                lo = cyl%r0; cycle
            end if
            hi = cyl%r0
            if (fam%status /= 0) error stop 'mode of a slowly growing state not found'
            call family_lowest(space, cyl, 0.0_dp, 1.0_dp, -1.01_dp*fam%lambda, under, .true.)
            call family_lowest(space, cyl, 0.0_dp, 1.0_dp, -0.99_dp*fam%lambda, above, .true.)
            if (under%below /= 0 .or. above%below < 1) error stop 'inertia around the slow mode'
            call flux_assemble(space, cyl, 0.0_dp, 1.0_dp, k1, m1, st)
            mx = csc_matvec(m1, fam%x)
            if (.not. allocated(before)) before = fam%x
            overlap = abs(dot_product(before, mx))/sqrt(real(dot_product(fam%x, mx))* &
                real(dot_product(before, csc_matvec(m1, before))))
            print '(a,f12.9,a,2es12.4,a,f8.5)', 'slow mode: R0', cyl%r0, ', lambda, error', fam%lambda, &
                fam%error, ', overlap with the one before', overlap
            if (overlap < 0.99_dp) error stop 'shape of the slow mode'
            before = fam%x
        end do
    end subroutine slow_modes

    subroutine twisted()
        ! The cylinder of `cylinder` in the helically twisted angle of
        ! twisted_t (two field periods, lambda depending on theta - 2 zeta)
        ! is the same equilibrium, so every surface quantity of the Mercier
        ! criterion is the same in both charts; the twisted chart exercises
        ! the zeta derivatives of the chart and of lambda.
        type(cylinder_t) :: cyl
        type(twisted_t) :: tw
        type(mercier_t) :: a, b
        real(dp) :: rho, dev
        integer :: ok, k
        cyl = cylinder_t(a=2.0_dp, r0=2.5_dp, profile=1)
        tw = twisted_t(a=2.0_dp, r0=2.5_dp, profile=1, k=0.3_dp, nper=2)
        dev = 0
        do k = 1, 4
            rho = 0.2_dp*k
            call flux_mercier(cyl, rho, 2, 64, 32, 1.0_dp, a, ok)
            if (ok /= 0) error stop 'straight Mercier'
            call flux_mercier(tw, rho, 2, 64, 32, 1.0_dp, b, ok)
            if (ok /= 0) error stop 'twisted Mercier'
            dev = max(dev, abs(b%total - a%total)/abs(a%total), &
                abs(b%d_well - a%d_well)/abs(a%total), &
                abs(b%d_geod - a%d_geod)/abs(a%total), abs(b%vpp/a%vpp - 1))
        end do
        print '(a,es10.2)', 'twisted: largest relative change of the Mercier terms', dev
        if (dev > 1e-10_dp) error stop 'Mercier terms depend on the twisted chart'
    end subroutine twisted

    subroutine hard_core()
        ! A rigid conducting core at rho_c = 0.3 of the cylinder a = 2,
        ! R0 = 2.5 (Btheta = r, Bz = sqrt(1/4 + r^2), p = 3/2 (a^2 - r^2)):
        ! the flux space with edges(0) = rho_c and the independent cylinder
        ! space of milca_ideal_cylinder with its core at a rho_c span the
        ! same displacements, so the dense spectra of (m, n) = (1, -1) and
        ! (2, -1) agree to rounding; without the core the lowest eigenvalue
        ! differs.
        type(cylinder_t) :: cyl
        type(flux_space_t) :: fs
        type(cylinder_space_t) :: cs
        type(csc_z_t) :: k1, m1
        type(fortsparse_status_t) :: st
        type(family_mode_t) :: near(2)
        real(dp), allocatable :: edges(:), lf(:), lc(:), l0(:)
        integer :: ok, j, mm
        cyl = cylinder_t(a=2.0_dp, r0=2.5_dp, profile=1)
        do mm = 1, 2
            edges = [(0.3_dp + 0.7_dp*j/12, j = 0, 12)]
            edges(13) = 1
            call flux_space_init(fs, edges, 3, [mm], [-1], 1, 16, 1, ok)
            if (ok /= 0) error stop 'hard-core flux space'
            call flux_assemble(fs, cyl, 5.0_dp/3, 1.0_dp, k1, m1, st)
            if (st%code /= FORTSPARSE_OK) error stop 'flux assembly'
            lf = dense_spectrum(k1, m1)
            call cylinder_space_init(cs, 2*edges, 3, mm, -1/2.5_dp, ok)
            if (ok /= 0) error stop 'hard-core cylinder space'
            call cylinder_assemble(cs, pinch, 5.0_dp/3, 1.0_dp, k1, m1, st)
            if (st%code /= FORTSPARSE_OK) error stop 'cylinder assembly'
            lc = dense_spectrum(k1, m1)
            ! The two eigenvalues around a target between the third and the fourth.
            call family_near(fs, cyl, 5.0_dp/3, 1.0_dp, 0.6_dp*lc(3) + 0.4_dp*lc(4), near)
            if (any(near%status /= 0) .or. any(near%below /= 3)) error stop 'family_near'
            if (abs(near(1)%lambda - lc(3)) > 1e-8_dp*abs(lc(1)) .or. &
                abs(near(2)%lambda - lc(4)) > 1e-8_dp*abs(lc(1))) &
                error stop 'eigenvalues nearest to the target'
            edges = [(real(j, dp)/12, j = 0, 12)]
            call flux_space_init(fs, edges, 3, [mm], [-1], 1, 16, 1, ok)
            call flux_assemble(fs, cyl, 5.0_dp/3, 1.0_dp, k1, m1, st)
            l0 = dense_spectrum(k1, m1)
            print '(a,i2,a,3es18.10)', 'hard core m =', mm, &
                ': lowest flux, cylinder, no core', lf(1), lc(1), l0(1)
            if (size(lf) /= size(lc)) error stop 'hard-core dof count'
            if (maxval(abs(lf(1:5) - lc(1:5))) > 1e-8_dp*abs(lc(1))) &
                error stop 'hard-core spectra differ'
            if (abs(l0(1) - lf(1)) < 1e-6_dp*abs(lf(1))) error stop 'core has no effect'
        end do
    end subroutine hard_core

    subroutine gamma_bound()
        ! K(gamma) = K(0) + gamma K_p with K_p the assembled integral of
        ! p |div xi|^2 >= 0 and the mass independent of gamma, so by min-max
        ! every eigenvalue at gamma > 0 lies at or above the one at gamma = 0:
        ! the gamma = 0 spectrum bounds the unstable part from below. Checked
        ! on the twisted (3D) chart of the pressurised cylinder, family n0 = 1
        ! of two periods.
        type(twisted_t) :: tw
        type(flux_space_t) :: fs
        type(csc_z_t) :: k0, k1, k2, m0
        type(fortsparse_status_t) :: st
        real(dp), allocatable :: edges(:), l0(:), l2(:)
        integer, allocatable :: m(:), n(:)
        real(dp) :: lin
        integer :: ok, j
        tw = twisted_t(a=2.0_dp, r0=2.5_dp, profile=1, k=0.3_dp, nper=2)
        edges = [(real(j, dp)/8, j = 0, 8)]
        call family_harmonics(2, 1, 1, 1.2_dp, 5.0_dp, 1, 6, m, n, ok, -1)
        call flux_space_init(fs, edges, 3, m, n, 2, 24, 8, ok)
        if (ok /= 0) error stop 'gamma-bound space'
        call flux_assemble(fs, tw, 0.0_dp, 1.0_dp, k0, m0, st)
        call flux_assemble(fs, tw, 1.0_dp, 1.0_dp, k1, m0, st)
        call flux_assemble(fs, tw, 5.0_dp/3, 1.0_dp, k2, m0, st)
        if (st%code /= FORTSPARSE_OK) error stop 'gamma-bound assembly'
        lin = maxval(abs(k2%val - k0%val - 5.0_dp/3*(k1%val - k0%val))) &
            /maxval(abs(k0%val))
        l0 = dense_spectrum(k0, m0)
        l2 = dense_spectrum(k2, m0)
        print '(a,es10.2,a,2es14.6,a,2i5)', 'gamma bound: nonlinearity in gamma', lin, &
            ', lowest at gamma = 0, 5/3', l0(1), l2(1), ', negative counts', &
            count(l0 < 0), count(l2 < 0)
        if (lin > 1e-12_dp) error stop 'stiffness not affine in gamma'
        if (any(l2 < l0 - 1e-10_dp*maxval(abs(l0)))) error stop 'eigenvalue below gamma = 0'
        if (count(l2 < 0) > count(l0 < 0)) error stop 'more unstable at gamma > 0'
    end subroutine gamma_bound

    pure subroutine pinch(r, bt, btp, bz, bzp, p, pp, rho)
        real(dp), intent(in) :: r
        real(dp), intent(out) :: bt, btp, bz, bzp, p, pp, rho
        bt = r; btp = 1
        bz = sqrt(0.25_dp + r*r); bzp = r/bz
        p = 1.5_dp*(4 - r*r); pp = -3*r; rho = 1
    end subroutine pinch

    function dense_spectrum(k, m) result(lam)
        type(csc_z_t), intent(in) :: k, m
        real(dp), allocatable :: lam(:)
        complex(dp), allocatable :: ka(:, :), ma(:, :), work(:)
        real(dp), allocatable :: rwork(:)
        integer :: j, i, info, n
        interface
            subroutine zhegv(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, &
                    rwork, info)
                import :: dp
                integer, intent(in) :: itype, n, lda, ldb, lwork
                character, intent(in) :: jobz, uplo
                complex(dp), intent(inout) :: a(lda, *), b(ldb, *)
                real(dp), intent(out) :: w(*), rwork(*)
                complex(dp), intent(inout) :: work(*)
                integer, intent(out) :: info
            end subroutine zhegv
        end interface
        n = k%nrow
        allocate(ka(n, n), ma(n, n), lam(n), work(4*n), rwork(3*n))
        ka = 0; ma = 0
        do j = 1, n
            do i = k%col_ptr(j), k%col_ptr(j + 1) - 1
                ka(k%row_idx(i), j) = k%val(i)
            end do
            do i = m%col_ptr(j), m%col_ptr(j + 1) - 1
                ma(m%row_idx(i), j) = m%val(i)
            end do
        end do
        call zhegv(1, 'N', 'U', n, ka, n, ma, n, lam, work, size(work), rwork, info)
        if (info /= 0) error stop 'dense generalized eigensolve'
    end function dense_spectrum

    subroutine vmec_chart()
        ! The analytic chart R = r0 + a rho cos t + d rho cos(t - 2z),
        ! Z = a rho sin t - d rho sin(t - 2z), phi = z, lambda = k rho
        ! sin(t - z), s = rho^2, iota = i0 + i2 s, p = p0 (1 - s)^2 [Pa], B0 = 1 T,
        ! written as a wout file in VMEC's phase cos(m theta - n zeta)
        ! with lambda on the half grid. The chart has sqrt(g) < 0 (signgs =
        ! -1), so phi(1) = -pi phi_e gives psi' = phi_e rho.
        integer, parameter :: ns = 41, mn = 5
        real(dp) :: xm(mn), xn(mn), rmnc(mn, ns), zmns(mn, ns), lmns(mn, ns), &
            phi(ns), iotaf(ns), presf(ns), bvco(ns), s, sh, u(3), dev, scale
        type(vmec_flux_t) :: eq
        type(flux_point_t) :: got, want
        character(256) :: reason
        integer :: j, ok, trial
        xm = [0, 1, 1, 1, 0]; xn = [0, 0, 2, 1, 2]
        rmnc = 0; zmns = 0; lmns = 0
        do j = 1, ns
            s = (j - 1.0_dp)/(ns - 1); sh = (j - 1.5_dp)/(ns - 1)
            rmnc(1, j) = r0; rmnc(2, j) = a*sqrt(s); rmnc(3, j) = d*sqrt(s)
            zmns(2, j) = a*sqrt(s); zmns(3, j) = -d*sqrt(s)
            if (j > 1) lmns(4, j) = k*sqrt(sh)
            phi(j) = -pi*phi_e*s
            iotaf(j) = iota0 + iota2*s
            presf(j) = p0*(1 - s)**2
            bvco(j) = r0
        end do
        call write_wout('wout_families_'//trim(mode)//'.nc', xm, xn, rmnc, zmns, lmns, phi, &
            iotaf, presf, bvco, -1)
        call vmec_flux_read('wout_families_'//trim(mode)//'.nc', r0, eq, ok, reason, &
            own_lambda=.true.)
        if (ok /= 0) error stop 'vmec_flux_read'
        if (abs(eq%b0 - 1) > 1e-14_dp) error stop 'B0'
        dev = 0
        do trial = 1, 6
            u = [0.15_dp*trial, 0.9_dp*trial, 0.37_dp*trial - 0.5_dp]
            call eq%evaluate(u(1), u(2), u(3), got)
            call chart(u, want)
            scale = 1 + maxval(abs(want%xuu))
            dev = max(dev, maxval(abs(got%xu - want%xu))/scale, &
                maxval(abs(got%xuu - want%xuu))/scale, &
                maxval(abs(got%lam - want%lam)), abs(got%psi1 - want%psi1), &
                abs(got%psi2 - want%psi2), abs(got%iota - want%iota), &
                abs(got%iota1 - want%iota1), abs(got%p - want%p)/abs(want%pp), &
                abs(got%pp - want%pp)/abs(want%pp))
        end do
        print '(a,es10.2)', 'vmec_chart: max deviation from the analytic chart', dev
        if (dev > 1e-9_dp) error stop 'VMEC chart differs from the analytic chart'
        ! The same state in the straight-field-line angle theta* = theta +
        ! lambda: lambda vanishes there and every Mercier term is unchanged.
        block
            type(vmec_flux_t) :: st
            type(mercier_t) :: a, b
            st = eq; st%straight = .true.
            call st%evaluate(0.5_dp, 0.3_dp, 0.2_dp, got)
            if (maxval(abs(got%lam)) > 0) error stop 'lambda in the straight angle'
            ! B at one physical point in both angles.
            block
                real(dp) :: jac, ba(3), bb(3), g(3, 3), q(3), t(12, 12), th
                th = 0.7_dp
                call eq%evaluate(0.5_dp, th, 0.3_dp, got)
                call flux_jets_array(got%xu, got%xuu, got%psi1, got%psi2, got%iota, &
                    got%iota1, got%pp, got%lam, jac, ba, g, q, t)
                call st%evaluate(0.5_dp, th + k*0.5_dp*sin(th - 0.3_dp), 0.3_dp, want)
                call flux_jets_array(want%xu, want%xuu, want%psi1, want%psi2, &
                    want%iota, want%iota1, want%pp, want%lam, jac, bb, g, q, t)
                if (maxval(abs(bb - ba)) > 1e-12_dp*norm2(ba)) &
                    error stop 'B differs between the angles'
            end block
            dev = 0
            do trial = 1, 3
                call flux_mercier(eq, 0.3_dp*trial, 1, 64, 32, 1.0_dp, a, ok)
                if (ok /= 0) error stop 'Mercier, VMEC angle'
                call flux_mercier(st, 0.3_dp*trial, 1, 64, 32, 1.0_dp, b, ok)
                if (ok /= 0) error stop 'Mercier, straight angle'
                dev = max(dev, abs(b%total - a%total)/abs(a%total), &
                    abs(b%d_well - a%d_well)/abs(a%total), &
                    abs(b%d_geod - a%d_geod)/abs(a%total))
            end do
            print '(a,es10.2)', 'vmec_chart: Mercier terms, straight vs VMEC angle', dev
            if (dev > 1e-9_dp) error stop 'straight angle changes the Mercier terms'
        end block
        ! The same chart with both origins moved off the symmetry planes, written with
        ! the harmonics of a file with lasym. The torus is turned back by the origin of zeta.
        block
            real(dp), parameter :: origin(2) = [0.7_dp, 0.4_dp]
            real(dp) :: turn(3, 3), move(mn)
            type(vmec_flux_t) :: free
            move = xm*origin(1) - xn*origin(2)
            call write_wout('wout_families_asymmetric.nc', xm, xn, &
                spread(cos(move), 2, ns)*rmnc, &
                spread(cos(move), 2, ns)*zmns, &
                spread(cos(move), 2, ns)*lmns, phi, iotaf, presf, bvco, -1, &
                -spread(sin(move), 2, ns)*rmnc, &
                spread(sin(move), 2, ns)*zmns, &
                spread(sin(move), 2, ns)*lmns)
            call vmec_flux_read('wout_families_asymmetric.nc', r0, free, ok, reason, &
            own_lambda=.true.)
            if (ok /= 0) error stop 'vmec_flux_read, lasym'
            turn = reshape([cos(origin(2)), sin(origin(2)), 0.0_dp, -sin(origin(2)), &
                cos(origin(2)), 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [3, 3])
            dev = 0
            do trial = 1, 6
                u = [0.15_dp*trial, 0.9_dp*trial, 0.37_dp*trial - 0.5_dp]
                call free%evaluate(u(1), u(2), u(3), got)
                call chart(u + [0.0_dp, origin], want)
                scale = 1 + maxval(abs(want%xuu))
                dev = max(dev, maxval(abs(matmul(turn, got%xu) - want%xu))/scale, &
                    maxval(abs(reshape(matmul(turn, reshape(got%xuu, [3, 9])), [3, 3, 3]) &
                    - want%xuu))/scale, maxval(abs(got%lam - want%lam)))
            end do
            print '(a,es10.2)', 'vmec_chart: lasym, max deviation from the analytic chart', dev
            if (dev > 1e-9_dp) error stop 'chart without stellarator symmetry'
        end block
    end subroutine vmec_chart

    subroutine chart(u, pt)
        real(dp), intent(in) :: u(3)
        type(flux_point_t), intent(out) :: pt
        real(dp) :: r, t, z, rr(0:3, 0:3), zz(0:3, 0:3), c, sn, c2, s2, e(3), &
            ep(3)
        integer :: i1, i2
        r = u(1); t = u(2); z = u(3)
        c = cos(t); sn = sin(t); c2 = cos(t - 2*z); s2 = sin(t - 2*z)
        rr = 0; zz = 0
        rr(0, 0) = r0 + a*r*c + d*r*c2
        rr(1, 0) = a*c + d*c2; rr(2, 0) = -a*r*sn - d*r*s2; rr(3, 0) = 2*d*r*s2
        rr(1, 2) = -a*sn - d*s2; rr(1, 3) = 2*d*s2
        rr(2, 2) = -a*r*c - d*r*c2; rr(2, 3) = 2*d*r*c2; rr(3, 3) = -4*d*r*c2
        zz(1, 0) = a*sn - d*s2; zz(2, 0) = a*r*c - d*r*c2; zz(3, 0) = 2*d*r*c2
        zz(1, 2) = a*c - d*c2; zz(1, 3) = 2*d*c2
        zz(2, 2) = -a*r*sn + d*r*s2; zz(2, 3) = -2*d*r*s2; zz(3, 3) = 4*d*r*s2
        do i1 = 1, 3
            do i2 = 1, i1 - 1
                rr(i1, i2) = rr(i2, i1); zz(i1, i2) = zz(i2, i1)
            end do
        end do
        e = [cos(z), sin(z), 0.0_dp]; ep = [-sin(z), cos(z), 0.0_dp]
        do i1 = 1, 3
            pt%xu(:, i1) = rr(i1, 0)*e + [0.0_dp, 0.0_dp, zz(i1, 0)]
            do i2 = 1, 3
                pt%xuu(:, i1, i2) = rr(i1, i2)*e + [0.0_dp, 0.0_dp, zz(i1, i2)]
            end do
        end do
        pt%xu(:, 3) = pt%xu(:, 3) + rr(0, 0)*ep
        do i1 = 1, 3
            pt%xuu(:, i1, 3) = pt%xuu(:, i1, 3) + rr(i1, 0)*ep
            pt%xuu(:, 3, i1) = pt%xuu(:, 3, i1) + rr(i1, 0)*ep
        end do
        pt%xuu(:, 3, 3) = pt%xuu(:, 3, 3) - rr(0, 0)*e
        pt%psi1 = phi_e*r; pt%psi2 = phi_e
        pt%iota = iota0 + iota2*r**2; pt%iota1 = 2*iota2*r
        pt%p = mu0*p0*(1 - r**2)**2; pt%pp = -4*mu0*p0*r*(1 - r**2)
        ! lambda = k r sin(t - z).
        pt%lam = [k*r*cos(t - z), -k*r*cos(t - z), k*cos(t - z), &
            -k*r*sin(t - z), k*r*sin(t - z), -k*cos(t - z), -k*r*sin(t - z)]
    end subroutine chart

    subroutine write_wout(path, xm, xn, rmnc, zmns, lmns, phi, iotaf, presf, bvco, &
            signgs, rmns, zmnc, lmnc)
        character(*), intent(in) :: path
        real(dp), intent(in) :: xm(:), xn(:), rmnc(:, :), zmns(:, :), lmns(:, :), &
            phi(:), iotaf(:), presf(:), bvco(:)
        integer, intent(in) :: signgs
        real(dp), intent(in), optional :: rmns(:, :), zmnc(:, :), lmnc(:, :)
        integer :: ncid, dr, dm, v(17), code
        code = nf90_create(path, NF90_CLOBBER, ncid)
        code = code + nf90_def_dim(ncid, 'radius', size(phi), dr)
        code = code + nf90_def_dim(ncid, 'mn_mode', size(xm), dm)
        code = code + nf90_def_var(ncid, 'ns', NF90_INT, v(1))
        code = code + nf90_def_var(ncid, 'nfp', NF90_INT, v(2))
        code = code + nf90_def_var(ncid, 'mnmax', NF90_INT, v(3))
        code = code + nf90_def_var(ncid, 'lasym__logical__', NF90_INT, v(4))
        code = code + nf90_def_var(ncid, 'signgs', NF90_INT, v(5))
        code = code + nf90_def_var(ncid, 'xm', NF90_DOUBLE, [dm], v(6))
        code = code + nf90_def_var(ncid, 'xn', NF90_DOUBLE, [dm], v(7))
        code = code + nf90_def_var(ncid, 'phi', NF90_DOUBLE, [dr], v(8))
        code = code + nf90_def_var(ncid, 'iotaf', NF90_DOUBLE, [dr], v(9))
        code = code + nf90_def_var(ncid, 'presf', NF90_DOUBLE, [dr], v(10))
        code = code + nf90_def_var(ncid, 'bvco', NF90_DOUBLE, [dr], v(11))
        code = code + nf90_def_var(ncid, 'rmnc', NF90_DOUBLE, [dm, dr], v(12))
        code = code + nf90_def_var(ncid, 'zmns', NF90_DOUBLE, [dm, dr], v(13))
        code = code + nf90_def_var(ncid, 'lmns', NF90_DOUBLE, [dm, dr], v(14))
        if (present(rmns)) then
            code = code + nf90_def_var(ncid, 'rmns', NF90_DOUBLE, [dm, dr], v(15))
            code = code + nf90_def_var(ncid, 'zmnc', NF90_DOUBLE, [dm, dr], v(16))
            code = code + nf90_def_var(ncid, 'lmnc', NF90_DOUBLE, [dm, dr], v(17))
        end if
        code = code + nf90_enddef(ncid)
        code = code + nf90_put_var(ncid, v(1), size(phi))
        code = code + nf90_put_var(ncid, v(2), 1)
        code = code + nf90_put_var(ncid, v(3), size(xm))
        code = code + nf90_put_var(ncid, v(4), merge(1, 0, present(rmns)))
        code = code + nf90_put_var(ncid, v(5), signgs)
        code = code + nf90_put_var(ncid, v(6), xm)
        code = code + nf90_put_var(ncid, v(7), xn)
        code = code + nf90_put_var(ncid, v(8), phi)
        code = code + nf90_put_var(ncid, v(9), iotaf)
        code = code + nf90_put_var(ncid, v(10), presf)
        code = code + nf90_put_var(ncid, v(11), bvco)
        code = code + nf90_put_var(ncid, v(12), rmnc)
        code = code + nf90_put_var(ncid, v(13), zmns)
        code = code + nf90_put_var(ncid, v(14), lmns)
        if (present(rmns)) then
            code = code + nf90_put_var(ncid, v(15), rmns)
            code = code + nf90_put_var(ncid, v(16), zmnc)
            code = code + nf90_put_var(ncid, v(17), lmnc)
        end if
        code = code + nf90_close(ncid)
        if (code /= NF90_NOERR) error stop 'wout fixture'
    end subroutine write_wout

    subroutine sfl_chart()
        ! (1) The generic PEST angle over the wout chart of vmec_chart.
        ! (2) The slid cylinder is an equilibrium whose Boozer and Hamada
        ! angles are the geometric ones: in the Boozer chart B_theta and
        ! B_zeta, in the Hamada chart sqrt(g), are constant on a surface
        ! ((S3.16), (S3.19)), and lambda vanishes in both.
        type(vmec_flux_t) :: eq
        type(sfl_flux_t) :: bz, hm
        type(slid_t) :: sl
        type(mercier_t) :: a, b
        type(flux_point_t) :: pt
        character(256) :: reason
        real(dp) :: dev, jac, bt, bzz, lo(3), hi(3)
        integer :: ok, trial, kind, i, j
        call vmec_chart()
        call vmec_flux_read('wout_families_'//trim(mode)//'.nc', r0, eq, ok, reason, &
            own_lambda=.true.)
        if (ok /= 0) error stop 'vmec_flux_read'
        ! The generic PEST angle over the VMEC chart is the VMEC adapter's
        ! straight angle.
        block
            type(vmec_flux_t) :: st
            type(flux_point_t) :: p1, p2
            st = eq; st%straight = .true.
            call sfl_flux_init(bz, eq, SFL_PEST, 1, 41, 8, 6, 32, 24, ok)
            if (ok /= 0) error stop 'PEST of the wout chart'
            dev = 0
            do trial = 1, 4
                call st%evaluate(0.2_dp*trial, 0.7_dp*trial, 0.3_dp*trial, p1)
                call bz%evaluate(0.2_dp*trial, 0.7_dp*trial, 0.3_dp*trial, p2)
                dev = max(dev, maxval(abs(p1%xu - p2%xu)), maxval(abs(p1%xuu - p2%xuu)))
            end do
            print '(a,es10.2)', 'sfl_chart: PEST of the wout chart against the '// &
                'straight VMEC angle', dev
            if (dev > 1e-11_dp) error stop 'generic PEST angle differs'
        end block
        ! Mercier terms of the slid cylinder in its own, Boozer and Hamada
        ! angles. They are invariant only for J . grad rho = 0, so the
        ! non-equilibrium wout chart does not serve here.
        sl = slid_t(a=2.0_dp, r0=2.5_dp, profile=1, k=0.2_dp, nper=2)
        do kind = SFL_BOOZER, SFL_HAMADA
            call sfl_flux_init(bz, sl, kind, 2, 65, 4, 3, 48, 36, ok)
            if (ok /= 0) error stop 'sfl_flux_init on the slid cylinder'
            dev = 0
            do trial = 1, 3
                call flux_mercier(sl, 0.3_dp*trial, 2, 64, 32, 1.0_dp, a, ok)
                if (ok /= 0) error stop 'Mercier, source angle'
                call flux_mercier(bz, 0.3_dp*trial, 2, 64, 32, 1.0_dp, b, ok)
                if (ok /= 0) error stop 'Mercier, new angle'
                dev = max(dev, abs(b%total - a%total)/abs(a%total), &
                    abs(b%d_well - a%d_well)/abs(a%total), &
                    abs(b%d_geod - a%d_geod)/abs(a%total))
            end do
            print '(a,i2,a,es10.2)', 'sfl_chart: kind', kind, &
                ', Mercier terms against the source angle', dev
            if (dev > 1e-10_dp) error stop "the angle change alters the Mercier terms"
        end do
        sl = slid_t(a=2.0_dp, r0=2.5_dp, profile=1, k=0.2_dp, nper=2)
        call sfl_flux_init(bz, sl, SFL_BOOZER, 2, 65, 4, 3, 16, 12, ok)
        if (ok /= 0) error stop 'Boozer of the slid cylinder'
        call sfl_flux_init(hm, sl, SFL_HAMADA, 2, 65, 4, 3, 48, 36, ok)
        if (ok /= 0) error stop 'Hamada of the slid cylinder'
        dev = 0
        lo = huge(1.0_dp); hi = -huge(1.0_dp)
        do j = 1, 5
            do i = 1, 7
                call bz%evaluate(0.55_dp, 0.9_dp*i, 0.41_dp*j, pt)
                if (maxval(abs(pt%lam)) > 0) error stop 'lambda in the Boozer chart'
                call flux_covariant(pt%xu(1, 1), pt%xu(2, 1), pt%xu(3, 1), pt%xu(1, 2), &
                    pt%xu(2, 2), pt%xu(3, 2), pt%xu(1, 3), pt%xu(2, 3), pt%xu(3, 3), &
                    pt%psi1, pt%iota, 0.0_dp, 0.0_dp, jac, bt, bzz)
                lo(1:2) = min(lo(1:2), [bt, bzz]); hi(1:2) = max(hi(1:2), [bt, bzz])
                call hm%evaluate(0.55_dp, 0.9_dp*i, 0.41_dp*j, pt)
                call flux_covariant(pt%xu(1, 1), pt%xu(2, 1), pt%xu(3, 1), pt%xu(1, 2), &
                    pt%xu(2, 2), pt%xu(3, 2), pt%xu(1, 3), pt%xu(2, 3), pt%xu(3, 3), &
                    pt%psi1, pt%iota, 0.0_dp, 0.0_dp, jac, bt, bzz)
                lo(3) = min(lo(3), jac); hi(3) = max(hi(3), jac)
            end do
        end do
        dev = maxval((hi - lo)/max(abs(hi), abs(lo)))
        print '(a,3es10.2)', 'sfl_chart: relative spread of Boozer B_theta, B_zeta, '// &
            'Hamada sqrt(g)', (hi - lo)/max(abs(hi), abs(lo))
        if (dev > 1e-6_dp) error stop 'Boozer or Hamada property violated'
    end subroutine sfl_chart

    subroutine chart_invariance()
        ! Family n0 = 1 of the cylinder of `cylinder` in the slid toroidal
        ! angle with six periods, g = 0.08 rho sin(theta - 6 zeta). The slide
        ! couples (m, n) to the sidebands (m - j, n + 6 j), which the sets
        ! (S3.3) with m_step = -1 contain. The source chart, its PEST angle
        ! and its Boozer and Hamada angles (the geometric ones) carry the same
        ! operator. In the Boozer and Hamada charts the harmonics do not
        ! couple and every set gives the cylinder eigenvalue of that set. The
        ! sidebands with j >= 5 have no resonant surface, so the lowest
        ! eigenvalue converges in the number of sidebands, and the source and
        ! PEST charts converge to the same value.
        type(slid_t) :: sl
        type(cylinder_t) :: cyl
        type(sfl_flux_t) :: ch(3)
        type(flux_space_t) :: space
        type(family_mode_t) :: fam
        real(dp), allocatable :: edges(:)
        integer, allocatable :: m(:), n(:)
        real(dp) :: val(5, 3), dev
        integer :: ok, j, w, c
        integer, parameter :: kinds(3) = [SFL_PEST, SFL_BOOZER, SFL_HAMADA]
        sl = slid_t(a=2.0_dp, r0=2.5_dp, profile=1, k=0.08_dp, nper=6)
        cyl = cylinder_t(a=2.0_dp, r0=2.5_dp, profile=1)
        edges = [(real(j, dp)/12, j = 0, 12)]
        do c = 1, 3
            call sfl_flux_init(ch(c), sl, kinds(c), 6, 65, 4, 2, 32, 12, ok)
            if (ok /= 0) error stop 'chart init'
        end do
        do w = 1, 3
            call family_harmonics(6, 1, 2*w - 1, 1.2_dp, 5.0_dp, 0, 20, m, n, ok, &
                mstep=-1)
            if (ok /= 0) error stop 'harmonics'
            call flux_space_init(space, edges, 3, m, n, 6, 48, 24, ok)
            if (ok /= 0) error stop 'space'
            call family_lowest(space, cyl, 0.0_dp, 1.0_dp, 1e-4_dp, fam)
            val(1, w) = fam%lambda
            call family_lowest(space, sl, 0.0_dp, 1.0_dp, 1e-4_dp, fam)
            val(2, w) = fam%lambda
            do c = 1, 3
                call family_lowest(space, ch(c), 0.0_dp, 1.0_dp, 1e-4_dp, fam)
                val(2 + c, w) = fam%lambda
            end do
            print '(a,i3,a,5es14.6)', 'chart_invariance: harmonics', size(m), &
                ', cylinder/source/PEST/Boozer/Hamada', val(:, w)
        end do
        dev = maxval(abs(val(4:5, :) - spread(val(1, :), 1, 2)))/abs(val(1, 3))
        print '(a,es10.2)', 'chart_invariance: Boozer and Hamada against the '// &
            'cylinder, every set', dev
        if (dev > 1e-6_dp) error stop 'Boozer or Hamada chart differs from the cylinder'
        dev = maxval(abs(val(2:3, 3) - val(1, 3)))/abs(val(1, 3))
        print '(a,es10.2)', 'chart_invariance: source and PEST at 22 harmonics', dev
        if (dev > 1e-6_dp) error stop 'source or PEST chart does not converge'
        if (minval(abs(val(2:3, 1) - val(1, 1))) < 1e-2_dp*abs(val(1, 1))) &
            error stop 'the narrow set does not show the coupling'
    end subroutine chart_invariance

end program test_ideal_families
