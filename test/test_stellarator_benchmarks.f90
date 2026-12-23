program test_stellarator_benchmarks
    ! The inward-shifted LHD case of Nakamura et al. (PPPL-3092, 1995) on
    ! VMEC++ equilibria (docs/stability-benchmarks.md, stage S3), lengths in m, B in
    ! units of B0 = F/R0 with R0 = 3.9 m.
    !   field WOUT     |B| and B^zeta of the VMEC adapter against VMEC's own
    !                  Nyquist spectra; force residual printed
    !   mercier WOUT   Mercier criterion of milca_ideal_mercier against the
    !                  DMerc profile VMEC++ writes (same normalisation,
    !                  Landreman and Jorge 2020, p. 10)
    !   boozer WOUT [settings]  Boozer chart: spread of the covariant B_theta,
    !                  B_zeta on three surfaces, and the table boozer.txt of
    !                  |B|, sqrt(g) and the VMEC angles on a Boozer grid
    !   family WOUT [settings]  lowest eigenvalue, inertia and dominant
    !                  harmonic of one mode family; settings are namelist
    !                  items of &family (below), e.g. n0=2 gam=0;
    !                  expect_below=k fails unless exactly k eigenvalues lie
    !                  below -delta. eta > 0 searches resistive growth rates
    !                  instead
    !   ballooning WOUT [settings]  local ballooning limit on the listed
    !                  surfaces, with eta > 0 also growth rates at the toroidal
    !                  mode numbers ntor. expect_lambda is checked against
    !                  -gamma^2 of every surface
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use netcdf, only: nf90_open, nf90_close, nf90_inq_varid, nf90_get_var, &
        nf90_inq_dimid, nf90_inquire_dimension, NF90_NOWRITE, NF90_NOERR
    use milca_ideal_flux, only: flux_point_t
    use milca_stability_driver
    use milca_ideal_flux_leaves, only: flux_jets_array, flux_force_array
    use milca_ideal_flux_vmec, only: vmec_flux_t
    use milca_ideal_mercier, only: mercier_t, flux_mercier
    use milca_flux_sfl, only: sfl_flux_t, sfl_flux_init, sfl_flux_angles, SFL_BOOZER
    use milca_ideal_flux_leaves, only: flux_covariant
    implicit none
    namelist /family/ n0, cells, mpad, ksides, mstep, mabs, ntheta, nzeta, &
        expect_below, core, gam, delta, straight, rows, chart, bns, bm, bk, bnt, &
        bnz, pack, pack_iota, pack_w, axis, aligned, r0, expect_lambda, tol, density, &
        conductivity, &
        target, eta, viscosity, growth, nmodes, surfaces, nalpha, nzeta0, turns, &
        points, ntor, free, nvt, nvz, wall, conjugates
    character(512) :: mode, path
    mode = 'none'
    if (command_argument_count() > 0) call get_command_argument(1, mode)
    if (command_argument_count() > 1) call get_command_argument(2, path)
    select case (trim(mode))
    case ('field')
        call field(trim(path))
    case ('mercier')
        call mercier(trim(path))
    case ('family')
        call read_settings()
        call family_study(trim(path))
    case ('ballooning')
        call read_settings()
        call ballooning(trim(path))
    case ('boozer')
        call read_settings()
        call boozer_table(trim(path))
    case default
        error stop 'usage: test_stellarator_benchmarks field|mercier|ballooning|family|boozer WOUT'
    end select
    print '(a)', 'PASS stellarator benchmarks ('//trim(mode)//')'
contains
    subroutine read_settings()
        character(256) :: item
        character(:), allocatable :: text
        integer :: k, ios
        text = '&family '
        do k = 3, command_argument_count()
            call get_command_argument(k, item)
            text = text//trim(item)//' '
        end do
        text = text//'/'
        read(text, nml=family, iostat=ios)
        if (ios /= 0) error stop 'family settings'
        if (viscosity > 0 .and. .not. eta > 0) error stop 'viscosity needs eta > 0'
    end subroutine read_settings

    subroutine field(path)
        ! Half-grid surfaces s_j = (j - 1.5)/(ns - 1), j >= 3, at 8 x 4 angles.
        ! Tolerance 2e-3: VMEC evaluates B from its own half-grid differences.
        character(*), intent(in) :: path
        type(vmec_flux_t) :: eq
        type(flux_point_t) :: pt
        real(dp), allocatable :: xm(:), xn(:), bmn(:, :), bvmn(:, :)
        real(dp) :: rho, th, ze, jac, b(3), g(3, 3), q(3), t(12, 12), f(3), &
            bvmec, bzvmec, err_b, err_z, fmax, pmax, sh
        integer :: ns, j, i, k
        call load(path, eq)
        if (eq%straight) error stop 'field compares in the VMEC angle'
        ns = eq%state%ns
        call read_nyquist(path, ns, xm, xn, bmn, bvmn)
        err_b = 0; err_z = 0; fmax = 0; pmax = 0
        do j = 3, ns
            sh = (j - 1.5_dp)/(ns - 1); rho = sqrt(sh)
            do i = 0, 7
                do k = 0, 3
                    th = 0.7_dp*i + 0.1_dp; ze = 0.13_dp*k
                    call eq%evaluate(rho, th, ze, pt)
                    call flux_jets_array(pt%xu, pt%xuu, pt%psi1, pt%psi2, pt%iota, &
                        pt%iota1, pt%pp, pt%lam, jac, b, g, q, t)
                    bvmec = sum(bmn(:, j)*cos(xm*th - xn*ze))/eq%b0
                    bzvmec = sum(bvmn(:, j)*cos(xm*th - xn*ze))/eq%b0
                    err_b = max(err_b, abs(norm2(b)/bvmec - 1))
                    ! B^zeta = B . phi_hat / R, R = x_zeta . phi_hat.
                    err_z = max(err_z, abs(dot_product(b, phi_hat(ze)) &
                        /dot_product(pt%xu(:, 3), phi_hat(ze))/bzvmec - 1))
                    if (sh > 0.05_dp .and. sh < 0.95_dp) then
                        call flux_force_array(b, g, q, 1.0_dp, f)
                        fmax = max(fmax, norm2(f)); pmax = max(pmax, norm2(q))
                    end if
                end do
            end do
        end do
        print '(a,2es10.2)', 'field: max relative deviation of |B|, B^zeta', err_b, err_z
        if (pmax > 0) print '(a,es10.2)', &
            'field: max |J x B - grad p| / max |grad p| for 0.05 < s < 0.95', fmax/pmax
        if (max(err_b, err_z) > 2e-3_dp) error stop 'field differs from VMEC'
    end subroutine field

    subroutine mercier(path)
        ! D_Merc on the full-grid surfaces 0.1 <= s <= 0.9 against VMEC++,
        ! tolerance 3 % of the largest |D_Merc| there (both evaluate surface
        ! integrals of the same state, VMEC on its own grid).
        character(*), intent(in) :: path
        type(vmec_flux_t) :: eq
        type(mercier_t) :: r
        real(dp), allocatable :: dmerc(:)
        real(dp) :: s, dev, scale
        integer :: ncid, id, ok, ns, j
        call load(path, eq)
        ns = eq%state%ns
        allocate(dmerc(ns))
        ok = nf90_open(path, NF90_NOWRITE, ncid)
        ok = ok + nf90_inq_varid(ncid, 'DMerc', id) + nf90_get_var(ncid, id, dmerc)
        ok = ok + nf90_close(ncid)
        if (ok /= NF90_NOERR) error stop 'DMerc'
        dev = 0; scale = 0
        do j = 1, ns
            s = (j - 1.0_dp)/(ns - 1)
            if (s < 0.1_dp .or. s > 0.9_dp .or. mod(j - 1, 8) /= 0) cycle
            call flux_mercier(eq, sqrt(s), eq%state%nfp, 64, 16, 1.0_dp, r, ok)
            if (ok /= 0) error stop 'flux_mercier'
            print '(a,f6.3,2es12.4)', 'mercier: s, MILCA, VMEC++', s, r%total, dmerc(j)
            dev = max(dev, abs(r%total - dmerc(j)))
            scale = max(scale, abs(dmerc(j)))
        end do
        print '(a,es10.2)', 'mercier: max deviation / max |D_Merc|', dev/scale
        if (dev > 0.03_dp*scale) error stop 'Mercier differs from VMEC++'
    end subroutine mercier

    subroutine read_nyquist(path, ns, xm, xn, bmn, bvmn)
        character(*), intent(in) :: path
        integer, intent(in) :: ns
        real(dp), allocatable, intent(out) :: xm(:), xn(:), bmn(:, :), bvmn(:, :)
        integer :: ncid, id, nmn, ok
        ok = nf90_open(path, NF90_NOWRITE, ncid)
        ok = ok + nf90_inq_dimid(ncid, 'mn_mode_nyq', id)
        ok = ok + nf90_inquire_dimension(ncid, id, len=nmn)
        allocate(xm(nmn), xn(nmn), bmn(nmn, ns), bvmn(nmn, ns))
        ok = ok + nf90_inq_varid(ncid, 'xm_nyq', id) + nf90_get_var(ncid, id, xm)
        ok = ok + nf90_inq_varid(ncid, 'xn_nyq', id) + nf90_get_var(ncid, id, xn)
        ok = ok + nf90_inq_varid(ncid, 'bmnc', id) + nf90_get_var(ncid, id, bmn)
        ok = ok + nf90_inq_varid(ncid, 'bsupvmnc', id) + nf90_get_var(ncid, id, bvmn)
        ok = ok + nf90_close(ncid)
        if (ok /= NF90_NOERR) error stop 'Nyquist spectra of the wout file'
    end subroutine read_nyquist

    pure function phi_hat(ze) result(e)
        real(dp), intent(in) :: ze
        real(dp) :: e(3)
        e = [-sin(ze), cos(ze), 0.0_dp]
    end function phi_hat

    subroutine boozer_table(path)
        ! Columns of boozer.txt: s, theta_B, zeta_B, |B| [T], sqrt(g) of
        ! (s, theta_B, zeta_B) [m^3], VMEC theta, phi, on 32 x 32 points of
        ! one period per surface.
        character(*), intent(in) :: path
        type(vmec_flux_t) :: eq
        type(sfl_flux_t) :: sfl
        type(flux_point_t) :: pt
        real(dp), parameter :: twopi = 2*acos(-1.0_dp)
        real(dp) :: rho, tb, zb, jac, bt, bz, lo(2), hi(2), th, ze, t0, t1, bmod
        integer :: ok, k, i, j, u
        call load(path, eq)
        call cpu_time(t0)
        call sfl_flux_init(sfl, eq, SFL_BOOZER, eq%state%nfp, bns, bm, bk, bnt, bnz, ok)
        call cpu_time(t1)
        if (ok /= 0) error stop 'Boozer transform'
        print '(a,f8.2,a,i6)', 'boozer: transform', t1 - t0, ' s, harmonics', sfl%nm
        open(newunit=u, file='boozer.txt', status='replace')
        do k = 1, 3
            rho = sqrt(0.25_dp*k)
            lo = huge(1.0_dp); hi = -huge(1.0_dp)
            do j = 1, 32
                do i = 1, 32
                    tb = twopi*(i - 1)/32; zb = twopi*(j - 1)/(32*eq%state%nfp)
                    call sfl%evaluate(rho, tb, zb, pt)
                    call flux_covariant(pt%xu(1, 1), pt%xu(2, 1), pt%xu(3, 1), &
                        pt%xu(1, 2), pt%xu(2, 2), pt%xu(3, 2), pt%xu(1, 3), &
                        pt%xu(2, 3), pt%xu(3, 3), pt%psi1, pt%iota, 0.0_dp, 0.0_dp, &
                        jac, bt, bz)
                    lo = min(lo, [bt, bz]); hi = max(hi, [bt, bz])
                    bmod = sqrt(pt%psi1*(pt%iota*bt + bz)/jac)*eq%b0
                    call sfl_flux_angles(sfl, rho, tb, zb, th, ze)
                    write(u, '(7es24.15)') rho**2, tb, zb, bmod, jac/(2*rho), th, ze
                end do
            end do
            print '(a,f5.2,a,2es10.2,a,2es12.4)', 'boozer: s', rho**2, &
                ', spread of B_theta, B_zeta over |B_zeta|', (hi - lo)/abs(hi(2)), &
                ', I, G', sfl%surf(:, 1 + nint(rho**2*(bns - 1)))
        end do
        close(u)
    end subroutine boozer_table
end program test_stellarator_benchmarks
