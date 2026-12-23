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
    use milca_ideal_flux, only: flux_space_t, flux_space_init, flux_point_t, &
        flux_energy_terms
    use milca_ideal_dw, only: DW_SOUND
    use milca_ideal_flux_leaves, only: flux_jets_array, flux_force_array
    use milca_ideal_families, only: family_harmonics, family_mode_t, &
        family_lowest, family_near, family_identify
    use milca_resistive_families, only: resistive_modes
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_ideal_mercier, only: mercier_t, flux_mercier
    use milca_local_ballooning, only: ballooning_t, surface_ballooning, &
        resistive_ballooning
    use milca_flux_chart, only: flux_equilibrium_t
    use milca_vacuum_family, only: vacuum_matrix
    use milca_flux_sfl, only: sfl_flux_t, sfl_flux_init, sfl_flux_angles, SFL_BOOZER, &
        SFL_HAMADA
    use milca_ideal_flux_leaves, only: flux_covariant
    implicit none
    real(dp), parameter :: lhd_r0 = 3.9_dp
    ! Family settings: family n0, radial cells uniform in s outside a rigid
    ! core at s = core, extra poloidal numbers mpad on each side of the
    ! resonant window, sidebands |k| <= ksides shifted by k mstep (mstep =
    ! 999: resonant sideband windows), |m| <= mabs, angle grid per field
    ! period, adiabatic index, straight-field-line angle, threshold delta of
    ! the inertia count
    ! in units of omega_A^2 and the expected count (-1: not checked).
    integer :: n0 = 2, cells = 48, mpad = 3, ksides = 1, mstep = 2, mabs = 60, &
        ntheta = 96, nzeta = 16, expect_below = -1
    real(dp) :: core = 0.03_dp, gam = 5.0_dp/3, delta = 1e-4_dp
    logical :: straight = .false.
    ! Unknowns (B^2 D^rho, mu, eta) instead of the densities (Boozer angles).
    logical :: aligned = .false.
    ! Expected lowest Lambda with relative tolerance (0: not checked).
    real(dp) :: expect_lambda = 0, tol = 0.02_dp
    ! The nmodes eigenvalues Lambda nearest to target instead of the lowest one
    ! (0: lowest).
    real(dp) :: target = 0
    ! Resistivity over mu0 v_A r0, v_A = B0/sqrt(mu0 rho) (0: ideal), and the
    ! number of growth rates Gamma = gamma r0/v_A searched next to growth. The
    ! kinematic viscosity over v_A r0 enters with eta > 0 only.
    real(dp) :: eta = 0, viscosity = 0, growth = 0.01_dp
    integer :: nmodes = 1
    ! Mass density relative to that of Lambda, power series in s.
    real(dp) :: density(0:8) = [1, 0, 0, 0, 0, 0, 0, 0, 0]
    ! Conductivity over 1/eta, power series in s.
    real(dp) :: conductivity(0:8) = [1, 0, 0, 0, 0, 0, 0, 0, 0]
    ! Reference radius of B0 and of Lambda = lambda r0^2 (default LHD).
    real(dp) :: r0 = lhd_r0
    ! Chart of the Fourier set: 'vmec' (with straight: PEST), 'boozer' or
    ! 'hamada' over the VMEC angle, nu on bns surfaces with m <= bm, |n| <=
    ! bk nfp from bnt x bnz points per period. Radial cells packed around
    ! the surface iota = pack_iota with density 1 + pack exp(-((s - s0)/
    ! pack_w)^2) + axis/sqrt(s) in s (both 0: uniform in s).
    character(8) :: chart = 'vmec'
    integer :: bns = 101, bm = 24, bk = 4, bnt = 64, bnz = 24
    real(dp) :: pack = 0, pack_iota = 2.0_dp/3, pack_w = 0.04_dp, axis = 0
    ! Explicit Fourier set instead of the windows: rows (n, mlo, mhi), up to
    ! 24, a row of zeros ends the list.
    integer :: rows(3, 24) = 0
    ! Local ballooning: surfaces in s (0 ends the list), field lines per 2 pi,
    ! zeta0 per field period, toroidal turns (half length over pi) and coarse
    ! elements of a line, toroidal mode numbers with eta > 0 (0 ends the list).
    real(dp) :: surfaces(64) = 0
    integer :: nalpha = 16, nzeta0 = 8, points = 1000
    real(dp) :: turns = 10
    integer :: ntor(32) = 0
    ! Free plasma edge on nvt x nvz points per period, with vacuum to infinity or, for
    ! wall > 1, to an ideal wall: the edge with its harmonics m > 0 times wall.
    logical :: free = .false.
    integer :: nvt = 48, nvz = 24
    real(dp) :: wall = 0
    namelist /family/ n0, cells, mpad, ksides, mstep, mabs, ntheta, nzeta, &
        expect_below, core, gam, delta, straight, rows, chart, bns, bm, bk, bnt, &
        bnz, pack, pack_iota, pack_w, axis, aligned, r0, expect_lambda, tol, density, &
        conductivity, &
        target, eta, viscosity, growth, nmodes, surfaces, nalpha, nzeta0, turns, &
        points, ntor, free, nvt, nvz, wall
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

    subroutine load(path, eq)
        character(*), intent(in) :: path
        type(vmec_flux_t), intent(out) :: eq
        character(256) :: reason
        integer :: ok
        call vmec_flux_read(path, r0, eq, ok, reason)
        if (ok /= 0) then
            print '(a)', trim(reason); error stop 'wout file'
        end if
        eq%straight = straight
        eq%density_s = density; eq%conductivity_s = conductivity
    end subroutine load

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

    subroutine select_chart(eq, ch)
        type(vmec_flux_t), intent(in) :: eq
        class(flux_equilibrium_t), allocatable, intent(out) :: ch
        type(sfl_flux_t) :: sfl
        integer :: ok
        select case (trim(chart))
        case ('vmec')
            allocate(ch, source=eq)
        case ('boozer', 'hamada')
            call sfl_flux_init(sfl, eq, merge(SFL_BOOZER, SFL_HAMADA, chart == 'boozer'), &
                eq%state%nfp, bns, bm, bk, bnt, bnz, ok)
            if (ok /= 0) error stop 'Boozer or Hamada transform'
            if (sfl%nres > 0) print '(a,i6,es10.2)', &
                'Hamada resonant harmonics dropped, largest source', sfl%nres, sfl%fres
            allocate(ch, source=sfl)
        case default
            error stop 'chart'
        end select
    end subroutine select_chart

    subroutine ballooning(path)
        ! Largest gamma^2 mu0 rho r0^2/B0^2 of the local ballooning limit on the
        ! surfaces s = surfaces(:), with the field line where it is found.
        character(*), intent(in) :: path
        type(vmec_flux_t) :: eq
        class(flux_equilibrium_t), allocatable :: ch
        type(ballooning_t) :: r
        type(flux_point_t) :: pt
        real(dp), parameter :: pi = acos(-1.0_dp)
        real(dp) :: gamma, error, best(3)
        integer :: k, i, j, ok
        call load(path, eq)
        call select_chart(eq, ch)
        print '(a,2es16.8)', 'ballooning: B0, r0', eq%b0, r0
        do k = 1, size(surfaces)
            if (surfaces(k) <= 0) exit
            call surface_ballooning(ch, sqrt(surfaces(k)), eq%state%nfp, nalpha, nzeta0, &
                turns*pi, points, 1.0_dp, r, ok)
            if (ok /= 0) error stop 'surface_ballooning'
            print '(a,f7.4,2es16.8,es10.2,2f9.4)', 'ballooning: s, gamma^2, balance, '// &
                'error, alpha, zeta0', surfaces(k), r%gamma2*r0**2, r%balance*r0**2, &
                r%error*r0**2, r%alpha, r%zeta0
            if (abs(expect_lambda) > 0) then
                if (abs(-r%gamma2*r0**2/expect_lambda - 1) > tol) &
                    error stop 'gamma^2 differs from the expected value'
            end if
            if (.not. eta > 0) cycle
            ! Growth rate at the toroidal mode numbers ntor on the same lines.
            call ch%evaluate(sqrt(surfaces(k)), 0.0_dp, 0.0_dp, pt)
            do i = 1, size(ntor)
                if (ntor(i) <= 0) exit
                best = 0
                do j = 0, nalpha*nzeta0 - 1
                    call resistive_ballooning(ch, sqrt(surfaces(k)), &
                        2*pi*mod(j, nalpha)/nalpha, &
                        2*pi*(j/nalpha)/(eq%state%nfp*nzeta0), turns*pi, points, 1.0_dp, &
                        ntor(i)/pt%iota, eta*r0/pt%conductivity, viscosity*r0, gamma, error, ok)
                    if (ok /= 0) error stop 'resistive_ballooning'
                    if (gamma > best(1)) best = [gamma*r0, error*r0, real(j, dp)]
                end do
                print '(a,f7.4,i4,es14.6,es10.2,i6)', &
                    'resistive ballooning: s, n, gamma, error, line', surfaces(k), &
                    ntor(i), best(1:2), nint(best(3))
            end do
        end do
    end subroutine ballooning

    subroutine family_study(path)
        ! Lambda = omega^2 rho mu0 R0^2/B0^2 (Nakamura et al. 1995, Sec. II)
        ! is lambda R0^2 of milca_ideal_flux_vmec.
        character(*), intent(in) :: path
        type(vmec_flux_t) :: eq
        type(flux_point_t) :: pt
        type(flux_space_t) :: space
        type(family_mode_t) :: fam
        class(flux_equilibrium_t), allocatable :: ch
        integer, allocatable :: m(:), n(:)
        real(dp), allocatable :: edges(:), share(:)
        complex(dp), allocatable :: vacuum(:, :)
        real(dp) :: ia, ib, skew
        integer :: ok, j, h
        call load(path, eq)
        call select_chart(eq, ch)
        print '(a)', 'family: chart '//trim(chart)
        call eq%evaluate(1e-3_dp, 0.0_dp, 0.0_dp, pt); ia = pt%iota
        call eq%evaluate(1.0_dp, 0.0_dp, 0.0_dp, pt); ib = pt%iota
        if (any(rows(:, 1) /= 0)) then
            allocate(m(0), n(0))
            do h = 1, size(rows, 2)
                if (all(rows(:, h) == 0)) exit
                m = [m, (j, j = rows(2, h), rows(3, h))]
                n = [n, (rows(1, h), j = rows(2, h), rows(3, h))]
            end do
            ok = 0
        else if (mstep == 999) then
            call family_harmonics(eq%state%nfp, n0, ksides, min(ia, ib), max(ia, ib), &
                mpad, mabs, m, n, ok)
        else
            call family_harmonics(eq%state%nfp, n0, ksides, min(ia, ib), max(ia, ib), &
                mpad, mabs, m, n, ok, mstep)
        end if
        if (ok /= 0) error stop 'harmonics'
        edges = packed_edges(eq)
        if (free) then
            if (wall > 0) then
                call vacuum_matrix(ch, eq%state%nfp, m, n, nvt, nvz, 1.0_dp, aligned, &
                    vacuum, skew, ok, wall, flux=eta > 0)
            else
                call vacuum_matrix(ch, eq%state%nfp, m, n, nvt, nvz, 1.0_dp, aligned, &
                    vacuum, skew, ok, flux=eta > 0)
            end if
            if (ok /= 0) error stop 'vacuum'
            print '(a,es10.2)', 'family: free edge, asymmetry of the vacuum matrix', skew
            call flux_space_init(space, edges, 3, m, n, eq%state%nfp, ntheta, nzeta, ok, &
                aligned, eta > 0, viscosity > 0, vacuum)
        else
            call flux_space_init(space, edges, 3, m, n, eq%state%nfp, ntheta, nzeta, ok, &
                aligned, eta > 0, viscosity > 0)
        end if
        if (ok /= 0) error stop 'space'
        print '(a,2f9.4,a,i4,a,i7)', 'family: iota axis, edge', ia, ib, &
            ', harmonics', size(m), ', unknowns', space%ndof
        if (eta > 0) then
            call resistive_study(space, ch)
            return
        end if
        if (target < 0) then
            call near_study(space, ch)
            return
        end if
        call family_lowest(space, ch, gam, 1.0_dp, delta/r0**2, fam)
        print '(a,i3,a,i5)', 'family: n0', n0, ', eigenvalues below -delta', fam%below
        if (expect_below >= 0 .and. fam%below /= expect_below) &
            error stop 'unexpected inertia count'
        if (abs(expect_lambda) > 0) then
            if (fam%status == 1) error stop 'lowest eigenvalue not found'
            if (abs(fam%lambda*r0**2/expect_lambda - 1) > tol) &
                error stop 'unexpected lowest eigenvalue'
        end if
        if (fam%status == 2) print '(a,es12.4)', &
            'family: lowest Lambda by inertia bisection', fam%lambda*r0**2
        if (fam%status /= 0) then
            ! Lanczos does not converge on a cluster near zero; the inertia
            ! count above still holds.
            if (fam%status /= 2) print '(a)', 'family: lowest eigenvalue not found'
            if (fam%below < 0) error stop 'family'
            return
        end if
        allocate(share(size(m)))
        call family_identify(space, ch, fam, share)
        print '(a,es12.4,a,2i4,a,f6.3,a,f7.4)', 'family: lowest Lambda', &
            fam%lambda*r0**2, ', dominant (m, n)', fam%m_dom, fam%n_dom, &
            ', share', fam%share, ', resonant rho', fam%rho_res
        do h = 1, size(m)
            if (share(h) > 0.05_dp) print '(a,2i4,f8.4)', '  (m, n), share', m(h), &
                n(h), share(h)
        end do
        ! K(gamma) = K(0) + gamma K_p with K_p >= 0 (the sound term), so the
        ! Rayleigh quotient of this mode at gamma' bounds the lowest
        ! eigenvalue there from above: Lambda + (gamma' - gamma) S.
        block
            real(dp) :: terms(5), total
            call flux_energy_terms(space, ch, 1.0_dp, 1.0_dp, fam%x, terms, total, ok)
            if (ok == 0) print '(a,es12.4)', &
                'family: sound term S = int p |div xi|^2 per unit gamma, in Lambda units', &
                terms(DW_SOUND)*r0**2
        end block
    end subroutine family_study

    subroutine near_study(space, ch)
        ! The nmodes eigenvalues nearest to target with the joint share of the
        ! dominant harmonic and its complex conjugate.
        type(flux_space_t), intent(in) :: space
        class(flux_equilibrium_t), intent(in) :: ch
        type(family_mode_t) :: modes(nmodes)
        real(dp) :: share(space%nh), both
        integer :: k
        call family_near(space, ch, gam, 1.0_dp, target/r0**2, modes)
        if (any(modes%status /= 0)) error stop 'eigenvalues near target not found'
        print '(a,i5)', 'family: eigenvalues below target', modes(1)%below
        do k = 1, nmodes
            call family_identify(space, ch, modes(k), share)
            both = sum(share, mask=abs(space%m) == abs(modes(k)%m_dom) .and. &
                abs(space%n) == abs(modes(k)%n_dom) .and. &
                space%m*space%n*modes(k)%m_dom*modes(k)%n_dom >= 0)
            print '(a,es12.4,a,2i4,a,f6.3)', 'family: Lambda', modes(k)%lambda*r0**2, &
                ', dominant (m, n)', modes(k)%m_dom, modes(k)%n_dom, ', share', both
        end do
    end subroutine near_study

    subroutine resistive_study(space, ch)
        ! gamma r0/v_A of the growth rates nearest to growth, and the harmonics
        ! of their radial displacement.
        type(flux_space_t), intent(in) :: space
        class(flux_equilibrium_t), intent(in) :: ch
        type(family_mode_t) :: fam
        complex(dp) :: rates(nmodes)
        complex(dp), allocatable :: x(:, :)
        real(dp) :: residual(nmodes), share(space%nh)
        integer :: ok, k, h
        allocate(x(space%ndof, nmodes))
        call resistive_modes(space, ch, gam, 1.0_dp, eta*r0, cmplx(growth/r0, 0, dp), &
            rates, x, residual, ok, viscosity*r0)
        if (ok /= 0) error stop 'resistive growth rate not found'
        do k = 1, nmodes
            fam%x = x(:, k)
            call family_identify(space, ch, fam, share)
            print '(a,2es13.5,a,es8.1,a,2i4,a,f6.3,a,f7.4)', 'family: Gamma', rates(k)*r0, &
                ', residual', residual(k), ', dominant (m, n)', fam%m_dom, fam%n_dom, &
                ', share', fam%share, ', resonant rho', fam%rho_res
            do h = 1, space%nh
                if (share(h) > 0.05_dp) print '(a,2i4,f8.4)', '  (m, n), share', &
                    space%m(h), space%n(h), share(h)
            end do
        end do
    end subroutine resistive_study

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

    function packed_edges(eq) result(edges)
        ! Cell edges in rho: equal shares of int (1 + pack exp(-((s - s0)/
        ! pack_w)^2) + axis/sqrt(s)) ds on [core, 1], s0 where iota = pack_iota
        ! (bisection).
        type(vmec_flux_t), intent(in) :: eq
        real(dp), allocatable :: edges(:)
        integer, parameter :: nf = 20000
        real(dp) :: sf(0:nf), cum(0:nf), s0, lo, hi, target, fl
        type(flux_point_t) :: pt
        integer :: j, i
        s0 = 0.5_dp
        if (pack > 0) then
            lo = core; hi = 1
            call eq%evaluate(sqrt(lo), 0.0_dp, 0.0_dp, pt); fl = pt%iota - pack_iota
            do j = 1, 60
                s0 = (lo + hi)/2
                call eq%evaluate(sqrt(s0), 0.0_dp, 0.0_dp, pt)
                if ((pt%iota - pack_iota)*fl > 0) then
                    lo = s0
                else
                    hi = s0
                end if
            end do
            print '(a,f8.5)', 'family: cells packed at s', s0
        end if
        sf = [(core + (1 - core)*real(i, dp)/nf, i = 0, nf)]
        cum(0) = 0
        do i = 1, nf
            cum(i) = cum(i - 1) + (sf(i) - sf(i - 1))*(1 + pack*exp(-(((sf(i) &
                + sf(i - 1))/2 - s0)/pack_w)**2) + axis/sqrt((sf(i) + sf(i - 1))/2))
        end do
        allocate(edges(0:cells))
        i = 1
        do j = 0, cells
            target = cum(nf)*j/cells
            do while (i < nf .and. cum(i) < target)
                i = i + 1
            end do
            edges(j) = sqrt(sf(i - 1) + (sf(i) - sf(i - 1))*(target - cum(i - 1)) &
                /(cum(i) - cum(i - 1)))
        end do
        edges(0) = sqrt(core); edges(cells) = 1
    end function packed_edges
end program test_stellarator_benchmarks
