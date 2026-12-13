program test_toroidal_benchmarks
    ! Published toroidal benchmarks on the
    ! flux-coordinate oracle (milca_ideal_flux_tokamak, milca_ideal_flux).
    !
    ! Solov'ev cases: fixed-boundary Solov'ev tori of Kerner et al. (1998), Table 2,
    ! with the equilibrium of Gruber et al. (1981), Eqs. (2.7)-(2.8), b = 0:
    !   psi = (psi_s/a^2) [(X^2 - 1)^2/4 + X^2 Z^2/E^2],  T = 1,
    ! in units of the axis radius (R = 1) and the vacuum field there (B0 = 1),
    ! mu0 = rho = 1, gamma = 5/3. psi = psi_s is the plasma boundary and the
    ! wall. Near the axis psi = (psi_s/a^2)(x^2 + Z^2/E^2), so
    ! q0 = E a^2/(2 psi_s). Delta* psi = 2 (psi_s/a^2)(1 + 1/E^2) X^2 fixes
    ! -p' = 2 (psi_s/a^2)(1 + 1/E^2) with p = 0 on the wall; F F' = 0 is the
    ! beta_p = 1 of Kerner et al. (1998), p. 286. Kerner's (5.1) with rho(0) = R(0) = B0(0) =
    ! 1 gives lambda_hat = sqrt(-omega^2).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortsparse, only: csc_z_t, fortsparse_status_t, FORTSPARSE_OK, &
        FORTSPARSE_ORDER_NATURAL
    use milca_vacuum_surfaces, only: psi_grid_t, psi_grid_init, angle_pest, &
        angle_hamada, eqdsk_read, profiles_of_psin
    use milca_ideal_flux, only: flux_space_t, flux_space_init, flux_assemble, &
        flux_point_t, flux_energy_terms
    use milca_s0_spectrum, only: s0_pencil_t, s0_report_t, s0_prepare, s0_solve
    use fortnum_eigen, only: eigen_options_t, EIGEN_OK, EIGEN_NEAREST
    use milca_ideal_flux_tokamak, only: tokamak_chart_t, tokamak_chart_init
    use milca_ideal_flux, only: flux_equilibrium_t
    use milca_ideal_flux_leaves, only: flux_jets_array
    use circular_gs_chart, only: circular_gs_t, circular_gs_solve, &
        circular_gs_field, gs_chart_t, gs_chart_init, gs_chart_position, cheb_eval
    implicit none
    character(32) :: mode
    ! Aspect ratio R0/a of the internal-kink tori (Kerner et al. 1998, Sect. 5).
    real(dp), parameter :: aspect_kink = 10
    mode = 'all'
    if (command_argument_count() > 0) call get_command_argument(1, mode)
    select case (trim(mode))
    case ('solovev_1')
        call solovev(1)
    case ('solovev_2')
        call solovev(2)
    case ('solovev_3')
        call solovev(3)
    case ('energy_balance')
        call energy_balance()
    case ('internal_kink_q0_limit')
        call internal_kink_q0_limit()
    case ('internal_kink_q1_radius')
        call internal_kink_q1_radius()
    case ('eqdsk')
        call eqdsk_case()
    case ('all')
        call solovev(1); call solovev(2); call solovev(3); call energy_balance()
    case default
        error stop 'unknown case'
    end select
    print '(a)', 'PASS toroidal benchmarks ('//trim(mode)//')'
contains

    subroutine eqdsk_case()
        ! Fixed-boundary n spectrum of a G-EQDSK equilibrium (SI units) with
        ! the wall on the surface psin, for comparison with DCON on the same
        ! file (benchmarks/tokamak-dcon). Arguments: the file, then key=value
        ! items psin (0.8), n (1), mlo, mhi (window of m resonant for n > 0,
        ! default -4, 12), cells (48), gam (0), pack (0: uniform cells;
        ! otherwise the width ratio of cells packed at q = pack_q, default 1),
        ! delta (1e-4), lowest (1: also the lowest eigenvalue and its
        ! harmonics), the chart resolution chart_m (24), chart_knots (24),
        ! chart_surfaces (96), and checks: expect_count (the count) and
        ! expect (the lowest eigenvalue, to 1e-3 relative). Uniform mass
        ! density 1 kg/m^3; eigenvalues in units of omega_A^2 =
        ! B0^2/(mu0 R0^2), B0 = |F|/R and R0 = R on the axis. count is the
        ! number of eigenvalues below -delta omega_A^2 (Sylvester inertia of
        ! K + delta omega_A^2 M).
        real(dp), parameter :: mu0 = 4e-7_dp*acos(-1.0_dp)
        character(256) :: path, item
        type(psi_grid_t) :: g
        type(tokamak_chart_t) :: chart
        type(flux_point_t) :: pt
        type(flux_space_t) :: sp
        type(csc_z_t) :: stiffness, mass
        type(fortsparse_status_t) :: fstat
        type(s0_pencil_t) :: pencil
        type(s0_report_t) :: report
        type(eigen_options_t) :: options
        complex(dp), allocatable :: start(:), vectors(:, :), omega2(:)
        real(dp), allocatable :: residuals(:), edges(:), share(:)
        real(dp) :: psin, gam, packing, pack_q, delta, f, df, p, dp_, wa2, q0, qw, &
            rho1, lo, hi, shift, lam, expect
        integer :: n, mlo, mhi, cells, lowest, i, j, ok, nsign, k, h, chart_m, &
            chart_knots, chart_surfaces, expect_count
        call get_command_argument(2, path)
        psin = 0.8_dp; n = 1; mlo = -4; mhi = 12; cells = 48; gam = 0
        packing = 0; pack_q = 1; delta = 1e-4_dp; lowest = 1
        chart_m = 24; chart_knots = 24; chart_surfaces = 96
        expect = 0; expect_count = -1
        do i = 3, command_argument_count()
            call get_command_argument(i, item)
            k = index(item, '=')
            select case (item(:k - 1))
            case ('psin'); read (item(k + 1:), *) psin
            case ('n'); read (item(k + 1:), *) n
            case ('mlo'); read (item(k + 1:), *) mlo
            case ('mhi'); read (item(k + 1:), *) mhi
            case ('cells'); read (item(k + 1:), *) cells
            case ('gam'); read (item(k + 1:), *) gam
            case ('pack'); read (item(k + 1:), *) packing
            case ('pack_q'); read (item(k + 1:), *) pack_q
            case ('delta'); read (item(k + 1:), *) delta
            case ('lowest'); read (item(k + 1:), *) lowest
            case ('chart_m'); read (item(k + 1:), *) chart_m
            case ('chart_knots'); read (item(k + 1:), *) chart_knots
            case ('chart_surfaces'); read (item(k + 1:), *) chart_surfaces
            case ('expect'); read (item(k + 1:), *) expect
            case ('expect_count'); read (item(k + 1:), *) expect_count
            case default; error stop 'eqdsk: unknown key'
            end select
        end do
        call eqdsk_read(trim(path), g, ok)
        if (ok /= 0) error stop 'eqdsk: read'
        call tokamak_chart_init(chart, g, psin, angle_pest, chart_m, chart_knots, &
            chart_surfaces, 512, &
            1.0_dp, ok)
        if (ok /= 0) error stop 'eqdsk: chart'
        call profiles_of_psin(g, 0.0_dp, f, df, p, dp_)
        wa2 = (f/g%r_axis)**2/(mu0*g%r_axis**2)
        call chart%evaluate(1e-3_dp, 0.0_dp, 0.0_dp, pt); q0 = abs(1/pt%iota)
        call chart%evaluate(1.0_dp, 0.0_dp, 0.0_dp, pt); qw = abs(1/pt%iota)
        print '(a,f9.5,a,f9.5,a,f6.3)', 'eqdsk: q(0)', q0, ' q(wall)', qw, &
            ' psin(wall)', psin
        lam = force_residual(chart, mu0)
        print '(a,es10.2)', 'eqdsk: force residual max|j x B - grad p|/max|grad p|', lam
        ! Resonant harmonics of n > 0 have m > 0 (sign of iota in the chart).
        nsign = -nint(chart%iota_sign)*n
        if (packing > 0) then
            lo = 1e-3_dp; hi = 1
            if ((q0 - pack_q)*(qw - pack_q) > 0) error stop 'eqdsk: pack_q outside'
            do j = 1, 60
                rho1 = (lo + hi)/2
                call chart%evaluate(rho1, 0.0_dp, 0.0_dp, pt)
                if ((abs(1/pt%iota) - pack_q)*(q0 - pack_q) > 0) then
                    lo = rho1
                else
                    hi = rho1
                end if
            end do
            edges = packed_edges(cells, rho1, packing)
            print '(a,f8.5,a,f6.1)', 'eqdsk: cells packed at rho', rho1, ' ratio', packing
        else
            edges = [(real(j, dp)/cells, j = 0, cells)]
        end if
        call flux_space_init(sp, edges, 3, [(j, j = mlo, mhi)], &
            [(nsign, j = mlo, mhi)], 1, 4*max(abs(mlo), abs(mhi)) + 16, 1, ok)
        if (ok /= 0) error stop 'eqdsk: space'
        call flux_assemble(sp, chart, gam, mu0, stiffness, mass, fstat)
        if (fstat%code /= FORTSPARSE_OK) error stop 'eqdsk: assembly'
        call s0_prepare(pencil, stiffness, mass, cmplx(-delta*wa2, 0, dp), report, &
            FORTSPARSE_ORDER_NATURAL)
        print '(a,i0,a,i0,a,i0,a,f5.2,a,i0,a,es9.2)', 'eqdsk: n ', n, ' m ', mlo, &
            '..', mhi, ' gamma ', gam, ' cells ', cells, ' count below -', delta
        print '(a,i0)', 'eqdsk: count ', report%below
        if (expect_count >= 0 .and. report%below /= expect_count) &
            error stop 'eqdsk: count differs from expect_count'
        if (lowest == 0 .or. report%below == 0) return
        ! Lowest eigenvalue: bracket by doubling, bisect on the inertia to
        ! 1e-4 relative, then the eigenvector nearest the bracket.
        hi = -delta*wa2; lo = 2*hi
        do
            call s0_prepare(pencil, stiffness, mass, cmplx(lo, 0, dp), report, &
                FORTSPARSE_ORDER_NATURAL)
            if (report%below == 0) exit
            hi = lo; lo = 2*lo
        end do
        do while (hi - lo > 1e-4_dp*abs(hi))
            shift = (lo + hi)/2
            call s0_prepare(pencil, stiffness, mass, cmplx(shift, 0, dp), report, &
                FORTSPARSE_ORDER_NATURAL)
            if (report%below == 0) then
                lo = shift
            else
                hi = shift
            end if
        end do
        lam = (lo + hi)/(2*wa2)
        print '(a,es14.6)', 'eqdsk: lowest by inertia omega^2/omega_A^2 ', lam
        if (expect /= 0 .and. abs(lam/expect - 1) > 1e-3_dp) &
            error stop 'eqdsk: lowest eigenvalue differs from expect'
        call s0_prepare(pencil, stiffness, mass, cmplx(1.01_dp*lo, 0, dp), &
            report, FORTSPARSE_ORDER_NATURAL)
        allocate(start(sp%ndof), vectors(sp%ndof, 1), omega2(1), residuals(1))
        do j = 1, sp%ndof
            start(j) = cmplx(sin(1.3_dp*j), cos(0.7_dp*j), dp)
        end do
        options%max_basis = 24; options%max_restarts = 60
        options%which = EIGEN_NEAREST
        call s0_solve(pencil, start, 1e-10_dp, options, omega2, vectors, &
            residuals, report)
        if (report%status /= EIGEN_OK) then
            print '(a)', 'eqdsk: eigenvector not converged'
            return
        end if
        lam = real(omega2(1))/wa2
        ! Share of each harmonic in the radial density D^rho.
        allocate(share(sp%nh))
        do h = 1, sp%nh
            share(h) = sum(abs(vectors(pack(sp%radial_dof(:, h), &
                sp%radial_dof(:, h) > 0), 1))**2)
        end do
        share = share/sum(share)
        h = maxloc(share, 1)
        print '(a,es14.6,a,i0,a,f6.3)', 'eqdsk: lowest omega^2/omega_A^2 ', lam, &
            ' dominant m ', sp%m(h), ' share ', share(h)
    end subroutine eqdsk_case

    real(dp) function force_residual(chart, mu) result(errf)
        ! Largest |curl B x B/mu - grad p| over the largest |grad p| of the
        ! chart on rho = 0.05..0.95, 16 angles.
        class(flux_equilibrium_t), intent(in) :: chart
        real(dp), intent(in) :: mu
        type(flux_point_t) :: pt
        real(dp) :: jac, b(3), g(3, 3), q(3), t(12, 12), cur(3), force(3), fmax, &
            gpmax, where(2)
        integer :: i, j
        fmax = 0; gpmax = 0
        do i = 1, 19
            do j = 1, 16
                call chart%evaluate(0.05_dp*i, 0.4_dp*j, 0.0_dp, pt)
                call flux_jets_array(pt%xu, pt%xuu, pt%psi1, pt%psi2, pt%iota, &
                    pt%iota1, pt%pp, pt%lam, jac, b, g, q, t)
                cur = [g(3, 2) - g(2, 3), g(1, 3) - g(3, 1), g(2, 1) - g(1, 2)]/mu
                force = [cur(2)*b(3) - cur(3)*b(2), cur(3)*b(1) - cur(1)*b(3), &
                    cur(1)*b(2) - cur(2)*b(1)] - q
                if (norm2(force) > fmax) where = [0.05_dp*i, 0.4_dp*j]
                fmax = max(fmax, norm2(force)); gpmax = max(gpmax, norm2(q))
            end do
        end do
        errf = fmax/gpmax
        print '(a,2f6.2)', 'eqdsk: largest force residual at rho, theta', where
    end function force_residual

    subroutine solovev(case_id)
        ! Kerner et al. (1998), Table 2; Table 1 for q(1) and (lambda_hat
        ! q(1))^2; ERATO, MARS and TERPSICHORE of Fu et al. (1992), Table I
        ! (Eq. 12, R0/a = 3, omega_A = V_A/R0, TERPSICHORE extrapolated to
        ! zero mesh). Tolerance 1 % of the published value, for Fu et al. of
        ! the mean of the three codes (code spread, Kerner et al. p. 287); the
        ! numerical uncertainty, the change between the two finest radial
        ! levels (record 24, 32, 48 cells) plus the change from widening the
        ! harmonic window at 32 cells, must stay below a third of it.
        integer, intent(in) :: case_id
        integer, parameter :: ns(3) = [2, 2, 3], cells(3) = [24, 32, 48]
        real(dp), parameter :: qs(3) = [0.3_dp, 0.7_dp, 0.75_dp], &
            es(3) = [2.0_dp, 2.0_dp, 1.0_dp], &
            published(3) = [1.255_dp, 0.284_dp, 0.05384_dp], &
            q1_published(3) = [0.522_dp, 1.219_dp, 0.0_dp], &
            table1(3) = [0.429_dp, 0.12_dp, 0.0_dp]
        ! Fu et al. (1992), Table I: ERATO, MARS, TERPSICHORE per case.
        real(dp), parameter :: three_codes(3, 3) = reshape([1.26_dp, 1.26_dp, &
            1.25_dp, 0.284_dp, 0.284_dp, 0.284_dp, 0.0541_dp, 0.0533_dp, &
            0.0538_dp], [3, 3])
        character(11), parameter :: code_names(3) = [character(11) :: 'ERATO', &
            'MARS', 'TERPSICHORE']
        type(tokamak_chart_t) :: chart
        type(flux_point_t) :: pt
        real(dp) :: lam(4), hat(4), q0, q1, best, spread, other
        integer :: level, code
        call solovev_chart(1.0_dp/3, es(case_id), qs(case_id), 241, chart)
        call chart%evaluate(1e-3_dp, 0.0_dp, 0.0_dp, pt); q0 = abs(1/pt%iota)
        call chart%evaluate(1.0_dp, 0.0_dp, 0.0_dp, pt); q1 = abs(1/pt%iota)
        print '(a,i2,a,2f10.6)', 'Solov''ev case', case_id, ': q(0), q(1)', q0, q1
        if (abs(q0/qs(case_id) - 1) > 1e-4_dp) error stop 'Solov''ev: q(0)'
        ! iota < 0 in this chart: the resonant harmonics of n > 0 have m > 0.
        do level = 1, 3
            call lowest(chart, ns(case_id), cells(level), -12, 40, lam(level))
        end do
        call lowest(chart, ns(case_id), 32, -16, 52, lam(4))
        hat = sqrt(max(-lam, 0.0_dp))
        print '(a,4f12.8)', 'Solov''ev: lambda_hat at N = 24, 32, 48; N = 32 wide window', hat
        best = hat(3)
        spread = abs(hat(3) - hat(2)) + abs(hat(4) - hat(2))
        print '(a,f12.8,a,f10.6,a,es10.2)', 'Solov''ev: lambda_hat', best, ' published', &
            published(case_id), ' relative deviation', best/published(case_id) - 1
        print '(a,es10.2)', 'Solov''ev: numerical uncertainty (relative)', spread/best
        if (spread > published(case_id)*0.01_dp/3) error stop 'Solov''ev: not converged'
        if (abs(best/published(case_id) - 1) > 0.01_dp) error stop 'Solov''ev: lambda_hat'
        ! The three codes are references whose spread (up to 0.75 %) sets
        ! the tolerance: 1 % of their mean.
        do code = 1, 3
            print '(a,a11,f10.6,a,es10.2)', 'Solov''ev: Fu et al. Table I ', &
                code_names(code), three_codes(code, case_id), ' relative deviation', &
                best/three_codes(code, case_id) - 1
        end do
        print '(a,f10.6,a,es10.2)', 'Solov''ev: Fu et al. Table I mean', &
            sum(three_codes(:, case_id))/3, ' relative deviation', &
            3*best/sum(three_codes(:, case_id)) - 1
        if (abs(3*best/sum(three_codes(:, case_id)) - 1) > 0.01_dp) &
            error stop 'Solov''ev: Fu et al. Table I'
        if (q1_published(case_id) > 0) then
            print '(a,2f10.5,a,2f10.5)', 'Solov''ev: q(1)', q1, q1_published(case_id), &
                '  (lambda_hat q(1))^2', (best*q1)**2, table1(case_id)
            if (abs(q1/q1_published(case_id) - 1) > 0.01_dp) error stop 'Solov''ev: q(1)'
            if (abs((best*q1)**2/table1(case_id) - 1) > 0.01_dp) &
                error stop 'Solov''ev: Table 1'
        end if
        if (case_id == 1) then
            ! ERATO 14 x 15 (Gruber et al. 1981 Sect. 11.1): omega^2 = -1.5883, a discrete
            ! value above the exact Gamma^2 (Gruber et al. 1981 p. 357).
            print '(a,es14.6)', 'Solov''ev: ERATO 14 x 15 bound -1.5883, found', lam(3)
            if (lam(3) < -1.5883_dp) error stop 'Solov''ev: below the ERATO bound'
        end if
        if (case_id == 2) then
            ! n -> -n with m -> -m gives the same spectrum.
            call lowest(chart, -ns(case_id), 24, -40, 12, other)
            print '(a,2es18.10)', 'symmetry: lowest for n, -n', lam(1), other
            if (abs(other/lam(1) - 1) > 1e-9_dp) error stop 'n and -n differ'
        end if
    end subroutine solovev

    subroutine solovev_chart(a, e, qaxis, nr, chart, angle)
        ! The grid extends to psi_s/0.8 so that the chart edge psin = 0.8 is
        ! the plasma boundary psi = psi_s.
        real(dp), intent(in) :: a, e, qaxis
        integer, intent(in) :: nr
        type(tokamak_chart_t), intent(out) :: chart
        integer, intent(in), optional :: angle
        integer, parameter :: nf = 101
        real(dp), parameter :: psin_wall = 0.8_dp
        type(psi_grid_t) :: g
        real(dp), allocatable :: psirz(:, :)
        real(dp) :: fpol(nf), pres(nf), psis, c, x, z, xl, xr, zh, psie
        integer :: i, j, nz, status
        psis = e*a*a/(2*qaxis)
        c = psis/a**2
        psie = psis/psin_wall
        xl = sqrt(max(1 - 2.4_dp*a, 0.05_dp)); xr = sqrt(1 + 2.4_dp*a)
        zh = 1.3_dp*e*a
        nz = nint(nr*2*zh/(xr - xl))
        allocate(psirz(nr, nz))
        do j = 1, nz
            z = -zh + 2*zh*(j - 1)/(nz - 1)
            do i = 1, nr
                x = xl + (xr - xl)*(i - 1)/(nr - 1)
                psirz(i, j) = c*((x*x - 1)**2/4 + x*x*z*z/e**2)
            end do
        end do
        fpol = 1
        ! -p'(psi) = 2 c (1 + 1/E^2), p = 0 on psi = psi_s.
        do i = 1, nf
            pres(i) = 2*c*(1 + 1/e**2)*(psis - psie*real(i - 1, dp)/(nf - 1))
        end do
        call psi_grid_init(g, psirz, xl, xr - xl, 0.0_dp, 2*zh, 1.0_dp, 0.0_dp, &
            psie, 1.0_dp, fpol, status, pres)
        if (status /= 0) error stop 'Solovev grid'
        if (present(angle)) then
            call tokamak_chart_init(chart, g, psin_wall, angle, 24, 24, 96, 512, &
                1.0_dp, status)
        else
            call tokamak_chart_init(chart, g, psin_wall, angle_pest, 24, 24, 96, &
                512, 1.0_dp, status)
        end if
        if (status /= 0) error stop 'Solovev chart'
    end subroutine solovev_chart

    subroutine lowest(chart, n, ne, mlo, mhi, lam, space, x)
        ! Lowest eigenvalue: lower the shift until no eigenvalue lies below it
        ! (Sylvester inertia of the LDL^H factor), then the nearest eigenvalue.
        class(flux_equilibrium_t), intent(in) :: chart
        integer, intent(in) :: n, ne, mlo, mhi
        real(dp), intent(out) :: lam
        type(flux_space_t), intent(out), optional :: space
        complex(dp), allocatable, intent(out), optional :: x(:)
        real(dp), allocatable :: edges(:)
        integer :: j
        edges = [(real(j, dp)/ne, j = 0, ne)]
        call lowest_on(chart, n, edges, mlo, mhi, 5.0_dp/3, lam, space, x)
    end subroutine lowest

    subroutine lowest_on(chart, n, edges, mlo, mhi, gam, lam, space, x, shift0, &
            negatives, bisect, ordering)
        ! shift0: first trial shift (default -1e-3); negatives: number of
        ! negative eigenvalues (inertia at shift 0); bisect: the lowest
        ! eigenvalue by bisection on the Sylvester inertia, to bisect relative
        ! to its value, without the eigensolver (no eigenvector); ordering:
        ! fill-reducing ordering of the shifted factor (default: the
        ! backend's; natural suits meshes packed at one surface).
        class(flux_equilibrium_t), intent(in) :: chart
        integer, intent(in) :: n, mlo, mhi
        real(dp), intent(in) :: edges(0:), gam
        real(dp), intent(out) :: lam
        type(flux_space_t), intent(out), optional :: space
        complex(dp), allocatable, intent(out), optional :: x(:)
        real(dp), intent(in), optional :: shift0
        integer, intent(out), optional :: negatives
        real(dp), intent(in), optional :: bisect
        integer, intent(in), optional :: ordering
        real(dp) :: lo, hi, mid
        type(flux_space_t) :: sp
        type(csc_z_t) :: stiffness, mass
        type(fortsparse_status_t) :: status
        type(s0_pencil_t) :: pencil
        type(s0_report_t) :: report
        type(eigen_options_t) :: options
        complex(dp), allocatable :: start(:), vectors(:, :), omega2(:)
        real(dp), allocatable :: residuals(:)
        real(dp) :: shift
        integer :: ok, j
        call flux_space_init(sp, edges, 3, [(j, j = mlo, mhi)], &
            [(n, j = mlo, mhi)], 1, 4*max(abs(mlo), abs(mhi)) + 16, 1, ok)
        if (ok /= 0) error stop 'flux space'
        call flux_assemble(sp, chart, gam, 1.0_dp, stiffness, mass, status)
        if (status%code /= FORTSPARSE_OK) error stop 'assembly'
        if (present(negatives)) then
            call s0_prepare(pencil, stiffness, mass, (0.0_dp, 0.0_dp), report, &
                ordering)
            negatives = report%below
        end if
        shift = -1e-3_dp
        if (present(shift0)) shift = shift0
        do
            call s0_prepare(pencil, stiffness, mass, cmplx(shift, 0, dp), report, &
                ordering)
            if (report%below == 0) exit
            shift = 2*shift
        end do
        if (present(bisect)) then
            ! The lowest eigenvalue lies in (shift, shift/2] when shift/2 had
            ! one below it; inertia bisection narrows the bracket to bisect
            ! relative. The Krylov residual test cannot resolve eigenvalues
            ! this close to zero next to the fast branch.
            if (shift == merge(shift0, -1e-3_dp, present(shift0))) then
                lam = huge(1.0_dp)
                if (present(space)) space = sp
                return
            end if
            lo = shift; hi = shift/2
            do while (hi - lo > bisect*abs(hi))
                mid = (lo + hi)/2
                call s0_prepare(pencil, stiffness, mass, cmplx(mid, 0, dp), report, &
                    ordering)
                if (report%below == 0) then
                    lo = mid
                else
                    hi = mid
                end if
            end do
            lam = (lo + hi)/2
            if (present(space)) space = sp
            return
        end if
        allocate(start(sp%ndof), vectors(sp%ndof, 1), omega2(1), residuals(1))
        do j = 1, sp%ndof
            start(j) = cmplx(sin(1.3_dp*j), cos(0.7_dp*j), dp)
        end do
        options%max_basis = 24; options%max_restarts = 60
        options%which = EIGEN_NEAREST
        call s0_solve(pencil, start, 1e-10_dp, options, omega2, vectors, &
            residuals, report)
        if (report%status /= EIGEN_OK) error stop 'eigensolver'
        ! Real spectrum of the Hermitian pencil.
        if (abs(aimag(omega2(1))) > 1e-10_dp*abs(omega2(1))) error stop 'complex eigenvalue'
        lam = real(omega2(1))
        if (present(space)) space = sp
        if (present(x)) then
            ! Kinetic-energy normalisation x^H M x = 1 (M is twice W_K).
            x = vectors(:, 1)/sqrt(real(dot_product(vectors(:, 1), &
                apply(mass, vectors(:, 1)))))
            print '(a,2es18.10)', '  omega^2, x^H K x with x^H M x = 1', lam, &
                real(dot_product(x, apply(stiffness, x)))
            if (abs(real(dot_product(x, apply(stiffness, x))) - lam) > &
                1e-8_dp*abs(lam)) error stop 'Rayleigh quotient'
        end if
    end subroutine lowest_on

    subroutine energy_balance()
        ! Energy balance of a computed eigenfunction (Puchmayr 2024, Sect. 4.1,
        ! Table 4.1) on the unstable n = 2 mode of the second Solov'ev case
        ! (compressible, gamma = 5/3), in the PEST and Hamada angles at 16 and
        ! 24 cells. With x^H M x = 1 (unit kinetic energy), the Eulerian
        ! value of 2 delta W equals omega^2; the five intuitive terms sum to it
        ! up to the discretization (the identity integrates by parts), and
        ! each term is a physical integral, the same in both charts.
        integer, parameter :: angles(2) = [angle_pest, angle_hamada]
        character(6), parameter :: names(2) = ['PEST  ', 'Hamada']
        type(tokamak_chart_t) :: chart
        type(flux_space_t) :: space
        complex(dp), allocatable :: x(:)
        real(dp) :: lam(2, 2), terms(5, 2, 2), total(2, 2), gap(2, 2), chart_dev
        integer :: ia, level, ok
        do ia = 1, 2
            call solovev_chart(1.0_dp/3, 2.0_dp, 0.7_dp, 241, chart, angles(ia))
            do level = 1, 2
                call lowest(chart, 2, 8*(level + 1), -12, 40, lam(level, ia), &
                    space, x)
                call flux_energy_terms(space, chart, 5.0_dp/3, 1.0_dp, x, &
                    terms(:, level, ia), total(level, ia), ok)
                if (ok /= 0) error stop 'energy balance: energy terms'
                gap(level, ia) = abs(sum(terms(:, level, ia)) - total(level, ia)) &
                    /abs(total(level, ia))
                print '(a,a,i3,a,es14.6,a,5es11.3,a,es9.2)', names(ia), ' N', &
                    8*(level + 1), ' 2dW', total(level, ia), ' terms', &
                    terms(:, level, ia), ' (sum - 2dW)/2dW', gap(level, ia)
                if (abs(total(level, ia) - lam(level, ia)) > 1e-8_dp*abs(lam(level, ia))) &
                    error stop 'energy balance: delta W differs from omega^2'
            end do
        end do
        chart_dev = maxval(abs(terms(:, 2, 1) - terms(:, 2, 2)))/abs(total(2, 1))
        print '(a,es10.2)', 'energy balance: largest term difference PEST - Hamada / 2dW', &
            chart_dev
        ! Exact up to discretization; checked at a third of 1 % (the spread of
        ! the converged columns of Puchmayr's Table 4.1) on both levels. The gap does not
        ! fall with the radial mesh (7e-7 PEST, 1e-9 Hamada): it is set by the
        ! chart's equilibrium accuracy, not by the elements.
        if (any(gap > 1e-2_dp/3)) error stop 'energy balance: terms do not sum to delta W'
        if (chart_dev > 1e-2_dp/3) error stop 'energy balance: terms depend on the chart'
    end subroutine energy_balance

    subroutine kerner_case(q0, b, chart, beta, rho1, status)
        ! Circular torus of Kerner et al. (1998), Sect. 5, Eq. (5.2), at
        ! R0/a = 10: p = p0 (1 - psibar) and toroidal current density
        ! ~ 1 - psibar at R = R0 (circular_gs_chart: FF' = -k (c0 - psibar)
        ! with c0 = 1 - b R0^2, so that the p' R^2 part makes j(R0) ~ 1 -
        ! psibar; the surface average <j> differs from it at O(b r^2)).
        ! q(0) = q0, b = p0/k sets beta_p. beta: Eq. (5.3) on the q = 1
        ! surface (ker98_betap); rho1 = sqrt(psibar) there, the abscissa of
        ! Kerner's Fig. 5.
        real(dp), intent(in) :: q0, b
        type(gs_chart_t), intent(out) :: chart
        real(dp), intent(out) :: beta, rho1
        integer, intent(out) :: status
        type(circular_gs_t) :: gs
        gs%r0 = aspect_kink; gs%b = b; gs%c0 = 1 - b*aspect_kink**2; gs%c1 = -1
        gs%q0 = q0
        call circular_gs_solve(gs, 41, 32, status)
        if (status /= 0) return
        call gs_chart_init(chart, gs, 20, 48, 96, status)
        if (status /= 0) return
        rho1 = q1_rho(chart)
        if (rho1 <= 0 .or. rho1 >= 1) then
            status = 3; return
        end if
        beta = ker98_betap(chart, rho1)
    end subroutine kerner_case

    subroutine kink_marginal(q0s, targets, cells, beta_c, uncertainty, rho1s)
        ! Marginal beta_p (Kerner et al. 1998, Eq. 5.3) of the n = 1 internal
        ! kink for each q0, by the procedure of their Fig. 6: growth rates at
        ! three beta_p just above the marginal point, extrapolated in beta_p^2
        ! to zero growth (the energy of the mode is linear in beta_p^2,
        ! Freidberg 2014, Eq. 12.110). The growth rate is slightly concave in
        ! beta_p^2 (as in Kerner's Fig. 6), so the root is that of the
        ! parabola through the three points. Harmonics m = -3..9 (converged
        ! to 1e-3 in the growth rate), cubic elements, two meshes per q0
        ! (cells(:, iq)) packed at q = 1 with width ratio 50; larger ratios
        ! and finer meshes turn continuum modes at q = 1 spuriously unstable
        ! at the chart's force residual of 1e-6, the sooner the closer q = 1
        ! lies to the axis. Uncertainty: the change of the root between the
        ! meshes plus its change from the parabola to the line through the
        ! two lowest points. Every run must show exactly one unstable mode
        ! (inertia at zero).
        real(dp), intent(in) :: q0s(:), targets(:, :)
        integer, intent(in) :: cells(:, :)
        real(dp), intent(out) :: beta_c(:), uncertainty(:), rho1s(:)
        integer, parameter :: mlo = -3, mhi = 9
        real(dp), parameter :: ratio = 50
        type(gs_chart_t), allocatable :: charts(:)
        real(dp), allocatable :: beta(:), rho1(:), growth(:, :)
        integer, allocatable :: negatives(:, :)
        real(dp) :: beta1, r, lam, root(2), two, x(3), y(3)
        integer :: nq, nb, iq, ib, k, task, level, status, neg
        type(gs_chart_t) :: probe
        nq = size(q0s); nb = size(targets, 1)
        if (nb /= 3) error stop 'kink_marginal: three beta_p per q0'
        allocate(charts(nq*nb), beta(nq*nb), rho1(nq*nb), growth(nq*nb, 2), &
            negatives(nq*nb, 2))
        ! Equilibria (serial): b scaled from a probe at b = 0.002 to the
        ! target beta_p; the actual beta_p enters the fit.
        do iq = 1, nq
            call kerner_case(q0s(iq), 0.002_dp, probe, beta1, r, status)
            if (status /= 0) error stop 'kink_marginal: equilibrium'
            do ib = 1, nb
                k = (iq - 1)*nb + ib
                call kerner_case(q0s(iq), 0.002_dp*targets(ib, iq)/beta1, charts(k), &
                    beta(k), rho1(k), status)
                if (status /= 0) error stop 'kink_marginal: equilibrium'
                ! The O(eps^4) energy balance needs an accurate equilibrium.
                if (chart_force_residual(charts(k), r) > 1e-5_dp .or. r > 1e-8_dp) &
                    error stop 'kink_marginal: chart equilibrium'
            end do
        end do
        ! Spectra (independent; each sparse factorization runs on one thread).
        !$omp parallel do schedule(dynamic, 1) default(shared) private(k, iq, level, lam, neg)
        do task = 1, 2*nq*nb
            ! q0 nearest 1 (slowest: smallest eigenvalues) and finer meshes first
            k = (task + 1)/2; level = 2 - mod(task + 1, 2); iq = (k - 1)/nb + 1
            call lowest_on(charts(k), -nint(charts(k)%iota_sign), &
                packed_edges(cells(level, iq), rho1(k), ratio), mlo, mhi, 5.0_dp/3, lam, &
                shift0=-1e-12_dp, negatives=neg, bisect=1e-3_dp, &
                ordering=FORTSPARSE_ORDER_NATURAL)
            growth(k, level) = sqrt(max(-lam, 0.0_dp)); negatives(k, level) = neg
        end do
        !$omp end parallel do
        do iq = 1, nq
            do level = 1, 2
                do ib = 1, nb
                    k = (iq - 1)*nb + ib
                    print '(a,f6.3,a,f7.4,a,f8.5,a,i4,a,es12.5,a,es11.4,a,i0)', 'q0', &
                        q0s(iq), ' sqrt(psibar1)', rho1(k), ' beta_p', beta(k), &
                        ' cells', cells(level, iq), ' growth', growth(k, level), &
                        ' lambda_hat', aspect_kink*growth(k, level), ' unstable ', &
                        negatives(k, level)
                    if (negatives(k, level) /= 1 .or. growth(k, level) <= 0) &
                        error stop 'kink_marginal: not exactly one unstable mode'
                end do
                x = beta((iq - 1)*nb + 1:iq*nb)**2
                y = growth((iq - 1)*nb + 1:iq*nb, level)
                root(level) = parabola_root(x, y)
            end do
            two = line_root(x(1:2), y(1:2))
            beta_c(iq) = sqrt(root(2))
            uncertainty(iq) = abs(sqrt(root(2)) - sqrt(root(1))) &
                + abs(sqrt(root(2)) - sqrt(two))
            rho1s(iq) = sum(rho1((iq - 1)*nb + 1:iq*nb))/nb
            print '(a,f6.3,a,f8.5,a,i0,a,f8.5,a,f8.5,a,es9.2)', 'q0', q0s(iq), &
                ': marginal beta_p', beta_c(iq), ' (', cells(1, iq), ' cells', sqrt(root(1)), &
                '; line through the two lowest', sqrt(two), ') uncertainty', &
                uncertainty(iq)
        end do
    end subroutine kink_marginal

    real(dp) function line_root(x, y) result(root)
        ! Zero of the line through two points.
        real(dp), intent(in) :: x(2), y(2)
        root = x(1) - y(1)*(x(2) - x(1))/(y(2) - y(1))
    end function line_root

    real(dp) function parabola_root(x, y) result(root)
        ! Zero of the parabola through three points (x ascending, y > 0) that
        ! lies below x(1), the one the line through the two lowest points
        ! approaches as the curvature goes to zero.
        real(dp), intent(in) :: x(3), y(3)
        real(dp) :: d1, d2, a, b, c, disc, r1, r2, lin
        d1 = (y(2) - y(1))/(x(2) - x(1)); d2 = (y(3) - y(2))/(x(3) - x(2))
        a = (d2 - d1)/(x(3) - x(1))
        b = d1 - a*(x(1) + x(2))
        c = y(1) - a*x(1)**2 - b*x(1)
        lin = line_root(x(1:2), y(1:2))
        disc = b*b - 4*a*c
        if (abs(a) <= epsilon(1.0_dp)*abs(b) .or. disc < 0) then
            root = lin; return
        end if
        r1 = (-b - sign(sqrt(disc), b))/(2*a); r2 = c/(a*r1)
        root = merge(r1, r2, abs(r1 - lin) < abs(r2 - lin))
    end function parabola_root

    real(dp) function chart_force_residual(chart, field_error) result(errf)
        ! Largest |j x B - grad p| over max |grad p| on a polar grid, and the
        ! largest relative difference of the chart field from the GS field.
        type(gs_chart_t), intent(in) :: chart
        real(dp), intent(out) :: field_error
        type(flux_point_t) :: pt
        real(dp) :: jac, b(3), g(3, 3), q(3), t(12, 12), cur(3), force(3), x(2), &
            bg(3), gpmax, fmax
        integer :: i, j
        fmax = 0; gpmax = 0; field_error = 0
        do i = 1, 19
            do j = 1, 16
                call chart%evaluate(0.05_dp*i, 0.4_dp*j, 0.0_dp, pt)
                call flux_jets_array(pt%xu, pt%xuu, pt%psi1, pt%psi2, pt%iota, &
                    pt%iota1, pt%pp, pt%lam, jac, b, g, q, t)
                cur = [g(3, 2) - g(2, 3), g(1, 3) - g(3, 1), g(2, 1) - g(1, 2)]
                force = [cur(2)*b(3) - cur(3)*b(2), cur(3)*b(1) - cur(1)*b(3), &
                    cur(1)*b(2) - cur(2)*b(1)] - q
                fmax = max(fmax, norm2(force)); gpmax = max(gpmax, norm2(q))
                x = gs_chart_position(chart, 0.05_dp*i, 0.4_dp*j)
                bg = circular_gs_field(chart%gs, x(1), x(2))
                field_error = max(field_error, norm2(b - bg)/norm2(bg))
            end do
        end do
        errf = fmax/gpmax
    end function chart_force_residual

    function packed_edges(ne, centre, ratio) result(edges)
        ! ne cells on [0, 1] whose width grows linearly with the distance from
        ! centre, to ratio times the width at centre at the farther end.
        integer, intent(in) :: ne
        real(dp), intent(in) :: centre, ratio
        real(dp) :: edges(0:ne), k, ulo, uhi, u
        integer :: i
        k = (ratio - 1)/max(centre, 1 - centre)
        ulo = -log(1 + k*centre)/k; uhi = log(1 + k*(1 - centre))/k
        do i = 0, ne
            u = ulo + (uhi - ulo)*real(i, dp)/ne
            edges(i) = centre + sign(1.0_dp, u)*(exp(k*abs(u)) - 1)/k
        end do
        edges(0) = 0; edges(ne) = 1
    end function packed_edges

    subroutine internal_kink_q0_limit()
        ! Toroidal internal kink of Freidberg (2014), Sect. 12.7.2, Eq.
        ! 12.110: in a circular large-aspect-ratio torus with q0 < 1 and
        ! parabolic current the n = 1 internal kink is unstable for beta_p >
        ! sqrt(13)/12 ~ 0.30 in the limit r1/R0 -> 0, q0 -> 1. At finite
        ! aspect ratio the reference is the analytic curve of Kerner et al.
        ! (1998), Fig. 5 (eps = 0.1, profiles (5.2), beta_p of (5.3)), which
        ! is flat at 0.300 for sqrt(psibar1) < 0.03 ("the limit for q(0) =
        ! 1.0 is given by beta_p = 0.3", p. 289). Marginal beta_p at q0 =
        ! 0.975 and 0.95 (sqrt(psibar1) = 0.222, 0.314) lie within 0.02 of
        ! the curve (asserted). At q0 = 0.99 (sqrt(psibar1) = 0.14) the
        ! growth rates near marginal (omega^2 ~ 2e-11) reach the rounding
        ! floor of the inertia count, 112 cells already show a spurious
        ! second unstable mode, and MILCA lies 0.015 to 0.021 below the curve
        ! (0.006 to 0.012 below the CASTOR point): recorded, not asserted.
        ! The limit is recorded too: the deviation from the curve,
        ! extrapolated linearly in sqrt(psibar1) from the two innermost
        ! points and added to 0.300. It does not reach 0.30 within 0.02,
        ! because the deviation grows towards the axis.
        real(dp), parameter :: q0s(3) = [0.99_dp, 0.975_dp, 0.95_dp]
        real(dp), parameter :: targets(3, 3) = reshape([0.40_dp, 0.45_dp, 0.50_dp, &
            0.36_dp, 0.41_dp, 0.46_dp, 0.32_dp, 0.35_dp, 0.38_dp], [3, 3])
        real(dp), parameter :: tolerance = 0.02_dp
        ! q = 1 near the axis: 128 cells show spurious unstable modes at q0 =
        ! 0.99 and 0.975.
        integer, parameter :: cells(2, 3) = reshape([80, 96, 96, 112, 96, 128], [2, 3])
        real(dp) :: beta_c(3), unc(3), rho1(3), dev(3), lin, limit
        integer :: i
        call kink_marginal(q0s, targets, cells, beta_c, unc, rho1)
        call kink_curve_check(q0s(2:3), rho1(2:3), beta_c(2:3), unc(2:3), tolerance)
        do i = 1, 3
            dev(i) = beta_c(i) - kerner_curve(rho1(i))
        end do
        print '(a,f7.4,a,f8.5,a,f8.5,a,f8.5,a,es9.2,a)', 'internal kink: q0 0.990 &
            &sqrt(psibar1)', rho1(1), ' marginal beta_p', beta_c(1), ' Fig. 5 curve', &
            kerner_curve(rho1(1)), ' uncertainty', unc(1), ' (recorded)'
        lin = dev(1) - rho1(1)*(dev(2) - dev(1))/(rho1(2) - rho1(1))
        limit = kerner_curve(0.0_dp) + lin
        print '(a,3f9.5)', 'internal kink: deviation from the Fig. 5 curve', dev
        print '(a,f8.5,a,f8.5,a)', 'internal kink: extrapolated sqrt(psibar1) -> 0: ', &
            limit, ' against 0.3 and sqrt(13)/12 =', sqrt(13.0_dp)/12, ' (recorded)'
    end subroutine internal_kink_q0_limit

    subroutine internal_kink_q1_radius()
        ! Kerner et al. (1998), Fig. 5, right part: q0 = 0.9, 0.85, 0.8, 0.705
        ! (sqrt(psibar1) = 0.44, 0.54, 0.62, 0.744; the curve ends at 0.745). Each marginal beta_p
        ! lies within 0.02 of the analytic curve (kink_curve_check); the
        ! minimum lies where q(1) = 2 (q0 = 0.85 here: q(1) = 2.01), below
        ! 0.2 ("slightly below the value 0.2", p. 290); beyond sqrt(psibar1)
        ! = 0.55 the marginal beta_p rises (stabilisation).
        real(dp), parameter :: q0s(4) = [0.9_dp, 0.85_dp, 0.8_dp, 0.705_dp]
        real(dp), parameter :: targets(3, 4) = reshape([0.28_dp, 0.32_dp, 0.36_dp, &
            0.235_dp, 0.26_dp, 0.285_dp, 0.25_dp, 0.28_dp, 0.31_dp, &
            0.33_dp, 0.36_dp, 0.39_dp], [3, 4])
        real(dp), parameter :: tolerance = 0.02_dp
        integer, parameter :: cells(2, 4) = reshape([96, 128, 96, 128, 96, 128, &
            96, 128], [2, 4])
        real(dp) :: beta_c(4), unc(4), rho1(4)
        call kink_marginal(q0s, targets, cells, beta_c, unc, rho1)
        call kink_curve_check(q0s, rho1, beta_c, unc, tolerance)
        if (minloc(beta_c, 1) /= 2) error stop 'internal kink: minimum not at q(1) = 2'
        if (beta_c(2) >= 0.2_dp) error stop 'internal kink: minimum not below 0.2'
        if (.not. (rho1(3) > 0.55_dp .and. beta_c(4) > beta_c(3) .and. &
            beta_c(3) > beta_c(2))) error stop 'internal kink: no stabilisation beyond 0.55'
        print '(a,f8.5,a,f6.3)', 'internal kink: minimum marginal beta_p', beta_c(2), &
            ' at sqrt(psibar1)', rho1(2)
    end subroutine internal_kink_q1_radius

    subroutine kink_curve_check(q0s, rho1, beta_c, unc, tolerance)
        ! Each marginal beta_p against the analytic curve of Kerner et al.
        ! (1998), Fig. 5, at the code's own sqrt(psibar1); the CASTOR point of
        ! the same q0 (Fig. 6 gives q0 for the five leftmost points; the last
        ! two are paired by their abscissa) is printed for comparison.
        real(dp), intent(in) :: q0s(:), rho1(:), beta_c(:), unc(:), tolerance
        real(dp), parameter :: castor_q0(7) = [0.99_dp, 0.975_dp, 0.95_dp, 0.9_dp, &
            0.85_dp, 0.8_dp, 0.705_dp]
        real(dp), parameter :: castor_rho(7) = [0.139_dp, 0.222_dp, 0.315_dp, &
            0.437_dp, 0.536_dp, 0.613_dp, 0.745_dp]
        real(dp), parameter :: castor_beta(7) = [0.267_dp, 0.243_dp, 0.225_dp, &
            0.198_dp, 0.177_dp, 0.208_dp, 0.290_dp]
        real(dp) :: curve
        integer :: i, j
        do i = 1, size(q0s)
            curve = kerner_curve(rho1(i))
            j = minloc(abs(castor_q0 - q0s(i)), 1)
            print '(a,f6.3,a,f7.4,a,f8.5,a,f7.4,a,f8.5,a,2f7.3)', 'internal kink: q0', &
                q0s(i), ' sqrt(psibar1)', rho1(i), ' marginal beta_p', beta_c(i), &
                ' Fig. 5 curve', curve, ' difference', beta_c(i) - curve, &
                '; CASTOR point', castor_rho(j), castor_beta(j)
            if (unc(i) > tolerance/3) &
                error stop 'internal kink: numerical uncertainty above 1/3 tolerance'
            if (abs(beta_c(i) - curve) > tolerance) &
                error stop 'internal kink: marginal beta_p off the Fig. 5 curve'
        end do
    end subroutine kink_curve_check

    real(dp) function kerner_curve(rho) result(beta)
        ! The analytic marginal beta_p of Kerner et al. (1998), Fig. 5, read
        ! from the figure (+-0.002) at sqrt(psibar1) = 0, 0.03 (flat part),
        ! 0.05, 0.10, ..., 0.70, 0.745; linear between the points.
        real(dp), intent(in) :: rho
        real(dp), parameter :: xs(18) = [0.0_dp, 0.03_dp, 0.05_dp, 0.10_dp, &
            0.15_dp, 0.20_dp, 0.25_dp, 0.30_dp, 0.35_dp, 0.40_dp, 0.45_dp, 0.50_dp, &
            0.53_dp, 0.55_dp, 0.60_dp, 0.65_dp, 0.70_dp, 0.745_dp]
        real(dp), parameter :: ys(18) = [0.300_dp, 0.300_dp, 0.297_dp, 0.285_dp, &
            0.274_dp, 0.262_dp, 0.250_dp, 0.238_dp, 0.226_dp, 0.214_dp, 0.204_dp, &
            0.194_dp, 0.191_dp, 0.193_dp, 0.201_dp, 0.216_dp, 0.246_dp, 0.290_dp]
        integer :: i
        if (rho < 0 .or. rho > xs(18)) error stop 'kerner_curve: outside the figure'
        i = min(max(count(xs <= rho), 1), 17)
        beta = ys(i) + (ys(i + 1) - ys(i))*(rho - xs(i))/(xs(i + 1) - xs(i))
    end function kerner_curve

    real(dp) function ker98_betap(chart, rho1) result(beta)
        ! Kerner et al. (1998), Eq. (5.3): 2 (<p>_A - p(psi1))/<B_p>(psi1)^2,
        ! <p>_A the area average of p inside the q = 1 surface, <B_p> the
        ! flux-surface average dl/B_p of the poloidal field on it.
        type(gs_chart_t), intent(in) :: chart
        real(dp), intent(in) :: rho1
        integer, parameter :: nrho = 400, nth = 128
        type(flux_point_t) :: pt
        real(dp) :: rho, th, jac, pa, area, x(2), bb(3), bp, dl, len_, inv, pi
        integer :: i, j
        pi = acos(-1.0_dp)
        pa = 0; area = 0
        do i = 1, nrho
            rho = rho1*(i - 0.5_dp)/nrho
            do j = 0, nth - 1
                th = 2*pi*j/nth
                call chart%evaluate(rho, th, 0.0_dp, pt)
                jac = abs(pt%xu(1, 1)*pt%xu(3, 2) - pt%xu(1, 2)*pt%xu(3, 1))
                pa = pa + pt%p*jac; area = area + jac
            end do
        end do
        pa = pa/area
        len_ = 0; inv = 0
        do j = 0, nth - 1
            th = 2*pi*j/nth
            call chart%evaluate(rho1, th, 0.0_dp, pt)
            dl = norm2(pt%xu(:, 2))
            x = gs_chart_position(chart, rho1, th)
            bb = circular_gs_field(chart%gs, x(1), x(2))
            bp = sqrt(bb(1)**2 + bb(3)**2)
            len_ = len_ + dl; inv = inv + dl/bp
        end do
        call chart%evaluate(rho1, 0.0_dp, 0.0_dp, pt)
        beta = 2*(pa - pt%p)/(len_/inv)**2
    end function ker98_betap

    real(dp) function q1_rho(chart) result(rho1)
        ! rho of the q = 1 surface.
        type(gs_chart_t), intent(in) :: chart
        real(dp) :: s1, ds
        integer :: i, nq
        nq = 2*chart%mmax + 3
        s1 = 0.5_dp
        do i = 1, 60
            ds = (cheb_eval(chart%cs(:, nq, 0), 2*s1 - 1) - 1) &
                /cheb_eval(chart%cs(:, nq, 1), 2*s1 - 1)
            s1 = s1 - ds
            if (abs(ds) < 1e-15_dp) exit
        end do
        rho1 = sqrt(s1)
    end function q1_rho

    function apply(a, x) result(y)
        type(csc_z_t), intent(in) :: a
        complex(dp), intent(in) :: x(:)
        complex(dp) :: y(size(x))
        integer :: j, k
        y = 0
        do j = 1, a%ncol
            do k = a%col_ptr(j), a%col_ptr(j + 1) - 1
                y(a%row_idx(k)) = y(a%row_idx(k)) + a%val(k)*x(j)
            end do
        end do
    end function apply

end program test_toroidal_benchmarks
