program test_ideal_flux_tokamak
    ! P1e.3 toroidal checks on an exact Solov'ev equilibrium (mu0 = rho = 1):
    ! psi = s0 [(R^2 - R0^2)^2/8 + R^2 Z^2/(2 kappa^2)], p' = -s0 (1 + 1/kappa^2),
    ! F = F0. The PEST and Hamada charts must agree with the grid field, satisfy
    ! force balance, and give the same spectrum.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortsparse, only: csc_z_t, fortsparse_status_t, FORTSPARSE_OK
    use milca_vacuum_surfaces, only: psi_grid_t, psi_grid_init, angle_pest, &
        angle_hamada
    use milca_ideal_flux, only: flux_space_t, flux_space_init, flux_assemble, &
        flux_point_t, flux_equilibrium_t, flux_continuum
    use milca_ideal_flux_leaves, only: flux_jets_array
    use milca_s0_spectrum, only: s0_pencil_t, s0_report_t, s0_prepare, s0_solve
    use fortnum_eigen, only: eigen_options_t, EIGEN_OK, EIGEN_NEAREST
    use milca_ideal_flux_tokamak, only: tokamak_chart_t, tokamak_chart_init, &
        tokamak_position
    use milca_ideal_mercier, only: mercier_t, flux_mercier
    use milca_flux_sfl, only: sfl_flux_t, sfl_flux_init, SFL_BOOZER
    use fortnum_quadrature, only: gauss_legendre_ab
    implicit none
    real(dp), parameter :: r0 = 3, s0 = 1, kappa = 1.5_dp, psib = 3, &
        psin_wall = 0.8_dp
    real(dp) :: f0
    type(psi_grid_t) :: grid
    type(tokamak_chart_t) :: pest, hamada, geometric, toroidal
    character(32) :: mode
    integer :: ok
    mode = 'all'
    if (command_argument_count() > 0) call get_command_argument(1, mode)
    f0 = 16
    call solovev_grid(grid)
    call tokamak_chart_init(pest, grid, psin_wall, angle_pest, 24, 24, 96, 512, &
        1.0_dp, ok)
    if (ok /= 0) error stop 'PEST chart'
    call tokamak_chart_init(hamada, grid, psin_wall, angle_hamada, 24, 24, 96, &
        512, 1.0_dp, ok)
    if (ok /= 0) error stop 'Hamada chart'
    call tokamak_chart_init(geometric, grid, psin_wall, 0, 24, 24, 96, 512, &
        1.0_dp, ok)
    if (ok /= 0) error stop 'geometric chart'
    call tokamak_chart_init(toroidal, grid, psin_wall, 0, 24, 24, 96, 512, &
        1.0_dp, ok, toroidal=.true.)
    if (ok /= 0) error stop 'chart over the toroidal flux'
    if (mode == 'all' .or. mode == 'field') then
        call jets_check(pest, 'PEST  ')
        call jets_check(hamada, 'Hamada')
        call jets_check(geometric, 'geom. ')
        call jets_check(toroidal, 'tor.  ')
        call toroidal_label()
        call field_and_balance(pest, 'PEST  ')
        call field_and_balance(hamada, 'Hamada')
        call field_and_balance(geometric, 'geom. ')
        call field_and_balance(toroidal, 'tor.  ')
    end if
    if (mode == 'all' .or. mode == 'separatrix') call separatrix()
    if (mode == 'all' .or. mode == 'invariance') call invariance()
    if (mode == 'all' .or. mode == 'mercier') call mercier_large_aspect()
    if (mode == 'all' .or. mode == 'aligned') call aligned_boozer()
    print '(a)', 'PASS ideal flux tokamak ('//trim(mode)//')'
contains
    subroutine toroidal_label()
        ! d psi/d rho of the toroidal flux psi is proportional to rho if rho**2 is this flux
        type(flux_point_t) :: pt
        real(dp) :: slope(20)
        integer :: i
        do i = 1, 20
            call toroidal%evaluate(i/20.0_dp, 0.0_dp, 0.0_dp, pt)
            slope(i) = pt%psi1/(i/20.0_dp)
        end do
        print '(a,es10.2)', 'spread of the flux per rho**2', maxval(slope)/minval(slope) - 1
        if (maxval(slope)/minval(slope) > 1.001_dp) error stop 'label is not the toroidal flux'
    end subroutine toroidal_label

    subroutine separatrix()
        ! psi = (R^2 - 1)^2/4 + (R^2 - c) Z^2/2 is a Solov'ev equilibrium with two X-points at
        ! R^2 = c, Z^2 = 1 - c and psi_x = (1 - c)^2/4, F F' = c. The chart of a G-EQDSK file ends
        ! at 0.99 psi_x. On the outboard midplane R^2 = 1 + (1 - c) sqrt(psi/psi_x)
        integer, parameter :: n = 513, nt = 720
        real(dp), parameter :: c = 0.25_dp, edge = (1 - c)**2/4, last = 0.99_dp
        real(dp), allocatable :: psi(:, :)
        type(psi_grid_t) :: g
        type(tokamak_chart_t) :: chart
        type(flux_point_t) :: pt
        real(dp) :: r, z, label(0:nt - 1), worst(2)
        integer :: i, j, status, nbreak
        allocate (psi(n, n))
        do j = 1, n
            do i = 1, n
                r = 0.1_dp + 1.5_dp*(i - 1)/(n - 1); z = -1.2_dp + 2.4_dp*(j - 1)/(n - 1)
                psi(i, j) = (r**2 - 1)**2/4 + (r**2 - c)*z**2/2
            end do
        end do
        call psi_grid_init(g, psi, 0.1_dp, 1.5_dp, 0.0_dp, 2.4_dp, 1.0_dp, 0.0_dp, edge, &
            1.0_dp, [(sqrt(1 + 2*c*edge*(i/100.0_dp - 1)), i = 0, 100)], status)
        if (status /= 0) error stop 'grid with a separatrix'
        do nbreak = 24, 36, 12
            call tokamak_chart_init(chart, g, last, 0, 40, nbreak, 96, 512, 1.0_dp, status, &
                toroidal=.true.)
            if (status /= 0) error stop 'chart next to a separatrix'
            worst = 0
            do i = 1, 20
                do j = 0, nt - 1
                    call chart%evaluate(i/20.0_dp, j*2*acos(-1.0_dp)/nt, 0.0_dp, pt)
                    r = hypot(pt%x(1), pt%x(2)); z = pt%x(3)
                    label(j) = ((r**2 - 1)**2/4 + (r**2 - c)*z**2/2)/edge
                end do
                worst(1) = max(worst(1), maxval(label) - minval(label))
            end do
            worst(2) = maxval(abs(label - last))
            print '(a, i4, 2es10.2)', 'separatrix: flux on a surface, at the last one', nbreak, worst
            ! 40 harmonics leave 1.7e-3, 80 leave 1.5e-4
            if (any(worst > 3.0e-3_dp)) error stop 'chart next to a separatrix'
        end do
    end subroutine separatrix

    subroutine solovev_grid(g)
        type(psi_grid_t), intent(out) :: g
        integer, parameter :: nr = 641, nz = 801, nf = 101
        real(dp) :: psirz(nr, nz), fpol(nf), pres(nf), r, z, rleft, rdim, zdim
        integer :: i, j, status
        rleft = 1.2_dp; rdim = 3.6_dp; zdim = 5.0_dp
        do j = 1, nz
            z = -zdim/2 + zdim*(j - 1)/(nz - 1)
            do i = 1, nr
                r = rleft + rdim*(i - 1)/(nr - 1)
                psirz(i, j) = s0*((r*r - r0*r0)**2/8 + r*r*z*z/(2*kappa**2))
            end do
        end do
        fpol = f0
        do i = 1, nf
            pres(i) = s0*(1 + 1/kappa**2)*psib*(1 - real(i - 1, dp)/(nf - 1))
        end do
        call psi_grid_init(g, psirz, rleft, rdim, 0.0_dp, zdim, r0, 0.0_dp, psib, &
            1.0_dp, fpol, status, pres)
        if (status /= 0) error stop 'Solovev grid'
    end subroutine solovev_grid

    subroutine field_and_balance(chart, label)
        type(tokamak_chart_t), intent(in) :: chart
        character(*), intent(in) :: label
        type(flux_point_t) :: pt
        real(dp) :: jac, b(3), g(3, 3), q(3), t(12, 12), bref(3), cur(3), force(3)
        real(dp) :: errb, errf, rho, theta
        real(dp), parameter :: radii(5) = [0.03_dp, 0.1_dp, 0.3_dp, 0.6_dp, 0.95_dp]
        integer :: i, j
        errb = 0; errf = 0
        do j = 1, 7
            do i = 1, 5
                rho = radii(i); theta = 0.9_dp*j
                call chart%evaluate(rho, theta, 0.0_dp, pt)
                call flux_jets_array(pt%xu, pt%xuu, pt%psi1, pt%psi2, pt%iota, &
                    pt%iota1, pt%pp, pt%lam, jac, b, g, q, t)
                bref = solovev_field(tokamak_position(chart, rho, theta, 0.0_dp))
                errb = max(errb, norm2(b - bref)/norm2(bref))
                cur = [g(3, 2) - g(2, 3), g(1, 3) - g(3, 1), g(2, 1) - g(1, 2)]
                force = [cur(2)*b(3) - cur(3)*b(2), cur(3)*b(1) - cur(1)*b(3), &
                    cur(1)*b(2) - cur(2)*b(1)] - q
                errf = max(errf, norm2(force)/norm2(q))
            end do
        end do
        print '(a,a,2es10.2)', label, ' field error, force residual', errb, errf
        if (errb > 1e-6_dp) error stop 'chart field differs from the exact field'
        if (errf > 3e-3_dp) error stop 'force balance'
    end subroutine field_and_balance

    subroutine jets_check(chart, label)
        ! Chart jets against central differences of the chart position, those of lambda against
        ! differences of lambda itself.
        type(tokamak_chart_t), intent(in) :: chart
        character(*), intent(in) :: label
        type(flux_point_t) :: pt, pp_, pm
        real(dp) :: u(3), h, e1, e2, e3, xp(3), xm(3), shift(3)
        integer :: k, i
        h = 1e-5_dp; e1 = 0; e2 = 0; e3 = 0
        do i = 1, 6
            u = [0.2_dp + 0.13_dp*i, 0.8_dp*i, 0.3_dp]
            call chart%evaluate(u(1), u(2), u(3), pt)
            do k = 1, 3
                xp = cart(tokamak_position(chart, u(1) + h*d(k, 1), &
                    u(2) + h*d(k, 2), u(3) + h*d(k, 3)))
                xm = cart(tokamak_position(chart, u(1) - h*d(k, 1), &
                    u(2) - h*d(k, 2), u(3) - h*d(k, 3)))
                e1 = max(e1, maxval(abs((xp - xm)/(2*h) - pt%xu(:, k))))
                call chart%evaluate(u(1) + h*d(k, 1), u(2) + h*d(k, 2), &
                    u(3) + h*d(k, 3), pp_)
                call chart%evaluate(u(1) - h*d(k, 1), u(2) - h*d(k, 2), &
                    u(3) - h*d(k, 3), pm)
                e2 = max(e2, maxval(abs((pp_%xu - pm%xu)/(2*h) - pt%xuu(:, :, k))))
                shift(k) = (pp_%lam0(1) - pm%lam0(1))/(2*h)
                if (k == 1) e3 = max(e3, abs((pp_%lam0(2) - pm%lam0(2))/(2*h) - pt%lam0(3)))
            end do
            e3 = max(e3, maxval(abs(shift - [pt%lam0(2), pt%lam(1:2)])))
        end do
        print '(a,a,3es10.2)', label, ' jet errors x_u, x_uu, lambda', e1, e2, e3
        if (e1 > 1e-8_dp .or. e2 > 1e-7_dp .or. e3 > 1e-7_dp) error stop 'chart jets'
    end subroutine jets_check

    pure real(dp) function d(k, j)
        integer, intent(in) :: k, j
        d = merge(1.0_dp, 0.0_dp, k == j)
    end function d

    pure function cart(x) result(c)
        real(dp), intent(in) :: x(3)
        real(dp) :: c(3)
        c = [x(1)*cos(x(3)), x(1)*sin(x(3)), x(2)]
    end function cart

    function solovev_field(x) result(b)
        ! Exact B = (1/R)(psi_Z e_R - psi_R e_Z) + (F0/R) e_phi at (R, Z, phi).
        real(dp), intent(in) :: x(3)
        real(dp) :: b(3), r, z, pr, pz
        r = x(1); z = x(2)
        pr = s0*(r*(r*r - r0*r0)/2 + r*z*z/kappa**2)
        pz = s0*r*r*z/kappa**2
        b = pz/r*[cos(x(3)), sin(x(3)), 0.0_dp] &
            + f0/r*[-sin(x(3)), cos(x(3)), 0.0_dp] + [0.0_dp, 0.0_dp, -pr/r]
    end function solovev_field

    subroutine invariance()
        ! The m = 1 internal kink (q crosses 1 at rho ~ 0.6) in two different
        ! straight-field-line charts. Converged with m = -10..28 and 32 cells:
        ! omega^2 = -1.30328e-3 (PEST) and -1.30331e-3 (Hamada).
        real(dp) :: lp, lh, cp, ch
        call lowest_mode(pest, 16, lp, cp, -8, 18)
        call lowest_mode(hamada, 16, lh, ch, -8, 18)
        print '(a,2es16.8,a,2f4.0)', 'internal kink PEST, Hamada', lp, lh, &
            ' unstable', cp, ch
        if (cp < 1 .or. ch < 1) error stop 'internal kink missing'
        if (abs(lp/lh - 1) > 3e-3_dp) error stop 'PEST and Hamada disagree'
    end subroutine invariance

    subroutine aligned_boozer()
        ! A rigid core at rho = 0.1 in Boozer angles, where |B| varies on the
        ! surfaces. The aligned unknowns (B^2 D^rho, mu, eta) must give the
        ! internal kink of the densities, and their stable n = 1 modes nearest
        ! omega^2 = 0.05 must lie on the full
        ! continuum (flux_continuum) at the radius of their peak.
        type(sfl_flux_t) :: boozer
        type(flux_space_t) :: space
        real(dp) :: ld, la, cd, ca, rho, dev, worst
        real(dp), allocatable :: lam(:), om2(:)
        complex(dp), allocatable :: vec(:, :)
        integer, parameter :: mlo = -4, mhi = 10
        integer :: j, st
        call sfl_flux_init(boozer, pest, SFL_BOOZER, 1, 65, 24, 0, 104, 1, ok)
        if (ok /= 0) error stop 'Boozer chart'
        call lowest_mode(boozer, 16, ld, cd, -8, 18, 0.1_dp)
        call lowest_mode(boozer, 16, la, ca, -8, 18, 0.1_dp, .true.)
        print '(a,2es16.8,a,2f4.0)', 'internal kink densities, aligned', ld, la, &
            ' unstable', cd, ca
        if (cd < 1 .or. ca /= cd) error stop 'aligned: unstable count'
        if (abs(la/ld - 1) > 3e-3_dp) error stop 'aligned and densities disagree'
        call nearest_modes(boozer, 32, mlo, mhi, 0.1_dp, 0.05_dp, 8, space, om2, vec)
        allocate(lam(2*(mhi - mlo + 1)))
        worst = 0
        do j = 1, size(om2)
            rho = peak_radius(space, vec(:, j))
            call flux_continuum(boozer, rho, [(st, st = mlo, mhi)], &
                [(1, st = mlo, mhi)], 1, 64, 1, 5.0_dp/3, 1.0_dp, lam, st)
            if (st /= 0) error stop 'continuum'
            dev = minval(abs(lam - om2(j)))/om2(j)
            print '(a, es14.6, f8.4, es10.2)', 'stable mode, peak, continuum distance', &
                om2(j), rho, dev
            worst = max(worst, dev)
        end do
        if (worst > 3e-2_dp) error stop 'aligned: mode off the continuum'
    end subroutine aligned_boozer

    subroutine nearest_modes(chart, ne, mlo, mhi, core, target, nev, space, omega2, vectors)
        ! The nev eigenpairs of the aligned unknowns nearest omega^2 = target.
        class(flux_equilibrium_t), intent(in) :: chart
        integer, intent(in) :: ne, mlo, mhi, nev
        real(dp), intent(in) :: core, target
        type(flux_space_t), intent(out) :: space
        real(dp), allocatable, intent(out) :: omega2(:)
        complex(dp), allocatable, intent(out) :: vectors(:, :)
        type(csc_z_t) :: stiffness, mass
        type(fortsparse_status_t) :: status
        type(s0_pencil_t) :: pencil
        type(s0_report_t) :: report
        type(eigen_options_t) :: options
        complex(dp), allocatable :: start(:), w(:)
        real(dp), allocatable :: residuals(:), edges(:)
        integer :: j
        edges = [(core + (1 - core)*real(j, dp)/ne, j = 0, ne)]
        edges(ne + 1) = 1
        call flux_space_init(space, edges, 3, [(j, j = mlo, mhi)], &
            [(1, j = mlo, mhi)], 1, 64, 1, ok, .true.)
        if (ok /= 0) error stop 'space'
        call flux_assemble(space, chart, 5.0_dp/3, 1.0_dp, stiffness, mass, status)
        if (status%code /= FORTSPARSE_OK) error stop 'assembly'
        call s0_prepare(pencil, stiffness, mass, cmplx(target, 0, dp), report)
        allocate(start(space%ndof), vectors(space%ndof, nev), w(nev), residuals(nev))
        do j = 1, space%ndof
            start(j) = cmplx(sin(1.3_dp*j), cos(0.7_dp*j), dp)
        end do
        options%max_basis = 4*nev; options%max_restarts = 60
        options%which = EIGEN_NEAREST
        call s0_solve(pencil, start, 1e-10_dp, options, w, vectors, residuals, report)
        if (report%status /= EIGEN_OK) error stop 'nearest modes'
        omega2 = real(w)
    end subroutine nearest_modes

    real(dp) function peak_radius(space, x) result(rho)
        ! Mesh radius of the largest tangential coefficients: a continuum
        ! mode is singular there.
        type(flux_space_t), intent(in) :: space
        complex(dp), intent(in) :: x(:)
        real(dp) :: w, best
        integer :: k, h
        best = -1; rho = 0
        do k = 1, space%nr - 1
            w = 0
            do h = 1, space%nh
                if (space%theta_dof(k, h) /= 0) w = w + abs(x(space%theta_dof(k, h)))**2
                if (space%zeta_dof(k, h) /= 0) w = w + abs(x(space%zeta_dof(k, h)))**2
            end do
            if (w > best) then
                best = w
                rho = space%edges(0) + (1 - space%edges(0))*real(k - 1, dp)/max(space%nr - 2, 1)
            end if
        end do
    end function peak_radius

    subroutine lowest_mode(chart, ne, lowest, count, mlo, mhi, core, aligned)
        ! Sparse LDL^H inertia below -1e-6 and the eigenvalue nearest -1e-3.
        class(flux_equilibrium_t), intent(in) :: chart
        integer, intent(in) :: ne, mlo, mhi
        real(dp), intent(in), optional :: core
        logical, intent(in), optional :: aligned
        real(dp), intent(out) :: lowest, count
        integer :: nthq
        type(flux_space_t) :: space
        type(csc_z_t) :: stiffness, mass
        type(fortsparse_status_t) :: status
        type(s0_pencil_t) :: pencil
        type(s0_report_t) :: report
        type(eigen_options_t) :: options
        complex(dp), allocatable :: start(:), vectors(:, :), omega2(:)
        real(dp), allocatable :: residuals(:), edges(:)
        integer :: ok, j
        nthq = 64
        edges = [(real(j, dp)/ne, j = 0, ne)]
        if (present(core)) edges = [(core + (1 - core)*real(j, dp)/ne, j = 0, ne)]
        edges(ne + 1) = 1
        call flux_space_init(space, edges, 3, [(j, j = mlo, mhi)], &
            [(1, j = mlo, mhi)], 1, nthq, 1, ok, aligned)
        if (ok /= 0) error stop 'space'
        call flux_assemble(space, chart, 5.0_dp/3, 1.0_dp, stiffness, mass, status)
        if (status%code /= FORTSPARSE_OK) error stop 'assembly'
        call s0_prepare(pencil, stiffness, mass, cmplx(-1e-6_dp, 0, dp), report)
        count = report%below
        call s0_prepare(pencil, stiffness, mass, cmplx(-2e-3_dp, 0, dp), report)
        allocate(start(space%ndof), vectors(space%ndof, 1), omega2(1), residuals(1))
        do j = 1, space%ndof
            start(j) = cmplx(sin(1.3_dp*j), cos(0.7_dp*j), dp)
        end do
        options%max_basis = 24; options%max_restarts = 60
        options%which = EIGEN_NEAREST
        call s0_solve(pencil, start, 1e-10_dp, options, omega2, vectors, &
            residuals, report)
        lowest = real(omega2(1))
        if (report%status /= EIGEN_OK) lowest = huge(1.0_dp)
    end subroutine lowest_mode

    subroutine mercier_large_aspect()
        ! Circular Solov'ev tori (kappa = 1, F = F0) at R0/a = 10 and 20
        ! against the large-aspect-ratio Mercier criterion of Shafranov and
        ! Yurchenko (1968), r B0^2 (q'/q)^2/8 + p'(1 - q^2) > 0, written as
        ! D_Merc with the factor of the screw pinch, R0^2 Btheta^2/(2 pi^2
        ! r^5 B0^6). r is the radius of the toroidal flux, psi = B0 r^2/2.
        ! The toroidal term flips the sign between q = 0.6 and q = 1.6, and the
        ! relative deviation falls as (a/R0)^2.
        real(dp) :: dev(2, 2), ratio(2)
        integer :: iq, ia
        do iq = 1, 2
            do ia = 1, 2
                call compare(10.0_dp*ia, merge(0.6_dp, 1.6_dp, iq == 1), dev(ia, iq))
            end do
            ratio(iq) = dev(2, iq)/dev(1, iq)
        end do
        print '(a,4es10.2)', 'mercier: relative deviations (q, R0/a)', dev
        if (any(dev(2, :) > 5e-3_dp)) error stop 'Mercier off the large-aspect limit'
        if (any(ratio > 0.35_dp)) error stop 'Mercier does not approach the limit'
    end subroutine mercier_large_aspect

    subroutine compare(rmaj, qa, dev)
        real(dp), intent(in) :: rmaj, qa
        real(dp), intent(out) :: dev
        integer, parameter :: nr = 401, nf = 101
        real(dp), parameter :: pi = acos(-1.0_dp), half = 1.5_dp
        type(psi_grid_t) :: g
        type(tokamak_chart_t) :: chart
        type(mercier_t) :: mc
        type(flux_point_t) :: pt
        real(dp) :: psirz(nr, nr), fpol(nf), pres(nf), r, z, edge, f, b0, rho, &
            tor, xq(16), wq(16), reff, q, dq, dp_, bth, d_ref
        integer :: i, j, status
        edge = rmaj**2/1.6_dp
        f = qa*rmaj**3; b0 = f/rmaj
        do j = 1, nr
            z = -half + 2*half*(j - 1)/(nr - 1)
            do i = 1, nr
                r = rmaj - half + 2*half*(i - 1)/(nr - 1)
                psirz(i, j) = (r*r - rmaj**2)**2/8 + r*r*z*z/2
            end do
        end do
        fpol = f
        do i = 1, nf
            pres(i) = 2*edge*(1 - real(i - 1, dp)/(nf - 1))
        end do
        call psi_grid_init(g, psirz, rmaj - half, 2*half, 0.0_dp, 2*half, rmaj, &
            0.0_dp, edge, 1.0_dp, fpol, status, pres)
        if (status /= 0) error stop 'circular Solovev grid'
        call tokamak_chart_init(chart, g, 0.8_dp, angle_pest, 16, 24, 96, 512, &
            1.0_dp, status)
        if (status /= 0) error stop 'circular chart'
        rho = 0.5_dp
        call flux_mercier(chart, rho, 1, 128, 1, 1.0_dp, mc, status)
        if (status /= 0) error stop 'mercier on the torus'
        call gauss_legendre_ab(16, 0.0_dp, rho, xq, wq)
        tor = 0
        do i = 1, 16
            call chart%evaluate(xq(i), 0.0_dp, 0.0_dp, pt)
            tor = tor + wq(i)*pt%psi1
        end do
        reff = sqrt(2*abs(tor)/b0)
        q = 1/mc%iota
        ! d/dr = (2 psi/r) d/dpsi keeps the sign of the toroidal flux.
        dq = -mc%shear*(2*tor/reff)/mc%iota
        dp_ = mc%dpdpsi*(2*tor/reff)
        bth = reff*b0/(q*rmaj)
        d_ref = rmaj**2*bth**2/(2*pi**2*reff**5*b0**6) &
            *(reff*b0**2*dq**2/8 + dp_*(1 - q*q))
        dev = abs(mc%total/d_ref - 1)
        print '(a,f5.1,a,f6.3,a,2es13.5,a,es10.2)', 'mercier R0/a', rmaj, ' q', abs(q), &
            ': D, large-aspect limit', mc%total, d_ref, ', (4.1) - D', &
            mc%total_alt - mc%total
        if (sign(1.0_dp, mc%total) /= sign(1.0_dp, d_ref)) &
            error stop 'Mercier sign differs from the large-aspect limit'
        ! D_R -> 2 mu0 p' (q^2 - 1)/(r B^2 q'^2)
        d_ref = 2*dp_*(q*q - 1)/(reff*(b0*dq)**2)
        print '(a,3es13.5)', 'D_R, large-aspect limit, H', mc%resistive, d_ref, mc%h
        if (abs(mc%resistive/d_ref - 1) > 0.03_dp) error stop 'D_R'
    end subroutine compare

end program test_ideal_flux_tokamak
