program fixed_pareto_exact
    ! Deck and exact reference of a sheared Landreman/Issan equilibrium for the
    ! fixed-boundary ladder (README.md). Writes DECK, a VMEC INDATA with the
    ! Fourier boundary and the fitted iota(s), p(s) that every code solves, and
    ! REFDIR in the label-qa layout (axis.txt, surface_s{0.25,0.50,1.00}.txt,
    ! iota.txt, summary.json) from the closed-form surfaces psi = psi(s).
    ! The deck's own defects (boundary truncation, profile fit) are measured
    ! here and written to summary.json: no code can come closer to the exact
    ! surfaces than they allow.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use milca_nested_oracles, only: nested_oracle_t, NESTED_SHEARED
    use milca_nested_oracle_leaves, only: nested_ray, nested_boundary_radius, nested_boundary_phase
    use milca_nested_seed_input, only: nested_seed_boundary, nested_seed_profile, &
        NESTED_SEED_NFP, NESTED_SEED_OK
    use milca_ideal_seed_3d, only: toroidal_profile_t
    implicit none
    integer, parameter :: nphi = 64, ntheta = 128
    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4e-7_dp*pi
    real(dp), parameter :: svals(3) = [0.25_dp, 0.5_dp, 1.0_dp]
    character(4), parameter :: names(3) = ['0.25', '0.50', '1.00']
    type(nested_oracle_t) :: oracle
    type(toroidal_profile_t) :: profile
    integer :: family, mpol, ntor, profile_degree, unit, ios, status, m, n, k, j, l
    real(dp) :: eps, tau, delta, saxis, lam, edge_pressure, profile_tolerance
    real(dp) :: flux, fit_error, truncation, x(3), v(20), phi, theta, r, cs, sn, rec(2)
    real(dp) :: psi(3), phis(3), iotas(3), pressures(3), averages(4)
    real(dp), allocatable :: boundary(:, :, :), s(:), ps(:), ph(:), io(:), pr(:)
    integer, allocatable :: st(:)
    integer :: st3(3)
    character(1024) :: config, deck, refdir, message
    namelist /nested_oracle/ family, eps, tau, delta, saxis, lam, edge_pressure, &
        mpol, ntor, profile_degree, profile_tolerance

    if (command_argument_count() /= 3) error stop 'usage: fixed_pareto_exact ORACLE.nml DECK REFDIR'
    call get_command_argument(1, config)
    call get_command_argument(2, deck)
    call get_command_argument(3, refdir)
    family = NESTED_SHEARED; eps = 0.6_dp; tau = 0; delta = 0.2_dp; saxis = 2.4_dp; lam = 1.6_dp
    edge_pressure = 0; mpol = 12; ntor = 12; profile_degree = 12; profile_tolerance = 1e-7_dp
    open (newunit=unit, file=trim(config), status='old', action='read')
    read (unit, nml=nested_oracle, iostat=ios, iomsg=message)
    close (unit)
    if (ios /= 0) error stop 'fixed_pareto_exact: '//trim(message)
    oracle%family = family; oracle%eps = eps; oracle%tau = tau; oracle%delta = delta
    oracle%saxis = saxis; oracle%lam = lam; oracle%edge_pressure = edge_pressure
    if (.not. oracle%valid()) error stop 'fixed_pareto_exact: invalid oracle parameters'

    call nested_seed_boundary(oracle, mpol, ntor, boundary, status)
    if (status /= NESTED_SEED_OK) error stop 'fixed_pareto_exact: boundary'
    call nested_seed_profile(oracle, profile_degree, profile_tolerance, profile, flux, fit_error, status)
    if (status /= NESTED_SEED_OK) error stop 'fixed_pareto_exact: profile fit above tolerance'

    ! deck boundary against the exact boundary at the same oracle angle on a
    ! staggered grid: a pointwise bound of the geometric distance
    truncation = 0
    do l = 0, 2*nphi - 1
        do k = 0, 2*ntheta - 1
            theta = 2*pi*(k + 0.37_dp)/(2*ntheta)
            phi = 2*pi*(l + 0.23_dp)/(2*nphi*NESTED_SEED_NFP)
            call oracle%boundary(theta, phi, x, status)
            if (status /= 0) error stop 'fixed_pareto_exact: boundary point'
            call nested_boundary_radius(x(1), x(2), r)
            rec = 0
            do m = 0, mpol
                do n = -ntor, ntor
                    call nested_boundary_phase(theta, phi, real(m, dp), real(n, dp), cs, sn)
                    rec = rec + [boundary(1, n, m)*cs + boundary(2, n, m)*sn, &
                                 boundary(3, n, m)*cs + boundary(4, n, m)*sn]
                end do
            end do
            truncation = max(truncation, norm2(rec - [r, x(3)]))
        end do
    end do

    open (newunit=unit, file=trim(deck), status='replace')
    write (unit, '(a)') '&INDATA'
    write (unit, '(a,l1,a)') ' LASYM = ', abs(tau) > 0, ', NCURR = 0, GAMMA = 0, LFREEB = F,'
    write (unit, '(3(a,i0),a)') ' NFP = ', NESTED_SEED_NFP, ', MPOL = ', mpol + 1, ', NTOR = ', ntor, ','
    write (unit, '(a,es25.16,a)') ' PHIEDGE = ', flux, ','
    write (unit, '(a)') " PIOTA_TYPE = 'power_series', PMASS_TYPE = 'power_series', PRES_SCALE = 1,"
    write (unit, '(a,*(es25.16,:,","))') ' AI = ', profile%iota
    write (unit, '(a)') ','
    write (unit, '(a,*(es25.16,:,","))') ' AM = ', profile%pressure/mu0
    write (unit, '(a)') ','
    write (unit, '(a)') ' NS_ARRAY = 51, FTOL_ARRAY = 1e-13, NITER_ARRAY = 20000,'
    do m = 0, mpol
        do n = -ntor, ntor
            if (m == 0 .and. n < 0) cycle
            call coefficient('RBC', boundary(1, n, m))
            call coefficient('RBS', boundary(2, n, m))
            call coefficient('ZBC', boundary(3, n, m))
            call coefficient('ZBS', boundary(4, n, m))
        end do
    end do
    write (unit, '(a)') '/'
    close (unit)

    call execute_command_line('mkdir -p '//trim(refdir), exitstat=status)
    if (status /= 0) error stop 'fixed_pareto_exact: mkdir'
    call oracle%profiles(svals, 1e-10_dp, psi, phis, iotas, pressures, st3)
    if (any(st3 /= 0)) error stop 'fixed_pareto_exact: psi(s)'
    open (newunit=unit, file=trim(refdir)//'/axis.txt', status='replace')
    write (unit, '(a)') '# phi R Z (m), exact magnetic axis'
    do l = 0, nphi - 1
        phi = 2*pi*l/(nphi*NESTED_SEED_NFP)
        call on_plane(0.0_dp, 0.0_dp, phi, x)
        call nested_boundary_radius(x(1), x(2), r)
        write (unit, '(3es24.15)') phi, r, x(3)
    end do
    close (unit)
    do j = 1, 3
        open (newunit=unit, file=trim(refdir)//'/surface_s'//names(j)//'.txt', status='replace')
        write (unit, '(a)') '# phi theta R Z (m) |B|, theta the oracle angle, exact surface'
        do l = 0, nphi - 1
            phi = 2*pi*l/(nphi*NESTED_SEED_NFP)
            do k = 0, ntheta - 1
                theta = 2*pi*k/ntheta
                call on_plane(psi(j), theta, phi, x)
                call oracle%point(x, v, status)
                if (status /= 0) error stop 'fixed_pareto_exact: field on the surface'
                call nested_boundary_radius(x(1), x(2), r)
                write (unit, '(5es24.15)') phi, theta, r, x(3), norm2(v(3:5))
            end do
        end do
        close (unit)
    end do
    allocate (s(101), ps(101), ph(101), io(101), pr(101), st(101))
    s = [(k/100.0_dp, k=0, 100)]
    call oracle%profiles(s, 1e-10_dp, ps, ph, io, pr, st)
    if (any(st /= 0)) error stop 'fixed_pareto_exact: iota(s)'
    open (newunit=unit, file=trim(refdir)//'/iota.txt', status='replace')
    write (unit, '(a)') '# s iota (exact)'
    do k = 1, 101
        write (unit, '(2es24.15)') s(k), io(k)
    end do
    close (unit)
    call oracle%averages(48, averages)
    open (newunit=unit, file=trim(refdir)//'/summary.json', status='replace')
    write (unit, '(a)') '{"code": "exact", "family": "sheared",'
    write (unit, '(a,5(es24.15,a))') ' "eps": ', eps, ', "tau": ', tau, ', "delta": ', delta, &
        ', "saxis": ', saxis, ', "lam": ', lam, ','
    write (unit, '(a,es24.15,a)') ' "deck_boundary_truncation_m": ', truncation, ','
    write (unit, '(a,es24.15,a)') ' "deck_profile_fit_relative": ', fit_error, ','
    write (unit, '(a,es24.15,a)') ' "phiedge": ', flux, ','
    write (unit, '(a,es24.15,a)') ' "volume": ', averages(1), ','
    write (unit, '(a,es24.15,a)') ' "beta": ', averages(4), ','
    write (unit, '(a,es24.15,a)') ' "energy_T2m3": ', averages(1)*(averages(3)/2 - averages(2)), '}'
    close (unit)
    print '(a,es12.4,a,es12.4,a,es12.4)', 'deck boundary truncation (m) ', truncation, &
        '  profile fit ', fit_error, '  beta ', averages(4)

contains

    subroutine coefficient(key, value)
        character(*), intent(in) :: key
        real(dp), intent(in) :: value
        if (abs(value) > 1e-15_dp) write (unit, '(1x,a,a,i0,a,i0,a,es25.16,a)') key, '(', n, ',', m, ') = ', value, ','
    end subroutine

    subroutine on_plane(level, angle, plane, point)
        ! point of the exact surface psi = level at the oracle angle on the
        ! plane phi = plane (rho^2 = 2 psi in the sheared family), as in
        ! nested_oracle_t%boundary
        real(dp), intent(in) :: level, angle, plane
        real(dp), intent(out) :: point(3)
        real(dp) :: lo, hi, t, jac, ray, radius
        integer :: it
        lo = plane - pi/2; hi = plane + pi/2
        do it = 1, 60
            t = (lo + hi)/2
            call oracle%surface(sqrt(2*level), angle, t, point, jac)
            call nested_ray(point(1), point(2), plane, ray, radius)
            if (ray < 0) then
                lo = t
            else
                hi = t
            end if
        end do
        if (radius <= 0 .or. abs(ray) > 1e-11_dp .or. .not. all(ieee_is_finite(point))) &
            error stop 'fixed_pareto_exact: no surface point on the plane'
    end subroutine
end program
