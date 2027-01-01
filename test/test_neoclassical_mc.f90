! Monte Carlo radial fluxes (milca_neoclassical_mc) against the deterministic
! drift-kinetic solutions of the same surface (docs/ambipolar-electric-field.md).
program test_neoclassical_mc
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_boozer_file, only: boozer_file_t, boozer_surface_t, load_boozer_file, &
        boozer_surface, BOOZER_OK
    use milca_dk_surface_device, only: dk_surface_geometry, DKS_OK
    use milca_dk_mono, only: mono_coefficients_t, mono_coefficients_3d, MONO_OK
    use milca_dk_ambipolar, only: ambipolar_surface_t, ambipolar_point_t, ambipolar_current, &
        AMBIPOLAR_OK
    use milca_dk_collop, only: collop_species_t, collop_make_grid, COLLOP_OK
    use milca_neoclassical_mc
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), qe = 1.602176634e-19_dp, me = 9.1093837015e-31_dp, &
        mp = 1.67262192369e-27_dp, a = 0.5_dp, place = 0.25_dp, lnlambda = 17, te0 = 600, ti0 = 500
    integer, parameter :: nper = 5
    character(16) :: check
    type(boozer_file_t) :: eq
    type(boozer_surface_t) :: surf
    type(nmc_field_t) :: f
    type(nmc_plasma_t) :: p
    real(dp), allocatable :: b(:, :)
    real(dp) :: b0, q, ig, kappa, psi_r
    integer :: status
    call get_command_argument(1, check)
    call write_file('neoclassical_mc_'//trim(check)//'.bc')
    call load_boozer_file('neoclassical_mc_'//trim(check)//'.bc', eq, status)
    if (status /= BOOZER_OK) error stop 'file'
    call nmc_field(f, eq, a, 0.1_dp, 0.4_dp, [24, 32, 32], status)
    if (status /= NMC_OK) error stop 'field'
    call boozer_surface(eq, (place/a)**2, surf, status)
    call dk_surface_geometry(surf, 21, 21, b, b0, q, ig, kappa, status)
    if (status /= DKS_OK) error stop 'surface'
    psi_r = surf%psi_prime*2*place/a**2
    select case (check)
    case ('local'); call local()
    case ('global'); call global()
    case ('energy'); call energy()
    case default; error stop 'unknown check'
    end select
contains
    ! A torus with a helical ripple and a toroidal current:
    ! B/T = 1 - r/R cos(theta) - 0.08 (r/a)^2 cos(2 theta - 5 zeta).
    subroutine write_file(name)
        character(*), intent(in) :: name
        integer, parameter :: ns = 16
        real(dp), parameter :: big_r = 6
        real(dp) :: s, r
        integer :: u, k
        open (newunit=u, file=name, status='replace', action='write')
        write (u, '(a)') 'CC test', ' m0b  n0b nsurf nper flux/[Tm^2]     a/[m]     R/[m]'
        write (u, '(4i5,es15.6,2f10.5)') 2, 1, ns, nper, pi*a**2, a, big_r
        do k = 1, ns
            s = 0.02_dp + 0.96_dp*(k - 1)/(ns - 1)
            r = a*sqrt(s)
            write (u, '(a)') ' s iota curr_pol/nper curr_tor pprime sqrt g(0,0)', ' [A] [A] dp/ds,[Pa] (dV/ds)/nper'
            write (u, '(6es17.8)') s, 0.9_dp + 0.1_dp*s, big_r/(2e-7_dp*nper), 2e5_dp*s, 0.0_dp, &
                2*pi**2*big_r*a**2/nper
            write (u, '(a)') ' m n r/[m] z/[m] (phib-phi)*nper/twopi bmn/[T]'
            write (u, '(2i5,4es17.8)') 0, 0, big_r, 0.0_dp, 0.0_dp, 1.0_dp
            write (u, '(2i5,4es17.8)') 1, 0, r, r, 0.0_dp, -r/big_r
            write (u, '(2i5,4es17.8)') 2, 1, 0.0_dp, 0.0_dp, 0.0_dp, -0.08_dp*s
        end do
        close (u)
    end subroutine write_file

    subroutine plasma(species, er)
        integer, intent(in) :: species
        real(dp), intent(in) :: er
        integer, parameter :: n = 30
        real(dp) :: r(n), t(n, 2)
        integer :: k
        r = [(0.05_dp + 0.4_dp*(k - 1)/(n - 1), k=1, n)]
        t(:, 1) = te0*(1 - (r/a)**2)
        t(:, 2) = ti0*(1 - (r/a)**2)
        call nmc_plasma(p, f, r, spread(density(r), 2, 2), t, spread(er, 1, n), [me, mp], &
            [-1.0_dp, 1.0_dp], species, lnlambda, status)
        if (status /= NMC_OK) error stop 'plasma'
    end subroutine plasma

    elemental real(dp) function density(r)
        real(dp), intent(in) :: r
        density = 5e19_dp*(1 - (r/a)**2/2)
    end function density

    ! D of one speed with and without electric field against the block
    ! elimination in Legendre polynomials and Fourier points, in the 1/nu regime,
    ! where E x B lowers D, and at the plateau.
    subroutine local()
        real(dp), parameter :: nu_star(3) = [2e-2_dp, 5e-3_dp, 1.0_dp], ratio(3) = [0.0_dp, 1e-2_dp, 1e-2_dp]
        type(nmc_control_t) :: control
        type(nmc_flux_t) :: flux
        type(mono_coefficients_t) :: c, fine
        real(dp) :: v, expected, resolution, rate
        integer :: k
        call plasma(1, 0.0_dp)
        v = 1e7_dp
        do k = 1, 3
            control = nmc_control_t(markers=merge(4000, 8000, k == 2), speed=v, nu=nu_star(k)*v*abs(surf%iota)/6, &
                phi_prime=-ratio(k)*v/psi_r)
            call nmc_run(f, p, control, [place], flux, status)
            if (status /= NMC_OK) error stop 'run'
            rate = control%phi_prime/(1 + ig*surf%iota)/v
            call mono_coefficients_3d(b, nper, q, ig, kappa, control%nu/v, 60, c, status, omega_e=rate)
            if (status /= MONO_OK) error stop 'deterministic'
            call mono_coefficients_3d(b, nper, q, ig, kappa, control%nu/v, 90, fine, status, omega_e=rate)
            expected = (surf%g_cov*me/(surf%iota*qe*b0))**2*v**3*fine%d11/psi_r**2
            resolution = abs(c%d11/fine%d11 - 1)
            print '(a,2es10.2,a,es13.5,a,es9.1,a,es13.5,a,es9.1)', 'nu*, v_E', nu_star(k), ratio(k), &
                ' D', flux%d(1, 1), ' +-', flux%d_error(1, 1), ' deterministic', expected, &
                ' change with degree', resolution
            if (flux%d_error(1, 1) > 0.07_dp*expected) error stop 'noise'
            if (resolution > 5e-3_dp) error stop 'resolution'
            if (abs(flux%d(1, 1) - expected) > 4*flux%d_error(1, 1)) error stop 'D'
        end do
    end subroutine local

    ! Orbits of a small width through the full field give the fluxes of the
    ! surface, for each drive and for the energy. Ions in E_r, so that the sign of
    ! the charge and the E x B drift count. The width keeps the diffusion of fast ions
    ! over the whole run far below the 2 cm in which markers start: at width 0.01
    ! the share of dT/dr is 10 % too small because markers leave and none come in.
    subroutine global()
        type(nmc_control_t) :: control
        type(nmc_flux_t) :: flux
        type(ambipolar_surface_t) :: s
        type(ambipolar_point_t) :: point
        real(dp), parameter :: er = 3e3_dp
        real(dp) :: x, te, ti
        integer :: k
        call plasma(2, er)
        control = nmc_control_t(markers=96000, global=.true., width=0.001_dp, longest=200.0_dp, &
            start=[place - 0.01_dp, place + 0.01_dp])
        call nmc_run(f, p, control, [place - 0.01_dp, place + 0.01_dp], flux, status)
        if (status /= NMC_OK) error stop 'run'
        x = place/a
        te = te0*(1 - x**2); ti = ti0*(1 - x**2)
        s%b = b; s%nper = nper; s%n_leg = 60; s%q = q; s%i_over_g = ig; s%kappa = kappa; s%psi_r = psi_r
        s%species = [collop_species_t(me, -1.0_dp, density(place), te*qe), &
            collop_species_t(mp, 1.0_dp, density(place), ti*qe)]
        s%lnlambda = reshape(spread(lnlambda, 1, 4), [2, 2])
        s%dln_n = spread(-x/a/(1 - x**2/2), 1, 2)
        s%dln_t = spread(-2*x/a/(1 - x**2), 1, 2)
        call collop_make_grid(5.0_dp, 6, 5, s%grid, status)
        if (status /= COLLOP_OK) error stop 'grid'
        call ambipolar_current(s, er, point, status)
        if (status /= AMBIPOLAR_OK) error stop 'deterministic'
        do k = 1, 3
            print '(a,i2,2(a,2es13.4),2(a,es9.1))', 'drive', k, '  Gamma, Q', flux%gamma(1, k), flux%q(1, k), &
                '  deterministic', point%gamma_part(2, k), point%q_part(2, k), '  +-', flux%gamma_error(1, k), &
                ' ', flux%q_error(1, k)
            if (flux%gamma_error(1, k) > 0.08_dp*abs(flux%gamma(1, k))) error stop 'noise'
            if (abs(flux%gamma(1, k) - point%gamma_part(2, k)) > 4*flux%gamma_error(1, k)) error stop 'Gamma'
            if (abs(flux%q(1, k) - point%q_part(2, k)) > 4*flux%q_error(1, k)) error stop 'Q'
        end do
    end subroutine global

    ! The orbit in the electric field conserves m v^2/2 + Z e Phi: v from the
    ! pitch and moment against v from the energy, with an error that falls with
    ! the step. Ions lose their kinetic energy share Z e E_r dr over a step.
    subroutine energy()
        type(nmc_control_t) :: control
        type(nmc_flux_t) :: flux
        real(dp) :: error(2)
        integer :: k
        call plasma(2, 2e4_dp)
        do k = 1, 2
            control = nmc_control_t(markers=200, global=.true., step=0.5_dp**k, c0=0.1_dp, c1=0.1_dp, &
                start=[0.2_dp, 0.3_dp])
            call nmc_run(f, p, control, [0.2_dp, 0.3_dp], flux, status)
            if (status /= NMC_OK) error stop 'run'
            error(k) = flux%energy_error
        end do
        print '(a,2es12.3)', 'change of v^2 in a step of 0.5 and 0.25 m', error
        if (error(2) > 1e-5_dp .or. error(2) > error(1)/4) error stop 'energy'
    end subroutine energy
end program test_neoclassical_mc
