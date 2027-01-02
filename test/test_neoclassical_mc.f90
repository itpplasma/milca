! Monte Carlo radial fluxes (milca_neoclassical_mc) against the deterministic
! drift-kinetic solutions of the same surface (docs/ambipolar-electric-field.md).
program test_neoclassical_mc
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_boozer_file, only: boozer_file_t, boozer_surface_t, load_boozer_file, &
        boozer_surface, BOOZER_OK
    use milca_dk_surface_device, only: dk_surface_geometry, DKS_OK
    use milca_dk_mono, only: mono_coefficients_t, mono_coefficients_3d, MONO_OK
    use milca_dk_ambipolar, only: ambipolar_surface_t, ambipolar_point_t, ambipolar_current, &
        ambipolar_logarithms, AMBIPOLAR_OK
    use milca_dk_collop, only: collop_species_t, collop_deflection, collop_make_grid, COLLOP_OK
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
    case ('global'); call global(0.001_dp, 3e3_dp, .false.)
    case ('source'); call global(0.06_dp, 6e2_dp, .true.)
    case ('energy'); call energy()
    case ('errors'); call errors()
    case ('logarithm'); call logarithm()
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

    subroutine plasma(species, er, own)
        integer, intent(in) :: species
        real(dp), intent(in) :: er
        !> Coulomb logarithms of the plasma instead of lnlambda
        logical, intent(in), optional :: own
        integer, parameter :: n = 30
        real(dp) :: r(n), t(n, 2)
        integer :: k
        r = [(0.05_dp + 0.4_dp*(k - 1)/(n - 1), k=1, n)]
        t(:, 1) = te0*(1 - (r/a)**2)
        t(:, 2) = ti0*(1 - (r/a)**2)
        if (present(own)) then
            call nmc_plasma(p, f, r, spread(density(r), 2, 2), t, spread(er, 1, n), [me, mp], &
                [-1.0_dp, 1.0_dp], species, status)
        else
            call nmc_plasma(p, f, r, spread(density(r), 2, 2), t, spread(er, 1, n), [me, mp], &
                [-1.0_dp, 1.0_dp], species, status, lnlambda)
        end if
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
    ! With a source that keeps the profiles this holds also where the markers diffuse through the
    ! whole field, in a bin away from its edges, where markers come back with df = 0. Without
    ! it this run gives 79 % of the particle and 70 % of the energy flux of dT/dr.
    subroutine global(width, er, source)
        real(dp), intent(in) :: width, er
        logical, intent(in) :: source
        type(nmc_control_t) :: control
        type(nmc_flux_t) :: flux
        type(ambipolar_surface_t) :: s
        type(ambipolar_point_t) :: point
        real(dp) :: x, te, ti
        integer :: k
        if (source) then
            call nmc_field(f, eq, a, place - 0.04_dp, place + 0.04_dp, [8, 32, 32], status)
            if (status /= NMC_OK) error stop 'field'
        end if
        call plasma(2, er)
        control = nmc_control_t(markers=96000, global=.true., width=width, longest=200.0_dp, &
            start=[place - 0.01_dp, place + 0.01_dp], source=source)
        if (source) then
            control%markers = 32000; control%c0 = 10; control%c1 = 10
            ! with a part of the field empty at the start the fluxes would be up to 15 % too small
            call nmc_run(f, p, control, [place - 0.01_dp, place + 0.01_dp], flux, status)
            if (status == NMC_OK) error stop 'markers in a part of the field with the source'
            control%start = 0
        end if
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

    ! Runs at nu* = 1 with too long steps and too short times miss the
    ! deterministic D by 5 to 10 %. The change that nmc_changes gives for the cause holds this
    ! distance and has its sign, so that the coarser run is farther away.
    subroutine errors()
        type(nmc_control_t) :: control
        type(nmc_flux_t) :: flux, steps, times
        type(mono_coefficients_t) :: c
        real(dp), parameter :: v = 1e7_dp
        real(dp) :: expected, distance, change, noise
        integer :: k
        call plasma(1, 0.0_dp)
        do k = 1, 2
            control = nmc_control_t(markers=32000, speed=v, nu=v*abs(surf%iota)/6)
            if (k == 1) then
                control%step = 12; control%collision = 0.32_dp
            else
                control%step = 1; control%c0 = 1; control%c1 = 1
            end if
            call nmc_run(f, p, control, [place], flux, status)
            if (status /= NMC_OK) error stop 'run'
            call nmc_changes(f, p, control, [place], flux, steps, times, status)
            if (status /= NMC_OK) error stop 'changes'
            call mono_coefficients_3d(b, nper, q, ig, kappa, control%nu/v, 90, c, status)
            if (status /= MONO_OK) error stop 'deterministic'
            expected = (surf%g_cov*me/(surf%iota*qe*b0))**2*v**3*c%d11/psi_r**2
            distance = flux%d(1, 1)/expected - 1
            if (k == 1) then
                change = steps%d(1, 1)/expected; noise = steps%d_error(1, 1)/expected
            else
                change = times%d(1, 1)/expected; noise = times%d_error(1, 1)/expected
            end if
            print '(3(a,es10.2))', 'distance', distance, ' change', change, ' +-', noise
            if (abs(distance) < 0.03_dp) error stop 'no error to find'
            if (change*distance < 0) error stop 'sign'
            if (abs(distance) > abs(change) + 2*noise) error stop 'distance'
            if (abs(change) < 4*noise) error stop 'noise'
        end do
    end subroutine errors

    ! Scattering with the Coulomb logarithms of the plasma by default: that of each
    ! pair of species from ambipolar_logarithms in the sum over the species.
    subroutine logarithm()
        type(ambipolar_surface_t) :: s
        real(dp), parameter :: r_high = 0.4_dp
        real(dp) :: l(2, 2), part(2), x
        real(dp), allocatable :: share(:)
        call plasma(2, 0.0_dp, own=.true.)
        x = (r_high/a)**2
        s%species = [collop_species_t(me, -1.0_dp, density(r_high), te0*(1 - x)*qe), &
            collop_species_t(mp, 1.0_dp, density(r_high), ti0*(1 - x)*qe)]
        l = ambipolar_logarithms(s%species)
        share = p%share(:, ubound(p%share, 2))
        ! at the largest speed, 6 thermal ones of the ions
        part = density(r_high)*[collop_deflection([6*sqrt(ti0*me/(te0*mp))]), collop_deflection([6.0_dp])]
        print '(a,3f8.3,a,2es14.6)', 'logarithms', l(1, 1), l(2, 1), l(2, 2), ' sum', share(size(share)), &
            dot_product(l(2, :), part)
        if (abs(l(2, 1) - l(2, 2)) < 1) error stop 'equal logarithms'
        if (abs(share(size(share))/dot_product(l(2, :), part) - 1) > 1e-4_dp) error stop 'sum'
    end subroutine logarithm
end program test_neoclassical_mc
