program test_spline_fourier_exact
    ! Spline-Fourier map against exact three-dimensional equilibria with
    ! pressure (milca_nested_oracles). The map gets the exact surfaces, the
    ! toroidal flux and the profiles, and solves for the angle. Its field must
    ! be the exact one and its force J x B - grad p vanish with resolution.
    ! No solve for the surfaces: these states are saddles of the energy with a
    ! nearly singular Hessian (constant or low-order iota).
    ! Usage: test_spline_fourier_exact landreman | sheared | issan
    !        test_spline_fourier_exact deck FILE [landreman-sheared]    (VMEC input)
    ! landreman: integer family, constant iota. sheared: Landreman's sheared
    ! family. issan: integer family without stellarator symmetry (tau /= 0).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_nested_oracles, only: nested_oracle_t, NESTED_INTEGER, NESTED_SHEARED
    use milca_nested_seed_input, only: nested_seed_boundary, nested_seed_profile, &
        NESTED_SEED_NFP, NESTED_SEED_OK
    use milca_toroidal_profile, only: toroidal_profile_t
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_profiles, &
        sf_map_set_boundary, sf_map_eliminate_lambda, sf_map_energy, sf_map_point, SF_OK
    use milca_spline_fourier_start, only: sf_map_project
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    type(nested_oracle_t) :: oracle
    character(256) :: mode, path
    real(dp) :: coarse(2), fine(2), gate(2)
    integer :: degree
    call get_command_argument(1, mode)
    oracle%family = NESTED_INTEGER; oracle%eps = 0.5_dp; oracle%delta = 1.0_dp/64
    degree = 1
    ! gates: twice the errors at the finer resolution
    select case (trim(mode))
    case ('landreman')
        gate = [5.5e-6_dp, 1.9e-3_dp]
    case ('issan')
        oracle%tau = 0.4_dp
        gate = [1.7e-6_dp, 5e-4_dp]
    case ('sheared')
        call set_sheared()
        gate = [3.8e-5_dp, 5.5e-4_dp]
    case ('deck')
        call get_command_argument(2, path)
        call get_command_argument(3, mode)
        if (mode == 'landreman-sheared') call set_sheared()
        if (mode /= '' .and. mode /= 'landreman-sheared') error stop 'unknown deck family'
        call write_deck(trim(path))
        stop
    case default
        error stop 'usage: test_spline_fourier_exact landreman | sheared | issan | deck FILE'
    end select
    call solve(4, 4, 4, coarse)
    call solve(8, 8, 8, fine)
    if (any(fine > coarse/50)) error stop 'the errors do not converge'
    if (any(fine > gate)) error stop 'the errors exceed the gate'
    print '(2a)', 'PASS exact equilibrium: ', trim(mode)
contains

    subroutine set_sheared()
        oracle%family = NESTED_SHEARED
        oracle%eps = 0.6_dp; oracle%saxis = 2.4_dp; oracle%delta = 0.2_dp
        degree = 12
    end subroutine

    subroutine solve(mpol, ntor, nelem, errors)
        integer, intent(in) :: mpol, ntor, nelem
        real(dp), intent(out) :: errors(2)
        type(sf_map_t) :: map
        type(toroidal_profile_t) :: profile
        real(dp), allocatable :: boundary(:, :, :), values(:, :, :, :), psi(:), work(:, :), gradient(:, :, :)
        type(nested_oracle_t) :: inner
        integer, allocatable :: local(:)
        real(dp) :: flux, fit, x(3), b(3), jac, exact(20), sums(2), theta, phi, bc(3), energy, force
        integer :: status, ir, it, ip
        call nested_seed_boundary(oracle, mpol, ntor, boundary, status)
        if (status /= NESTED_SEED_OK) error stop 'boundary'
        call nested_seed_profile(oracle, degree, 1e-7_dp, profile, flux, fit, status)
        if (status /= NESTED_SEED_OK) error stop 'profiles'
        ! the exact boundary runs clockwise in (R, Z), the map counterclockwise
        boundary(:, :, 1:) = boundary(:, ntor:-ntor:-1, 1:)
        boundary(2:4:2, :, 1:) = -boundary(2:4:2, :, 1:)
        profile%iota = -profile%iota
        ! free lambda: the harmonic one holds only in its own poloidal angle
        if (abs(oracle%tau) > 0) then
            call sf_map_init(map, NESTED_SEED_NFP, mpol, ntor, nelem, 5, 0, 0, 0, status, &
                asymmetric=.true.)
        else
            boundary(2:3, :, :) = 0
            call sf_map_init(map, NESTED_SEED_NFP, mpol, ntor, nelem, 5, 0, 0, 0, status)
        end if
        if (status /= SF_OK) error stop 'map'
        call sf_map_set_profiles(map, profile, flux)
        call sf_map_set_boundary(map, boundary, ntor, status)
        if (status /= SF_OK) error stop 'set boundary'
        allocate (values(2, map%nrad, map%ntheta, map%nphi), psi(map%nrad), work(map%nrad, 3), local(map%nrad))
        call oracle%profiles(map%rho**2, 1e-9_dp, psi, work(:, 1), work(:, 2), work(:, 3), local)
        if (any(local /= 0)) error stop 'exact labels'
        inner = oracle
        do ir = 1, map%nrad
            inner%delta = psi(ir)
            do ip = 1, map%nphi
                do it = 1, map%ntheta
                    call inner%boundary(-map%theta(it), map%phi(ip), x, status)
                    if (status /= 0) error stop 'exact surface'
                    values(:, ir, it, ip) = [hypot(x(1), x(2)), x(3)]
                end do
            end do
        end do
        call sf_map_project(map, values, status)
        if (status /= 0) error stop 'start'
        call sf_map_eliminate_lambda(map, status)
        if (status /= SF_OK) error stop 'angle'
        allocate (gradient, mold=map%y)
        call sf_map_energy(map, energy, status, gradient=gradient)
        if (status /= SF_OK) error stop 'energy'
        force = norm2(gradient)
        map%pres = 0
        call sf_map_energy(map, energy, status, gradient=gradient)
        sums = 0
        do ip = 1, 24
            phi = 2*pi*(ip - 0.63_dp)/(24*NESTED_SEED_NFP)
            do it = 1, 24
                theta = 2*pi*(it - 0.63_dp)/24
                do ir = 1, 3
                    call sf_map_point(map, sqrt(0.25_dp*ir), theta, phi, x, b, jac, status)
                    if (status /= SF_OK) error stop 'sample'
                    bc = [b(1)*cos(phi) - b(2)*sin(phi), b(1)*sin(phi) + b(2)*cos(phi), b(3)]
                    call oracle%point([x(1)*cos(phi), x(1)*sin(phi), x(2)], exact, status)
                    if (status /= 0) error stop 'exact field'
                    sums = sums + [sum((bc - exact(3:5))**2), sum(exact(3:5)**2)]
                end do
            end do
        end do
        errors = [sqrt(sums(1)/sums(2)), force/norm2(gradient)]
        print '(a,3i3,a,2es10.2)', 'modes, elements', mpol, ntor, nelem, &
            ': field error, force over the force without pressure', errors
    end subroutine

    subroutine write_deck(file)
        character(*), intent(in) :: file
        integer, parameter :: mmax = 8, nmax = 8
        real(dp), allocatable :: boundary(:, :, :)
        type(toroidal_profile_t) :: profile
        real(dp) :: flux, fit
        integer :: m, n, u, status
        logical :: sheared
        sheared = oracle%family == NESTED_SHEARED
        call nested_seed_boundary(oracle, mmax, nmax, boundary, status)
        if (status /= NESTED_SEED_OK) error stop 'boundary'
        if (maxval(abs(boundary(2:3, :, :))) > 1e-12_dp) error stop 'the boundary is not symmetric'
        call nested_seed_profile(oracle, degree, merge(1e-7_dp, 1e-8_dp, sheared), profile, flux, fit, status)
        if (status /= NESTED_SEED_OK) error stop 'profiles'
        open (newunit=u, file=file, status='replace')
        write (u, '(a)') '&INDATA', ' LASYM = F, NCURR = 0, GAMMA = 0,'
        write (u, '(3(a,i0),a)') ' NFP = ', NESTED_SEED_NFP, ', MPOL = ', merge(14, mmax + 1, sheared), &
            ', NTOR = ', merge(10, nmax, sheared), ','
        write (u, '(a,es24.16,a)') ' PHIEDGE = ', flux, ','
        write (u, '(a,*(es24.16,1x))') ' AI = ', profile%iota
        write (u, '(a,*(es24.16,1x))') ' AM = ', profile%pressure/(4e-7_dp*pi)
        if (sheared) then
            write (u, '(a)') ' NS_ARRAY = 12, 25, 101,', ' FTOL_ARRAY = 1e-11, 1e-12, 1e-13,', &
                ' NITER_ARRAY = 1200, 2500, 15000,'
        else
            write (u, '(a)') ' NS_ARRAY = 12, 25, 51,', ' FTOL_ARRAY = 1e-10, 1e-12, 1e-13,', &
                ' NITER_ARRAY = 4000, 6000, 10000,'
        end if
        do m = 0, mmax
            do n = -nmax, nmax
                if (abs(boundary(1, n, m)) > 1e-14_dp) &
                    write (u, '(a,i0,a,i0,a,es24.16,a)') ' RBC(', n, ',', m, ') = ', boundary(1, n, m), ','
                if (abs(boundary(4, n, m)) > 1e-14_dp) &
                    write (u, '(a,i0,a,i0,a,es24.16,a)') ' ZBS(', n, ',', m, ') = ', boundary(4, n, m), ','
            end do
        end do
        write (u, '(a)') '/'
        close (u)
    end subroutine
end program
