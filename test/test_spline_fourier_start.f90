program test_spline_fourier_start
    ! The harmonic start map (milca_spline_fourier_start) of sections that
    ! are star-shaped about no point passes the certified fold check on the
    ! doubled angular grid, while the straight-line starts about the centroid
    ! axis fold: a synthetic crescent and the public ARIES-CS-like deck n3are
    ! (argument: its VMEC input).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_boundary, &
        sf_map_initial, sf_map_centroid_axis, sf_map_fold_check, sf_map_point, &
        sf_map_set_profiles, sf_map_energy, SF_OK
    use milca_spline_fourier_start, only: sf_map_harmonic_start, sf_map_prolong
    use milca_spline_fourier_surfaces, only: sf_surfaces_t, sf_to_surfaces
    use milca_toroidal_profile, only: toroidal_profile_t
    use milca_equilibrium_import, only: imported_equilibrium_t, IMPORT_OK
    use milca_import_any, only: import_equilibrium
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp), allocatable :: boundary(:, :, :)
    type(imported_equilibrium_t) :: eq
    character(1024) :: deck
    integer :: nb, mb
    logical :: ok
    ok = .true.
    call crescent(boundary)
    call check('crescent', 2, ubound(boundary, 3), 1, boundary)
    if (command_argument_count() >= 1) then
        call get_command_argument(1, deck)
        call import_equilibrium(trim(deck), 'vmec', eq)
        if (eq%status /= IMPORT_OK) error stop 'test_spline_fourier_start: n3are deck'
        nb = ubound(eq%rbc, 1); mb = ubound(eq%rbc, 2)
        deallocate (boundary); allocate (boundary(4, -nb:nb, 0:mb))
        boundary = 0
        boundary(1, :, :) = eq%rbc; boundary(4, :, :) = eq%zbs
        call check('n3are', eq%nfp, mb, nb, boundary)
    end if
    if (.not. ok) error stop 'FAIL spline-Fourier harmonic start'
    print '(a)', 'PASS spline-Fourier harmonic start'
contains

    subroutine crescent(b)
        ! x = 4 + (1 + 0.3 cos t) exp(i (pi + 1.8 sin t)), a crescent whose
        ! tangent lines leave no common interior point, cut to m <= 6 and
        ! shifted along a helix of nfp = 2
        real(dp), allocatable, intent(out) :: b(:, :, :)
        integer, parameter :: nt = 4096, mb = 6
        complex(dp) :: x(nt)
        real(dp) :: t(nt)
        integer :: i, m
        t = [(2*pi*(i - 1)/nt, i=1, nt)]
        x = 4 + (1 + 0.3_dp*cos(t))*exp(cmplx(0, pi + 1.8_dp*sin(t), dp))
        allocate (b(4, -1:1, 0:mb))
        b = 0
        do m = 0, mb
            b(1, 0, m) = merge(1, 2, m == 0)*sum(real(x)*cos(m*t))/nt
            b(4, 0, m) = 2*sum(aimag(x)*sin(m*t))/nt
        end do
        b(1, 1, 0) = 0.2_dp; b(4, 1, 0) = -0.15_dp
    end subroutine

    subroutine check(name, nfp, mpol, ntor, b)
        character(*), intent(in) :: name
        integer, intent(in) :: nfp, mpol, ntor
        real(dp), intent(in) :: b(:, -ntor:, 0:)
        type(sf_map_t) :: map
        real(dp) :: raxis(0:ntor), zaxis(0:ntor), bound
        integer :: status, count0, count1, rate
        logical :: folded, straight_folded
        call sf_map_init(map, nfp, mpol, ntor, 8, 3, 0, 0, 0, status, harmonic=.true.)
        if (status /= SF_OK) error stop 'test_spline_fourier_start: init'
        call sf_map_set_boundary(map, b, ntor, status)
        if (status /= SF_OK) error stop 'test_spline_fourier_start: boundary'
        call sf_map_centroid_axis(map, raxis, zaxis)
        call sf_map_initial(map, raxis, zaxis, status)
        call sf_map_fold_check(map, folded, bound)
        call sf_map_initial(map, raxis, zaxis, status, straight=.true.)
        call sf_map_fold_check(map, straight_folded, bound)
        print '(a,a,l2,a,l2)', name, ': rho^m start folds', folded, ', straight start folds', &
            straight_folded
        ! the case is a crescent only if the straight-line starts fold
        ok = ok .and. folded .and. straight_folded
        call system_clock(count0, rate)
        call sf_map_harmonic_start(map, status)
        call system_clock(count1)
        if (status /= SF_OK) then
            print '(a,a,i0)', name, ': harmonic start status ', status
            ok = .false.
            return
        end if
        call sf_map_fold_check(map, folded, bound)
        print '(a,a,l2,a,es10.3,a,f7.2,a)', name, ': harmonic start folds', folded, &
            ', Jacobian bound', bound, ', ', real(count1 - count0, dp)/rate, ' s'
        ok = ok .and. .not. folded .and. bound > 0
        call check_prolong(name, map, b)
    end subroutine

    subroutine check_prolong(name, map, b)
        ! The splines on 16 elements and the modes up to mpol + 2, ntor + 1
        ! contain the state on 8 elements: sf_map_prolong keeps every point.
        character(*), intent(in) :: name
        type(sf_map_t), intent(inout) :: map
        real(dp), intent(in) :: b(:, :, 0:)
        type(sf_map_t) :: fine
        type(toroidal_profile_t) :: profile
        real(dp) :: x(3), y(3), field(3), jac, worst, rho, theta, phi
        integer :: status, i
        call sf_map_init(fine, map%nfp, map%mpol + 2, map%ntor + 1, 16, map%degree, 0, 0, 0, status, &
            harmonic=.true.)
        if (status == SF_OK) call sf_map_set_boundary(fine, b, map%ntor, status)
        if (status == SF_OK) call sf_map_prolong(map, fine, status)
        worst = huge(1.0_dp)
        if (status == SF_OK) then
            ! sf_map_point needs a profile, the compared points do not depend on it
            profile%iota = [0.5_dp]; profile%pressure = [0.0_dp]
            call sf_map_set_profiles(map, profile, 1.0_dp)
            call sf_map_set_profiles(fine, profile, 1.0_dp)
            worst = 0
            do i = 1, 40
                rho = (i - 0.5_dp)/40; theta = 2.4_dp*i; phi = 0.7_dp*i
                call sf_map_point(map, rho, theta, phi, x, field, jac, status)
                call sf_map_point(fine, rho, theta, phi, y, field, jac, status)
                worst = max(worst, maxval(abs(x - y)))
            end do
        end if
        print '(a,a,es10.3)', name, ': largest change of a point by prolongation (m)', worst
        ok = ok .and. worst < 1e-11_dp
        if (status == SF_OK) call check_reference(name, map, fine, b)
    end subroutine

    subroutine check_reference(name, map, fine, b)
        ! A spline lambda becomes the reference of the harmonic one: lambda and the field keep
        ! every point, and the energy is that of the spline lambda with the same coefficients.
        character(*), intent(in) :: name
        type(sf_map_t), intent(in) :: map
        type(sf_map_t), intent(inout) :: fine
        real(dp), intent(in) :: b(:, :, 0:)
        type(sf_map_t) :: free, twin
        type(sf_surfaces_t) :: surfaces, expected
        real(dp) :: x(3), y(3), field(3), other(3), jac, worst, rho, theta, phi, energy(2)
        integer :: status, i, k
        call sf_map_init(free, map%nfp, map%mpol, map%ntor, map%elements, map%degree, 0, 0, 0, status)
        call sf_map_set_boundary(free, b, map%ntor, status)
        call sf_map_set_profiles(free, map%profile, map%phiedge)
        free%y(:, :, 1:2) = map%y(:, :, 1:2)
        do k = 1, free%nmode
            do i = 1, free%nbasis
                if (.not. free%fixed(i, k, 3)) free%y(i, k, 3) = 0.05_dp*sin(3.0_dp*i + 1.7_dp*k)
            end do
        end do
        call sf_map_prolong(free, fine, status)
        ok = ok .and. status == SF_OK .and. allocated(fine%reference)
        worst = 0
        do i = 1, 40
            rho = (i - 0.5_dp)/40; theta = 2.4_dp*i; phi = 0.7_dp*i
            call sf_map_point(free, rho, theta, phi, x, field, jac, status)
            call sf_map_point(fine, rho, theta, phi, y, other, jac, status)
            worst = max(worst, maxval(abs(x - y)), maxval(abs(field - other))/norm2(field))
        end do
        call sf_map_init(twin, fine%nfp, fine%mpol, fine%ntor, fine%elements, fine%degree, 0, 0, 0, status)
        call sf_map_set_boundary(twin, b, map%ntor, status)
        call sf_map_set_profiles(twin, map%profile, map%phiedge)
        twin%y(:, :, 1:2) = fine%y(:, :, 1:2); twin%y(:, :, 3) = fine%reference
        call sf_map_energy(fine, energy(1), status)
        call sf_map_energy(twin, energy(2), status)
        call sf_to_surfaces(fine, 9, surfaces)
        call sf_to_surfaces(twin, 9, expected)
        print '(a,a,3es10.3)', name, ': reference angle, change of a point, energy, surfaces', worst, &
            abs(energy(1)/energy(2) - 1), maxval(abs(surfaces%c - expected%c))
        ok = ok .and. worst < 1e-9_dp .and. abs(energy(1)/energy(2) - 1) < 1e-13_dp .and. &
            maxval(abs(surfaces%c - expected%c)) < 1e-13_dp
    end subroutine
end program test_spline_fourier_start
