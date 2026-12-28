program test_nested_error
    !! Error band of coarse equilibria (docs/spline-fourier-map.md#error-bands) against a cold
    !! solve with far more elements and harmonics: they contain the true error and are not
    !! far too wide, for a rotating ellipse with pressure, with and without a sheet current.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_boundary, &
        sf_map_set_profiles, sf_map_initial, sf_map_report_t, sf_map_free_boundary, sf_map_energy, SF_R, SF_Z
    use milca_spline_fourier_trust, only: sf_trust_problem_t, sf_trust_init
    use milca_spline_fourier_free_boundary, only: sf_vacuum_t
    use milca_nested_solver, only: nested_fixed_boundary, nested_ladder, nested_options_t, nested_resized
    use milca_nested_error, only: nested_band_t, nested_error_band, nested_distance, nested_quantities, &
        band_name
    use milca_toroidal_profile, only: toroidal_profile_t
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    !> Largest band over error of the surfaces: (1 + q)/(1 - q) at the largest accepted ratio q = 0.8
    real(dp), parameter :: widest = 9
    type(nested_options_t), parameter :: options = nested_options_t(tolerance=1e-10_dp)
    integer :: failures = 0
    ! iota from 0.86 to 0.98 lies between the resonances 5/6 and 5/5
    call compare('smooth', 0.86_dp, [real(dp) ::])
    call compare('sheet', 0.86_dp, [0.4_dp])
    ! (m, n) = (5, 5)*k with iota = 6/5 inside: harmonics beyond the first cutoff act
    call resonant()
    call free_edge()
    call ladder()
    if (failures > 0) error stop 1
    print '(a)', 'PASS error bands of nested equilibria'
contains
    subroutine check(name, ok)
        character(*), intent(in) :: name
        logical, intent(in) :: ok
        print '(2a)', merge('ok   ', 'FAIL ', ok), name
        if (.not. ok) failures = failures + 1
    end subroutine check

    subroutine compare(name, iota, sheet)
        character(*), intent(in) :: name
        real(dp), intent(in) :: iota, sheet(:)
        type(sf_map_t) :: coarse, fine
        type(nested_band_t) :: band
        real(dp) :: distance, gradient, truth(6)
        integer :: status, k
        call solve(6, 2, 4, 5, iota, sheet, coarse, gradient)
        call nested_error_band(coarse, options, gradient, band, status)
        call check(name//': band', status == 0)
        call solve(10, 4, 8, 5, iota, sheet, fine, gradient)
        call nested_distance(coarse, fine, distance, status)
        print '(2(a,es10.2),a,f6.2)', 'surfaces: band ', band%surfaces, ' m, error ', distance, &
            ' m, ratio ', band%ratio
        call check(name//': converges', band%converging)
        call check(name//': band of the surfaces holds the error', band%surfaces >= distance)
        call check(name//': and is no wider than needed', band%surfaces <= widest*distance)
        ! pressure energy and axis: the others are fixed by the boundary and the profiles, or
        ! stationary, with errors like those of the reference
        call nested_quantities(fine, truth, status)
        do k = 2, 4, 2
            print '(a20,3es13.5)', band_name(k), band%value(k), truth(k), abs(band%corrected(k) &
                - band%value(k)) + band%band(k)
            call check(name//': band of '//trim(band_name(k)), abs(band%value(k) - truth(k)) <= &
                abs(band%corrected(k) - band%value(k)) + band%band(k))
        end do
    end subroutine compare

    subroutine resonant()
        type(sf_map_t) :: coarse, fine
        type(nested_band_t) :: band
        real(dp) :: distance, gradient
        integer :: status
        call solve(4, 2, 3, 5, 1.13_dp, [real(dp) ::], coarse, gradient)
        call nested_error_band(coarse, options, gradient, band, status)
        call check('resonant: band', status == 0)
        call solve(8, 4, 5, 5, 1.13_dp, [real(dp) ::], fine, gradient)
        call nested_distance(coarse, fine, distance, status)
        print '(2(a,es10.2),a,f6.2)', 'resonant: band ', band%surfaces, ' m, error at least ', distance, &
            ' m, ratio ', band%ratio
        call check('resonant: no band below the error', band%surfaces >= distance)
    end subroutine resonant

    subroutine free_edge()
        !! The free-edge solver projects its start on the slice angle and moves the edge alone. A start with
        !! fewer harmonics therefore has to be nested and on the slice already.
        type(sf_map_t) :: fine, coarse
        type(toroidal_profile_t) :: profile
        type(sf_vacuum_t), target :: unused
        type(sf_trust_problem_t) :: problem
        type(nested_options_t) :: slice
        real(dp), allocatable :: x(:)
        real(dp) :: boundary(4, -1:1, 0:8), energy, jacobian, moved
        integer :: status
        call sf_map_init(fine, 2, 8, 2, 6, 5, 0, 0, 0, status, harmonic=.true.)
        call check('free edge: grid', status == 0)
        profile%iota = [0.42_dp]; profile%pressure = [0.0_dp]
        call sf_map_set_profiles(fine, profile, pi)
        boundary = 0
        boundary(1, 0, 0:2) = [5.0_dp, 1.0_dp, 0.12_dp]; boundary(4, 0, 1) = 1.3_dp
        boundary(1, 1, 1) = -0.2_dp; boundary(4, 1, 1) = 0.2_dp
        boundary(1, 0, 7) = 0.03_dp; boundary(4, 1, 8) = 0.02_dp
        call sf_map_set_boundary(fine, boundary, 1, status)
        call sf_map_initial(fine, [5.0_dp, 0.0_dp, 0.0_dp], [0.0_dp, 0.0_dp, 0.0_dp], status)
        call check('free edge: map', status == 0)
        call sf_map_free_boundary(fine)
        slice = options; slice%trust = .true.; slice%slice = .true.
        call nested_resized(fine, .false., slice, coarse, status)
        call check('free edge: fewer harmonics', status == 0 .and. coarse%mpol == 6)
        call sf_map_energy(coarse, energy, status, min_jacobian=jacobian)
        call check('free edge: nested', status == 0 .and. jacobian > 0)
        call sf_trust_init(problem, coarse, unused, x, status, slice=.true.)
        call problem%retract(x, status)
        associate (edge => coarse%nbasis)
            moved = maxval(abs(problem%map%y(edge, :, SF_R:SF_Z) - coarse%y(edge, :, SF_R:SF_Z)))
        end associate
        print '(a,es10.2,a)', 'free edge: the projection moves it by ', moved, ' m'
        ! minor radius 1 m, Gauss-Newton to round-off
        call check('free edge: on the slice', status == 0 .and. moved < 1e-8_dp)
    end subroutine free_edge

    subroutine ladder()
        !! From the coarser grids the solver reaches the equilibrium of the cold start in fewer steps, with
        !! prescribed iota and with the current of that equilibrium.
        type(sf_map_t) :: start, cold, map
        type(sf_map_report_t) :: report, direct
        real(dp), allocatable :: slope(:)
        real(dp) :: gradient, energy, reference, distance
        character(8) :: name
        integer :: status, k
        call begin(8, 3, 16, 3, 0.86_dp, [real(dp) ::], start)
        do k = 1, 2
            name = merge('iota    ', 'current ', k == 1)
            if (k == 2) then
                allocate (slope(start%nrad))
                call sf_map_energy(cold, energy, status, gchip=slope)
                start%current_target = slope/(start%wrad*2*pi*4e-7_dp*pi/start%mu0)
            end if
            cold = start
            call nested_fixed_boundary(cold, options, direct, status)
            call check('ladder, '//trim(name)//': cold start', status == 0)
            map = start
            call nested_ladder(map, options, gradient)
            call check('ladder, '//trim(name)//': gradient of the cold start', &
                abs(gradient/direct%initial_gradient - 1) < 1e-10_dp)
            call nested_fixed_boundary(map, options, report, status, gradient)
            call nested_distance(map, cold, distance, status)
            call sf_map_energy(map, energy, status)
            call sf_map_energy(cold, reference, status)
            print '(a,2(a,i0),2(a,es9.2))', trim(name), ': steps ', report%iterations, ' for ', &
                direct%iterations, ', distance (m) ', distance, ', energy ', energy/reference - 1
            call check('ladder, '//trim(name)//': same equilibrium', distance < 1e-6_dp .and. &
                abs(energy/reference - 1) < 1e-13_dp)
            call check('ladder, '//trim(name)//': fewer steps', report%iterations < direct%iterations)
            call check('ladder, '//trim(name)//': minimum', report%negative == 0)
        end do
    end subroutine ladder

    subroutine begin(mpol, ntor, elements, degree, iota, sheet, map)
        integer, intent(in) :: mpol, ntor, elements, degree
        real(dp), intent(in) :: iota, sheet(:)
        type(sf_map_t), intent(out) :: map
        type(toroidal_profile_t) :: profile
        real(dp) :: boundary(4, -1:1, 0:2)
        integer :: status
        call sf_map_init(map, 5, mpol, ntor, elements, degree, 0, 0, 0, status, harmonic=.true., &
            interfaces=sqrt(sheet))
        call check('grid', status == 0)
        profile%iota = [iota, 0.1_dp]
        profile%pressure = 4e-7_dp*pi*[1.0e4_dp, -1.0e4_dp]
        call profile%set_steps(sheet, 0*sheet + 0.02_dp, 0*sheet)
        call sf_map_set_profiles(map, profile, pi)
        boundary = 0
        boundary(1, 0, 0) = 5; boundary(1, 0, 1) = 1; boundary(4, 0, 1) = 1
        boundary(1, 1, 1) = -0.25_dp; boundary(4, 1, 1) = 0.25_dp
        call sf_map_set_boundary(map, boundary, 1, status)
        call sf_map_initial(map, [5.0_dp, 0.0_dp], [0.0_dp, 0.0_dp], status)
    end subroutine begin

    subroutine solve(mpol, ntor, elements, degree, iota, sheet, map, gradient)
        integer, intent(in) :: mpol, ntor, elements, degree
        real(dp), intent(in) :: iota, sheet(:)
        type(sf_map_t), intent(out) :: map
        real(dp), intent(out) :: gradient
        type(sf_map_report_t) :: report
        integer :: status
        call begin(mpol, ntor, elements, degree, iota, sheet, map)
        call nested_fixed_boundary(map, options, report, status)
        if (status /= 0) print '(a,i0,a,es9.2)', 'solve: status ', status, ', gradient ', &
            report%gradient/report%initial_gradient
        call check('solve', status == 0)
        gradient = report%initial_gradient
    end subroutine solve
end program test_nested_error
