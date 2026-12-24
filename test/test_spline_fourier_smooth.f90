program test_spline_fourier_smooth
    ! Precise quasi-axisymmetric stellarator at 1 % beta, unstable to a mode of its own field
    ! period (examples/stability/precise_qa.nml). With more harmonics the energy minimum moves
    ! to a rippled state. With the soft modes held the force error in space, measured on the
    ! flux-coordinate equilibrium and not in the energy, falls instead.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_profiles, &
        sf_map_set_boundary, sf_map_report_t
    use milca_spline_fourier_start, only: sf_map_start
    use milca_toroidal_profile, only: toroidal_profile_t
    use milca_nested_solver, only: nested_options_t, nested_smooth, nested_fixed_boundary
    use milca_spline_fourier_flux, only: sf_flux
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_force_error
    implicit none
    real(dp), parameter :: mu0 = 4e-7_dp*acos(-1.0_dp)
    type(nested_options_t) :: options
    type(sf_map_t) :: map
    type(sf_map_report_t) :: report
    real(dp) :: coarse, fine, finest, rippled
    integer :: status
    options%tolerance = 1e-9_dp
    call start(map, 6, 5)
    call nested_fixed_boundary(map, options, report, status)
    coarse = error_of('minimum')
    call start(map, 8, 6)
    call nested_fixed_boundary(map, options, report, status)
    rippled = error_of('minimum')
    call start(map, 8, 6)
    call nested_smooth(map, [6, 5], options, report, status)
    fine = error_of('smooth ')
    if (report%held < 1 .or. report%negative < 1) error stop 'the state is stable'
    call start(map, 10, 8)
    call nested_smooth(map, [6, 5], options, report, status)
    finest = error_of('smooth ')
    if (.not. (rippled > 3*coarse .and. fine < 0.5_dp*coarse .and. finest < 0.7_dp*fine)) &
        error stop 'force error does not fall'
    print '(a)', 'PASS smooth state'
contains
    subroutine start(map, m, n)
        type(sf_map_t), intent(out) :: map
        integer, intent(in) :: m, n
        type(toroidal_profile_t) :: profile
        real(dp) :: rbc(-3:3, 0:3), zbs(-3:3, 0:3), boundary(4, -3:3, 0:3), phiedge
        real(dp) :: iota(0:2), pressure(0:1), raxis_cc(0:1), zaxis_cs(0:1)
        integer :: nfp, mpol, ntor, unit, map_mpol, map_ntor, smooth_start(2), &
            radial_elements, max_iterations
        character(200) :: path, message, wout_file
        namelist /nested_input/ nfp, mpol, ntor, phiedge, rbc, zbs, iota, pressure, raxis_cc, &
            zaxis_cs, map_mpol, map_ntor, smooth_start, radial_elements, max_iterations, &
            wout_file
        call get_command_argument(1, path)
        rbc = 0; zbs = 0
        open (newunit=unit, file=path, status='old', action='read')
        read (unit, nml=nested_input)
        close (unit)
        call sf_map_init(map, nfp, m, n, 8, 5, 0, 0, 0, status, harmonic=.true.)
        if (status /= 0) error stop 'init'
        boundary = 0; boundary(1, :, :) = rbc; boundary(4, :, :) = zbs
        call sf_map_set_boundary(map, boundary, 3, status)
        if (status /= 0) error stop 'boundary'
        profile%iota = iota(0:2); profile%pressure = mu0*pressure(0:1)
        call sf_map_set_profiles(map, profile, phiedge)
        call sf_map_start(map, status, message, hint_r=raxis_cc, hint_z=zaxis_cs)
        if (status /= 0) error stop 'start'
    end subroutine start

    real(dp) function error_of(name) result(error)
        character(*), intent(in) :: name
        type(vmec_flux_t) :: equilibrium
        if (status /= 0) error stop 'solve'
        call sf_flux(map, 401, 1.0_dp, equilibrium)
        error = vmec_force_error(equilibrium)
        print '(2(a,i0),a,es10.2)', name//' with m <= ', map%mpol, ', n <= ', map%ntor, &
            ': force error ', error
    end function error_of
end program test_spline_fourier_smooth
