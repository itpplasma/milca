program test_packed_elements
    !! Elements packed at a steep edge (docs/spline-fourier-map.md#packed-elements) against a uniform
    !! mesh with far more of them, and the output surfaces that resolve them.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_boundary, &
        sf_map_set_profiles, sf_map_initial, sf_map_report_t
    use milca_spline_fourier_surfaces, only: sf_surface_count
    use milca_spline_fourier_flux, only: sf_flux
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_force_error
    use milca_nested_solver, only: nested_fixed_boundary, nested_options_t, nested_resized
    use milca_nested_error, only: nested_distance
    use milca_toroidal_profile, only: toroidal_profile_t
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), uniform(2) = [0.0_dp, 1.0_dp]
    !> rho at equal shares of the elements: widths 0.3, 0.3, 0.2, 0.08, 0.06, 0.06
    real(dp), parameter :: steep(7) = [0.0_dp, 0.3_dp, 0.6_dp, 0.8_dp, 0.88_dp, 0.94_dp, 1.0_dp]
    type(nested_options_t), parameter :: options = nested_options_t(tolerance=1e-10_dp)
    type(sf_map_t) :: reference, even, packed, finer
    real(dp) :: far_even, far_packed, error(5)
    integer :: status, ns, failures = 0
    call solve(60, uniform, reference)
    call solve(12, uniform, even)
    call solve(12, steep, packed)
    ns = sf_surface_count(packed)
    error = [force(reference, 401), force(even, 401), force(packed, ns), force(packed, 2*ns), &
        force(packed, 101)]
    print '(a,5es10.2)', 'force error: 60 uniform, 12 uniform, 12 packed, twice, a quarter '// &
        'of its surfaces', error
    ! the pressure falls within 1.5 uniform and 4 packed elements
    call check('packed elements lower the force error', &
        error(3) < error(2)/5 .and. error(1) < error(3)/5)
    call check('the surfaces of the output resolve it', &
        abs(error(4) - error(3)) < 0.1_dp*error(3) .and. error(5) > 2*error(3))
    call nested_distance(even, reference, far_even, status)
    call nested_distance(packed, reference, far_packed, status)
    print '(2(a,es10.2))', 'surfaces from the reference [m]: uniform ', far_even, &
        ', packed ', far_packed
    call check('and bring the surfaces to the reference', far_packed < far_even/4)
    call nested_resized(packed, .true., options, finer, status)
    call check('a finer mesh keeps the packing', status == 0 .and. finer%elements == 18 .and. &
        abs(finer%breaks(17) - 0.98_dp) < 1e-12_dp)
    call sf_map_init(finer, 1, 2, 0, 24, 5, 0, 0, 0, status, harmonic=.true., &
        packing=[0.0_dp, 0.95_dp, 1.0_dp])
    call check('surfaces follow the smallest element', &
        status == 0 .and. sf_surface_count(finer) == 961)
    call sf_map_init(finer, 1, 2, 0, 12, 5, 0, 0, 0, status, harmonic=.true., &
        packing=steep, interfaces=[0.7_dp])
    call check('a sheet stays in place', &
        status == 0 .and. count(abs(finer%breaks - 0.7_dp) <= 0) == 5)
    if (failures > 0) error stop 1
    print '(a)', 'PASS packed elements'
contains
    subroutine check(name, ok)
        character(*), intent(in) :: name
        logical, intent(in) :: ok
        print '(2a)', merge('ok   ', 'FAIL ', ok), name
        if (.not. ok) failures = failures + 1
    end subroutine check

    real(dp) function force(map, ns)
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: ns
        type(vmec_flux_t) :: eq
        call sf_flux(map, ns, 1.0_dp, eq)
        force = vmec_force_error(eq)
    end function force

    subroutine solve(elements, packing, map)
        !! Elongated tokamak, half of the pressure falls in the outer tenth of the flux
        integer, intent(in) :: elements
        real(dp), intent(in) :: packing(:)
        type(sf_map_t), intent(out) :: map
        type(toroidal_profile_t) :: profile
        type(sf_map_report_t) :: report
        real(dp) :: boundary(4, 0:0, 0:1)
        integer :: st
        call sf_map_init(map, 1, 6, 0, elements, 5, 0, 0, 0, st, harmonic=.true., packing=packing)
        if (st /= 0) error stop 'grid'
        profile%iota = [0.9_dp, -0.5_dp]
        profile%pressure = [1.0_dp, -0.5_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
            0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, -0.5_dp]*4.0e-7_dp*pi*4.0e4_dp
        call sf_map_set_profiles(map, profile, 3*pi)
        boundary = 0
        boundary(1, 0, 0:1) = [3.0_dp, 1.0_dp]; boundary(4, 0, 1) = 1.3_dp
        call sf_map_set_boundary(map, boundary, 0, st)
        call sf_map_initial(map, [3.0_dp], [0.0_dp], st)
        call nested_fixed_boundary(map, options, report, st)
        if (st /= 0) error stop 'solve'
    end subroutine solve
end program test_packed_elements
