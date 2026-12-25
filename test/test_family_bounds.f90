program test_family_bounds
    ! Lower bound of the growth of coupled harmonics against converged elements
    ! (docs/stability-flux-coordinates.md, "Bounds for coupled harmonics").
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_ideal_flux, only: flux_space_t, flux_space_init, flux_equilibrium_t
    use milca_ideal_families, only: family_mode_t, family_lowest
    use milca_family_bounds, only: family_lower_bound
    use fortnum_special_bessel, only: bessel_kn
    use ideal_flux_charts, only: cylinder_t, twisted_t
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    type(cylinder_t) :: cyl
    type(twisted_t) :: twisted
    complex(dp) :: vacuum(3, 3)
    integer :: h
    cyl = cylinder_t(a=2.0_dp, r0=2.5_dp, profile=1)
    call contains_elements('kink', cyl, [1], [-1], 1, 8, 1)
    call contains_elements('kink, aligned', cyl, [1], [-1], 1, 8, 1, aligned=.true.)
    twisted%a = 2; twisted%r0 = 2.5_dp; twisted%profile = 1
    call contains_elements('kink in twisted angles', twisted, [1, 0, 2, 1, 3], [-1, 1, -3, 1, -5], 2, 24, 16)
    ! Vacuum of a cylinder with uniform current as in the free edge of test_ideal_flux
    cyl = cylinder_t(a=1.0_dp, r0=3.0_dp, profile=3)
    vacuum = 0
    do h = 1, 3
        vacuum(h, h) = (h - sqrt(7.0_dp)/3)**2*bessel_kn(h, 1/3.0_dp) &
            /((bessel_kn(h - 1, 1/3.0_dp) + bessel_kn(h + 1, 1/3.0_dp))/2)*(2*pi)**2
    end do
    call contains_elements('external kink', cyl, [1, 2, 3], [-1, -1, -1], 1, 16, 1, vacuum=vacuum)
    print '(a)', 'PASS bounds for coupled harmonics'
contains
    subroutine contains_elements(name, equilibrium, m, n, nfp, ntheta, nzeta, aligned, vacuum)
        character(*), intent(in) :: name
        class(flux_equilibrium_t), intent(in) :: equilibrium
        integer, intent(in) :: m(:), n(:), nfp, ntheta, nzeta
        logical, intent(in), optional :: aligned
        complex(dp), intent(in), optional :: vacuum(:, :)
        real(dp), parameter :: tol = 1.0e-4_dp
        type(flux_space_t) :: space
        real(dp) :: lower, converged, rough, from_above
        integer :: status
        real :: start, end
        call lowest(equilibrium, m, n, nfp, ntheta, nzeta, 48, space, converged, aligned, vacuum)
        call lowest(equilibrium, m, n, nfp, ntheta, nzeta, 3, space, rough, aligned, vacuum)
        call cpu_time(start)
        call family_lower_bound(space, equilibrium, 5.0_dp/3, 1.0_dp, converged, lower, status, tol)
        call cpu_time(end)
        print '(a,a30,3es18.10,2es10.2,f8.1)', 'bound, converged, rough: ', name, lower, converged, rough, &
            1 - lower/converged, rough/converged - 1, end - start
        if (status /= 0) error stop 'no bound'
        if (lower > converged) error stop 'the converged eigenvalue lies below the bound'
        if (lower < converged*(1 + 5*tol)) error stop 'wide bound'
        ! A value 10 % above the eigenvalue must not be taken for a bound.
        from_above = 0.9_dp*converged
        call family_lower_bound(space, equilibrium, 5.0_dp/3, 1.0_dp, from_above, lower, status, 0.01_dp)
        print '(a,es18.10)', '   from 0.9 of the eigenvalue: ', lower
        if (status /= 0) error stop 'no bound from above'
        if (lower > converged) error stop 'bound above the eigenvalue'
    end subroutine contains_elements

    subroutine lowest(equilibrium, m, n, nfp, ntheta, nzeta, cells, space, lambda, aligned, vacuum)
        class(flux_equilibrium_t), intent(in) :: equilibrium
        integer, intent(in) :: m(:), n(:), nfp, ntheta, nzeta, cells
        type(flux_space_t), intent(out) :: space
        real(dp), intent(out) :: lambda
        logical, intent(in), optional :: aligned
        complex(dp), intent(in), optional :: vacuum(:, :)
        type(family_mode_t) :: mode
        real(dp) :: edges(0:cells)
        integer :: j, status
        edges = [(0.2_dp + 0.8_dp*j/cells, j=0, cells)]; edges(cells) = 1
        call flux_space_init(space, edges, 3, m, n, nfp, ntheta, nzeta, status, aligned, vacuum=vacuum)
        if (status /= 0) error stop 'space'
        call family_lowest(space, equilibrium, 5.0_dp/3, 1.0_dp, 1.0e-6_dp, mode)
        if (mode%status /= 0) error stop 'eigenvalue'
        lambda = mode%lambda
    end subroutine lowest
end program test_family_bounds
