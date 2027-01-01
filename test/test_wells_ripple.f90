!> Effective ripple of milca_wells_ripple on analytic Boozer surfaces with a
!! circular cross-section, R = R0 + r cos theta, Z = r sin theta,
!! r = a sqrt(s):
!! - quasi-helical B = B0 (1 - 0.08 cos(theta - 4 phi_B)): every well has
!!   zero bounce-averaged radial drift, so eps_eff = 0;
!! - the same plus delta cos theta: eps_eff^(3/2) grows as delta^2.
!! Gamma_c of milca_wells_gamma_c in B = B0 (1 - h cos(N phi_B) + c s + d cos theta) with many short
!! wells and d, c << h: both drifts of a well have the factor of its depth in common, so that
!! gamma_c = (2/pi) arctan(d sin(theta)/c) on the whole surface for every lambda, and
!! Gamma_c = pi/(4 sqrt 2) <gamma_c^2> <2 sqrt(1 - B/B_max)>. In the quasi-helical field Gamma_c = 0.
program test_wells_ripple
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_boozer_file, only: boozer_surface_t
    use milca_wells_gamma_c, only: wells_gamma_c
    use milca_wells_ripple, only: wells_eps_eff
    implicit none
    real(dp), parameter :: b0 = 2, g0 = 6, i0 = 0.1_dp, iota0 = 0.37_dp, r0 = 3, &
        a = 0.5_dp, s = 0.5_dp
    type(boozer_surface_t) :: surf
    real(dp) :: e0, e1, e2
    integer :: st, failures
    failures = 0
    call surface(surf, 0.0_dp)
    call wells_eps_eff(surf, r0, b0, 0.3_dp, 12, 8, 16, 32, e0, st)
    call surface(surf, 1e-3_dp)
    call wells_eps_eff(surf, r0, b0, 0.3_dp, 12, 8, 16, 32, e1, st)
    call surface(surf, 2e-3_dp)
    call wells_eps_eff(surf, r0, b0, 0.3_dp, 12, 8, 16, 32, e2, st)
    print '(a, 3es14.6)', 'eps_eff^(3/2) at delta = 0, 1e-3, 2e-3', e0, e1, e2
    if (st /= 0) failures = failures + 1
    if (.not. abs(e0) < 1e-6_dp*e1) failures = failures + 1
    if (.not. abs(e2/e1 - 4) < 2e-2_dp) failures = failures + 1
    call fast_particles()
    if (failures > 0) error stop 'FAIL'
    print '(a)', 'All tests passed!'
contains
    subroutine fast_particles()
        real(dp), parameter :: depth = 0.1_dp, across = 1e-3_dp, pi = acos(-1.0_dp)
        integer, parameter :: periods = 40, n = 2000
        real(dp) :: found, symmetric, expected, angle, mean, weight, b, steep(2)
        integer :: i, k
        call surface(surf, 0.0_dp)
        surf%bmn_s(1) = 0.3_dp
        call wells_gamma_c(surf, 0.3_dp, 12, 8, 16, 32, symmetric, st)
        if (st /= 0 .or. symmetric > 1e-12_dp) failures = failures + 1
        surf%m = [0, 0, 1]; surf%n = [0, periods, 0]
        surf%bmn = b0*[1.0_dp, -depth, across]
        surf%i_cov = 0
        steep = [0.5e-3_dp, 2e-3_dp]
        do k = 1, 2
            surf%bmn_s(1) = b0*steep(k)
            ! with a shear, which must not count between the turns of the line
            surf%diota_ds = 1e-3_dp
            call wells_gamma_c(surf, 0.3_dp, 12, 8, 16, 32, found, st)
            mean = 0; weight = 0; expected = 0
            do i = 1, n
                angle = 2*pi*(i - 0.5_dp)/n
                mean = mean + (2/pi*atan(across*sin(angle)/steep(k)))**2/n
                b = 1 - depth*cos(angle)
                weight = weight + 1/b**2
                expected = expected + 2*sqrt(1 - b/(1 + depth))/b**2
            end do
            expected = pi/(4*sqrt(2.0_dp))*mean*expected/weight
            print '(a, 2es14.6)', 'Gamma_c, limit of short wells', found, expected
            ! the error is of second order in the angle 2 pi iota/N = 0.06 that a well spans
            if (st /= 0 .or. abs(found/expected - 1) > 4e-3_dp) failures = failures + 1
        end do
    end subroutine fast_particles

    subroutine surface(surf, delta)
        type(boozer_surface_t), intent(out) :: surf
        real(dp), intent(in) :: delta
        integer, parameter :: k = 3
        surf%s = s; surf%iota = iota0; surf%g_cov = g0; surf%i_cov = i0
        surf%psi_prime = 0.25_dp; surf%nper = 1; surf%chart = 1
        surf%m = [0, 1, 1]; surf%n = [0, 4, 0]
        surf%bmn = b0*[1.0_dp, -0.08_dp, delta]
        allocate (surf%rmn(k), surf%zmn(k), surf%vmn(k), surf%rmn_s(k), surf%zmn_s(k), &
            surf%vmn_s(k), surf%bmn_s(k), surf%rma(k), surf%zma(k), surf%vma(k), &
            surf%bma(k), surf%rma_s(k), surf%zma_s(k), surf%vma_s(k), surf%bma_s(k))
        surf%rmn = 0; surf%zmn = 0; surf%vmn = 0; surf%rmn_s = 0; surf%zmn_s = 0
        surf%vmn_s = 0; surf%bmn_s = 0; surf%rma = 0; surf%zma = 0; surf%vma = 0
        surf%bma = 0; surf%rma_s = 0; surf%zma_s = 0; surf%vma_s = 0; surf%bma_s = 0
        surf%rmn(1) = r0; surf%rmn(3) = a*sqrt(s); surf%zmn(3) = a*sqrt(s)
        surf%rmn_s(3) = a/(2*sqrt(s)); surf%zmn_s(3) = a/(2*sqrt(s))
    end subroutine surface
end program test_wells_ripple
