!> Effective ripple of milca_wells_ripple on analytic Boozer surfaces with a
!! circular cross-section, R = R0 + r cos theta, Z = r sin theta,
!! r = a sqrt(s):
!! - quasi-helical B = B0 (1 - 0.08 cos(theta - 4 phi_B)): every well has
!!   zero bounce-averaged radial drift, so eps_eff = 0;
!! - the same plus delta cos theta: eps_eff^(3/2) grows as delta^2.
program test_wells_ripple
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_boozer_file, only: boozer_surface_t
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
    if (failures > 0) error stop 'FAIL'
    print '(a)', 'All tests passed!'
contains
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
