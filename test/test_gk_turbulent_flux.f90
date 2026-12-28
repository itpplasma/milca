!> Turbulent fluxes from linear modes (docs/gyrokinetics.md, "Turbulent fluxes").
!! (a) base case a_D of the nonlinear CGYRO runs of Dudding et al.,
!!     https://zenodo.org/records/14505760 (CC BY 4.0): Q_i = 46.2 and Q_e = 19.1 within the
!!     scatter of the rule over all runs, a factor of 2;
!! (b) equal particle fluxes of ions and electrons;
!! (c) following the modes of a near state gives the fluxes of a new search;
!! (d) a deuterium trace takes the share of its density of the main-ion flux.

program test_gk_turbulent_flux
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_line, only: gk_species_t
    use milca_gk_miller, only: gk_miller_t, gk_miller_line
    use milca_gk_turbulent_flux, only: gk_tracks_t, gk_turbulent_flux
    implicit none
    integer, parameter :: n = 75
    real(dp) :: line(8, n), dl, unit, first(2, 3, 2), near(2, 3, 2), again(2, 3, 2), trace(2, 3, 3), q(2)
    type(gk_species_t) :: s(2), three(3)
    type(gk_tracks_t) :: tracks
    integer :: status
    logical :: ok = .true.
    call gk_miller_line(gk_miller_t(), 3.0_dp, n, dl, line, unit)
    s(1) = gk_species_t(fprim=1.0_dp, tprim=3.0_dp)
    s(2) = gk_species_t(charge=-1.0_dp, mass=0.0002724486_dp, fprim=1.0_dp, tprim=3.0_dp, nu=0.1_dp)
    call run(s, first, tracks)
    q = [heat(s(1), first(:, :, 1)), heat(s(2), first(:, :, 2))]
    print '(a, 2f8.2, a)', 'heat of ions and electrons', q, '  CGYRO 46.15 19.05'
    call check('against CGYRO', maxval(abs(log(q/[46.15_dp, 19.05_dp]))), log(2.0_dp))
    call check('ambipolar', abs(sum((first(1, :, 1) - first(1, :, 2))*[1, 1, 3])) &
        /sum(abs(first(1, :, 1))), 1e-6_dp)
    s%tprim = 3.05_dp
    call run(s, near, tracks)
    s%tprim = 3
    call run(s, again, tracks)
    call check('followed modes', maxval(abs(again - first))/maxval(abs(first)), 0.02_dp)
    call check('response to the gradient', -heat(s(1), near(:, :, 1))/q(1) + 1, 0.0_dp)
    three(1:2) = s
    three(1)%density = 0.999_dp
    three(3) = s(1)
    three(3)%density = 0.001_dp
    call run(three, trace, tracks)
    call check('trace of the same kind', maxval(abs(trace(:, :, 3)/0.001_dp - trace(:, :, 1)/0.999_dp)) &
        /maxval(abs(trace(:, :, 1))), 1e-10_dp)
    if (.not. ok) error stop 'FAIL'
contains
    subroutine run(species, flux, tracks)
        type(gk_species_t), intent(in) :: species(:)
        real(dp), intent(out) :: flux(:, :, :)
        type(gk_tracks_t), intent(inout) :: tracks
        call gk_turbulent_flux(line, dl, 3.0_dp, species, flux, status, tracks)
        if (status /= 0) error stop 'modes'
    end subroutine run

    pure real(dp) function heat(s, flux)
        type(gk_species_t), intent(in) :: s
        real(dp), intent(in) :: flux(2, 3)
        heat = sum(flux(2, :)*[1.0_dp, s%fprim, s%tprim])
    end function heat

    subroutine check(what, value, limit)
        character(*), intent(in) :: what
        real(dp), intent(in) :: value, limit
        print '(a, t30, es10.2, a, es9.1)', what, value, '  limit', limit
        ok = ok .and. value <= limit
    end subroutine check
end program test_gk_turbulent_flux
