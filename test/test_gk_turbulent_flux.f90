!> Turbulent fluxes from linear modes (docs/gyrokinetics.md, "Turbulent fluxes").
!! (a) base case a_D of the nonlinear CGYRO runs of Dudding et al.,
!!     https://zenodo.org/records/14505760 (CC BY 4.0): Q_i = 46.2 and Q_e = 19.1 within the
!!     scatter of the rule over all runs, a factor of 2;
!! (b) equal particle fluxes of ions and electrons;
!! (c) following the modes of a near state gives the fluxes of a new search;
!! (d) a deuterium trace takes the share of its density of the main-ion flux;
!! (e) electron scale: Cyclone case at magnetic shear 0.4 of Nevins et al., Phys. Plasmas 13,
!!     122306 (2006), Table III, chi_e = 9.2 rho_e^2 v_te/L_T with kinetic ions, and the scaling
!!     with the electron mass;
!! (f) tungsten as a trace and at a density of 1e-6 n_e has the same flux per density;
!! (g) the heat fluxes do not depend on the direction of a sheared flow;
!! (h) stellarator: the nonlinear GX run of one flux tube of Landreman et al., a run of the fit of C,
!!     within a factor of 2, which the rule misses by more without omega or |grad x|. Its 96 points take
!!     contour integrals on every second one, the same line with 48 points those on all: 1e-3 apart.
!! usage: test_gk_turbulent_flux STELLARATOR_TUBE

program test_gk_turbulent_flux
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_line, only: gk_species_t
    use milca_gk_miller, only: gk_miller_t, gk_miller_line
    use milca_gk_turbulent_flux, only: gk_tracks_t, gk_turbulent_flux, gk_electron_scale
    implicit none
    integer, parameter :: n = 75
    real(dp) :: line(8, n), dl, unit, first(2, 3, 2), near(2, 3, 2), again(2, 3, 2), trace(2, 3, 3), q(2), &
        electron(2), heavy(2, 3, 3)
    real(dp), parameter :: r0 = 2.77778_dp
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
    s%sheared = 2
    tracks = gk_tracks_t()
    call run(s, near, tracks)
    s%sheared = -2
    tracks = gk_tracks_t()
    call run(s, again, tracks)
    print '(a, 4f8.2)', 'heat with flow', heat(s(1), near(:, :, 1)), heat(s(2), near(:, :, 2)), &
        heat(s(1), again(:, :, 1)), heat(s(2), again(:, :, 2))
    call check('direction of the flow', abs(heat(s(1), near(:, :, 1))/heat(s(1), again(:, :, 1)) - 1), &
        1e-3_dp)
    s%sheared = 0
    tracks = gk_tracks_t()
    call run(s, near, tracks)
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
    ! Z^2 n/n_e = 0.002 changes the modes by a part of this order
    three(3) = gk_species_t(45.0_dp, 1e-10_dp, 1.0_dp, 91.4_dp, 0.5_dp, 3.0_dp)
    three(1)%density = 1 - 45e-10_dp
    call run(three, trace, tracks)
    three(3)%density = 1e-6_dp; three(1)%density = 1 - 45e-6_dp
    call run(three, heavy, tracks)
    call check('tungsten at finite density', maxval(abs(heavy(:, :, 3)/1e-6_dp &
        - trace(:, :, 3)/1e-10_dp))/maxval(abs(trace(:, :, 3)/1e-10_dp)), 0.01_dp)
    call gk_miller_line(gk_miller_t(r=0.5_dp, major=r0, q=1.4_dp, shear=0.4_dp), 3.0_dp, n, dl, &
        line, unit)
    s%fprim = 2.22_dp/r0; s%tprim = 6.92_dp/r0; s%nu = 0
    s(2)%mass = 1
    call gk_electron_scale(line, dl, 3.0_dp, s, electron(1), status)
    s(2)%mass = 1.0e-4_dp
    call gk_electron_scale(line, dl, 3.0_dp, s, electron(2), status)
    print '(a, f8.2, a)', 'heat at the electron scale', electron(1), '  GYRO 57.1'
    call check('electron scale', abs(log(electron(1)/(9.2_dp*(6.92_dp/r0)**2))), log(2.0_dp))
    call check('electron mass', abs(100*electron(2)/electron(1) - 1), 1e-10_dp)
    call stellarator()
    if (.not. ok) error stop 'FAIL'
contains
    subroutine stellarator()
        integer, parameter :: points = 96
        character(512) :: path
        real(dp) :: tube(8, points), drive(3), fluxes(2, 3, 2), half(2, 3, 2)
        type(gk_species_t) :: ions(2)
        integer :: unit
        call get_command_argument(1, path)
        open (newunit=unit, file=trim(path), status='old', action='read')
        read (unit, *)
        read (unit, *)
        read (unit, *) drive
        read (unit, *) tube
        close (unit)
        ions(1) = gk_species_t(fprim=drive(2), tprim=drive(1))
        ions(2) = gk_species_t(charge=-1.0_dp, boltzmann=.true.)
        call gk_turbulent_flux(tube, 75.4_dp/points, 1.0_dp, ions, fluxes, status, &
            stellarator=.true.)
        if (status /= 0) error stop 'modes'
        print '(a, f8.2, a, f8.2)', 'heat in a stellarator', heat(ions(1), fluxes(:, :, 1)), &
            '  GX ', drive(3)
        call check('against GX', abs(log(heat(ions(1), fluxes(:, :, 1))/drive(3))), log(2.0_dp))
        call gk_turbulent_flux(tube(:, ::2), 2*75.4_dp/points, 1.0_dp, ions, half, status, stellarator=.true.)
        if (status /= 0) error stop 'modes on half of the points'
        call check('half of the points', abs(heat(ions(1), half(:, :, 1))/heat(ions(1), fluxes(:, :, 1)) - 1), 0.02_dp)
    end subroutine stellarator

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
