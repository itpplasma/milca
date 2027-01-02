!> Growth rates, frequencies and quasilinear fluxes of milca_gk_line on Miller surfaces with fast ions
!! (README.md). Input: groups &surface, each followed by one group &ion per species. Output: one
!! comma-separated row per wave number, or with transport one row of the fluxes summed over the modes
!! (I8): case, particles and heat of each species over n_e c_s (rho_s/a)^2 and n_e T_e c_s (rho_s/a)^2
!! with rho_s in B_unit. With scales two columns follow: heat of the electrons at their own scale and the
!! largest growth rate at k_y rho_i < 1.
!! usage: fast_ion_cases INPUT
program fast_ion_cases
    use, intrinsic :: iso_fortran_env, only: dp => real64, output_unit
    use milca_gk_line
    use milca_gk_miller, only: gk_miller_t, gk_miller_line
    use milca_gk_turbulent_flux, only: gk_tracks_t, gk_turbulent_flux, gk_electron_scale
    implicit none
    integer, parameter :: most = 8
    character(512) :: path
    character(60) :: name
    real(dp) :: r, major, q, shear, shift, kappa, s_kappa, delta, s_delta, beta, turns, ky(40), &
        centre(2), axes(2)
    integer :: species, points, trapped, passing, energies
    !> Share of the pressure gradient of the species that shapes the line, 0 to leave out the jump
    !! of a slowing-down distribution at birth
    real(dp) :: pressure, jump
    real(dp) :: charge, density, temperature, mass, fprim, tprim, nu, zeff, birth, critical, sheared
    logical :: boltzmann, fast, transport, scales
    logical :: compression !! fluctuation of |B|
    logical :: model !! s-alpha: shifted circles to lowest order in r/R but for B, without pressure
    type(gk_species_t) :: s(most)
    integer :: io, status, i

    namelist /surface/ name, r, major, q, shear, shift, kappa, s_kappa, delta, s_delta, beta, turns, ky, &
        centre, axes, species, points, trapped, passing, energies, pressure, jump, transport, scales, &
        model, compression
    namelist /ion/ charge, density, temperature, mass, fprim, tprim, nu, zeff, birth, critical, boltzmann, &
        fast, sheared

    call get_command_argument(1, path)
    open (newunit=io, file=trim(path), status='old')
    print '(a)', 'case,ky,omega,gamma,heat of each species over that of the first per |phi|^2,status'
    do
        name = ''; r = 0.5_dp; major = 3; q = 2; shear = 1; shift = 0; kappa = 1; s_kappa = 0; delta = 0
        s_delta = 0; beta = 0; turns = 5; ky = 0; species = 0; points = 160; trapped = 16; passing = 8
        energies = 24; transport = .false.; scales = .false.; model = .false.; compression = .false.
        pressure = 1; jump = 1; centre = 0; axes = 0
        read (io, nml=surface, iostat=status)
        if (status /= 0) exit
        do i = 1, species
            charge = 1; density = 1; temperature = 1; mass = 1; fprim = 0; tprim = 0; nu = 0; zeff = 1
            birth = 0; critical = 0; boltzmann = .false.; fast = .false.; sheared = 0
            read (io, nml=ion)
            s(i) = gk_species_t(charge, density, temperature, mass, fprim, tprim, nu, zeff, boltzmann, fast=fast)
            if (birth > 0) s(i) = gk_slowing_down(charge, mass, density, birth, critical, fprim, tprim)
            s(i)%sheared = sheared
        end do
        call solve(s(:species))
    end do
contains
    subroutine solve(s)
        type(gk_species_t), intent(in) :: s(:)
        type(gk_line_t) :: t
        type(gk_tracks_t) :: tracks
        complex(dp) :: omega(14)
        complex(dp), allocatable :: phi(:, :)
        real(dp) :: line(8, points), scale, own, slope, total, flux(2, 3), heat(size(s)), half(2), middle(2), own_scale(2)
        real(dp), allocatable :: all(:, :, :)
        integer :: j, i, count, st
        integer, parameter :: slow = 9 !! wave numbers of k_binormal below 1
        total = 0
        do i = 1, size(s)
            call gk_pressure(s(i), own, slope)
            total = total + slope
        end do
        call gk_miller_line(gk_miller_t(r, major, q, shear, shift, kappa, s_kappa, delta, s_delta, &
            pressure*beta/2*total), turns, points, t%dl, line, scale)
        if (model) call circles(t%dl, line)
        if (transport) then
            allocate (all(2, 3, size(s)))
            call gk_turbulent_flux(line, t%dl, turns, s, all, st, tracks, beta=beta, &
                compression=compression)
            if (st /= 0) error stop 'fluxes'
            if (scales) then
                call gk_electron_scale(line, t%dl, turns, s, own_scale(1), st)
                if (st /= 0) error stop 'electron scale'
                own_scale = [scale*own_scale(1), maxval(aimag(tracks%omega(:, :, :slow)))]
            end if
            print '(a, *(",", es12.5))', trim(name), (scale*(all(:, 1, i) + s(i)%fprim*all(:, 2, i) &
                + s(i)%tprim*all(:, 3, i)), i=1, size(s)), own_scale(:merge(2, 0, scales))
            return
        end if
        t%bmag = line(1, :); t%wave2 = line(3, :)/line(1, :)**2
        t%curvature = line(5, :); t%gradb = line(6, :); t%beta = beta; t%compression = compression
        call gk_line_setup(t, trapped, passing, energies, max(1, nint(turns)))
        t%fast_weight(energies) = jump
        allocate (phi(points*t%fields, 14))
        do j = 1, size(ky)
            if (ky(j) <= 0) exit
            ! Ion and electron modes up to frequencies of 3 k_y
            half = axes; middle = centre
            if (half(1) <= 0) then
                half = [3*ky(j) + 0.2_dp, 0.4_dp]; middle = [0.0_dp, 0.41_dp]
            end if
            call gk_line_modes(t, s, ky(j), cmplx(middle(1), middle(2), dp), half, 64, &
                1e-7_dp, omega, phi, count, st)
            heat = 0
            if (count > 0) then
                do i = 1, size(s)
                    if (s(i)%boltzmann) cycle
                    call gk_line_flux(t, s(i), ky(j), omega(1), phi(:, 1), flux)
                    heat(i) = s(i)%density*s(i)%temperature*sum(flux(2, :)*[1.0_dp, s(i)%fprim, s(i)%tprim])
                end do
            else
                omega(1) = 0
            end if
            print '(a, ",", f0.4, 2(",", f0.6), *(",", es12.5))', trim(name), ky(j), omega(1), heat
            flush (output_unit)
            if (st /= 0) error stop 'modes'
        end do
    end subroutine solve

    subroutine circles(dl, line)
        !! Step along the line q R dtheta, |grad y|^2 and the drifts of the s-alpha model
        real(dp), intent(out) :: dl, line(:, :)
        real(dp) :: theta(points)
        integer :: k
        theta = [((k - 0.5_dp)*turns/points, k=1, points)]
        theta = 2*acos(-1.0_dp)*(theta - turns/2)
        dl = q*major*(theta(2) - theta(1))
        line = 0
        line(1, :) = 1/(1 + r/major*cos(theta))
        line(2, :) = 1
        line(3, :) = 1 + (shear*theta)**2
        line(4, :) = shear*theta
        line(5, :) = (cos(theta) + shear*theta*sin(theta))/major
        line(6, :) = line(5, :)
        line(7, :) = sin(theta)/major
        line(8, :) = line(7, :)
    end subroutine circles
end program fast_ion_cases
