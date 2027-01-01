!> Turbulent transport of impurities with milca_gk_turbulent_flux in measured plasmas (README.md).
!! usage: measured_impurities peaking casson_2013.csv [NU [FLOW]]
!!        measured_impurities confinement langenberg_2020.csv WOUT [POWER]
!! peaking: gradient R/L_n of boron without flux at r/a = 0.5 of ASDEX Upgrade. NU: collision rate of
!! the electrons in c_s/a. FLOW: factor of the measured rotation gradient (1). confinement: decay time of impurities in W7-X with the turbulent
!! coefficients alone. POWER: they are scaled to carry this heat [MW] through each surface
program measured_impurities
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_line, only: gk_species_t
    use milca_gk_miller, only: gk_miller_t, gk_miller_line
    use milca_gk_turbulent_flux, only: gk_turbulent_flux
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_impurity_transport, only: impurity_turbulence, impurity_flow, impurity_flow_t, &
        impurity_confinement, impurity_density, IMPURITY_OK
    use milca_profile_geometry, only: profile_geometry_t, geometry_chart, interpolate
    use milca_profile_transport, only: profile_model_t, profile_input_t, profile_state_t
    use milca_profile_turbulence, only: turbulent_line_t, turbulent_lines, turbulent_species, &
        turbulent_surface
    implicit none
    character(512) :: mode, path
    integer :: io, status
    call get_command_argument(1, mode)
    call get_command_argument(2, path)
    open (newunit=io, file=trim(path), status='old')
    if (mode == 'peaking') call peaking()
    if (mode == 'confinement') call confinement()
contains
    real(dp) function optional_argument(position, default) result(value)
        integer, intent(in) :: position
        real(dp), intent(in) :: default
        character(40) :: word
        value = default
        call get_command_argument(position, word)
        if (word /= '') read (word, *) value
    end function optional_argument

    subroutine peaking()
        !! Assumed: no shift, elongation 1.3, Z_eff 1.4, R/a = 3.3, boron as cold as the ions
        real(dp), parameter :: major = 3.3_dp
        character(400) :: row
        real(dp) :: x(11), line(8, 75), dl, scale, flux(2, 3, 3), nu, heat(2), flow
        type(gk_species_t) :: s(3)
        nu = optional_argument(3, 0.1_dp); flow = optional_argument(4, 1.0_dp)
        read (io, '(a)') row
        print '(a)', 'u,measured,gkw,milca,C_p,C_T,Q_i/Q_e'
        do
            read (io, *, iostat=status) x
            if (status /= 0) exit
            call gk_miller_line(gk_miller_t(r=0.5_dp, major=major, q=x(6), shear=x(7), &
                kappa=1.3_dp), 3.0_dp, 75, dl, line, scale)
            s(1) = gk_species_t(temperature=1/x(4), fprim=x(1)/major, tprim=x(2)/major)
            s(2) = gk_species_t(charge=-1.0_dp, mass=1/3671.0_dp, fprim=x(1)/major, &
                tprim=x(3)/major, nu=nu, zeff=1.4_dp)
            s(3) = gk_species_t(charge=5.0_dp, density=1e-10_dp, temperature=1/x(4), &
                mass=5.37_dp, tprim=x(2)/major)
            ! u' = -R^2/(2 T_i/m_i)^(1/2) dOmega/dr
            s%sheared = flow*x(9)/major*sqrt(2/x(4))
            call gk_turbulent_flux(line, dl, 3.0_dp, s, flux, status)
            if (status /= 0) error stop 'modes'
            heat = [sum(flux(2, :, 1)*[1.0_dp, s(1)%fprim, s(1)%tprim]), &
                sum(flux(2, :, 2)*[1.0_dp, s(2)%fprim, s(2)%tprim])]
            associate (f => flux(1, :, 3))
                print '(f0.3, 6(",", f0.3))', x(9), x(10:11), -major*(f(1) + f(3)*s(3)%tprim)/f(2), &
                    major*f(1)/f(2), f(3)/f(2), heat(1)/heat(2)
            end associate
        end do
    end subroutine peaking

    subroutine confinement()
        integer, parameter :: n = 60, faces(6) = [5, 15, 25, 35, 45, 55]
        real(dp), parameter :: charge(3) = [12.0_dp, 24.0_dp, 44.0_dp], &
            mass(3) = [28.085_dp, 55.845_dp, 183.84_dp]
        character(2), parameter :: name(3) = ['Si', 'Fe', 'W ']
        type(vmec_flux_t) :: eq
        type(profile_geometry_t) :: g
        type(profile_model_t) :: model
        type(profile_input_t) :: input
        type(profile_state_t) :: state
        type(turbulent_line_t) :: line(size(faces))
        type(impurity_flow_t) :: flow
        character(200) :: reason, wout
        real(dp), dimension(size(faces), 3) :: d, v
        real(dp) :: rho(size(faces)), none(n), dt(n), vt(n), time, power, heat, x(3), &
            y(2, 3, 2), density(0:n), beta
        type(gk_species_t) :: s(4)
        integer :: k, j, count
        call get_command_argument(3, wout)
        power = optional_argument(4, 0.0_dp)
        call vmec_flux_read(trim(wout), 1.0_dp, eq, status, reason)
        if (status == 0) call geometry_chart(eq, eq%state%nfp, eq%b0, 5.5_dp, n, 1.0_dp, g, status)
        if (status /= 0) error stop 'equilibrium'
        allocate (state%u(3, 0:n))
        state%u(1, :) = log(1e3_dp*profile('electron_temperature_keV', g%rho))
        state%u(2, :) = log(1e3_dp*profile('ion_temperature_keV', g%rho))
        state%u(3, :) = log(1e19_dp*profile('density_1e19', g%rho))
        model%mass = 1.008_dp
        call turbulent_lines(eq, eq%state%nfp, eq%b0, g, faces, line, status)
        if (status /= 0) error stop 'lines'
        rho = (faces - 0.5_dp)/n
        print '(a)', 'rho, heat of the modes [MW], impurity, D [m^2/s], V [m/s]'
        do k = 1, size(faces)
            x = (state%u([3, 2, 1], faces(k) - 1) - state%u([3, 2, 1], faces(k)))*n
            call turbulent_species(line(k), g, model, input, state, faces(k), x, s, count)
            call turbulent_surface(line(k), g, model, input, state, faces(k), x, beta)
            call gk_turbulent_flux(line(k)%line, line(k)%dl, line(k)%turns, s(:2), y, status, &
                line(k)%tracks, beta=beta, stellarator=line(k)%stellarator)
            if (status /= 0) error stop 'modes'
            ! n T_e V' c_s (rho_s/a)^2/a as in milca_profile_transport
            heat = sum([(sum(y(2, :, j)*[1.0_dp, s(j)%fprim, s(j)%tprim]), j=1, 2)])
            heat = heat*line(k)%unit*g%radius(faces(k))*sqrt(model%mass*1.0364e-8_dp) &
                *exp(sum(state%u(3, faces(k) - 1:faces(k)))/2)*1.602177e-19_dp &
                *(sum(exp(state%u(1, faces(k) - 1:faces(k))))/2)**2.5_dp/1e6_dp
            model%line_stiffness = 1
            if (power > 0) model%line_stiffness = power/heat
            do j = 1, 3
                ! The modes of the first impurity serve all
                call impurity_turbulence(line(k), g, model, input, state, faces(k), charge(j), &
                    mass(j), d(k, j), v(k, j), status)
                if (status /= IMPURITY_OK) error stop 'modes'
                print '(f5.3, f9.3, 1x, a, 2f10.4)', rho(k), heat, name(j), d(k, j), &
                    v(k, j)
            end do
        end do
        none = 0
        do j = 1, 3
            dt = [(interpolate(rho, d(:, j), (k - 0.5_dp)/n), k=1, n)]
            vt = [((k - 0.5_dp)/n*interpolate(rho, v(:, j)/rho, (k - 0.5_dp)/n), k=1, n)]
            flow = impurity_flow(g, none, none, dt, vt)
            call impurity_confinement(g, flow, time, status)
            density = impurity_density(g, flow)
            print '(2a, f9.4, a, f8.2)', name(j), ' confinement time [s] ', time, &
                '  steady density at the axis over rho = 0.8', density(0)/density(48)
        end do
    end subroutine confinement

    function profile(name, rho) result(value)
        character(*), intent(in) :: name
        real(dp), intent(in) :: rho(:)
        real(dp) :: value(size(rho)), x(40), y(40), at(2)
        character(40) :: curve
        character(200) :: row
        integer :: k, points
        rewind (io)
        read (io, '(a)') row
        points = 0
        do
            read (io, *, iostat=status) curve, at
            if (status /= 0) exit
            if (curve /= name) cycle
            points = points + 1
            x(points) = at(1); y(points) = at(2)
        end do
        value = [(interpolate(x(:points), y(:points), rho(k)), k=1, size(rho))]
    end function profile
end program measured_impurities
