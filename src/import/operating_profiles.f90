module milca_operating_profiles
    !! Steady state of the operating map with calculated profiles instead of a confinement law
    !! and assumed peakings (docs/operating-map.md). The transport solver gives the profiles and
    !! the confinement time, the balance of the map gives helium, powers and limits.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_operating_map, only: moments_t, operating_t, operating_map_t, &
        I_VOLUME, I_CONTENT, I_CHARGE, I_COOLING, I_CONFINED, I_SYNCHROTRON, I_OHMIC, &
        I_PEAK_N, I_FUEL
    use milca_fusion_channels, only: isotopes, fuel_mixture, fuel_mixture_t
    use milca_fusion_reactivity_leaves, only: channel_rates
    use milca_operating_map_leaves, only: profile_moments
    use milca_plasma_closures, only: bremsstrahlung_parts
    use milca_profile_case, only: profile_case_t
    use milca_profile_geometry, only: profile_geometry_t
    use milca_profile_transport, only: inputs, profile_input_t, profile_state_t, profile_solve, &
        profile_fluxes, terms, profile_mixture
    implicit none
    private
    public :: profiles_state

contains

    subroutine profiles_state(map, base, case, geometry, data, density, heating, factor, op, state)
        !! data: sources of profile_case_build, whose shapes count. factor: on the
        !! inputs of the transport model, in the order of input_name. op%exists is F if there is
        !! no steady state. op%needed - heating is the power released between the edge of the
        !! solver and the boundary.
        type(operating_map_t), intent(in) :: map
        real(dp), intent(in) :: base(:)
        type(profile_case_t), intent(in) :: case
        type(profile_geometry_t), intent(in) :: geometry
        type(profile_input_t), intent(in) :: data
        real(dp), intent(in) :: density, heating, factor(inputs)
        type(operating_t), intent(out) :: op
        type(profile_state_t), intent(out) :: state
        real(dp), parameter :: tolerance = 1.0e-8_dp
        ! 1.5 keV in MJ
        real(dp), parameter :: kev = 1.5_dp*1.602176634e-22_dp, &
            ! Heating taken away in steps from a hotter plasma, over 30 keV of energy in 1 s
            extra(5) = [1.0_dp, 0.3_dp, 0.1_dp, 0.03_dp, 0.0_dp]
        integer, parameter :: shell = 16
        type(profile_case_t) :: c
        type(profile_input_t) :: source
        type(moments_t) :: m
        type(operating_t) :: new
        type(profile_state_t) :: trial
        real(dp), allocatable :: flux(:, :, :), power(:, :), last(:, :)
        real(dp) :: line, boundary_n, peak, volume, content, charge, first, second, loss, total, &
            radiated, temperature, w, weight, slope, ions
        type(fuel_mixture_t) :: mix
        integer :: i, j, k
        c = case; source = data
        associate (g => geometry, v => map%node, s => c%model)
            volume = exp(base(v(I_VOLUME)))
            content = exp(base(v(I_CONTENT))); charge = exp(base(v(I_CHARGE)))
            ! The shape of the density is that of the map, in both routes an input
            peak = exp(base(v(I_PEAK_N)))
            source%density = shape_of(g%rho)
            boundary_n = map%options%edge_density
            line = (sum(source%density) - (source%density(0) + source%density(g%n))/2)*g%edge/g%n &
                + (1 - g%edge)*(source%density(g%n) + boundary_n)/2
            source%density = source%density*density/line; boundary_n = boundary_n/line
            total = sum(g%volume*(data%heat_e + data%heat_i))
            source%heat_e = data%heat_e*factor(1)*(heating + exp(base(v(I_OHMIC))))*1.0e6_dp/total
            source%heat_i = data%heat_i*factor(2)*(heating + exp(base(v(I_OHMIC))))*1.0e6_dp/total
            source%loss = exp(base(v(I_SYNCHROTRON)))*1.0e6_dp/volume
            source%edge_te = data%edge_te*factor(4); source%edge_ti = data%edge_ti*factor(5)
            s%limit_i = s%limit_i*factor(6); s%stiffness_i = s%stiffness_i*factor(7)
            s%line_limit = s%line_limit*factor(6); s%line_stiffness = s%line_stiffness*factor(7)
            s%limit_e = s%limit_e*factor(8); s%stiffness_e = s%stiffness_e*factor(9)
            s%line_electron = s%line_electron*factor(9)
            s%residual_i = s%residual_i*factor(10); s%residual_e = s%residual_e*factor(10)
            s%axisymmetric = s%axisymmetric*factor(11); s%ripple = s%ripple*factor(12)
            s%chi_e = s%chi_e*factor(13); s%chi_i = s%chi_i*factor(13)
            s%exchange = s%exchange*factor(14)
            mix%charge = 1; mix%square = 1
            s%fuel = 1
            if (map%mixed) then
                s%amount = 0
                do i = 1, isotopes
                    if (v(I_FUEL(i)) > 0) s%amount(i) = exp(base(v(I_FUEL(i))))
                end do
                call profile_mixture(s)
                mix = fuel_mixture(s%amount)
            end if
            s%alpha_confined = exp(base(v(I_CONFINED)))
            s%cooling = map%options%line_share*content*exp(base(v(I_COOLING)))
            allocate (flux(3, terms, g%n), power(2, 0:g%n))
            ! Several states may exist. Of those reached from the start of the input and from a hotter plasma the hot one counts
            do i = 1, 2
                call settle(i == 2, new, trial)
                if (.not. new%exists) cycle
                if (op%exists .and. new%energy <= op%energy) cycle
                op = new; state = trial
            end do
        end associate
    contains
        elemental real(dp) function shape_of(rho)
            real(dp), intent(in) :: rho
            associate (edge => map%options%edge_density)
                shape_of = edge + (peak - edge)*(1 - rho**2)**(max(peak - 1, 0.0_dp)/(1 - edge))
            end associate
        end function shape_of

        subroutine add(n, te, ti, w)
            real(dp), intent(in) :: n, te, ti, w
            real(dp) :: v(6), rate(2), slope(2), r(4)
            call bremsstrahlung_parts(1000*te, rate, slope)
            call profile_moments(n, te, ti, rate(1), rate(2), v(1), v(2), v(3), v(4), v(5), v(6))
            r = 0
            if (map%mixed) call channel_rates(ti, r(1), r(2), r(3), r(4))
            m%value = m%value + w*[n, v, n**2*r(2:)]; temperature = temperature + w*te; weight = weight + w
        end subroutine add

        subroutine settle(hot, new, state)
            !! Secant iteration for the helium that its own burn keeps
            logical, intent(in) :: hot
            type(operating_t), intent(out) :: new
            type(profile_state_t), intent(out) :: state
            type(operating_t) :: found
            real(dp) :: helium, before, x, x_before, step, more
            type(profile_input_t) :: heated
            helium = 0.03_dp; before = 0; x_before = 0; more = 0
            associate (g => geometry, v => map%node, s => c%model)
            do k = 1, 40
                ! One impurity with the dilution and effective charge of helium and impurity
                first = 2*helium + charge*content; second = 4*helium + charge**2*content
                s%impurity_charge = second/first; s%zeff = 1 - first + second
                if (map%mixed) then
                    s%impurity_charge = charge; s%helium = helium
                    s%zeff = (1 - first)*mix%square/mix%charge + second
                end if
                ions = (1 - first)/mix%charge + helium + content
                if (hot) more = extra(min(k, size(extra)))*2*kev*10*density*volume
                heated = source
                heated%heat_e = source%heat_e*(1 + more/heating)
                heated%heat_i = source%heat_i*(1 + more/heating)
                if (k == 1) then
                    call profile_solve(g, s, heated, c%centre, state)
                else
                    last = state%u
                    call profile_solve(g, s, heated, c%centre, state, last)
                end if
                if (state%status /= 0) return
                call profile_fluxes(g, s, heated, state, flux, power, radiated)
                loss = (sum(flux(:2, :, g%n)) + sum(power(:, g%n)))/1.0e6_dp
                if (loss <= 0) return
                m = moments_t(); temperature = 0; weight = 0
                do j = 0, g%n
                    call add(exp(state%u(3, j))/density, exp(state%u(1, j))/1000, &
                        exp(state%u(2, j))/1000, g%volume(j))
                end do
                w = sum(g%volume)/g%edge**2
                do j = 1, shell
                    x = (j - 0.5_dp)/shell
                    call add(source%density(g%n)/density*(1 - x) + boundary_n*x, &
                        (source%edge_te*(1 - x) + c%boundary_te*x)/1000, &
                        (source%edge_ti*(1 - x) + c%boundary_ti*x)/1000, &
                        w*2*(g%edge + (1 - g%edge)*x)*(1 - g%edge)/shell)
                end do
                m%value = m%value/weight; temperature = temperature/weight
                ! The confinement time closes the balance with the heat through the edge
                call map%evaluate(base, density, temperature, m, found, .false., &
                    tau=kev*density*volume*(m%value(2) + m%value(3)*ions)/loss)
                if (.not. found%exists) return
                x = found%helium - helium
                if (abs(x) < tolerance .and. .not. more > 0) exit
                step = x
                if (k > 1 .and. .not. more > 0 .and. abs(x_before - x) > 0) step = x*(helium - before)/(x_before - x)
                before = helium; x_before = x
                ! At most half of the way to no helium and no more than 0.03 at once
                helium = helium + max(-helium/2, min(0.03_dp, max(-0.03_dp, step)))
            end do
            if (abs(x) >= tolerance) return
            new = found
            ! Growth of a deviation at fixed helium: heat that the state needs against its energy
            slope = kev*volume*sum(g%volume*exp(state%u(3, :))*(exp(state%u(1, :)) &
                *(state%change(1, :, 1) + state%change(1, :, 2)) + ions &
                *exp(state%u(2, :))*(state%change(2, :, 1) + state%change(2, :, 2)))) &
                /1000/sum(g%volume)
            new%growth = -(heating + exp(base(v(I_OHMIC))))/slope
            end associate
        end subroutine settle
    end subroutine profiles_state
end module milca_operating_profiles
