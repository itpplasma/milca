module milca_profile_ledger
    !! Account of calculated profiles (docs/power-ledger.md)
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_power_ledger
    use milca_profile_geometry, only: profile_geometry_t
    use milca_profile_transport, only: profile_model_t, profile_input_t, profile_state_t, &
        profile_fluxes, profile_reactions, node_power, composition, inputs, terms
    implicit none
    private
    public :: profile_ledger

contains

    function profile_ledger(g, model, input, state, title) result(l)
        !! The heat through the boundary is that of the gradients there, so the thermal balance
        !! tests the solution. Radiation and heat of the alpha particles come as sums.
        type(profile_geometry_t), intent(in) :: g
        type(profile_model_t), intent(in) :: model
        type(profile_input_t), intent(in) :: input
        type(profile_state_t), intent(in) :: state
        character(*), intent(in) :: title
        type(power_ledger_t) :: l
        real(dp), parameter :: qe = 1.602176634e-19_dp, mega = 1.0e6_dp*qe !! 1 MeV [J]
        integer, parameter :: part(*) = [P_TO_ELECTRONS, P_TO_IONS, P_THERMALISED, P_PROMPT, &
            P_COLLISIONAL, P_EXCHANGE, P_BREMSSTRAHLUNG, P_LINE, P_SYNCHROTRON]
        real(dp), allocatable :: flux(:, :, :), source(:, :)
        real(dp) :: s(3), zero(3), none(inputs), power(2), dpower(2), alpha, dalpha, dark, ddark, &
            radiated, direct, ohmic, heat, energy, rate(channels), charged, neutron, ions, main, pair, line, mean
        integer :: k
        l%title = title; l%boundary = g%edge
        allocate (flux(3, terms, g%n), source(2, 0:g%n))
        call profile_fluxes(g, model, input, state, flux, source, radiated)
        zero = 0; none = 0; direct = 0; ohmic = 0; heat = 0; energy = 0
        do k = 0, g%n
            s = exp(state%u(:, k))
            call node_power(g, model, input, k, s, zero, none, power, dpower, alpha, dalpha, dark, &
                ddark)
            call composition(model, main, ions, pair, input=input, nodes=[k])
            associate (v => g%volume(k)*1.0e-6_dp, outside => input%heat_e(k) + input%heat_i(k))
                direct = direct + v*outside; heat = heat + v*alpha
                ! What the plasma gets less what comes from outside and from fusion: j.E
                ohmic = ohmic + v*(sum(power) + dark - outside - alpha)
                energy = energy + v*1.5_dp*qe*s(3)*(s(1) + ions*s(2))
            end associate
        end do
        if (.not. model%ohmic) ohmic = 0
        call l%no_beam()
        do k = 1, size(part)
            call l%set(part(k), 0.0_dp, ORIGIN_CONTAINED)
        end do
        call l%set(P_OTHER, direct, ORIGIN_GIVEN); call l%set(P_DIRECT, direct)
        call l%set(P_OHMIC, ohmic, merge(ORIGIN_CALCULATED, ORIGIN_NEGLECTED, model%ohmic))
        rate = profile_reactions(g, model, input, state)
        ! Born, where the heat comes from the sum over the cells
        charged = 1.0e-6_dp*mega*sum(rate*(reaction_energy - neutron_energy))
        neutron = 1.0e-6_dp*mega*sum(rate*neutron_energy)
        call l%set(P_FAST_HEAT, heat); call l%set(P_FAST_LOST, heat*(1/model%alpha_confined - 1))
        call l%set(P_CHARGED, charged); call l%set(P_CHARGED_THERMAL, heat)
        call l%set(P_FUSION, charged + neutron); call l%set(P_NEUTRON, neutron)
        call l%set_thermal(rate, sum(model%amount) > 0)
        call l%set(P_RADIATED, radiated*1.0e-6_dp)
        call l%set(P_TRANSPORT, 1.0e-6_dp*(sum(flux(:2, :, g%n)) + sum(source(:, g%n))))
        call l%set(W_THERMAL, energy); call l%set(W_DIAMAGNETIC, energy)
        call l%set(DENSITY_CENTRE, exp(state%u(3, 0)))
        ! The density between the boundary of the solver and the separatrix is not known
        if (abs(g%edge - 1) < 1.0e-9_dp) then
            line = 0
            do k = 1, g%n
                line = line + (exp(state%u(3, k - 1)) + exp(state%u(3, k)))/(2*g%n)
            end do
            mean = sum(g%volume*exp(state%u(3, :)))/sum(g%volume)
            call l%set(DENSITY_LINE, line); call l%set(DENSITY_VOLUME, mean)
        end if
        call l%derive()
    end function profile_ledger
end module milca_profile_ledger
