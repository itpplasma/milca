module milca_operating_ledger
    !! Account of a steady state of the operating map (docs/power-ledger.md)
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_confinement_factor, only: set_factors
    use milca_operating_map, only: operating_map_t, operating_t
    use milca_power_ledger
    implicit none
    private
    public :: operating_ledger

contains

    function operating_ledger(map, op, title) result(l)
        !! The external heating counts as absorbed by the thermal plasma, its kind is open. The
        !! helium lost follows from the helium content and its residence time, not from the
        !! reactions, so that its balance is a test.
        type(operating_map_t), intent(in) :: map
        type(operating_t), intent(in) :: op
        character(*), intent(in) :: title
        type(power_ledger_t) :: l
        real(dp) :: charged, mean
        integer, parameter :: part(*) = [P_TO_ELECTRONS, P_TO_IONS, P_THERMALISED, P_PROMPT, &
            P_COLLISIONAL, P_EXCHANGE]
        real(dp), allocatable :: known(:)
        integer :: k
        l%title = title; l%line_share = map%options%line_share
        call l%no_beam()
        do k = 1, size(part)
            call l%set(part(k), 0.0_dp, ORIGIN_CONTAINED)
        end do
        do k = FLOW_FUELLED, FLOW_BURNT, FLOW_BURNT - FLOW_FUELLED
            call l%set(particle(ION_HE4, k), 0.0_dp, ORIGIN_NEGLECTED)
        end do
        call l%set(particle(ION_HE4, FLOW_RATE), 0.0_dp, ORIGIN_GIVEN)
        call l%set(P_OTHER, op%needed); call l%set(P_DIRECT, op%needed)
        call l%set(P_OHMIC, quantity('ohmic_power'), ORIGIN_GIVEN)
        call l%set(P_FUSION, op%fusion)
        charged = op%fusion - op%neutron
        call l%set(P_CHARGED, charged); call l%set(P_NEUTRON, op%fusion - charged)
        call l%set(P_FAST_HEAT, quantity('alpha_confined_fraction')*charged)
        call l%set(P_FAST_LOST, (1 - quantity('alpha_confined_fraction'))*charged)
        call l%set(P_CHARGED_THERMAL, l%value(P_FAST_HEAT))
        call l%set(P_BREMSSTRAHLUNG, op%bremsstrahlung); call l%set(P_LINE, op%line)
        call l%set(P_SYNCHROTRON, op%synchrotron); call l%set(P_TRANSPORT, op%crossing)
        call l%set(W_THERMAL, op%energy); if (.not. map%beamed) call l%set(W_DIAMAGNETIC, op%energy)
        call l%set_thermal(op%rate, map%mixed)
        if (map%beamed) call add_beams()
        mean = op%mean_density
        call l%set(particle(ION_HE4, FLOW_LOST), op%helium*mean*quantity('volume') &
            /(quantity('helium_time_ratio')*op%confinement))
        call l%set(DENSITY_LINE, op%density, ORIGIN_GIVEN); call l%set(DENSITY_VOLUME, mean)
        call l%set(DENSITY_CENTRE, mean*quantity('density_peaking'))
        call l%derive()
        allocate (known(size(map%tables%quantity)), source=0.0_dp)
        do k = 1, size(op%y)
            known(map%chain%node(k)%quantity) = exp(op%y(k))
        end do
        call set_factors(l, map%tables, known)
    contains
        subroutine add_beams()
            !! Given by what the ions receive. Their energy in the plasma is not calculated
            integer :: j
            call l%set(P_BEAM, op%beam_power, ORIGIN_GIVEN); call l%set(P_FAST_BORN, op%beam_power)
            call l%set(P_OTHER, op%needed - op%beam_power)
            call l%set(P_DIRECT, op%needed - op%beam_power)
            call l%set(P_FAST_HEAT, l%value(P_FAST_HEAT) + op%beam_power)
            if (charged > 0) call l%set(P_CHARGED_THERMAL, l%value(P_CHARGED_THERMAL)*sum((op%rate - op%beamed) &
                *(reaction_energy - neutron_energy))/sum(op%rate*(reaction_energy - neutron_energy)))
            l%origin(W_FAST) = ORIGIN_UNKNOWN
            do j = 1, channels
                call l%set(reaction(j, PAIR_THERMAL), op%rate(j) - op%beamed(j))
                call l%set(reaction(j, PAIR_BEAM_TARGET), op%beamed(j))
            end do
            do j = 1, size(map%beams%isotope)
                associate (at => particle(map%beams%isotope(j), FLOW_INJECTED))
                    call l%set(at, l%value(at) + op%beam_particles*map%beams%part(j) &
                        *map%beams%share(j))
                end associate
            end do
        end subroutine add_beams

        real(dp) function quantity(name)
            character(*), intent(in) :: name
            quantity = exp(op%y(map%position(name)))
        end function quantity
    end function operating_ledger
end module milca_operating_ledger
