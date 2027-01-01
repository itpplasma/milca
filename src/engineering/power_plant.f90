module milca_power_plant
    !! Electric power, mass and cost of a fusion power plant (docs/power-plant.md). Powers in MW,
    !! money in US dollars of 2018.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_plant_leaves, only: plant_gross, plant_gross_vjp, plant_recirculated, plant_recirculated_vjp
    implicit none
    private
    public :: plant_t, plant_balance_t, power_plant, plant_power_error, capital_cost, electricity_cost, &
        shell_volume, plant_inputs

    real(dp), parameter :: pi = acos(-1.0_dp), surroundings = 300
    integer, parameter :: plant_inputs = 11
    !> Overnight cost [$/kW] of magnetic confinement plants, median and standard deviation of its
    !! logarithm, over the literature: first plant, tenth plant, mature technology (Table 1)
    real(dp), parameter :: overnight(2, 3) = reshape([9.339_dp, 0.443_dp, 8.658_dp, 0.333_dp, &
        8.418_dp, 0.328_dp], [2, 3])

    !> Neutrons, charged products and absorbed heating [MW], plug power of the heating [MW],
    !! multiplication of the neutron power in the blanket, pump power in the coolant over its heat, efficiency
    !! of the pumps, of the turbines and generators, heat at the temperature cold_temperature [MW, K],
    !! share of Carnot's efficiency of the refrigerator, other consumers [MW]
    type :: plant_t
        real(dp) :: p_neutron = 0, p_charged = 0, heating = 0, plug = 0, multiplication = 1, pump_share = 0, &
            pump_efficiency = 0.85_dp, efficiency = 0, cold_load = 0, cold_temperature = 4.5_dp, &
            carnot_share = 0.25_dp, base = 0
    end type plant_t

    !> Heat in the coolant, gross, recirculated and net electric power [MW]. Derivatives of the net
    !! power in the order of plant_t without cold_temperature
    type :: plant_balance_t
        real(dp) :: thermal = 0, gross = 0, recirculated = 0, net = 0, pumps = 0, refrigerator = 0
        real(dp) :: dnet(plant_inputs) = 0
    end type plant_balance_t
contains
    pure subroutine power_plant(p, b, status)
        type(plant_t), intent(in) :: p
        type(plant_balance_t), intent(out) :: b
        integer, intent(out) :: status
        real(dp) :: g(6), h(9)
        status = 1
        if (.not. (min(p%p_neutron, p%p_charged, p%heating, p%plug, p%pump_share, p%cold_load, p%base) >= 0 &
            .and. min(p%multiplication, p%pump_efficiency, p%efficiency, p%carnot_share, p%cold_temperature) > 0 &
            .and. max(p%pump_efficiency, p%efficiency, p%carnot_share) <= 1 &
            .and. p%cold_temperature < surroundings)) return
        status = 0
        call plant_gross(p%p_neutron, p%p_charged, p%heating, p%multiplication, p%pump_share, p%efficiency, &
            b%thermal, b%gross)
        call plant_recirculated(b%thermal, p%plug, p%pump_share, p%pump_efficiency, p%cold_load, &
            p%cold_temperature, surroundings, p%carnot_share, p%base, b%recirculated)
        b%net = b%gross - b%recirculated
        b%pumps = p%pump_share*b%thermal/(1 + p%pump_share)/p%pump_efficiency
        b%refrigerator = b%recirculated - p%plug - p%base - b%pumps
        call plant_recirculated_vjp(b%thermal, p%plug, p%pump_share, p%pump_efficiency, p%cold_load, &
            p%cold_temperature, surroundings, p%carnot_share, p%base, -1.0_dp, h(1), h(2), h(3), h(4), h(5), &
            h(6), h(7), h(8), h(9))
        call plant_gross_vjp(p%p_neutron, p%p_charged, p%heating, p%multiplication, p%pump_share, p%efficiency, &
            h(1), 1.0_dp, g(1), g(2), g(3), g(4), g(5), g(6))
        b%dnet = [g(1), g(2), g(3), h(2), g(4), g(5) + h(3), h(4), g(6), h(5), h(8), h(9)]
    end subroutine power_plant

    !> Error of the net power [MW] from independent relative errors of the inputs
    pure real(dp) function plant_power_error(p, b, relative) result(error)
        type(plant_t), intent(in) :: p
        type(plant_balance_t), intent(in) :: b
        real(dp), intent(in) :: relative(plant_inputs)
        error = norm2(b%dnet*relative*[p%p_neutron, p%p_charged, p%heating, p%plug, p%multiplication, p%pump_share, &
            p%pump_efficiency, p%efficiency, p%cold_load, p%carnot_share, p%base])
    end function plant_power_error

    !> Overnight cost [$/kW] of a plant with the net power [MW]: median of the literature for plants
    !! of 1000 MW and standard deviation of its logarithm. Far from 1000 MW the cost per power changes, by
    !! the six-tenths rule with the power -0.4, which widens the band.
    pure subroutine capital_cost(net, maturity, cost, spread)
        real(dp), intent(in) :: net
        integer, intent(in) :: maturity
        real(dp), intent(out) :: cost, spread
        cost = exp(overnight(1, maturity))
        spread = hypot(overnight(2, maturity), 0.4_dp*log(net/1000))
    end subroutine capital_cost

    !> Cost of electricity [$/MWh]: overnight cost [$/kW] with the interest during construction
    !! [years], paid back in equal yearly rates, fixed [$/kW/year] and variable [$/MWh] operation
    pure real(dp) function electricity_cost(overnight_cost, interest, construction, life, capacity_factor, &
        fixed, variable) result(cost)
        real(dp), intent(in) :: overnight_cost, interest, construction, life, capacity_factor, fixed, variable
        real(dp) :: total, rate
        total = overnight_cost*(1 + interest*construction/2 + (interest*construction)**2/6)
        rate = interest/(1 - (1 + interest)**(-life))
        cost = (total*rate + fixed)/(8.76_dp*capacity_factor) + variable
    end function electricity_cost

    !> Volume [m^3] between two ellipses around the torus by the theorem of Pappus: inner ellipse of
    !! the half axes a, b around the radius r, outer face further by the thickness inside, outside and above
    pure real(dp) function shell_volume(r, a, b, inside, outside, above) result(volume)
        real(dp), intent(in) :: r, a, b, inside, outside, above
        volume = 2*pi**2*((r + (outside - inside)/2)*(a + (outside + inside)/2)*(b + above) - r*a*b)
    end function shell_volume
end module milca_power_plant
