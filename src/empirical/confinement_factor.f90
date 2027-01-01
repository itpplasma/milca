module milca_confinement_factor
    !! Confinement time over that of a published law, and the change of this factor from one
    !! convention of the loss power to another (docs/power-ledger.md)
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_knowledge, only: knowledge_t, max_sources
    use milca_power_ledger
    implicit none
    private
    public :: law_time, factor_ratio, set_factors

contains

    pure subroutine law_time(tables, law, value, power, time, exponent)
        !! time: confinement time [s] of the power law `law` at the heating power [MW]. value: all
        !! quantities in the units and order of the tables, 0 if unknown. exponent: of the power.
        !! time = 0 if the law is not in the tables or needs an unknown quantity.
        type(knowledge_t), intent(in) :: tables
        character(*), intent(in) :: law
        real(dp), intent(in) :: value(:), power
        real(dp), intent(out) :: time, exponent
        integer :: i, k
        time = 0; exponent = 0
        i = findloc(tables%relation%name == law, .true., 1)
        if (i == 0 .or. power <= 0) return
        associate (r => tables%relation(i))
            time = tables%factor(r)
            do k = 1, max_sources
                if (r%source(k) == '') cycle
                if (r%source(k) == 'heating_power') then
                    exponent = r%exponent(k); time = time*power**exponent
                else
                    time = time*value(tables%find(r%source(k)))**r%exponent(k)
                    if (.not. value(tables%find(r%source(k))) > 0) time = -1
                end if
                if (time <= 0) exit
            end do
        end associate
        time = max(time, 0.0_dp)
    end subroutine law_time

    pure real(dp) function factor_ratio(l, from, to, exponent) result(ratio)
        !! Factor over a law P^exponent with the confinement time `to` and its loss power over that
        !! with `from`: (tau_to/tau_from)(P_to/P_from)^-exponent. 0 if one of them is unknown.
        type(power_ledger_t), intent(in) :: l
        integer, intent(in) :: from, to !! TAU_THERMAL to TAU_CONFINED
        real(dp), intent(in) :: exponent
        integer :: at(4)
        at = [to, from, loss_of(to), loss_of(from)]
        ratio = 0
        if (any(l%origin(at) == ORIGIN_UNKNOWN)) return
        ratio = l%value(to)/l%value(from)*(l%value(at(3))/l%value(at(4)))**(-exponent)
    end function factor_ratio

    pure integer function loss_of(tau)
        integer, intent(in) :: tau
        integer, parameter :: loss(TAU_THERMAL:TAU_CONFINED) = [LOSS_THERMAL, LOSS_REDUCED, &
            LOSS_INPUT, LOSS_ABSORBED, LOSS_DIAMAGNETIC, LOSS_CONFINED]
        loss_of = loss(tau)
    end function loss_of

    subroutine set_factors(l, tables, value)
        !! Factors over IPB98(y,2), ISS95 and ISS04 of a ledger whose confinement times are known,
        !! each with the loss power of its convention
        type(power_ledger_t), intent(inout) :: l
        type(knowledge_t), intent(in) :: tables
        real(dp), intent(in) :: value(:)
        call put(FACTOR_IPB98, 'tau_ipb98y2', TAU_THERMAL)
        call put(FACTOR_IPB98_REDUCED, 'tau_ipb98y2', TAU_REDUCED)
        call put(FACTOR_ISS95, 'tau_iss95', TAU_CONFINED)
        call put(FACTOR_ISS04, 'tau_iss04', TAU_CONFINED)
    contains
        subroutine put(at, law, tau)
            integer, intent(in) :: at, tau
            character(*), intent(in) :: law
            real(dp) :: time, exponent
            if (l%origin(tau) == ORIGIN_UNKNOWN .or. l%origin(loss_of(tau)) == ORIGIN_UNKNOWN) return
            call law_time(tables, law, value, l%value(loss_of(tau)), time, exponent)
            if (time > 0) call l%set(at, l%value(tau)/time)
        end subroutine put
    end subroutine set_factors
end module milca_confinement_factor
