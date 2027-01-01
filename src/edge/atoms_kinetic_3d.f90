!> Atoms as particles in the plasma of milca_flow_3d (docs/transport-3d.md).
!>
!> The fluid of milca_atoms_3d stays in the Newton matrix, and the plasma receives the
!> difference between particles and fluid. At the end of the rounds of both the sources are
!> those of the particles, whatever the fluid is. Between two rounds the ions they make follow
!> Te, since a held cooling of the electrons would take more from a cold node than it has, and
!> the exchange of charge follows Ti and the flow.
module milca_atoms_kinetic_3d
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_atoms_3d, only: atoms_t, atoms_terms, ln_rate, molecule_rate
    use milca_field_aligned_mesh, only: fa_mesh_t
    use milca_species, only: qe => elementary_charge_si
    implicit none
    private
    public :: atoms_recombined, atoms_correction

contains

    !> Ions that become atoms at each node [1/s].
    subroutine atoms_recombined(m, gas, y, born)
        type(fa_mesh_t), intent(in) :: m
        type(atoms_t), intent(in) :: gas
        real(dp), intent(in) :: y(:, :)
        real(dp), intent(out) :: born(:)
        real(dp) :: rate, slope(2), electrons
        integer :: a
        do a = 1, m%n
            electrons = y(3, a)
            if (allocated(gas%electrons)) electrons = electrons + gas%electrons(a)
            call ln_rate(gas%recombination, y(1, a), electrons, rate, slope)
            born(a) = m%vol(a)*exp(rate + y(3, a) + electrons)
        end do
    end subroutine atoms_recombined

    !> more_atoms and extra of flow_model_t for the plasma y with ions(l) [1/s] into the wall along
    !> leg l. tally(:, a) of the particles at node a: their number, ions made [1/s], momentum
    !> along the field [N] and energy [W] given to the plasma. They contain the atoms born in the
    !> plasma, but not what the ions lose at that birth. The number follows the paths of the
    !> particles and is less noisy than the ions made. match, about 1, multiplies it so that the
    !> electrons make as many ions as the particles did. broken of flow_model_t, with molecules
    !> only, needs the ions made of molecules [1/s] and the power from the electrons [W] in
    !> tally(5:6, :).
    subroutine atoms_correction(m, gas, mass, speed, y, ions, tally, more_atoms, extra, match, &
            broken)
        type(fa_mesh_t), intent(in) :: m
        type(atoms_t), intent(in) :: gas
        real(dp), intent(in) :: mass, speed, y(:, :), ions(:), tally(:, :)
        real(dp), intent(out) :: more_atoms(:), extra(:, :), match
        real(dp), intent(out), optional :: broken(:, :)
        real(dp), parameter :: proton = 1.67262192369e-27_dp
        real(dp) :: fluid(size(y, 1), m%n), unit(size(y, 1)), born(m%n), made(m%n), total(4), &
            slope(2), rate, u, push, power, cold, from(m%n), electrons(m%n)
        integer :: a
        electrons = y(3, :)
        if (allocated(gas%electrons)) electrons = electrons + gas%electrons
        fluid = 0; unit = 1
        call atoms_terms(m, gas, mass, speed, y, reshape(ions, [1, m%nlegs]), unit, fluid, total)
        call atoms_recombined(m, gas, y, born)
        do a = 1, m%n
            call ln_rate(gas%ionisation, y(1, a), electrons(a), rate, slope)
            made(a) = tally(1, a)*exp(rate + electrons(a))
        end do
        match = sum(tally(2, :))/sum(made)
        from = 0
        if (present(broken)) from = tally(5, :)
        more_atoms = match*tally(1, :) - exp(y(size(y, 1), :))*m%vol
        do a = 1, m%n
            u = speed*y(4, a)
            push = tally(3, a) - born(a)*mass*u
            power = tally(4, a) - born(a)*(1.5_dp*qe*exp(y(2, a)) + mass*u**2/2)
            ! Heat of the ions is their energy less that of the flow.
            extra(1, a) = fluid(2, a) + power - u*push + mass*u**2/2*(match*made(a) + from(a) - born(a))
            extra(2, a) = fluid(4, a) + push
            ! What ions of this plasma give to the atoms of the particles by charge exchange.
            call ln_rate(gas%exchange, y(2, a), y(3, a), rate, slope)
            cold = tally(1, a)*exp(rate + y(3, a))
            extra(3, a) = max(cold*1.5_dp*qe*exp(y(2, a)), -extra(1, a))
            extra(4, a) = cold*mass
            if (.not. present(broken)) cycle
            broken(:2, a) = tally(5:6, a)
            call ln_rate(gas%molecule_exchange, y(2, a) + log(proton/mass), y(3, a), rate, slope)
            broken(4, a) = exp(rate)
            call molecule_rate(gas, y(1, a), electrons(a), broken(4, a), broken(3, a), slope)
        end do
    end subroutine atoms_correction
end module milca_atoms_kinetic_3d
