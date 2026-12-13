program test_edge_reactions
    ! Edge species and mass-action networks: invalid and duplicate species are
    ! rejected; the network rejects reactions whose proton, nucleon, charge or
    ! energy ledger does not close; its sources conserve protons, charge and
    ! energy, its Jacobian matches central differences, a reversible pair
    ! A <-> B follows the closed-form relaxation and e + H <-> H+ + 2e relaxes
    ! to the mass-action equilibrium n_H+ n_e / n_H = k_ion/k_rec.
    ! Masses do not enter ledgers or sources; heavy masses are placeholders.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_species, only: species_t
    use milca_edge_species
    use milca_edge_reactions
    implicit none
    ! hydrogen ionization energy in the declared energy unit
    real(dp), parameter :: chi = 1.0_dp

    call species_validation()
    call two_state_relaxation()
    call hydrogen_ledgers()
    call hydrogen_sources()
    call hydrogen_equilibrium()
    print '(a)', 'edge species and reaction ledgers match their oracles'

contains

    subroutine species_validation()
        type(species_set_t) :: set
        integer :: status
        call set%add(edge_species('d', 1.0_dp, 1000.0_dp, 1, 2, 0.0_dp), status)
        call require(status == SPECIES_OK, 'deuteron accepted')
        call set%add(edge_species('d', 1.0_dp, 1000.0_dp, 1, 2, 0.0_dp), status)
        call require(status == SPECIES_DUPLICATE .and. set%n() == 1, &
            'duplicate species rejected')
        call set%add(edge_species('x', 0.0_dp, 0.0_dp, 0, 0, 0.0_dp), status)
        call require(status == SPECIES_INVALID, 'non-positive mass rejected')
        call set%add(edge_species('x', 0.0_dp, 1.0_dp, 2, 1, 0.0_dp), status)
        call require(status == SPECIES_INVALID, 'fewer nucleons than protons rejected')
        call set%add(edge_species('x', 0.5_dp, 1.0_dp, 1, 1, 0.0_dp), status)
        call require(status == SPECIES_INVALID, 'non-integral charge rejected')
        call set%add(edge_species('', 0.0_dp, 1.0_dp, 0, 0, 0.0_dp), status)
        call require(status == SPECIES_INVALID, 'empty name rejected')
    end subroutine

    ! A <-> B with first-order rates: n_A(t) = n_eq + (n_A(0) - n_eq) exp(-(kf+kb) t)
    ! with n_eq = kb/(kf+kb) for n_A + n_B = 1.
    subroutine two_state_relaxation()
        type(reaction_network_t) :: net
        real(dp), parameter :: kf = 0.3_dp, kb = 1.2_dp, dt = 1e-4_dp, t_end = 2.0_dp
        real(dp) :: n(2), s(2), exact
        integer :: step, status
        call net%species%add(edge_species('A', 0.0_dp, 1.0_dp, 1, 1, 0.0_dp), status)
        call net%species%add(edge_species('B', 0.0_dp, 1.0_dp, 1, 1, 0.0_dp), status)
        call net%add(reaction('forward', ['A'], [1], ['B'], [1], 0.0_dp), status)
        call require(status == REACTION_OK, 'A -> B accepted')
        call net%add(reaction('reverse', ['B'], [1], ['A'], [1], 0.0_dp), status)
        call require(status == REACTION_OK, 'B -> A accepted')
        call net%add(reaction('reverse', ['B'], [1], ['A'], [1], 0.0_dp), status)
        call require(status == REACTION_DUPLICATE, 'duplicate reaction name rejected')
        n = [0.9_dp, 0.1_dp]
        do step = 1, nint(t_end/dt)
            ! Heun's method, error O(dt^2)
            call net%sources(n, [kf, kb], s)
            block
                real(dp) :: predicted(2), s2(2)
                predicted = n + dt*s
                call net%sources(predicted, [kf, kb], s2)
                n = n + 0.5_dp*dt*(s + s2)
            end block
        end do
        exact = kb/(kf + kb) + (0.9_dp - kb/(kf + kb))*exp(-(kf + kb)*t_end)
        call require(abs(sum(n) - 1) < 1e-14_dp, 'two-state total conserved')
        call require(abs(n(1) - exact) < 1e-8_dp, 'two-state closed-form relaxation')
    end subroutine

    subroutine hydrogen_ledgers()
        type(reaction_network_t) :: net
        type(reaction_ledger_t) :: ledger
        integer :: status
        call hydrogen(net)
        call reaction_ledger(net%species, net%reactions(1), ledger, status)
        call require(status == REACTION_OK .and. ledger%particles == 1, &
            'ionization adds one free particle')
        call reaction_ledger(net%species, net%reactions(2), ledger, status)
        call require(ledger%particles == -1, 'recombination removes one particle')

        call net%add(reaction('bad_nuclei', ['H '], [1], ['H+', 'e ', 'H '], [1, 1, 1], &
            0.0_dp), status)
        call require(status == REACTION_NONCONSERVATIVE, 'proton defect rejected')
        call reaction_ledger(net%species, reaction('bad_nuclei', ['H '], [1], &
            ['H+', 'e ', 'H '], [1, 1, 1], 0.0_dp), ledger, status)
        call require(ledger%protons == 1 .and. ledger%nucleons == 1 .and. &
            ledger%charge == 0, 'ledger records the proton defect at zero charge')
        call net%add(reaction('bad_charge', ['e '], [1], ['e ', 'H+', 'H '], [1, 1, 1], &
            0.0_dp), status)
        call require(status == REACTION_NONCONSERVATIVE, 'charge defect rejected')
        call net%add(reaction('no_energy', ['e', 'H'], [1, 1], ['H+', 'e '], [1, 2], &
            0.0_dp), status)
        call require(status == REACTION_NONCONSERVATIVE, &
            'ionization without its energy cost rejected')
        call net%add(reaction('unknown', ['D'], [1], ['H'], [1], 0.0_dp), status)
        call require(status == REACTION_UNKNOWN_SPECIES, 'unknown species rejected')
        call net%add(reaction('zero', ['H'], [0], ['H'], [1], 0.0_dp), status)
        call require(status == REACTION_INVALID .and. net%n() == 2, &
            'zero count rejected, network unchanged')
    end subroutine

    ! Sources conserve what the ledger balances and their Jacobian is the
    ! derivative of the mass-action law.
    subroutine hydrogen_sources()
        type(reaction_network_t) :: net
        real(dp) :: n(3), k(2), s(3), sp(3), sm(3), ds_dn(3, 3), ds_dk(3, 2), h
        real(dp) :: protons(3), charge(3), energy(3), heat
        integer :: a
        call hydrogen(net)
        n = [3.0e19_dp, 5.0e19_dp, 2.0e19_dp]
        k = [1.0e-14_dp, 1.0e-32_dp]
        call net%sources(n, k, s, ds_dn, ds_dk)
        do a = 1, 3
            protons(a) = net%species%items(a)%protons
            charge(a) = net%species%items(a)%species%charge
            energy(a) = net%species%items(a)%internal_energy
        end do
        ! independent event rates e + H -> H+ + 2e and H+ + 2e -> H + e
        heat = k(1)*n(1)*n(2)*net%reactions(1)%thermal &
            + k(2)*n(3)*n(1)**2*net%reactions(2)%thermal
        call require(abs(dot_product(protons, s)) < 1e-12_dp*maxval(abs(s)), &
            'sources conserve protons')
        call require(abs(dot_product(charge, s)) < 1e-12_dp*maxval(abs(s)), &
            'sources conserve charge')
        call require(abs(dot_product(energy, s) + heat) < 1e-12_dp*abs(heat), &
            'sources and heat conserve energy')
        do a = 1, 3
            h = 1e-4_dp*n(a)
            n(a) = n(a) + h
            call net%sources(n, k, sp)
            n(a) = n(a) - 2*h
            call net%sources(n, k, sm)
            n(a) = n(a) + h
            call require(maxval(abs((sp - sm)/(2*h) - ds_dn(:, a))) < &
                1e-7_dp*maxval(abs(ds_dn)), 'Jacobian against central differences')
        end do
        call require(maxval(abs(matmul(ds_dk, k) - s)) < 1e-12_dp*maxval(abs(s)), &
            'sources linear in the rate coefficients')
    end subroutine

    ! Heun steps of the network sources from n_e = n_H+ to the equilibrium.
    subroutine hydrogen_equilibrium()
        type(reaction_network_t) :: net
        real(dp), parameter :: total = 1.0e20_dp, dt = 1.0e-8_dp
        real(dp) :: n(3), s(3), s2(3), k(2), ratio
        integer :: step
        call hydrogen(net)
        k = [1.0e-14_dp, 1.0e-32_dp]
        n = [0.2_dp, 0.8_dp, 0.2_dp]*total
        do step = 1, 40000
            call net%sources(n, k, s)
            call net%sources(n + dt*s, k, s2)
            n = n + 0.5_dp*dt*(s + s2)
            if (mod(step, 4000) == 0) then
                call require(abs(n(2) + n(3) - total) < 1e-11_dp*total, &
                    'nuclei conserved along the relaxation')
                call require(abs(n(3) - n(1)) < 1e-13_dp*total, &
                    'quasi-neutrality conserved along the relaxation')
            end if
        end do
        ratio = n(3)*n(1)/n(2)
        call require(abs(ratio/(k(1)/k(2)) - 1) < 1e-8_dp, &
            'relaxes to the mass-action equilibrium')
    end subroutine

    ! e, H, H+ with e + H -> H+ + 2e and H+ + 2e -> H + e.
    subroutine hydrogen(net)
        type(reaction_network_t), intent(out) :: net
        integer :: status
        call net%species%add(edge_species('e', -1.0_dp, 1.0_dp, 0, 0, 0.0_dp), status)
        call net%species%add(edge_species('H', 0.0_dp, 1000.0_dp, 1, 1, -chi), status)
        call net%species%add(edge_species('H+', 1.0_dp, 1000.0_dp, 1, 1, 0.0_dp), status)
        call require(net%species%n() == 3, 'hydrogen species accepted')
        call net%add(reaction('ionization', ['e', 'H'], [1, 1], ['H+', 'e '], [1, 2], &
            -chi), status)
        call require(status == REACTION_OK, 'ionization accepted')
        call net%add(reaction('recombination', ['H+', 'e '], [1, 2], ['H', 'e'], [1, 1], &
            chi), status)
        call require(status == REACTION_OK, 'three-body recombination accepted')
    end subroutine

    pure function edge_species(name, charge, mass, protons, nucleons, energy) result(sp)
        character(*), intent(in) :: name
        real(dp), intent(in) :: charge, mass, energy
        integer, intent(in) :: protons, nucleons
        type(edge_species_t) :: sp
        sp%species = species_t(name, charge, mass)
        sp%protons = protons; sp%nucleons = nucleons; sp%internal_energy = energy
    end function

    pure function reaction(name, reactants, mu, products, nu, thermal) result(r)
        character(*), intent(in) :: name, reactants(:), products(:)
        integer, intent(in) :: mu(:), nu(:)
        real(dp), intent(in) :: thermal
        type(reaction_t) :: r
        integer :: j
        r%name = name; r%thermal = thermal
        allocate (r%reactants(size(mu)), r%products(size(nu)))
        do j = 1, size(mu)
            r%reactants(j) = participant_t(reactants(j), mu(j))
        end do
        do j = 1, size(nu)
            r%products(j) = participant_t(products(j), nu(j))
        end do
    end function

    subroutine require(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (.not. ok) then
            print '(a)', 'FAILED: '//what
            error stop 1
        end if
    end subroutine
end program test_edge_reactions
