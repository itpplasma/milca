!> Mass-action reaction network with algebraic conservation ledgers.
!>
!> A reaction r with reactant counts mu_ar and product counts pi_ar has the
!> event rate R_r = k_r prod_a n_a^mu_ar, so k_r has the unit
!> m^(3(m_r-1))/s with molecularity m_r = sum_a mu_ar, and the density
!> sources are S_a = sum_r (pi_ar - mu_ar) R_r. Protons, nucleons and charge
!> balance exactly per event. The energy ledger closes with the declared
!> per-event energies released to the thermal pool and to radiation:
!> sum_a (pi_ar - mu_ar) E_a + thermal_r + radiated_r = 0 with the species
!> internal energies E_a. A network accepts only reactions whose ledger
!> closes; momentum needs velocity-resolved products and is not part of it.
module milca_edge_reactions
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_species, only: species_set_t, species_index
    implicit none
    private
    public :: participant_t, reaction_t, reaction_ledger_t, reaction_network_t
    public :: reaction_ledger

    integer, parameter, public :: REACTION_OK = 0, REACTION_INVALID = 1, &
        REACTION_UNKNOWN_SPECIES = 2, REACTION_DUPLICATE = 3, &
        REACTION_NONCONSERVATIVE = 4

    type :: participant_t
        character(16) :: species = ''
        integer :: count = 1
    end type

    type :: reaction_t
        character(32) :: name = ''
        type(participant_t), allocatable :: reactants(:), products(:)
        !> Energy per event released to the thermal pool and to radiation.
        real(dp) :: thermal = 0.0_dp, radiated = 0.0_dp
        character(64) :: provenance = ''
    end type

    !> Net change per event; conservative reactions have zero protons,
    !> nucleons, charge and energy defect.
    type :: reaction_ledger_t
        integer :: particles = 0, protons = 0, nucleons = 0, charge = 0
        real(dp) :: energy = 0.0_dp
        !> Sum of the magnitudes entering the energy defect.
        real(dp) :: energy_scale = 0.0_dp
    end type

    type :: reaction_network_t
        type(species_set_t) :: species
        type(reaction_t), allocatable :: reactions(:)
        !> Net stoichiometry (species, reaction) and reactant counts.
        integer, allocatable :: net(:, :), reactant_count(:, :)
    contains
        procedure :: add => network_add
        procedure :: n => network_count
        procedure :: sources => network_sources
    end type
contains
    !> Ledger of one event; status is REACTION_UNKNOWN_SPECIES when a
    !> participant is not in the species set.
    pure subroutine reaction_ledger(species, rxn, ledger, status)
        type(species_set_t), intent(in) :: species
        type(reaction_t), intent(in) :: rxn
        type(reaction_ledger_t), intent(out) :: ledger
        integer, intent(out) :: status
        integer :: side, j, a, c
        status = REACTION_OK
        ledger%energy = rxn%thermal + rxn%radiated
        ledger%energy_scale = abs(rxn%thermal) + abs(rxn%radiated)
        do side = -1, 1, 2
            do j = 1, merge(size(rxn%reactants), size(rxn%products), side < 0)
                if (side < 0) then
                    a = species_index(species, rxn%reactants(j)%species)
                    c = -rxn%reactants(j)%count
                else
                    a = species_index(species, rxn%products(j)%species)
                    c = rxn%products(j)%count
                end if
                if (a == 0) then
                    status = REACTION_UNKNOWN_SPECIES
                    return
                end if
                associate (sp => species%items(a))
                    ledger%particles = ledger%particles + c
                    ledger%protons = ledger%protons + c*sp%protons
                    ledger%nucleons = ledger%nucleons + c*sp%nucleons
                    ledger%charge = ledger%charge + c*nint(sp%species%charge)
                    ledger%energy = ledger%energy + c*sp%internal_energy
                    ledger%energy_scale = ledger%energy_scale + abs(c*sp%internal_energy)
                end associate
            end do
        end do
    end subroutine

    subroutine network_add(self, rxn, status)
        class(reaction_network_t), intent(inout) :: self
        type(reaction_t), intent(in) :: rxn
        integer, intent(out) :: status
        type(reaction_ledger_t) :: ledger
        integer, allocatable :: net(:, :), reactant_count(:, :)
        integer :: nr, ns, j, a

        status = REACTION_INVALID
        if (len_trim(rxn%name) == 0) return
        if (.not. (allocated(rxn%reactants) .and. allocated(rxn%products))) return
        if (size(rxn%reactants) == 0 .or. size(rxn%products) == 0) return
        if (any(rxn%reactants%count <= 0) .or. any(rxn%products%count <= 0)) return
        status = REACTION_DUPLICATE
        nr = self%n()
        do j = 1, nr
            if (self%reactions(j)%name == rxn%name) return
        end do
        call reaction_ledger(self%species, rxn, ledger, status)
        if (status /= REACTION_OK) return
        status = REACTION_NONCONSERVATIVE
        if (ledger%protons /= 0 .or. ledger%nucleons /= 0 .or. ledger%charge /= 0) return
        if (abs(ledger%energy) > 64*epsilon(1.0_dp)*ledger%energy_scale) return

        ns = self%species%n()
        allocate (net(ns, nr + 1), reactant_count(ns, nr + 1), source=0)
        if (nr > 0) then
            net(:, :nr) = self%net
            reactant_count(:, :nr) = self%reactant_count
        end if
        do j = 1, size(rxn%reactants)
            a = species_index(self%species, rxn%reactants(j)%species)
            reactant_count(a, nr + 1) = reactant_count(a, nr + 1) + rxn%reactants(j)%count
            net(a, nr + 1) = net(a, nr + 1) - rxn%reactants(j)%count
        end do
        do j = 1, size(rxn%products)
            a = species_index(self%species, rxn%products(j)%species)
            net(a, nr + 1) = net(a, nr + 1) + rxn%products(j)%count
        end do
        call move_alloc(net, self%net)
        call move_alloc(reactant_count, self%reactant_count)
        if (.not. allocated(self%reactions)) allocate (self%reactions(0))
        self%reactions = [self%reactions, rxn]
        status = REACTION_OK
    end subroutine

    pure integer function network_count(self) result(n)
        class(reaction_network_t), intent(in) :: self
        n = 0
        if (allocated(self%reactions)) n = size(self%reactions)
    end function

    !> Sources S(species) at densities n(species) and rate coefficients
    !> k(reaction), with optional dS/dn (species, species) and
    !> dS/dk (species, reaction). Species must not be added after reactions.
    pure subroutine network_sources(self, n, k, s, ds_dn, ds_dk)
        class(reaction_network_t), intent(in) :: self
        real(dp), intent(in) :: n(:), k(:)
        real(dp), intent(out) :: s(:)
        real(dp), intent(out), optional :: ds_dn(:, :), ds_dk(:, :)
        real(dp) :: product_n, partial
        integer :: r, a, b

        s = 0
        if (present(ds_dn)) ds_dn = 0
        do r = 1, self%n()
            product_n = 1
            do a = 1, size(n)
                if (self%reactant_count(a, r) > 0) &
                    product_n = product_n*n(a)**self%reactant_count(a, r)
            end do
            s = s + self%net(:, r)*(k(r)*product_n)
            if (present(ds_dk)) ds_dk(:, r) = self%net(:, r)*product_n
            if (.not. present(ds_dn)) cycle
            do b = 1, size(n)
                if (self%reactant_count(b, r) == 0) cycle
                partial = k(r)*self%reactant_count(b, r)*n(b)**(self%reactant_count(b, r) - 1)
                do a = 1, size(n)
                    if (a /= b .and. self%reactant_count(a, r) > 0) &
                        partial = partial*n(a)**self%reactant_count(a, r)
                end do
                ds_dn(:, b) = ds_dn(:, b) + self%net(:, r)*partial
            end do
        end do
    end subroutine
end module milca_edge_reactions
