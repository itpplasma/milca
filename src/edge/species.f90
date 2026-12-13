!> Edge species with the composition that reaction ledgers balance.
!>
!> Name, charge and mass come from the shared species_t. Edge species declare
!> the charge in units of e, so it must be integral. Protons and nucleons
!> count the nuclei and baryons of one particle; an electron has none.
!> internal_energy is the energy of the bound state relative to its free
!> constituents (e.g. minus the ionization energy of a ground-state atom), in
!> the energy unit that the reactions use.
module milca_edge_species
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_species, only: species_t
    implicit none
    private
    public :: edge_species_t, species_set_t, species_index

    integer, parameter, public :: SPECIES_OK = 0, SPECIES_INVALID = 1, &
        SPECIES_DUPLICATE = 2

    type :: edge_species_t
        type(species_t) :: species
        integer :: protons = 0, nucleons = 0
        real(dp) :: internal_energy = 0.0_dp
    end type

    type :: species_set_t
        type(edge_species_t), allocatable :: items(:)
    contains
        procedure :: add => species_set_add
        procedure :: n => species_set_count
    end type
contains
    subroutine species_set_add(self, sp, status)
        class(species_set_t), intent(inout) :: self
        type(edge_species_t), intent(in) :: sp
        integer, intent(out) :: status
        status = SPECIES_INVALID
        if (len_trim(sp%species%name) == 0 .or. .not. sp%species%mass > 0) return
        if (sp%protons < 0 .or. sp%nucleons < sp%protons) return
        if (abs(sp%species%charge - anint(sp%species%charge)) > 0) return
        status = SPECIES_DUPLICATE
        if (species_index(self, sp%species%name) > 0) return
        if (.not. allocated(self%items)) allocate (self%items(0))
        self%items = [self%items, sp]
        status = SPECIES_OK
    end subroutine

    pure integer function species_set_count(self) result(n)
        class(species_set_t), intent(in) :: self
        n = 0
        if (allocated(self%items)) n = size(self%items)
    end function

    !> Position of the named species, 0 when absent.
    pure integer function species_index(set, name) result(idx)
        type(species_set_t), intent(in) :: set
        character(*), intent(in) :: name
        integer :: i
        idx = 0
        do i = 1, set%n()
            if (set%items(i)%species%name == name) then
                idx = i
                return
            end if
        end do
    end function
end module milca_edge_species
