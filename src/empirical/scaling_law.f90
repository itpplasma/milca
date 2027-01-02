module milca_scaling_law
    !! What physics fixes in a power law of the confinement time (docs/scaling-laws.md). The fits are
    !! those of fortinfer.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: similarity_constraint

contains

    pure subroutine similarity_constraint(role, free, constraint, value, valid)
        !! Exponents of an energy confinement time tau that follow from the invariance of
        !! tau B = F(rho_*, beta, nu_*, geometry, q) under changes of density n, temperature T, field
        !! B and size R (Kadomtsev 1975, Connor and Taylor 1977). With I ~ B R and P ~ n T R^3/tau
        !! each row is one change of (n, T, B, R) that keeps every dimensionless number of F.
        character(*), intent(in) :: role(:)
            !! current, field, density, power, size, or aspect, elongation, mass or blank for a
            !! dimensionless input
        integer, intent(in) :: free
            !! 0: F depends on rho_*, beta and nu_*. 1: not on nu_*. 2: neither on nu_* nor on beta
        real(dp), allocatable, intent(out) :: constraint(:, :), value(:)
        logical, intent(out) :: valid
        real(dp), parameter :: change(4, 3) = reshape([ &
            -2.0_dp, -0.5_dp, -1.25_dp, 1.0_dp, &
            0.0_dp, 2.0_dp, 1.0_dp, 0.0_dp, &
            1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp], [4, 3])
        integer :: i, k
        valid = free >= 0 .and. free <= 2
        allocate (constraint(merge(free + 1, 0, valid), size(role)), value(merge(free + 1, 0, valid)))
        do k = 1, size(value)
            associate (n => change(1, k), t => change(2, k), b => change(3, k), r => change(4, k))
                value(k) = -b
                do i = 1, size(role)
                    select case (role(i))
                    case ('current'); constraint(k, i) = b + r
                    case ('field'); constraint(k, i) = b
                    case ('density'); constraint(k, i) = n
                    case ('power'); constraint(k, i) = n + t + 3*r + b
                    case ('size'); constraint(k, i) = r
                    case ('', 'aspect', 'elongation', 'mass'); constraint(k, i) = 0
                    case default; valid = .false.
                    end select
                end do
            end associate
        end do
    end subroutine similarity_constraint
end module milca_scaling_law
