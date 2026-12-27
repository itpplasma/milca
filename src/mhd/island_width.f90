module milca_island_width
    !! Width of the saturated island of a tearing-unstable resonance from the ideal plasma around it
    !! (docs/resonance-range.md, saturated island).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_flux_chart, only: flux_point_t, flux_equilibrium_t
    use milca_ideal_flux_leaves, only: flux_jets_array
    use milca_ideal_flux, only: flux_space_t, flux_space_init, density_jets, aligned_jets
    use milca_ideal_families, only: family_response
    use milca_relaxed_layer, only: relaxed_mesh, find_resonances, resonance_t
    use fortnum_lapack_syev, only: fortnum_zheev
    implicit none
    private
    public :: saturated_islands

    integer, parameter, public :: ISLAND_OK = 0, ISLAND_BAD_INPUT = 1, ISLAND_IDEAL_UNSTABLE = 2, &
        ISLAND_FAILED = 3
    !> Width of the strip without helical current over that of the island: 5 %, median and 95 % of
    !! the cylinders in benchmarks/island-width/cylinder.py
    real(dp), parameter :: strip_share(3) = [0.64_dp, 0.81_dp, 0.89_dp]
    !> Radius of the rigid core of a space in Boozer angles
    real(dp), parameter :: core = 1e-3_dp
    !> Inertia that makes displacements along the field definite, which cost no energy
    real(dp), parameter :: inertia = 1e-8_dp

    type, public :: saturated_island_t
        integer :: m = 0, n = 0
        real(dp) :: rho = 0
        !> 2 W = stiffness |psi|^2 per field period, negative for a tearing-unstable resonance
        real(dp) :: stiffness = 0
        !> Width in rho of the strip that carries no resonant helical current, 0 if stable
        real(dp) :: strip = 0
        !> Full width of the island in rho and its range
        real(dp) :: width = 0, range(2) = 0
        !> The strip is narrower than the shell or reaches the next resonance, the axis or the edge
        logical :: narrow = .false., overlapping = .false.
    end type saturated_island_t
contains
    subroutine saturated_islands(equilibrium, nfp, m, n, angles, cells, mu, shell, islands, &
            status, aligned, vacuum)
        !! Islands at all resonances of one mode family with the harmonics exp(i(m theta + n zeta)),
        !! each with the other resonances shielded. angles: points in theta and zeta on a period.
        !! shell: width in rho of the relaxed shells, error of first order in it. aligned, vacuum:
        !! flux_space_init, a conducting wall on the edge without vacuum.
        class(flux_equilibrium_t), intent(in) :: equilibrium
        integer, intent(in) :: nfp, m(:), n(:), angles(2), cells
        real(dp), intent(in) :: mu, shell
        type(saturated_island_t), allocatable, intent(out) :: islands(:)
        integer, intent(out) :: status
        logical, intent(in), optional :: aligned
        complex(dp), intent(in), optional :: vacuum(:, :)
        type(flux_space_t) :: space
        type(resonance_t), allocatable :: list(:)
        complex(dp) :: none(size(m), 0)
        complex(dp), allocatable :: x(:, :), stiffness(:, :)
        real(dp), allocatable :: edges(:)
        integer :: k, h, below, negative
        status = ISLAND_BAD_INPUT
        allocate (islands(0))
        if (.not. (shell > 0 .and. shell < 1) .or. cells < 1 .or. any(angles < 1)) return
        if (size(m) /= size(n)) return
        call find_resonances(equilibrium, m, n, 1e-3_dp*shell, list, status)
        if (status /= 0) status = ISLAND_BAD_INPUT
        if (status /= 0 .or. size(list) == 0) return
        call relaxed_mesh(list%rho, shell, cells, edges)
        if (present(aligned)) then
            if (aligned) edges(1) = min(core, edges(2)/2)
        end if
        call flux_space_init(space, edges, 3, m, n, nfp, angles(1), angles(2), status, aligned, &
            vacuum=vacuum, resonance=list)
        if (status /= 0) status = ISLAND_BAD_INPUT
        if (status /= 0) return
        call family_response(space, equilibrium, 0.0_dp, mu, inertia, none, x, status, below)
        if (status /= 0) status = ISLAND_FAILED
        if (status /= 0) return
        call invert(x(space%flux_dof, :), stiffness, negative, status)
        if (status /= 0) return
        ! Negative directions that remain at shielded resonances
        if (below /= negative) then
            status = merge(ISLAND_IDEAL_UNSTABLE, ISLAND_FAILED, below > negative)
            return
        end if
        deallocate (islands); allocate (islands(size(list)))
        do k = 1, size(islands)
            h = list(k)%harmonic
            islands(k)%m = m(h); islands(k)%n = n(h); islands(k)%rho = list(k)%rho
            islands(k)%stiffness = real(stiffness(k, k), dp)
            if (islands(k)%stiffness >= 0) cycle
            call strip(equilibrium, space, matmul(x, stiffness(:, k)), islands(k), status)
            if (status /= 0) return
        end do
    end subroutine saturated_islands

    subroutine strip(equilibrium, space, x, island, status)
        ! x: displacement for unit flux at the island and none at the other resonances
        class(flux_equilibrium_t), intent(in) :: equilibrium
        type(flux_space_t), intent(in) :: space
        complex(dp), intent(in) :: x(:)
        type(saturated_island_t), intent(inout) :: island
        integer, intent(out) :: status
        integer, parameter :: samples = 64
        real(dp) :: near, far, left, right, value_left, value_right, middle, value
        integer :: k, cell
        ! The shell lies between edges(cell - 1) and edges(cell)
        cell = count(space%edges < island%rho)
        associate (edges => space%edges)
            near = max(island%rho - edges(cell - 1), edges(cell) - island%rho)
            far = min(island%rho - edges(0), edges(ubound(edges, 1)) - island%rho)
            do k = 1, size(space%resonance)
                if (abs(space%resonance(k)%rho - island%rho) <= near) cycle
                far = min(far, abs(space%resonance(k)%rho - island%rho) - near)
            end do
        end associate
        left = near*(1 + 1e-6_dp)
        value_left = current(left, status)
        if (status /= 0) return
        if (value_left <= 0) then
            island%narrow = .true.
            return
        end if
        do k = 1, samples
            right = near*(far/near)**(k/real(samples, dp))*(1 - 1e-6_dp*k/samples)
            if (right <= left) cycle
            value_right = current(right, status)
            if (status /= 0) return
            if (value_right <= 0) exit
            left = right; value_left = value_right
        end do
        if (k > samples) then
            island%overlapping = .true.
            return
        end if
        do while (right - left > 1e-8_dp*island%rho)
            middle = (left + right)/2
            value = current(middle, status)
            if (status /= 0) return
            if (value > 0) then
                left = middle
            else
                right = middle
            end if
        end do
        island%strip = left + right
        island%width = island%strip/strip_share(2)
        island%range = island%strip/strip_share([3, 1])
    contains
        real(dp) function current(half, status)
            ! Resonant helical current between rho -+ half over the flux, positive if it drives the
            ! growth of the island
            real(dp), intent(in) :: half
            integer, intent(out) :: status
            complex(dp) :: inner, outer
            current = 0
            inner = tangential_field(equilibrium, space, x, island, island%rho - half, status)
            if (status /= 0) return
            outer = tangential_field(equilibrium, space, x, island, island%rho + half, status)
            current = aimag(outer - inner)/island%m*orientation(equilibrium, island%rho)
        end function current
    end subroutine strip

    complex(dp) function tangential_field(equilibrium, space, x, island, rho, status) result(field)
        !! Harmonic (m, n) in straight angles of the perturbed B along theta at fixed position,
        !! the average of B1.x_theta exp(-i(m (theta + lambda) + n zeta))
        class(flux_equilibrium_t), intent(in) :: equilibrium
        type(flux_space_t), intent(in) :: space
        complex(dp), intent(in) :: x(:)
        type(saturated_island_t), intent(in) :: island
        real(dp), intent(in) :: rho
        integer, intent(out) :: status
        real(dp), parameter :: twopi = 2*acos(-1.0_dp)
        type(flux_point_t) :: e
        real(dp) :: theta, zeta, jac, b(3), g(3, 3), q(3), t(12, 12), unknowns(12, 12)
        complex(dp) :: jets(12), xi(3), slope(3, 3), change(3)
        integer :: i, j, k
        field = 0
        do j = 1, space%nzeta
            do i = 1, space%ntheta
                theta = twopi*(i - 1)/space%ntheta; zeta = twopi*(j - 1)/(space%nfp*space%nzeta)
                call density_jets(space, x, rho, theta, zeta, jets, status)
                if (status == 0 .and. space%aligned) then
                    call aligned_jets(equilibrium, rho, theta, zeta, unknowns, status)
                    jets = matmul(unknowns, jets)
                end if
                if (status /= 0) then
                    status = ISLAND_FAILED
                    return
                end if
                call equilibrium%evaluate(rho, theta, zeta, e)
                call flux_jets_array(e%xu, e%xuu, e%psi1, e%psi2, e%iota, e%iota1, e%pp, e%lam, &
                    jac, b, g, q, t)
                xi = matmul(t(1:3, :), jets)
                slope = reshape(matmul(t(4:12, :), jets), [3, 3])
                ! curl(xi x B) = B.grad xi - xi.grad B - B div xi
                change = matmul(slope, b) - matmul(g, xi) - b*sum([(slope(k, k), k=1, 3)])
                field = field + sum(change*e%xu(:, 2)) &
                    *exp(cmplx(0, -(island%m*(theta + e%lam0(1)) + island%n*zeta), dp))
            end do
        end do
        field = field/(space%ntheta*space%nzeta)
    end function tangential_field

    real(dp) function orientation(equilibrium, rho)
        class(flux_equilibrium_t), intent(in) :: equilibrium
        real(dp), intent(in) :: rho
        type(flux_point_t) :: e
        real(dp) :: jac, b(3), g(3, 3), q(3), t(12, 12)
        call equilibrium%evaluate(rho, 0.0_dp, 0.0_dp, e)
        call flux_jets_array(e%xu, e%xuu, e%psi1, e%psi2, e%iota, e%iota1, e%pp, e%lam, jac, b, g, &
            q, t)
        orientation = sign(1.0_dp, jac)
    end function orientation

    subroutine invert(matrix, inverse, negative, status)
        ! Inverse of a Hermitian matrix and the number of its negative eigenvalues
        complex(dp), intent(in) :: matrix(:, :)
        complex(dp), allocatable, intent(out) :: inverse(:, :)
        integer, intent(out) :: negative, status
        complex(dp) :: vectors(size(matrix, 1), size(matrix, 1))
        complex(dp) :: work(4*size(matrix, 1))
        real(dp) :: values(size(matrix, 1)), rwork(3*size(matrix, 1))
        integer :: k, rows
        rows = size(matrix, 1)
        vectors = (matrix + conjg(transpose(matrix)))/2
        call fortnum_zheev('V', 'U', rows, vectors, rows, values, work, size(work), rwork, status)
        if (status /= 0 .or. any(.not. abs(values) > 0)) then
            status = ISLAND_FAILED
            return
        end if
        negative = count(values < 0)
        inverse = matmul(reshape([(vectors(:, k)/values(k), k=1, size(values))], shape(vectors)), &
            conjg(transpose(vectors)))
    end subroutine invert
end module milca_island_width
