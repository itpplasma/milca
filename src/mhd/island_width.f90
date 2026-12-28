module milca_island_width
    !! Width of saturated islands from the ideal plasma around them, driven by the current gradient,
    !! the pressure and the bootstrap current
    !! (docs/resonance-range.md, saturated island).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_flux_chart, only: flux_point_t, flux_equilibrium_t
    use milca_ideal_flux_leaves, only: flux_jets_array
    use milca_ideal_flux, only: flux_space_t, flux_space_init, density_jets, aligned_jets
    use milca_ideal_families, only: family_response
    use milca_ideal_mercier, only: mercier_t, flux_mercier
    use milca_flux_label, only: flux_table
    use milca_relaxed_layer, only: relaxed_mesh, find_resonances, resonance_t
    use fortnum_lapack_syev, only: fortnum_zheev
    implicit none
    private
    public :: saturated_islands

    integer, parameter, public :: ISLAND_OK = 0, ISLAND_BAD_INPUT = 1, ISLAND_IDEAL_UNSTABLE = 2, &
        ISLAND_FAILED = 3
    !> Width of the strip around the resonance over that of the island whose current it carries
    real(dp), parameter :: strip_share = 0.41_dp
    !> Loss of drive by the current gradient, value and range (benchmarks/island-width)
    real(dp), parameter :: gradient_loss(3) = [0.62_dp, 0.78_dp, 0.30_dp]
    !> Drive of a current lost inside the island (docs/reduced-mhd-nn2.md, B4)
    real(dp), parameter :: lost_current = 6.340_dp
    !> Heat conduction across the surfaces fills an island narrower than this times critical
    real(dp), parameter :: filling = 1.58_dp
    !> Radius of the rigid core of a space in Boozer angles
    real(dp), parameter :: core = 1e-3_dp
    !> Inertia that makes displacements along the field definite, which cost no energy, over the
    !! bending energy at the edge of the shells
    real(dp), parameter :: inertia = 1e-4_dp
    real(dp), parameter :: pi = acos(-1.0_dp)

    type, public :: saturated_island_t
        integer :: m = 0, n = 0
        real(dp) :: rho = 0
        !> 2 W = stiffness |psi|^2 per field period, negative for a tearing-unstable resonance
        real(dp) :: stiffness = 0
        !> Full width of the island in rho and its range, 0 without an island
        real(dp) :: width = 0, range(2) = 0
        !> Width from which an island grows to it, 0 if it grows by itself
        real(dp) :: seed = 0
        !> Change of the shear by the lost bootstrap current, relative, and the same for the
        !! curvature: D_R/(alpha_s - H). Positive values drive the island.
        real(dp) :: bootstrap = 0, curvature = 0
        !> Width below which heat conduction across the surfaces restores the pressure gradient
        real(dp) :: critical = 0
        !> D_I of Mercier, set in an ideally unstable plasma, which has no widths. Interchange
        !! modes at the resonance are unstable for positive values
        real(dp) :: interchange = 0
        !> The strip is narrower than the shell or the island reaches the next resonance, the axis
        !! or the edge
        logical :: narrow = .false., overlapping = .false.
    end type saturated_island_t

    !> Shares at full widths in rho for an island at rest where the electric drift vanishes, one
    !! that moves with the electrons and one that moves with the ions
    type, public :: island_drive_t
        real(dp), allocatable :: width(:), share(:, :), error(:, :)
        !> Poloidal gyroradius of thermal ions in rho, sqrt(eps) of it for their banana orbits
        real(dp) :: gyroradius = 0, orbit = 0, asymmetry = 0
    contains
        procedure :: at => island_drive_at
    end type island_drive_t
contains
    subroutine saturated_islands(equilibrium, nfp, m, n, angles, cells, mu, shell, islands, &
            status, aligned, vacuum, bootstrap, conduction, drives)
        !! Islands at all resonances of one mode family with the harmonics exp(i(m theta + n zeta)),
        !! each with the other resonances shielded. angles: points in theta and zeta on a period.
        !! shell: width in rho of the relaxed shells, error of first order in it. aligned, vacuum:
        !! flux_space_init, a conducting wall on the edge without vacuum. bootstrap: mu0 <j.B>/<B^2>
        !! of the bootstrap current at rho = 0, 1/k, ..., 1. conduction: perpendicular over parallel
        !! heat diffusivity, 0 if absent. drives: share of the bootstrap current that the islands
        !! lose, from drift kinetics, in the order of islands, instead of the effect of conduction
        !! on it. Without widths the latter. ISLAND_IDEAL_UNSTABLE: resonances without widths.
        class(flux_equilibrium_t), intent(in) :: equilibrium
        integer, intent(in) :: nfp, m(:), n(:), angles(2), cells
        real(dp), intent(in) :: mu, shell
        type(saturated_island_t), allocatable, intent(out) :: islands(:)
        integer, intent(out) :: status
        logical, intent(in), optional :: aligned
        complex(dp), intent(in), optional :: vacuum(:, :)
        real(dp), intent(in), optional :: bootstrap(0:), conduction
        type(island_drive_t), intent(in), optional :: drives(:)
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
        if (present(bootstrap)) then
            if (size(bootstrap) < 4) return
        end if
        if (present(conduction)) then
            if (.not. conduction >= 0) return
        end if
        call find_resonances(equilibrium, m, n, 1e-3_dp*shell, list, status)
        if (status /= 0) status = ISLAND_BAD_INPUT
        if (status /= 0 .or. size(list) == 0) return
        if (present(drives)) then
            if (size(drives) /= size(list)) status = ISLAND_BAD_INPUT
            if (status /= 0) return
        end if
        call relaxed_mesh(list%rho, shell, cells, edges)
        if (present(aligned)) then
            if (aligned) edges(1) = min(core, edges(2)/2)
        end if
        call flux_space_init(space, edges, 3, m, n, nfp, angles(1), angles(2), status, aligned, &
            vacuum=vacuum, resonance=list)
        if (status /= 0) status = ISLAND_BAD_INPUT
        if (status /= 0) return
        call family_response(space, equilibrium, 0.0_dp, mu, &
            inertia*bending(equilibrium, m(list%harmonic), list%rho, shell/2), none, x, status, &
            below)
        if (status /= 0) status = ISLAND_FAILED
        if (status /= 0) return
        call invert(x(space%flux_dof, :), stiffness, negative, status)
        if (status /= 0) return
        ! Negative directions that remain at shielded resonances
        if (below /= negative) then
            status = merge(ISLAND_IDEAL_UNSTABLE, ISLAND_FAILED, below > negative)
            if (status == ISLAND_IDEAL_UNSTABLE) call find_interchanges()
            return
        end if
        deallocate (islands); allocate (islands(size(list)))
        do k = 1, size(islands)
            h = list(k)%harmonic
            islands(k)%m = m(h); islands(k)%n = n(h); islands(k)%rho = list(k)%rho
            islands(k)%stiffness = real(stiffness(k, k), dp)
            if (present(drives)) then
                call balance(equilibrium, space, mu, matmul(x, stiffness(:, k)), islands(k), &
                    status, bootstrap, conduction, drives(k))
            else
                call balance(equilibrium, space, mu, matmul(x, stiffness(:, k)), islands(k), &
                    status, bootstrap, conduction)
            end if
            if (status /= 0) return
        end do
    contains
        subroutine find_interchanges()
            ! Resonances with their D_I instead of widths
            type(mercier_t) :: here
            integer :: i, info
            deallocate (islands); allocate (islands(size(list)))
            do i = 1, size(islands)
                islands(i)%m = m(list(i)%harmonic); islands(i)%n = n(list(i)%harmonic)
                islands(i)%rho = list(i)%rho
                call flux_mercier(equilibrium, list(i)%rho, nfp, angles(1), angles(2), mu, here, &
                    info)
                if (info == 0 .and. here%d_shear > 0) &
                    islands(i)%interchange = -here%total/(4*here%d_shear)
            end do
        end subroutine find_interchanges
    end subroutine saturated_islands

    pure real(dp) function island_drive_at(self, width, bound) result(share)
        !! Share of an island of full width in rho, linear in its logarithm: at rest for bound 0,
        !! the lowest and the highest over its motions with their errors for -1 and 1. Diffusion
        !! fills narrower islands, where the share falls as width^2, and orbits and separatrix
        !! layer are corrections of order 1/width in wider ones.
        class(island_drive_t), intent(in) :: self
        real(dp), intent(in) :: width
        integer, intent(in) :: bound
        real(dp) :: place, s(size(self%width))
        integer :: k, n
        n = size(self%width)
        select case (bound)
        case (0); s = self%share(1, :)
        case (-1); s = minval(self%share - self%error, 1)
        case default; s = maxval(self%share + self%error, 1)
        end select
        associate (w => self%width)
            if (width <= w(1)) then
                share = s(1)*(width/w(1))**2
            else if (width >= w(n)) then
                share = 1 + (s(n) - 1)*w(n)/width
            else
                k = count(w <= width)
                place = log(width/w(k))/log(w(k + 1)/w(k))
                share = s(k) + place*(s(k + 1) - s(k))
            end if
        end associate
    end function island_drive_at

    real(dp) function bending(equilibrium, m, rho, distance)
        ! Smallest (k.B)^2/density at a distance in rho from the resonances rho
        class(flux_equilibrium_t), intent(in) :: equilibrium
        integer, intent(in) :: m(:)
        real(dp), intent(in) :: rho(:), distance
        type(flux_point_t) :: e
        real(dp) :: jac, b(3), g(3, 3), q(3), t(12, 12)
        integer :: k
        bending = huge(bending)
        do k = 1, size(m)
            call equilibrium%evaluate(rho(k), 0.0_dp, 0.0_dp, e)
            call flux_jets_array(e%xu, e%xuu, e%psi1, e%psi2, e%iota, e%iota1, e%pp, e%lam, jac, &
                b, g, q, t)
            bending = min(bending, (m(k)*e%iota1*distance*e%psi1/jac)**2/e%density)
        end do
    end function bending

    subroutine balance(equilibrium, space, mu, x, island, status, bootstrap, conduction, drive)
        ! Widths at which the drive of the island vanishes. x: displacement for unit flux at the
        ! island and none at the other resonances
        class(flux_equilibrium_t), intent(in) :: equilibrium
        type(flux_space_t), intent(in) :: space
        real(dp), intent(in) :: mu
        complex(dp), intent(in) :: x(:)
        type(saturated_island_t), intent(inout) :: island
        integer, intent(out) :: status
        real(dp), intent(in), optional :: bootstrap(0:), conduction
        type(island_drive_t), intent(in), optional :: drive
        integer, parameter :: samples = 48, fine = 4000
        type(mercier_t) :: here, below, above
        real(dp) :: near, far, half(0:samples), outside(0:samples), step, scale, gradient, small
        real(dp) :: lost, share, flattened, width, value, last, seed, widest, crossing
        integer :: k, i, cell, bound(3)
        status = ISLAND_OK
        ! The shell lies between edges(cell - 1) and edges(cell)
        cell = count(space%edges < island%rho)
        associate (edges => space%edges)
            near = max(island%rho - edges(cell - 1), edges(cell) - island%rho)*(1 + 1e-6_dp)
            far = min(island%rho - edges(0), edges(ubound(edges, 1)) - island%rho)
            do k = 1, size(space%resonance)
                if (abs(space%resonance(k)%rho - island%rho) <= near) cycle
                far = min(far, abs(space%resonance(k)%rho - island%rho) - near)
            end do
        end associate
        if (far <= near) then
            island%overlapping = .true.
            return
        end if
        step = 1e-2_dp*min(island%rho, 1 - island%rho)
        call surface(island%rho, here); if (status /= 0) return
        call surface(island%rho - step, below); if (status /= 0) return
        call surface(island%rho + step, above); if (status /= 0) return
        ! Current over flux to the jump of the logarithmic derivative of the flux
        scale = island%m**2*here%compression*abs(slope())/(4*pi**2)
        gradient = shear((above%parallel - below%parallel)/(2*step))
        ! The flux grows as distance^small in the pressure gradient, whose part of the current goes
        ! into curvature
        small = 0.5_dp - sqrt(max(here%total/(4*here%d_shear), 0.0_dp))
        island%curvature = here%resistive/(1 - small - here%h)
        if (present(bootstrap)) island%bootstrap = shear(flux_table(bootstrap, island%rho))
        if (present(conduction)) island%critical = critical_width(conduction)
        do k = 0, samples
            half(k) = near*(max(strip_share*far, near)/near)**(k/real(samples, dp))
            outside(k) = scale*current(half(k), status)*(near/half(k))**small - 2*small/half(k)
            if (status /= 0) return
        end do
        ! A larger share widens the island only where the bootstrap current drives it
        bound = [0, -1, 1]*merge(1, -1, island%bootstrap >= 0)
        do i = 1, size(gradient_loss)
            widest = 0; seed = 0; last = 0; island%overlapping = .false.
            do k = 1, fine
                width = 2*far*k/fine
                flattened = 1/sqrt(1 + (filling*island%critical/width)**4)
                share = flattened
                if (present(drive)) then
                    if (size(drive%width) > 0) share = drive%at(width, bound(i))
                end if
                lost = lost_current*(island%curvature*flattened + island%bootstrap*share)
                value = interpolated(strip_share*width/2) - gradient_loss(i)*gradient**2*width &
                    + lost/(width*max(1 + lost/4, 0.1_dp))
                if (k > 1 .and. (last > 0 .neqv. value > 0)) then
                    crossing = width - 2*far/fine*value/(value - last)
                    if (value > 0) seed = crossing
                    if (value <= 0) widest = crossing
                end if
                last = value
            end do
            island%overlapping = last > 0
            if (island%overlapping) widest = 2*far
            if (i > 1) then
                island%range(i - 1) = widest
                cycle
            end if
            island%width = widest
            if (widest > 0) island%seed = merge(seed, 0.0_dp, seed < widest)
        end do
        island%overlapping = island%width >= 2*far
        island%narrow = island%width > 0 .and. strip_share*island%width < 2*near
    contains
        subroutine surface(rho, average)
            real(dp), intent(in) :: rho
            type(mercier_t), intent(out) :: average
            call flux_mercier(equilibrium, rho, space%nfp, space%ntheta, space%nzeta, mu, average, &
                status)
            if (status /= 0 .or. .not. average%d_shear > 0) status = ISLAND_FAILED
        end subroutine surface

        real(dp) function slope()
            ! Toroidal flux over 2 pi per rho
            type(flux_point_t) :: e
            call equilibrium%evaluate(island%rho, 0.0_dp, 0.0_dp, e)
            slope = e%psi1
        end function slope

        real(dp) function shear(parallel)
            ! Loss of the shear with the current parallel = mu0 <j.B>/<B^2>, over the shear
            real(dp), intent(in) :: parallel
            shear = -orientation(equilibrium, island%rho)*sign(1.0_dp, slope()) &
                *parallel*here%compression/(4*pi**2*here%shear)
        end function shear

        real(dp) function critical_width(ratio)
            ! Conduction along the field over the island balances that across the surfaces
            real(dp), intent(in) :: ratio
            type(flux_point_t) :: e
            real(dp) :: jac, b(3), g(3, 3), q(3), t(12, 12), normal(3), across, along
            integer :: i, j
            across = 0; along = 0
            do j = 1, space%nzeta
                do i = 1, space%ntheta
                    call equilibrium%evaluate(island%rho, 2*pi*(i - 1)/space%ntheta, &
                        2*pi*(j - 1)/(space%nfp*space%nzeta), e)
                    call flux_jets_array(e%xu, e%xuu, e%psi1, e%psi2, e%iota, e%iota1, e%pp, &
                        e%lam, jac, b, g, q, t)
                    normal = [e%xu(2, 2)*e%xu(3, 3) - e%xu(3, 2)*e%xu(2, 3), &
                        e%xu(3, 2)*e%xu(1, 3) - e%xu(1, 2)*e%xu(3, 3), &
                        e%xu(1, 2)*e%xu(2, 3) - e%xu(2, 2)*e%xu(1, 3)]
                    across = across + sum(normal**2)/abs(jac)
                    along = along + 1/(abs(jac)*sum(b**2))
                end do
            end do
            critical_width = sqrt(8*sqrt(ratio*across/along)/(abs(island%m*here%shear)*e%psi1**2))
        end function critical_width

        real(dp) function current(half, status)
            ! Resonant helical current between rho -+ half over the flux, positive if it drives the
            ! growth of the island
            real(dp), intent(in) :: half
            integer, intent(out) :: status
            complex(dp) :: inner(2), outer(2)
            current = 0
            inner = tangential_field(equilibrium, space, x, island, island%rho - half, status)
            if (status /= 0) return
            outer = tangential_field(equilibrium, space, x, island, island%rho + half, status)
            current = aimag(outer(1) - inner(1) - half*(outer(2) + inner(2)))/island%m &
                *orientation(equilibrium, island%rho)
        end function current

        real(dp) function interpolated(at)
            real(dp), intent(in) :: at
            real(dp) :: place
            integer :: j
            place = 0
            if (at > near .and. half(samples) > near) &
                place = samples*log(at/near)/log(half(samples)/near)
            j = min(int(place), samples - 1)
            interpolated = outside(j) + (place - j)*(outside(j + 1) - outside(j))
        end function interpolated
    end subroutine balance

    function tangential_field(equilibrium, space, x, island, rho, status) result(field)
        !! Harmonic (m, n) in straight angles of the perturbed B along theta at fixed position,
        !! the average of B1.x_theta exp(-i(m (theta + lambda) + n zeta)), and its derivative in rho
        !! without the helical current
        class(flux_equilibrium_t), intent(in) :: equilibrium
        type(flux_space_t), intent(in) :: space
        complex(dp), intent(in) :: x(:)
        type(saturated_island_t), intent(in) :: island
        real(dp), intent(in) :: rho
        integer, intent(out) :: status
        real(dp), parameter :: twopi = 2*acos(-1.0_dp)
        complex(dp) :: field(2), phase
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
                phase = exp(cmplx(0, -(island%m*(theta + e%lam0(1)) + island%n*zeta), dp))
                field = field + phase*[sum(change*e%xu(:, 2)), cmplx(0, island%m, dp) &
                    *sum(change*((1 + e%lam(1))*e%xu(:, 1) - e%lam0(2)*e%xu(:, 2)))]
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
