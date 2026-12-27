module milca_error_field
    !! Static response of a stable ideal plasma to external fields that break the symmetry of
    !! its field periods (docs/stability-flux-coordinates.md, "Static response"). The change
    !! of the edge is linear in the fields, so its columns are also its derivatives. mode_edge
    !! gives the same data for an eigenmode.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortfem_toroidal_nystrom, only: toroidal_nystrom_periodic_derivative
    use milca_flux_chart, only: flux_point_t, flux_equilibrium_t
    use milca_ideal_flux, only: flux_space_t, flux_space_init
    use milca_ideal_families, only: family_response
    use milca_relaxed_layer, only: relaxed_mesh, find_resonances, resonance_t
    use milca_resonance_range, only: resonance_range, RANGE_OK, RANGE_BAD_INPUT, RANGE_UNSTABLE
    use milca_ideal_flux_gradient, only: flux_gradient_t, flux_form_points, &
        flux_form_gradient, flux_point_scaled
    use milca_vacuum_gradient, only: edge_energy_gradient
    use milca_spline_fourier_edge, only: sf_edge_t
    use milca_vacuum_family, only: vacuum_matrix
    implicit none
    private
    public :: error_field_response, error_field_range, error_field_gradient, mode_edge

    real(dp), parameter :: twopi = 2*acos(-1.0_dp)
    ! Inertia that makes displacements along B unique, relative to the bending energy
    real(dp), parameter :: inertia = 1e-8_dp
    ! Radius of the rigid core that unknowns aligned with the field need
    real(dp), parameter :: core = 1e-3_dp

    !> Vacuum around a mode family with the harmonics m, n: its energy, the field on the edge per
    !> unit of the edge values, the forces of the external fields and their fields at rest.
    type :: outside_t
        logical :: aligned = .false. !! unknowns of flux_space_t
        integer, allocatable :: m(:), n(:)
        complex(dp), allocatable :: energy(:, :), unit(:, :, :), drive(:, :), field(:, :, :)
    end type outside_t
contains
    subroutine error_field_response(equilibrium, nfp, mmax, nmax, cells, grid, mu, applied, &
            change, asymmetry, status)
        !! applied(3, grid(1)*grid(2)*nfp, :): the external fields on the edge at theta =
        !! 2 pi i/grid(1), zeta = 2 pi j/(nfp grid(2)) around the torus, i running first.
        !! change(k): how field k moves the edge at these points, and the change of the field
        !! there on its outside, including the external one. The edge must have no current
        !! sheet. mmax, nmax: harmonics of the response in theta and in field periods. mu: 1
        !! or mu0, the unit of the pressure. asymmetry: that of the vacuum matrix, an error
        !! estimate. status /= 0 also without broken symmetry (nfp = 1).
        class(flux_equilibrium_t), intent(in) :: equilibrium
        integer, intent(in) :: nfp, mmax, nmax, cells, grid(2)
        real(dp), intent(in) :: mu, applied(:, :, :)
        type(sf_edge_t), allocatable, intent(out) :: change(:)
        real(dp), intent(out) :: asymmetry
        integer, intent(out) :: status
        type(flux_space_t) :: space
        complex(dp), allocatable :: outer(:, :, :), x(:, :)
        real(dp), allocatable :: moved(:, :), field(:, :, :)
        real(dp) :: skew
        integer :: family, columns, points
        columns = size(applied, 3); points = product(grid)
        asymmetry = 0; status = 1
        if (nfp < 2 .or. size(applied, 2) /= points*nfp) return
        allocate (moved(points*nfp, columns), source=0.0_dp)
        allocate (field(3, points*nfp, columns), source=0.0_dp)
        do family = 1, nfp/2
            call respond(equilibrium, nfp, family, mmax, nmax, cells, grid, mu, applied, space, x, &
                outer, skew, status)
            if (status /= 0) return
            asymmetry = max(asymmetry, skew)
            call add_family(nfp, family, space%m, space%n, grid, &
                x(space%radial_dof(space%nr, :), :), outer, moved, field)
        end do
        call edge_change(equilibrium, nfp, grid, moved, field, change)
    end subroutine error_field_response

    subroutine error_field_range(equilibrium, nfp, mmax, nmax, cells, grid, mu, width, lag, &
            applied, sensors, shielded, open, centre, radius, asymmetry, status)
        !! Range of the signals of sensors for every layer at the resonances inside the plasma
        !! (docs/resonance-range.md, equilibria of any shape). equilibrium: in Boozer angles, in
        !! which the resonant part of the displacement is one harmonic, which any other table of
        !! harmonics cuts. mmax: about 6 above the m of the last resonance.
        !! applied(3, :, a), sensors(3, :, s):
        !! external fields and fields of the sensors as in error_field_gradient. shielded(a),
        !! open(a): change of the edge as in error_field_response without a reconnected flux and
        !! with relaxed shells of the given width in rho at all resonances. The signal of s under
        !! the field a is that of the shielded state plus centre(s, a) within radius(s, a).
        !! lag: resonance_range, other than 0 only if the resonant harmonics of a family have one
        !! sign of m. status: RANGE_BAD_INPUT, or RANGE_UNSTABLE for a
        !! plasma that is ideally or tearing unstable.
        class(flux_equilibrium_t), intent(in) :: equilibrium
        integer, intent(in) :: nfp, mmax, nmax, cells, grid(2)
        real(dp), intent(in) :: mu, width, lag, applied(:, :, :), sensors(:, :, :)
        type(sf_edge_t), allocatable, intent(out) :: shielded(:), open(:)
        real(dp), intent(out) :: centre(:, :), radius(:, :), asymmetry
        integer, intent(out) :: status
        type(outside_t) :: outside
        type(resonance_t), allocatable :: list(:)
        complex(dp), allocatable :: edge(:, :), flux(:, :), outer(:, :, :), tearing(:, :), &
            source(:, :), unit_edge(:, :), middle(:)
        real(dp), allocatable :: all_fields(:, :, :), moved(:, :, :), field(:, :, :, :), &
            edges(:), reach(:)
        real(dp) :: skew, share
        integer :: family, a, k, points, last
        points = product(grid)*nfp; last = size(applied, 3)
        asymmetry = 0; centre = 0; radius = 0; status = RANGE_BAD_INPUT
        if (nfp < 2 .or. size(applied, 2) /= points .or. size(sensors, 2) /= points) return
        if (any(shape(centre) /= [size(sensors, 3), last])) return
        if (any(shape(radius) /= shape(centre))) return
        if (.not. (width > 0 .and. width < 1) .or. cells < 1) return
        if (.not. boozer_angles(equilibrium, nfp, grid)) return
        allocate (all_fields(3, points, last + size(sensors, 3)))
        all_fields(:, :, :last) = applied; all_fields(:, :, last + 1:) = sensors
        allocate (moved(points, last, 2), field(3, points, last, 2), source=0.0_dp)
        allocate (middle(size(sensors, 3)), reach(size(sensors, 3)))
        do family = 1, nfp/2
            call surround(equilibrium, nfp, family, mmax, nmax, grid, mu, all_fields, outside, &
                skew, status, aligned=.true.)
            if (status /= 0) return
            asymmetry = max(asymmetry, skew)
            call find_resonances(equilibrium, outside%m, outside%n, 1e-3_dp*width, list, status)
            if (status /= 0) return
            status = RANGE_BAD_INPUT
            if (abs(lag) > 0 .and. any(outside%m(list%harmonic) > 0) &
                .and. any(outside%m(list%harmonic) < 0)) return
            call respond_open(status)
            if (status /= 0) return
            call add_family(nfp, family, outside%m, outside%n, grid, edge(:, :last), &
                outer(:, :, :last), moved(:, :, 2), field(:, :, :, 2))
            if (size(list) > 0) then
                ! Forces that hold the fluxes at zero: tearing psi = source
                call invert(tearing, status)
                if (status /= 0) return
                source = matmul(tearing, flux)
                edge = edge - matmul(unit_edge, source)
                do k = 1, size(outer, 2)
                    outer(:, k, :) = outside%field(:, k, :) + matmul(outside%unit(:, k, :), edge)
                end do
                ! The energies on all periods, twice if the family is not its own conjugate
                share = mu*nfp*merge(1, 2, 2*family == nfp)
                do a = 1, last
                    call resonance_range(tearing, source(:, a), source(:, last + 1:), lag, middle, &
                        reach, status)
                    if (status /= RANGE_OK) return
                    centre(:, a) = centre(:, a) + share*real(middle, dp)
                    radius(:, a) = radius(:, a) + share*reach
                end do
            end if
            call add_family(nfp, family, outside%m, outside%n, grid, edge(:, :last), &
                outer(:, :, :last), moved(:, :, 1), field(:, :, :, 1))
        end do
        call edge_change(equilibrium, nfp, grid, moved(:, :, 1), field(:, :, :, 1), shielded, &
            .true.)
        call edge_change(equilibrium, nfp, grid, moved(:, :, 2), field(:, :, :, 2), open, .true.)
    contains
        subroutine respond_open(status)
            ! Edge, field and fluxes with open resonances, tearing: the fluxes and unit_edge: the
            ! edge under unit forces on the fluxes
            integer, intent(out) :: status
            type(flux_space_t) :: space
            complex(dp), allocatable :: x(:, :)
            integer :: below, forced
            call relaxed_mesh(list%rho, width, cells, edges)
            edges(1) = min(core, edges(2)/2)
            call respond_inside(equilibrium, nfp, mmax, nmax, edges, mu, outside, space, x, outer, &
                status, list, below)
            if (status /= 0) return
            status = merge(RANGE_OK, RANGE_UNSTABLE, below == 0)
            forced = size(all_fields, 3)
            edge = x(space%radial_dof(space%nr, :), :forced)
            unit_edge = x(space%radial_dof(space%nr, :), forced + 1:)
            flux = x(space%flux_dof, :forced); tearing = x(space%flux_dof, forced + 1:)
        end subroutine respond_open
    end subroutine error_field_range

    logical function boozer_angles(equilibrium, nfp, grid)
        ! Whether B_theta and B_zeta are constant on the edge and field lines straight, to 1 %
        class(flux_equilibrium_t), intent(in) :: equilibrium
        integer, intent(in) :: nfp, grid(2)
        type(flux_point_t) :: e
        real(dp) :: low(2), high(2), covariant(2), b(3), bent
        integer :: i, j
        low = huge(low); high = -huge(high); bent = 0
        do j = 1, grid(2)
            do i = 1, grid(1)
                call equilibrium%evaluate(1.0_dp, twopi*(i - 1)/grid(1), &
                    twopi*(j - 1)/(nfp*grid(2)), e)
                b = e%psi1*((e%iota - e%lam(2))*e%xu(:, 2) + (1 + e%lam(1))*e%xu(:, 3)) &
                    /dot_product(e%xu(:, 1), cross(e%xu(:, 2), e%xu(:, 3)))
                covariant = matmul(b, e%xu(:, 2:3))
                low = min(low, covariant); high = max(high, covariant)
                bent = max(bent, maxval(abs(e%lam(1:2))))
            end do
        end do
        boozer_angles = all(high - low < 1e-2_dp*maxval(abs(high))) .and. bent < 1e-2_dp
    end function boozer_angles

    subroutine invert(matrix, status)
        ! Inverse of a Hermitian positive definite matrix
        complex(dp), allocatable, intent(inout) :: matrix(:, :)
        integer, intent(out) :: status
        complex(dp) :: a(size(matrix, 1), size(matrix, 1))
        integer :: k, n, info
        n = size(matrix, 1)
        a = (matrix + conjg(transpose(matrix)))/2
        matrix = 0
        do k = 1, n
            matrix(k, k) = 1
        end do
        call zposv('U', n, n, a, n, matrix, n, info)
        matrix = (matrix + conjg(transpose(matrix)))/2
        status = merge(RANGE_OK, RANGE_UNSTABLE, info == 0)
    end subroutine invert

    subroutine error_field_gradient(equilibrium, nfp, mmax, nmax, cells, grid, mu, applied, &
            sensors, gradient, asymmetry, status)
        !! Derivatives of the signals of sensors outside the plasma in the equilibrium. applied(3, :):
        !! one external field, sensors(3, :, s): the field of a unit current in sensor s, both on
        !! the edge as in error_field_response, of coils at rest in space, without mu0. The signal
        !! of s is the flux of the response of the plasma to applied through the sensor, for a probe
        !! the component of the field along the dipole whose field sensors holds. A change of the
        !! equilibrium changes it by flux_eigenvalue_jvp(gradient(s), change). The other
        !! arguments are those of error_field_response.
        class(flux_equilibrium_t), intent(in) :: equilibrium
        integer, intent(in) :: nfp, mmax, nmax, cells, grid(2)
        real(dp), intent(in) :: mu, applied(:, :), sensors(:, :, :)
        type(flux_gradient_t), allocatable, intent(out) :: gradient(:)
        real(dp), intent(out) :: asymmetry
        integer, intent(out) :: status
        type(flux_space_t) :: space
        type(flux_gradient_t) :: part
        type(flux_point_t) :: e
        complex(dp), allocatable :: outer(:, :, :), x(:, :), edge(:, :), wave(:)
        real(dp), allocatable :: all_fields(:, :, :)
        real(dp) :: skew, energy, jac, weight
        integer :: family, s, i, j, k, points, last, volume
        points = product(grid); last = size(sensors, 3) + 1
        asymmetry = 0; status = 1
        if (nfp < 2 .or. size(applied, 2) /= points*nfp .or. size(sensors, 2) /= points*nfp) return
        allocate (all_fields(3, points*nfp, last), gradient(last - 1))
        all_fields(:, :, :last - 1) = sensors; all_fields(:, :, last) = applied
        do family = 1, nfp/2
            call respond(equilibrium, nfp, family, mmax, nmax, cells, grid, mu, all_fields, space, &
                x, outer, skew, status)
            if (status /= 0) return
            asymmetry = max(asymmetry, skew)
            edge = x(space%radial_dof(space%nr, :), :)
            volume = flux_form_points(space)
            ! The signal is minus the energy that sensor and applied field share: the product of
            ! the real fields around the torus is that of the amplitudes on all periods, counted
            ! twice if the family is not its own conjugate.
            weight = -mu*nfp*merge(1, 2, 2*family == nfp)
            do s = 1, last - 1
                allocate (part%at(3, volume + points), part%point(volume + points))
                call flux_form_gradient(space, equilibrium, 0.0_dp, mu, -inertia, x(:, s), &
                    x(:, last), part%at(:, :volume), part%point(:volume), energy, status)
                if (status /= 0) return
                !$omp parallel do default(shared) private(i, j, k, e, jac, wave, energy)
                do j = 1, grid(2)
                    do i = 1, grid(1)
                        k = i + grid(1)*(j - 1)
                        associate (at => part%at(:, volume + k))
                            at = [1.0_dp, twopi*(i - 1)/grid(1), twopi*(j - 1)/(nfp*grid(2))]
                            call equilibrium%evaluate(at(1), at(2), at(3), e)
                            jac = dot_product(e%xu(:, 1), cross(e%xu(:, 2), e%xu(:, 3)))
                            wave = exp(cmplx(0, space%m*at(2) + space%n*at(3), dp))/jac
                        end associate
                        energy = 0
                        call edge_energy_gradient(e, twopi**2/(points*nfp)/mu, outer(:, k, s), &
                            outer(:, k, last), [sum(wave*edge(:, s)), (0.0_dp, 0.0_dp), &
                            (0.0_dp, 0.0_dp)], [sum(wave*edge(:, last)), (0.0_dp, 0.0_dp), &
                            (0.0_dp, 0.0_dp)], energy, part%point(volume + k))
                    end do
                end do
                !$omp end parallel do
                call append_scaled(gradient(s), part, weight)
                deallocate (part%at, part%point)
            end do
        end do
    end subroutine error_field_gradient

    subroutine respond(equilibrium, nfp, family, mmax, nmax, cells, grid, mu, applied, space, x, &
            outer, asymmetry, status)
        ! Displacements x(:, k) of a family under the external fields applied(:, :, k) and the
        ! perturbed fields outer(:, :, k) at rest on one period of the edge.
        class(flux_equilibrium_t), intent(in) :: equilibrium
        integer, intent(in) :: nfp, family, mmax, nmax, cells, grid(2)
        real(dp), intent(in) :: mu, applied(:, :, :)
        type(flux_space_t), intent(out) :: space
        complex(dp), allocatable, intent(out) :: x(:, :), outer(:, :, :)
        real(dp), intent(out) :: asymmetry
        integer, intent(out) :: status
        type(outside_t) :: outside
        integer :: k
        call surround(equilibrium, nfp, family, mmax, nmax, grid, mu, applied, outside, asymmetry, &
            status)
        if (status /= 0) return
        call respond_inside(equilibrium, nfp, mmax, nmax, [(k/real(cells, dp), k=0, cells)], mu, &
            outside, space, x, outer, status)
    end subroutine respond

    subroutine surround(equilibrium, nfp, family, mmax, nmax, grid, mu, applied, outside, &
            asymmetry, status, aligned)
        class(flux_equilibrium_t), intent(in) :: equilibrium
        integer, intent(in) :: nfp, family, mmax, nmax, grid(2)
        real(dp), intent(in) :: mu, applied(:, :, :)
        type(outside_t), intent(out) :: outside
        real(dp), intent(out) :: asymmetry
        integer, intent(out) :: status
        logical, intent(in), optional :: aligned
        integer :: first, i, j
        outside%aligned = present(aligned)
        if (present(aligned)) outside%aligned = aligned
        ! A family that is its own conjugate needs both signs of every n
        first = merge(-nmax - 1, -nmax, 2*family == nfp)
        outside%m = [((i, i=-mmax, mmax), j=first, nmax)]
        outside%n = [((nfp*j + family, i=-mmax, mmax), j=first, nmax)]
        call vacuum_matrix(equilibrium, nfp, outside%m, outside%n, grid(1), grid(2), mu, &
            outside%aligned, outside%energy, asymmetry, status, edge_field=outside%unit, &
            applied=applied, drive=outside%drive, applied_field=outside%field)
    end subroutine surround

    subroutine respond_inside(equilibrium, nfp, mmax, nmax, edges, mu, outside, space, x, outer, &
            status, resonance, below)
        ! resonance: with relaxed shells there (flux_space_init). below: family_response
        class(flux_equilibrium_t), intent(in) :: equilibrium
        integer, intent(in) :: nfp, mmax, nmax
        real(dp), intent(in) :: edges(:), mu
        type(outside_t), intent(in) :: outside
        type(flux_space_t), intent(out) :: space
        complex(dp), allocatable, intent(out) :: x(:, :), outer(:, :, :)
        integer, intent(out) :: status
        type(resonance_t), intent(in), optional :: resonance(:)
        integer, intent(out), optional :: below
        complex(dp), allocatable :: edge(:, :)
        integer :: k
        call flux_space_init(space, edges, 3, outside%m, outside%n, nfp, 4*mmax + 4, 4*nmax + 12, &
            status, outside%aligned, vacuum=outside%energy, resonance=resonance)
        if (status /= 0) return
        call family_response(space, equilibrium, 0.0_dp, mu, inertia, outside%drive, x, status, &
            below)
        if (status /= 0) return
        edge = x(space%radial_dof(space%nr, :), :size(outside%drive, 2))
        outer = outside%field
        do k = 1, size(outer, 2)
            outer(:, k, :) = outer(:, k, :) + matmul(outside%unit(:, k, :), edge)
        end do
    end subroutine respond_inside

    subroutine append_scaled(total, part, factor)
        type(flux_gradient_t), intent(inout) :: total
        type(flux_gradient_t), intent(in) :: part
        real(dp), intent(in) :: factor
        type(flux_point_t), allocatable :: points(:)
        integer :: k, old
        old = 0
        if (allocated(total%point)) old = size(total%point)
        allocate (points(old + size(part%point)))
        if (old > 0) points(:old) = total%point
        do k = 1, size(part%point)
            points(old + k) = flux_point_scaled(part%point(k), factor)
        end do
        call move_alloc(points, total%point)
        if (old > 0) then
            total%at = reshape([total%at, part%at], [3, size(total%point)])
        else
            total%at = part%at
        end if
    end subroutine append_scaled

    subroutine mode_edge(equilibrium, nfp, m, n, amplitude, grid, mu, change, asymmetry, status)
        !! Edge of a mode of a plasma in vacuum without a wall. amplitude: its radial unknown
        !! at the edge, x(space%radial_dof(space%nr, :)) of a family_mode_t with the harmonics
        !! m, n of the space. change(1): displacement and field as in error_field_response,
        !! change(2) a quarter of a cycle later, for a mode exp(-i omega t). A mode of
        !! amplitude a and phase p is a (cos(p) change(1) + sin(p) change(2)).
        class(flux_equilibrium_t), intent(in) :: equilibrium
        integer, intent(in) :: nfp, m(:), n(:), grid(2)
        complex(dp), intent(in) :: amplitude(:)
        real(dp), intent(in) :: mu
        type(sf_edge_t), allocatable, intent(out) :: change(:)
        real(dp), intent(out) :: asymmetry
        integer, intent(out) :: status
        complex(dp), allocatable :: vacuum(:, :), unit(:, :, :), outer(:, :, :)
        complex(dp) :: edge(size(amplitude), 2)
        real(dp) :: moved(product(grid)*nfp, 2), field(3, product(grid)*nfp, 2)
        integer :: k
        status = 1; asymmetry = 0
        if (size(amplitude) /= size(m) .or. size(n) /= size(m)) return
        call vacuum_matrix(equilibrium, nfp, m, n, grid(1), grid(2), mu, .false., vacuum, &
            asymmetry, status, edge_field=unit)
        if (status /= 0) return
        edge(:, 1) = amplitude; edge(:, 2) = cmplx(0, -1, dp)*amplitude
        allocate (outer(3, product(grid), 2))
        do k = 1, product(grid)
            outer(:, k, :) = matmul(unit(:, k, :), edge)
        end do
        moved = 0; field = 0
        call add_family(nfp, modulo(n(1), nfp), m, n, grid, edge, outer, moved, field)
        call edge_change(equilibrium, nfp, grid, moved, field, change)
    end subroutine mode_edge

    subroutine add_family(nfp, family, m, n, grid, edge, outer, moved, field)
        ! Real displacement (times the area vector) and field around the torus of a family with
        ! the unknowns edge(:, k) at the edge and the field outer(:, :, k) on one period.
        integer, intent(in) :: nfp, family, m(:), n(:), grid(2)
        complex(dp), intent(in) :: edge(:, :), outer(:, :, :)
        real(dp), intent(inout) :: moved(:, :), field(:, :, :)
        complex(dp) :: wave(size(m)), b(3, size(edge, 2))
        real(dp) :: turn
        integer :: i, j, k, at, period, twice
        ! The family and its conjugate, which is the family itself in two cases
        twice = merge(1, 2, modulo(2*family, nfp) == 0)
        do period = 0, nfp - 1
            turn = twopi*period/nfp
            do j = 1, grid(2)
                do i = 1, grid(1)
                    k = i + grid(1)*(j - 1); at = k + product(grid)*period
                    wave = exp(cmplx(0, twopi*(m*(i - 1)/real(grid(1), dp) &
                        + n*(period/real(nfp, dp) + (j - 1)/real(nfp*grid(2), dp))), dp))
                    b = outer(:, k, :)*exp(cmplx(0, family*turn, dp))
                    moved(at, :) = moved(at, :) + twice*real(matmul(wave, edge), dp)
                    field(1, at, :) = field(1, at, :) &
                        + twice*real(cos(turn)*b(1, :) - sin(turn)*b(2, :), dp)
                    field(2, at, :) = field(2, at, :) &
                        + twice*real(cos(turn)*b(2, :) + sin(turn)*b(1, :), dp)
                    field(3, at, :) = field(3, at, :) + twice*real(b(3, :), dp)
                end do
            end do
        end do
    end subroutine add_family

    subroutine edge_change(equilibrium, nfp, grid, moved, field, change, aligned)
        ! The unknown is the displacement times the area vector x_theta x x_zeta, and times B^2 if
        ! it is aligned with the field. The field follows the edge, which adds the displacement
        ! times its normal gradient.
        class(flux_equilibrium_t), intent(in) :: equilibrium
        integer, intent(in) :: nfp, grid(2)
        real(dp), intent(in) :: moved(:, :), field(:, :, :)
        type(sf_edge_t), allocatable, intent(out) :: change(:)
        logical, intent(in), optional :: aligned
        real(dp), dimension(3, size(moved, 1)) :: b, bt, bz, normal, slope
        real(dp) :: dt(grid(1), grid(1)), dz(nfp*grid(2), nfp*grid(2)), dual(3, 2)
        type(flux_point_t) :: e
        real(dp) :: steps(size(moved, 1), size(moved, 2))
        logical :: in_field
        integer :: i, at, c, l, last
        last = nfp*grid(2); steps = moved
        in_field = .false.
        if (present(aligned)) in_field = aligned
        dt = toroidal_nystrom_periodic_derivative(grid(1))
        dz = toroidal_nystrom_periodic_derivative(last)
        do l = 1, last
            do i = 1, grid(1)
                at = i + grid(1)*(l - 1)
                call equilibrium%evaluate(1.0_dp, twopi*(i - 1)/grid(1), twopi*(l - 1)/last, e)
                normal(:, at) = cross(e%xu(:, 2), e%xu(:, 3))
                b(:, at) = e%psi1*((e%iota - e%lam(2))*e%xu(:, 2) + (1 + e%lam(1))*e%xu(:, 3)) &
                    /dot_product(e%xu(:, 1), normal(:, at))
                slope(:, at) = normal(:, at)/sum(normal(:, at)**2)
                if (in_field) steps(at, :) = steps(at, :)/sum(b(:, at)**2)
            end do
        end do
        call derivatives(b, dt, dz, bt, bz)
        do l = 1, last
            do i = 1, grid(1)
                at = i + grid(1)*(l - 1)
                call equilibrium%evaluate(1.0_dp, twopi*(i - 1)/grid(1), twopi*(l - 1)/last, e)
                ! curl B = 0 and div B = 0 give the derivative along the area vector
                ! from those along the edge
                dual(:, 1) = cross(e%xu(:, 3), slope(:, at))
                dual(:, 2) = cross(slope(:, at), e%xu(:, 2))
                b(:, at) = dual(:, 1)*sum(normal(:, at)*bt(:, at)) &
                    + dual(:, 2)*sum(normal(:, at)*bz(:, at)) - normal(:, at) &
                    *(sum(dual(:, 1)*bt(:, at)) + sum(dual(:, 2)*bz(:, at)))
                normal(:, at) = slope(:, at)
                slope(:, at) = b(:, at)*sum(normal(:, at)**2)
            end do
        end do
        allocate (change(size(moved, 2)))
        do c = 1, size(change)
            allocate (change(c)%x_theta, mold=b); allocate (change(c)%x_phi, mold=b)
            change(c)%x = normal*spread(steps(:, c), 1, 3)
            change(c)%b = field(:, :, c) + slope*spread(steps(:, c), 1, 3)
            call derivatives(change(c)%x, dt, dz, change(c)%x_theta, change(c)%x_phi)
        end do
    end subroutine edge_change

    subroutine derivatives(f, dt, dz, ft, fz)
        real(dp), intent(in) :: f(:, :), dt(:, :), dz(:, :)
        real(dp), intent(out) :: ft(:, :), fz(:, :)
        real(dp) :: plane(size(dt, 1), size(dz, 1))
        integer :: c
        do c = 1, 3
            plane = reshape(f(c, :), shape(plane))
            ft(c, :) = reshape(matmul(dt, plane), [size(f, 2)])
            fz(c, :) = reshape(matmul(plane, transpose(dz)), [size(f, 2)])
        end do
    end subroutine derivatives

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function cross
end module milca_error_field
