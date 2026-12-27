module milca_ideal_flux
    ! Fixed-boundary ideal-MHD stiffness and mass on nested flux surfaces
    ! (docs/stability-flux-coordinates.md, P1e.3). Coordinates (rho, theta, zeta), rho the
    ! radial label with the axis at 0 and the wall at 1. Unknowns are the
    ! contravariant densities D^u = sqrt(g) xi^u of one mode family,
    ! D^u = sum_h D^u_h(rho) exp(i(m_h theta + n_h zeta)): D^rho_h in S_p and
    ! D^theta_h, D^zeta_h in the derivative space S_(p-1), the hybrid pair of
    ! milca_ideal_cylinder. Harmonics couple through the angular Fourier
    ! coefficients of the pointwise form, evaluated on a uniform angle grid.
    ! A resistive space adds the covariant vector potential a of the field that
    ! the plasma does not carry along, B1 = curl(xi x B) + curl a, with a_rho_h
    ! in S_(p-1) and a_theta_h, a_zeta_h in S_p (docs/stability-flux-coordinates.md, resistive
    ! modes).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortnum_quadrature, only: gauss_legendre_ab
    use milca_real_identity, only: same_real_value
    use fortfem_bspline_feec, only: evaluate_bspline_basis
    use fortsparse, only: csc_z_t, csc_from_triplet, fortsparse_status_t, &
        FORTSPARSE_OK, status_set, FORTSPARSE_INVALID_MATRIX
    use milca_ideal_flux_leaves, only: flux_jets_array, flux_form_matrix_array, &
        flux_potential_array, flux_coupling_array, flux_hot_form_array
    use milca_ideal_dw, only: dw_intuitive_terms
    use milca_flux_chart, only: flux_point_t, flux_equilibrium_t, flux_hot_t, flux_hot
    use milca_relaxed_layer, only: relaxed_shell, resonance_t
    use fortnum_lapack_syev, only: fortnum_zhegv
    implicit none
    private
    public :: flux_space_t, flux_space_init, flux_assemble, flux_equilibrium_t
    public :: flux_point_t, flux_point, flux_energy_terms, flux_normal_spectrum, density_jets, aligned_jets
    public :: flux_continuum, flux_radial_form

    type :: flux_space_t
        integer :: degree = 0, nh = 0, nr = 0, ndof = 0, ntheta = 0, nzeta = 0
        integer :: nfp = 1
        integer, allocatable :: m(:), n(:)
        real(dp), allocatable :: knots(:), edges(:)
        integer, allocatable :: radial_dof(:, :), theta_dof(:, :), zeta_dof(:, :)
        !> Unknowns (B^2 D^rho, mu, eta), xi = mu B + eta B x grad rho/B^2,
        !> instead of the densities (aligned_jets); needs a rigid core and a
        !> chart with flux-function B_theta, B_zeta (Boozer angles).
        logical :: aligned = .false.
        !> Unknown (k, h, c) of a_rho, a_theta, a_zeta (c = 1, 2, 3), allocated
        !> for a resistive space only.
        integer, allocatable :: potential_dof(:, :, :)
        !> Free edge: energy 2 delta W_V of the vacuum in the edge values of
        !> the radial unknown (milca_vacuum_family), in a resistive space followed
        !> by the harmonics of the flux sqrt(g) (curl a)^rho. Unallocated for a wall.
        complex(dp), allocatable :: vacuum(:, :)
        !> Resistive wall: vacuum - sum_j c_j c_j^H/(gamma + d_j) with the columns
        !> c_j of wall_coupling and d of wall_decay instead of vacuum. A resistive
        !> space has the amplitudes of these wall currents as its last unknowns.
        complex(dp), allocatable :: wall_coupling(:, :)
        real(dp), allocatable :: wall_decay(:)
        !> Resonances in cells that are thin relaxed shells between ideal ones, where the field may
        !> reconnect at conserved helicity (milca_relaxed_layer), and the unknowns of their
        !> reconnected fluxes. Allocated only if present.
        type(resonance_t), allocatable :: resonance(:)
        integer, allocatable :: flux_dof(:)
    end type flux_space_t

contains
    subroutine flux_space_init(space, edges, degree, m, n, nfp, ntheta, nzeta, &
            status, aligned, resistive, viscous, vacuum, wall_coupling, wall_decay, resonance)
        ! D^rho vanishes on the axis and the wall, D^zeta on the axis, D^theta
        ! on the axis unless |m| = 1, as for the cylinder densities. All n must
        ! lie in one mode family, n = n0 mod nfp: the one-period quadrature
        ! aliases couplings between families. With nfp = 2, even n are periodic
        ! and odd n antiperiodic over a field period; a stability statement
        ! needs every family n0 = 0, ..., nfp/2. Two n that differ by a
        ! multiple of nfp*nzeta alias on the angle grid and are rejected.
        ! edges(0) > 0 is a rigid conducting core: D^rho vanishes there and
        ! D^theta, D^zeta are free. The potential follows D for its regularity
        ! on the axis, except that a_zeta of m = 0 is free there, and its
        ! tangential part vanishes on the conducting wall and core. In a viscous
        ! space D^theta, D^zeta are continuous between the cells, elsewhere they
        ! may jump, and vanish on the wall. With vacuum the edge is free: D^rho
        ! and the tangential potential keep their edge values, whose vacuum energy
        ! is this Hermitian matrix, and the edge is free of viscous stress.
        ! The cells with a resonance are relaxed and keep only the values of D^rho on their two
        ! faces and the reconnected fluxes, the last unknowns of the space. Such cells touch
        ! neither each other nor the axis, wall or edge.
        type(flux_space_t), intent(out) :: space
        real(dp), intent(in) :: edges(0:)
        integer, intent(in) :: degree, m(:), n(:), nfp, ntheta, nzeta
        integer, intent(out) :: status
        logical, intent(in), optional :: aligned, resistive, viscous
        complex(dp), intent(in), optional :: vacuum(:, :), wall_coupling(:, :)
        real(dp), intent(in), optional :: wall_decay(:)
        type(resonance_t), intent(in), optional :: resonance(:)
        logical :: relaxed(size(edges) - 1)
        integer :: ne, k, h, at, next
        logical :: potential, sticky, regular, inside
        status = 1
        potential = .false.
        if (present(resistive)) potential = resistive
        sticky = .false.
        if (present(viscous)) sticky = viscous
        if (present(aligned)) space%aligned = aligned
        if (space%aligned .and. .not. edges(0) > 0) return
        if (present(vacuum)) then
            if (any(shape(vacuum) /= merge(2, 1, potential)*size(m) &
                + merge(1, 0, potential .and. any(m == 0 .and. n == 0)))) return
            space%vacuum = vacuum
        end if
        if (present(wall_coupling) .neqv. present(wall_decay)) return
        if (present(wall_coupling)) then
            if (.not. present(vacuum)) return
            if (any(shape(wall_coupling) /= [size(vacuum, 1), size(wall_decay)])) return
            if (.not. all(wall_decay > 0)) return
            space%wall_coupling = wall_coupling; space%wall_decay = wall_decay
        end if
        ne = size(edges) - 1
        if (degree < 1 .or. ne < 1 .or. size(m) < 1) return
        if (size(n) /= size(m) .or. nfp < 1 .or. ntheta < 1 .or. nzeta < 1) return
        if (any(modulo(n - n(1), nfp) /= 0)) return
        ! Distinct n must stay distinct on the nzeta points of one period.
        do k = 1, size(n)
            if (any(n /= n(k) .and. modulo(n - n(k), nfp*nzeta) == 0)) return
        end do
        if (edges(0) < 0) return
        if (.not. same_real_value(edges(ne), 1.0_dp)) return
        if (any(edges(1:) <= edges(:ne-1))) return
        relaxed = .false.
        if (present(resonance)) then
            if (potential .or. sticky) return
            relaxed = [(any(resonance%rho > edges(k - 1) .and. resonance%rho < edges(k)), k=1, ne)]
            if (relaxed(1) .or. relaxed(ne) .or. any(relaxed(2:) .and. relaxed(:ne - 1))) return
            if (any(resonance%harmonic < 1 .or. resonance%harmonic > size(m))) return
            if (any([(any(.not. abs(edges - resonance(k)%rho) > 0), k=1, size(resonance))])) return
            space%resonance = resonance
        end if
        space%degree = degree; space%nh = size(m); space%nfp = nfp
        space%m = m; space%n = n; space%edges = edges
        space%ntheta = ntheta; space%nzeta = nzeta
        allocate(space%knots(2*(degree + 1) + (ne - 1)*degree))
        space%knots(1:degree + 1) = edges(0)
        at = degree + 1
        do k = 1, ne - 1
            space%knots(at + 1:at + degree) = edges(k)
            at = at + degree
        end do
        space%knots(at + 1:at + degree + 1) = 1
        space%nr = size(space%knots) - degree - 1
        allocate(space%radial_dof(space%nr, space%nh), &
            space%theta_dof(space%nr - 1, space%nh), &
            space%zeta_dof(space%nr - 1, space%nh))
        space%radial_dof = 0; space%theta_dof = 0; space%zeta_dof = 0
        if (potential) allocate(space%potential_dof(space%nr, space%nh, 3), source=0)
        ! Radial-major numbering keeps the matrix banded: all harmonics and
        ! components of one radial basis index are adjacent.
        next = 0
        do k = 1, space%nr
            inside = relaxed(min((k - 1)/degree + 1, ne))
            do h = 1, space%nh
                if (inside .and. modulo(k - 1, degree) /= 0) cycle
                if (k >= 2 .and. (k < space%nr .or. present(vacuum))) then
                    next = next + 1; space%radial_dof(k, h) = next
                end if
                if (inside) cycle
                regular = k /= 1 .or. abs(m(h)) == 1 .or. edges(0) > 0
                if (k <= space%nr - merge(2, 1, sticky .and. .not. present(vacuum))) then
                    if (sticky .and. k > 1 .and. modulo(k, degree) == modulo(1, degree)) then
                        ! First coefficient of a cell: the value at its left edge.
                        space%theta_dof(k, h) = space%theta_dof(k - 1, h)
                        space%zeta_dof(k, h) = space%zeta_dof(k - 1, h)
                    else
                        if (regular) then
                            next = next + 1; space%theta_dof(k, h) = next
                        end if
                        if (k >= 2 .or. edges(0) > 0) then
                            next = next + 1; space%zeta_dof(k, h) = next
                        end if
                    end if
                end if
                if (.not. potential) cycle
                if (regular .and. k < space%nr) then
                    next = next + 1; space%potential_dof(k, h, 1) = next
                end if
                if (k == space%nr .and. .not. present(vacuum)) cycle
                if (k >= 2) then
                    next = next + 1; space%potential_dof(k, h, 2) = next
                end if
                if ((k >= 2 .or. (m(h) == 0 .and. .not. edges(0) > 0))) then
                    next = next + 1; space%potential_dof(k, h, 3) = next
                end if
            end do
        end do
        if (potential .and. present(wall_decay)) next = next + size(wall_decay)
        if (present(resonance)) then
            space%flux_dof = [(next + k, k=1, size(resonance))]
            next = next + size(resonance)
        end if
        space%ndof = next
        status = 0
    end subroutine flux_space_init

    subroutine flux_point(equilibrium, rho, theta, zeta, gam, mu, weight_form, &
            weight_mass, jac, status)
        ! Pointwise coefficient matrices in the density-jet order
        ! (D(3), D_rho(3), D_theta(3), D_zeta(3)): T^T C T and rho T0^T T0.
        class(flux_equilibrium_t), intent(in) :: equilibrium
        real(dp), intent(in) :: rho, theta, zeta, gam, mu
        real(dp), intent(out) :: weight_form(12, 12), weight_mass(3, 3), jac
        integer, intent(out) :: status
        type(flux_point_t) :: e
        real(dp) :: b(3), g(3, 3), q(3), t(12, 12), fast(3), coupling(12, 3)
        call equilibrium%evaluate(rho, theta, zeta, e)
        call ideal_weights(e, gam, mu, weight_form, weight_mass, jac, b, g, q, t, fast, coupling, status)
    end subroutine flux_point

    subroutine ideal_weights(e, gam, mu, weight_form, weight_mass, jac, b, g, q, t, fast, coupling, status)
        ! q: gradient of the pressure in the force balance, of which the further species has the
        ! part fast = (dh/ds) grad s. coupling: its work on a field added to curl(xi x B).
        type(flux_point_t), intent(in) :: e
        real(dp), intent(in) :: gam, mu
        real(dp), intent(out) :: weight_form(12, 12), weight_mass(3, 3), jac, b(3), &
            g(3, 3), q(3), t(12, 12), fast(3), coupling(12, 3)
        integer, intent(out) :: status
        real(dp) :: c(12, 12), added(12, 12), normal(3)
        type(flux_hot_t) :: hot
        status = 1
        call flux_jets_array(e%xu, e%xuu, e%psi1, e%psi2, e%iota, e%iota1, &
            e%pp, e%lam, jac, b, g, q, t)
        fast = 0; coupling = 0; added = 0
        if (any(abs(e%hot) > 0)) then
            hot = flux_hot(e, norm2(b), mu)
            normal = [e%xu(2, 2)*e%xu(3, 3) - e%xu(3, 2)*e%xu(2, 3), e%xu(3, 2)*e%xu(1, 3) - e%xu(1, 2)*e%xu(3, 3), &
                e%xu(1, 2)*e%xu(2, 3) - e%xu(2, 2)*e%xu(1, 3)]/jac
            fast = hot%slope*normal
            q = q + fast
            call flux_hot_form_array(b, g, hot%tau, hot%mirror, hot%slope_e*normal, mu, added, coupling)
        end if
        call flux_form_matrix_array(b, g, q, e%p, gam, mu, c)
        c = c + added
        weight_form = matmul(transpose(t), matmul(c, t))
        weight_mass = e%density*matmul(transpose(t(1:3, 1:3)), t(1:3, 1:3))
        if (.not. all(ieee_is_finite(weight_form))) return
        if (.not. all(ieee_is_finite(weight_mass))) return
        if (.not. ieee_is_finite(jac)) return
        if (abs(jac) <= tiny(jac)) return
        status = 0
    end subroutine ideal_weights

    subroutine resistive_point(equilibrium, rho, theta, zeta, gam, mu, eta, nu, &
            drift, parallel, weight_form, weight_mass, weight_damping, weight_velocity, &
            rotation, jac, status)
        ! flux_point for the jets of (D, a), those of a after those of D in the
        ! same order. With b = curl a and the ideal form W the rows are
        ! W(eta, xi) + Q(eta) . b/mu - eta . (j x b) for the momentum balance
        ! and curl a' . (Q(xi) + b)/mu for Ohm's law. The damping holds
        ! a' . a/eta on the surface, with the relative conductivity of the
        ! equilibrium, and weight_velocity, the work on the velocity of the viscosity
        !   nu grad eta : (grad v + (grad v)^T)
        !   + 3 parallel (b.grad eta.b - div eta/3)(b.grad v.b - div v/3), b = B/|B|,
        ! and of the ion drift, drift the ion inertial length times the share of the ions
        ! in the pressure. A flow V = rotation x_zeta makes v = gamma xi + V.grad xi
        ! - xi.grad V and adds the inertia V.grad v + v.grad V to weight_velocity, whose
        ! product with rotation d_zeta xi is left to the caller, which knows the harmonic.
        ! The centrifugal force is left out as in the equilibrium. Transport is written
        ! antisymmetric, so that it does no work also where div(rho V) /= 0
        ! (S3.43)-(S3.46).
        class(flux_equilibrium_t), intent(in) :: equilibrium
        real(dp), intent(in) :: rho, theta, zeta, gam, mu, eta, nu, drift, parallel
        real(dp), intent(out) :: weight_form(24, 24), weight_mass(3, 3), &
            weight_damping(24, 24), weight_velocity(12, 12), rotation, jac
        integer, intent(out) :: status
        type(flux_point_t) :: e
        real(dp) :: b(3), g(3, 3), q(3), t(12, 12), r(3, 9), gup(3, 3), h(12, 3), v(12, 3), &
            across(3, 3), strain(1, 12), velocity(3), advection(3, 12), &
            shear(12, 12), deform(3, 3), fast(3), coupling(12, 3)
        integer :: j
        ! Position of d_i xi_j for that of d_j xi_i in the rows of t.
        integer, parameter :: flip(9) = [4, 7, 10, 5, 8, 11, 6, 9, 12]
        weight_form = 0; weight_damping = 0; weight_velocity = 0; rotation = 0
        call equilibrium%evaluate(rho, theta, zeta, e)
        call ideal_weights(e, gam, mu, weight_form(1:12, 1:12), weight_mass, &
            jac, b, g, q, t, fast, coupling, status)
        if (.not. e%conductivity > 0) status = 1
        if (status /= 0) return
        call flux_potential_array(e%xu, r, gup)
        call flux_coupling_array(b, g, q, mu, h, v)
        weight_form(1:12, 16:24) = matmul(transpose(t), matmul(h + coupling, r))
        weight_form(16:24, 1:12) = matmul(transpose(r), matmul(transpose(v), t))
        weight_form(16:24, 16:24) = matmul(transpose(r), r)/mu
        weight_velocity = nu*matmul(transpose(t(4:12, :)), t(4:12, :) + t(flip, :))
        if (parallel > 0) then
            strain = 0
            do j = 1, 3
                strain(1, :) = strain(1, :) - t(4*j, :)/3 &
                    + b(j)*matmul(b, t(1 + 3*j:3 + 3*j, :))/dot_product(b, b)
            end do
            weight_velocity = weight_velocity + 3*parallel*matmul(transpose(strain), strain)
        end if
        if (drift /= 0) then
            q = q - fast ! drift of the ions of the plasma
            velocity = drift*[b(2)*q(3) - b(3)*q(2), b(3)*q(1) - b(1)*q(3), &
                b(1)*q(2) - b(2)*q(1)]/dot_product(b, b)
            across = t(1:3, 1:3) - spread(b, 2, 3)*spread(matmul(b, t(1:3, 1:3)), 1, 3) &
                /dot_product(b, b)
            call transport(0.5_dp, across, directional(velocity), weight_velocity)
        end if
        weight_damping(1:12, 1:12) = weight_velocity
        weight_damping(13:15, 13:15) = gup*e%conductivity/eta
        if (all(e%rotation == 0)) return
        rotation = e%rotation(0)
        advection = directional(rotation*e%xu(:, 3))
        call transport(e%density, t(1:3, 1:3), advection, weight_damping(1:12, 1:12))
        ! v.grad V = v^u d_u(rotation x_zeta)
        do j = 1, 3
            deform(:, j) = rotation*e%xuu(:, 3, j)/jac
        end do
        deform(:, 1) = deform(:, 1) + e%rotation(1)*e%xu(:, 3)/jac
        weight_velocity(:, 1:3) = weight_velocity(:, 1:3) &
            - e%density*matmul(transpose(advection), t(1:3, 1:3))
        weight_velocity(1:3, 1:3) = weight_velocity(1:3, 1:3) &
            + e%density*matmul(transpose(t(1:3, 1:3)), deform)
        ! The derivatives of rotation in the jets of d_zeta(rotation D) and in those of
        ! -xi.grad V, whose D^zeta is -rotation' D^rho.
        shear = 0
        do j = 4, 6
            shear(j, j + 6) = e%rotation(1)
        end do
        do j = 0, 3
            shear(3 + 3*j, 1 + 3*j) = -e%rotation(1)
        end do
        shear(6, 1) = -e%rotation(2)
        weight_form(1:12, 1:12) = weight_form(1:12, 1:12) + matmul(weight_velocity, shear)
        ! Lie derivative of the one-form a along V
        weight_form(13:15, 22:24) = weight_form(13:15, 22:24) + rotation*gup*e%conductivity/eta
        weight_form(13:15, 15) = weight_form(13:15, 15) &
            + e%rotation(1)*gup(:, 1)*e%conductivity/eta
    contains
        subroutine transport(factor, values, advected, weight)
            ! factor (eta . V.grad xi - V.grad eta . xi), values the rows of xi
            real(dp), intent(in) :: factor, values(3, 3), advected(3, 12)
            real(dp), intent(inout) :: weight(12, 12)
            real(dp) :: product(3, 12)
            product = factor*matmul(transpose(values), advected)
            weight(1:3, :) = weight(1:3, :) + product
            weight(:, 1:3) = weight(:, 1:3) - transpose(product)
        end subroutine transport

        function directional(speed) result(rows)
            ! speed.grad xi from the jets of the densities
            real(dp), intent(in) :: speed(3)
            real(dp) :: rows(3, 12)
            integer :: k
            rows = 0
            do k = 1, 3
                rows = rows + speed(k)*t(1 + 3*k:3 + 3*k, :)
            end do
        end function directional
    end subroutine resistive_point

    subroutine flux_assemble(space, equilibrium, gam, mu, stiffness, mass, status, &
            resistivity, viscosity, damping, drift, parallel_viscosity)
        ! Weights: Gauss in rho, trapezoidal in theta and zeta (one field
        ! period), times |sqrt(g)|. The common factor nfp cancels. Harmonic
        ! pairs couple through the angular Fourier coefficient of T^T C T at
        ! their difference (dm, dn); each basis jet has four nonzero entries.
        ! A resistive space needs damping, the matrix of the terms in gamma, and
        ! the resistivity at relative conductivity 1 in units of mu0 v_A L, the
        ! units of the equilibrium (resistive_point). The viscosities are in units of rho v_A L, the
        ! drift in L. The three
        ! matrices share one sparsity pattern, the stiffness is not Hermitian.
        type(flux_space_t), intent(in) :: space
        class(flux_equilibrium_t), intent(in) :: equilibrium
        real(dp), intent(in) :: gam, mu
        type(csc_z_t), intent(out) :: stiffness, mass
        type(fortsparse_status_t), intent(out) :: status
        real(dp), intent(in), optional :: resistivity, viscosity, drift, parallel_viscosity
        type(csc_z_t), intent(out), optional :: damping
        real(dp), parameter :: twopi = 2*acos(-1.0_dp)
        integer, allocatable :: rows(:), cols(:), pair(:, :)
        complex(dp), allocatable :: kval(:), mval(:), dval(:), wave(:, :)
        real(dp), allocatable :: angle(:, :)
        real(dp) :: wa, nu, inertial, parallel
        integer :: p_, nq, ne, na, nb, nloc, ntrip, nd, e, i, j, at, mr
        integer :: bad, nf, nwall, nflux
        logical :: resistive
        call status_set(status, FORTSPARSE_INVALID_MATRIX, 'invalid flux input')
        if (space%ndof < 1) return
        if (.not. ieee_is_finite(mu) .or. mu <= 0) return
        if (.not. ieee_is_finite(gam) .or. gam < 0) return
        resistive = allocated(space%potential_dof)
        if (resistive .neqv. present(resistivity)) return
        if (resistive .neqv. present(damping)) return
        nu = 0
        if (present(viscosity)) nu = viscosity
        if (.not. ieee_is_finite(nu) .or. nu < 0) return
        inertial = 0; parallel = 0
        if (present(drift)) inertial = drift
        if (present(parallel_viscosity)) parallel = parallel_viscosity
        if (.not. ieee_is_finite(inertial)) return
        if (.not. ieee_is_finite(parallel) .or. parallel < 0) return
        if (resistive) then
            if (.not. ieee_is_finite(resistivity) .or. .not. resistivity > 0) return
        end if
        nf = merge(6, 3, resistive)
        p_ = space%degree; nq = p_ + 3; ne = size(space%edges) - 1
        na = space%ntheta*space%nzeta
        nb = merge(6*p_ + 3, 3*p_ + 1, resistive); nloc = nb*space%nh
        ! Elements, then 2*3*nh couplings and a diagonal entry of each wall current.
        nwall = 0
        if (resistive .and. allocated(space%wall_decay)) nwall = size(space%wall_decay)
        ntrip = nloc*nloc*ne + nwall*(6*space%nh + 1)
        ! and for each reconnected flux those with both faces of its shell and the other fluxes
        nflux = 0
        if (allocated(space%flux_dof)) nflux = size(space%flux_dof)
        ntrip = ntrip + nflux*(4*space%nh + nflux)
        allocate(rows(ntrip), cols(ntrip), kval(ntrip), mval(ntrip))
        allocate(dval(merge(ntrip, 0, resistive)), source=(0.0_dp, 0.0_dp))
        rows = 1; cols = 1; kval = 0; mval = 0
        call harmonic_pairs(space, angle, pair, wave)
        nd = size(wave, 2)
        wa = (twopi/space%ntheta)*(twopi/(space%nfp*space%nzeta))
        bad = 0
        !$omp parallel do default(shared) private(e) reduction(+:bad) schedule(dynamic)
        do e = 1, ne
            call element(e, bad)
        end do
        !$omp end parallel do
        if (bad /= 0) return
        if (.not. all(ieee_is_finite(real(kval)))) return
        if (.not. all(ieee_is_finite(aimag(kval)))) return
        do e = 1, merge(0, ne, resistive)
            do j = 1, nloc
                do i = 1, j
                    at = (e - 1)*nloc*nloc + (j - 1)*nloc + i
                    mr = (e - 1)*nloc*nloc + (i - 1)*nloc + j
                    kval(at) = (kval(at) + conjg(kval(mr)))/2
                    kval(mr) = conjg(kval(at))
                    mval(at) = (mval(at) + conjg(mval(mr)))/2
                    mval(mr) = conjg(mval(at))
                end do
            end do
        end do
        if (allocated(space%vacuum)) then
            call vacuum_energy()
        end if
        call csc_from_triplet(space%ndof, space%ndof, rows, cols, kval, &
            stiffness, status)
        if (status%code /= FORTSPARSE_OK) return
        call csc_from_triplet(space%ndof, space%ndof, rows, cols, mval, mass, status)
        if (status%code /= FORTSPARSE_OK .or. .not. resistive) return
        call csc_from_triplet(space%ndof, space%ndof, rows, cols, dval, damping, status)
    contains
        subroutine vacuum_energy()
            ! Edge values: entry p + 1 of a harmonic holds D^rho, 5p + 2 and
            ! 6p + 3 hold a_theta and a_zeta, whose curl has the radial flux
            ! d_theta a_zeta - d_zeta a_theta.
            integer :: entry(3*space%nh), column(3*space%nh), edge, h, i, j, last
            complex(dp) :: factor(3*space%nh)
            edge = merge(3, 1, resistive)*space%nh
            do h = 1, space%nh
                entry(h) = (h - 1)*nb + p_ + 1; column(h) = h; factor(h) = 1
                if (.not. resistive) cycle
                entry(space%nh + h) = (h - 1)*nb + 5*p_ + 2
                entry(2*space%nh + h) = h*nb
                column(space%nh + h) = space%nh + h; column(2*space%nh + h) = space%nh + h
                factor(space%nh + h) = cmplx(0, -space%n(h), dp)
                factor(2*space%nh + h) = cmplx(0, space%m(h), dp)
                if (space%m(h) /= 0 .or. space%n(h) /= 0) cycle
                column(space%nh + h) = 2*space%nh + 1
                factor(space%nh + h) = 1; factor(2*space%nh + h) = 1
            end do
            do j = 1, edge
                do i = 1, edge
                    at = (ne - 1)*nloc*nloc + (entry(j) - 1)*nloc + entry(i)
                    kval(at) = kval(at) + conjg(factor(i))*factor(j) &
                        *space%vacuum(column(i), column(j))
                end do
            end do
            ! gamma y = coupling^H x - decay y for the wall currents y
            last = nloc*nloc*ne
            do j = 1, nwall
                do i = 1, edge
                    at = (ne - 1)*nloc*nloc + (entry(i) - 1)*nloc + entry(i)
                    rows(last + 1:last + 2) = [rows(at), space%ndof - nwall + j]
                    cols(last + 1:last + 2) = [space%ndof - nwall + j, rows(at)]
                    kval(last + 1) = -conjg(factor(i))*space%wall_coupling(column(i), j)
                    kval(last + 2) = conjg(kval(last + 1))
                    last = last + 2
                end do
                last = last + 1
                rows(last) = space%ndof - nwall + j; cols(last) = rows(last)
                kval(last) = space%wall_decay(j); dval(last) = 1
            end do
        end subroutine vacuum_energy

        subroutine element(e, bad)
            ! Element-local work with private scratch; writes the disjoint
            ! triplet block of element e.
            integer, intent(in) :: e
            integer, intent(inout) :: bad
            complex(dp) :: fk(4*nf, 4*nf, nd), fm(3, 3, nd), jv(4, nloc)
            complex(dp), allocatable :: fd(:, :, :), fv(:, :, :)
            real(dp), allocatable :: wd(:, :, :), wv(:, :, :), wf(:, :, :), wm(:, :, :)
            real(dp) :: xq(nq), wq(nq), &
                wf1(4*nf, 4*nf), wm1(3, 3), wd1(24, 24), wv1(12, 12), rotation, jac, am(12, 12)
            real(dp), allocatable :: sv(:), sd(:), tv(:), td(:)
            logical :: outer
            integer :: dofs(nloc), harm(nloc), comp(nloc), q, a, l, c, k, first, ok
            integer :: ii, jj, ia, ib, dd, base, hh, at, row(4), col(4)
            if (nflux > 0) then
                if (any(in_cell(e))) then
                    call shell(e, bad)
                    return
                end if
            end if
            call gauss_legendre_ab(nq, space%edges(e - 1), space%edges(e), xq, wq)
            base = (e - 1)*nloc*nloc
            if (resistive) allocate(fd(24, 24, nd), wd(24, 24, na), &
                fv(12, 12, nd), wv(12, 12, na), wf(24, 24, na), wm(3, 3, na))
            rotation = 0
            do q = 1, nq
                if (.not. resistive) then
                    call angular_form(space, equilibrium, gam, mu, xq(q), angle, wave, fk, fm, ok)
                    if (ok /= 0) then
                        bad = bad + 1; return
                    end if
                end if
                do a = 1, merge(na, 0, resistive)
                    call resistive_point(equilibrium, xq(q), angle(1, a), &
                        angle(2, a), gam, mu, resistivity, nu, inertial, parallel, wf1, &
                        wm1, wd1, wv1, rotation, jac, ok)
                    if (ok /= 0) then
                        bad = bad + 1; return
                    end if
                    if (space%aligned) then
                        call aligned_jets(equilibrium, xq(q), angle(1, a), angle(2, a), &
                            am, ok)
                        if (ok /= 0) then
                            bad = bad + 1; return
                        end if
                        wf1(:, 1:12) = matmul(wf1(:, 1:12), am)
                        wf1(1:12, :) = matmul(transpose(am), wf1(1:12, :))
                        wm1 = matmul(transpose(am(1:3, 1:3)), matmul(wm1, am(1:3, 1:3)))
                        wd1(1:12, 1:12) = matmul(transpose(am), matmul(wd1(1:12, 1:12), am))
                        wv1 = matmul(transpose(am), matmul(wv1, am))
                    end if
                    wf(:, :, a) = wa*abs(jac)*wf1
                    wm(:, :, a) = wa*abs(jac)*wm1
                    wd(:, :, a) = wa*abs(jac)*wd1; wv(:, :, a) = wa*abs(jac)*wv1
                end do
                do dd = 1, merge(nd, 0, resistive)
                    fk(:, :, dd) = 0; fm(:, :, dd) = 0
                    do a = 1, na
                        fk(:, :, dd) = fk(:, :, dd) + wf(:, :, a)*wave(a, dd)
                        fm(:, :, dd) = fm(:, :, dd) + wm(:, :, a)*wave(a, dd)
                    end do
                    fd(:, :, dd) = 0; fv(:, :, dd) = 0
                    do a = 1, na
                        fd(:, :, dd) = fd(:, :, dd) + wd(:, :, a)*wave(a, dd)
                        fv(:, :, dd) = fv(:, :, dd) + wv(:, :, a)*wave(a, dd)
                    end do
                end do
                call evaluate_bspline_basis(space%knots, p_, xq(q), sv, sd, ok)
                if (ok /= 0) then
                    bad = bad + 1; return
                end if
                call evaluate_bspline_basis(space%knots(2:size(space%knots) - 1), &
                    p_ - 1, xq(q), tv, td, ok)
                if (ok /= 0) then
                    bad = bad + 1; return
                end if
                first = (e - 1)*p_
                l = 0
                do hh = 1, space%nh
                    do c = 1, nf
                        ! D^rho, a_theta and a_zeta in S_p, the others in S_(p-1)
                        outer = c == 1 .or. c > 4
                        do k = first + 1, first + p_ + merge(1, 0, outer)
                            l = l + 1
                            harm(l) = hh; comp(l) = c
                            if (c == 1) dofs(l) = space%radial_dof(k, hh)
                            if (c == 2) dofs(l) = space%theta_dof(k, hh)
                            if (c == 3) dofs(l) = space%zeta_dof(k, hh)
                            if (c > 3) dofs(l) = space%potential_dof(k, hh, c - 3)
                            if (outer) then
                                call set_jet(jv(:, l), sv(k), sd(k), hh)
                            else
                                call set_jet(jv(:, l), tv(k), td(k), hh)
                            end if
                        end do
                    end do
                end do
                do jj = 1, nloc
                    if (dofs(jj) == 0) cycle
                    do ii = 1, nloc
                        if (dofs(ii) == 0) cycle
                        dd = pair(harm(ii), harm(jj))
                        row = [(jet(comp(ii), ia), ia = 1, 4)]
                        col = [(jet(comp(jj), ib), ib = 1, 4)]
                        at = base + (jj - 1)*nloc + ii
                        rows(at) = dofs(ii); cols(at) = dofs(jj)
                        kval(at) = kval(at) + &
                            wq(q)*contract(fk(row, col, dd), jv(:, ii), jv(:, jj))
                        if (resistive) dval(at) = dval(at) + &
                            wq(q)*contract(fd(row, col, dd), jv(:, ii), jv(:, jj))
                        if (max(comp(ii), comp(jj)) > 3) cycle
                        ! The part rotation d_zeta xi of the velocity
                        if (rotation /= 0) kval(at) = kval(at) + wq(q)*rotation &
                            *cmplx(0, space%n(harm(jj)), dp) &
                            *contract(fv(row, col, dd), jv(:, ii), jv(:, jj))
                        mval(at) = mval(at) + wq(q)*(conjg(jv(1, ii)) &
                            *fm(comp(ii), comp(jj), dd)*jv(1, jj))
                    end do
                end do
            end do
        end subroutine element

        pure function in_cell(e) result(inside)
            integer, intent(in) :: e
            logical :: inside(nflux)
            inside = space%resonance%rho > space%edges(e - 1) .and. &
                space%resonance%rho < space%edges(e)
        end function in_cell

        subroutine shell(e, bad)
            integer, intent(in) :: e
            integer, intent(inout) :: bad
            complex(dp), allocatable :: form(:, :)
            integer, allocatable :: own(:), dof(:)
            integer :: i, j, at, ok, nface
            own = pack([(i, i=1, nflux)], in_cell(e)); nface = 2*space%nh
            allocate (form(nface + size(own), nface + size(own)))
            call relaxed_shell(equilibrium, mu, space%edges(e - 1:e), space%resonance(own), p_, &
                space%m, space%n, space%aligned, angle, pair, wave, form, ok)
            bad = bad + ok
            dof = [space%radial_dof((e - 1)*p_ + 1, :), space%radial_dof(e*p_ + 1, :), &
                space%flux_dof(own)]
            do j = 1, nface
                do i = 1, nface
                    at = (e - 1)*nloc*nloc + (local(j) - 1)*nloc + local(i)
                    rows(at) = dof(i); cols(at) = dof(j); kval(at) = wa*form(i, j)
                end do
            end do
            do j = 1, size(own)
                at = nloc*nloc*ne + (own(j) - 1)*(2*nface + nflux)
                do i = 1, nface + size(own)
                    rows(at + i) = dof(i); cols(at + i) = dof(nface + j)
                    kval(at + i) = wa*form(i, nface + j)
                end do
                at = at + nface + size(own)
                do i = 1, nface
                    rows(at + i) = dof(nface + j); cols(at + i) = dof(i)
                    kval(at + i) = wa*form(nface + j, i)
                end do
            end do
        end subroutine shell

        pure integer function local(i)
            ! Position of a value of D^rho on the inner and outer face in the block of its cell
            integer, intent(in) :: i
            local = nb*modulo(i - 1, space%nh) + merge(1, p_ + 1, i <= space%nh)
        end function local

        pure complex(dp) function contract(form, test, trial)
            ! test^H form trial, for the jets of two basis functions.
            complex(dp), intent(in) :: form(4, 4), test(4), trial(4)
            integer :: i, j
            contract = 0
            do j = 1, 4
                do i = 1, 4
                    contract = contract + conjg(test(i))*form(i, j)*trial(j)
                end do
            end do
        end function contract

        pure integer function jet(c, i)
            ! Position of derivative i of component c among the jets of (D, a).
            integer, intent(in) :: c, i
            jet = 1 + modulo(c - 1, 3) + 3*(i - 1) + merge(12, 0, c > 3)
        end function jet

        subroutine set_jet(jet, value, slope, h)
            ! Nonzero jet entries of one basis function: D, D_rho, D_theta,
            ! D_zeta of its component, for the harmonic h.
            complex(dp), intent(out) :: jet(4)
            real(dp), intent(in) :: value, slope
            integer, intent(in) :: h
            jet = [cmplx(value, 0, dp), cmplx(slope, 0, dp), &
                cmplx(0, space%m(h)*value, dp), cmplx(0, space%n(h)*value, dp)]
        end subroutine set_jet
    end subroutine flux_assemble

    subroutine harmonic_pairs(space, angle, pair, wave)
        ! Angle grid of one field period, and the distinct differences (m2 - m1, n2 - n1) of the
        ! harmonics, pair(h1, h2) their index and wave their phase factors on the grid.
        type(flux_space_t), intent(in) :: space
        real(dp), allocatable, intent(out) :: angle(:, :)
        integer, allocatable, intent(out) :: pair(:, :)
        complex(dp), allocatable, intent(out) :: wave(:, :)
        real(dp), parameter :: twopi = 2*acos(-1.0_dp)
        integer, allocatable :: dlist(:, :)
        integer :: i, j, d, nd, h1, h2
        allocate(angle(2, space%ntheta*space%nzeta), pair(space%nh, space%nh), &
            dlist(2, space%nh*space%nh))
        do j = 1, space%nzeta
            do i = 1, space%ntheta
                angle(:, i + space%ntheta*(j - 1)) = [twopi*(i - 1)/space%ntheta, &
                    twopi*(j - 1)/(space%nfp*space%nzeta)]
            end do
        end do
        nd = 0
        do h2 = 1, space%nh
            do h1 = 1, space%nh
                pair(h1, h2) = 0
                do d = 1, nd
                    if (dlist(1, d) == space%m(h2) - space%m(h1) .and. &
                        dlist(2, d) == space%n(h2) - space%n(h1)) pair(h1, h2) = d
                end do
                if (pair(h1, h2) == 0) then
                    nd = nd + 1
                    dlist(:, nd) = [space%m(h2) - space%m(h1), &
                        space%n(h2) - space%n(h1)]
                    pair(h1, h2) = nd
                end if
            end do
        end do
        allocate(wave(size(angle, 2), nd))
        do d = 1, nd
            wave(:, d) = exp(cmplx(0, dlist(1, d)*angle(1, :) &
                + dlist(2, d)*angle(2, :), dp))
        end do
    end subroutine harmonic_pairs

    subroutine angular_form(space, equilibrium, gam, mu, rho, angle, wave, form, mass, status)
        ! Angular Fourier coefficients of the ideal form and mass of the jets on the surface rho,
        ! times |sqrt(g)|, for the differences of the harmonics in wave.
        type(flux_space_t), intent(in) :: space
        class(flux_equilibrium_t), intent(in) :: equilibrium
        real(dp), intent(in) :: gam, mu, rho, angle(:, :)
        complex(dp), intent(in) :: wave(:, :)
        complex(dp), intent(out) :: form(12, 12, size(wave, 2)), mass(3, 3, size(wave, 2))
        integer, intent(out) :: status
        real(dp), parameter :: twopi = 2*acos(-1.0_dp)
        real(dp), allocatable :: wf(:, :, :), wm(:, :, :)
        real(dp) :: wf1(12, 12), wm1(3, 3), am(12, 12), jac, wa
        integer :: a
        allocate(wf(12, 12, size(wave, 1)), wm(3, 3, size(wave, 1)))
        wa = (twopi/space%ntheta)*(twopi/(space%nfp*space%nzeta))
        do a = 1, size(wave, 1)
            call flux_point(equilibrium, rho, angle(1, a), angle(2, a), gam, mu, wf1, wm1, jac, status)
            if (status /= 0) return
            if (space%aligned) then
                call aligned_jets(equilibrium, rho, angle(1, a), angle(2, a), am, status)
                if (status /= 0) return
                wf1 = matmul(transpose(am), matmul(wf1, am))
                wm1 = matmul(transpose(am(1:3, 1:3)), matmul(wm1, am(1:3, 1:3)))
            end if
            wf(:, :, a) = wa*abs(jac)*wf1
            wm(:, :, a) = wa*abs(jac)*wm1
        end do
        form = reshape(cmplx(matmul(reshape(wf, [144, size(wave, 1)]), real(wave)), &
            matmul(reshape(wf, [144, size(wave, 1)]), aimag(wave)), dp), shape(form))
        mass = reshape(cmplx(matmul(reshape(wm, [9, size(wave, 1)]), real(wave)), &
            matmul(reshape(wm, [9, size(wave, 1)]), aimag(wave)), dp), shape(mass))
    end subroutine angular_form

    subroutine flux_radial_form(space, equilibrium, gam, mu, rho, stiffness, mass, status)
        ! Hermitian matrices of the energies z^H stiffness z and z^H mass z per unit of rho at the
        ! surfaces rho, z = (dD^rho/drho, D^rho, D^theta, D^zeta) of all harmonics in this order, in
        ! the normalisation of flux_assemble.
        type(flux_space_t), intent(in) :: space
        class(flux_equilibrium_t), intent(in) :: equilibrium
        real(dp), intent(in) :: gam, mu, rho(:)
        complex(dp), intent(out) :: stiffness(:, :, :), mass(:, :, :)
        integer, intent(out) :: status
        integer, allocatable :: pair(:, :)
        real(dp), allocatable :: angle(:, :)
        complex(dp), allocatable :: wave(:, :)
        integer :: q, bad
        call harmonic_pairs(space, angle, pair, wave)
        bad = 0
        !$omp parallel do default(shared) private(q) reduction(+:bad) schedule(dynamic)
        do q = 1, size(rho)
            call surface(q, bad)
        end do
        !$omp end parallel do
        status = merge(1, 0, bad /= 0)
    contains
        subroutine surface(q, bad)
            integer, intent(in) :: q
            integer, intent(inout) :: bad
            complex(dp), allocatable :: form(:, :, :), inertia(:, :, :)
            complex(dp) :: left(12, 4), right(12, 4)
            integer :: h1, h2, at(4), to(4), ok
            allocate(form(12, 12, size(wave, 2)), inertia(3, 3, size(wave, 2)))
            call angular_form(space, equilibrium, gam, mu, rho(q), angle, wave, form, inertia, ok)
            bad = bad + ok
            if (ok /= 0) return
            stiffness(:, :, q) = 0; mass(:, :, q) = 0
            do h2 = 1, space%nh
                right = jets(h2)
                to = h2 + space%nh*[0, 1, 2, 3]
                do h1 = 1, space%nh
                    left = jets(h1)
                    at = h1 + space%nh*[0, 1, 2, 3]
                    stiffness(at, to, q) = matmul(conjg(transpose(left)), &
                        matmul(form(:, :, pair(h1, h2)), right))
                    mass(at(2:), to(2:), q) = inertia(:, :, pair(h1, h2))
                end do
            end do
            stiffness(:, :, q) = (stiffness(:, :, q) + conjg(transpose(stiffness(:, :, q))))/2
            mass(:, :, q) = (mass(:, :, q) + conjg(transpose(mass(:, :, q))))/2
        end subroutine surface

        pure function jets(h) result(j)
            ! The energy holds no radial derivative of D^theta and D^zeta.
            integer, intent(in) :: h
            complex(dp) :: j(12, 4)
            integer :: c
            j = 0
            j(4, 1) = 1
            do c = 1, 3
                j(c, c + 1) = 1
                j(6 + c, c + 1) = cmplx(0, space%m(h), dp)
                j(9 + c, c + 1) = cmplx(0, space%n(h), dp)
            end do
        end function jets
    end subroutine flux_radial_form

    subroutine flux_energy_terms(space, equilibrium, gam, mu, x, terms, total, status)
        ! Twice the potential energy of the field x per field period, on the
        ! quadrature of flux_assemble: the intuitive-form terms (index DW_* of
        ! milca_ideal_dw) and the Eulerian value, which equals x^H K x. The
        ! terms sum to it only up to the discretization: the identity needs
        ! integration by parts, and the tangential densities are discontinuous
        ! between elements.
        type(flux_space_t), intent(in) :: space
        class(flux_equilibrium_t), intent(in) :: equilibrium
        real(dp), intent(in) :: gam, mu
        complex(dp), intent(in) :: x(:)
        real(dp), intent(out) :: terms(5), total
        integer, intent(out) :: status
        real(dp), parameter :: twopi = 2*acos(-1.0_dp)
        type(flux_point_t) :: e
        real(dp) :: xq(space%degree + 3), wq(space%degree + 3), wa, theta, zeta, &
            jac, b(3), g(3, 3), q(3), t(12, 12), wf(12, 12), wm(3, 3), jw
        complex(dp) :: jets(12), xi(3), a(3, 3)
        integer :: el, iq, i, j, ok, bad
        status = 1; terms = 0; total = 0
        if (size(x) /= space%ndof) return
        wa = (twopi/space%ntheta)*(twopi/(space%nfp*space%nzeta))
        bad = 0
        !$omp parallel do default(shared) schedule(dynamic) reduction(+: terms, total, bad) &
        !$omp private(iq, i, j, xq, wq, theta, zeta, jets, ok, wf, wm, jw, e, jac, b, g, &
        !$omp q, t, xi, a)
        do el = 1, size(space%edges) - 1
            call gauss_legendre_ab(space%degree + 3, space%edges(el - 1), &
                space%edges(el), xq, wq)
            do iq = 1, size(xq)
                do j = 1, space%nzeta
                    do i = 1, space%ntheta
                        theta = twopi*(i - 1)/space%ntheta
                        zeta = twopi*(j - 1)/(space%nfp*space%nzeta)
                        call density_jets(space, x, xq(iq), theta, zeta, jets, ok)
                        bad = bad + abs(ok)
                        if (ok /= 0) cycle
                        call flux_point(equilibrium, xq(iq), theta, zeta, gam, mu, &
                            wf, wm, jw, ok)
                        bad = bad + abs(ok)
                        if (ok /= 0) cycle
                        call equilibrium%evaluate(xq(iq), theta, zeta, e)
                        call flux_jets_array(e%xu, e%xuu, e%psi1, e%psi2, e%iota, &
                            e%iota1, e%pp, e%lam, jac, b, g, q, t)
                        xi = matmul(t(1:3, :), jets)
                        a = reshape(matmul(t(4:12, :), jets), [3, 3])
                        terms = terms + wq(iq)*wa*abs(jac) &
                            *dw_intuitive_terms(b, g, e%p, q, gam, mu, xi, a)
                        total = total + wq(iq)*wa*abs(jw) &
                            *real(dot_product(jets, matmul(wf, jets)))
                    end do
                end do
            end do
        end do
        !$omp end parallel do
        if (bad /= 0) return
        if (.not. all(ieee_is_finite(terms)) .or. .not. ieee_is_finite(total)) return
        status = 0
    end subroutine flux_energy_terms

    subroutine flux_normal_spectrum(space, equilibrium, x, rho, ntheta, nzeta, &
            mmax, nmax, power, status)
        ! Fourier power of delta psi = xi.grad psi = psi' D^rho / sqrt(g) on
        ! the surface rho in the straight-field-line angle theta* = theta +
        ! lambda and zeta over the whole torus, delta psi = sum c_mn
        ! exp(i(m theta* + n zeta)). power(m, n) = |c_mn|^2 divided by the
        ! surface mean of |delta psi|^2 in (theta*, zeta), so the entries sum
        ! to one when the window holds the whole spectrum. lambda is
        ! integrated spectrally from lambda_theta and lambda_zeta.
        type(flux_space_t), intent(in) :: space
        class(flux_equilibrium_t), intent(in) :: equilibrium
        complex(dp), intent(in) :: x(:)
        real(dp), intent(in) :: rho
        integer, intent(in) :: ntheta, nzeta, mmax, nmax
        real(dp), intent(out) :: power(-mmax:mmax, -nmax:nmax)
        integer, intent(out) :: status
        real(dp), parameter :: twopi = 2*acos(-1.0_dp)
        type(flux_point_t) :: e
        complex(dp) :: dpsi(ntheta, nzeta), jets(12), lt(ntheta, nzeta), &
            lz(ntheta, nzeta), lamc(ntheta, nzeta), c, ph
        real(dp) :: lam(ntheta, nzeta), dth(ntheta, nzeta), th(ntheta), ze(nzeta), &
            jac, total
        integer :: i, j, k, l, m, n, ok
        status = 1; power = 0
        if (size(x) /= space%ndof .or. ntheta < 2*mmax + 1 .or. nzeta < 2*nmax + 1) &
            return
        if (rho <= 0 .or. rho >= 1) return
        th = [(twopi*(i - 1)/ntheta, i = 1, ntheta)]
        ze = [(twopi*(j - 1)/nzeta, j = 1, nzeta)]
        do j = 1, nzeta
            do i = 1, ntheta
                call density_jets(space, x, rho, th(i), ze(j), jets, ok)
                if (ok /= 0) return
                call equilibrium%evaluate(rho, th(i), ze(j), e)
                jac = dot_product(e%xu(:, 1), [e%xu(2, 2)*e%xu(3, 3) &
                    - e%xu(3, 2)*e%xu(2, 3), e%xu(3, 2)*e%xu(1, 3) &
                    - e%xu(1, 2)*e%xu(3, 3), e%xu(1, 2)*e%xu(2, 3) - e%xu(2, 2)*e%xu(1, 3)])
                dpsi(i, j) = e%psi1*jets(1)/jac
                dth(i, j) = e%lam(1)
                lt(i, j) = e%lam(1); lz(i, j) = e%lam(2)
            end do
        end do
        ! lambda_mn = (lambda_theta)_mn/(i m), or (lambda_zeta)_0n/(i n) at m = 0.
        lamc = 0
        do l = 1, nzeta
            n = wrap(l - 1, nzeta)
            do k = 1, ntheta
                m = wrap(k - 1, ntheta)
                if (m == 0 .and. n == 0) cycle
                c = 0
                do j = 1, nzeta
                    do i = 1, ntheta
                        ph = exp(cmplx(0, -(m*th(i) + n*ze(j)), dp))
                        if (m /= 0) then
                            c = c + lt(i, j)*ph
                        else
                            c = c + lz(i, j)*ph
                        end if
                    end do
                end do
                c = c/(ntheta*nzeta)/cmplx(0, merge(m, n, m /= 0), dp)
                do j = 1, nzeta
                    do i = 1, ntheta
                        lamc(i, j) = lamc(i, j) + c*exp(cmplx(0, m*th(i) + n*ze(j), dp))
                    end do
                end do
            end do
        end do
        lam = real(lamc)
        total = sum(abs(dpsi)**2*(1 + dth))/(ntheta*nzeta)
        if (.not. ieee_is_finite(total) .or. total <= 0) return
        do n = -nmax, nmax
            do m = -mmax, mmax
                c = sum(dpsi*(1 + dth)*exp(cmplx(0, -(m*(spread(th, 2, nzeta) + lam) &
                    + n*spread(ze, 1, ntheta)), dp)))/(ntheta*nzeta)
                power(m, n) = abs(c)**2/total
            end do
        end do
        status = 0
    contains
        pure integer function wrap(k, nk)
            integer, intent(in) :: k, nk
            wrap = k
            if (k > nk/2) wrap = k - nk
        end function wrap
    end subroutine flux_normal_spectrum

    subroutine density_jets(space, x, rho, theta, zeta, jets, status)
        ! (D, D_rho, D_theta, D_zeta) of the field x at one point, with 24 jets followed by the
        ! same of the vector potential of a resistive space.
        type(flux_space_t), intent(in) :: space
        complex(dp), intent(in) :: x(:)
        real(dp), intent(in) :: rho, theta, zeta
        complex(dp), intent(out) :: jets(:)
        integer, intent(out) :: status
        real(dp), allocatable :: sv(:), sd(:), tv(:), td(:)
        complex(dp) :: ph, v, s
        integer :: h, k, c, dof, at
        logical :: outer
        jets = 0; status = 1
        if (size(jets) /= 12 .and. .not. (size(jets) == 24 .and. allocated(space%potential_dof))) return
        ! A relaxed cell has no displacement between its faces
        if (allocated(space%resonance)) then
            h = count(space%edges < rho)
            if (h < 1 .or. h >= size(space%edges)) return
            if (any(space%resonance%rho > space%edges(h - 1) &
                .and. space%resonance%rho < space%edges(h))) return
        end if
        call evaluate_bspline_basis(space%knots, space%degree, rho, sv, sd, status)
        if (status /= 0) return
        call evaluate_bspline_basis(space%knots(2:size(space%knots) - 1), &
            space%degree - 1, rho, tv, td, status)
        if (status /= 0) return
        do h = 1, space%nh
            ph = exp(cmplx(0, space%m(h)*theta + space%n(h)*zeta, dp))
            do c = 1, size(jets)/4
                v = 0; s = 0
                ! D^rho, a_theta and a_zeta in S_p, the others in S_(p-1)
                outer = c == 1 .or. c > 4
                do k = 1, merge(space%nr, space%nr - 1, outer)
                    select case (c)
                    case (1)
                        dof = space%radial_dof(k, h)
                    case (2)
                        dof = space%theta_dof(k, h)
                    case (3)
                        dof = space%zeta_dof(k, h)
                    case default
                        dof = space%potential_dof(k, h, c - 3)
                    end select
                    if (dof == 0) cycle
                    if (outer) then
                        v = v + x(dof)*sv(k); s = s + x(dof)*sd(k)
                    else
                        v = v + x(dof)*tv(k); s = s + x(dof)*td(k)
                    end if
                end do
                at = merge(c, c + 9, c < 4)
                jets(at) = jets(at) + v*ph
                jets(3 + at) = jets(3 + at) + s*ph
                jets(6 + at) = jets(6 + at) + cmplx(0, space%m(h), dp)*v*ph
                jets(9 + at) = jets(9 + at) + cmplx(0, space%n(h), dp)*v*ph
            end do
        end do
    end subroutine density_jets

    subroutine flux_continuum(equilibrium, rho, m, n, nfp, ntheta, nzeta, gam, mu, &
            lambda, status, binormal)
        ! Alfven and slow continua of the surface rho: the local problem of the
        ! limit of large radial wave number. There D^rho -> 0 while its radial
        ! derivative D^rho_rho stays finite, and the energy holds no radial
        ! derivative of D^theta, D^zeta. The angular shape of D^rho_rho is free,
        ! so it is eliminated at every point (Schur complement of its jet in
        ! T^T C T). The tangential densities are written in the field-aligned
        ! pair (mu, eta): xi = mu B + eta B x grad rho/B^2, so that
        ! D^theta = J mu B^theta + eta B_zeta/B^2 and
        ! D^zeta = J mu B^zeta - eta B_theta/B^2, and the Galerkin projection
        ! uses harmonics of mu and eta (phase e^{i(m_a theta + n_a zeta)}), so
        ! that one harmonic of eta is a displacement across B. The angular
        ! derivatives of this map are central differences. lambda holds the
        ! 2 size(m) eigenvalues of the pencil, in the units of flux_assemble,
        ! ascending; binormal, if present, the share of the kinetic energy of
        ! each eigenvector in eta (1: shear Alfven, 0: slow).
        class(flux_equilibrium_t), intent(in) :: equilibrium
        real(dp), intent(in) :: rho, gam, mu
        integer, intent(in) :: m(:), n(:), nfp, ntheta, nzeta
        real(dp), intent(out) :: lambda(:)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: binormal(:)
        real(dp), parameter :: twopi = 2*acos(-1.0_dp), h = 1e-5_dp
        complex(dp), allocatable :: mm0(:, :), x(:)
        integer, parameter :: rr = 4
        complex(dp), allocatable :: k(:, :), mm(:, :), jet(:, :), work(:)
        real(dp), allocatable :: rwork(:)
        real(dp) :: wf(12, 12), wm(3, 3), we(12, 12), jac, th, ze, w, tm(3, 3), &
            tt(3, 3), tz(3, 3), tp(3, 3), tq(3, 3)
        complex(dp) :: ph, im, in
        integer :: nh, nt, i, j, a, info, st, p, q, c, u, col, bad
        status = 1
        nh = size(m)
        nt = 2*nh
        if (size(n) /= nh .or. size(lambda) /= nt .or. nh < 1) return
        allocate (k(nt, nt), mm(nt, nt), jet(12, nt))
        k = 0; mm = 0
        bad = 0
        !$omp parallel do collapse(2) schedule(dynamic) default(shared) &
        !$omp private(i, j, th, ze, wf, wm, we, jac, st, p, q, tm, tp, tq, tt, tz, w, &
        !$omp jet, a, ph, im, in, u, col, c) reduction(+:k, mm, bad)
        do j = 1, nzeta
            do i = 1, ntheta
                ze = twopi*(j - 1)/(nfp*nzeta)
                th = twopi*(i - 1)/ntheta
                call flux_point(equilibrium, rho, th, ze, gam, mu, wf, wm, jac, st)
                if (st /= 0 .or. .not. wf(rr, rr) > 0) then
                    bad = bad + 1
                    cycle
                end if
                ! minimum over D^rho_rho at this point
                do q = 1, 12
                    do p = 1, 12
                        we(p, q) = wf(p, q) - wf(p, rr)*wf(rr, q)/wf(rr, rr)
                    end do
                end do
                call aligned_map(equilibrium, rho, th, ze, tm, st)
                if (st /= 0) then
                    bad = bad + 1
                    cycle
                end if
                call aligned_map(equilibrium, rho, th + h, ze, tp, st)
                call aligned_map(equilibrium, rho, th - h, ze, tq, st)
                tt = (tp - tq)/(2*h)
                call aligned_map(equilibrium, rho, th, ze + h, tp, st)
                call aligned_map(equilibrium, rho, th, ze - h, tq, st)
                tz = (tp - tq)/(2*h)
                w = abs(jac)/(ntheta*nzeta)
                jet = 0
                do a = 1, nh
                    ph = exp(cmplx(0, m(a)*th + n(a)*ze, dp))
                    im = cmplx(0, m(a), dp); in = cmplx(0, n(a), dp)
                    ! columns: mu (a), eta (nh + a); rows c = 1, 2 are D^theta, D^zeta
                    do u = 1, 2
                        col = a + (u - 1)*nh
                        do c = 1, 2
                            jet(1 + c, col) = tm(1 + c, 1 + u)*ph
                            jet(7 + c, col) = (tt(1 + c, 1 + u) + im*tm(1 + c, 1 + u))*ph
                            jet(10 + c, col) = (tz(1 + c, 1 + u) + in*tm(1 + c, 1 + u))*ph
                        end do
                    end do
                end do
                k = k + w*matmul(conjg(transpose(jet)), matmul(we, jet))
                mm = mm + w*matmul(conjg(transpose(jet(1:3, :))), matmul(wm, jet(1:3, :)))
            end do
        end do
        !$omp end parallel do
        if (bad > 0) return
        k = (k + conjg(transpose(k)))/2
        mm = (mm + conjg(transpose(mm)))/2
        mm0 = mm
        allocate (work(4*nt), rwork(3*nt))
        call fortnum_zhegv(1, merge('V', 'N', present(binormal)), 'U', nt, k, nt, mm, nt, &
            lambda, work, size(work), rwork, info)
        if (info /= 0) return
        if (present(binormal)) then
            if (size(binormal) /= nt) return
            do a = 1, nt
                x = k(:, a)
                binormal(a) = real(dot_product(x(nh + 1:), matmul(mm0(nh + 1:, nh + 1:), &
                    x(nh + 1:))), dp)/real(dot_product(x, matmul(mm0, x)), dp)
            end do
        end if
        status = 0
    end subroutine flux_continuum

    !> Jets (D, D_rho, D_theta, D_zeta) of the densities from the jets of
    !> (E, mu, eta): D^rho = E/B^2, D^theta = J mu B^theta + eta B_zeta/B^2,
    !> D^zeta = J mu B^zeta - eta B_theta/B^2 (aligned_map). E = B^2 D^rho
    !> makes (E, eta B_zeta, -eta B_theta) the density of B^2 xi_perp, whose
    !> divergence is the fast-wave compression: with flux-function B_theta,
    !> B_zeta (Boozer angles) it stays in the harmonic space up to the radial
    !> variation of B_theta, B_zeta. Other angles give spurious modes. The
    !> derivatives of the map are central differences.
    subroutine aligned_jets(equilibrium, rho, theta, zeta, am, status)
        class(flux_equilibrium_t), intent(in) :: equilibrium
        real(dp), intent(in) :: rho, theta, zeta
        real(dp), intent(out) :: am(12, 12)
        integer, intent(out) :: status
        real(dp), parameter :: h = 1e-5_dp
        real(dp) :: t0(3, 3), tp(3, 3), tq(3, 3), td(3, 3, 3)
        integer :: d, st(6)
        call aligned_map(equilibrium, rho, theta, zeta, t0, status)
        if (status /= 0) return
        call aligned_map(equilibrium, rho + h, theta, zeta, tp, st(1))
        call aligned_map(equilibrium, rho - h, theta, zeta, tq, st(2))
        td(:, :, 1) = (tp - tq)/(2*h)
        call aligned_map(equilibrium, rho, theta + h, zeta, tp, st(3))
        call aligned_map(equilibrium, rho, theta - h, zeta, tq, st(4))
        td(:, :, 2) = (tp - tq)/(2*h)
        call aligned_map(equilibrium, rho, theta, zeta + h, tp, st(5))
        call aligned_map(equilibrium, rho, theta, zeta - h, tq, st(6))
        td(:, :, 3) = (tp - tq)/(2*h)
        status = maxval(abs(st))
        if (status /= 0) return
        am = 0
        do d = 0, 3
            am(1 + 3*d:3 + 3*d, 1 + 3*d:3 + 3*d) = t0
            if (d > 0) am(1 + 3*d:3 + 3*d, 1:3) = td(:, :, d)
        end do
    end subroutine aligned_jets

    subroutine aligned_map(equilibrium, rho, theta, zeta, tm, status)
        class(flux_equilibrium_t), intent(in) :: equilibrium
        real(dp), intent(in) :: rho, theta, zeta
        real(dp), intent(out) :: tm(3, 3)
        integer, intent(out) :: status
        type(flux_point_t) :: e
        real(dp) :: jac, b(3), g(3, 3), q(3), t(12, 12), b2
        ! b is the Cartesian field; J B^theta = psi' (iota - lambda_zeta),
        ! J B^zeta = psi' (1 + lambda_theta), B_u = b . x_u.
        call equilibrium%evaluate(rho, theta, zeta, e)
        call flux_jets_array(e%xu, e%xuu, e%psi1, e%psi2, e%iota, e%iota1, &
            e%pp, e%lam, jac, b, g, q, t)
        b2 = dot_product(b, b)
        status = 1
        if (.not. (b2 > 0) .or. .not. ieee_is_finite(jac)) return
        tm = 0
        tm(1, 1) = 1/b2
        tm(2:3, 2) = e%psi1*[e%iota - e%lam(2), 1 + e%lam(1)]
        tm(2:3, 3) = [dot_product(b, e%xu(:, 3)), -dot_product(b, e%xu(:, 2))]/b2
        status = 0
    end subroutine aligned_map
end module milca_ideal_flux
