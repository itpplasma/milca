!> Transport matrix of any number of species on a surface from monoenergetic responses
!! (docs/impurity-transport.md), the fast form of surface_transport: same drives, units and
!! linearised collision operator for the parallel flow (degree 1), pitch-angle scattering alone in
!! the other degrees.
!!
!! Per speed node the kinetic equation V h + nu L h = s1 A + xi r has the unknown source
!! r = nu h_1 + C_1[h_1] of the parallel momentum. Continuity at each speed leaves
!!     h_1 = c b + d g,   b^2 d_par(g/b) = P_0 part of the radial drift, <b g> = 0,
!! so that three drives, the radial drift, xi b and xi g, close the system. Their responses depend
!! on the surface, nu/v and the electric drift over v alone and are tabulated once.
!! Without electric drift the response to xi g is a density on the surface: d = A, and the
!! radial flux <g^2> times the friction is the Pfirsch-Schlueter flux.
module milca_dk_moment
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_polynomial, only: lagrange_weights, lagrange_deriv_weights
    use milca_dk_mono, only: mono_factor_t, mono_surface_point, mono_factor_rates, mono_solve, &
        mono_surface_operators, MONO_OK
    use milca_dk_ntv, only: ntv_collision_rows, NTV_OK
    use milca_dk_collop, only: collop_species_t, collop_grid_t, collop_vth, collop_qe, COLLOP_FULL
    implicit none
    private
    public :: moment_table_t, moment_table, moment_transport
    public :: moment_collisions_t, moment_collisions, moment_transport_scaled, moment_classical
    ! Parts that the derivatives in milca_dk_moment_gradient share
    public :: moment_rows_t, full_collisions, drift_force, moment_system, fluxes, interpolation_t, interpolation, &
        interpolate, raw_responses, return_flow
    integer, parameter, public :: DRIFT = 1, ALONG = 2, RETURN = 3, stencil = 4
    integer, parameter, public :: MOMENT_OK = 0, MOMENT_BAD_INPUT = 1, MOMENT_SINGULAR = 2, &
        MOMENT_OUTSIDE = 3
    real(dp), parameter :: pi = acos(-1.0_dp)

    !> Responses e_ij = <e_i g_j> of the drives (radial drift, xi b, xi g) at nu(:) and at the
    !! electric drift 0 and omega(:), both over the speed [1/m]. Stored are the smooth parts
    !!     (2, 2): y = 1 - 3 nu e_22/<b^2>, the part of the trapped particles,
    !!     (1, 2), (2, 1): e_12/y, e_21/y,
    !!     (1, 1): e_11 + 3 nu e_13 e_31/<g^2> + 3 nu e_12 e_21/(<b^2> y).
    !! The first sum removes the Pfirsch-Schlueter flux, the second the flux that the parallel
    !! viscosity drives. In a symmetric field the last entry is zero and the two before are
    !! constant, so that no error of interpolation moves net charge there.
    type :: moment_table_t
        real(dp) :: q = 0, i_over_g = 0, kappa = 0
        real(dp) :: b2 = 0, g2 = 0 !! <b^2>, <g^2>
        real(dp), allocatable :: nu(:), omega(:), response(:, :, :, :)
    end type moment_table_t

    !> Collisions per speed [1/m] of species pairs with one temperature, charge 1, density
    !! 1e20 m^-3, Coulomb logarithm 1 and 1 keV: rates of deflection
    !! nu(node, a, b) and the rows of degree 1 on species a itself, own, and on its partner,
    !! partner(node, node, a, b)
    type :: moment_collisions_t
        type(collop_grid_t) :: grid
        real(dp), allocatable :: mass(:), nu(:, :, :), own(:, :, :, :), partner(:, :, :, :), &
            d3(:), d4(:), d6(:)
    end type moment_collisions_t

    !> Collisions of a plasma: coupling of the degree 1 between all (node, species), rates of
    !! deflection (node, species) and weights of the moments in speed
    type :: moment_rows_t
        real(dp), allocatable :: momentum(:, :), nu(:, :), d3(:), d4(:), d6(:)
    end type moment_rows_t

    !> Weights of the table at one (nu, omega), derivative: d weight_omega/d omega
    type :: interpolation_t
        integer :: first = 0
        real(dp) :: weight_nu(stencil) = 0
        real(dp), allocatable :: weight_omega(:), derivative(:)
    end type interpolation_t
    real(dp), parameter :: unit_density = 1.0e20_dp, unit_energy = 1.0e3_dp*collop_qe

    interface
        subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
            import :: dp
            integer, intent(in) :: n, nrhs, lda, ldb
            real(dp), intent(inout) :: a(lda, *), b(ldb, *)
            integer, intent(out) :: ipiv(*), info
        end subroutine dgesv
    end interface
contains
    subroutine moment_table(b, nper, q, i_over_g, kappa, n_leg, nu, omega, table, status)
        !! b, nper, q, i_over_g, kappa and n_leg as in surface_transport. nu, omega: ascending and
        !! positive, at least four nu. omega may be empty: a field with one angle turns with the
        !! plasma. Eight omega per decade resolve the resonance with the parallel motion.
        !! The responses are taken as even in omega, as in a field with stellarator symmetry.
        real(dp), intent(in) :: b(:, :), q, i_over_g, kappa, nu(:), omega(:)
        integer, intent(in) :: nper, n_leg
        type(moment_table_t), intent(out) :: table
        integer, intent(out) :: status
        type(mono_factor_t) :: point
        real(dp), allocatable :: g(:), weight(:), bv(:)
        integer :: i, k, st(size(nu)*(size(omega) + 1)), m, l
        status = MOMENT_BAD_INPUT
        if (size(nu) < stencil .or. any(nu <= 0) .or. any(omega <= 0)) return
        call return_flow(b, nper, q, i_over_g, g, status)
        if (status /= MOMENT_OK) return
        table%q = q; table%i_over_g = i_over_g; table%kappa = kappa
        table%nu = nu; table%omega = omega
        bv = reshape(b, [size(b)])
        weight = 1/bv**2/sum(1/bv**2)
        table%b2 = sum(weight*bv**2); table%g2 = sum(weight*g**2)
        allocate (table%response(3, 3, size(nu), 0:size(omega)))
        st = MOMENT_BAD_INPUT
        !$omp parallel do schedule(dynamic, 1) default(shared) private(m, i, k, l, point)
        do m = 1, size(st)
            i = mod(m - 1, size(nu)) + 1; k = (m - 1)/size(nu)
            if (k == 0) then
                call mono_surface_point(b, nper, q, i_over_g, kappa, n_leg, point, st(m))
            else
                call mono_surface_point(b, nper, q, i_over_g, kappa, n_leg, point, st(m), omega(k))
            end if
            if (st(m) /= MONO_OK) cycle
            call mono_factor_rates(point, [(nu(i)*l*(l + 1)/2, l=0, point%lmax)], st(m))
            if (st(m) == MONO_OK) call respond(point, nu(i), table, g, table%response(:, :, i, k), &
                st(m))
        end do
        !$omp end parallel do
        status = merge(MOMENT_OK, MOMENT_SINGULAR, all(st == MONO_OK))
    end subroutine moment_table

    subroutine respond(point, nu, table, g, response, status)
        type(mono_factor_t), intent(in) :: point
        real(dp), intent(in) :: nu, g(:)
        type(moment_table_t), intent(in) :: table
        real(dp), intent(out) :: response(3, 3)
        integer, intent(out) :: status
        real(dp), allocatable :: h(:, :, :)
        call raw_responses(point, g, h, response, status)
        if (status /= MONO_OK) return
        if (table%g2 > 0) response(DRIFT, DRIFT) = response(DRIFT, DRIFT) &
            + 3*nu/table%g2*response(DRIFT, RETURN)*response(RETURN, DRIFT)
        response(ALONG, ALONG) = 1 - 3*nu/table%b2*response(ALONG, ALONG)
        associate (trapped => response(ALONG, ALONG))
            if (.not. abs(trapped) > 0) return
            response(DRIFT, DRIFT) = response(DRIFT, DRIFT) &
                + 3*nu/(table%b2*trapped)*response(DRIFT, ALONG)*response(ALONG, DRIFT)
            response(DRIFT, ALONG) = response(DRIFT, ALONG)/trapped
            response(ALONG, DRIFT) = response(ALONG, DRIFT)/trapped
        end associate
    end subroutine respond

    subroutine raw_responses(point, g, h, response, status)
        !! Solutions h of the three drives on a factorised surface and e_ij = <e_i h_j>
        type(mono_factor_t), intent(in) :: point
        real(dp), intent(in) :: g(:)
        real(dp), allocatable, intent(out) :: h(:, :, :)
        real(dp), intent(out) :: response(3, 3)
        integer, intent(out) :: status
        real(dp) :: drive(point%n, 0:point%lmax, 3), mu(3)
        integer :: i, j, l
        drive = 0; response = 0
        drive(:, 0, DRIFT) = point%p%drift0; drive(:, 2, DRIFT) = point%p%drift2
        drive(:, 1, ALONG) = point%p%drive_e
        drive(:, 1, RETURN) = g
        call mono_solve(point, drive, [0.0_dp, 0.0_dp, 0.0_dp], h, mu, status)
        if (status /= MONO_OK) return
        do j = 1, 3
            do i = 1, 3
                do l = 0, 2
                    response(i, j) = response(i, j) &
                        + sum(point%p%weight*drive(:, l, i)*h(:, l, j))/(2*l + 1)
                end do
            end do
        end do
    end subroutine raw_responses

    subroutine return_flow(b, nper, q, i_over_g, g, status)
        !! g with b^2 d_par(g/b) = -2 (d_drift b)/b and <b g> = 0
        real(dp), intent(in) :: b(:, :), q, i_over_g
        integer, intent(in) :: nper
        real(dp), allocatable, intent(out) :: g(:)
        integer, intent(out) :: status
        real(dp), allocatable :: d(:, :), along(:), across(:), system(:, :), rhs(:, :), bv(:)
        integer, allocatable :: pivot(:)
        integer :: n
        status = MOMENT_BAD_INPUT
        call mono_surface_operators(b, nper, q, i_over_g, d, along, across, status)
        if (status /= MONO_OK) return
        n = size(b); bv = reshape(b, [n])
        ! The border takes the constant out of the null space. <b g> is the plain sum of g/b
        allocate (system(n + 1, n + 1), rhs(n + 1, 1), pivot(n + 1))
        system = 1; system(:n, :n) = d; system(n + 1, n + 1) = 0
        rhs(:n, 1) = -2*across/bv**3; rhs(n + 1, 1) = 0
        call dgesv(n + 1, 1, system, n + 1, pivot, rhs, n + 1, status)
        g = bv*rhs(:n, 1)
        status = merge(MOMENT_OK, MOMENT_SINGULAR, status == 0)
    end subroutine return_flow

    subroutine moment_transport(table, species, lnlambda, grid, d, status, electric_rate, geometric)
        !! d and electric_rate as in surface_transport. geometric: <|grad psi|^2/b^2>/(G q)^2
        !! adds the classical flux, the friction between the diamagnetic flows across the field,
        !! which has the form of the Pfirsch-Schlueter flux.
        type(moment_table_t), intent(in) :: table
        type(collop_species_t), intent(in) :: species(:)
        real(dp), intent(in) :: lnlambda(:, :)
        type(collop_grid_t), intent(in) :: grid
        real(dp), intent(out) :: d(:, :, :, :)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: electric_rate, geometric
        type(moment_rows_t) :: c
        d = 0
        status = MOMENT_BAD_INPUT
        if (any(shape(d) /= [size(species), size(species), 3, 3])) return
        call full_collisions(species, lnlambda, grid, c, status)
        if (status /= MOMENT_OK) return
        call solve(table, species, grid, c%momentum, c%nu, c%d3, c%d4, c%d6, d, status, &
            electric_rate, geometric)
    end subroutine moment_transport

    subroutine full_collisions(species, lnlambda, grid, self, status)
        !! For species of any temperatures
        type(collop_species_t), intent(in) :: species(:)
        real(dp), intent(in) :: lnlambda(:, :)
        type(collop_grid_t), intent(in) :: grid
        type(moment_rows_t), intent(out) :: self
        integer, intent(out) :: status
        real(dp), allocatable :: rows(:, :, :, :, :), ratio(:, :), vt(:), tz(:)
        integer :: ns, nx, a, c, k
        status = MOMENT_BAD_INPUT
        ! Scattering couples its speeds, which a monoenergetic table cannot hold
        if (grid%gauss) return
        ns = size(species)
        call ntv_collision_rows(species, lnlambda, grid, COLLOP_FULL, 2, rows, ratio, &
            self%d3, self%d4, self%d6, vt, tz, status, nu=self%nu)
        if (status /= NTV_OK) then
            status = MOMENT_BAD_INPUT
            return
        end if
        nx = size(self%d3)
        allocate (self%momentum(nx*ns, nx*ns))
        do a = 1, ns
            do k = 1, nx
                do c = 1, ns
                    self%momentum((a - 1)*nx + k, (c - 1)*nx + 1:c*nx) = &
                        rows(k, :, a, c, 1)/ratio(k, a)
                end do
            end do
        end do
        status = MOMENT_OK
    end subroutine full_collisions

    subroutine moment_collisions(mass, grid, self, status)
        !! The part of moment_transport_scaled that depends on the masses [kg] alone
        real(dp), intent(in) :: mass(:)
        type(collop_grid_t), intent(in) :: grid
        type(moment_collisions_t), intent(out) :: self
        integer, intent(out) :: status
        real(dp), allocatable :: rows(:, :, :, :, :), ratio(:, :), vt(:), tz(:), nu(:, :)
        real(dp) :: only(size(mass), size(mass))
        integer :: ns, nx, a, c, k
        status = MOMENT_BAD_INPUT
        if (grid%gauss) return
        ns = size(mass); nx = grid%n - 1
        self%grid = grid; self%mass = mass
        allocate (self%nu(nx, ns, ns), self%own(nx, nx, ns, ns), self%partner(nx, nx, ns, ns))
        do c = 1, ns
            do a = 1, ns
                only = 0; only(a, c) = 1
                call ntv_collision_rows([(collop_species_t(mass(k), 1.0_dp, unit_density, &
                    unit_energy), k=1, ns)], only, grid, COLLOP_FULL, 2, rows, ratio, self%d3, &
                    self%d4, self%d6, vt, tz, status, nu=nu)
                if (status /= NTV_OK) then
                    status = MOMENT_BAD_INPUT
                    return
                end if
                self%nu(:, a, c) = nu(:, a)
                do k = 1, nx
                    self%own(k, :, a, c) = rows(k, :, a, a, 1)/ratio(k, a)
                    self%partner(k, :, a, c) = merge(0.0_dp, 1.0_dp, a == c) &
                        *rows(k, :, a, c, 1)/ratio(k, a)
                end do
            end do
        end do
        status = MOMENT_OK
    end subroutine moment_collisions

    subroutine moment_transport_scaled(table, collisions, species, lnlambda, d, status, &
            electric_rate, geometric)
        !! moment_transport for species of one temperature with the masses of collisions, in 1 ms
        type(moment_table_t), intent(in) :: table
        type(moment_collisions_t), intent(in) :: collisions
        type(collop_species_t), intent(in) :: species(:)
        real(dp), intent(in) :: lnlambda(:, :)
        real(dp), intent(out) :: d(:, :, :, :)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: electric_rate, geometric
        real(dp), allocatable :: momentum(:, :), nu(:, :)
        d = 0
        call scaled_collisions(collisions, species, lnlambda, momentum, nu, status)
        if (status /= MOMENT_OK) return
        call solve(table, species, collisions%grid, momentum, nu, collisions%d3, collisions%d4, &
            collisions%d6, d, status, electric_rate, geometric)
    end subroutine moment_transport_scaled

    subroutine moment_classical(q, kappa, collisions, species, lnlambda, geometric, d, status)
        !! Adds the classical flux to d of any solver of the drift-kinetic equation, which does not
        !! contain it. Arguments as in moment_transport_scaled
        real(dp), intent(in) :: q, kappa, lnlambda(:, :), geometric
        type(moment_collisions_t), intent(in) :: collisions
        type(collop_species_t), intent(in) :: species(:)
        real(dp), intent(inout) :: d(:, :, :, :)
        integer, intent(out) :: status
        real(dp), allocatable :: momentum(:, :), nu(:, :)
        call scaled_collisions(collisions, species, lnlambda, momentum, nu, status)
        if (status == MOMENT_OK) call add_classical(q, kappa, species, collisions%grid, momentum, &
            collisions%d4, collisions%d6, geometric, d)
    end subroutine moment_classical

    pure function drift_force(q, kappa, species, grid) result(force)
        !! Amplitude of the radial drift at (node, species) for the drives of density, temperature
        !! and parallel field of every species
        real(dp), intent(in) :: q, kappa
        type(collop_species_t), intent(in) :: species(:)
        type(collop_grid_t), intent(in) :: grid
        real(dp), allocatable :: force(:, :)
        integer :: a, k, m, nx
        nx = grid%n - 1
        allocate (force(nx*size(species), 3*size(species)), source=0.0_dp)
        do a = 1, size(species)
            do k = 1, nx
                m = (a - 1)*nx + k
                force(m, 3*a - 2) = -2*species(a)%t/(species(a)%z*collop_qe)*grid%x(k + 1) &
                    /(collop_vth(species(a))*kappa*q)
                force(m, 3*a - 1) = force(m, 3*a - 2)*grid%x(k + 1)**2
            end do
        end do
    end function drift_force

    subroutine add_classical(q, kappa, species, grid, momentum, d4, d6, geometric, d)
        real(dp), intent(in) :: q, kappa, momentum(:, :), d4(:), d6(:), geometric
        type(collop_species_t), intent(in) :: species(:)
        type(collop_grid_t), intent(in) :: grid
        real(dp), intent(inout) :: d(:, :, :, :)
        real(dp), allocatable :: friction(:, :)
        integer :: a, c, j, nx
        nx = size(d4)
        friction = matmul(momentum, drift_force(q, kappa, species, grid))
        do c = 1, size(species)
            do j = 1, 3
                do a = 1, size(species)
                    associate (f => 4*species(a)%t/(species(a)%z*collop_qe*sqrt(pi)*kappa*q) &
                            *geometric/3*friction((a - 1)*nx + 1:a*nx, 3*(c - 1) + j))
                        d(a, c, 1, j) = d(a, c, 1, j) + dot_product(d4, f)
                        d(a, c, 2, j) = d(a, c, 2, j) + dot_product(d6, f)
                    end associate
                end do
            end do
        end do
    end subroutine add_classical

    subroutine scaled_collisions(collisions, species, lnlambda, momentum, nu, status)
        type(moment_collisions_t), intent(in) :: collisions
        type(collop_species_t), intent(in) :: species(:)
        real(dp), intent(in) :: lnlambda(:, :)
        real(dp), allocatable, intent(out) :: momentum(:, :), nu(:, :)
        integer, intent(out) :: status
        real(dp) :: scale
        integer :: ns, nx, a, c, ia, ic
        ns = size(species)
        status = MOMENT_BAD_INPUT
        if (size(collisions%mass) /= ns) return
        if (any(abs(species%m/collisions%mass - 1) > 1.0e-12_dp)) return
        if (any(abs(species%t/species(1)%t - 1) > 1.0e-12_dp)) return
        nx = size(collisions%d3)
        allocate (momentum(nx*ns, nx*ns), nu(nx, ns), source=0.0_dp)
        do a = 1, ns
            ia = (a - 1)*nx
            do c = 1, ns
                ic = (c - 1)*nx
                scale = species(c)%n/unit_density*(species(a)%z*species(c)%z)**2*lnlambda(a, c) &
                    *(unit_energy/species(a)%t)**2
                nu(:, a) = nu(:, a) + scale*collisions%nu(:, a, c)
                momentum(ia + 1:ia + nx, ia + 1:ia + nx) = &
                    momentum(ia + 1:ia + nx, ia + 1:ia + nx) &
                    + scale*collisions%own(:, :, a, c)
                ! The unknown of the partner is relative to its own Maxwellian
                momentum(ia + 1:ia + nx, ic + 1:ic + nx) = &
                    momentum(ia + 1:ia + nx, ic + 1:ic + nx) &
                    + scale*collisions%partner(:, :, a, c)
            end do
        end do
        status = MOMENT_OK
    end subroutine scaled_collisions

    subroutine solve(table, species, grid, momentum, nu, d3, d4, d6, d, status, electric_rate, &
            geometric)
        !! momentum: collision rows of degree 1 over (node, species), node fastest, nu: rate of
        !! deflection, both over the speed [1/m]. d3, d4, d6: moments of the speed nodes
        type(moment_table_t), intent(in) :: table
        type(collop_species_t), intent(in) :: species(:)
        type(collop_grid_t), intent(in) :: grid
        real(dp), intent(in) :: momentum(:, :), nu(:, :), d3(:), d4(:), d6(:)
        real(dp), intent(out) :: d(:, :, :, :)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: electric_rate, geometric
        real(dp) :: rate
        real(dp), allocatable :: system(:, :), x(:, :), force(:, :), e(:, :, :)
        integer, allocatable :: pivot(:)
        type(interpolation_t) :: at
        integer :: nx, nm, a, k, m, info
        nx = size(d3); nm = nx*size(species)
        d = 0; rate = 0
        if (present(electric_rate)) rate = abs(electric_rate)
        allocate (e(3, 3, nm), pivot(2*nm))
        force = drift_force(table%q, table%kappa, species, grid)
        do a = 1, size(species)
            do k = 1, nx
                m = (a - 1)*nx + k
                call interpolation(table, nu(k, a), rate/(collop_vth(species(a))*grid%x(k + 1)), &
                    at, status)
                if (status /= MOMENT_OK) return
                e(:, :, m) = interpolate(table, nu(k, a), at)
            end do
        end do
        call moment_system(table, momentum, nu, force, e, system, x)
        call dgesv(2*nm, size(x, 2), system, 2*nm, pivot, x, 2*nm, info)
        status = MOMENT_SINGULAR
        if (info /= 0) return
        call fluxes(table, species, momentum, nu, force, e, x, d3, d4, d6, d)
        if (present(geometric)) call add_classical(table%q, table%kappa, species, grid, momentum, &
            d4, d6, geometric, d)
        status = MOMENT_OK
    end subroutine solve

    subroutine moment_system(table, momentum, nu, force, e, system, x)
        !! Matrix and right-hand sides x of the flow for responses e at every (node, species)
        type(moment_table_t), intent(in) :: table
        real(dp), intent(in) :: momentum(:, :), nu(:, :), force(:, :), e(:, :, :)
        real(dp), allocatable, intent(out) :: system(:, :), x(:, :)
        real(dp) :: fg
        integer :: ns, nx, nm, a, k, m
        nx = size(nu, 1); ns = size(nu, 2); nm = nx*ns
        allocate (system(2*nm, 2*nm), x(2*nm, 3*ns))
        fg = 0
        if (table%g2 > 0) fg = 3/table%g2
        ! Unknowns c and d of h_1 = c b + d g. nu c joins the diagonal through the trapped part
        system = 0; x = 0
        do a = 1, ns
            do k = 1, nx
                m = (a - 1)*nx + k
                associate (r => e(:, :, m), free => 1 - e(ALONG, ALONG, m), &
                        fb => 3/table%b2)
                    system(m, :nm) = -free/nu(k, a)*momentum(m, :)
                    system(m, m) = system(m, m) + e(ALONG, ALONG, m)
                    system(m, nm + 1:) = -fb*r(ALONG, RETURN)*momentum(m, :)
                    system(m, nm + m) = system(m, nm + m) - fb*r(ALONG, RETURN)*nu(k, a)
                    system(nm + m, :nm) = -fg*r(RETURN, ALONG)*momentum(m, :)
                    system(nm + m, m) = system(nm + m, m) - fg*r(RETURN, ALONG)*nu(k, a)
                    system(nm + m, nm + 1:) = -fg*r(RETURN, RETURN)*momentum(m, :)
                    system(nm + m, nm + m) = system(nm + m, nm + m) + 1 &
                        - fg*r(RETURN, RETURN)*nu(k, a)
                    x(m, :) = fb*r(ALONG, DRIFT)*force(m, :)
                    x(nm + m, :) = fg*r(RETURN, DRIFT)*force(m, :)
                    ! The parallel electric field drives xi b
                    x(m, 3*a) = free/nu(k, a)
                    x(nm + m, 3*a) = fg*r(RETURN, ALONG)
                end associate
            end do
        end do
    end subroutine moment_system

    subroutine fluxes(table, species, momentum, nu, force, e, x, d3, d4, d6, d)
        !! Transport matrix d from the flow x of every drive
        type(moment_table_t), intent(in) :: table
        type(collop_species_t), intent(in) :: species(:)
        real(dp), intent(in) :: momentum(:, :), nu(:, :), force(:, :), e(:, :, :), x(:, :), &
            d3(:), d4(:), d6(:)
        real(dp), intent(out) :: d(:, :, :, :)
        real(dp), allocatable :: source(:, :)
        real(dp) :: vt(size(species)), tz(size(species)), radial, fg
        integer :: ns, nx, nm, a, c, k, m, j, col
        ns = size(species); nx = size(d3); nm = nx*ns
        do a = 1, ns
            vt(a) = collop_vth(species(a)); tz(a) = species(a)%t/(species(a)%z*collop_qe)
        end do
        fg = 0
        if (table%g2 > 0) fg = 3/table%g2
        allocate (source(2*nm, 3*ns))
        source(:nm, :) = matmul(momentum, x(:nm, :))
        source(nm + 1:, :) = matmul(momentum, x(nm + 1:, :))
        d = 0
        do c = 1, ns
            do j = 1, 3
                col = 3*(c - 1) + j
                do a = 1, ns
                    do k = 1, nx
                        m = (a - 1)*nx + k
                        associate (r => e(:, :, m), along_b => source(m, col) + nu(k, a)*x(m, col) &
                                + merge(1.0_dp, 0.0_dp, col == 3*a))
                            ! The entry (1, 1) holds nu times the return flow of its own force
                            radial = r(DRIFT, DRIFT)*force(m, col) + r(DRIFT, ALONG)*along_b &
                                + r(DRIFT, RETURN)*(source(nm + m, col) + nu(k, a)*(x(nm + m, col) &
                                - fg*r(RETURN, DRIFT)*force(m, col)))
                            radial = -4*tz(a)/(sqrt(pi)*table%kappa*table%q)*radial
                            d(a, c, 1, j) = d(a, c, 1, j) + d4(k)*radial
                            d(a, c, 2, j) = d(a, c, 2, j) + d6(k)*radial
                            d(a, c, 3, j) = d(a, c, 3, j) &
                                + 2*vt(a)/(3*sqrt(pi))*d3(k)*table%b2*x(m, col)
                        end associate
                    end do
                end do
            end do
        end do
    end subroutine fluxes

    pure subroutine interpolation(table, nu, omega, at, status)
        !! Cubic in ln nu and ln omega, even in omega below the first one
        type(moment_table_t), intent(in) :: table
        real(dp), intent(in) :: nu, omega
        type(interpolation_t), intent(out) :: at
        integer, intent(out) :: status
        integer :: j, last
        status = MOMENT_OUTSIDE
        last = size(table%omega)
        allocate (at%weight_omega(0:last), at%derivative(0:last), source=0.0_dp)
        if (nu < table%nu(1) .or. nu > table%nu(size(table%nu))) return
        if (last == 0) then
            at%weight_omega(0) = 1
        else if (omega <= table%omega(1)) then
            at%weight_omega(1) = (omega/table%omega(1))**2
            at%weight_omega(0) = 1 - at%weight_omega(1)
            at%derivative(1) = 2*omega/table%omega(1)**2
            at%derivative(0) = -at%derivative(1)
        else
            if (omega > table%omega(last) .or. last < stencil) return
            j = first(table%omega, omega)
            associate (grid => log(table%omega(j:j + stencil - 1)))
                call lagrange_weights(stencil, log(omega), grid, &
                    at%weight_omega(j:j + stencil - 1))
                call lagrange_deriv_weights(stencil, log(omega), grid, &
                    at%derivative(j:j + stencil - 1))
            end associate
            at%derivative = at%derivative/omega
        end if
        at%first = first(table%nu, nu)
        call lagrange_weights(stencil, log(nu), log(table%nu(at%first:at%first + stencil - 1)), &
            at%weight_nu)
        status = MOMENT_OK
    contains
        pure integer function first(grid, at)
            real(dp), intent(in) :: grid(:), at
            first = min(max(count(grid < at) - 1, 1), size(grid) - stencil + 1)
        end function first
    end subroutine interpolation

    pure function interpolate(table, nu, at) result(e)
        !! Responses e_ij with (1, 1) without its Pfirsch-Schlueter part and (2, 2) replaced by y
        type(moment_table_t), intent(in) :: table
        real(dp), intent(in) :: nu
        type(interpolation_t), intent(in) :: at
        real(dp) :: e(3, 3)
        integer :: j, k
        e = 0
        do j = 0, size(table%omega)
            if (at%weight_omega(j) == 0) cycle
            do k = 1, stencil
                e = e + at%weight_omega(j)*at%weight_nu(k)*table%response(:, :, at%first + k - 1, j)
            end do
        end do
        associate (trapped => e(ALONG, ALONG))
            e(DRIFT, DRIFT) = e(DRIFT, DRIFT) &
                - 3*nu*trapped/table%b2*e(DRIFT, ALONG)*e(ALONG, DRIFT)
            e(DRIFT, ALONG) = e(DRIFT, ALONG)*trapped
            e(ALONG, DRIFT) = e(ALONG, DRIFT)*trapped
        end associate
    end function interpolate
end module milca_dk_moment
