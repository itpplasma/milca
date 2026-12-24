module milca_vacuum_family
    ! Vacuum outside the plasma edge for one mode family, up to infinity or to an
    ! ideal wall (docs/stability-flux-coordinates.md, free edge). The perturbed
    ! vacuum field is grad Phi. The edge displacement sets its normal component,
    !   sqrt(g) B1^rho = sqrt(g) B.grad xi^rho,
    ! and the vacuum adds 2 delta W_V = int |B1|^2/mu dV = -(1/mu) oint Phi
    ! dPhi/dn dS to the energy, a Hermitian form in the edge displacement. In the
    ! family n = 0 mod nfp the field also contains the fields that link the torus.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortfem_toroidal_nystrom, only: toroidal_nystrom_t, toroidal_nystrom_build, &
        toroidal_nystrom_family_neumann, toroidal_nystrom_family_annulus, &
        toroidal_nystrom_surface_gradient, TNYS_OK
    use milca_flux_chart, only: flux_point_t, flux_equilibrium_t
    use milca_ideal_flux_leaves, only: flux_jets_array
    use milca_thin_wall, only: thin_wall_family
    use milca_coil_circuits, only: coil_circuits_t, coil_family
    use fortnum_blas, only: fortnum_zgemm
    use fortnum_lapack_syev, only: fortnum_zhegv
    implicit none
    private
    public :: vacuum_matrix
contains
    subroutine vacuum_matrix(equilibrium, nfp, m, n, nt, np, mu, aligned, matrix, &
            asymmetry, status, wall, flux, conductance, coupling, decay, surface, kept, circuits)
        ! matrix(h1, h2) = 2 delta W_V per field period for the edge values of
        ! D^rho, or of B^2 D^rho for the aligned unknowns, of the harmonics
        ! exp(i(m theta + n zeta)), the integral of flux_assemble. nt x np
        ! points per period. asymmetry: largest deviation from a Hermitian
        ! matrix over the largest entry, an estimate of its error.
        ! The family n = 0 mod nfp is rejected with flux or conductance.
        ! wall > 1: ideal wall, the edge with the distance of each point from the
        ! mean over theta of R and Z at its zeta multiplied by wall. A wall closer
        ! than a twentieth of the grid spacing is rejected.
        ! surface(3, nt*np): the wall as points in place of wall, on nt poloidal times
        ! np toroidal points of one period in uniform angles of any choice. It has to
        ! enclose the edge.
        ! flux: the harmonics of sqrt(g) B1^rho follow those of the unknown, for
        ! the field of the vector potential of a resistive plasma.
        ! conductance > 0: the wall is thin with mu0 times conductivity times
        ! thickness = conductance, vacuum on both sides. For fields growing as
        ! exp(lambda t) the energy is
        !   matrix - sum_j coupling(:, j) coupling(:, j)^H/(lambda + decay(j))
        ! with the matrix of the ideal wall and the decay rates of the wall
        ! currents around an immobile ideal plasma (docs/stability-flux-coordinates.md,
        ! resistive wall).
        ! kept(nt, np): the wall has metal in these cells of its grid only, the same in
        ! each period. Its currents are then those of a triangulated wall
        ! (milca_thin_wall). The family n = 0 mod nfp is rejected.
        ! circuits: shorted coils outside the edge, with or without a wall, their resistance
        ! per length in units of mu. They carry the currents of the wall in coupling and
        ! decay. Wall and coils are both ideal or both resistive.
        class(flux_equilibrium_t), intent(in) :: equilibrium
        integer, intent(in) :: nfp, m(:), n(:), nt, np
        real(dp), intent(in) :: mu
        logical, intent(in) :: aligned
        complex(dp), allocatable, intent(out) :: matrix(:, :)
        real(dp), intent(out) :: asymmetry
        integer, intent(out) :: status
        real(dp), intent(in), optional :: wall
        logical, intent(in), optional :: flux
        real(dp), intent(in), optional :: conductance
        complex(dp), allocatable, intent(out), optional :: coupling(:, :)
        real(dp), allocatable, intent(out), optional :: decay(:)
        real(dp), intent(in), optional :: surface(:, :)
        logical, intent(in), optional :: kept(:, :)
        type(coil_circuits_t), intent(in), optional :: circuits
        real(dp), parameter :: twopi = 2*acos(-1.0_dp)
        type(toroidal_nystrom_t) :: op, op_wall
        type(flux_point_t) :: e
        real(dp), allocatable :: x(:, :), w(:, :), wt(:, :), wz(:, :), bt(:, :), bz(:, :), &
            field(:, :)
        complex(dp), allocatable :: g(:, :), phi(:, :), phi_wall(:, :), g_wall(:, :), &
            current(:, :), energy(:, :)
        complex(dp) :: wave
        real(dp) :: jac, b(3), gb(3, 3), q(3), t(12, 12), theta, zeta, orient, skew
        integer :: i, j, k, h, info, columns, fields
        logical :: linked, walled, open, resistive
        status = 1; asymmetry = huge(1.0_dp)
        if (size(m) < 1 .or. size(n) /= size(m) .or. nfp < 1 .or. .not. mu > 0) return
        if (any(modulo(n - n(1), nfp) /= 0)) return
        linked = modulo(n(1), nfp) == 0
        walled = present(wall) .or. present(surface)
        if (present(wall) .and. present(surface)) return
        if (present(kept) .and. .not. walled) return
        open = present(kept) .or. present(circuits)
        if (open .and. linked) return
        resistive = present(conductance)
        if (present(circuits)) then
            if (walled .and. (resistive .neqv. circuits%resistance > 0)) return
            resistive = circuits%resistance > 0
        end if
        if (nt <= 2*maxval(abs(m)) .or. np*nfp <= 2*maxval(abs(n))) return
        allocate (x(3, nt*np), w(nt, np), bt(nt, np), bz(nt, np), field(3, nt*np))
        columns = size(m)
        if (present(flux)) columns = merge(2, 1, flux)*size(m)
        fields = columns
        if (linked .and. (resistive .or. columns > size(m))) return
        if (resistive) then
            if (.not. (present(coupling) .and. present(decay))) return
            if (.not. (walled .or. present(circuits))) return
            if (present(conductance)) then
                if (.not. (walled .and. conductance > 0)) return
            end if
            if (.not. open) fields = columns + (2*(nt/3) + 1)*(2*(np/3) + 1)
        end if
        allocate (g(nt*np, fields), phi(nt*np, fields))
        g = 0
        orient = 0
        do j = 1, np
            do i = 1, nt
                theta = twopi*(i - 1)/nt; zeta = twopi*(j - 1)/(nfp*np)
                call equilibrium%evaluate(1.0_dp, theta, zeta, e)
                call flux_jets_array(e%xu, e%xuu, e%psi1, e%psi2, e%iota, e%iota1, &
                    e%pp, e%lam, jac, b, gb, q, t)
                x(:, i + (j - 1)*nt) = e%x
                field(:, i + (j - 1)*nt) = b*jac
                ! xi^rho = w times the unknown; sqrt(g) B^theta, sqrt(g) B^zeta
                w(i, j) = 1/jac
                if (aligned) w(i, j) = w(i, j)/dot_product(b, b)
                bt(i, j) = e%psi1*(e%iota - e%lam(2)); bz(i, j) = e%psi1*(1 + e%lam(1))
                if (orient*jac < 0) return
                orient = sign(1.0_dp, jac)
            end do
        end do
        call toroidal_nystrom_build(op, x, nt, np, nfp, info, family=n(1))
        if (info /= TNYS_OK) return
        wt = matmul(op%dt, w); wz = nfp*transpose(matmul(op%dzp, transpose(w)))
        do h = 1, size(m)
            do j = 1, np
                do i = 1, nt
                    k = i + (j - 1)*nt
                    wave = exp(cmplx(0, twopi*(m(h)*(i - 1)/real(nt, dp) &
                        + n(h)*(j - 1)/real(nfp*np, dp)), dp))
                    ! dPhi/dn for the normal out of the plasma
                    g(k, h) = orient*wave/op%jac(k)*( &
                        bt(i, j)*cmplx(wt(i, j), m(h)*w(i, j), dp) &
                        + bz(i, j)*cmplx(wz(i, j), n(h)*w(i, j), dp))
                    if (columns > size(m)) g(k, size(m) + h) = orient*wave/op%jac(k)
                end do
            end do
        end do
        if (walled) then
            if (present(surface)) then
                if (size(surface, 1) /= 3 .or. size(surface, 2) /= nt*np) return
                call toroidal_nystrom_build(op_wall, surface, nt, np, nfp, info, family=n(1))
                if (info /= TNYS_OK) return
                if (.not. encloses(op_wall, nfp, x)) return
            else
                if (.not. wall > 1) return
                call toroidal_nystrom_build(op_wall, wall_points(x, nt, np, wall), nt, np, &
                    nfp, info, family=n(1))
                if (info /= TNYS_OK) return
            end if
        end if
        if (walled .and. .not. open) then
            ! dPhi/dn = 0 on an ideal wall, the harmonics of its flux on a resistive one
            allocate (phi_wall(nt*np, fields), g_wall(nt*np, fields))
            g_wall = 0
            if (present(conductance)) call wall_flux()
            call toroidal_nystrom_family_annulus(op, op_wall, g, g_wall, phi, phi_wall, info)
        else
            call toroidal_nystrom_family_neumann(op, g, phi, info)
        end if
        if (info /= TNYS_OK) return
        do h = 1, columns
            g(:, h) = g(:, h)*op%jac
        end do
        g = g(:, :columns)
        if (present(conductance) .and. .not. open) then
            call wall_modes()
            if (info /= 0) return
        end if
        matrix = -op%ht*op%hz/mu*overlap(g, phi(:, :columns))
        asymmetry = maxval(abs(matrix - conjg(transpose(matrix))))/maxval(abs(matrix))
        matrix = (matrix + conjg(transpose(matrix)))/2
        if (open) then
            call open_wall()
            if (info /= 0) return
        end if
        if (linked) then
            do h = 1, size(m)
                do j = 1, np
                    do i = 1, nt
                        g(i + (j - 1)*nt, h) = w(i, j)*exp(cmplx(0, &
                            twopi*(m(h)*(i - 1)/real(nt, dp) &
                            + n(h)*(j - 1)/real(nfp*np, dp)), dp))
                    end do
                end do
            end do
            allocate (energy(columns, columns))
            if (walled) then
                call linking_energy(equilibrium, op, g, field, energy, skew, info, op_wall)
            else
                call linking_energy(equilibrium, op, g, field, energy, skew, info)
            end if
            if (info /= TNYS_OK) return
            matrix = matrix + energy/mu
            asymmetry = max(asymmetry, skew)
        end if
        ! The added terms are Hermitian up to rounding only, which the sparse
        ! factorization rejects.
        matrix = (matrix + conjg(transpose(matrix)))/2
        status = 0
    contains
        subroutine wall_flux()
            ! dPhi/dn = exp(i(m theta + n zeta))/jac for |m| <= nt/3, n within np/3
            ! periods of n(1), and i m, i n times the wave for wall_modes.
            integer :: mw, nw, at
            allocate (current(3*nt*np, fields - columns))
            at = 0
            do nw = -(np/3), np/3
                do mw = -(nt/3), nt/3
                    at = at + 1
                    do j = 1, np
                        do i = 1, nt
                            k = i + (j - 1)*nt
                            wave = exp(cmplx(0, twopi*(mw*(i - 1)/real(nt, dp) &
                                + (n(1) + nw*nfp)*(j - 1)/real(nfp*np, dp)), dp))
                            g_wall(k, columns + at) = wave/op_wall%jac(k)
                            ! |grad kappa|^2 jac = |x_zeta kappa_theta
                            ! - x_theta kappa_zeta|^2/jac
                            current(3*k - 2:3*k, at) = cmplx(0, 1, dp)*wave &
                                /sqrt(op_wall%jac(k))*(mw*op_wall%xz(:, k) &
                                - (n(1) + nw*nfp)*op_wall%xt(:, k))
                        end do
                    end do
                end do
            end do
        end subroutine wall_flux

        subroutine wall_modes()
            ! Flux b and current function c on the wall: lambda area b = R c/s,
            ! with R the form of |grad c|^2 and s the conductance, and
            ! mu0 c = Phi_outside - Phi_inside.
            complex(dp), allocatable :: outside(:, :), resistance(:, :), copy(:, :), &
                jump(:, :), work(:)
            real(dp), allocatable :: rate(:), rwork(:)
            real(dp) :: element, area, scale
            integer :: nw
            nw = fields - columns
            element = op%ht*op%hz; area = twopi**2/nfp
            allocate (outside(nt*np, nw), rate(nw), rwork(3*nw), work(33*nw))
            call toroidal_nystrom_family_neumann(op_wall, g_wall(:, columns + 1:), &
                outside, info)
            if (info /= TNYS_OK) return
            do k = 1, nt*np
                g_wall(k, :) = g_wall(k, :)*op_wall%jac(k)
            end do
            jump = element*overlap(g_wall(:, columns + 1:), phi_wall(:, columns + 1:) - outside)
            jump = (jump + conjg(transpose(jump)))/2
            resistance = element*overlap(current, current)
            copy = resistance
            ! jump R z = area^2 conductance decay z, z^H R z = 1
            call fortnum_zhegv(2, 'V', 'U', nw, jump, nw, copy, nw, rate, work, size(work), &
                rwork, info)
            if (info /= 0) return
            coupling = matmul(matmul(element*overlap(g, phi(:, columns + 1:)), &
                resistance), jump)/(area*sqrt(mu*conductance))
            decay = rate/(area**2*conductance)
            ! Wall modes that the edge does not excite, to well below the asymmetry.
            scale = maxval(sum(abs(coupling)**2, 1)/decay)
            call keep(sum(abs(coupling)**2, 1)/decay > 1e-10_dp*scale)
        end subroutine wall_modes

        subroutine open_wall()
            ! Wall and coil currents I with the inductance L_p next to the immobile plasma, the
            ! resistance R and the flux P x of the field of the edge, both per period:
            !   lambda (L_p I + P x) + R I = 0
            ! adds x^H P^H L_p^(-1) P x for lambda -> infinity. B_j is the field of a
            ! unit current without the plasma, equal to grad Phi_j at the edge, and chi_j
            ! that of the edge currents it drives. Green's theorem outside the plasma
            ! gives the flux of an outer field grad chi through the current j,
            !   -(1/mu) oint (chi dPhi_j/dn - Phi_j dchi/dn) dS.
            complex(dp), allocatable :: inductance(:, :), resistance(:, :), source(:, :, :), &
                normal(:, :), reaction(:, :), potential(:, :), waves(:, :), amplitudes(:, :), &
                along(:, :), flux_edge(:, :), work(:)
            real(dp), allocatable :: rate(:), rwork(:)
            real(dp) :: element, scale, skewness
            integer :: nw, mw, nh, at, modes
            call conductors(inductance, resistance, source)
            if (info /= 0) return
            nw = size(inductance, 1)
            element = op%ht*op%hz
            allocate (normal(nt*np, nw), reaction(nt*np, nw))
            do k = 1, nt*np
                normal(k, :) = matmul(op%normal(:, k), source(:, :, k))
            end do
            call toroidal_nystrom_family_neumann(op, -normal, reaction, info)
            if (info /= TNYS_OK) return
            ! Phi_j from its derivatives along the edge
            modes = (2*(nt/3) + 1)*(2*(np/3) + 1)
            allocate (waves(nt*np, modes), amplitudes(modes, nw), along(modes, 2))
            at = 0
            do nh = -(np/3), np/3
                do mw = -(nt/3), nt/3
                    at = at + 1
                    along(at, :) = cmplx(0, -1, dp)*[mw, n(1) + nh*nfp] &
                        /real(mw**2 + (n(1) + nh*nfp)**2, dp)/(nt*np)
                    do j = 1, np
                        do i = 1, nt
                            waves(i + (j - 1)*nt, at) = exp(cmplx(0, twopi*(mw*(i - 1) &
                                /real(nt, dp) + (n(1) + nh*nfp)*(j - 1)/real(nfp*np, dp)), dp))
                        end do
                    end do
                end do
            end do
            allocate (potential(nt*np, nw))
            do k = 1, nt*np
                potential(k, :) = matmul(op%xt(:, k), source(:, :, k))
            end do
            amplitudes = spread(along(:, 1), 2, nw)*overlap(waves, potential)
            do k = 1, nt*np
                potential(k, :) = matmul(op%xz(:, k), source(:, :, k))
            end do
            amplitudes = amplitudes + spread(along(:, 2), 2, nw)*overlap(waves, potential)
            deallocate (source)
            call fortnum_zgemm('N', 'N', nt*np, nw, modes, (1.0_dp, 0.0_dp), waves, nt*np, &
                amplitudes, modes, (0.0_dp, 0.0_dp), potential, nt*np)
            do k = 1, nt*np
                normal(k, :) = normal(k, :)*op%jac(k)
            end do
            flux_edge = -element/mu*(overlap(normal, phi(:, :columns)) - overlap(potential, g))
            inductance = inductance &
                - element/mu*(overlap(normal, reaction) + overlap(potential, normal))
            skewness = maxval(abs(inductance - conjg(transpose(inductance)))) &
                /maxval(abs(inductance))
            asymmetry = max(asymmetry, skewness)
            inductance = (inductance + conjg(transpose(inductance)))/2
            ! L_p z = R z/d, z^H R z = 1
            allocate (rate(nw), rwork(3*nw), work(33*nw))
            call fortnum_zhegv(1, 'V', 'U', nw, inductance, nw, resistance, nw, rate, work, &
                size(work), rwork, info)
            if (info /= 0) return
            if (.not. all(rate > 0)) then
                info = 1; return
            end if
            rate = 1/rate
            flux_edge = matmul(conjg(transpose(flux_edge)), inductance)
            do k = 1, nw
                matrix = matrix + rate(k)*matmul(flux_edge(:, k:k), &
                    conjg(transpose(flux_edge(:, k:k))))
                flux_edge(:, k) = rate(k)*flux_edge(:, k)
            end do
            if (.not. resistive) return
            coupling = flux_edge; decay = rate
            scale = maxval(sum(abs(coupling)**2, 1)/decay)
            call keep(sum(abs(coupling)**2, 1)/decay > 1e-10_dp*scale)
        end subroutine open_wall

        subroutine conductors(inductance, resistance, source)
            ! Unknowns of the wall followed by those of the coils
            complex(dp), allocatable, intent(out) :: inductance(:, :), resistance(:, :), &
                source(:, :, :)
            complex(dp), allocatable :: wall_l(:, :), wall_r(:, :), wall_b(:, :, :), &
                coil_l(:, :), coil_r(:, :), coil_b(:, :, :), potential(:, :, :)
            real(dp), allocatable :: metal(:, :), stations(:, :), steps(:, :)
            integer, allocatable :: coil(:)
            logical, allocatable :: cells(:, :)
            real(dp) :: sheet
            integer :: nw, nc, q
            if (present(circuits)) then
                call coil_family(circuits, nfp, n(1), mu, op%x, coil_l, coil_r, coil_b, &
                    stations, steps, coil, info)
                if (info /= 0) return
                ! An ideal coil needs a norm of its current as well.
                if (.not. resistive) coil_r = coil_l
                if (.not. walled) then
                    inductance = coil_l; resistance = coil_r; source = coil_b
                    return
                end if
            end if
            if (present(surface)) then
                metal = surface
            else
                metal = wall_points(x, nt, np, wall)
            end if
            allocate (cells(nt, np), source=.true.)
            if (present(kept)) cells = kept
            sheet = mu
            if (present(conductance)) sheet = mu/conductance
            if (.not. present(circuits)) then
                call thin_wall_family(metal, nt, np, nfp, n(1), cells, mu, sheet, op%x, &
                    inductance, resistance, source, info)
                return
            end if
            call thin_wall_family(metal, nt, np, nfp, n(1), cells, mu, sheet, op%x, wall_l, &
                wall_r, wall_b, info, stations, potential)
            if (info /= 0) return
            nw = size(wall_l, 1); nc = size(coil_l, 1)
            allocate (inductance(nw + nc, nw + nc), resistance(nw + nc, nw + nc), &
                source(3, nw + nc, nt*np))
            inductance = 0; resistance = 0
            inductance(:nw, :nw) = wall_l; inductance(nw + 1:, nw + 1:) = coil_l
            resistance(:nw, :nw) = wall_r; resistance(nw + 1:, nw + 1:) = coil_r
            source(:, :nw, :) = wall_b; source(:, nw + 1:, :) = coil_b
            do q = 1, size(coil)
                inductance(nw + coil(q), :nw) = inductance(nw + coil(q), :nw) &
                    + matmul(steps(:, q), potential(:, :, q))
            end do
            inductance(:nw, nw + 1:) = conjg(transpose(inductance(nw + 1:, :nw)))
        end subroutine conductors

        subroutine keep(chosen)
            logical, intent(in) :: chosen(:)
            integer, allocatable :: list(:)
            integer :: l
            list = pack([(l, l=1, size(chosen))], chosen)
            coupling = coupling(:, list); decay = decay(list)
        end subroutine keep
    end subroutine vacuum_matrix

    subroutine linking_energy(equilibrium, op, displaced, field, energy, asymmetry, info, &
            op_wall)
        ! energy(h1, h2) = int |B1|^2 dV per period of the vacuum fields that link the
        ! torus, for the edge displacement n.xi dS = displaced dtheta dzeta and the
        ! field B on the edge.
        ! Fields h_i without normal component on the surfaces and without
        ! current in the vacuum: of a net toroidal current in the plasma and,
        ! within a wall, of a net poloidal current. They are orthogonal to
        ! grad Phi. n x A1 = -(n.xi) B on the edge gives
        !   int B1.h_i dV = c_i = oint (n.xi) B.h_i dS up to one common sign,
        ! and the energy c^H G^-1 c with G_ij = int h_i.h_j dV.
        class(flux_equilibrium_t), intent(in) :: equilibrium
        type(toroidal_nystrom_t), intent(in) :: op
        complex(dp), intent(in) :: displaced(:, :)
        real(dp), intent(in) :: field(:, :)
        complex(dp), intent(out) :: energy(:, :)
        real(dp), intent(out) :: asymmetry
        integer, intent(out) :: info
        type(toroidal_nystrom_t), intent(in), optional :: op_wall
        real(dp), parameter :: twopi = 2*acos(-1.0_dp)
        real(dp), allocatable :: a(:, :, :, :), hf(:, :, :, :), u(:), grad(:, :)
        complex(dp), allocatable :: gi(:, :), gw(:, :), ui(:, :), uw(:, :), c(:, :)
        real(dp) :: gram(2, 2), inverse(2, 2)
        integer :: f, k, l, nf, n1
        nf = merge(2, 1, present(op_wall)); n1 = op%n1; asymmetry = 0
        allocate (a(3, n1, nf, nf), hf(3, n1, nf, nf), u(n1), grad(3, n1))
        allocate (gi(n1, nf), gw(n1, nf), ui(n1, nf), uw(n1, nf))
        call source_fields(op, 1)
        if (present(op_wall)) call source_fields(op_wall, 2)
        do k = 1, n1
            gi(k, :) = -matmul(op%normal(:, k), hf(:, k, :, 1))
            if (present(op_wall)) gw(k, :) = -matmul(op_wall%normal(:, k), hf(:, k, :, 2))
        end do
        if (present(op_wall)) then
            call toroidal_nystrom_family_annulus(op, op_wall, gi, gw, ui, uw, info)
        else
            call toroidal_nystrom_family_neumann(op, gi, ui, info)
        end if
        if (info /= TNYS_OK) return
        gram = 0
        do f = 1, nf
            u = real(ui(:, f), dp)
            call toroidal_nystrom_surface_gradient(op, u, grad, info)
            if (info /= TNYS_OK) return
            call tangential(op, 1, f)
            if (.not. present(op_wall)) cycle
            u = real(uw(:, f), dp)
            call toroidal_nystrom_surface_gradient(op_wall, u, grad, info)
            if (info /= TNYS_OK) return
            call tangential(op_wall, 2, f)
        end do
        ! int h_i.h_l dV = oint (n x A_l).h_i dS for the normal out of the vacuum
        do l = 1, nf
            do f = 1, nf
                do k = 1, n1
                    gram(f, l) = gram(f, l) - op%jac(k)*dot_product( &
                        cross(op%normal(:, k), a(:, k, l, 1)), hf(:, k, f, 1))
                    if (present(op_wall)) gram(f, l) = gram(f, l) + op_wall%jac(k) &
                        *dot_product(cross(op_wall%normal(:, k), a(:, k, l, 2)), &
                        hf(:, k, f, 2))
                end do
            end do
        end do
        gram = gram*op%ht*op%hz
        allocate (c(nf, size(displaced, 2)))
        do f = 1, nf
            c(f, :) = op%ht*op%hz*matmul(sum(field*hf(:, :, f, 1), 1), displaced)
        end do
        if (nf == 1) then
            inverse = 0; inverse(1, 1) = 1/gram(1, 1)
        else
            asymmetry = abs(gram(1, 2) - gram(2, 1))/sqrt(gram(1, 1)*gram(2, 2))
            gram(1, 2) = (gram(1, 2) + gram(2, 1))/2
            inverse = reshape([gram(2, 2), -gram(1, 2), -gram(1, 2), gram(1, 1)], &
                [2, 2])/(gram(1, 1)*gram(2, 2) - gram(1, 2)**2)
        end if
        energy = matmul(conjg(transpose(c)), matmul(inverse(:nf, :nf), c))
    contains
        subroutine tangential(surface, side, f)
            type(toroidal_nystrom_t), intent(in) :: surface
            integer, intent(in) :: side, f
            do k = 1, n1
                hf(:, k, f, side) = hf(:, k, f, side) + grad(:, k) - surface%normal(:, k) &
                    *dot_product(surface%normal(:, k), hf(:, k, f, side))
            end do
        end subroutine tangential

        subroutine source_fields(surface, side)
            ! Field and vector potential of a unit current along the magnetic
            ! axis, and grad phi with the potential -ln R e_z.
            type(toroidal_nystrom_t), intent(in) :: surface
            integer, intent(in) :: side
            real(dp), allocatable :: at(:, :), along(:, :)
            real(dp) :: d(3), radius2, near
            integer :: points, l
            points = op%nz
            call axis_curve(points, at, along)
            near = huge(1.0_dp)
            do l = 1, points
                near = min(near, minval(norm2(op%x - spread(at(:, l), 2, n1), 1)))
            end do
            ! the trapezoidal error is exp(-2 pi distance/spacing)
            points = points*ceiling(6*maxval(norm2(along, 1))/near)
            call axis_curve(points, at, along)
            do k = 1, n1
                hf(:, k, :, side) = 0; a(:, k, :, side) = 0
                do l = 1, points
                    d = surface%x(:, k) - at(:, l)
                    a(:, k, 1, side) = a(:, k, 1, side) + along(:, l)/(2*twopi*norm2(d))
                    hf(:, k, 1, side) = hf(:, k, 1, side) &
                        + cross(along(:, l), d)/(2*twopi*norm2(d)**3)
                end do
                if (nf == 1) cycle
                radius2 = sum(surface%x(:2, k)**2)
                hf(:, k, 2, side) = [-surface%x(2, k), surface%x(1, k), 0.0_dp]/radius2
                a(3, k, 2, side) = -log(radius2)/2
            end do
        end subroutine source_fields

        subroutine axis_curve(points, at, along)
            integer, intent(in) :: points
            real(dp), allocatable, intent(out) :: at(:, :), along(:, :)
            type(flux_point_t) :: axis
            integer :: l
            allocate (at(3, points), along(3, points))
            do l = 1, points
                call equilibrium%evaluate(1e-3_dp, 0.0_dp, twopi*(l - 1)/points, axis)
                at(:, l) = axis%x; along(:, l) = axis%xu(:, 3)*twopi/points
            end do
        end subroutine axis_curve
    end subroutine linking_energy

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function cross

    logical function encloses(op, nfp, x)
        ! Solid angle of the closed surface at every point, 4 pi inside and 0
        ! outside. The quadrature error close to the surface stays below a half.
        type(toroidal_nystrom_t), intent(in) :: op
        integer, intent(in) :: nfp
        real(dp), intent(in) :: x(:, :)
        real(dp), parameter :: twopi = 2*acos(-1.0_dp)
        real(dp) :: angle, d(3), y(3), a
        integer :: i, k, p
        encloses = .false.
        do i = 1, size(x, 2)
            angle = 0
            do p = 0, nfp - 1
                a = twopi*p/nfp
                y = [cos(a)*x(1, i) + sin(a)*x(2, i), cos(a)*x(2, i) - sin(a)*x(1, i), x(3, i)]
                do k = 1, op%n1
                    d = op%x(:, k) - y
                    angle = angle + op%jac(k)*dot_product(d, op%normal(:, k))/norm2(d)**3
                end do
            end do
            if (.not. abs(angle)*op%ht*op%hz > twopi) return
        end do
        encloses = .true.
    end function encloses

    pure function wall_points(x, nt, np, factor) result(w)
        ! The harmonics m > 0 of R and Z times factor, at the toroidal angle of x.
        real(dp), intent(in) :: x(:, :), factor
        integer, intent(in) :: nt, np
        real(dp) :: w(3, nt*np), r(nt), rw
        integer :: i, j, k
        do j = 1, np
            k = (j - 1)*nt
            r = hypot(x(1, k + 1:k + nt), x(2, k + 1:k + nt))
            do i = 1, nt
                rw = factor*r(i) + (1 - factor)*sum(r)/nt
                w(1:2, k + i) = x(1:2, k + i)*rw/r(i)
                w(3, k + i) = factor*x(3, k + i) + (1 - factor)*sum(x(3, k + 1:k + nt))/nt
            end do
        end do
    end function wall_points

    function overlap(a, b) result(c)
        ! a^H b
        complex(dp), intent(in) :: a(:, :), b(:, :)
        complex(dp) :: c(size(a, 2), size(b, 2))
        call fortnum_zgemm('C', 'N', size(a, 2), size(b, 2), size(a, 1), &
            (1.0_dp, 0.0_dp), a, size(a, 1), b, size(b, 1), (0.0_dp, 0.0_dp), c, &
            size(c, 1))
    end function overlap
end module milca_vacuum_family
