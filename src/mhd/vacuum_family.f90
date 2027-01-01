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
    use milca_coil_circuits, only: coil_circuits_t, feedback_loop_t, coil_family
    use fortnum_blas, only: fortnum_zgemm
    use fortnum_lapack_syev, only: fortnum_zhegv
    implicit none
    private
    public :: vacuum_matrix, wall_points
contains
    subroutine vacuum_matrix(equilibrium, nfp, m, n, nt, np, mu, aligned, matrix, &
            asymmetry, status, wall, flux, conductance, coupling, decay, surface, kept, circuits, &
            loop, edge_field, applied, drive, applied_field, wall_field, conductor_current)
        ! matrix(h1, h2) = 2 delta W_V per field period for the edge values of
        ! D^rho, or of B^2 D^rho for the aligned unknowns, of the harmonics
        ! exp(i(m theta + n zeta)), the integral of flux_assemble. nt x np
        ! points per period. asymmetry: largest deviation from a Hermitian
        ! matrix over the largest entry, an estimate of its error.
        ! wall > 1: ideal wall, the edge with the distance of each point from the
        ! mean over theta of R and Z at its zeta multiplied by wall. A wall closer
        ! than a twentieth of the grid spacing is rejected.
        ! surface(3, nt*np): the wall as points in place of wall, on nt poloidal times
        ! np toroidal points of one period in uniform angles of any choice. It has to
        ! enclose the edge.
        ! flux: the harmonics of sqrt(g) B1^rho follow those of the unknown, for
        ! the field of the vector potential of a resistive plasma. The unknown of the
        ! harmonic m = n = 0, which has no flux, is a_zeta, and a last one is its a_theta.
        ! conductance > 0: the wall is thin with mu0 times conductivity times
        ! thickness = conductance, vacuum on both sides. For fields growing as
        ! exp(lambda t) the energy is
        !   matrix - sum_j coupling(:, j) coupling(:, j)^H/(lambda + decay(j))
        ! with the matrix of the ideal wall and the decay rates of the wall
        ! currents around an immobile ideal plasma (docs/stability-flux-coordinates.md,
        ! resistive wall).
        ! kept(nt, np): the wall has metal in these cells of its grid only, the same in
        ! each period. Its currents are then those of a triangulated wall
        ! (milca_thin_wall).
        ! circuits: shorted coils outside the edge, with or without a wall, their resistance
        ! per length in units of mu. They carry the currents of the wall in coupling and
        ! decay. Wall and coils are both ideal or both resistive.
        ! loop: response of circuits%sensors, for resistive conductors and a displacement.
        ! coupling and decay then keep all currents.
        ! edge_field(3, nt*np, :): B1 on the edge for each unknown next to ideal
        ! conductors, and then for each current of resistive ones in decay.
        ! wall_field(3, nt*np, :, 2): the same on the inner and the outer side of a closed wall,
        ! not allocated without one.
        ! conductor_current(:, :): currents of an open wall, then of the coils, for the columns of
        ! edge_field.
        ! applied(3, nt*np*nfp, :): fields of external currents on the edge around the whole
        ! torus. drive(size(m), :): their force on the unknowns next to an ideal plasma at rest,
        ! so that the energy is x^H matrix x + 2 Re x^H drive. applied_field(3, nt*np, :): the
        ! field on the edge next to a plasma at rest, its part in the family. The family has
        ! to break the symmetry of the periods, since the field of the others can link the torus.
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
        type(feedback_loop_t), intent(out), optional :: loop
        complex(dp), allocatable, intent(out), optional :: edge_field(:, :, :), &
            wall_field(:, :, :, :), conductor_current(:, :)
        real(dp), intent(in), optional :: applied(:, :, :)
        complex(dp), allocatable, intent(out), optional :: drive(:, :), applied_field(:, :, :)
        real(dp), parameter :: twopi = 2*acos(-1.0_dp)
        type(toroidal_nystrom_t) :: op, op_wall
        type(flux_point_t) :: e
        real(dp), allocatable :: x(:, :), w(:, :), wt(:, :), wz(:, :), bt(:, :), bz(:, :), &
            field(:, :)
        complex(dp), allocatable :: g(:, :), phi(:, :), phi_wall(:, :), g_wall(:, :), &
            current(:, :), external(:, :, :), outside(:, :)
        complex(dp) :: wave
        real(dp) :: jac, b(3), gb(3, 3), q(3), t(12, 12), theta, zeta, orient, skew
        integer :: i, j, k, h, info, columns, fields
        real(dp), allocatable :: h_in(:, :, :, :), h_out(:, :, :, :), inverse(:, :), inverse_out(:, :)
        complex(dp), allocatable :: linking(:, :), linking_wall(:, :), linking_out(:, :), &
            wall_flow(:, :), current_field(:, :, :), flow(:, :), modes(:, :)
        integer, allocatable :: m_wall(:), n_wall(:)
        logical :: linked, walled, open, resistive
        status = 1; asymmetry = huge(1.0_dp)
        if (size(m) < 1 .or. size(n) /= size(m) .or. nfp < 1 .or. .not. mu > 0) return
        if (any(modulo(n - n(1), nfp) /= 0)) return
        linked = modulo(n(1), nfp) == 0
        walled = present(wall) .or. present(surface)
        if (present(wall) .and. present(surface)) return
        if (present(kept) .and. .not. walled) return
        open = present(kept) .or. present(circuits)
        resistive = present(conductance)
        if (present(circuits)) then
            if (walled .and. (resistive .neqv. circuits%resistance > 0)) return
            resistive = circuits%resistance > 0
        end if
        if (nt <= 2*maxval(abs(m)) .or. np*nfp <= 2*maxval(abs(n))) return
        allocate (x(3, nt*np), w(nt, np), bt(nt, np), bz(nt, np), field(3, nt*np))
        columns = size(m)
        if (present(flux)) columns = merge(2, 1, flux)*size(m) &
            + merge(1, 0, flux .and. any(m == 0 .and. n == 0))
        if (present(loop)) then
            if (.not. (present(circuits) .and. resistive) .or. columns > size(m)) return
            if (.not. allocated(circuits%sensors)) return
        end if
        if (present(edge_field) .and. present(loop)) return
        if (present(wall_field) .and. .not. present(edge_field)) return
        if (present(applied)) then
            if (.not. present(drive) .or. linked .or. resistive .or. open) return
            if (columns > size(m) .or. size(applied, 1) /= 3) return
            if (size(applied, 2) /= nt*np*nfp) return
        end if
        fields = columns
        if (present(applied)) fields = columns + size(applied, 3)
        if (resistive) then
            if (.not. (present(coupling) .and. present(decay))) return
            if (.not. (walled .or. present(circuits))) return
            if (present(conductance)) then
                if (.not. (walled .and. conductance > 0)) return
            end if
            if (.not. open) fields = columns + (2*(nt/3) + 1)*(2*(np/3) + 1) + merge(1, 0, linked)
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
                    if (columns > size(m) .and. (m(h) /= 0 .or. n(h) /= 0)) g(k, size(m) + h) = orient*wave/op%jac(k)
                end do
            end do
        end do
        if (present(applied)) then
            call project()
            ! grad Phi_b cancels the normal component of the external field
            do k = 1, nt*np
                g(k, columns + 1:) = -matmul(op%normal(:, k), external(:, k, :))
            end do
        end if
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
        if (linked) then
            call linking_edge()
            if (info /= TNYS_OK) return
        end if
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
            matrix = matrix + matmul(conjg(transpose(linking)), matmul(inverse, linking))/mu
            asymmetry = max(asymmetry, skew)
        end if
        if (present(edge_field)) call vacuum_field()
        if (present(wall_field) .and. walled .and. .not. open) call field_on_wall()
        if (present(applied)) call external_drive()
        ! The added terms are Hermitian up to rounding only, which the sparse
        ! factorization rejects.
        matrix = (matrix + conjg(transpose(matrix)))/2
        status = 0
    contains
        subroutine project()
            ! Part of the external fields in the family, in the first period
            real(dp) :: angle
            integer :: p
            allocate (external(3, nt*np, size(applied, 3)), source=(0.0_dp, 0.0_dp))
            do p = 0, nfp - 1
                angle = twopi*p/nfp
                associate (at => applied(:, p*nt*np + 1:(p + 1)*nt*np, :), &
                        phase => exp(cmplx(0, -n(1)*angle, dp))/nfp)
                    external(1, :, :) = external(1, :, :) &
                        + phase*(cos(angle)*at(1, :, :) + sin(angle)*at(2, :, :))
                    external(2, :, :) = external(2, :, :) &
                        + phase*(cos(angle)*at(2, :, :) - sin(angle)*at(1, :, :))
                    external(3, :, :) = external(3, :, :) + phase*at(3, :, :)
                end associate
            end do
        end subroutine project

        subroutine external_drive()
            ! Field b of the family and the field grad Phi_b that cancels its normal
            ! component press on the displaced edge.
            complex(dp) :: moved(nt*np, size(m)), pressure(nt*np, fields - columns)
            do h = 1, fields - columns
                external(:, :, h) = external(:, :, h) &
                    + potential_gradient(op, phi(:, columns + h), -sum(op%normal*external(:, :, h), 1))
            end do
            do j = 1, np
                do i = 1, nt
                    k = i + (j - 1)*nt
                    pressure(k, :) = orient*(bt(i, j)*matmul(op%xt(:, k), external(:, k, :)) &
                        + bz(i, j)*matmul(op%xz(:, k), external(:, k, :)))
                    moved(k, :) = w(i, j)*exp(cmplx(0, twopi*(m*(i - 1)/real(nt, dp) &
                        + n*(j - 1)/real(nfp*np, dp)), dp))
                end do
            end do
            drive = op%ht*op%hz/mu*overlap(moved, pressure)
            if (present(applied_field)) call move_alloc(external, applied_field)
        end subroutine external_drive

        function potential_gradient(at, potential, normal) result(field)
            ! grad Phi on a surface from its normal derivative and the values. Phi is
            ! periodic up to the phase of the family.
            type(toroidal_nystrom_t), intent(in) :: at
            complex(dp), intent(in) :: potential(:), normal(:)
            complex(dp) :: field(3, nt*np), ut(nt, np), uz(nt, np), u(nt, np), phase(np)
            phase = exp(cmplx(0, twopi*n(1)*[(j - 1, j=1, np)]/real(nfp*np, dp), dp))
            u = reshape(potential, [nt, np])*conjg(spread(phase, 1, nt))
            ut = matmul(at%dt, u)
            uz = nfp*transpose(matmul(at%dzp, transpose(u))) + cmplx(0, n(1), dp)*u
            do j = 1, np
                do i = 1, nt
                    k = i + (j - 1)*nt
                    field(:, k) = tangential(at, k, phase(j)*[ut(i, j), uz(i, j)]) &
                        + at%normal(:, k)*normal(k)
                end do
            end do
        end function potential_gradient

        pure function tangential(at, k, covariant) result(field)
            ! Vector in the surface at point k from its products with x_theta and x_zeta
            type(toroidal_nystrom_t), intent(in) :: at
            integer, intent(in) :: k
            complex(dp), intent(in) :: covariant(2)
            complex(dp) :: field(3)
            associate (xt => at%xt(:, k), xz => at%xz(:, k))
                field = (xt*(dot_product(xz, xz)*covariant(1) - dot_product(xt, xz)*covariant(2)) &
                    + xz*(dot_product(xt, xt)*covariant(2) - dot_product(xt, xz)*covariant(1))) &
                    /at%jac(k)**2
            end associate
        end function tangential

        subroutine vacuum_field()
            ! grad Phi and the linking fields with the amplitudes G^-1 c. wall_flow holds the
            ! fluxes of the wall currents in decay.
            complex(dp), allocatable :: loops(:, :)
            integer :: nw
            nw = 0
            if (resistive .and. .not. open) nw = size(decay)
            if (linked) loops = linking
            if (nw > 0) then
                phi = reshape([phi(:, :columns), matmul(phi(:, columns + 1:), wall_flow)], &
                    [nt*np, columns + nw])
                if (linked) loops = reshape([linking, matmul(linking_wall, wall_flow)], &
                    [size(linking, 1), columns + nw])
            end if
            allocate (edge_field(3, nt*np, columns + nw))
            do h = 1, columns + nw
                if (h <= columns) then
                    ! g holds dPhi/dn times the area element here
                    edge_field(:, :, h) = potential_gradient(op, phi(:, h), g(:, h)/op%jac)
                else
                    edge_field(:, :, h) = potential_gradient(op, phi(:, h), [(cmplx(0, 0, dp), k=1, nt*np)])
                end if
                if (.not. linked) cycle
                do k = 1, nt*np
                    edge_field(:, k, h) = edge_field(:, k, h) &
                        + matmul(h_in(:, k, :, 1), matmul(inverse, loops(:, h)))
                end do
            end do
            if (.not. open) return
            ! The currents next to ideal conductors are -coupling^H x, those of resistive ones
            ! differ from them by decay times the amplitudes.
            do k = 1, nt*np
                edge_field(:, k, :) = edge_field(:, k, :) &
                    - matmul(current_field(:, k, :), conjg(transpose(flow)))
                if (resistive) current_field(:, k, :) = current_field(:, k, :)*spread(decay, 1, 3)
            end do
            if (resistive) edge_field = reshape([edge_field, current_field], &
                [3, nt*np, columns + size(decay)])
            if (.not. present(conductor_current)) return
            conductor_current = -matmul(modes, conjg(transpose(flow)))
            if (resistive) conductor_current = reshape([conductor_current, &
                modes*spread(decay, 1, size(modes, 1))], [size(modes, 1), columns + size(decay)])
        end subroutine vacuum_field

        subroutine field_on_wall()
            complex(dp), allocatable :: normal(:, :)
            integer :: nw
            nw = 0
            if (resistive) nw = size(decay)
            allocate (wall_field(3, nt*np, columns + nw, 2), source=(0.0_dp, 0.0_dp))
            if (resistive) then
                phi_wall = reshape([phi_wall(:, :columns), &
                    matmul(phi_wall(:, columns + 1:), wall_flow)], [nt*np, columns + nw])
                outside = matmul(outside, wall_flow)
                ! g_wall holds dPhi/dn times the area element here
                normal = matmul(g_wall(:, columns + 1:), wall_flow)/spread(op_wall%jac, 2, nw)
            end if
            do h = 1, columns
                wall_field(:, :, h, 1) = potential_gradient(op_wall, phi_wall(:, h), &
                    [(cmplx(0, 0, dp), k=1, nt*np)])
            end do
            do h = 1, nw
                wall_field(:, :, columns + h, 1) = &
                    potential_gradient(op_wall, phi_wall(:, columns + h), normal(:, h))
                wall_field(:, :, columns + h, 2) = &
                    potential_gradient(op_wall, outside(:, h), normal(:, h))
            end do
            if (.not. linked) return
            do k = 1, nt*np
                wall_field(:, k, :columns, 1) = wall_field(:, k, :columns, 1) &
                    + matmul(h_in(:, k, :, 2), matmul(inverse, linking))
                if (nw == 0) cycle
                wall_field(:, k, columns + 1:, 1) = wall_field(:, k, columns + 1:, 1) &
                    + matmul(h_in(:, k, :, 2), matmul(inverse, matmul(linking_wall, wall_flow)))
                ! The normal of linking_out points into the outer region
                wall_field(:, k, columns + 1:, 2) = wall_field(:, k, columns + 1:, 2) &
                    - matmul(h_out(:, k, :, 1), matmul(inverse_out, matmul(linking_out, wall_flow)))
            end do
        end subroutine field_on_wall

        subroutine linking_edge()
            ! c_i of the linking fields h_i for the unknowns of the edge
            if (walled .and. .not. open) then
                call linking_fields(equilibrium, op, h_in, inverse, skew, info, op_wall)
            else
                call linking_fields(equilibrium, op, h_in, inverse, skew, info)
            end if
            if (info /= TNYS_OK) return
            linking = edge_loops(along(op, h_in(:, :, :, 1)))
        end subroutine linking_edge

        subroutine wall_flux()
            ! dPhi/dn = exp(i(m theta + n zeta))/jac for |m| <= nt/3, n within np/3
            ! periods of n(1), and i m, i n times the wave for wall_modes. A wall that
            ! carries net currents replaces the flux (0, 0), which vanishes, by the
            ! current functions kappa = theta and zeta. Their unknowns are the constant
            ! tangential vector potentials A_zeta = -1 and A_theta = 1.
            integer :: mw, nw, at
            allocate (current(3*nt*np, fields - columns))
            m_wall = [((mw, mw=-(nt/3), nt/3), nw=-(np/3), np/3)]
            n_wall = [((n(1) + nw*nfp, mw=-(nt/3), nt/3), nw=-(np/3), np/3)]
            at = 0
            do nw = -(np/3), np/3
                do mw = -(nt/3), nt/3
                    at = at + 1
                    if (mw == 0 .and. n(1) + nw*nfp == 0) then
                        do k = 1, nt*np
                            current(3*k - 2:3*k, at) = op_wall%xz(:, k)/sqrt(op_wall%jac(k))
                            current(3*k - 2:3*k, fields - columns) = &
                                -op_wall%xt(:, k)/sqrt(op_wall%jac(k))
                        end do
                        cycle
                    end if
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
            complex(dp), allocatable :: resistance(:, :), copy(:, :), &
                jump(:, :), exchange(:, :), work(:)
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
            exchange = element*overlap(g, phi(:, columns + 1:))
            if (linked) then
                call linking_fields(equilibrium, op_wall, h_out, inverse_out, scale, info)
                if (info /= TNYS_OK) return
                skew = max(skew, scale)
                linking_wall = loop_linking(along(op_wall, h_in(:, :, :, 2)), m_wall, n_wall)
                linking_out = loop_linking(along(op_wall, h_out(:, :, :, 1)), m_wall, n_wall)
                jump = jump + matmul(conjg(transpose(linking_wall)), &
                    matmul(inverse, linking_wall)) + matmul(conjg(transpose(linking_out)), &
                    matmul(inverse_out, linking_out))
                exchange = exchange - matmul(conjg(transpose(linking)), &
                    matmul(inverse, linking_wall))
            end if
            jump = (jump + conjg(transpose(jump)))/2
            resistance = element*overlap(current, current)
            copy = resistance
            ! jump R z = area^2 conductance decay z, z^H R z = 1
            call fortnum_zhegv(2, 'V', 'U', nw, jump, nw, copy, nw, rate, work, size(work), &
                rwork, info)
            if (info /= 0) return
            wall_flow = matmul(resistance, jump)*sqrt(mu/conductance)/area
            coupling = matmul(exchange, wall_flow)/mu
            decay = rate/(area**2*conductance)
            ! Wall modes that the edge does not excite, to well below the asymmetry.
            scale = maxval(sum(abs(coupling)**2, 1)/decay)
            call keep(sum(abs(coupling)**2, 1)/decay > 1e-10_dp*scale)
        end subroutine wall_modes

        pure function along(surface, h) result(t)
            ! t(k, i, 1:2) = h_i.x_theta, h_i.x_zeta at point k
            type(toroidal_nystrom_t), intent(in) :: surface
            real(dp), intent(in) :: h(:, :, :)
            complex(dp) :: t(size(h, 2), size(h, 3), 2)
            integer :: l, p
            do l = 1, size(h, 3)
                do p = 1, size(h, 2)
                    t(p, l, 1) = dot_product(surface%xt(:, p), h(:, p, l))
                    t(p, l, 2) = dot_product(surface%xz(:, p), h(:, p, l))
                end do
            end do
        end function along

        function edge_loops(t) result(c)
            ! oint (n x A).T_i^* dS, n out of the vacuum, for the unknowns of the edge and
            ! fields T_i without current in the vacuum next to it. A displacement has
            ! A = xi x B and with it (n.xi) B.T_i^*, n out of the plasma.
            complex(dp), intent(in) :: t(:, :, :)
            complex(dp) :: c(size(t, 2), columns), loops(size(t, 2), size(m) + 1)
            complex(dp), allocatable :: moved(:, :), waves(:, :)
            integer :: l
            allocate (moved(nt*np, size(t, 2)), waves(nt*np, size(m)))
            do j = 1, np
                do i = 1, nt
                    k = i + (j - 1)*nt
                    moved(k, :) = orient*w(i, j)*(bt(i, j)*t(k, :, 1) + bz(i, j)*t(k, :, 2))
                    waves(k, :) = exp(cmplx(0, twopi*(m*(i - 1)/real(nt, dp) &
                        + n*(j - 1)/real(nfp*np, dp)), dp))
                end do
            end do
            c(:, :size(m)) = op%ht*op%hz*overlap(moved, waves)
            if (columns == size(m)) return
            loops = -orient*loop_linking(t, m, n)
            do l = 1, size(m)
                if (m(l) == 0 .and. n(l) == 0) loops(:, l) = -loops(:, l)
            end do
            c(:, size(m) + 1:) = loops(:, :columns - size(m))
        end function edge_loops

        function loop_linking(t, mw, nw) result(c)
            ! int (A_theta T_zeta^* - A_zeta T_theta^*) dtheta dzeta on a surface for the
            ! flux harmonics d_theta A_zeta - d_zeta A_theta = wave. Any such A will do,
            ! since a gradient adds nothing: A_zeta = wave/(i m), and A_theta = -wave/(i n)
            ! at m = 0. At m = n = 0 the unknown is A_zeta = -1, and the last column that of
            ! A_theta = 1.
            complex(dp), intent(in) :: t(:, :, :)
            integer, intent(in) :: mw(:), nw(:)
            complex(dp) :: c(size(t, 2), size(mw) + 1)
            complex(dp), allocatable :: a(:, :, :)
            integer :: l
            allocate (a(nt*np, size(mw) + 1, 2), source=(0.0_dp, 0.0_dp))
            a(:, size(mw) + 1, 1) = 1
            do l = 1, size(mw)
                do k = 1, nt*np
                    wave = exp(cmplx(0, twopi*(mw(l)*modulo(k - 1, nt)/real(nt, dp) &
                        + nw(l)*((k - 1)/nt)/real(nfp*np, dp)), dp))
                    if (mw(l) /= 0) then
                        a(k, l, 2) = wave/cmplx(0, mw(l), dp)
                    else if (nw(l) /= 0) then
                        a(k, l, 1) = wave/cmplx(0, -nw(l), dp)
                    else
                        a(k, l, 2) = -1
                    end if
                end do
            end do
            c = op%ht*op%hz*(overlap(t(:, :, 2), a(:, :, 1)) - overlap(t(:, :, 1), a(:, :, 2)))
        end function loop_linking

        subroutine open_wall()
            ! Wall and coil currents I with the inductance L_p next to the immobile plasma, the
            ! resistance R and the flux P x of the field of the edge, both per period:
            !   lambda (L_p I + P x) + R I = 0
            ! adds x^H P^H L_p^(-1) P x for lambda -> infinity. T_j is the field of a
            ! unit current next to the plasma, that of the edge currents it drives
            ! included. It has n x A = 0 on the edge, so that B1 without wall has no energy
            ! with it, and
            !   P x = -(1/mu) oint (n x A1).T_j dS,  L_p = L + (1/mu) oint (n x A_i).T_j dS
            ! with n out of the vacuum and A_i the potential of the current i alone.
            complex(dp), allocatable :: inductance(:, :), resistance(:, :), source(:, :, :), &
                vector(:, :, :), normal(:, :), reaction(:, :), t(:, :, :), a(:, :, :), &
                h1(:, :, :), flux_edge(:, :), part(:, :), turn(:), work(:)
            real(dp), allocatable :: rate(:), rwork(:), share(:)
            real(dp) :: element, scale, skewness
            integer, allocatable :: driven(:)
            integer :: nw, all_loops
            call conductors(inductance, resistance, source, vector, driven, share)
            if (info /= 0) return
            nw = size(inductance, 1)
            element = op%ht*op%hz
            allocate (normal(nt*np, nw), reaction(nt*np, nw), t(nt*np, nw, 2), a(nt*np, nw, 2))
            do k = 1, nt*np
                normal(k, :) = matmul(op%normal(:, k), source(:, :, k))
                t(k, :, 1) = matmul(op%xt(:, k), source(:, :, k))
                t(k, :, 2) = matmul(op%xz(:, k), source(:, :, k))
                a(k, :, 1) = matmul(op%xt(:, k), vector(:, :, k))
                a(k, :, 2) = matmul(op%xz(:, k), vector(:, :, k))
            end do
            deallocate (source, vector)
            call toroidal_nystrom_family_neumann(op, -normal, reaction, info)
            if (info /= TNYS_OK) return
            ! The reaction repeats from period to period up to the phase of the family.
            turn = [(exp(cmplx(0, twopi*n(1)*(j - 1)/real(nfp*np, dp), dp)), j=1, np)]
            do i = 1, nw
                part = reshape(reaction(:, i), [nt, np])
                t(:, i, 1) = t(:, i, 1) + reshape(matmul(op%dt, part), [nt*np])
                part = part*spread(conjg(turn), 1, nt)
                part = nfp*transpose(matmul(op%dzp, transpose(part))) + cmplx(0, n(1), dp)*part
                t(:, i, 2) = t(:, i, 2) + reshape(part*spread(turn, 1, nt), [nt*np])
            end do
            if (linked) then
                ! c_1 of the current alone, which the linking field of the reaction cancels
                h1 = along(op, h_in(:, :, :, 1))
                part = matmul(inverse, -orient*element*(overlap(h1(:, :, 2), a(:, :, 1)) &
                    - overlap(h1(:, :, 1), a(:, :, 2))))
                do j = 1, 2
                    t(:, :, j) = t(:, :, j) - matmul(h1(:, :, j), part)
                end do
            end if
            flux_edge = -edge_loops(t)/mu
            inductance = inductance - orient*element/mu*(overlap(t(:, :, 2), a(:, :, 1)) &
                - overlap(t(:, :, 1), a(:, :, 2)))
            skewness = maxval(abs(inductance - conjg(transpose(inductance)))) &
                /maxval(abs(inductance))
            asymmetry = max(asymmetry, skewness)
            inductance = (inductance + conjg(transpose(inductance)))/2
            if (present(loop)) then
                ! The last loops are the sensors, which carry no current.
                all_loops = nw; nw = size(resistance, 1)
                loop%pickup = inductance(nw + 1:, :nw); loop%edge = flux_edge(nw + 1:, :)
                do k = 1, all_loops - nw
                    loop%pickup(k, :) = loop%pickup(k, :)/share(nw + k)
                    loop%edge(k, :) = loop%edge(k, :)/share(nw + k)
                end do
                inductance = inductance(:nw, :nw); flux_edge = flux_edge(:nw, :)
            end if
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
            if (present(edge_field)) then
                ! Field of each current next to the immobile plasma, without normal component
                allocate (current_field(3, nt*np, nw))
                t(:, :, 1) = matmul(t(:, :, 1), inductance); t(:, :, 2) = matmul(t(:, :, 2), inductance)
                do i = 1, nw
                    do k = 1, nt*np
                        current_field(:, k, i) = tangential(op, k, t(k, i, :))
                    end do
                end do
                flow = flux_edge; modes = inductance
            end if
            if (.not. resistive) return
            coupling = flux_edge; decay = rate
            if (present(loop)) then
                loop%pickup = matmul(loop%pickup, inductance)
                allocate (loop%drive(nw, size(driven)))
                do k = 1, size(driven)
                    loop%drive(:, k) = share(driven(k))*conjg(inductance(driven(k), :))
                end do
                return
            end if
            scale = maxval(sum(abs(coupling)**2, 1)/decay)
            call keep(sum(abs(coupling)**2, 1)/decay > 1e-10_dp*scale)
        end subroutine open_wall

        subroutine conductors(inductance, resistance, source, vector, driven, share)
            ! Unknowns of the wall followed by those of the coils and, without resistance, of
            ! the sensors, field and vector potential of their unit currents at the edge.
            ! driven(k): unknown of the coil that sensor k drives, share: part of coil_family
            complex(dp), allocatable, intent(out) :: inductance(:, :), resistance(:, :), &
                source(:, :, :), vector(:, :, :)
            integer, allocatable, intent(out) :: driven(:)
            real(dp), allocatable, intent(out) :: share(:)
            complex(dp), allocatable :: wall_l(:, :), wall_r(:, :), wall_b(:, :, :), &
                wall_a(:, :, :), coil_l(:, :), coil_r(:, :), coil_b(:, :, :), &
                coil_a(:, :, :), potential(:, :, :), loop_l(:, :), loop_r(:, :), &
                loop_b(:, :, :), loop_a(:, :, :)
            real(dp), allocatable :: metal(:, :), stations(:, :), steps(:, :), at(:, :), &
                along_loop(:, :), part(:), loop_part(:)
            integer, allocatable :: coil(:), loop_of(:)
            logical, allocatable :: cells(:, :)
            type(coil_circuits_t) :: sensors
            real(dp) :: sheet
            integer :: nw, nc, ns, q, points
            if (walled) then
                if (present(surface)) then
                    metal = surface
                else
                    metal = wall_points(x, nt, np, wall)
                end if
                allocate (cells(nt, np), source=.true.)
                if (present(kept)) cells = kept
                sheet = mu
                if (present(conductance)) sheet = mu/conductance
            end if
            if (.not. present(circuits)) then
                call thin_wall_family(metal, nt, np, nfp, n(1), cells, mu, sheet, op%x, &
                    inductance, resistance, source, info, vector=vector)
                return
            end if
            ns = 0; points = nt*np
            allocate (at(3, 0))
            if (present(loop)) then
                sensors%coils = circuits%sensors; sensors%radius = circuits%radius
                call coil_family(sensors, nfp, n(1), mu, op%x, loop_l, loop_r, loop_b, at, &
                    along_loop, loop_of, info, loop_a, loop_part)
                if (info /= 0) return
                ns = size(loop_l, 1)
            end if
            call coil_family(circuits, nfp, n(1), mu, reshape([op%x, at], [3, points + size(at, 2)]), &
                coil_l, coil_r, coil_b, stations, steps, coil, info, coil_a, part)
            if (info /= 0) return
            nc = size(coil_l, 1)
            if (ns > nc) then
                info = 1; return
            end if
            ! An ideal coil needs a norm of its current as well.
            if (.not. resistive) coil_r = coil_l
            nw = 0
            if (walled) then
                call thin_wall_family(metal, nt, np, nfp, n(1), cells, mu, sheet, op%x, wall_l, &
                    wall_r, wall_b, info, reshape([stations, at], [3, size(coil) + size(at, 2)]), &
                    potential, wall_a)
                if (info /= 0) return
                nw = size(wall_l, 1)
            end if
            allocate (inductance(nw + nc + ns, nw + nc + ns), resistance(nw + nc, nw + nc), &
                source(3, nw + nc + ns, points), vector(3, nw + nc + ns, points))
            inductance = 0; resistance = 0
            driven = [(nw + q, q=1, ns)]; share = [(1.0_dp, q=1, nw), part]
            inductance(nw + 1:nw + nc, nw + 1:nw + nc) = coil_l
            resistance(nw + 1:, nw + 1:) = coil_r
            source(:, nw + 1:nw + nc, :) = coil_b(:, :, :points)
            vector(:, nw + 1:nw + nc, :) = coil_a(:, :, :points)
            if (walled) then
                inductance(:nw, :nw) = wall_l; resistance(:nw, :nw) = wall_r
                source(:, :nw, :) = wall_b; vector(:, :nw, :) = wall_a
                do q = 1, size(coil)
                    inductance(nw + coil(q), :nw) = inductance(nw + coil(q), :nw) &
                        + matmul(steps(:, q), potential(:, :, q))
                end do
            end if
            if (ns > 0) then
                share = [share, loop_part]
                inductance(nw + nc + 1:, nw + nc + 1:) = loop_l
                source(:, nw + nc + 1:, :) = loop_b; vector(:, nw + nc + 1:, :) = loop_a
                do q = 1, size(loop_of)
                    k = nw + nc + loop_of(q)
                    inductance(k, nw + 1:nw + nc) = inductance(k, nw + 1:nw + nc) &
                        + matmul(along_loop(:, q), coil_a(:, :, points + q))
                    if (walled) inductance(k, :nw) = inductance(k, :nw) &
                        + matmul(along_loop(:, q), potential(:, :, size(coil) + q))
                end do
                inductance(:nw + nc, nw + nc + 1:) = &
                    conjg(transpose(inductance(nw + nc + 1:, :nw + nc)))
            end if
            inductance(:nw, nw + 1:nw + nc) = conjg(transpose(inductance(nw + 1:nw + nc, :nw)))
        end subroutine conductors

        subroutine keep(chosen)
            logical, intent(in) :: chosen(:)
            integer, allocatable :: list(:)
            integer :: l
            list = pack([(l, l=1, size(chosen))], chosen)
            coupling = coupling(:, list); decay = decay(list)
            if (allocated(wall_flow)) wall_flow = wall_flow(:, list)
            if (allocated(flow)) then
                flow = flow(:, list); current_field = current_field(:, :, list)
                modes = modes(:, list)
            end if
        end subroutine keep
    end subroutine vacuum_matrix

    subroutine linking_fields(equilibrium, op, hf, inverse, asymmetry, info, op_wall)
        ! Fields h_i without normal component on the surfaces and without
        ! current in the vacuum outside op, up to op_wall: of a net toroidal current in
        ! the plasma and, within a wall, of a net poloidal current. They are orthogonal
        ! to grad Phi. A field B1 = curl A1 has the energy c^H G^-1 c in them, with
        ! c_i = int B1.h_i dV = oint (n x A1).h_i dS and G_ij = int h_i.h_j dV per period.
        ! hf(:, k, i, s): h_i at point k of the inner (s = 1) and outer surface,
        ! inverse = G^-1.
        class(flux_equilibrium_t), intent(in) :: equilibrium
        type(toroidal_nystrom_t), intent(in) :: op
        real(dp), allocatable, intent(out) :: hf(:, :, :, :), inverse(:, :)
        real(dp), intent(out) :: asymmetry
        integer, intent(out) :: info
        type(toroidal_nystrom_t), intent(in), optional :: op_wall
        real(dp), parameter :: twopi = 2*acos(-1.0_dp)
        real(dp), allocatable :: a(:, :, :, :), u(:), grad(:, :)
        complex(dp), allocatable :: gi(:, :), gw(:, :), ui(:, :), uw(:, :)
        real(dp) :: gram(2, 2)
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
        if (nf == 1) then
            inverse = reshape([1/gram(1, 1)], [1, 1])
        else
            asymmetry = abs(gram(1, 2) - gram(2, 1))/sqrt(gram(1, 1)*gram(2, 2))
            gram(1, 2) = (gram(1, 2) + gram(2, 1))/2
            inverse = reshape([gram(2, 2), -gram(1, 2), -gram(1, 2), gram(1, 1)], &
                [2, 2])/(gram(1, 1)*gram(2, 2) - gram(1, 2)**2)
        end if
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
    end subroutine linking_fields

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
