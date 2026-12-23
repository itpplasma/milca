module milca_vacuum_family
    ! Vacuum outside the plasma edge for one mode family, up to infinity or to an
    ! ideal wall (docs/stability-flux-coordinates.md, free edge). The perturbed
    ! vacuum field is grad Phi. The edge displacement sets its normal component,
    !   sqrt(g) B1^rho = sqrt(g) B.grad xi^rho,
    ! and the vacuum adds 2 delta W_V = int |B1|^2/mu dV = -(1/mu) oint Phi
    ! dPhi/dn dS to the energy, a Hermitian form in the edge displacement.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortfem_toroidal_nystrom, only: toroidal_nystrom_t, toroidal_nystrom_build, &
        toroidal_nystrom_family_neumann, toroidal_nystrom_family_annulus, TNYS_OK
    use milca_flux_chart, only: flux_point_t, flux_equilibrium_t
    use milca_ideal_flux_leaves, only: flux_jets_array
    use fortnum_lapack_syev, only: fortnum_zhegv
    implicit none
    private
    public :: vacuum_matrix
contains
    subroutine vacuum_matrix(equilibrium, nfp, m, n, nt, np, mu, aligned, matrix, &
            asymmetry, status, wall, flux, conductance, coupling, decay)
        ! matrix(h1, h2) = 2 delta W_V per field period for the edge values of
        ! D^rho, or of B^2 D^rho for the aligned unknowns, of the harmonics
        ! exp(i(m theta + n zeta)), the integral of flux_assemble. nt x np
        ! points per period. asymmetry: largest deviation from a Hermitian
        ! matrix over the largest entry, an estimate of its error.
        ! The family n = 0 mod nfp is rejected: its field can link the torus,
        ! which a single-valued Phi does not describe.
        ! wall > 1: ideal wall, the edge with the distance of each point from the
        ! mean over theta of R and Z at its zeta multiplied by wall. A wall closer
        ! than a twentieth of the grid spacing is rejected.
        ! flux: the harmonics of sqrt(g) B1^rho follow those of the unknown, for
        ! the field of the vector potential of a resistive plasma.
        ! conductance > 0: the wall is thin with mu0 times conductivity times
        ! thickness = conductance, vacuum on both sides. For fields growing as
        ! exp(lambda t) the energy is
        !   matrix - sum_j coupling(:, j) coupling(:, j)^H/(lambda + decay(j))
        ! with the matrix of the ideal wall and the decay rates of the wall
        ! currents around an immobile ideal plasma (docs/stability-flux-coordinates.md,
        ! resistive wall).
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
        real(dp), parameter :: twopi = 2*acos(-1.0_dp)
        type(toroidal_nystrom_t) :: op, op_wall
        type(flux_point_t) :: e
        real(dp), allocatable :: x(:, :), w(:, :), wt(:, :), wz(:, :), bt(:, :), bz(:, :)
        complex(dp), allocatable :: g(:, :), phi(:, :), phi_wall(:, :), g_wall(:, :), &
            current(:, :)
        complex(dp) :: wave
        real(dp) :: jac, b(3), gb(3, 3), q(3), t(12, 12), theta, zeta, orient
        integer :: i, j, k, h, info, columns, fields
        status = 1; asymmetry = huge(1.0_dp)
        if (size(m) < 1 .or. size(n) /= size(m) .or. nfp < 1 .or. .not. mu > 0) return
        if (any(modulo(n - n(1), nfp) /= 0) .or. modulo(n(1), nfp) == 0) return
        if (nt <= 2*maxval(abs(m)) .or. np*nfp <= 2*maxval(abs(n))) return
        allocate (x(3, nt*np), w(nt, np), bt(nt, np), bz(nt, np))
        columns = size(m)
        if (present(flux)) columns = merge(2, 1, flux)*size(m)
        fields = columns
        if (present(conductance)) then
            if (.not. (present(wall) .and. present(coupling) .and. present(decay))) return
            if (.not. conductance > 0) return
            fields = columns + (2*(nt/3) + 1)*(2*(np/3) + 1)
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
        wt = matmul(op%dt, w); wz = transpose(matmul(op%dzp, transpose(w)))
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
        if (present(wall)) then
            if (.not. wall > 1) return
            call toroidal_nystrom_build(op_wall, wall_points(x, nt, np, wall), nt, np, &
                nfp, info, family=n(1))
            if (info /= TNYS_OK) return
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
        if (present(conductance)) then
            call wall_modes()
            if (info /= 0) return
        end if
        matrix = -op%ht*op%hz/mu*matmul(conjg(transpose(g)), phi(:, :columns))
        asymmetry = maxval(abs(matrix - conjg(transpose(matrix))))/maxval(abs(matrix))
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
            jump = element*matmul(conjg(transpose(g_wall(:, columns + 1:))), &
                phi_wall(:, columns + 1:) - outside)
            jump = (jump + conjg(transpose(jump)))/2
            resistance = element*matmul(conjg(transpose(current)), current)
            copy = resistance
            ! jump R z = area^2 conductance decay z, z^H R z = 1
            call fortnum_zhegv(2, 'V', 'U', nw, jump, nw, copy, nw, rate, work, size(work), &
                rwork, info)
            if (info /= 0) return
            coupling = matmul(matmul(element*matmul(conjg(transpose(g)), &
                phi(:, columns + 1:)), resistance), jump)/(area*sqrt(mu*conductance))
            decay = rate/(area**2*conductance)
            ! Wall modes that the edge does not excite, to well below the asymmetry.
            scale = maxval(sum(abs(coupling)**2, 1)/decay)
            call keep(sum(abs(coupling)**2, 1)/decay > 1e-10_dp*scale)
        end subroutine wall_modes

        subroutine keep(chosen)
            logical, intent(in) :: chosen(:)
            integer, allocatable :: list(:)
            integer :: l
            list = pack([(l, l=1, size(chosen))], chosen)
            coupling = coupling(:, list); decay = decay(list)
        end subroutine keep
    end subroutine vacuum_matrix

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
end module milca_vacuum_family
