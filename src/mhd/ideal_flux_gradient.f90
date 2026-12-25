module milca_ideal_flux_gradient
    ! Derivatives of an ideal eigenvalue in the equilibrium
    ! (docs/stability-flux-coordinates.md, "Derivatives of the growth rate").
    ! For K x = lambda M x with x^H M x = 1 and K, M Hermitian,
    ! d lambda = x^H (dK - lambda dM) x. On the quadrature of flux_assemble
    ! this is a sum over points of a generated gradient times the change of the
    ! point data, so one pass serves every parameter of the equilibrium.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortnum_quadrature, only: gauss_legendre_ab
    use milca_flux_chart, only: flux_point_t, flux_equilibrium_t
    use milca_ideal_flux, only: flux_space_t, density_jets
    use milca_ideal_flux_leaves, only: flux_energy_gradient_array
    use fortfem_toroidal_nystrom, only: toroidal_nystrom_t, toroidal_nystrom_build, TNYS_OK
    use milca_vacuum_family, only: vacuum_matrix
    use milca_coil_circuits, only: coil_circuits_t
    implicit none
    private
    public :: flux_gradient_t, flux_eigenvalue_gradient, flux_eigenvalue_jvp, flux_point_dot

    !> Derivative of an eigenvalue in the equilibrium data at a set of points.
    type :: flux_gradient_t
        !> (rho, theta, zeta) of each point.
        real(dp), allocatable :: at(:, :)
        !> Weighted derivatives in the fields of flux_point_t. That in the
        !> symmetric xuu(:, u, v) stands at u <= v, zero below.
        type(flux_point_t), allocatable :: point(:)
        !> Eigenvalue equation in the eigenvector, zero for an eigenpair.
        real(dp) :: defect = 0
        !> Derivative in the logarithm of the conductance of a resistive wall and coils.
        real(dp) :: conductance = 0
        !> Derivative in the logarithm of the resistivity (milca_resistive_gradient).
        real(dp) :: resistivity = 0
        !> Derivatives in the points of a closed wall, (3, point).
        real(dp), allocatable :: wall(:, :)
    end type flux_gradient_t
contains
    subroutine flux_eigenvalue_gradient(space, equilibrium, gam, mu, lambda, x, &
            gradient, status, vacuum_grid, surface, conductance, kept, circuits)
        ! Not for an aligned space, whose basis depends on the equilibrium.
        ! vacuum_grid: points of the vacuum matrix of a space with a free edge, in theta and
        ! in zeta per period. surface: the points of its wall. gradient%wall holds the derivatives
        ! in them for a closed wall, those of point and vmec_gradient_t belong to conductors at
        ! rest. conductance, kept, circuits: those of vacuum_matrix. With a resistive wall or
        ! resistive coils lambda is -gamma^2 for the growth rate gamma of the mode x of
        ! wall_growth, and gradient%conductance belongs to all conductors together.
        type(flux_space_t), intent(in) :: space
        class(flux_equilibrium_t), intent(in) :: equilibrium
        real(dp), intent(in) :: gam, mu, lambda
        complex(dp), intent(in) :: x(:)
        type(flux_gradient_t), intent(out) :: gradient
        integer, intent(out) :: status
        integer, intent(in), optional :: vacuum_grid(2)
        real(dp), intent(in), optional :: surface(:, :), conductance
        logical, intent(in), optional :: kept(:, :)
        type(coil_circuits_t), intent(in), optional :: circuits
        real(dp), parameter :: twopi = 2*acos(-1.0_dp)
        real(dp) :: xq(space%degree + 3), wq(space%degree + 3), wa, defect, currents, rate
        integer :: el, iq, i, j, k, nq, na, ne, nv, ok, bad
        logical :: resistive
        status = 1
        if (size(x) /= space%ndof .or. space%aligned) return
        if (allocated(space%potential_dof)) return
        resistive = present(conductance)
        if (present(circuits)) resistive = resistive .or. circuits%resistance > 0
        if (allocated(space%wall_decay) .neqv. resistive) return
        if (resistive .and. .not. lambda < 0) return
        if (allocated(space%vacuum) .neqv. present(vacuum_grid)) return
        nq = size(xq); na = space%ntheta*space%nzeta
        ne = na*nq*(size(space%edges) - 1); nv = 0
        if (present(vacuum_grid)) nv = product(vacuum_grid)
        allocate (gradient%at(3, ne + nv))
        allocate (gradient%point(size(gradient%at, 2)))
        wa = twopi/space%ntheta*(twopi/(space%nfp*space%nzeta))
        bad = 0; defect = 0
        !$omp parallel do default(shared) schedule(dynamic) reduction(+: bad, defect) &
        !$omp private(iq, i, j, k, xq, wq, ok)
        do el = 1, size(space%edges) - 1
            call gauss_legendre_ab(nq, space%edges(el - 1), space%edges(el), xq, wq)
            do iq = 1, nq
                do j = 1, space%nzeta
                    do i = 1, space%ntheta
                        k = i + space%ntheta*(j - 1) + na*(iq - 1 + nq*(el - 1))
                        gradient%at(:, k) = [xq(iq), twopi*(i - 1)/space%ntheta, &
                            twopi*(j - 1)/(space%nfp*space%nzeta)]
                        call add_point(gradient%at(:, k), wq(iq)*wa, gradient%point(k), &
                            defect, ok)
                        bad = bad + ok
                    end do
                end do
            end do
        end do
        !$omp end parallel do
        if (nv > 0) then
            call add_vacuum(vacuum_grid(1), vacuum_grid(2), ok)
            if (ok /= 0) return
        end if
        gradient%defect = defect
        if (resistive) then
            ! The energy Q(x, gamma) vanishes. Its derivative in gamma is that of gamma^2 x^H M x
            ! and the sum of |y|^2 over the wall currents y.
            rate = sqrt(-lambda)
            gradient%conductance = rate*currents
            call scale_points(2*rate/(2*rate + currents))
        end if
        if (bad == 0 .and. ieee_is_finite(defect)) status = 0
    contains
        subroutine add_point(at, weight, slope, defect, ok)
            real(dp), intent(in) :: at(3), weight
            type(flux_point_t), intent(out) :: slope
            real(dp), intent(inout) :: defect
            integer, intent(out) :: ok
            type(flux_point_t) :: e
            complex(dp) :: jets(12)
            real(dp) :: part(12), energy, jac, dxu(3, 3), dxuu(3, 3, 3), ds(7), dlam(7), w
            integer :: half
            call density_jets(space, x, at(1), at(2), at(3), jets, ok)
            if (ok /= 0) return
            call equilibrium%evaluate(at(1), at(2), at(3), e)
            ! The form is real, so real and imaginary part of the mode add.
            do half = 1, 2
                part = real(merge(jets, (0.0_dp, -1.0_dp)*jets, half == 1), dp)
                call flux_energy_gradient_array(e%xu, e%xuu, [e%psi1, e%psi2, e%iota, &
                    e%iota1, e%pp, e%p, e%density], e%lam, gam, mu, lambda, part, energy, &
                    jac, dxu, dxuu, ds, dlam)
                w = sign(weight, jac)
                defect = defect + w*energy
                slope%xu = slope%xu + w*dxu; slope%xuu = slope%xuu + w*dxuu
                slope%lam = slope%lam + w*dlam
                slope%psi1 = slope%psi1 + w*ds(1); slope%psi2 = slope%psi2 + w*ds(2)
                slope%iota = slope%iota + w*ds(3); slope%iota1 = slope%iota1 + w*ds(4)
                slope%pp = slope%pp + w*ds(5); slope%p = slope%p + w*ds(6)
                slope%density = slope%density + w*ds(7)
            end do
        end subroutine add_point

        subroutine scale_points(factor)
            real(dp), intent(in) :: factor
            gradient%conductance = factor*gradient%conductance
            if (allocated(gradient%wall)) gradient%wall = factor*gradient%wall
            do k = 1, size(gradient%point)
                associate (s => gradient%point(k))
                    s%x = factor*s%x; s%xu = factor*s%xu; s%xuu = factor*s%xuu
                    s%lam = factor*s%lam; s%psi1 = factor*s%psi1; s%psi2 = factor*s%psi2
                    s%iota = factor*s%iota; s%iota1 = factor*s%iota1
                    s%p = factor*s%p; s%pp = factor*s%pp; s%density = factor*s%density
                end associate
            end do
        end subroutine scale_points

        subroutine add_vacuum(nt, np, ok)
            ! The vacuum energy is the maximum over the curl-free fields H of
            ! -int |H|^2 + 2 Re int B1.H^* and the second integral one over the edge, with
            ! H = B1 at the maximum. Its change is that of these integrals at fixed H:
            ! no operator of the vacuum is differentiated. The energy is also stationary in the
            ! currents of walls and coils, whose field is part of H.
            integer, intent(in) :: nt, np
            integer, intent(out) :: ok
            complex(dp), allocatable :: matrix(:, :), fields(:, :, :), edge(:), coupling(:, :), &
                sources(:), on_wall(:, :, :, :)
            real(dp), allocatable :: decay(:)
            complex(dp) :: field(3), xi, flux, along(2)
            real(dp) :: skew, area(3), jac, weight, slope_jac, slope_b(2), orient, bt, bz
            type(flux_point_t) :: e
            integer :: h
            call vacuum_matrix(equilibrium, space%nfp, space%m, space%n, nt, np, mu, .false., &
                matrix, skew, ok, surface=surface, edge_field=fields, conductance=conductance, &
                coupling=coupling, decay=decay, kept=kept, circuits=circuits, wall_field=on_wall)
            if (ok /= 0) return
            edge = x(space%radial_dof(space%nr, :))
            sources = edge
            if (resistive) then
                sources = matmul(conjg(transpose(coupling)), edge)/(decay + sqrt(-lambda))
                currents = sum(abs(sources)**2)
                sources = [edge, sources]
            end if
            if (allocated(on_wall)) call move_wall(nt, np, sources, on_wall)
            do j = 1, np
                do i = 1, nt
                    k = ne + i + nt*(j - 1)
                    gradient%at(:, k) = [1.0_dp, twopi*(i - 1)/nt, twopi*(j - 1)/(space%nfp*np)]
                    call equilibrium%evaluate(1.0_dp, gradient%at(2, k), gradient%at(3, k), e)
                    field = matmul(fields(:, i + nt*(j - 1), :), sources)
                    area = cross(e%xu(:, 2), e%xu(:, 3))
                    jac = dot_product(e%xu(:, 1), area); orient = sign(1.0_dp, jac)
                    area = orient*area
                    xi = sum(edge*[(exp(cmplx(0, space%m(h)*gradient%at(2, k) &
                        + space%n(h)*gradient%at(3, k), dp)), h=1, space%nh)])/jac
                    flux = sum(area*field)
                    along = matmul(transpose(e%xu(:, 2:3)), field)
                    bt = e%psi1*(e%iota - e%lam(2)); bz = e%psi1*(1 + e%lam(1))
                    weight = twopi**2/(nt*np*space%nfp)/mu
                    defect = defect + weight*orient*real(xi*conjg(bt*along(1) + bz*along(2)), dp)
                    slope_b = 2*weight*orient*real(xi*conjg(along), dp)
                    slope_jac = -(slope_b(1)*bt + slope_b(2)*bz)/jac
                    associate (s => gradient%point(k))
                        s%x = weight*(sum(abs(field)**2)*area - 2*real(conjg(flux)*field, dp))
                        s%xu(:, 1) = slope_jac*orient*area
                        s%xu(:, 2) = slope_jac*cross(e%xu(:, 3), e%xu(:, 1))
                        s%xu(:, 3) = slope_jac*cross(e%xu(:, 1), e%xu(:, 2))
                        s%psi1 = (slope_b(1)*bt + slope_b(2)*bz)/e%psi1
                        s%iota = slope_b(1)*e%psi1
                        s%lam(1) = slope_b(2)*e%psi1; s%lam(2) = -slope_b(1)*e%psi1
                    end associate
                end do
            end do
        end subroutine add_vacuum

        subroutine move_wall(nt, np, sources, fields)
            ! At rest in the potential A, the energy changes with a wall moved by d as if A moved
            ! along: by the magnetic stress on both sides,
            !   int 2 Re (B.n)^* (B.d) - |B|^2 d.n dS, n out of the region,
            ! and in a resistive wall by the metric in rate conductance int |A_t|^2 dS,
            ! |A_t| = |n x [B]|/(rate conductance).
            integer, intent(in) :: nt, np
            complex(dp), intent(in) :: sources(:), fields(:, :, :, :)
            type(toroidal_nystrom_t) :: wall
            complex(dp) :: b(3, 2), sheet(3), upper(2)
            real(dp) :: pull(3, nt*np, 2), metric(2, 2), density, angle, along(3), weight
            integer :: info, side, p, i2, k2
            call toroidal_nystrom_build(wall, surface, nt, np, space%nfp, info)
            if (info /= TNYS_OK) return
            weight = wall%ht*wall%hz/mu
            allocate (gradient%wall(3, nt*np), source=0.0_dp)
            pull = 0
            do k = 1, nt*np
                associate (n => wall%normal(:, k), jac => wall%jac(k), xt => wall%xt(:, k), &
                        xz => wall%xz(:, k))
                    do side = 1, 2
                        b(:, side) = matmul(fields(:, k, :, side), sources)
                        gradient%wall(:, k) = gradient%wall(:, k) + (3 - 2*side)*weight*jac &
                            *(2*real(conjg(sum(n*b(:, side)))*b(:, side), dp) &
                            - sum(abs(b(:, side))**2)*n)
                    end do
                    if (.not. present(conductance)) cycle
                    b(:, 1) = b(:, 2) - b(:, 1)
                    sheet = [n(2)*b(3, 1) - n(3)*b(2, 1), n(3)*b(1, 1) - n(1)*b(3, 1), &
                        n(1)*b(2, 1) - n(2)*b(1, 1)]
                    metric(1, :) = [dot_product(xz, xz), -dot_product(xt, xz)]/jac**2
                    metric(2, :) = [metric(1, 2), dot_product(xt, xt)/jac**2]
                    upper = matmul(metric, [sum(xt*sheet), sum(xz*sheet)])
                    density = sum(abs(sheet)**2)
                    pull(:, k, 1) = jac*(density*(metric(1, 1)*xt + metric(1, 2)*xz) &
                        - 2*real(conjg(upper(1))*sheet, dp))
                    pull(:, k, 2) = jac*(density*(metric(2, 1)*xt + metric(2, 2)*xz) &
                        - 2*real(conjg(upper(2))*sheet, dp))
                end associate
            end do
            if (.not. present(conductance)) return
            pull = weight/(sqrt(-lambda)*conductance)*pull
            ! Transposed derivatives of the displacement, which turns with the field periods
            do k2 = 1, np
                do i2 = 1, nt
                    along = 0
                    do i = 1, nt
                        along = along + wall%dt(i, i2)*pull(:, i + (k2 - 1)*nt, 1)
                    end do
                    do p = 0, space%nfp - 1
                        angle = twopi*p/space%nfp
                        sheet = 0
                        do j = 1, np
                            sheet = sheet + wall%dzf(j, k2 + p*np)*pull(:, i2 + (j - 1)*nt, 2)
                        end do
                        along = along + real([cos(angle)*sheet(1) + sin(angle)*sheet(2), &
                            cos(angle)*sheet(2) - sin(angle)*sheet(1), sheet(3)], dp)
                    end do
                    k = i2 + (k2 - 1)*nt
                    gradient%wall(:, k) = gradient%wall(:, k) + along
                end do
            end do
        end subroutine move_wall
    end subroutine flux_eigenvalue_gradient

    real(dp) function flux_eigenvalue_jvp(gradient, tangent) result(change)
        ! Change of the eigenvalue for the change of the equilibrium whose point
        ! data tangent evaluates, at fixed label rho and angles.
        type(flux_gradient_t), intent(in) :: gradient
        class(flux_equilibrium_t), intent(in) :: tangent
        type(flux_point_t) :: e
        integer :: k
        change = 0
        !$omp parallel do default(shared) private(e) reduction(+: change)
        do k = 1, size(gradient%point)
            call tangent%evaluate(gradient%at(1, k), gradient%at(2, k), gradient%at(3, k), e)
            change = change + flux_point_dot(gradient%point(k), e)
        end do
        !$omp end parallel do
    end function flux_eigenvalue_jvp

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function cross

    pure real(dp) function flux_point_dot(g, e) result(product)
        ! Derivatives times a change of the equilibrium data at one point.
        type(flux_point_t), intent(in) :: g, e
        product = dot_product(g%x, e%x) + sum(g%xu*e%xu) + sum(g%xuu*e%xuu) &
            + sum(g%lam*e%lam) + sum(g%lam0*e%lam0) &
            + g%psi1*e%psi1 + g%psi2*e%psi2 + g%iota*e%iota + g%iota1*e%iota1 &
            + g%pp*e%pp + g%p*e%p + g%density*e%density
    end function flux_point_dot
end module milca_ideal_flux_gradient
