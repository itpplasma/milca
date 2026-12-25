module milca_vacuum_gradient
    ! Derivatives of the vacuum energy y^H W(gamma) x of two edge values in the equilibrium,
    ! the wall and the conductance (docs/stability-flux-coordinates.md, S3.50), W the matrix of
    ! milca_vacuum_family with the currents of resistive conductors at the rate gamma.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortfem_toroidal_nystrom, only: toroidal_nystrom_t, toroidal_nystrom_build, TNYS_OK
    use milca_coil_circuits, only: coil_circuits_t, coil_stations, coil_family, &
        coil_family_gradient
    use milca_thin_wall, only: thin_wall_family, thin_wall_stations, thin_wall_family_gradient
    use milca_flux_chart, only: flux_point_t, flux_equilibrium_t
    use milca_ideal_flux, only: flux_space_t
    use milca_vacuum_family, only: vacuum_matrix
    implicit none
    private
    public :: vacuum_energy_gradient, edge_energy_gradient
    real(dp), parameter :: twopi = 2*acos(-1.0_dp)
contains
    subroutine vacuum_energy_gradient(space, equilibrium, grid, mu, left, right, rate, at, &
            point, wall, energy, currents, status, surface, conductance, kept, circuits, coils)
        ! left, right: y and x in the unknowns of space. energy: Re y^H W x. at, point: points of
        ! the edge, grid(1) x grid(2) per period, and the derivatives of energy in their data.
        ! wall: those in the points of a wall. currents: sum over the wall currents of
        ! conjg(y_j) x_j. surface, conductance, kept, circuits: those of vacuum_matrix. coils: derivatives
        ! in the first point of each segment of circuits%coils, each coil moved alone.
        !
        ! The energy is stationary in the curl-free field H,
        !   -int Hy^*.Hx + int (n x Ay)^*.Hx + int Hy^*.(n x Ax)
        ! over vacuum and edge, reached by the perturbed fields. Its change is that of these
        ! integrals at fixed H: no operator of the vacuum is differentiated. It is also
        ! stationary in the currents of walls and coils, whose field is part of H.
        type(flux_space_t), intent(in) :: space
        class(flux_equilibrium_t), intent(in) :: equilibrium
        integer, intent(in) :: grid(2)
        real(dp), intent(in) :: mu
        complex(dp), intent(in) :: left(:), right(:), rate
        real(dp), intent(out) :: at(:, :)
        type(flux_point_t), intent(out) :: point(:)
        real(dp), allocatable, intent(out) :: wall(:, :)
        real(dp), intent(out) :: energy
        complex(dp), intent(out) :: currents
        integer, intent(out) :: status
        real(dp), intent(in), optional :: surface(:, :), conductance
        logical, intent(in), optional :: kept(:, :)
        type(coil_circuits_t), intent(in), optional :: circuits
        real(dp), allocatable, intent(out), optional :: coils(:, :)
        complex(dp), allocatable :: flowing(:, :)
        complex(dp), allocatable :: matrix(:, :), fields(:, :, :), coupling(:, :), &
            on_wall(:, :, :, :), sy(:), sx(:)
        real(dp), allocatable :: decay(:)
        complex(dp) :: hy(3), hx(3), wave(space%nh)
        real(dp) :: skew, jac
        type(flux_point_t) :: e
        integer :: i, j, k, nt, np
        nt = grid(1); np = grid(2)
        energy = 0; currents = 0
        call vacuum_matrix(equilibrium, space%nfp, space%m, space%n, nt, np, mu, .false., &
            matrix, skew, status, surface=surface, flux=allocated(space%potential_dof), &
            edge_field=fields, conductance=conductance, coupling=coupling, decay=decay, &
            kept=kept, circuits=circuits, wall_field=on_wall, &
            conductor_current=flowing)
        if (status /= 0) return
        sy = edge_sources(left, conjg(rate)); sx = edge_sources(right, rate)
        if (allocated(decay)) then
            i = size(matrix, 1)
            currents = dot_product(sy(i + 1:), sx(i + 1:))
        end if
        if (allocated(on_wall)) then
            call move_wall(status)
            if (status /= 0) return
        end if
        if (present(circuits) .or. present(kept)) then
            call move_conductors(status)
            if (status /= 0) return
        end if
        do j = 1, np
            do i = 1, nt
                k = i + nt*(j - 1)
                at(:, k) = [1.0_dp, twopi*(i - 1)/nt, twopi*(j - 1)/(space%nfp*np)]
                call equilibrium%evaluate(1.0_dp, at(2, k), at(3, k), e)
                hy = matmul(fields(:, k, :), sy); hx = matmul(fields(:, k, :), sx)
                jac = dot_product(e%xu(:, 1), cross(e%xu(:, 2), e%xu(:, 3)))
                wave = exp(cmplx(0, space%m*at(2, k) + space%n*at(3, k), dp))
                call edge_energy_gradient(e, twopi**2/(nt*np*space%nfp)/mu, hy, hx, &
                    displacement_and_potential(left, wave, jac), &
                    displacement_and_potential(right, wave, jac), energy, point(k))
            end do
        end do
    contains
        function edge_sources(x, gamma) result(s)
            ! Unknowns of vacuum_matrix and the wall currents they drive at the rate gamma
            complex(dp), intent(in) :: x(:), gamma
            complex(dp), allocatable :: s(:)
            integer :: h
            allocate (s(size(matrix, 1)))
            s(:space%nh) = x(space%radial_dof(space%nr, :))
            if (allocated(space%potential_dof)) then
                associate (a => space%potential_dof(space%nr, :, :))
                    do h = 1, space%nh
                        if (space%m(h) == 0 .and. space%n(h) == 0) then
                            s(space%nh + h) = x(a(h, 3)); s(2*space%nh + 1) = x(a(h, 2))
                        else
                            s(space%nh + h) = cmplx(0, space%m(h), dp)*x(a(h, 3)) &
                                - cmplx(0, space%n(h), dp)*x(a(h, 2))
                        end if
                    end do
                end associate
            end if
            if (allocated(decay)) s = [s, matmul(conjg(transpose(coupling)), s)/(decay + gamma)]
        end function edge_sources

        function displacement_and_potential(x, wave, jac) result(a)
            ! xi^rho, a_theta and a_zeta at a point of the edge
            complex(dp), intent(in) :: x(:), wave(:)
            real(dp), intent(in) :: jac
            complex(dp) :: a(3)
            a = 0
            a(1) = sum(wave*x(space%radial_dof(space%nr, :)))/jac
            if (.not. allocated(space%potential_dof)) return
            a(2) = sum(wave*x(space%potential_dof(space%nr, :, 2)))
            a(3) = sum(wave*x(space%potential_dof(space%nr, :, 3)))
        end function displacement_and_potential

        subroutine move_conductors(info)
            ! The currents of an open wall come before those of the coils.
            integer, intent(out) :: info
            complex(dp), allocatable :: iy(:), ix(:), by(:, :), bx(:, :), unit_field(:, :, :), &
                unused(:, :), unused_too(:, :)
            real(dp), allocatable :: x(:, :), unused_points(:, :), unused_steps(:, :)
            logical, allocatable :: cells(:, :)
            integer, allocatable :: coil(:)
            real(dp) :: ohm
            integer :: nc, nw
            iy = matmul(flowing, sy); ix = matmul(flowing, sx)
            nw = 0; info = 0
            if (present(surface)) then
                allocate (cells(nt, np), source=.true.)
                if (present(kept)) cells = kept
                x = thin_wall_stations(surface, nt, np, space%nfp, cells)
                allocate (by(3, size(x, 2)), bx(3, size(x, 2)))
                call field_outside(x, by, bx, info)
                if (info /= 0) return
                nw = size(iy)
                if (present(circuits)) then
                    call coil_family(circuits, space%nfp, space%n(1), mu, x, unused, unused_too, &
                        unit_field, unused_points, unused_steps, coil, info)
                    if (info /= 0) return
                    nc = size(unit_field, 2); nw = nw - nc
                    by = by + combined(unit_field, iy(nw + 1:)); bx = bx + combined(unit_field, ix(nw + 1:))
                end if
                ohm = 0
                if (present(conductance)) ohm = mu/conductance
                call thin_wall_family_gradient(surface, nt, np, space%nfp, space%n(1), cells, mu, &
                    ohm, rate, iy(:nw), ix(:nw), by, bx, wall, info)
                if (info /= 0) return
                deallocate (by, bx)
            end if
            if (.not. (present(circuits) .and. present(coils))) return
            x = coil_stations(circuits%coils)
            allocate (by(3, size(x, 2)), bx(3, size(x, 2)))
            call field_outside(x, by, bx, info)
            if (info /= 0) return
            if (nw > 0) then
                call thin_wall_family(surface, nt, np, space%nfp, space%n(1), cells, mu, mu, x, &
                    unused, unused_too, unit_field, info)
                if (info /= 0) return
                by = by + combined(unit_field, iy(:nw)); bx = bx + combined(unit_field, ix(:nw))
            end if
            call coil_family_gradient(circuits, space%nfp, space%n(1), mu, rate, iy(nw + 1:), &
                ix(nw + 1:), by, bx, coils, info)
        end subroutine move_conductors

        subroutine field_outside(x, by, bx, info)
            ! Field of the plasma at points x off its edge, from the total field H there: that of the
            ! charge n.H and the current n x H, to which currents outside add nothing.
            real(dp), intent(in) :: x(:, :)
            complex(dp), intent(out) :: by(:, :), bx(:, :)
            integer, intent(out) :: info
            type(toroidal_nystrom_t) :: op
            complex(dp) :: h(3, 2), sum_of(3, 2), phase
            real(dp) :: points(3, nt*np), angle, source(3), normal(3), r(3), kernel
            complex(dp), allocatable :: charge(:, :), sheets(:, :, :)
            real(dp), allocatable :: from(:, :)
            integer :: p, q, l, side
            do l = 1, nt*np
                call equilibrium%evaluate(1.0_dp, twopi*modulo(l - 1, nt)/nt, &
                    twopi*((l - 1)/nt)/(space%nfp*np), e)
                points(:, l) = e%x
            end do
            call toroidal_nystrom_build(op, points, nt, np, space%nfp, info)
            if (info /= TNYS_OK) return
            info = 0
            allocate (charge(2, nt*np*space%nfp), sheets(3, 2, nt*np*space%nfp), &
                from(3, nt*np*space%nfp))
            do p = 0, space%nfp - 1
                angle = twopi*p/space%nfp; phase = exp(cmplx(0, space%n(1)*angle, dp))
                do l = 1, nt*np
                    q = l + p*nt*np
                    h(:, 1) = matmul(fields(:, l, :), sy); h(:, 2) = matmul(fields(:, l, :), sx)
                    from(:, q) = turned(points(:, l), angle)
                    normal = turned(op%normal(:, l), angle)*op%jac(l)*op%ht*op%hz/(2*twopi)
                    do side = 1, 2
                        h(:, side) = phase*cmplx(turned(real(h(:, side), dp), angle), &
                            turned(aimag(h(:, side)), angle), dp)
                        charge(side, q) = sum(normal*h(:, side))
                        sheets(:, side, q) = sheet(normal, h(:, side))
                    end do
                end do
            end do
            !$omp parallel do private(q, r, kernel, source, sum_of, side)
            do l = 1, size(x, 2)
                sum_of = 0
                do q = 1, size(from, 2)
                    r = x(:, l) - from(:, q); kernel = 1/norm2(r)**3
                    source = kernel*r
                    do side = 1, 2
                        sum_of(:, side) = sum_of(:, side) + charge(side, q)*source &
                            - sheet(source, sheets(:, side, q))
                    end do
                end do
                by(:, l) = sum_of(:, 1); bx(:, l) = sum_of(:, 2)
            end do
        end subroutine field_outside

        subroutine move_wall(info)
            ! At rest in the potential A, the energy changes with a wall moved by d as if A moved
            ! along: by the magnetic stress on both sides, n out of the region, and in a
            ! resistive wall by the metric in rate conductance int Ay_t^*.Ax_t dS,
            ! |A_t| = |n x [B]|/(rate conductance).
            integer, intent(out) :: info
            type(toroidal_nystrom_t) :: op
            complex(dp) :: by(3, 2), bx(3, 2), jy(3), jx(3), uy(2), ux(2), density, factor
            real(dp) :: pull(3, nt*np, 2), metric(2, 2), angle, along(3), turned(3), element
            integer :: side, p, i2, k2
            call toroidal_nystrom_build(op, surface, nt, np, space%nfp, info)
            if (info /= TNYS_OK) return
            info = 0
            element = op%ht*op%hz/mu
            allocate (wall(3, nt*np), source=0.0_dp)
            factor = 0
            if (present(conductance)) factor = element/(rate*conductance)
            pull = 0
            do k = 1, nt*np
                associate (n => op%normal(:, k), jac => op%jac(k), xt => op%xt(:, k), &
                        xz => op%xz(:, k))
                    do side = 1, 2
                        by(:, side) = matmul(on_wall(:, k, :, side), sy)
                        bx(:, side) = matmul(on_wall(:, k, :, side), sx)
                        wall(:, k) = wall(:, k) &
                            - (3 - 2*side)*element*jac*stress(n, by(:, side), bx(:, side))
                    end do
                    if (.not. present(conductance)) cycle
                    jy = sheet(n, by(:, 2) - by(:, 1)); jx = sheet(n, bx(:, 2) - bx(:, 1))
                    metric(1, :) = [dot_product(xz, xz), -dot_product(xt, xz)]/jac**2
                    metric(2, :) = [metric(1, 2), dot_product(xt, xt)/jac**2]
                    uy = matmul(metric, [sum(xt*jy), sum(xz*jy)])
                    ux = matmul(metric, [sum(xt*jx), sum(xz*jx)])
                    density = dot_product(jy, jx)
                    do p = 1, 2
                        pull(:, k, p) = jac*real(factor*(density*(metric(p, 1)*xt + metric(p, 2)*xz) &
                            - conjg(uy(p))*jx - ux(p)*conjg(jy)), dp)
                    end do
                end associate
            end do
            if (.not. present(conductance)) return
            ! Transposed derivatives of the displacement, which turns with the field periods
            do k2 = 1, np
                do i2 = 1, nt
                    along = 0
                    do i = 1, nt
                        along = along + op%dt(i, i2)*pull(:, i + (k2 - 1)*nt, 1)
                    end do
                    do p = 0, space%nfp - 1
                        angle = twopi*p/space%nfp
                        turned = 0
                        do j = 1, np
                            turned = turned + op%dzf(j, k2 + p*np)*pull(:, i2 + (j - 1)*nt, 2)
                        end do
                        along = along + [cos(angle)*turned(1) + sin(angle)*turned(2), &
                            cos(angle)*turned(2) - sin(angle)*turned(1), turned(3)]
                    end do
                    k = i2 + (k2 - 1)*nt
                    wall(:, k) = wall(:, k) + along
                end do
            end do
        end subroutine move_wall
    end subroutine vacuum_energy_gradient

    pure subroutine edge_energy_gradient(e, weight, hy, hx, ay, ax, energy, s)
        ! Edge term of the energy above at one point, added to energy, and the derivatives of the
        ! energy in the data of that point at fixed fields hy, hx. ay, ax: xi^rho, a_theta and
        ! a_zeta, whose xi^rho is the unknown over the Jacobian.
        type(flux_point_t), intent(in) :: e
        real(dp), intent(in) :: weight
        complex(dp), intent(in) :: hy(3), hx(3), ay(3), ax(3)
        real(dp), intent(inout) :: energy
        type(flux_point_t), intent(out) :: s
        complex(dp) :: ty(2), tx(2)
        real(dp) :: area(3), jac, slope_jac, slope_b(2), orient, bt, bz
        area = cross(e%xu(:, 2), e%xu(:, 3))
        jac = dot_product(e%xu(:, 1), area); orient = sign(1.0_dp, jac)
        area = orient*area
        ty = matmul(transpose(e%xu(:, 2:3)), hy); tx = matmul(transpose(e%xu(:, 2:3)), hx)
        bt = e%psi1*(e%iota - e%lam(2)); bz = e%psi1*(1 + e%lam(1))
        energy = energy + weight*orient*real(conjg(ay(1)*bt + ay(3))*tx(1) &
            + conjg(ay(1)*bz - ay(2))*tx(2), dp)
        slope_b = weight*orient*real(conjg(ay(1))*tx + ax(1)*conjg(ty), dp)
        slope_jac = -(slope_b(1)*bt + slope_b(2)*bz)/jac
        s%x = weight*stress(area, hy, hx)
        s%xu(:, 1) = slope_jac*orient*area
        s%xu(:, 2) = slope_jac*cross(e%xu(:, 3), e%xu(:, 1))
        s%xu(:, 3) = slope_jac*cross(e%xu(:, 1), e%xu(:, 2))
        s%psi1 = (slope_b(1)*bt + slope_b(2)*bz)/e%psi1
        s%iota = slope_b(1)*e%psi1
        s%lam(1) = slope_b(2)*e%psi1; s%lam(2) = -slope_b(1)*e%psi1
    end subroutine edge_energy_gradient

    pure function stress(area, hy, hx) result(f)
        ! Re(hy^*.hx area - (area.hy)^* hx - (area.hx) hy^*)
        real(dp), intent(in) :: area(3)
        complex(dp), intent(in) :: hy(3), hx(3)
        real(dp) :: f(3)
        f = real(dot_product(hy, hx)*area - conjg(sum(area*hy))*hx - sum(area*hx)*conjg(hy), dp)
    end function stress

    pure function combined(unit_field, current) result(field)
        complex(dp), intent(in) :: unit_field(:, :, :), current(:)
        complex(dp) :: field(3, size(unit_field, 3))
        integer :: q
        do q = 1, size(field, 2)
            field(:, q) = matmul(unit_field(:, :, q), current)
        end do
    end function combined

    pure function turned(x, angle) result(y)
        real(dp), intent(in) :: x(3), angle
        real(dp) :: y(3)
        y = [x(1)*cos(angle) - x(2)*sin(angle), x(1)*sin(angle) + x(2)*cos(angle), x(3)]
    end function turned

    pure function sheet(n, jump) result(j)
        real(dp), intent(in) :: n(3)
        complex(dp), intent(in) :: jump(3)
        complex(dp) :: j(3)
        j = cmplx(cross(n, real(jump, dp)), cross(n, aimag(jump)), dp)
    end function sheet

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function cross
end module milca_vacuum_gradient
