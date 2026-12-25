module milca_vacuum_gradient
    ! Derivatives of the vacuum energy y^H W(gamma) x of two edge values in the equilibrium,
    ! the wall and the conductance (docs/stability-flux-coordinates.md, S3.50), W the matrix of
    ! milca_vacuum_family with the currents of resistive conductors at the rate gamma.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortfem_toroidal_nystrom, only: toroidal_nystrom_t, toroidal_nystrom_build, TNYS_OK
    use milca_coil_circuits, only: coil_circuits_t
    use milca_flux_chart, only: flux_point_t, flux_equilibrium_t
    use milca_ideal_flux, only: flux_space_t
    use milca_vacuum_family, only: vacuum_matrix
    implicit none
    private
    public :: vacuum_energy_gradient
    real(dp), parameter :: twopi = 2*acos(-1.0_dp)
contains
    subroutine vacuum_energy_gradient(space, equilibrium, grid, mu, left, right, rate, at, &
            point, wall, energy, currents, status, surface, conductance, kept, circuits)
        ! left, right: y and x in the unknowns of space. energy: Re y^H W x. at, point: points of
        ! the edge, grid(1) x grid(2) per period, and the derivatives of energy in their data.
        ! wall: those in the points of a closed wall. currents: sum over the wall currents of
        ! conjg(y_j) x_j. surface, conductance, kept, circuits: those of vacuum_matrix.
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
        complex(dp), allocatable :: matrix(:, :), fields(:, :, :), coupling(:, :), &
            on_wall(:, :, :, :), sy(:), sx(:)
        real(dp), allocatable :: decay(:)
        complex(dp) :: hy(3), hx(3), ay(3), ax(3), ty(2), tx(2), wave(space%nh)
        real(dp) :: skew, area(3), jac, weight, slope_jac, slope_b(2), orient, bt, bz
        type(flux_point_t) :: e
        integer :: i, j, k, nt, np
        nt = grid(1); np = grid(2)
        energy = 0; currents = 0
        call vacuum_matrix(equilibrium, space%nfp, space%m, space%n, nt, np, mu, .false., &
            matrix, skew, status, surface=surface, flux=allocated(space%potential_dof), &
            edge_field=fields, conductance=conductance, coupling=coupling, decay=decay, &
            kept=kept, circuits=circuits, wall_field=on_wall)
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
        do j = 1, np
            do i = 1, nt
                k = i + nt*(j - 1)
                at(:, k) = [1.0_dp, twopi*(i - 1)/nt, twopi*(j - 1)/(space%nfp*np)]
                call equilibrium%evaluate(1.0_dp, at(2, k), at(3, k), e)
                hy = matmul(fields(:, k, :), sy); hx = matmul(fields(:, k, :), sx)
                area = cross(e%xu(:, 2), e%xu(:, 3))
                jac = dot_product(e%xu(:, 1), area); orient = sign(1.0_dp, jac)
                area = orient*area
                wave = exp(cmplx(0, space%m*at(2, k) + space%n*at(3, k), dp))
                ay = displacement_and_potential(left, wave, jac)
                ax = displacement_and_potential(right, wave, jac)
                ty = matmul(transpose(e%xu(:, 2:3)), hy); tx = matmul(transpose(e%xu(:, 2:3)), hx)
                bt = e%psi1*(e%iota - e%lam(2)); bz = e%psi1*(1 + e%lam(1))
                weight = twopi**2/(nt*np*space%nfp)/mu
                energy = energy + weight*orient*real(conjg(ay(1)*bt + ay(3))*tx(1) &
                    + conjg(ay(1)*bz - ay(2))*tx(2), dp)
                slope_b = weight*orient*real(conjg(ay(1))*tx + ax(1)*conjg(ty), dp)
                slope_jac = -(slope_b(1)*bt + slope_b(2)*bz)/jac
                associate (s => point(k))
                    s%x = weight*stress(area, hy, hx)
                    s%xu(:, 1) = slope_jac*orient*area
                    s%xu(:, 2) = slope_jac*cross(e%xu(:, 3), e%xu(:, 1))
                    s%xu(:, 3) = slope_jac*cross(e%xu(:, 1), e%xu(:, 2))
                    s%psi1 = (slope_b(1)*bt + slope_b(2)*bz)/e%psi1
                    s%iota = slope_b(1)*e%psi1
                    s%lam(1) = slope_b(2)*e%psi1; s%lam(2) = -slope_b(1)*e%psi1
                end associate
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

    pure function stress(area, hy, hx) result(f)
        ! Re(hy^*.hx area - (area.hy)^* hx - (area.hx) hy^*)
        real(dp), intent(in) :: area(3)
        complex(dp), intent(in) :: hy(3), hx(3)
        real(dp) :: f(3)
        f = real(dot_product(hy, hx)*area - conjg(sum(area*hy))*hx - sum(area*hx)*conjg(hy), dp)
    end function stress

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
