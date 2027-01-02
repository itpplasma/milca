module milca_mrx_coils
    ! Free-boundary data of a relaxed equilibrium from filament coils
    ! (docs/equilibrium-mrxmhd.md): on the computational boundary x (cos R, sin
    ! Z and, without stellarator symmetry, sin R, cos Z coefficients on the
    ! modes of map) the coil normal field b^rho = B . (dX/dtheta x dX/dphi) as
    ! sin coefficients bn and cos coefficients bnc, and the toroidal
    ! circulation c_phi = oint B . dX/dphi dphi averaged over theta.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, analyse
    use milca_coils_3d, only: coil_set_t, coil_set_b_cart
    implicit none
    private
    public :: mrx_coil_boundary, mrx_coils_symmetric
    real(dp), parameter :: pi = acos(-1.0_dp)
contains
    subroutine mrx_coil_boundary(map, x, coils, currents, bn, bnc, c_phi)
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: x(:, :), currents(:)
        type(coil_set_t), intent(in) :: coils
        real(dp), intent(out) :: bn(:), bnc(:), c_phi
        real(dp) :: g(map%ntheta, map%nphi), xt(3), xp(3), bc(3), b(3), r, z, rt, zt, rp, zp
        real(dp) :: ph, cs, sn, nn, mm
        complex(dp) :: spec(-map%mpol:map%mpol, -map%ntor:map%ntor)
        integer :: i, j, k
        c_phi = 0
        !$omp parallel do collapse(2) private(r, z, rt, zt, rp, zp, k, ph, cs, sn, nn, mm, bc, b, xt, xp) &
        !$omp reduction(+:c_phi)
        do j = 1, map%nphi
            do i = 1, map%ntheta
                r = 0; z = 0; rt = 0; zt = 0; rp = 0; zp = 0
                do k = 1, map%nmode
                    ph = map%m(k)*map%theta(i) - map%n(k)*map%nfp*map%phi(j)
                    cs = cos(ph); sn = sin(ph)
                    mm = map%m(k); nn = map%n(k)*map%nfp
                    r = r + x(k, 1)*cs; rt = rt - mm*x(k, 1)*sn; rp = rp + nn*x(k, 1)*sn
                    z = z + x(k, 2)*sn; zt = zt + mm*x(k, 2)*cs; zp = zp - nn*x(k, 2)*cs
                    if (size(x, 2) < 4) cycle
                    r = r + x(k, 3)*sn; rt = rt + mm*x(k, 3)*cs; rp = rp - nn*x(k, 3)*cs
                    z = z + x(k, 4)*cs; zt = zt - mm*x(k, 4)*sn; zp = zp + nn*x(k, 4)*sn
                end do
                call coil_set_b_cart(coils, currents, &
                                     [r*cos(map%phi(j)), r*sin(map%phi(j)), z], bc)
                ! (R, phi, Z) components, a right-handed frame
                b = [bc(1)*cos(map%phi(j)) + bc(2)*sin(map%phi(j)), &
                     -bc(1)*sin(map%phi(j)) + bc(2)*cos(map%phi(j)), bc(3)]
                xt = [rt, 0.0_dp, zt]; xp = [rp, r, zp]
                g(i, j) = b(1)*(xt(2)*xp(3) - xt(3)*xp(2)) + b(2)*(xt(3)*xp(1) - xt(1)*xp(3)) &
                    + b(3)*(xt(1)*xp(2) - xt(2)*xp(1))
                c_phi = c_phi + 2*pi*(b(1)*rp + b(2)*r + b(3)*zp)/(map%ntheta*map%nphi)
            end do
        end do
        !$omp end parallel do
        call analyse(map, g, map%mpol, map%ntor, spec)
        bn(1) = 0
        bnc(1) = 0
        do k = 2, map%nmode
            bn(k) = aimag(spec(map%m(k), map%n(k)))*2/(map%ntheta*map%nphi)
            bnc(k) = real(spec(map%m(k), map%n(k)))*2/(map%ntheta*map%nphi)
        end do
    end subroutine

    logical function mrx_coils_symmetric(map, x, coils, currents) result(symmetric)
        ! Stellarator symmetry of the coil field: at (R, -phi, -Z) the components are
        ! (-B_R, B_phi, B_Z). Tested at points of the surface x (cos R, sin Z) to 1e-9 of
        ! the field, far above rounding and far below a misplaced coil that matters.
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: x(:, :), currents(:)
        type(coil_set_t), intent(in) :: coils
        integer, parameter :: points = 64
        real(dp), parameter :: golden = 0.6180339887498949_dp
        real(dp) :: th, ph, r, z, b(3), mirrored(3), diff, size_b
        integer :: i
        diff = 0; size_b = 0
        !$omp parallel do private(th, ph, r, z, b, mirrored) reduction(max:diff, size_b)
        do i = 1, points
            th = 2*pi*modulo(i*golden, 1.0_dp); ph = 2*pi*(i - 0.5_dp)/points
            r = sum(x(:, 1)*cos(map%m*th - map%n*map%nfp*ph))
            z = sum(x(:, 2)*sin(map%m*th - map%n*map%nfp*ph))
            call coil_set_b_cart(coils, currents, [r*cos(ph), r*sin(ph), z], b)
            call coil_set_b_cart(coils, currents, [r*cos(ph), -r*sin(ph), -z], mirrored)
            ! the rotation by pi about the x axis and the time reversal
            diff = max(diff, norm2(b - [-mirrored(1), mirrored(2), mirrored(3)]))
            size_b = max(size_b, norm2(b))
        end do
        !$omp end parallel do
        symmetric = diff <= 1e-9_dp*size_b
    end function
end module milca_mrx_coils
