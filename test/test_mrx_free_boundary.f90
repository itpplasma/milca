program test_mrx_free_boundary
    ! Free-boundary relaxed equilibrium in vacuum (docs/equilibrium-mrxmhd.md,
    ! gate M3) with the precise-QA coils of benchmarks/nn1_qa
    ! (docs/nn1-qa-benchmark.md): one region of mu = 0 and zero current inside
    ! the vacuum up to the computational boundary D, the published boundary with
    ! its m > 0 harmonics enlarged by 25 %. Data: the coil normal field on D, the
    ! coil toroidal flux through the published boundary and the coil toroidal
    ! circulation on D. The published boundary is not a flux surface of these
    ! coils, so Newton moves it. With zero current the field in both regions is
    ! the coil field, the oracle.
    !     test_mrx_free_boundary DATADIR
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_boundary, &
        sf_map_centroid_axis, sf_map_initial, SF_OK, analyse
    use milca_mrx_beltrami, only: mrx_region_t, mrx_init, mrx_set_trace, mrx_field_grid, &
        mrx_vector_field, MRX_OK
    use milca_mrx_equilibrium, only: mrx_equilibrium_t, mrx_eq_init, mrx_eq_solve, mrx_eq_check, &
        MRX_EQ_OK
    use milca_coils_3d, only: coil_set_t, coil_set_from_polylines, coil_set_a_cart, coil_set_b_cart
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), widen = 1.25_dp
    integer, parameter :: mpol = 6, ntor = 4, nelem = 6, degree = 3
    type(coil_set_t) :: coils
    real(dp), allocatable :: currents(:), bnd(:, :, :), x(:, :, :), bn(:), err(:)
    type(sf_map_t) :: mp, md
    type(mrx_equilibrium_t) :: eq
    real(dp) :: raxis(0:ntor), zaxis(0:ntor), psi_plasma, psi_total, c_phi, jerr
    integer :: nfp, nb, status, iterations, i
    character(256) :: datadir
    call get_command_argument(1, datadir)
    call qa_load(trim(datadir))
    ! plasma boundary map and the computational boundary D
    call surface_map(mp, bnd, 1.0_dp)
    call surface_map(md, bnd, widen)
    call sf_map_centroid_axis(mp, raxis, zaxis)
    psi_plasma = toroidal_flux(mp)
    psi_total = toroidal_flux(md)
    call normal_field(md, bn, c_phi)
    print '(a,3es14.6)', 'coil toroidal flux in the boundary, in D, circulation on D ', &
        psi_plasma, psi_total, c_phi
    allocate (x(mp%nmode, 2, 2))
    x(:, :, 1) = mp%y(mp%nbasis, :, 1:2)
    x(:, :, 2) = md%y(md%nbasis, :, 1:2)
    call mrx_eq_init(eq, nfp, mpol, ntor, nelem, degree, x, raxis, zaxis, [0.0_dp, 0.0_dp], &
                     [0.0_dp, 0.0_dp], [psi_plasma, psi_total - psi_plasma], [0.0_dp, 0.0_dp], status, &
                     c_out=[0.0_dp, 0.0_dp], c_in=[0.0_dp, 0.0_dp], bn=bn, c_phi=c_phi)
    if (status /= MRX_EQ_OK) error stop 'init'
    call mrx_eq_check(eq, 1, 1e-6_dp, jerr, status)
    print '(a,es10.3)', 'Jacobian against central differences, max rel. ', jerr
    if (.not. jerr < 1e-5_dp) error stop 'jacobian'
    err = region_errors(eq)
    print '(a,2es11.3)', 'field error per region at the published boundary ', err
    call mrx_eq_solve(eq, 1e-10_dp, 20, iterations, status, verbose=.true.)
    if (status /= MRX_EQ_OK) error stop 'newton'
    err = region_errors(eq)
    print '(a,2es11.3)', 'field error per region after Newton             ', err
    print '(a,es11.3)', 'boundary moved by (max over coefficients, m) ', &
        maxval(abs(eq%x(:, :, 1) - x(:, :, 1)))
    if (.not. maxval(err) < 5e-3_dp) error stop 'field error against Biot-Savart'
contains
    subroutine qa_load(dir)
        character(*), intent(in) :: dir
        integer :: u, c, k, npt, ncoil, ntab
        real(dp), allocatable :: pts(:, :), rbc(:), zbs(:)
        integer, allocatable :: tn(:), tm(:)
        open (newunit=u, file=dir//'/qa_boundary.dat', status='old', action='read')
        read (u, *) nfp, ntab
        allocate (tn(ntab), tm(ntab), rbc(ntab), zbs(ntab))
        do i = 1, ntab
            read (u, *) tn(i), tm(i), rbc(i), zbs(i)
        end do
        close (u)
        nb = maxval(abs(tn))
        allocate (bnd(4, -nb:nb, 0:maxval(tm)))
        bnd = 0
        do i = 1, ntab
            bnd(1, tn(i), tm(i)) = rbc(i)
            bnd(4, tn(i), tm(i)) = zbs(i)
        end do
        open (newunit=u, file=dir//'/qa_coils.dat', status='old', action='read')
        read (u, *) ncoil, npt
        allocate (pts(3, ncoil*npt), currents(ncoil))
        do c = 1, ncoil
            read (u, *) currents(c)
            do k = 1, npt
                read (u, *) pts(:, (c - 1)*npt + k)
            end do
        end do
        close (u)
        call coil_set_from_polylines(coils, [(npt, k=1, ncoil)], pts, status=status)
        if (status /= 0) error stop 'QA coils'
    end subroutine

    subroutine surface_map(map, b, scale)
        ! map of the surface b with its m > 0 harmonics times scale
        type(sf_map_t), intent(out) :: map
        real(dp), intent(in) :: b(:, -nb:, 0:), scale
        real(dp) :: s(4, -min(nb, ntor):min(nb, ntor), 0:min(ubound(b, 3), mpol))
        real(dp) :: ra(0:ntor), za(0:ntor)
        s = b(:, -min(nb, ntor):min(nb, ntor), 0:min(ubound(b, 3), mpol))
        s(:, :, 1:) = scale*s(:, :, 1:)
        call sf_map_init(map, nfp, mpol, ntor, nelem, degree, 0, 0, 0, status)
        call sf_map_set_boundary(map, s, min(nb, ntor), status)
        if (status /= SF_OK) error stop 'surface'
        call sf_map_centroid_axis(map, ra, za)
        call sf_map_initial(map, ra, za, status)
    end subroutine

    real(dp) function toroidal_flux(map) result(psi)
        ! 2 pi A_theta,00 of the coil potential on the surface rho = 1 of map
        type(sf_map_t), intent(in) :: map
        type(mrx_region_t) :: reg
        call mrx_init(reg, map, status)
        call mrx_set_trace(reg, map, coil_a, status)
        if (status /= MRX_OK) error stop 'trace'
        psi = 2*pi*reg%y(reg%nbasis, 1, 1)
    end function

    subroutine normal_field(map, b, cphi)
        ! b^rho = B . (dX/dtheta x dX/dphi) of the coils on rho = 1 as sin
        ! coefficients per mode, and oint B . dX/dphi dphi averaged over theta
        type(sf_map_t), intent(in) :: map
        real(dp), allocatable, intent(out) :: b(:)
        real(dp), intent(out) :: cphi
        real(dp) :: g(map%ntheta, map%nphi), xt(3), xp(3), bc(3), r, z, rt, zt, rp, zp, ph
        complex(dp) :: spec(-map%mpol:map%mpol, -map%ntor:map%ntor)
        integer :: i, j, k
        cphi = 0
        do j = 1, map%nphi
            do i = 1, map%ntheta
                r = 0; z = 0; rt = 0; zt = 0; rp = 0; zp = 0
                do k = 1, map%nmode
                    ph = map%m(k)*map%theta(i) - map%n(k)*map%nfp*map%phi(j)
                    r = r + map%y(map%nbasis, k, 1)*cos(ph)
                    z = z + map%y(map%nbasis, k, 2)*sin(ph)
                    rt = rt - map%m(k)*map%y(map%nbasis, k, 1)*sin(ph)
                    zt = zt + map%m(k)*map%y(map%nbasis, k, 2)*cos(ph)
                    rp = rp + map%n(k)*map%nfp*map%y(map%nbasis, k, 1)*sin(ph)
                    zp = zp - map%n(k)*map%nfp*map%y(map%nbasis, k, 2)*cos(ph)
                end do
                call coil_b([r, map%phi(j), z], bc)
                ! (R, phi, Z) components: dX/dtheta = (rt, 0, zt), dX/dphi = (rp, r, zp)
                xt = [rt, 0.0_dp, zt]; xp = [rp, r, zp]
                g(i, j) = bc(1)*(xt(2)*xp(3) - xt(3)*xp(2)) + bc(2)*(xt(3)*xp(1) - xt(1)*xp(3)) &
                    + bc(3)*(xt(1)*xp(2) - xt(2)*xp(1))
                cphi = cphi + 2*pi*(bc(1)*rp + bc(2)*r + bc(3)*zp)/(map%ntheta*map%nphi)
            end do
        end do
        ! the (R, phi, Z) frame is right-handed, dX/dtheta x dX/dphi as in b^rho
        call analyse(map, g, map%mpol, map%ntor, spec)
        allocate (b(map%nmode))
        b(1) = 0
        do k = 2, map%nmode
            b(k) = aimag(spec(map%m(k), map%n(k)))*2/(map%ntheta*map%nphi)
        end do
    end subroutine

    function region_errors(e) result(er)
        ! rms of |B - B_coils|/|B_coils| on the quadrature grid of each region
        type(mrx_equilibrium_t), intent(in) :: e
        real(dp) :: er(e%nreg)
        real(dp), allocatable :: fx(:, :, :), fb(:, :, :), fj(:, :)
        real(dp) :: bc(3), s, n
        integer :: ir, r, i, j
        do ir = 1, e%nreg
            allocate (fx(e%map(ir)%ntheta, e%map(ir)%nphi, 3), fb(e%map(ir)%ntheta, e%map(ir)%nphi, 3), &
                      fj(e%map(ir)%ntheta, e%map(ir)%nphi))
            s = 0; n = 0
            do r = 1, e%map(ir)%nrad
                call mrx_field_grid(e%reg(ir), e%map(ir), r, fx, fb, fj)
                do j = 1, e%map(ir)%nphi
                    do i = 1, e%map(ir)%ntheta
                        call coil_b(fx(i, j, :), bc)
                        s = s + sum((fb(i, j, :) - bc)**2)/sum(bc**2)
                        n = n + 1
                    end do
                end do
            end do
            er(ir) = sqrt(s/n)
            deallocate (fx, fb, fj)
        end do
    end function

    subroutine coil_a(x, a)
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: a(3)
        real(dp) :: ac(3)
        call coil_set_a_cart(coils, currents, [x(1)*cos(x(2)), x(1)*sin(x(2)), x(3)], ac)
        a = [ac(1)*cos(x(2)) + ac(2)*sin(x(2)), -ac(1)*sin(x(2)) + ac(2)*cos(x(2)), ac(3)]
    end subroutine

    subroutine coil_b(x, b)
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: b(3)
        real(dp) :: bc(3)
        call coil_set_b_cart(coils, currents, [x(1)*cos(x(2)), x(1)*sin(x(2)), x(3)], bc)
        b = [bc(1)*cos(x(2)) + bc(2)*sin(x(2)), -bc(1)*sin(x(2)) + bc(2)*cos(x(2)), bc(3)]
    end subroutine
end program test_mrx_free_boundary
