program test_mrx_free_boundary
    ! Free-boundary relaxed equilibrium in vacuum (docs/equilibrium-mrxmhd.md,
    ! gate M3) with the precise-QA coils of benchmarks/nn1_qa
    ! (docs/nn1-qa-benchmark.md): one region of mu = 0 and zero current inside
    ! the vacuum up to the computational boundary D, the published boundary with
    ! its m > 0 harmonics enlarged by 25 %. Data: the coil normal field on D, the
    ! coil toroidal flux through the published boundary and the coil toroidal
    ! circulation on D. The published boundary is not a flux surface of these
    ! coils, so Newton moves it. With zero current the field in both regions is
    ! the coil field, the oracle. With x2 the plasma boundary is free in the
    ! boundary-integral exterior instead (docs/equilibrium-mrxmhd.md (10)-(13)):
    ! one region of mu = 0 and no pressure, Newton moves the published
    ! boundary to the coil flux surface of the same toroidal flux, and the
    ! exterior field on it is the coil field.
    !     test_mrx_free_boundary DATADIR [x2]
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_boundary, &
        sf_map_centroid_axis, sf_map_initial, SF_OK
    use milca_mrx_beltrami, only: mrx_region_t, mrx_init, mrx_set_trace, mrx_field_grid, &
        mrx_vector_field, MRX_OK
    use milca_mrx_equilibrium, only: mrx_equilibrium_t, mrx_eq_init, mrx_eq_solve, mrx_eq_check, &
        MRX_EQ_OK
    use milca_coils_3d, only: coil_set_t, coil_set_from_polylines, coil_set_a_cart, coil_set_b_cart
    use milca_mrx_coils, only: mrx_coil_boundary, mrx_coils_symmetric
    use milca_mrx_exterior, only: mrx_coil_field_t, mrx_exterior_grid, mrx_exterior_field, &
        MRX_EXT_OK
    implicit none
    ! Static program variables: the internal procedures passed as arguments
    ! then need no trampoline to reach them.
    save
    real(dp), parameter :: pi = acos(-1.0_dp), widen = 1.25_dp
    integer, parameter :: mpol = 6, ntor = 4, nelem = 6, degree = 3
    type(coil_set_t) :: coils
    real(dp), allocatable :: currents(:), bnd(:, :, :), x(:, :, :), bn(:), bnc(:), err(:)
    type(sf_map_t) :: mp, md
    type(mrx_equilibrium_t) :: eq
    real(dp) :: raxis(0:ntor), zaxis(0:ntor), psi_plasma, psi_total, c_phi, jerr
    integer :: nfp, nb, status, iterations, i
    character(256) :: datadir, mode
    call get_command_argument(1, datadir)
    call get_command_argument(2, mode)
    call qa_load(trim(datadir))
    if (mode == 'x2') then
        call exterior_case()
        stop
    end if
    ! plasma boundary map and the computational boundary D
    call surface_map(mp, bnd, 1.0_dp)
    call surface_map(md, bnd, widen)
    call sf_map_centroid_axis(mp, raxis, zaxis)
    if (.not. mrx_coils_symmetric(mp, mp%y(mp%nbasis, :, 1:2), coils, currents)) error stop 'symmetric coils'
    ! one coil with 1 % more current breaks the symmetry
    if (mrx_coils_symmetric(mp, mp%y(mp%nbasis, :, 1:2), coils, [1.01_dp*currents(1), currents(2:)])) &
        error stop 'coils without symmetry'
    psi_plasma = toroidal_flux(mp)
    psi_total = toroidal_flux(md)
    allocate (bn(md%nmode), bnc(md%nmode))
    call mrx_coil_boundary(md, md%y(md%nbasis, :, 1:2), coils, currents, bn, bnc, c_phi)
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
    subroutine exterior_case()
        type(mrx_coil_field_t) :: field
        real(dp), allocatable :: pts(:, :), b(:, :), bc(:, :)
        real(dp) :: xx(mpol*(2*ntor + 1) + ntor + 1, 2, 1), moved
        integer :: nt, np, k
        call surface_map(mp, bnd, 1.0_dp)
        call sf_map_centroid_axis(mp, raxis, zaxis)
        psi_plasma = toroidal_flux(mp)
        field%coils = coils
        field%currents = currents
        xx(:, :, 1) = mp%y(mp%nbasis, :, 1:2)
        call mrx_eq_init(eq, nfp, mpol, ntor, nelem, degree, xx, raxis, zaxis, [0.0_dp], [0.0_dp], &
                         [psi_plasma], [0.0_dp], status, external=field, x2_grid=[32, 96])
        if (status /= MRX_EQ_OK) error stop 'init (x2)'
        call mrx_eq_check(eq, 7, 1e-6_dp, jerr, status)
        print '(a,es10.3)', 'X2 Jacobian against central differences, max rel. ', jerr
        if (.not. jerr < 1e-5_dp) error stop 'jacobian (x2)'
        err = region_errors(eq)
        print '(a,es11.3)', 'X2: field error at the published boundary ', err
        call mrx_eq_solve(eq, 1e-10_dp, 20, iterations, status, verbose=.true.)
        if (status /= MRX_EQ_OK) error stop 'newton (x2)'
        err = region_errors(eq)
        moved = maxval(abs(eq%x(:, :, 1) - xx(:, :, 1)))
        print '(a,es11.3,a,es11.3)', 'X2: field error after Newton ', err, &
            '  boundary moved by ', moved
        if (.not. maxval(err) < 5e-3_dp) error stop 'field error against Biot-Savart (x2)'
        ! exterior field on the solved boundary against the coil field
        call mrx_exterior_grid(eq%ext, eq%map(1), eq%x(:, :, 1), nt, np)
        allocate (pts(3, nt*np), b(3, nt*np), bc(3, nt*np))
        call mrx_exterior_field(eq%ext, eq%map(1), eq%x(:, :, 1), pts, b, status)
        if (status /= MRX_EXT_OK) error stop 'exterior field (x2)'
        do k = 1, nt*np
            call coil_set_b_cart(coils, currents, pts(:, k), bc(:, k))
        end do
        jerr = sqrt(sum((b - bc)**2)/sum(bc**2))
        print '(a,es11.3)', 'X2: exterior field against Biot-Savart (rms rel.) ', jerr
        if (.not. jerr < 5e-3_dp) error stop 'exterior field against Biot-Savart (x2)'
    end subroutine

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
