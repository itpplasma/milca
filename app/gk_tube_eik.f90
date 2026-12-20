!> Linear ITG frequency of one flux tube from a GS2/GX eik.out geometry file
!! (equal-arc theta, gradpar constant), the GK1 comparison with GX
!! (docs/gyrokinetics.md). GX's conventions: omega_d = (k_y/2)(cvdrift v^2 +
!! gbdrift mu B), k_perp^2 = k_y^2 gds2/B^2 at theta_0 = 0, and the drive
!! +i k_y (fprim + tprim (v^2/2 + mu B - 3/2)) J0 phi.
!! usage: gk_tube_eik EIK KY FPRIM TPRIM TAU_IE NV NMU DT T_END STRIDE
!! [OFF [NU [VMAX [STAGES]]]] (every STRIDE-th theta point of the file; OFF =
!! noflr, nomirror or nodrift switches that term off, for convergence
!! studies, `-` none; NU the Dougherty collision frequency; VMAX > 0 takes
!! NV x NMU finite volumes in v_par and sqrt(mu) up to VMAX; STAGES >= 2
!! Strang-splits the collisions into RKC steps of that many stages)
!! eigenvalue mode: gk_tube_eik EIK KY FPRIM TPRIM TAU_IE NV NMU eig NEV STRIDE
!! OFF NU OMEGA GAMMA [OMEGA GAMMA ...] prints the NEV eigenvalues nearest each
!! shift OMEGA + i GAMMA, merged and sorted by gamma, each with the residual of
!! its unit eigenvector, theta at its largest |phi| and its rms width in theta,
!! then phi on every theta point (lines "phi"). meig in place of eig takes NMU
!! Laguerre moments of mu B (gk_tube_moment_eigen), which admits NU > 0.
program gk_tube_eik
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_flux_tube, only: gk_tube_t, gk_tube_frequency, gk_tube_eigen
    use milca_gk_tube_moments, only: gk_tube_moment_eigen
    use milca_gk_eik, only: gk_eik_t, gk_eik_read, gk_eik_derivative
    implicit none
    type(gk_tube_t) :: p
    type(gk_eik_t) :: e
    character(512) :: path, arg
    character(16) :: off
    real(dp) :: ky, fprim, tprim, dt, t_end
    complex(dp) :: omega
    complex(dp), allocatable :: om(:), phi(:, :), all_om(:), all_phi(:, :), shift_om(:)
    real(dp), allocatable :: res(:), all_res(:)
    real(dp) :: wr, wi
    integer :: nv, nmu, st, stride, nev, nshift, i, k, m
    logical :: eig, moments
    call get_command_argument(1, path)
    call get_command_argument(2, arg); read (arg, *) ky
    call get_command_argument(3, arg); read (arg, *) fprim
    call get_command_argument(4, arg); read (arg, *) tprim
    call get_command_argument(5, arg); read (arg, *) p%tau_ie
    call get_command_argument(6, arg); read (arg, *) nv
    call get_command_argument(7, arg); read (arg, *) nmu
    call get_command_argument(8, arg)
    moments = arg == 'meig'
    eig = arg == 'eig' .or. moments
    if (eig) then
        call get_command_argument(9, arg); read (arg, *) nev
        nshift = (command_argument_count() - 12)/2
        if (nev < 1 .or. nshift < 1) error stop 'eig: NEV and at least one shift OMEGA GAMMA'
        allocate (shift_om(nshift))
        do i = 1, nshift
            call get_command_argument(11 + 2*i, arg); read (arg, *) wr
            call get_command_argument(12 + 2*i, arg); read (arg, *) wi
            shift_om(i) = cmplx(wr, wi, dp)
        end do
    else
        read (arg, *) dt
        call get_command_argument(9, arg); read (arg, *) t_end
    end if
    call get_command_argument(10, arg); read (arg, *) stride
    off = ''
    if (command_argument_count() > 10) call get_command_argument(11, off)
    if (command_argument_count() > 11) then
        call get_command_argument(12, arg); read (arg, *) p%nu
    end if
    if (.not. eig .and. command_argument_count() > 12) then
        call get_command_argument(13, arg); read (arg, *) p%v_max
        p%finite_volume = p%v_max > 0
    end if
    if (.not. eig .and. command_argument_count() > 13) then
        call get_command_argument(14, arg); read (arg, *) p%rkc_stages
    end if
    call gk_eik_read(trim(path), e, st)
    if (st /= 0) error stop 'gk_eik_read'
    p%z = e%theta; p%bmag = e%bmag
    p%gradpar = e%gradpar(1)
    p%kperp2 = ky**2*e%gds2/e%bmag**2
    p%cv = ky*e%cvdrift/2; p%gb = ky*e%gbdrift/2
    p%dbdz = gk_eik_derivative(e%theta, e%bmag)
    p%z = p%z(::stride); p%bmag = p%bmag(::stride); p%kperp2 = p%kperp2(::stride)
    p%cv = p%cv(::stride); p%gb = p%gb(::stride); p%dbdz = p%dbdz(::stride)
    p%omega_n = -ky*fprim; p%omega_t = -ky*tprim
    if (off == 'noflr') p%kperp2 = 0
    if (off == 'nomirror') p%dbdz = 0
    if (off == 'nodrift') then
        p%cv = 0; p%gb = 0
    end if
    if (eig) then
        allocate (om(nev), phi(size(p%z), nev), res(nev), all_om(0), all_res(0), all_phi(size(p%z), 0))
        do i = 1, nshift
            if (moments) then
                call gk_tube_moment_eigen(p, nv, nmu, shift_om(i), om, phi, st, res)
            else
                call gk_tube_eigen(p, nv, nmu, shift_om(i), om, phi, st, res)
            end if
            if (st /= 0) then
                print '(a, 2f10.5, a, i3)', 'shift', shift_om(i), ' eigen status', st
                cycle
            end if
            ! Keep each eigenvalue once over all shifts.
            do k = 1, nev
                if (any(abs(all_om - om(k)) < 1e-6_dp*max(1.0_dp, abs(om(k))))) cycle
                all_om = [all_om, om(k)]; all_res = [all_res, res(k)]
                all_phi = reshape([all_phi, phi(:, k)], [size(p%z), size(all_om)])
            end do
        end do
        do m = 1, size(all_om)
            k = maxloc(aimag(all_om), 1)
            print '(a, f8.4, a, i5, a, 2i4, a, i3, a, 2es16.8, a, es9.2, a, 2f9.4)', 'eig ky', ky, ' nz', &
                size(p%z), ' nv nmu', nv, nmu, ' mode', m, ' omega gamma', all_om(k), ' residual', &
                all_res(k), ' theta_peak width', p%z(maxloc(abs(all_phi(:, k)), 1)), &
                sqrt(sum(p%z**2*abs(all_phi(:, k))**2)/sum(abs(all_phi(:, k))**2))
            do i = 1, size(p%z)
                print '(a, i3, 3es16.8)', 'phi', m, p%z(i), all_phi(i, k)
            end do
            all_om(k) = cmplx(real(all_om(k)), -huge(1.0_dp), dp)
        end do
        stop
    end if
    call gk_tube_frequency(p, nv, nmu, dt, t_end, omega, st)
    if (st /= 0) error stop 'gk_tube_frequency'
    print '(a, f8.4, a, i5, a, 2i4, a, es10.3, a, 2es16.8)', 'ky', ky, ' nz', size(p%z), ' nv nmu', nv, nmu, &
        ' dt', dt, ' omega gamma', omega
end program gk_tube_eik
