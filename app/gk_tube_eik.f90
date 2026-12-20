!> Linear ITG frequency of one flux tube from a GS2/GX eik.out geometry file
!! (equal-arc theta, gradpar constant), the GK1 comparison with GX
!! (docs/gyrokinetics.md). GX's conventions: omega_d = (k_y/2)(cvdrift v^2 +
!! gbdrift mu B), k_perp^2 = k_y^2 gds2/B^2 at theta_0 = 0, and the drive
!! +i k_y (fprim + tprim (v^2/2 + mu B - 3/2)) J0 phi.
!! usage: gk_tube_eik EIK KY FPRIM TPRIM TAU_IE NV NMU DT T_END STRIDE
!! [OFF [NU]] (every STRIDE-th theta point of the file; OFF = noflr, nomirror or
!! nodrift switches that term off, for convergence studies, `-` none; NU the
!! Dougherty collision frequency)
program gk_tube_eik
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_flux_tube, only: gk_tube_t, gk_tube_frequency
    use milca_gk_eik, only: gk_eik_t, gk_eik_read, gk_eik_derivative
    implicit none
    type(gk_tube_t) :: p
    type(gk_eik_t) :: e
    character(512) :: path, arg
    character(16) :: off
    real(dp) :: ky, fprim, tprim, dt, t_end
    complex(dp) :: omega
    integer :: nv, nmu, st, stride
    call get_command_argument(1, path)
    call get_command_argument(2, arg); read (arg, *) ky
    call get_command_argument(3, arg); read (arg, *) fprim
    call get_command_argument(4, arg); read (arg, *) tprim
    call get_command_argument(5, arg); read (arg, *) p%tau_ie
    call get_command_argument(6, arg); read (arg, *) nv
    call get_command_argument(7, arg); read (arg, *) nmu
    call get_command_argument(8, arg); read (arg, *) dt
    call get_command_argument(9, arg); read (arg, *) t_end
    call get_command_argument(10, arg); read (arg, *) stride
    off = ''
    if (command_argument_count() > 10) call get_command_argument(11, off)
    if (command_argument_count() > 11) then
        call get_command_argument(12, arg); read (arg, *) p%nu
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
    call gk_tube_frequency(p, nv, nmu, dt, t_end, omega, st)
    if (st /= 0) error stop 'gk_tube_frequency'
    print '(a, f8.4, a, i5, a, 2i4, a, es10.3, a, 2es16.8)', 'ky', ky, ' nz', size(p%z), ' nv nmu', nv, nmu, &
        ' dt', dt, ' omega gamma', omega
end program gk_tube_eik
