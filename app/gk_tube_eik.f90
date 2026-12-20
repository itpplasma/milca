!> Linear ITG frequency of one flux tube from a GS2/GX eik.out geometry file
!! (equal-arc theta, gradpar constant), the GK1 comparison with GX
!! (docs/gyrokinetics.md). GX's conventions: omega_d = (k_y/2)(cvdrift v^2 +
!! gbdrift mu B), k_perp^2 = k_y^2 gds2/B^2 at theta_0 = 0, and the drive
!! +i k_y (fprim + tprim (v^2/2 + mu B - 3/2)) J0 phi.
!! usage: gk_tube_eik EIK KY FPRIM TPRIM TAU_IE NV NMU DT T_END STRIDE
!! [OFF] (every STRIDE-th theta point of the file; OFF = noflr, nomirror or
!! nodrift switches that term off, for convergence studies)
program gk_tube_eik
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_flux_tube, only: gk_tube_t, gk_tube_frequency
    implicit none
    type(gk_tube_t) :: p
    character(512) :: path, arg, line
    character(16) :: off
    real(dp) :: ky, fprim, tprim, dt, t_end, r(4)
    real(dp), allocatable :: gb(:), gp(:), cv(:), gds2(:), b(:), th(:)
    complex(dp) :: omega
    integer :: u, n, k, nv, nmu, st, ntgrid, nper, stride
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
    open (newunit=u, file=trim(path), status='old', action='read')
    read (u, '(a)') line
    read (u, *) ntgrid, nper, n
    n = 2*ntgrid + 1
    allocate (gb(n), gp(n), cv(n), gds2(n), b(n), th(n))
    read (u, '(a)') line
    do k = 1, n
        read (u, *) r(1:4); gb(k) = r(1); gp(k) = r(2); th(k) = r(4)
    end do
    read (u, '(a)') line
    do k = 1, n
        read (u, *) r(1:4); cv(k) = r(1); gds2(k) = r(2); b(k) = r(3)
    end do
    close (u)
    p%z = th; p%bmag = b
    p%gradpar = gp(1)
    p%kperp2 = ky**2*gds2/b**2
    p%cv = ky*cv/2; p%gb = ky*gb/2
    p%dbdz = derivative(th, b)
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
contains
    !> Fourth-order central differences, one-sided at the ends.
    function derivative(x, f) result(d)
        real(dp), intent(in) :: x(:), f(:)
        real(dp) :: d(size(x)), h
        integer :: i, m
        m = size(x); h = x(2) - x(1)
        do i = 1, m
            if (i > 2 .and. i < m - 1) then
                d(i) = (f(i - 2) - 8*f(i - 1) + 8*f(i + 1) - f(i + 2))/(12*h)
            else if (i <= 2) then
                d(i) = (-25*f(i) + 48*f(i + 1) - 36*f(i + 2) + 16*f(i + 3) - 3*f(i + 4))/(12*h)
            else
                d(i) = (25*f(i) - 48*f(i - 1) + 36*f(i - 2) - 16*f(i - 3) + 3*f(i - 4))/(12*h)
            end if
        end do
    end function derivative
end program gk_tube_eik
