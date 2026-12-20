!> GK2 in its linear limit: without the E x B term the Fourier flux tube on
!! one 2 pi segment of the Cyclone geometry, at one k_y and on the twist-and-
!! shift chain k_x = (jtwist, 0, -jtwist)/x0, gives the GK1 frequency on the
!! extended ballooning domain theta in [-3 pi, 3 pi), (A) built from the same
!! segment with the k_x of each link, and (B) read from the three-segment
!! eik file as the gk_tube_eik application does, on the same 96 points.
!! (B) checks the direction of the link and GX's k_x terms of k_perp^2 and
!! omega_d against the geometry module's own extended field line.
!! With NU > 0 all three carry the Dougherty operator of frequency NU, with
!! STAGES >= 2 Strang-split into RKC steps of that many stages.
!! usage: test_gk_tube_linked CBC32_EIK [NU [STAGES]]
program test_gk_tube_linked
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_eik, only: gk_eik_t, gk_eik_read, gk_eik_derivative
    use milca_gk_flux_tube, only: gk_tube_t, gk_tube_frequency
    use milca_gk_tube_nonlinear, only: gk_nl_geometry_t, gk_nl_t, gk_nl_init, gk_nl_segment, &
        gk_nl_fields, gk_nl_step
    implicit none
    real(dp), parameter :: pi = 4*atan(1.0_dp), ky = 0.3_dp, fprim = 0.8_dp, tprim = 2.49_dp
    real(dp), parameter :: dt = 0.02_dp, t_end = 40
    integer, parameter :: nz = 32, nv = 12, nmu = 6
    type(gk_eik_t) :: e
    type(gk_nl_geometry_t) :: g
    type(gk_nl_t) :: s
    type(gk_tube_t) :: pa, pb
    character(512) :: path
    complex(dp) :: w2, wa, wb
    real(dp), allocatable :: zphase(:)
    real(dp) :: kxl, nu = 0
    integer :: st, m, seg, k, i, il, ir, modes(3), i0, stages = 0
    call get_command_argument(1, path)
    if (command_argument_count() > 1) then
        call get_command_argument(2, path)
        read (path, *) nu
        call get_command_argument(1, path)
    end if
    if (command_argument_count() > 2) then
        call get_command_argument(3, path)
        read (path, *) stages
        call get_command_argument(1, path)
    end if
    call gk_eik_read(trim(path), e, st)
    if (st /= 0) error stop 'eik'
    if (size(e%theta) /= 3*nz + 1) error stop 'fixture'
    call gk_nl_segment(e, nz + 1, nz, g)
    s%nx = 16; s%ny = 4; s%nv = nv; s%nmu = nmu; s%y0 = 1/ky
    s%fprim = fprim; s%tprim = tprim; s%tau_ie = 1; s%nonlinear = .false.
    s%nu = nu; s%rkc_stages = stages
    call gk_nl_init(s, g, st)
    if (st /= 0) error stop 'init'
    il = s%left(1, 2); ir = s%right(1, 2)
    if (il == 0 .or. ir == 0 .or. s%left(il, 2) /= 0 .or. s%right(ir, 2) /= 0) error stop 'chain'
    modes = [il, 1, ir]
    print '(a, i3, a, f10.5, a, 3i4)', 'jtwist', s%jtwist, '  x0', s%x0, '  chain ikx', s%ikx(modes)
    ! GK1 on the 96 points of the extended domain, from the segment.
    allocate (pa%z(3*nz), pa%bmag(3*nz), pa%dbdz(3*nz), pa%kperp2(3*nz), pa%cv(3*nz), pa%gb(3*nz))
    do m = 1, 3*nz
        seg = (m - 1)/nz; k = m - nz*seg; kxl = s%kx(modes(seg + 1))
        pa%z(m) = g%z(k) + 2*pi*(seg - 1)
        pa%bmag(m) = g%bmag(k); pa%dbdz(m) = g%dbdz(k)
        pa%kperp2(m) = (ky**2*g%gds2(k) + 2*kxl*ky*g%gds21(k)/g%shat + kxl**2*g%gds22(k)/g%shat**2)/g%bmag(k)**2
        pa%cv(m) = ky*g%cvdrift(k)/2 + kxl*g%cvdrift0(k)/(2*g%shat)
        pa%gb(m) = ky*g%gbdrift(k)/2 + kxl*g%gbdrift0(k)/(2*g%shat)
    end do
    pa%gradpar = g%gradpar; pa%omega_n = -ky*fprim; pa%omega_t = -ky*tprim; pa%tau_ie = 1; pa%nu = nu; pa%rkc_stages = stages
    call gk_tube_frequency(pa, nv, nmu, dt, t_end, wa, st)
    if (st /= 0) error stop 'GK1 A'
    ! GK1 on the first 96 points of the file, theta_0 = 0.
    pb%dbdz = gk_eik_derivative(e%theta, e%bmag)
    pb%dbdz = pb%dbdz(1:3*nz); pb%z = e%theta(1:3*nz); pb%bmag = e%bmag(1:3*nz)
    pb%kperp2 = ky**2*e%gds2(1:3*nz)/e%bmag(1:3*nz)**2
    pb%cv = ky*e%cvdrift(1:3*nz)/2; pb%gb = ky*e%gbdrift(1:3*nz)/2
    pb%gradpar = e%gradpar(1); pb%omega_n = -ky*fprim; pb%omega_t = -ky*tprim; pb%tau_ie = 1; pb%nu = nu; pb%rkc_stages = stages
    call gk_tube_frequency(pb, nv, nmu, dt, t_end, wb, st)
    if (st /= 0) error stop 'GK1 B'
    ! GK2 from GK1's initial value, with GK1's frequency estimate at its i0.
    zphase = exp(-(pa%z/(0.2_dp*(pa%z(3*nz) - pa%z(1))))**2)
    s%q = 0
    do m = 1, 3*nz
        seg = (m - 1)/nz; k = m - nz*seg
        s%q(:, :, k, modes(seg + 1), 2) = zphase(m)*s%sf(:, :, k)
    end do
    i0 = minloc(abs(pa%z - (pa%z(1) + pa%z(3*nz))/2), 1)
    seg = (i0 - 1)/nz; k = i0 - nz*seg; i = modes(seg + 1)
    w2 = frequency(s, k, i)
    print '(a, 2es18.10)', 'GK2 chain       ', w2
    print '(a, 2es18.10, a, es9.2)', 'GK1 (A) segment ', wa, '  rel', abs(w2 - wa)/abs(wa)
    print '(a, 2es18.10, a, es9.2)', 'GK1 (B) eik file', wb, '  rel', abs(w2 - wb)/abs(wb)
    if (abs(w2 - wa)/abs(wa) > 1e-9_dp) error stop 'FAIL: GK2 off GK1 on the same extended geometry'
    if (abs(w2 - wb)/abs(wb) > 1e-6_dp) error stop 'FAIL: GK2 off GK1 on the eik extended geometry'
    print '(a)', 'All tests passed!'
contains
    !> GK1's estimate i d log(phi)/dt over the last fifth, phi sampled every 50 steps.
    complex(dp) function frequency(s, k, i) result(w)
        type(gk_nl_t), intent(inout) :: s
        integer, intent(in) :: k, i
        complex(dp) :: a, b, acc
        real(dp) :: ta
        integer :: n, nstep, sa
        nstep = nint(t_end/dt); sa = nstep - nstep/5
        a = 0; acc = 0; ta = 0
        do n = 1, nstep
            call gk_nl_step(s, dt)
            if (mod(n, 50) == 0 .or. n == sa .or. n == nstep) then
                call gk_nl_fields(s, s%q)
                b = s%phi(k, i, 2)
                if (n > sa) acc = acc + log(b/a)
                if (n == sa) ta = n*dt
                a = b
            end if
        end do
        w = (0, 1)*acc/(nstep*dt - ta)
    end function frequency
end program test_gk_tube_linked
