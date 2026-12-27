module milca_ideal_flux_vmec
    ! A VMEC wout state as a flux-coordinate equilibrium of milca_ideal_flux
    ! (docs/stability-flux-coordinates.md, VMEC input). Chart (rho, theta, zeta) with
    ! rho = sqrt(s), s the normalised toroidal flux, theta the VMEC poloidal
    ! angle and zeta the cylindrical angle phi, x = (R cos phi, R sin phi, Z).
    ! VMEC's field B^theta = Phi_s (iota - lambda_zeta)/sqrt(g_s),
    ! B^zeta = Phi_s (1 + lambda_theta)/sqrt(g_s), Phi_s = signgs phiedge/(2 pi),
    ! is the field of milca_ideal_flux with psi' = 2 rho Phi_s.
    !
    ! Units: lengths in metres, B in units of B0 = |F|/r0, F the edge value
    ! of the poloidal-current function (VMEC bvco) and r0 a declared major
    ! radius, and pressure mu0 p/B0^2 with p in Pa. With mu = 1 and rho the
    ! reference density of density_s the eigenvalue lambda of
    ! milca_ideal_flux is omega^2 rho mu0/B0^2 in m^-2, and
    ! omega^2/omega_A^2 = lambda r0^2 for omega_A = B0/(r0 sqrt(mu0 rho)).
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use netcdf, only: nf90_open, nf90_close, nf90_inq_varid, nf90_get_var, &
        nf90_inquire_variable, nf90_inquire_dimension, &
        NF90_NOWRITE, NF90_NOERR
    use milca_vmec_state, only: vmec_state_t, vmec_state_read, vmec_state_set, vmec_state_jet, &
        spline_moments, radial_spline
    use milca_stream_function, only: stream_function
    use milca_flux_residual, only: flux_residual
    use milca_ideal_flux, only: flux_equilibrium_t, flux_point_t
    use milca_ideal_flux_leaves, only: flux_toroidal_chart, flux_straight_angle
    use milca_flux_chart, only: flux_hot_t, flux_hot
    use milca_hot_pressure, only: hot_pressure_t
    implicit none
    private
    public :: vmec_flux_t, vmec_flux_read, vmec_flux_set, vmec_flux_free_lambda, &
        vmec_flux_complete_lambda, vmec_force_error, band_file

    real(dp), parameter :: twopi = 2*acos(-1.0_dp), mu0 = 4e-7_dp*acos(-1.0_dp)

    type, extends(flux_equilibrium_t) :: vmec_flux_t
        type(vmec_state_t) :: state
        !> Use the straight-field-line angle theta* = theta + lambda
        !> (lambda = 0 in the chart) instead of the VMEC angle.
        logical :: straight = .false.
        !> Phi_s in units of B0 m^2, r0 [m], B0 [T].
        real(dp) :: phis = 0, r0 = 0, b0 = 0
        !> Mass density sum_k density_s(k) s^k in units of the reference density.
        real(dp) :: density_s(0:8) = [1, 0, 0, 0, 0, 0, 0, 0, 0]
        !> Relative electric conductivity sum_k conductivity_s(k) s^k.
        real(dp) :: conductivity_s(0:8) = [1, 0, 0, 0, 0, 0, 0, 0, 0]
        !> Angular velocity sum_k rotation_s(k) s^k of a flow along zeta in v_A/m.
        real(dp) :: rotation_s(0:8) = 0
        !> iota and mu0 p/B0^2 on the full grid with their spline moments.
        real(dp), allocatable :: iota(:, :), iota_m(:, :), pres(:, :), pres_m(:, :)
        !> R B_phi averaged over the surface over its edge value, half grid, from a file only.
        real(dp), allocatable :: poloidal_current(:)
        !> Pressure of a further species with T_perp /= T_par, mu0 p/B0^2 and B in units of B0.
        type(hot_pressure_t), allocatable :: hot
    contains
        procedure :: evaluate => vmec_evaluate
    end type vmec_flux_t
contains
    pure function band_file(path) result(name)
        ! The equilibrium at another resolution next to the wout file path, read by mhd_stability.
        character(*), intent(in) :: path
        character(:), allocatable :: name
        integer :: stem
        stem = len(path)
        if (stem > 3) stem = merge(stem - 3, stem, path(max(1, stem - 2):) == '.nc')
        name = path(:stem)//'_band.nc'
    end function band_file

    subroutine vmec_flux_read(path, r0, eq, status, reason, anisotropic, own_lambda)
        character(*), intent(in) :: path
        real(dp), intent(in) :: r0
        type(vmec_flux_t), intent(out) :: eq
        integer, intent(out) :: status
        character(*), intent(out) :: reason
        !> The caller takes a species with T_perp /= T_par into account. Without it such a file is refused.
        logical, intent(in), optional :: anisotropic
        !> Keep lambda of the file, for a field that is not in equilibrium
        logical, intent(in), optional :: own_lambda
        type(hot_pressure_t) :: hot
        integer :: ncid, signgs, ns, id, ok, dims(1), n
        real(dp), allocatable :: bvco(:)
        real(dp) :: drift(2), force(2)
        call vmec_state_read(path, eq%state, status, reason)
        if (status /= 0) return
        status = 1
        if (.not. (r0 > 0)) then
            reason = 'r0 must be positive'; return
        end if
        ns = eq%state%ns
        allocate(bvco(ns))
        if (nf90_open(path, NF90_NOWRITE, ncid) /= NF90_NOERR) then
            reason = 'cannot open '//trim(path); return
        end if
        ok = 0
        if (nf90_inq_varid(ncid, 'signgs', id) == NF90_NOERR) then
            if (nf90_get_var(ncid, id, signgs) /= NF90_NOERR) ok = 1
        else
            ok = 1
        end if
        if (nf90_inq_varid(ncid, 'bvco', id) == NF90_NOERR) then
            if (nf90_get_var(ncid, id, bvco) /= NF90_NOERR) ok = 1
        else
            ok = 1
        end if
        n = 0
        if (nf90_inq_varid(ncid, 'hot_pressure', id) == NF90_NOERR) then
            if (nf90_inquire_variable(ncid, id, dimids=dims) /= NF90_NOERR) ok = 1
            if (nf90_inquire_dimension(ncid, dims(1), len=n) /= NF90_NOERR) ok = 1
            allocate (hot%profile(n))
            if (nf90_get_var(ncid, id, hot%profile) /= NF90_NOERR) ok = 1
            if (nf90_inq_varid(ncid, 'hot_anisotropy', id) /= NF90_NOERR) ok = 1
            if (nf90_get_var(ncid, id, hot%anisotropy) /= NF90_NOERR) ok = 1
            if (nf90_inq_varid(ncid, 'hot_critical_field', id) /= NF90_NOERR) ok = 1
            if (nf90_get_var(ncid, id, hot%critical_field) /= NF90_NOERR) ok = 1
        end if
        id = nf90_close(ncid)
        if (ok /= 0) then
            reason = 'wout file without signgs or bvco, or with an incomplete hot_pressure'; return
        end if
        if (n > 0) then
            ok = 1
            if (present(anisotropic)) ok = merge(0, 1, anisotropic)
            if (ok /= 0) then
                reason = 'the equilibrium has hot_pressure, an anisotropic pressure, which is not supported here'
                return
            end if
        end if
        ! bvco lives on the half grid; its edge value by linear extrapolation.
        eq%r0 = r0
        eq%b0 = abs(1.5_dp*bvco(ns) - 0.5_dp*bvco(ns - 1))/r0
        if (.not. (eq%b0 > 0)) then
            reason = 'vanishing poloidal-current function'; return
        end if
        eq%poloidal_current = abs(bvco)/(eq%b0*r0)
        eq%phis = signgs*eq%state%phiedge/(twopi*eq%b0)
        call set_profiles(eq, eq%state%iotaf, mu0*eq%state%presf/eq%b0**2)
        if (n > 0) then
            hot%profile = mu0*hot%profile/eq%b0**2; hot%critical_field = hot%critical_field/eq%b0
            allocate (eq%hot, source=hot)
        end if
        status = 0
        if (present(own_lambda)) then
            if (own_lambda) return
        end if
        call vmec_flux_complete_lambda(eq, drift, force)
        if (force(2) < force(1)) then
            write (error_unit, '(3a, f5.1, a, f5.2, a, 2(a, es7.1))') 'warning: ', path, ': too few' &
                //' modes of lambda, radial drift from J^s ', 100*drift(1), ' % of the grad B drift, ', &
                100*drift(2), ' % with lambda from J^s = 0', ', radial force error ', force(1), ' -> ', &
                force(2)
        else if (drift(1) > 0.01_dp) then
            write (error_unit, '(3a, f5.1, a)') 'warning: ', path, ': radial drift from J^s ', &
                100*drift(1), ' % of the grad B drift, lambda from J^s = 0 raises the force error'
        end if
    end subroutine vmec_flux_read

    subroutine vmec_flux_complete_lambda(eq, drift, force)
        ! VMEC and a truncated map give lambda the modes of R and Z. The harmonics of J^s above
        ! them stay and let particles drift. With twice the modes J^s vanishes. The new lambda
        ! enters eq if it also lowers the radial force error, which J^s = 0 does not contain.
        type(vmec_flux_t), intent(inout) :: eq
        !> Before and after: largest radial drift from J^s over that from the gradient of |B| and
        !! root mean square of the radial force error (flux_residual) on five surfaces
        real(dp), intent(out) :: drift(2), force(2)
        real(dp), parameter :: limit = 0.01_dp
        type(vmec_flux_t) :: more
        integer :: m, n, status
        m = maxval(eq%state%m); n = nint(maxval(abs(eq%state%xn))/eq%state%nfp)
        call measure(eq, drift(1), force(1))
        drift(2) = drift(1); force(2) = force(1)
        ! With T_perp /= T_par J is the curl of tau B
        if (drift(1) <= limit .or. allocated(eq%hot)) return
        more = eq
        call vmec_flux_free_lambda(more, 2*m, 2*n, status)
        if (status /= 0) return
        call measure(more, drift(2), force(2))
        if (force(2) < force(1)) eq = more
    contains
        subroutine measure(eq, drift, force)
            type(vmec_flux_t), intent(in) :: eq
            real(dp), intent(out) :: drift, force
            real(dp), parameter :: s(5) = [0.1_dp, 0.3_dp, 0.5_dp, 0.7_dp, 0.9_dp]
            real(dp) :: d, radial, helical
            integer :: k
            drift = 0; force = 0
            do k = 1, size(s)
                call flux_residual(eq, eq%state%nfp, sqrt(s(k)), [6*m + 1, 6*n + 1], d, radial, &
                    helical)
                drift = max(drift, d); force = force + radial**2/size(s)
            end do
            force = sqrt(force)
        end subroutine measure
    end subroutine vmec_flux_complete_lambda

    subroutine vmec_flux_set(eq, nfp, xm, xn, c, iota, pres, phis, odd)
        ! The equilibrium from the coefficients c(mode, surface, 1:3) of R, Z and
        ! lambda on the grids of a wout file, iota and mu0 p/B0^2 on the full grid
        ! and Phi_s. It is linear in these data. odd: parity of the modes (vmec_state_set).
        type(vmec_flux_t), intent(out) :: eq
        integer, intent(in) :: nfp
        real(dp), intent(in) :: xm(:), xn(:), c(:, :, :), iota(:), pres(:), phis
        integer, intent(in), optional :: odd(:)
        call vmec_state_set(eq%state, nfp, xm, xn, c(:, :, 1), c(:, :, 2), c(:, :, 3), 0.0_dp, odd)
        eq%phis = phis
        call set_profiles(eq, iota, pres)
    end subroutine vmec_flux_set

    subroutine vmec_flux_free_lambda(eq, mpol, ntor, status)
        ! lambda with the modes of R and Z and those up to mpol, ntor from J^s = 0 on every
        ! surface of the half grid. R, Z and the profiles stay.
        type(vmec_flux_t), intent(inout) :: eq
        integer, intent(in) :: mpol, ntor
        integer, intent(out) :: status
        real(dp), allocatable :: xm(:), xn(:), r(:, :), z(:, :), lam(:, :), f(:), iota(:)
        integer, allocatable :: odd(:)
        real(dp) :: v(1), d1(1), d2(1)
        integer :: j, m, n, o, old
        associate (st => eq%state)
            xm = st%xm; xn = st%xn; odd = st%odd; old = st%mnmax
            do o = 0, maxval(st%odd)
                do m = 0, mpol
                    do n = merge(0, -ntor, m == 0), ntor
                        if (any(st%m == m .and. nint(st%xn) == n*st%nfp .and. st%odd == o)) cycle
                        xm = [xm, real(m, dp)]; xn = [xn, real(n*st%nfp, dp)]; odd = [odd, o]
                    end do
                end do
            end do
            allocate (r(size(xm), st%ns), z(size(xm), st%ns), source=0.0_dp)
            allocate (lam(size(xm), st%ns), f(st%ns), iota(st%ns))
            do j = 1, st%ns
                r(:old, j) = st%hr(:, j)*sqrt(st%sf(j))**st%parity
                z(:old, j) = st%hz(:, j)*sqrt(st%sf(j))**st%parity
                call radial_spline(st%sf, eq%iota, eq%iota_m, st%sh(j), v, d1, d2)
                iota(j) = v(1)
            end do
            call stream_function(st, iota, xm, xn, odd, lam, f, status)
            if (status /= 0) return
            call vmec_state_set(st, st%nfp, xm, xn, r, z, lam, st%phiedge, odd)
        end associate
    end subroutine vmec_flux_free_lambda

    subroutine set_profiles(eq, iota, pres)
        type(vmec_flux_t), intent(inout) :: eq
        real(dp), intent(in) :: iota(:), pres(:)
        eq%iota = reshape(iota, [1, size(iota)])
        eq%pres = reshape(pres, [1, size(pres)])
        eq%iota_m = 0*eq%iota; eq%pres_m = 0*eq%pres
        call spline_moments(eq%state%sf, iota, eq%iota_m(1, :))
        call spline_moments(eq%state%sf, pres, eq%pres_m(1, :))
    end subroutine set_profiles

    subroutine vmec_evaluate(self, rho, theta, zeta, point)
        class(vmec_flux_t), intent(in) :: self
        real(dp), intent(in) :: rho, theta, zeta
        type(flux_point_t), intent(out) :: point
        real(dp) :: rj(10), zj(10), lj(10), sr(10), sz(10), v(1), d1(1), d2(1), s, &
            th, step
        real(dp) :: turn(0:2)
        integer :: it
        s = rho**2
        if (self%straight) then
            ! theta + lambda(rho, theta, zeta) = theta* by Newton from theta*.
            th = theta
            do it = 1, 30
                call vmec_state_jet(self%state, rho, th, zeta, rj, zj, lj)
                step = (th + lj(1) - theta)/(1 + lj(3))
                th = th - step
                if (abs(step) < 1e-14_dp) exit
            end do
            call vmec_state_jet(self%state, rho, th, zeta, rj, zj, lj)
            ! Leaf order f, f_1, f_2, f_3, f_11, f_12, f_22, f_13, f_23, f_33.
            call flux_straight_angle(rj(1), rj(2), rj(3), rj(4), rj(5), rj(6), rj(8), &
                rj(7), rj(9), rj(10), zj(2), zj(3), zj(4), zj(5), zj(6), zj(8), &
                zj(7), zj(9), zj(10), lj(2), lj(3), lj(4), lj(5), lj(6), lj(8), &
                lj(7), lj(9), lj(10), sr(1), sr(2), sr(3), sr(4), sr(5), sr(6), &
                sr(7), sr(8), sr(9), sr(10), sz(2), sz(3), sz(4), sz(5), sz(6), &
                sz(7), sz(8), sz(9), sz(10))
            sz(1) = zj(1)
            lj = 0
        else
            call vmec_state_jet(self%state, rho, theta, zeta, rj, zj, lj)
            ! Jet order of vmec_state_jet: f, f_1, f_2, f_3, f_11, f_12, f_13,
            ! f_22, f_23, f_33; the leaves take f_22 before f_13.
            sr = [rj(1:6), rj(8), rj(7), rj(9:10)]
            sz = [zj(1:6), zj(8), zj(7), zj(9:10)]
        end if
        call flux_toroidal_chart(sr(1), sr(2), sr(3), sr(4), sr(5), sr(6), sr(7), &
            sr(8), sr(9), sr(10), sz(2), sz(3), sz(4), sz(5), sz(6), sz(7), sz(8), &
            sz(9), sz(10), zeta, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
            0.0_dp, 0.0_dp, 0.0_dp, &
            point%xu(1,1), point%xu(2,1), point%xu(3,1), point%xu(1,2), &
            point%xu(2,2), point%xu(3,2), point%xu(1,3), point%xu(2,3), &
            point%xu(3,3), &
            point%xuu(1,1,1), point%xuu(2,1,1), point%xuu(3,1,1), &
            point%xuu(1,1,2), point%xuu(2,1,2), point%xuu(3,1,2), &
            point%xuu(1,2,2), point%xuu(2,2,2), point%xuu(3,2,2), &
            point%xuu(1,1,3), point%xuu(2,1,3), point%xuu(3,1,3), &
            point%xuu(1,2,3), point%xuu(2,2,3), point%xuu(3,2,3), &
            point%xuu(1,3,3), point%xuu(2,3,3), point%xuu(3,3,3))
        point%xuu(:, 2, 1) = point%xuu(:, 1, 2)
        point%xuu(:, 3, 1) = point%xuu(:, 1, 3)
        point%xuu(:, 3, 2) = point%xuu(:, 2, 3)
        point%x = [sr(1)*cos(zeta), sr(1)*sin(zeta), sz(1)]
        if (allocated(self%hot)) then
            point%anisotropy = self%hot%anisotropy; point%critical_field = self%hot%critical_field
            do it = size(self%hot%profile), 1, -1
                point%hot(1) = point%hot(1)*s + point%hot(0)
                point%hot(0) = point%hot(0)*s + self%hot%profile(it)
            end do
            point%hot(1) = 2*rho*point%hot(1)
        end if
        point%psi1 = 2*rho*self%phis
        point%psi2 = 2*self%phis
        call radial_spline(self%state%sf, self%iota, self%iota_m, s, v, d1, d2)
        point%iota = v(1); point%iota1 = 2*rho*d1(1)
        call radial_spline(self%state%sf, self%pres, self%pres_m, s, v, d1, d2)
        point%p = v(1); point%pp = 2*rho*d1(1)
        ! lambda_theta, lambda_zeta; d_rho, d_theta, d_zeta of lambda_theta;
        ! d_rho, d_zeta of lambda_zeta.
        point%lam = [lj(3), lj(4), lj(6), lj(8), lj(9), lj(7), lj(10)]
        point%lam0 = [lj(1), lj(2), lj(5)]
        point%density = self%density_s(8)
        point%conductivity = self%conductivity_s(8)
        turn = 0
        do it = 7, 0, -1
            point%density = point%density*s + self%density_s(it)
            point%conductivity = point%conductivity*s + self%conductivity_s(it)
        end do
        ! Value and derivatives in s, then in rho
        do it = 8, 0, -1
            turn(2) = turn(2)*s + 2*turn(1)
            turn(1) = turn(1)*s + turn(0)
            turn(0) = turn(0)*s + self%rotation_s(it)
        end do
        point%rotation = [turn(0), 2*rho*turn(1), 2*turn(1) + 4*s*turn(2)]
    end subroutine vmec_evaluate

    real(dp) function vmec_force_error(eq) result(worst)
        ! Largest mean of |(J x B - grad p)_rho|/|dp/drho| over five surfaces, for a further species
        ! with J the curl of tau B/mu0 and dp/drho that at fixed B (flux_hot). The stability
        ! solvers take grad p for J x B, so a large error makes their result meaningless.
        type(vmec_flux_t), intent(in) :: eq
        real(dp), parameter :: twopi = 2*acos(-1.0_dp), s(5) = [0.1_dp, 0.3_dp, 0.5_dp, &
            0.7_dp, 0.9_dp], step = 1e-4_dp
        real(dp) :: low(3, 3), high(3, 3), bu(3), by(3), x(3), total, error, slope
        integer :: k, i, j, c, nt, nz
        nt = 2*maxval(eq%state%m) + 1; nz = 2*nint(maxval(abs(eq%state%xn))/eq%state%nfp) + 1
        worst = 0; c = 0
        do k = 1, size(s)
            error = 0; total = 0
            !$omp parallel do collapse(2) reduction(+: error, total) default(shared) &
            !$omp private(low, high, bu, by, x, c, slope)
            do i = 0, nt - 1
                do j = 0, nz - 1
                    x = [sqrt(s(k)), twopi*i/nt, twopi*j/(nz*eq%state%nfp)]
                    do c = 1, 3
                        x(c) = x(c) - step
                        call covariant(eq, x, low(:, c), by, slope)
                        x(c) = x(c) + 2*step
                        call covariant(eq, x, high(:, c), by, slope)
                        x(c) = x(c) - step
                    end do
                    low = (high - low)/(2*step)
                    call covariant(eq, x, bu, by, slope)
                    error = error + abs((low(1, 3) - low(3, 1))*by(3) &
                        - (low(2, 1) - low(1, 2))*by(2) - slope)
                    total = total + abs(slope)
                end do
            end do
            !$omp end parallel do
            ! Without a pressure gradient there is no scale.
            if (total/(nt*nz) > 1e-8_dp) worst = max(worst, error/total)
        end do
    end function vmec_force_error

    subroutine covariant(eq, x, bl, bu, slope)
        ! Covariant components of tau B and contravariant ones of B in units of B0, and the
        ! derivative of the pressure in rho at fixed B.
        type(vmec_flux_t), intent(in) :: eq
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: bl(3), bu(3), slope
        type(flux_point_t) :: pt
        type(flux_hot_t) :: hot
        real(dp) :: jac
        call eq%evaluate(x(1), x(2), x(3), pt)
        associate (a => pt%xu)
            jac = a(1, 1)*(a(2, 2)*a(3, 3) - a(3, 2)*a(2, 3)) &
                - a(2, 1)*(a(1, 2)*a(3, 3) - a(3, 2)*a(1, 3)) &
                + a(3, 1)*(a(1, 2)*a(2, 3) - a(2, 2)*a(1, 3))
        end associate
        bu = pt%psi1/jac*[0.0_dp, pt%iota - pt%lam(2), 1 + pt%lam(1)]
        bl = matmul(transpose(pt%xu), matmul(pt%xu, bu))
        slope = pt%pp
        if (.not. allocated(eq%hot)) return
        hot = flux_hot(pt, sqrt(dot_product(bl, bu)), 1.0_dp)
        bl = hot%tau*bl; slope = slope + hot%slope
    end subroutine covariant
end module milca_ideal_flux_vmec
