program test_edge_divertor_shapes
    ! Alternative divertors from circular coils on a Solov'ev tokamak
    ! (docs/edge-divertor.md, Divertor coils):
    !   loop       generated loop flux against the on-axis field, the dipole
    !              limit, Delta* g = 0 and a 4096-gon Biot-Savart field
    !   snowflake  second-order null: B_p ~ r^2 and the connection length
    !              exponent -1/3 against B_p ~ r and a logarithm for the
    !              single null
    !   split      two first-order nulls at the requested points
    !   xdivertor  target null on the requested flux, flux flaring
    !   superx     separatrix through the outer-leg points
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_loop_leaves, only: loop_jet
    use milca_coils_3d, only: coil_set_from_polylines, coil_mu0
    use milca_edge_coil_field, only: edge_coil_field_t
    use milca_edge_field, only: FIELD_OK
    use milca_edge_solovev, only: edge_solovev_t, solovev_fit, solovev_jet, solovev_null, &
        solovev_psin, SOLOVEV_SN, SOLOVEV_OK
    use milca_edge_divertor_coils, only: coil_condition_t, coil_fit, divertor_conditions
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    ! shape of X01; the snowflake cases X04 use delta = 0.65
    real(dp), parameter :: eps = 0.32_dp, kappa = 1.7_dp
    real(dp) :: delta = 0.33_dp
    character(len=32) :: check
    integer :: failures = 0
    ! field of the line tracer: equilibrium and orientation of (B_R, B_Z)
    type(edge_solovev_t) :: cur
    real(dp) :: sgn = 1

    call get_command_argument(1, check)
    select case (trim(check))
    case ('loop')
        call loop_check()
    case ('snowflake')
        call snowflake_check()
    case ('split')
        call split_check()
    case ('xdivertor')
        call xdivertor_check()
    case ('superx')
        call superx_check()
    case default
        error stop 'usage: test_edge_divertor_shapes loop|snowflake|split|xdivertor|superx'
    end select
    if (failures > 0) error stop 1

contains

    subroutine loop_check()
        type(edge_coil_field_t) :: f
        real(dp), allocatable :: pts(:, :)
        real(dp) :: a, b, g(6), ref, err, r, th, x, y, bf(3), jac(3, 3), bg(3), jg(3, 3), &
            psi_r, psi_z, scale, e_old, ratio
        integer :: n, j, st, i
        a = 0.7_dp
        b = 0.2_dp
        ! on-axis field B_Z = Psi_R/R = mu0 I a^2/(2 (a^2 + dz^2)^(3/2)) as
        ! R -> 0; at R = 1e-3 a the off-axis correction is O(1e-6)
        err = 0
        do i = 1, 5
            y = b + 0.3_dp*(i - 3)
            call loop_jet(1e-3_dp*a, y, a, b, g(1), g(2), g(3), g(4), g(5), g(6))
            ref = a**2/(2*(a**2 + (y - b)**2)**1.5_dp)
            err = max(err, abs(g(2)/(1e-3_dp*a)/ref - 1))
        end do
        print '(a,es10.2)', 'on-axis field at R = 1e-3 a, largest relative error:', err
        call require(err < 3e-6_dp, 'on-axis field')
        ! dipole limit g -> a^2 x^2/(4 r^3); the error falls as (a/r)^2
        e_old = 0
        do i = 1, 4
            r = 20*a*2**(i - 1)
            th = 1.1_dp
            x = r*sin(th)
            y = b + r*cos(th)
            call loop_jet(x, y, a, b, g(1), g(2), g(3), g(4), g(5), g(6))
            err = abs(g(1)/(a**2*x**2/(4*r**3)) - 1)
            if (i > 1) ratio = e_old/err
            e_old = err
        end do
        print '(a,es10.2,a,f6.3)', 'dipole limit at r = 160 a, relative error:', err, &
            ', error ratio per doubling of r:', ratio
        call require(abs(ratio - 4) < 0.05_dp, 'dipole limit converges as (a/r)^2')
        ! Delta* g = 0 and the field and Jacobian against a 4096-gon of the
        ! same area per angle (straight-segment Biot-Savart)
        n = 4096
        allocate (pts(3, n))
        do j = 1, n
            pts(:, j) = [a*sqrt(2*pi/n/sin(2*pi/n))*cos(2*pi*(j - 1)/n), &
                a*sqrt(2*pi/n/sin(2*pi/n))*sin(2*pi*(j - 1)/n), b]
        end do
        call coil_set_from_polylines(f%coils, [n], pts, status=st)
        f%current = [1.0_dp/coil_mu0]
        err = 0
        scale = 0
        do i = 1, 12
            x = 0.15_dp*i
            y = b + 0.4_dp - 0.07_dp*i
            call loop_jet(x, y, a, b, g(1), g(2), g(3), g(4), g(5), g(6))
            scale = max(scale, maxval(abs(g(4:6))))
            err = max(err, abs(g(4) - g(2)/x + g(6)))
            call f%eval([x, 0.0_dp, y], bf, st, jac)
            psi_r = g(2)
            psi_z = g(3)
            ! B_R = -Psi_Z/R, B_Z = Psi_R/R in the plane y = 0 (phi = 0)
            bg = [-psi_z/x, 0.0_dp, psi_r/x]
            jg = 0
            jg(1, 1) = -g(5)/x + psi_z/x**2
            jg(1, 3) = -g(6)/x
            jg(3, 1) = g(4)/x - psi_r/x**2
            jg(3, 3) = g(5)/x
            jg(2, 2) = bg(1)/x
            err = max(err, norm2(bf - bg)/norm2(bg), maxval(abs(jac - jg))/maxval(abs(jg)))
        end do
        print '(a,es10.2)', 'Delta* g, field and Jacobian against Biot-Savart, largest error:', err
        call require(err < 1e-9_dp, 'loop flux against Biot-Savart')
    end subroutine loop_check

    !> Single-null Solov'ev with the X-point xs and A such that the current
    !> density (1 - A) x^2 + A vanishes at R = xs(1) r0 when zero_current.
    subroutine base_equilibrium(sv, xs, zero_current)
        type(edge_solovev_t), intent(out) :: sv
        real(dp), intent(in) :: xs(2)
        logical, intent(in) :: zero_current
        integer :: st
        sv%r0 = 1.65_dp
        sv%b0 = 2.5_dp
        sv%psi0 = 1
        sv%a = 0
        if (zero_current) sv%a = -xs(1)**2/(1 - xs(1)**2)
        call solovev_fit(sv, SOLOVEV_SN, eps, kappa, delta, xs, xs, 0.0_dp, st)
        if (st /= SOLOVEV_OK) error stop 'Solovev fit'
    end subroutine base_equilibrium

    !> Generic divertor coils (R, Z) [m] below the plasma, in units of r0.
    subroutine lower_coils(sv)
        type(edge_solovev_t), intent(inout) :: sv
        real(dp), parameter :: rz(2, 12) = reshape([1.05_dp, -1.25_dp, 1.35_dp, -1.5_dp, &
            1.7_dp, -1.6_dp, 2.05_dp, -1.6_dp, 2.4_dp, -1.45_dp, 2.6_dp, -1.1_dp, 2.6_dp, -0.7_dp, &
            1.2_dp, -1.65_dp, 1.55_dp, -1.75_dp, 1.9_dp, -1.8_dp, 2.25_dp, -1.75_dp, 2.6_dp, -1.5_dp], &
            [2, 12])
        allocate (sv%coil(3, 12))
        sv%coil(1:2, :) = rz/sv%r0
        sv%coil(3, :) = 0
    end subroutine lower_coils

    subroutine shaped(shape, xs, p2, dpsi, legs, zero_current, sv)
        character(*), intent(in) :: shape
        real(dp), intent(in) :: xs(2), p2(2), dpsi, legs(:, :)
        logical, intent(in) :: zero_current
        type(edge_solovev_t), intent(out) :: sv
        type(coil_condition_t), allocatable :: cond(:)
        integer :: st
        call base_equilibrium(sv, xs, zero_current)
        call lower_coils(sv)
        call divertor_conditions(shape, eps, kappa, delta, xs, p2, dpsi, legs, 1e4_dp, cond)
        call coil_fit(sv, cond, 1e-6_dp, xs, st)
        if (st /= SOLOVEV_OK) error stop 'coil fit'
    end subroutine shaped

    !> Largest poloidal field |grad psi|/x on a circle of radius r about p.
    real(dp) function bp_circle(sv, p, r) result(bp)
        type(edge_solovev_t), intent(in) :: sv
        real(dp), intent(in) :: p(2), r
        real(dp) :: jet(6), q(2)
        integer :: k
        bp = 0
        do k = 0, 63
            q = p + r*[cos(2*pi*k/64), sin(2*pi*k/64)]
            call solovev_jet(sv, q, jet)
            bp = max(bp, hypot(jet(2), jet(3))/q(1))
        end do
    end function bp_circle

    !> Parallel length (units of r0) from the outer midplane at psin = 1 + d
    !> down to the floor y = yf, for psi0 = 1 and F = 1; RK4 in the parallel
    !> length.
    !> With pts, dmin returns the closest approach of the line to each point.
    real(dp) function connection(sv, d, yf, pts, dmin) result(l)
        type(edge_solovev_t), intent(in) :: sv
        real(dp), intent(in) :: d, yf
        real(dp), intent(in), optional :: pts(:, :)
        real(dp), intent(out), optional :: dmin(:)
        real(dp) :: p(2), lo, hi, mid, k1(2), k2(2), k3(2), k4(2), h, pn(2), x0
        integer :: it, k
        ! outer-midplane point at psin = 1 + d along y = axis height
        lo = sv%axis(1)/sv%r0
        hi = 1.6_dp
        do it = 1, 200
            mid = (lo + hi)/2
            if (solovev_psin(sv, [mid, sv%axis(2)/sv%r0]*sv%r0) < 1 + d) then
                lo = mid
            else
                hi = mid
            end if
        end do
        x0 = (lo + hi)/2
        p = [x0, sv%axis(2)/sv%r0]
        cur = sv
        sgn = 1
        k1 = rhs(p)
        if (k1(2) > 0) sgn = -1
        l = 0
        h = 2e-3_dp
        if (present(dmin)) dmin = huge(1.0_dp)
        do it = 1, 10000000
            k1 = rhs(p)
            k2 = rhs(p + h/2*k1)
            k3 = rhs(p + h/2*k2)
            k4 = rhs(p + h*k3)
            pn = p + h/6*(k1 + 2*k2 + 2*k3 + k4)
            if (pn(2) < yf) then
                l = l + h*(p(2) - yf)/(p(2) - pn(2))
                return
            end if
            p = pn
            l = l + h
            if (present(dmin)) then
                do k = 1, size(dmin)
                    dmin(k) = min(dmin(k), norm2(p - pts(:, k)))
                end do
            end if
        end do
        error stop 'connection: no floor'
    end function connection

    !> d(x, y)/dl along the line that runs downward from the outer
    !> midplane: (B_R, B_Z)/|B| with B_phi = 1/x.
    function rhs(p) result(v)
        real(dp), intent(in) :: p(2)
        real(dp) :: v(2), jet(6), br, bz, bm
        call solovev_jet(cur, p, jet)
        br = -sgn*jet(3)/p(1)
        bz = sgn*jet(2)/p(1)
        bm = sqrt(br**2 + bz**2 + (1/p(1))**2)
        v = [br, bz]/bm
    end function rhs

    subroutine snowflake_check()
        type(edge_solovev_t), target :: sf, sn
        real(dp) :: xs(2), b(4), slope(3), jet(6), d, l(5), ratio(3)
        integer :: k
        delta = 0.65_dp
        xs = [1 - 1.1_dp*delta*eps, -1.1_dp*kappa*eps]
        call shaped('snowflake', xs, xs, 0.0_dp, reshape([real(dp) ::], [2, 0]), .true., sf)
        call solovev_jet(sf, xs, jet)
        print '(a,5es10.2)', 'jet at the null (psi_x .. psi_yy):', jet(2:6)
        call require(maxval(abs(jet(2:6))) < 1e-9_dp, 'second-order null')
        call base_equilibrium(sn, xs, .true.)
        do k = 1, 4
            b(k) = bp_circle(sf, xs, 1e-3_dp*2**(k - 1)/sf%r0)
        end do
        slope(1:3) = log(b(2:4)/b(1:3))/log(2.0_dp)
        print '(a,3f7.3)', 'snowflake: d ln B_p/d ln r at r = 1.4, 2.8, 5.7 mm:', slope
        call require(abs(slope(1) - 2) < 0.01_dp, 'B_p ~ r^2')
        do k = 1, 4
            b(k) = bp_circle(sn, xs, 1e-3_dp*2**(k - 1)/sn%r0)
        end do
        slope(1:3) = log(b(2:4)/b(1:3))/log(2.0_dp)
        print '(a,3f7.3)', 'single null: d ln B_p/d ln r:', slope
        call require(abs(slope(1) - 1) < 0.01_dp, 'B_p ~ r')
        ! L = c d^(-1/3) + O(1) near a second-order null: successive
        ! differences at halved d grow by 2^(1/3); logarithm: by 1
        do k = 1, 5
            d = 1e-3_dp/2**(k - 1)
            l(k) = connection(sf, d, -0.68_dp)
        end do
        ratio = (l(3:5) - l(2:4))/(l(2:4) - l(1:3))
        print '(a,3f7.4,a,f7.4)', 'snowflake: connection-length difference ratios', ratio, &
            ', 2^(1/3) =', 2**(1/3.0_dp)
        call require(abs(ratio(3) - 2**(1/3.0_dp)) < 0.03_dp, 'L ~ d^(-1/3)')
        do k = 1, 5
            d = 1e-3_dp/2**(k - 1)
            l(k) = connection(sn, d, -0.68_dp)
        end do
        ratio = (l(3:5) - l(2:4))/(l(2:4) - l(1:3))
        print '(a,3f7.4)', 'single null: ratios (1 for ln d)', ratio
        call require(abs(ratio(3) - 1) < 0.03_dp, 'L ~ ln d')
    end subroutine snowflake_check

    !> Two first-order nulls 3 cm apart. The gradient of the current density
    !> across the zero line R = R_s turns the second null into an O-point
    !> in some directions; among the directions where both nulls are
    !> X-points the second one lies in the private flux region (psin < 1)
    !> or in the scrape-off layer (psin > 1).
    subroutine split_check()
        type(edge_solovev_t) :: sv
        real(dp) :: xs(2), p2(2), jet(6), psin(72), th
        logical :: saddle(72)
        integer :: i
        delta = 0.65_dp
        xs = [1 - 1.1_dp*delta*eps, -1.1_dp*kappa*eps]
        do i = 1, 72
            th = 2*pi*(i - 1)/72
            p2 = xs + 0.03_dp/1.65_dp*[cos(th), sin(th)]
            call shaped('split', xs, p2, 0.0_dp, reshape([real(dp) ::], [2, 0]), .true., sv)
            call solovev_jet(sv, p2, jet)
            call require(hypot(jet(2), jet(3)) < 1e-10_dp, 'second null')
            saddle(i) = jet(4)*jet(6) < jet(5)**2
            call solovev_jet(sv, xs, jet)
            call require(hypot(jet(2), jet(3)) < 1e-10_dp, 'primary null')
            saddle(i) = saddle(i) .and. jet(4)*jet(6) < jet(5)**2
            psin(i) = solovev_psin(sv, p2*sv%r0)
        end do
        print '(a,i0,a)', 'two X-points in ', count(saddle), ' of 72 directions'
        print '(a,2f10.6)', 'psin of the second X-point from', minval(psin, saddle), &
            maxval(psin, saddle)
        call require(minval(psin, saddle) < 1 .and. maxval(psin, saddle) > 1, &
            'private-flux and scrape-off splits')
    end subroutine split_check

    !> X-divertor (case X05): a second null on the outer leg on the flux
    !> psi(x_s) + 0.002 (psi_x - psi_axis) of the base equilibrium; near it
    !> B_p falls linearly with the distance, so the flux expansion of the
    !> leg grows as 1/s towards it.
    subroutine xdivertor_check()
        type(edge_solovev_t) :: base, sv
        real(dp) :: xs(2), p2(2), jet(6), j2(6), bp(3), u(2), dpsi
        integer :: k
        xs = [1 - 1.1_dp*delta*eps, -1.1_dp*kappa*eps]
        p2 = [1.70_dp, -1.30_dp]/1.65_dp
        call base_equilibrium(base, xs, .false.)
        dpsi = 0.002_dp*(base%psi_x - base%psi_axis)
        call shaped('xdivertor', xs, p2, dpsi, reshape([real(dp) ::], [2, 0]), .false., sv)
        call solovev_jet(sv, p2, j2)
        call solovev_jet(sv, xs, jet)
        print '(a,es10.2,a,f9.6)', 'target null: |grad psi| =', hypot(j2(2), j2(3)), &
            ', flux offset/requested =', (j2(1) - jet(1))/dpsi
        call require(hypot(j2(2), j2(3)) < 1e-10_dp, 'target null')
        call require(abs((j2(1) - jet(1))/dpsi - 1) < 1e-6_dp, 'target null flux')
        ! along the line from the target null towards the primary
        u = (xs - p2)/norm2(xs - p2)
        do k = 1, 3
            call solovev_jet(sv, p2 + 0.001_dp*2**(k - 1)*u, jet)
            bp(k) = hypot(jet(2), jet(3))/(p2(1) + 0.001_dp*2**(k - 1)*u(1))
        end do
        print '(a,2f7.3)', 'B_p(2s)/B_p(s) at s = 1.65, 3.3 mm from the target null:', &
            bp(2)/bp(1), bp(3)/bp(2)
        call require(abs(bp(2)/bp(1) - 2) < 0.05_dp, 'B_p ~ s at the target null')
    end subroutine xdivertor_check

    !> Super-X (case X06): the separatrix passes through three points of a
    !> straight outer leg, and the line 0.1 mm outside the separatrix at the
    !> outer midplane runs along that leg; the strike radius on the outer
    !> plate sets R_x/R_t. Two points leave the leg free to belong to a
    !> branch that does not start at the primary null.
    subroutine superx_check()
        type(edge_solovev_t) :: sv
        type(coil_condition_t), allocatable :: cond(:)
        real(dp) :: xs(2), legs(2, 3), lo, hi, mid, l, dmin(3), d
        integer :: k, st
        xs = [1 - 1.1_dp*delta*eps, -1.1_dp*kappa*eps]
        legs = reshape([1.80_dp, -1.20_dp, 1.975_dp, -1.275_dp, &
            2.15_dp, -1.35_dp], [2, 3])/1.65_dp
        call base_equilibrium(sv, xs, .false.)
        call lower_coils(sv)
        call divertor_conditions('superx', eps, kappa, delta, xs, xs, 0.0_dp, legs, 1e4_dp, cond)
        call coil_fit(sv, cond, 1e-8_dp, xs, st)
        if (st /= SOLOVEV_OK) error stop 'coil fit'
        do k = 1, size(legs, 2)
            print '(a,f6.3,a,es10.2)', 'leg point R =', legs(1, k)*1.65_dp, ' m: psin - 1 =', &
                solovev_psin(sv, legs(:, k)*sv%r0) - 1
            call require(abs(solovev_psin(sv, legs(:, k)*sv%r0) - 1) < 1e-6_dp, 'leg on separatrix')
        end do
        ! midplane offset of 1e-4 r0 = 0.17 mm in psin
        d = 1e-4_dp
        l = connection(sv, d, -1.45_dp/1.65_dp, legs, dmin)
        print '(a,3f7.2,a)', 'line at psin = 1 + 1e-4 passes the leg points at', dmin*1650, ' mm'
        call require(all(dmin*1650 < 5), 'leg connected to the primary null')
        ! strike point on the outer plate from (2.10,-1.60) to (2.50,-1.20) m
        lo = 0
        hi = 1
        call require((plate_psin(sv, lo) - 1)*(plate_psin(sv, hi) - 1) < 0, 'outer leg strikes the outer plate')
        do k = 1, 60
            mid = (lo + hi)/2
            if ((plate_psin(sv, lo) - 1)*(plate_psin(sv, mid) - 1) <= 0) then
                hi = mid
            else
                lo = mid
            end if
        end do
        print '(a,f6.3,a,f6.3)', 'outer leg strikes the plate at R_t =', 2.10_dp + 0.40_dp*mid, &
            ' m, R_x/R_t =', sv%xpoint(1)/(2.10_dp + 0.40_dp*mid)
    end subroutine superx_check

    !> psin at the fraction t of the X06 outer plate from (2.10,-1.60) to
    !> (2.50,-1.20) m.
    real(dp) function plate_psin(sv, t)
        type(edge_solovev_t), intent(in) :: sv
        real(dp), intent(in) :: t
        plate_psin = solovev_psin(sv, [2.10_dp + 0.40_dp*t, -1.60_dp + 0.40_dp*t])
    end function plate_psin

    subroutine require(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (.not. ok) then
            print '(a)', 'FAIL: '//what
            failures = failures + 1
        end if
    end subroutine require
end program test_edge_divertor_shapes
