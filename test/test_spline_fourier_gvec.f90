program test_spline_fourier_gvec
    ! The spline-Fourier map against GVEC sub-steps on one case
    ! (test/data/gvec-match/<case>, docs/spline-fourier-map.md#matching-gvec).
    ! Same radial elements, degree, modes, quadrature and profiles. GVEC's
    ! zeta is -phi, so a mode (m, n_G) is MILCA's (m, -n_G/nfp) with the same
    ! coefficient for m > 0; for m = 0 MILCA keeps n >= 0 and the sine
    ! coefficient changes sign. iota is -iota_GVEC (milca.nml).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_profiles, &
        sf_map_set_boundary, sf_map_initial, sf_map_full, sf_map_set_full, sf_map_energy, &
        sf_map_point, sf_map_axis_rows, sf_map_solve, sf_map_report_t, SF_OK
    use milca_toroidal_profile, only: toroidal_profile_t
    use fortnum_bspline, only: bspline_workspace_t, bspline_init, bspline_set_knots, &
        bspline_eval_deriv
    use fortnum_status, only: fortnum_status_t
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4.0e-7_dp*pi
    character(512) :: dir
    type(sf_map_t) :: map
    type(toroidal_profile_t) :: profile
    type(sf_map_report_t) :: report
    integer :: nfp, nelem, degree, ngauss, mpol, ntor, mn_nyq(2), status, failures
    real(dp) :: phiedge, iota(0:7), pressure(0:7)
    real(dp), allocatable :: cg(:, :, :), cm(:, :, :), grad(:, :, :), gg(:, :, :)
    real(dp) :: energy, magnetic, ref(3), err
    namelist /gvec_case/ iota, pressure
    failures = 0
    call get_command_argument(1, dir)
    if (len_trim(dir) == 0) error stop 'usage: test_spline_fourier_gvec CASE_DIR'
    call read_meta()
    iota = 0; pressure = 0
    block
        integer :: u
        open (newunit=u, file=trim(dir)//'/milca.nml', status='old')
        read (u, nml=gvec_case)
        close (u)
    end block
    call sf_map_init(map, nfp, mpol, ntor, nelem, degree, mn_nyq(1), mn_nyq(2), ngauss, status)
    if (status /= SF_OK) error stop 'sf_map_init'
    profile%iota = iota(0:)
    profile%pressure = mu0*pressure(0:)
    call sf_map_set_profiles(map, profile, phiedge)
    allocate (cg(map%nbasis, map%nmode, 3), cm(map%nbasis, map%nmode, 3))
    allocate (grad(map%nbasis, map%nmode, 3), gg(map%nbasis, map%nmode, 3))

    call check_basis()
    call check_profiles()
    call check_axis()
    call read_state('state_init.txt', cg)
    call check_initial()
    call sf_map_set_full(map, cg)
    call check_metric()
    call sf_map_energy(map, energy, status, gradient=grad, magnetic=magnetic)
    call read_first_iteration(ref)
    ! W is the same quadrature sum of the same integrand: roundoff only.
    err = maxval(abs([energy, magnetic, energy - magnetic] - ref)/abs(ref(1)))
    call verdict('W, W_mag, W_pres at the initial state', err, 1e-12_dp)
    call read_gradient(gg)
    ! The gradient with respect to the free coefficients is a sum of
    ! O(1) terms per coefficient: roundoff relative to its largest entry.
    err = maxval(abs(grad + gg))/maxval(abs(gg))
    call verdict('dW/dc (free coefficients, all fields and modes)', err, 1e-10_dp)
    call check_converged()
    call check_harmonic()
    if (failures > 0) error stop 'spline-Fourier map differs from GVEC'
contains
    subroutine verdict(label, value, tolerance)
        character(*), intent(in) :: label
        real(dp), intent(in) :: value, tolerance
        print '(a,es10.2,a,es8.1,a)', label//': ', value, ' (tolerance ', tolerance, ')'
        if (.not. value <= tolerance) failures = failures + 1
    end subroutine

    subroutine read_meta()
        character(64) :: key
        character(256) :: line
        integer :: u, ios, mn(2)
        open (newunit=u, file=trim(dir)//'/meta.txt', status='old')
        do
            read (u, '(a)', iostat=ios) line
            if (ios /= 0) exit
            if (line(1:1) == '#') cycle
            read (line, *) key
            select case (trim(key))
            case ('nfp'); read (line, *) key, nfp
            case ('PhiEdge'); read (line, *) key, phiedge
            case ('nElems'); read (line, *) key, nelem
            case ('degGP'); read (line, *) key, ngauss; ngauss = ngauss + 1
            case ('mn_nyq'); read (line, *) key, mn_nyq
            case ('X1_deg'); read (line, *) key, degree
            case ('X1_mn_max'); read (line, *) key, mn; mpol = mn(1); ntor = mn(2)
            end select
        end do
        close (u)
    end subroutine

    subroutine check_basis()
        ! Gauss points, weights and B-spline values and slopes.
        type(bspline_workspace_t) :: ws
        type(fortnum_status_t) :: fs
        real(dp) :: dv(0:1, map%nbasis), rho, w, b, db, e1, e2
        integer :: u, ios, igp, ie, ib
        character(256) :: line
        call bspline_init(ws, degree + 1, nelem + 1, fs)
        call bspline_set_knots(ws, map%breaks, fs)
        e1 = 0; e2 = 0
        open (newunit=u, file=trim(dir)//'/basis_s_X1.txt', status='old')
        do
            read (u, '(a)', iostat=ios) line
            if (ios /= 0) exit
            if (line(1:1) == '#') cycle
            read (line, *) igp, rho, w, ie, ib, b, db
            e1 = max(e1, abs(rho - map%rho(igp)), abs(w - map%wrad(igp)))
            call bspline_eval_deriv(ws, rho, 1, dv, fs)
            e2 = max(e2, abs(dv(0, ib) - b), abs(dv(1, ib) - db)/nelem)
        end do
        close (u)
        call verdict('radial Gauss points and weights', e1, 1e-15_dp)
        call verdict('B-spline values and slopes/nelem', e2, 1e-13_dp)
    end subroutine

    subroutine check_profiles()
        ! Phi'(rho) and chi'(rho) of GVEC are MILCA's Phi'/2pi and -chi'/2pi.
        real(dp) :: rho, w, phi, dphi, dchi, io, p, e
        integer :: u, ios, igp
        character(256) :: line
        e = 0
        open (newunit=u, file=trim(dir)//'/profiles.txt', status='old')
        do
            read (u, '(a)', iostat=ios) line
            if (ios /= 0) exit
            if (line(1:1) == '#') cycle
            read (line, *) igp, rho, w, phi, dphi, dchi, io, p
            e = max(e, abs(map%phip(igp) - dphi)/dphi, abs(map%chip(igp) + dchi)/dphi, &
                abs(map%pres(igp) - mu0*p)/max(1.0_dp, mu0*maxval(abs(pressure))))
        end do
        close (u)
        call verdict('Phi'', chi'' and mu0 p at the Gauss points', e, 1e-14_dp)
    end subroutine

    subroutine check_axis()
        ! Dependent axis coefficients c(1:nD) = C c(nD+1:p+1) per mode.
        character(256) :: line
        character(8) :: tag
        real(dp) :: crow(degree + 1), e(degree + 1, degree + 1), err
        integer :: u, ios, im, m, n, bca, bce, nd, nd2, k
        err = 0
        nd = 0
        open (newunit=u, file=trim(dir)//'/bc_X1.txt', status='old')
        do
            read (u, '(a)', iostat=ios) line
            if (ios /= 0) exit
            if (line(1:1) == '#') cycle
            read (line, *) tag
            if (trim(tag) == 'mode') then
                read (line, *) tag, im, m, n, bca, bce, nd
                call sf_map_axis_rows(map, m, nd2, e)
                if (nd2 /= nd) err = huge(1.0_dp)
            else
                read (line, *) tag, k, crow(1:nd)
                err = max(err, maxval(abs(crow(1:nd) - e(1:nd, k - nd))))
            end if
        end do
        close (u)
        call verdict('axis conditions: dependent coefficients', err, 1e-13_dp)
    end subroutine

    integer function mode_of(m, ng, sgn) result(k)
        ! MILCA mode of GVEC (m, n_G); sgn: coefficient sign of a sine field.
        integer, intent(in) :: m, ng
        integer, intent(out) :: sgn
        integer :: n
        n = -ng/nfp
        sgn = 1
        if (m == 0 .and. n < 0) then
            n = -n; sgn = -1
        end if
        do k = 1, map%nmode
            if (map%m(k) == m .and. map%n(k) == n) return
        end do
        error stop 'GVEC mode outside the MILCA mode set'
    end function

    subroutine read_state(name, c)
        character(*), intent(in) :: name
        real(dp), intent(out) :: c(:, :, :)
        character(256) :: line
        character(8) :: var
        real(dp) :: value
        integer :: u, ios, ib, im, m, ng, k, sgn, f
        c = 0
        open (newunit=u, file=trim(dir)//'/'//name, status='old')
        do
            read (u, '(a)', iostat=ios) line
            if (ios /= 0) exit
            if (line(1:1) == '#') cycle
            read (line, *) var, ib, im, m, ng, value
            k = mode_of(m, ng, sgn)
            f = merge(1, merge(2, 3, trim(var) == 'X2'), trim(var) == 'X1')
            if (f /= 1) value = sgn*value
            c(ib, k, f) = value
        end do
        close (u)
    end subroutine

    subroutine check_initial()
        ! Initial R, Z: axis/boundary blend, Greville interpolation, axis
        ! conditions. The axis is GVEC's (first m = 0 coefficient).
        real(dp) :: raxis(0:ntor), zaxis(0:ntor), bnd(4, -ntor:ntor, 0:mpol)
        integer :: k
        raxis = 0; zaxis = 0; bnd = 0
        do k = 1, map%nmode
            if (map%m(k) == 0) then
                raxis(map%n(k)) = cg(1, k, 1); zaxis(map%n(k)) = cg(1, k, 2)
            end if
            bnd(1, map%n(k), map%m(k)) = cg(map%nbasis, k, 1)
            bnd(4, map%n(k), map%m(k)) = cg(map%nbasis, k, 2)
        end do
        call sf_map_set_boundary(map, bnd, ntor, status)
        if (status /= SF_OK) error stop 'boundary'
        call sf_map_initial(map, raxis, zaxis, status)
        if (status /= SF_OK) error stop 'initial map'
        call sf_map_full(map, cm)
        call verdict('initial R, Z coefficients', &
            maxval(abs(cm(:, :, 1:2) - cg(:, :, 1:2)))/maxval(abs(cg(:, :, 1))), 1e-13_dp)
    end subroutine

    subroutine check_metric()
        ! Map, Jacobian, metric and |B|^2 on GVEC's sample points
        ! (d/dzeta = -d/dphi).
        character(1024) :: line
        real(dp) :: s(24), v(10), x(3), b(3), jac, mine(15), theirs(15), scale(15), e
        integer :: u, ios, igp, imn
        e = 0
        open (newunit=u, file=trim(dir)//'/metric_0000.txt', status='old')
        do
            read (u, '(a)', iostat=ios) line
            if (ios /= 0) exit
            if (line(1:1) == '#') cycle
            read (line, *) igp, s(1), imn, s(2:22)
            call sf_map_point(map, s(1), s(2), -s(3), x, b, jac, status, v)
            mine = [v(1), v(5), v(2), v(6), v(3), v(7), -v(4), -v(8), v(9), -v(10), jac, &
                v(3)**2 + v(7)**2, -(v(3)*v(4) + v(7)*v(8)), v(4)**2 + v(8)**2 + v(1)**2, &
                sum(b**2)]
            theirs = [s(4:13), s(16), s(17:19), s(22)]
            ! the theta-zeta metric is quadratic in the geometry, J cubic
            scale = [(maxval(abs(s(4:5))), ios=1, 10), maxval(abs(s(4:5)))**3, &
                (maxval(abs(s(4:5)))**2, ios=1, 3), s(22)]
            e = max(e, maxval(abs(mine - theirs)/scale))
        end do
        close (u)
        call verdict('R, Z, derivatives, J, g_tt, g_tz, |B|^2 at samples', e, 1e-12_dp)
    end subroutine

    subroutine read_first_iteration(w)
        real(dp), intent(out) :: w(3)
        character(512) :: line
        real(dp) :: it, dt
        integer :: u
        open (newunit=u, file=trim(dir)//'/iterations_0000.txt', status='old')
        read (u, '(a)') line
        read (u, *) it, dt, w
        close (u)
    end subroutine

    subroutine read_gradient(g)
        ! -dW/dc with respect to the free coefficients ("constrained").
        real(dp), intent(out) :: g(:, :, :)
        character(256) :: line
        character(8) :: var
        real(dp) :: raw, con, pre
        integer :: u, ios, ib, im, m, ng, k, sgn, f
        g = 0
        open (newunit=u, file=trim(dir)//'/grad_0000.txt', status='old')
        do
            read (u, '(a)', iostat=ios) line
            if (ios /= 0) exit
            if (line(1:1) == '#') cycle
            read (line, *) var, ib, im, m, ng, raw, con, pre
            k = mode_of(m, ng, sgn)
            f = merge(1, merge(2, 3, trim(var) == 'X2'), trim(var) == 'X1')
            if (f /= 1) con = sgn*con
            g(ib, k, f) = con
        end do
        close (u)
    end subroutine

    subroutine check_converged()
        ! Newton from GVEC's initial state against GVEC's converged state of
        ! the same discrete energy. The relabelling theta -> theta + eta,
        ! lambda -> lambda + eta changes this energy only at its truncation
        ! level, so both solvers stop at different points of a flat valley:
        ! W agrees to 1e-10 relative (GVEC: W moves by 1.5e-10 after its
        ! lambda step falls below 1e-8), the axis and surfaces to the
        ! truncation error, bounded here by 1e-4 of the minor radius.
        real(dp) :: wref, fin(map%nbasis, map%nmode, 3), x(3), xr(3), b(3), jac, a
        real(dp) :: ea, es, best, dist(-1:1), t, tb
        character(256) :: line, key
        type(sf_map_t) :: other
        integer :: u, ios, i, j, q, l
        open (newunit=u, file=trim(dir)//'/result.txt', status='old')
        do
            read (u, '(a)', iostat=ios) line
            if (ios /= 0) exit
            read (line, *) key
            if (trim(key) == 'W') read (line, *) key, wref
        end do
        close (u)
        call sf_map_solve(map, 1e-10_dp, 200, report, status)
        if (status /= SF_OK) error stop 'Newton did not converge'
        call sf_map_energy(map, energy, status)
        print '(a,i0,a,2es24.15)', 'Newton steps ', report%iterations, ', W (MILCA, GVEC) ', &
            energy, wref
        call verdict('converged W, relative', abs(energy - wref)/abs(wref), 1e-10_dp)
        ! Geometry independent of the surface parametrisation: the axis, and
        ! the distance of rho = 1/2 points from GVEC's rho = 1/2 surface
        ! (nearest of 2048 angles, refined by the local quadratic).
        call read_state('state_final.txt', fin)
        other = map
        call sf_map_set_full(other, fin)
        a = maxval(abs(fin(map%nbasis, :, 2)))
        ea = 0; es = 0
        do j = 0, 3
            call sf_map_point(map, 0.0_dp, 0.0_dp, 2*pi*j/(4*nfp), x, b, jac, status)
            call sf_map_point(other, 0.0_dp, 0.0_dp, 2*pi*j/(4*nfp), xr, b, jac, status)
            ea = max(ea, maxval(abs(x(1:2) - xr(1:2))))
            do i = 0, 7
                call sf_map_point(map, 0.5_dp, 2*pi*i/8, 2*pi*j/(4*nfp), x, b, jac, status)
                best = huge(1.0_dp); tb = 0
                do q = 0, 2047
                    t = 2*pi*q/2048
                    call sf_map_point(other, 0.5_dp, t, 2*pi*j/(4*nfp), xr, b, jac, status)
                    if (norm2(x(1:2) - xr(1:2)) < best) then
                        best = norm2(x(1:2) - xr(1:2)); tb = t
                    end if
                end do
                do l = -1, 1
                    call sf_map_point(other, 0.5_dp, tb + l*2*pi/2048, 2*pi*j/(4*nfp), xr, &
                        b, jac, status)
                    dist(l) = norm2(x(1:2) - xr(1:2))**2
                end do
                es = max(es, sqrt(max(0.0_dp, dist(0) - (dist(1) - dist(-1))**2 &
                    /(8*(dist(1) - 2*dist(0) + dist(-1))))))
            end do
        end do
        call verdict('converged axis R, Z / minor radius', ea/a, 1e-4_dp)
        call verdict('converged rho = 1/2 surface distance / minor radius', es/a, 1e-4_dp)
    end subroutine

    subroutine check_harmonic()
        ! The harmonic lambda (rho^m l_k, no radial freedom) removes the flat
        ! relabelling valley: Newton converges quadratically, and the energy
        ! of the smaller discrete space lies above the spline-lambda one by
        ! its truncation error. At these resolutions that is up to 1.6e-6 in
        ! W and 1.2e-3 of the minor radius on the axis (QA); on the rotating
        ! ellipse it falls from 1.4e-8 and 1e-3 to 2e-10 and 1.4e-4 when the
        ! elements, mpol and ntor are doubled.
        type(sf_map_t) :: hm
        type(sf_map_report_t) :: hr
        real(dp) :: wh, x(3), xr(3), b(3), jac, ea, a
        integer :: j
        call sf_map_init(hm, nfp, mpol, ntor, nelem, degree, mn_nyq(1), mn_nyq(2), ngauss, &
            status, harmonic=.true.)
        call sf_map_set_profiles(hm, profile, phiedge)
        hm%y(:, :, 1:2) = map%y(:, :, 1:2)
        call read_state('state_init.txt', cg)
        call sf_map_set_full(hm, cg)
        hm%y(:, :, 3) = 0
        call sf_map_solve(hm, 1e-10_dp, 100, hr, status)
        if (status /= SF_OK) error stop 'harmonic Newton did not converge'
        wh = hr%energy
        a = maxval(abs(cg(map%nbasis, :, 2)))
        ea = 0
        do j = 0, 3
            call sf_map_point(map, 0.0_dp, 0.0_dp, 2*pi*j/(4*nfp), x, b, jac, status)
            call sf_map_point(hm, 0.0_dp, 0.0_dp, 2*pi*j/(4*nfp), xr, b, jac, status)
            ea = max(ea, maxval(abs(x(1:2) - xr(1:2))))
        end do
        print '(a,i0,a,es24.15,a,es10.2)', 'harmonic lambda: Newton steps ', hr%iterations, &
            ', W ', wh, ', |g|/|g0| ', hr%gradient/hr%initial_gradient
        call verdict('W(harmonic) - W(spline), relative', (wh - energy)/abs(energy), 3e-6_dp)
        call verdict('W(harmonic) >= W(spline) - roundoff', &
            max(0.0_dp, energy - wh - 1e-14_dp*abs(energy)), 0.0_dp)
        call verdict('harmonic axis R, Z / minor radius', ea/a, 3e-3_dp)
    end subroutine
end program test_spline_fourier_gvec
