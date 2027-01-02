!> Zonal-flow residual of the flux tube against the exact long-time limit of the collisionless
!! equation. Once the oscillations have mixed, e^(i W) h with v_par d_par W = omega_d is constant along
!! every orbit and keeps the orbit average of its source,
!!   h = e^(-i W) <e^(i W) (G_0 + J0 phi F)>_orbit,   W = C v_par/B,                              (1)
!! for finite orbit width and Larmor radius. Quasineutrality with (1) is a linear system for phi(z),
!! solved here with cos(m z) in z and quadratures over energy and the turning point, independent of the
!! Hermite and Laguerre functions and of the transforms along z in the flux tube.
!! The limit k_x -> 0 at small inverse aspect ratio is 1/(1 + q^2 Theta/eps^2),
!! Theta = 1.6 eps^(3/2) + eps^2/2 + 0.36 eps^(5/2)
!! [Xiao and Catto, Phys. Plasmas 13, 102311 (2006), doi:10.1063/1.2358497 for the form of Theta].
!! h jumps at the boundary between trapped and passing particles. N smooth functions of v_par resolve a
!! width of N^(-1/2), the distance of their nodes, and the error of the flux tube is a sum of a term N^(-1/2)
!! from the jump and a term N^(-1). Both are positive here, so that the limits taken from two N with either
!! power alone enclose the exact one. The runs have no filter: their states all keep their free energy, and
!! the average over time is the projection onto the steady ones.
!! usage: test_gk_tube_residual CBC32_EIK [NV NMU T_END NV_FINE]
program test_gk_tube_residual
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_gen_laguerre, gauss_legendre_ab
    use milca_gk_eik, only: gk_eik_t, gk_eik_read
    use milca_gk_tube_nonlinear, only: gk_nl_geometry_t, gk_nl_t, gk_nl_init, gk_nl_segment, gk_nl_fields, &
        gk_nl_step
    implicit none
    real(dp), parameter :: pi = 4*atan(1.0_dp), kx(2) = [0.05_dp, 0.2_dp]
    real(dp), parameter :: eps = 0.5_dp/2.77778_dp, q0 = 1.4_dp
    type(gk_eik_t) :: e
    type(gk_nl_geometry_t) :: g
    character(512) :: path
    real(dp) :: exact, coarse, run(2), swing(2), low, high, t_end = 400, theta, wide, a
    logical :: bad = .false.
    integer :: n, st, nv = 24, nmu = 12, nv_fine = 48
    call get_command_argument(1, path)
    call gk_eik_read(trim(path), e, st)
    if (st /= 0) error stop 'eik'
    call gk_nl_segment(e, 33, 32, g)
    if (command_argument_count() > 1) then
        call get_command_argument(2, path); read (path, *) nv
        call get_command_argument(3, path); read (path, *) nmu
        call get_command_argument(4, path); read (path, *) t_end
        call get_command_argument(5, path); read (path, *) nv_fine
    end if
    theta = 1.6_dp*eps**1.5_dp + eps**2/2 + 0.36_dp*eps**2.5_dp
    wide = 1/(1 + q0**2*theta/eps**2)
    exact = residual(1e-3_dp, 48, 24, 256, 10)
    print '(a, f9.6, a, f9.6)', 'k_x -> 0: orbits', exact, '  small inverse aspect ratio', wide
    ! the next order of the expansion is eps^3 of about 1.5 eps^(3/2)
    if (abs(exact/wide - 1) > 0.15_dp) error stop 'FAIL: limit of small k_x'
    do n = 1, size(kx)
        coarse = residual(kx(n), 24, 12, 128, 7)
        exact = residual(kx(n), 48, 24, 256, 10)
        call evolve(kx(n), nv, run(1), swing(1))
        call evolve(kx(n), nv_fine, run(2), swing(2))
        a = real(nv, dp)/nv_fine
        low = (run(2) - sqrt(a)*run(1))/(1 - sqrt(a)); high = (run(2) - a*run(1))/(1 - a)
        print '(a, f5.2, a, f9.6, a, es8.1, 2(a, i3, a, f9.6, a, es8.1), a, f9.6, a, 2es10.2)', 'k_x', kx(n), '  orbits', exact, &
            ' +-', abs(exact - coarse), '  flux tube', nv, ':', run(1), ' +-', swing(1), ' ', nv_fine, ':', run(2), ' +-', swing(2), &
            '  limits', low, '  relative', low/exact - 1, high/exact - 1
        if (abs(exact - coarse) > 2e-3_dp*exact) error stop 'FAIL: orbit quadrature'
        ! the change of the averages with the time window, as it enters the two limits
        low = low - (swing(2) + sqrt(a)*swing(1))/(1 - sqrt(a)); high = high + (swing(2) + a*swing(1))/(1 - a)
        if (exact < low .or. exact > high) bad = .true.
        ! the runs themselves come from above and closer with more functions
        if (run(1) < run(2) .or. run(2) < exact) bad = .true.
    end do
    if (bad) error stop 'FAIL: residual'
    print '(a)', 'All tests passed!'
contains
    !> <phi>(infinity)/<phi>(0) for G_0 = F from (1), with np pitches per class, ne energies, nz points of an
    !> orbit and cos(0) .. cos(m z).
    real(dp) function residual(k, np, ne, nz, m) result(r)
        real(dp), intent(in) :: k
        integer, intent(in) :: np, ne, nz, m
        real(dp) :: u(np), wu(np), en(ne), we(ne), x(24), wx(24), a(0:m, 0:m), same(0:m, 0:m), b(0:m), z(nz), jac(nz), bm(nz), &
            k2(nz), c0, zb, lam, dlam, w, volume, den(nz), dens(nz), phi0, fa, avg, bmax, slope, s(nz), wz(nz)
        complex(dp) :: av(0:m), one, ph(nz)
        integer :: i, j, l, n, class
        call gauss_legendre_ab(np, 0.0_dp, 1.0_dp, u, wu)
        call gauss_gen_laguerre(ne, 0.5_dp, en, we)
        call gauss_gen_laguerre(24, 0.0_dp, x, wx)
        c0 = shift(k)
        bmax = value(g%bmag, pi)
        a = 0; b = 0
        ! weak form of tau (phi - <phi>) + phi - int J0 h, the last two by the same orbits, so that their
        ! difference of order k^2 stays accurate, tau = 1, and phi(0) from D phi = n + tau <phi>
        z = [(pi*(2*l - 1)/nz, l=1, nz)]
        do l = 1, nz
            bm(l) = value(g%bmag, z(l))
            k2(l) = k**2*value(g%gds22/g%bmag**2, z(l))/g%shat**2
            den(l) = 2 - sum(wx*bessel_j0(sqrt(2*x*k2(l)))**2)
            dens(l) = sum(wx*bessel_j0(sqrt(2*x*k2(l))))
        end do
        volume = sum(1/bm)*2*pi/nz; wz = (1/bm)/sum(1/bm)
        do i = 0, m
            do j = 0, m
                a(i, j) = sum(wz*cos(i*z)*cos(j*z)) - sum(wz*cos(i*z))*sum(wz*cos(j*z))
            end do
        end do
        phi0 = sum(wz*dens/den)/sum(wz*(den - 1)/den)
        do class = 1, 2
            do n = 1, np
                if (class == 1) then
                    ! passing, dense at the boundary
                    lam = (1 - u(n)**2)/bmax; dlam = 2*u(n)/bmax*wu(n)
                    s = z - pi; jac = 2*pi/nz
                else
                    ! trapped up to z_b, z = z_b sin(s)
                    zb = pi*(1 - u(n)**2)
                    slope = (value(g%bmag, zb + 1e-5_dp) - value(g%bmag, zb - 1e-5_dp))/2e-5_dp
                    lam = 1/value(g%bmag, zb); dlam = slope*lam**2*2*pi*u(n)*wu(n)
                    s = (z - pi)/2
                    jac = zb*cos(s)*pi/nz; s = zb*sin(s)
                end if
                do l = 1, nz
                    bm(l) = value(g%bmag, s(l))
                    k2(l) = k**2*value(g%gds22/g%bmag**2, s(l))/g%shat**2
                end do
                jac = jac/sqrt(max(1 - lam*bm, 1e-14_dp))
                do i = 0, m
                    do j = 0, m
                        same(j, i) = sum(jac*cos(i*s)*cos(j*s))/sum(jac)
                    end do
                end do
                do j = 1, ne
                    ph = exp((0, 1)*c0*sqrt(2*en(j)*max(1 - lam*bm, 0.0_dp))/bm)
                    if (class == 2) ph = real(ph)
                    one = sum(jac*ph)/sum(jac)
                    do i = 0, m
                        av(i) = sum(jac*ph*bessel_j0(sqrt(2*lam*en(j)*bm*k2))*cos(i*s))/sum(jac)
                    end do
                    ! both directions, F normalised to density 1
                    w = we(j)*dlam*sum(jac)/sqrt(pi)/volume
                    b = b + w*real(av*conjg(one))
                    do i = 0, m
                        a(:, i) = a(:, i) + w*(same(:, i) - real(av*conjg(av(i))))
                    end do
                end do
            end do
        end do
        do i = 0, m
            do j = i + 1, m
                fa = a(j, i)/a(i, i)
                a(j, :) = a(j, :) - fa*a(i, :); b(j) = b(j) - fa*b(i)
            end do
        end do
        do i = m, 0, -1
            b(i) = (b(i) - dot_product(a(i, i + 1:), b(i + 1:)))/a(i, i)
        end do
        avg = 0
        do i = 0, m
            avg = avg + b(i)*sum(wz*cos(i*z))
        end do
        r = avg/phi0
    end function residual

    !> C of (1), the same at every point of an axisymmetric surface.
    real(dp) function shift(k) result(c)
        real(dp), intent(in) :: k
        real(dp) :: at(3)
        integer :: j, l
        do j = 1, 3
            l = 17 + 4*j
            at(j) = -k*g%gbdrift0(l)/(2*g%shat)*g%bmag(l)**2/(g%gradpar*g%dbdz(l))
        end do
        c = at(2)
        if (maxval(abs(at/c - 1)) > 2e-3_dp) error stop 'FAIL: radial drift against the field strength'
    end function shift

    !> Trigonometric interpolation of an even function of z on the points of g.
    real(dp) function value(f, z)
        real(dp), intent(in) :: f(:), z
        integer :: n, i
        n = size(f)
        value = sum(f)/n
        do i = 1, n/2
            value = value + merge(1, 2, i == n/2)*sum(f*cos(i*g%z))/n*cos(i*z)
        end do
    end function value

    !> <phi>(t)/<phi>(0) averaged over the last half of the run with the weight sin^2, which removes the
    !! remaining oscillation, and the change against the half that ends at 5/6.
    subroutine evolve(k, nv, mean, swing)
        real(dp), intent(in) :: k
        integer, intent(in) :: nv
        real(dp), intent(out) :: mean, swing
        type(gk_nl_t) :: s
        real(dp), allocatable :: f(:)
        real(dp) :: dt, unit
        integer :: n, steps
        unit = 1
        do n = 1, 2
            if (n == 2) deallocate (s%q)
            block
                type(gk_nl_t) :: fresh
                s = fresh
            end block
            s%nx = 4; s%ny = 4; s%nv = nv; s%nmu = nmu; s%jtwist = 1; s%y0 = unit
            s%nonlinear = .false.; s%par_fourier = .true.; s%nu_v = 0
            call gk_nl_init(s, g, st)
            if (st /= 0) error stop 'init'
            unit = s%kx(2)/k
        end do
        s%q = 0
        s%q(:, :, :, 2, 1) = s%sf; s%q(:, :, :, 3, 1) = s%sf
        dt = 2/s%rate_lin; steps = ceiling(t_end/dt)
        allocate (f(0:steps))
        do n = 0, steps
            if (n > 0) call gk_nl_step(s, dt)
            call gk_nl_fields(s, s%q)
            f(n) = sum(s%wz*real(s%phi(:, 2, 1)))
        end do
        f = f/f(0)
        mean = smooth(f(steps/2:))
        swing = abs(mean - smooth(f(steps/3:5*steps/6)))
    end subroutine evolve

    pure real(dp) function smooth(f)
        real(dp), intent(in) :: f(:)
        integer :: i
        smooth = sum([(sin(pi*i/(size(f) + 1))**2*f(i), i=1, size(f))])*2/(size(f) + 1)
    end function smooth
end program test_gk_tube_residual
