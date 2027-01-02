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
!! width of N^(-1/2), so that the residual of a run is still 5 % too high at 48 velocities. The steady state of the
!! discrete equations is therefore also found directly: dG/dt = L h with a skew L gives
!!   h = lim_(s -> 0) s (s - L)^(-1) (G_0 + J0 phi F),                                           (2)
!! by elimination in the Hermite functions, which L couples to two neighbours on each side, for thousands of them.
!! (a) The runs in time, without filter, have the residual of (2) at the same number of velocities.
!! (b) (2) at many velocities has that of (1).
!! usage: test_gk_tube_residual CBC32_EIK [NV NMU T_END NV_FINE]
program test_gk_tube_residual
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_gen_laguerre, gauss_legendre_ab
    use fortnum_lapack_lu, only: fortnum_zgetrf, fortnum_zgetrs
    use milca_gk_eik, only: gk_eik_t, gk_eik_read
    use milca_gk_tube_nonlinear, only: gk_nl_geometry_t, gk_nl_t, gk_nl_init, gk_nl_segment, gk_nl_fields, &
        gk_nl_step
    implicit none
    real(dp), parameter :: pi = 4*atan(1.0_dp), kx(2) = [0.05_dp, 0.2_dp]
    real(dp), parameter :: eps = 0.5_dp/2.77778_dp, q0 = 1.4_dp
    type(gk_eik_t) :: e
    type(gk_nl_geometry_t) :: g
    character(512) :: path
    real(dp) :: exact, coarse, run(2), swing(2), same(2), fine(2), t_end = 400, theta, wide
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
        same = [steady(kx(n), 32, nv, nmu), steady(kx(n), 32, nv_fine, nmu)]
        ! half of the points and velocities leave twice the error and more
        fine = [steady(kx(n), 48, 1024, nmu), steady(kx(n), 64, 3072, nmu)]
        print '(a, f5.2, a, f9.6, a, es8.1, 2(a, i3, a, f9.6, a, es8.1, a, f9.6), a, 2f9.6, a, 2f8.4)', 'k_x', kx(n), '  orbits', exact, &
            ' +-', abs(exact - coarse), '  flux tube', nv, ':', run(1), ' +-', swing(1), ' steady', same(1), ' ', nv_fine, ':', run(2), &
            ' +-', swing(2), ' steady', same(2), '  many velocities', fine, '  relative', fine/exact - 1
        if (abs(exact - coarse) > 2e-3_dp*exact) error stop 'FAIL: orbit quadrature'
        ! Oscillations that the window of the average leaves: 7e-4 at t = 400, 1e-4 at t = 800
        if (any(abs(run - same) > 1e-3_dp*exact)) bad = .true.
        ! 0.3 to 0.4 % remain of the points along the line and of the velocities
        if (abs(fine(2)/exact - 1) > 5e-3_dp) bad = .true.
        if (abs(fine(2) - exact) > abs(fine(1) - exact)) bad = .true.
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

    !> The residual by (2) at a small s on nz points of the line and nv x nmu velocities of the flux tube. In the
    !> Hermite functions m of v_par the unknowns are pairs (2 p, 2 p + 1), and only m = 0 has a density.
    real(dp) function steady(k, nz, nv, nmu) result(r)
        real(dp), intent(in) :: k
        integer, intent(in) :: nz, nv, nmu
        real(dp), parameter :: s = 1e-4_dp
        real(dp) :: z(nz), bm(nz), db(nz), k2(nz), drift(nz), wz(nz), d(nz, nz), y(nmu), wy(nmu), j0(nz), e(nz), w(nz), &
            n0(nz), den(nz), mu, bmin, c
        complex(dp) :: a(nz, nz), b(nz), step(nz, nz)
        integer :: i, j, t, pivot(nz)
        c = shift(k)
        z = [(pi*(2*(i - 1) - nz)/nz, i=1, nz)]
        do i = 1, nz
            bm(i) = value(g%bmag, z(i)); db(i) = (value(g%bmag, z(i) + 1e-5_dp) - value(g%bmag, z(i) - 1e-5_dp))/2e-5_dp
            k2(i) = k**2*value(g%gds22/g%bmag**2, z(i))/g%shat**2
            do j = 1, nz
                ! derivative of the trigonometric interpolation
                d(i, j) = 0
                if (i /= j) d(i, j) = merge(0.5_dp, -0.5_dp, mod(i - j, 2) == 0)/tan(pi*(i - j)/nz)
            end do
        end do
        ! of v^2 and of mu B, by the constant C of (1)
        drift = -c*g%gradpar*db/bm**2
        bmin = minval(g%bmag)
        wz = (1/bm)/sum(1/bm)
        call gauss_gen_laguerre(nmu, 0.0_dp, y, wy)
        a = 0; b = 0; n0 = 0; den = 2
        do i = 1, nz
            a(i, i) = 2
        end do
        a = a - spread(wz, 1, nz)
        !$omp parallel do schedule(dynamic) private(mu, j0, e, w, step, j) reduction(+:a, b, n0, den)
        do t = 1, nmu
            mu = y(t)/bmin
            j0 = bessel_j0(sqrt(2*mu*bm*k2)); e = exp(-mu*bm/2)
            w = wy(t)*bm/bmin*exp(y(t) - mu*bm/2)
            call projection(nz, nv, s, g%gradpar*d, mu*g%gradpar*db/2, drift, drift*mu*bm, step)
            do j = 1, nz
                a(:, j) = a(:, j) - w*j0*step(:, j)*j0(j)*e(j)
            end do
            b = b + w*j0*matmul(step, e); n0 = n0 + w*j0*e; den = den - w*j0**2*e
        end do
        !$omp end parallel do
        call fortnum_zgetrf(nz, nz, a, nz, pivot, i)
        if (i /= 0) error stop 'steady'
        call fortnum_zgetrs('N', nz, 1, a, nz, pivot, b, nz, i)
        r = sum(wz*real(b))*sum(wz*(den - 1)/den)/sum(wz*n0/den)
    end function steady

    !> Block m = 0 of s (s - L)^(-1) for L = -v d + mirror 2 d/dv - i (curv v^2 + gradb).
    subroutine projection(nz, nv, s, d, mirror, curv, gradb, first)
        integer, intent(in) :: nz, nv
        real(dp), intent(in) :: s, d(nz, nz), mirror(nz), curv(nz), gradb(nz)
        complex(dp), intent(out) :: first(nz, nz)
        complex(dp), dimension(2*nz, 2*nz) :: now, above, below
        real(dp) :: up(nz, nz), down(nz, nz)
        integer :: p, m, i, info, pivot(2*nz)
        ! v f_m = (m + 1)^(1/2) f_(m+1) + m^(1/2) f_(m-1), 2 df_m/dv = m^(1/2) f_(m-1) - (m + 1)^(1/2) f_(m+1):
        ! the row m takes from m + 1 with the matrix up and from m - 1 with down
        up = -d; down = -d
        do i = 1, nz
            up(i, i) = up(i, i) + mirror(i); down(i, i) = down(i, i) - mirror(i)
        end do
        do p = nv/2 - 1, 0, -1
            m = 2*p
            above = 0
            above(:nz, nz + 1:) = -sqrt(m + 1.0_dp)*up
            above(nz + 1:, :nz) = -sqrt(m + 1.0_dp)*down
            do i = 1, nz
                above(i, i) = s + (0, 1)*(gradb(i) + (2*m + 1)*curv(i))
                ! the last function has no neighbour above
                above(nz + i, nz + i) = s + (0, 1)*(gradb(i) + merge(2*m + 3, m + 1, m + 2 < nv)*curv(i))
            end do
            if (m + 2 < nv) then
                ! now holds the pivot block of the pair above
                call fortnum_zgetrf(2*nz, 2*nz, now, 2*nz, pivot, info)
                if (info /= 0) error stop 'projection'
                below = 0
                below(:nz, nz + 1:) = -sqrt(m + 2.0_dp)*down
                call diagonals(below, m, curv)
                call fortnum_zgetrs('N', 2*nz, 2*nz, now, 2*nz, pivot, below, 2*nz, info)
                now = 0
                now(nz + 1:, :nz) = -sqrt(m + 2.0_dp)*up
                call diagonals(now, m, curv)
                now = above - matmul(now, below)
            else
                now = above
            end if
        end do
        call fortnum_zgetrf(2*nz, 2*nz, now, 2*nz, pivot, info)
        if (info /= 0) error stop 'projection'
        below = 0
        do i = 1, 2*nz
            below(i, i) = s
        end do
        call fortnum_zgetrs('N', 2*nz, 2*nz, now, 2*nz, pivot, below, 2*nz, info)
        first = below(:nz, :nz)
    end subroutine projection

    !> i curv v^2 between the functions m and m + 2, and between m + 1 and m + 3.
    subroutine diagonals(a, m, curv)
        complex(dp), intent(inout) :: a(:, :)
        integer, intent(in) :: m
        real(dp), intent(in) :: curv(:)
        integer :: l
        do l = 1, size(curv)
            a(l, l) = (0, 1)*sqrt((m + 1.0_dp)*(m + 2))*curv(l)
            a(size(curv) + l, size(curv) + l) = (0, 1)*sqrt((m + 2.0_dp)*(m + 3))*curv(l)
        end do
    end subroutine diagonals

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
