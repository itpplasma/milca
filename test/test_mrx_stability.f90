program test_mrx_stability
    ! Second variation of the energy of relaxed regions (docs/equilibrium-mrxmhd.md, (8) and
    ! (9)). A torus of growing major radius with three regions against the screw pinch
    ! with the same regions, whose perturbed fields follow from an ordinary differential
    ! equation. Then the energy itself, at fixed fluxes, helicity and p V**index.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_mrx_beltrami, only: mrx_integrals
    use milca_mrx_equilibrium, only: mrx_equilibrium_t, mrx_eq_init, mrx_eq_solve, &
        mrx_eq_second_variation, mrx_eq_full_torus, MRX_EQ_OK
    implicit none
    save
    real(dp), parameter :: pi = acos(-1.0_dp), edge(3) = [0.45_dp, 0.75_dp, 1.0_dp], &
        mu(3) = [0.6_dp, 1.5_dp, 0.3_dp], index = 5/3.0_dp
    integer, parameter :: mpol = 8, mint = 5, steps = 400
    real(dp) :: field(2, 3), previous
    call cylinder_field(edge, field)
    previous = 0
    call pinch(10, 0.03_dp, 0.0_dp)
    call pinch(20, 0.0075_dp, 0.3_dp)
    call pinch(20, 0.0075_dp, 0.0_dp, swept=.true.)
    call energy()
    call parities()
contains
    !> Diagonal blocks of the torus for each harmonic against the pinch
    subroutine pinch(r0, tolerance, ratio, swept)
        integer, intent(in) :: r0
        real(dp), intent(in) :: tolerance, ratio
        logical, intent(in), optional :: swept
        type(mrx_equilibrium_t) :: eq
        real(dp), allocatable :: k(:, :), area(:, :)
        real(dp) :: exact(2, 2), got(2, 2), err, scale, skew
        integer :: m, n, c, i, j, nk, status
        call torus(real(r0, dp), r0, 1, [0.0_dp, 0.0_dp, 0.0_dp], eq)
        ! the swept area of an unknown replaces its displacement, the energy per area stays
        if (present(swept)) eq%swept = swept
        call mrx_eq_second_variation(eq, index, k, area, skew, status)
        if (status /= MRX_EQ_OK) error stop 'second variation'
        nk = size(eq%kmode)
        err = 0; scale = 0
        do c = 1, nk
            m = eq%map(1)%m(eq%kmode(c)); n = eq%map(1)%n(eq%kmode(c))
            if (m < 1 .or. m > 3 .or. n == 0) cycle
            call cylinder_matrix(m, -real(n, dp), exact)
            do j = 1, 2
                do i = 1, 2
                    got(i, j) = k(c + (i - 1)*nk, c + (j - 1)*nk) &
                        /sqrt(area(c + (i - 1)*nk, c + (i - 1)*nk)*area(c + (j - 1)*nk, c + (j - 1)*nk))
                end do
            end do
            print '(a,2i3,8f11.6)', 'm, n, torus, pinch', m, n, got, exact
            err = max(err, maxval(abs(got - exact))); scale = max(scale, maxval(abs(exact)))
        end do
        print '(a,i3,2es10.2)', 'R0, error, asymmetry', r0, err/scale, skew
        if (.not. skew < 1e-3_dp) error stop 'asymmetry'
        if (.not. err/scale < tolerance) error stop 'torus against pinch'
        if (ratio > 0 .and. .not. err/scale < ratio*previous) error stop 'convergence in 1/R0'
        previous = err/scale
    end subroutine

    !> Second difference of the energy along a displacement of both interfaces
    subroutine energy()
        real(dp), parameter :: h(2) = [2e-3_dp, 1e-3_dp], pressure(3) = [0.03_dp, 0.02_dp, 0.01_dp]
        type(mrx_equilibrium_t) :: eq
        real(dp), allocatable :: k(:, :), area(:, :), xi(:)
        real(dp) :: skew, want, got(2), helicity(3), volume(3), centre
        integer :: nk, status, i
        call torus(4.0_dp, 2, 3, pressure, eq)
        call mrx_eq_second_variation(eq, index, k, area, skew, status)
        if (status /= MRX_EQ_OK) error stop 'second variation'
        nk = size(eq%kmode)
        allocate (xi(2*nk))
        xi = [(sin(1.0_dp + 3*i)/(1 + eq%map(1)%m(eq%kmode(1 + mod(i - 1, nk)))**2), i=1, 2*nk)]
        ! below the toroidal resolution, as mint is below the poloidal one
        where ([(abs(eq%map(1)%n(eq%kmode(1 + mod(i - 1, nk)))) > 1, i=1, 2*nk)]) xi = 0
        want = dot_product(xi, matmul(k, xi))
        call whole(eq, k, area)
        call invariants(eq, helicity, volume)
        call displaced(eq, 0*xi, helicity, volume, pressure, centre)
        do i = 1, 2
            block
                real(dp) :: ahead, behind
                call displaced(eq, h(i)*xi, helicity, volume, pressure, ahead)
                call displaced(eq, -h(i)*xi, helicity, volume, pressure, behind)
                got(i) = (ahead - 2*centre + behind)/h(i)**2
            end block
        end do
        got(2) = got(2) + (got(2) - got(1))/3
        print '(a,2es16.8,es10.2)', 'second difference of the energy, matrix, asymmetry', got(2), want, skew
        if (.not. abs(got(2)/want - 1) < 1e-3_dp) error stop 'second difference of the energy'
    end subroutine

    !> The same torus as one period: k and area of the shared displacements are nfp times
    !> those of one period, and even and odd displacements do not couple.
    subroutine whole(eq, k, area)
        type(mrx_equilibrium_t), intent(in) :: eq
        real(dp), intent(in) :: k(:, :), area(:, :)
        type(mrx_equilibrium_t) :: full
        real(dp), allocatable :: kf(:, :), af(:, :)
        integer, allocatable :: at(:), low(:)
        real(dp) :: skew, err(3)
        integer :: status, a, b, i, nk, nf
        logical, allocatable :: odd(:)
        call mrx_eq_full_torus(eq, full, status)
        if (status /= MRX_EQ_OK) error stop 'whole torus'
        call mrx_eq_second_variation(full, index, kf, af, skew, status)
        if (status /= MRX_EQ_OK) error stop 'whole torus, second variation'
        nk = size(eq%kmode); nf = size(full%kmode)
        allocate (at(2*nk), odd(2*(2*nf - 1)))
        do i = 0, 1
            odd(i*(2*nf - 1) + 1:(i + 1)*(2*nf - 1)) = [(a > nf, a=1, 2*nf - 1)]
            do a = 1, nk
                do b = 1, nf
                    if (full%map(1)%m(full%kmode(b)) == eq%map(1)%m(eq%kmode(a)) .and. &
                        full%map(1)%n(full%kmode(b)) == eq%map(1)%nfp*eq%map(1)%n(eq%kmode(a))) &
                        at(a + i*nk) = b + i*(2*nf - 1)
                end do
            end do
        end do
        ! The whole torus resolves the field further in n, which changes the largest n.
        low = pack([(i, i=1, 2*nk)], [(abs(eq%map(1)%n(eq%kmode(1 + mod(i - 1, nk)))) <= 1, i=1, 2*nk)])
        at = at(low)
        err(1) = maxval(abs(kf(at, at)/eq%map(1)%nfp - k(low, low)))/maxval(abs(k(low, low)))
        err(2) = maxval(abs(af(at, at)/eq%map(1)%nfp - area(low, low)))/maxval(abs(area(low, low)))
        err(3) = maxval(abs(kf(pack([(i, i=1, size(odd))], odd), pack([(i, i=1, size(odd))], .not. odd)))) &
            /maxval(abs(kf))
        print '(a,3es10.2)', 'whole torus: matrix, area, coupling of the parities', err
        ! The angle grids differ, which moves the products by about 1e-6.
        if (maxval(err) > 1e-5_dp) error stop 'whole torus'
        call turned(full, kf, af)
    end subroutine

    !> The torus turned about its axis has no stellarator symmetry. The turn mixes the even
    !> and odd displacement of each (m, n), so their sum on the diagonal stays.
    subroutine turned(eq, k, area)
        type(mrx_equilibrium_t), intent(in) :: eq
        real(dp), intent(in) :: k(:, :), area(:, :)
        real(dp), parameter :: angle = 0.4_dp
        type(mrx_equilibrium_t) :: turn
        real(dp), allocatable :: x(:, :, :), kt(:, :), at(:, :), c(:), s(:)
        real(dp) :: skew, err(2)
        integer :: status, i, j, nk
        x = eq%x
        c = cos(angle*eq%map(1)%n); s = sin(angle*eq%map(1)%n)
        do i = 1, eq%nreg
            x(:, 1, i) = c*eq%x(:, 1, i); x(:, 3, i) = s*eq%x(:, 1, i)
            x(:, 2, i) = c*eq%x(:, 2, i); x(:, 4, i) = -s*eq%x(:, 2, i)
        end do
        call mrx_eq_init(turn, 1, mpol, eq%map(1)%ntor, 10, 4, x, eq%raxis, eq%zaxis, eq%mu, eq%pres, &
            eq%psi_t, eq%psi_p, status, mint=mint)
        if (status /= MRX_EQ_OK) error stop 'turned torus'
        turn%kmode = eq%kmode
        call mrx_eq_second_variation(turn, index, kt, at, skew, status)
        if (status /= MRX_EQ_OK) error stop 'turned torus, second variation'
        nk = size(eq%kmode); err = 0
        do i = 2, nk
            if (abs(eq%map(1)%n(eq%kmode(i))) > 2) cycle
            j = i + nk - 1
            err(1) = max(err(1), abs(kt(i, i) + kt(j, j) - k(i, i) - k(j, j))/(k(i, i) + k(j, j)))
            err(2) = max(err(2), abs(at(i, i) + at(j, j) - area(i, i) - area(j, j))/(area(i, i) + area(j, j)))
        end do
        print '(a,2es10.2)', 'turned torus: matrix, area', err
        if (err(1) > 1e-3_dp .or. err(2) > 1e-8_dp) error stop 'turned torus'
    end subroutine

    !> In an axisymmetric torus a turn by a quarter wavelength maps even to odd displacements
    subroutine parities()
        type(mrx_equilibrium_t) :: eq, full
        real(dp), allocatable :: k(:, :), area(:, :)
        integer, allocatable :: even(:), turn(:)
        real(dp) :: skew, err
        integer :: status, nk, i
        call torus(4.0_dp, 1, 1, [0.03_dp, 0.02_dp, 0.01_dp], eq)
        call mrx_eq_full_torus(eq, full, status)
        if (status /= MRX_EQ_OK) error stop 'parities, torus'
        call mrx_eq_second_variation(full, index, k, area, skew, status)
        if (status /= MRX_EQ_OK) error stop 'parities, second variation'
        nk = size(full%kmode)
        even = pack([(i, i=1, nk)], full%map(1)%n(full%kmode) /= 0)
        ! cos(m theta - n phi) turns into the sine for n > 0 and into its negative for n < 0
        turn = sign(1, full%map(1)%n(full%kmode(even)))
        turn = [turn, turn]
        even = [even, even + 2*nk - 1]
        associate (a => spread(turn, 2, size(turn))*spread(turn, 1, size(turn)))
            err = maxval(abs(k(even, even) - a*k(even + nk - 1, even + nk - 1)))/maxval(abs(k(even, even)))
        end associate
        print '(a,es10.2)', 'odd against even displacements', err
        if (.not. err < 1e-9_dp) error stop 'parities'
    end subroutine

    subroutine invariants(eq, helicity, volume)
        type(mrx_equilibrium_t), intent(in) :: eq
        real(dp), intent(out) :: helicity(3), volume(3)
        real(dp) :: e
        integer :: i
        do i = 1, 3
            call mrx_integrals(eq%reg(i), e, helicity(i))
            volume(i) = enclosed(eq, i)
            if (i > 1) volume(i) = volume(i) - enclosed(eq, i - 1)
        end do
    end subroutine

    !> Volume inside surface i per period, from the trapezoidal rule on the coefficients
    real(dp) function enclosed(eq, i) result(v)
        type(mrx_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: i
        integer, parameter :: nt = 32, np = 16
        real(dp) :: r, zt, arg
        integer :: a, b, l
        v = 0
        do b = 0, np - 1
            do a = 0, nt - 1
                r = 0; zt = 0
                do l = 1, eq%nmode
                    arg = 2*pi*(eq%map(1)%m(l)*real(a, dp)/nt - eq%map(1)%n(l)*real(b, dp)/np)
                    r = r + eq%x(l, 1, i)*cos(arg)
                    zt = zt + eq%map(1)%m(l)*eq%x(l, 2, i)*cos(arg)
                end do
                v = v + r**2*zt/2*4*pi**2/(eq%map(1)%nfp*nt*np)
            end do
        end do
    end function

    !> Energy with both interfaces displaced by xi, the helicity restored through mu
    subroutine displaced(eq, xi, helicity, volume, pressure, total)
        type(mrx_equilibrium_t), intent(in) :: eq
        real(dp), intent(in) :: xi(:), helicity(3), volume(3), pressure(3)
        real(dp), intent(out) :: total
        type(mrx_equilibrium_t) :: moved
        real(dp) :: x(eq%nmode, 2, 3), now(3), vol(3), last(3), mus(3), old(3), e, h
        integer :: status, i, pass
        x = eq%x
        call shift(eq, xi, x)
        mus = eq%mu; old = mus + 1e-4_dp; last = 0
        do pass = 1, 8
            call mrx_eq_init(moved, eq%map(1)%nfp, mpol, eq%map(1)%ntor, 10, 4, x, eq%raxis, eq%zaxis, &
                merge(old, mus, pass == 1), pressure, eq%psi_t, eq%psi_p, status)
            if (status /= MRX_EQ_OK) error stop 'displaced'
            call invariants(moved, now, vol)
            if (pass > 1) then
                if (maxval(abs(now/helicity - 1)) < 1e-13_dp) exit
                if (pass > 2) then
                    where (abs(now - last) > 0) mus = moved%mu - (now - helicity)*(moved%mu - old)/(now - last)
                else
                    mus = moved%mu - (now - helicity)*(moved%mu - old)/(now - last)
                end if
                old = moved%mu
            end if
            last = now
        end do
        total = 0
        do i = 1, 3
            call mrx_integrals(moved%reg(i), e, h)
            total = total + e/eq%map(1)%nfp + pressure(i)*(volume(i)/vol(i))**index*vol(i)/(index - 1)
        end do
    end subroutine

    !> x + xi (Z_theta, -R_theta), by a Fourier sum on a grid
    subroutine shift(eq, xi, x)
        type(mrx_equilibrium_t), intent(in) :: eq
        real(dp), intent(in) :: xi(:)
        real(dp), intent(inout) :: x(:, :, :)
        integer, parameter :: nt = 48, np = 16
        real(dp) :: rt, zt, d, arg(eq%nmode), w
        integer :: i, a, b, l, nk
        nk = size(eq%kmode)
        associate (m => eq%map(1)%m, n => eq%map(1)%n)
            do i = 1, 2
                do b = 0, np - 1
                    do a = 0, nt - 1
                        arg = 2*pi*(m*real(a, dp)/nt - n*real(b, dp)/np)
                        rt = -sum(m*eq%x(:, 1, i)*sin(arg)); zt = sum(m*eq%x(:, 2, i)*cos(arg))
                        d = sum(xi((i - 1)*nk + 1:i*nk)*cos(arg(eq%kmode)))
                        do l = 1, eq%nmode
                            w = 2.0_dp/(nt*np)
                            if (m(l) == 0 .and. n(l) == 0) w = w/2
                            x(l, 1, i) = x(l, 1, i) + w*d*zt*cos(arg(l))
                            x(l, 2, i) = x(l, 2, i) - w*d*rt*sin(arg(l))
                        end do
                    end do
                end do
            end do
        end associate
    end subroutine

    !> Circular torus with the fluxes and mu of the pinch, interfaces in force balance
    subroutine torus(r0, nfp, ntor, pressure, eq)
        real(dp), intent(in) :: r0, pressure(3)
        integer, intent(in) :: nfp, ntor
        type(mrx_equilibrium_t), intent(out) :: eq
        real(dp) :: x((mpol*(2*ntor + 1)) + ntor + 1, 2, 3), axis(0:ntor), psi_t(3), psi_p(3)
        integer :: l, status, iterations
        call fluxes(r0, psi_t, psi_p)
        axis = 0; axis(0) = r0
        ! (0, 0) to (0, ntor) come first, then m = 1 with n = -ntor to ntor
        l = 2*ntor + 2
        x = 0; x(1, 1, :) = r0; x(l, 1, :) = edge; x(l, 2, :) = edge
        if (ntor > 1) then
            ! a boundary that varies along the torus
            x(l + 1, :, 3) = [0.05_dp, -0.05_dp]
        end if
        call mrx_eq_init(eq, nfp, mpol, ntor, 10, 4, x, axis, 0*axis, -mu, pressure, psi_t, psi_p, status, mint=mint)
        if (status /= MRX_EQ_OK) error stop 'torus'
        if (eq%map(1)%m(l) /= 1 .or. eq%map(1)%n(l) /= 0) error stop 'order of the modes'
        call mrx_eq_solve(eq, 1e-11_dp, 20, iterations, status)
        print '(a,2i4,es10.2)', 'equilibrium status, iterations, force', status, iterations, eq%force
        if (status /= MRX_EQ_OK) error stop 'equilibrium'
    end subroutine

    !> B_theta and B_z of the pinch at the edges of its regions, curl B = mu B, B_z = 1 on the axis
    subroutine cylinder_field(at, b)
        real(dp), intent(in) :: at(:)
        real(dp), intent(out) :: b(:, :)
        real(dp) :: y(2), r, h
        integer :: i, s
        y = [0.0_dp, 1.0_dp]; r = 0
        do i = 1, size(at)
            h = (at(i) - r)/steps
            do s = 1, steps
                call advance(y, r, h, i)
                r = r + h
            end do
            r = at(i); b(:, i) = y
        end do
    end subroutine

    subroutine fluxes(r0, psi_t, psi_p)
        real(dp), intent(in) :: r0
        real(dp), intent(out) :: psi_t(3), psi_p(3)
        real(dp) :: y(2), r, h, w
        integer :: i, s
        y = [0.0_dp, 1.0_dp]; r = 0; psi_t = 0; psi_p = 0
        do i = 1, 3
            h = (edge(i) - r)/steps
            do s = 0, steps
                w = h/3*merge(1, merge(4, 2, mod(s, 2) == 1), s == 0 .or. s == steps)
                psi_t(i) = psi_t(i) + w*2*pi*r*y(2)
                psi_p(i) = psi_p(i) + w*2*pi*r0*y(1)
                if (s < steps) call advance(y, r, h, i)
                if (s < steps) r = r + h
            end do
            r = edge(i)
        end do
    end subroutine

    subroutine advance(y, r, h, i)
        real(dp), intent(inout) :: y(2)
        real(dp), intent(in) :: r, h
        integer, intent(in) :: i
        real(dp) :: a(2), b(2), c(2), d(2)
        a = mean(y, r, i); b = mean(y + h/2*a, r + h/2, i)
        c = mean(y + h/2*b, r + h/2, i); d = mean(y + h*c, r + h, i)
        y = y + h/6*(a + 2*b + 2*c + d)
    end subroutine

    pure function mean(v, x, i) result(f)
        ! r B_theta' + B_theta = r mu B_z, B_z' = -mu B_theta
        real(dp), intent(in) :: v(2), x
        integer, intent(in) :: i
        real(dp) :: f(2)
        f = [mu(i)*v(2)/2, -mu(i)*v(1)]
        if (x > 0) f(1) = mu(i)*v(2) - v(1)/x
    end function

    !> Change of the force on interface i for a normal displacement cos(m theta + k z) of
    !> interface j. b_r = -u sin, b_theta and b_z ~ cos with curl b = mu b, u = (k B_z +
    !> m B_theta/r) xi on a displaced interface and 0 on the other.
    subroutine cylinder_matrix(m, k, d)
        integer, intent(in) :: m
        real(dp), intent(in) :: k
        real(dp), intent(out) :: d(2, 2)
        real(dp) :: tension(2), right(2, 2)
        integer :: i, j
        do i = 1, 2
            tension(i) = k*field(2, i) + m*field(1, i)/edge(i)
        end do
        d = 0
        ! B.b/u at the end of a region for u given at that end or the other
        call shell(m, k, 2, right)
        d(1, 1) = right(1, 1) - core(m, k)
        d(1, 2) = right(1, 2)
        d(2, 1) = -right(2, 1)
        d(2, 2) = -right(2, 2)
        call shell(m, k, 3, right)
        d(2, 2) = d(2, 2) + right(1, 1)
        do j = 1, 2
            do i = 1, 2
                d(i, j) = d(i, j)*tension(j)*sqrt(edge(i)/edge(j))
            end do
        end do
    end subroutine

    real(dp) function core(m, k) result(p)
        integer, intent(in) :: m
        real(dp), intent(in) :: k
        real(dp), parameter :: r0 = 1e-3_dp
        real(dp) :: y(2)
        ! Regular solution near the axis: r u = -m/(k - mu) r**m, b_z = r**m
        y = [-m/(k - mu(1)), 1.0_dp]*r0**m
        call march(m, k, 1, r0, edge(1), y)
        p = pressure_of(m, k, 1, 1, edge(1), y)/(y(1)/edge(1))
    end function

    !> p(a, b): B.b at end a for u = 1 at end b and 0 at the other
    subroutine shell(m, k, i, p)
        integer, intent(in) :: m, i
        real(dp), intent(in) :: k
        real(dp), intent(out) :: p(2, 2)
        real(dp) :: y(2, 2), z(2, 2), r1, r2, c(2)
        integer :: b
        r1 = edge(i - 1); r2 = edge(i)
        y = reshape([1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [2, 2]); z = y
        call march(m, k, i, r1, r2, z(:, 1)); call march(m, k, i, r1, r2, z(:, 2))
        do b = 1, 2
            if (b == 1) then
                c(1) = r1; c(2) = -z(1, 1)*c(1)/z(1, 2)
            else
                c(1) = 0; c(2) = r2/z(1, 2)
            end if
            p(1, b) = pressure_of(m, k, i, i - 1, r1, matmul(y, c))
            p(2, b) = pressure_of(m, k, i, i, r2, matmul(z, c))
        end do
    end subroutine

    real(dp) function pressure_of(m, k, i, at, r, y) result(p)
        ! B.b at interface at, from r u and b_z in region i
        integer, intent(in) :: m, i, at
        real(dp), intent(in) :: k, r, y(2)
        p = field(1, at)*(m*y(2)/r - mu(i)*y(1)/r)/k + field(2, at)*y(2)
    end function

    subroutine march(m, k, i, r1, r2, y)
        integer, intent(in) :: m, i
        real(dp), intent(in) :: k, r1, r2
        real(dp), intent(inout) :: y(2)
        real(dp) :: h, r, a(2), b(2), c(2), d(2)
        integer :: s
        h = (r2 - r1)/(20*steps); r = r1
        do s = 1, 20*steps
            a = wave(y, r, i, m, k); b = wave(y + h/2*a, r + h/2, i, m, k)
            c = wave(y + h/2*b, r + h/2, i, m, k); d = wave(y + h*c, r + h, i, m, k)
            y = y + h/6*(a + 2*b + 2*c + d); r = r + h
        end do
    end subroutine

    pure function wave(v, x, i, m, k) result(f)
        ! (r u)' = -m b_theta - k r b_z, b_z' = -k u - mu b_theta
        real(dp), intent(in) :: v(2), x, k
        integer, intent(in) :: i, m
        real(dp) :: f(2), t
        t = (m*v(2)/x - mu(i)*v(1)/x)/k
        f = [-m*t - k*x*v(2), -k*v(1)/x - mu(i)*t]
    end function
end program test_mrx_stability
