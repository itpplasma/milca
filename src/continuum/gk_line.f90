module milca_gk_line
    !! Linear electrostatic gyrokinetics on a field line as an integral equation for phi
    !! (docs/gyrokinetics.md, "Integral equation on the line"). Units a, v_ref = sqrt(T_ref/m_ref)
    !! and rho_ref at the reference field. phi = e phi/T_ref ~ exp(-i omega t). Species s has the
    !! charge Z, n = n_s/n_e, T = T_s/T_ref, m = m_s/m_ref and at energy E, over T_s, and pitch
    !! lambda = v_perp^2/(v^2 B) the nonadiabatic response H,
    !!   v_par dH/dl + i (omega_d - omega) H = -i (omega Z/T + omega_T) J0 phi + C <H>,     (1)
    !!   omega_d = k_y (T/Z) E [2 c xi^2 + g (1 - xi^2)],  xi^2 = 1 - lambda B,
    !!   omega_T = -k_y (f + t (E - 3/2)),  f = -a d ln n/dx,  t = -a d ln T/dx,
    !!   sum_s Z n (Z/T phi - int J0 H F_M d^3v) = 0.                                       (2)
    !! (1) is integrated along the orbit, exactly for J0 phi and omega_d linear in time over a
    !! step, and closed at the turning points of a well. (2) is then M(omega) phi = 0.
    !! A pitch cell lambda_- .. lambda_+ holds the share xi_- - xi_+ of the Maxwellian and moves
    !! at xi = (lambda_+ - lambda_-) B/(2 share), which conserves particles. Collisions scatter
    !! the orbit average <H> of trapped particles in lambda, H = 0 at the trapping boundary.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_lapack_lu, only: fortnum_zgetrf, fortnum_zgetrs
    use fortnum_lapack_ggev, only: fortnum_zggev
    use fortnum_quadrature, only: gauss_gen_laguerre
    implicit none
    private
    public :: gk_line_t, gk_species_t, gk_line_setup, gk_line_matrix, gk_line_root, gk_line_modes, &
        gk_line_flux

    type :: gk_species_t
        real(dp) :: charge = 1, density = 1, temperature = 1, mass = 1
        real(dp) :: fprim = 0, tprim = 0 !! f and t of omega_T
        real(dp) :: nu = 0, zeff = 1 !! collisions at thermal speed, charge of the scattering ions
        logical :: boltzmann = .false. !! H = 0
    end type gk_species_t

    type :: gk_line_t
        real(dp) :: dl = 0 !! uniform step along the line
        !> B over the reference, |grad y|^2/B^2, drifts c and g per k_y
        real(dp), allocatable :: bmag(:), wave2(:), curvature(:), gradb(:)
        integer :: nz = 0, cells = 0, trapped = 0 !! trapped cells come first
        integer, allocatable :: first(:), last(:)
        real(dp), allocatable :: share(:, :), speed(:, :), xi2(:, :), mass(:) !! (z, cell)
        real(dp), allocatable :: pitch(:, :) !! d_xi (1 - xi^2) d_xi/2 between orbit averages
        real(dp), allocatable :: energy(:), weight(:)
    end type gk_line_t
contains
    subroutine gk_line_setup(t, trapped, passing, energies)
        !! Orbits for the fields of t: numbers of trapped and passing pitch cells and of energies
        type(gk_line_t), intent(inout) :: t
        integer, intent(in) :: trapped, passing, energies
        real(dp) :: bmax, lo, hi, step
        real(dp), allocatable :: share(:, :), speed(:, :), xi2(:, :), mass(:), conduct(:)
        integer, allocatable :: first(:), last(:), below(:)
        integer :: before(size(t%bmag)), well(size(t%bmag)), z, j, k, most, cells
        t%nz = size(t%bmag)
        bmax = maxval(t%bmag)
        most = t%nz*trapped + passing
        allocate (first(most), last(most), below(most), mass(most), conduct(most))
        allocate (share(t%nz, most), speed(t%nz, most), xi2(t%nz, most), source=0.0_dp)
        cells = 0
        before = 0
        do j = 1, trapped
            step = (1/minval(t%bmag) - 1/bmax)/trapped
            lo = 1/bmax + (j - 1)*step
            hi = lo + step
            well = 0
            z = 1
            do while (z <= t%nz)
                if (lo*t%bmag(z) < 1) then
                    call add_cell(z)
                    well(first(cells):last(cells)) = cells
                    ! Diffusion through lambda_-, the edge of this cell and part of the well below
                    associate (b => t%bmag(first(cells):last(cells)))
                        conduct(cells) = lo*sum(sqrt(max(0.0_dp, 1 - lo*b))/b) &
                            /(step*merge(1.0_dp, 0.5_dp, j > 1))
                    end associate
                    below(cells) = maxval(before(first(cells):last(cells)))
                    z = last(cells)
                end if
                z = z + 1
            end do
            before = well
        end do
        t%trapped = cells
        do j = 1, passing
            ! Equal steps of xi at the largest field
            lo = (1 - (real(j, dp)/passing)**2)/bmax
            hi = (1 - (real(j - 1, dp)/passing)**2)/bmax
            call add_cell(1)
        end do
        t%cells = cells
        t%first = first(:cells); t%last = last(:cells); t%mass = mass(:cells)
        t%share = share(:, :cells); t%speed = speed(:, :cells); t%xi2 = xi2(:, :cells)
        if (allocated(t%pitch)) deallocate (t%pitch, t%energy, t%weight)
        allocate (t%pitch(t%trapped, t%trapped), source=0.0_dp)
        do k = 1, t%trapped
            t%pitch(k, k) = t%pitch(k, k) - conduct(k)/mass(k)
            j = below(k)
            if (j == 0) cycle
            t%pitch(k, j) = conduct(k)/mass(k)
            t%pitch(j, k) = conduct(k)/mass(j)
            t%pitch(j, j) = t%pitch(j, j) - conduct(k)/mass(j)
        end do
        allocate (t%energy(energies), t%weight(energies))
        call gauss_gen_laguerre(energies, 0.5_dp, t%energy, t%weight)
        t%weight = t%weight/sum(t%weight)
    contains
        subroutine add_cell(start)
            integer, intent(in) :: start
            real(dp) :: a, b
            integer :: i
            cells = cells + 1
            first(cells) = start
            do i = start, t%nz
                a = sqrt(max(0.0_dp, 1 - lo*t%bmag(i)))
                b = sqrt(max(0.0_dp, 1 - hi*t%bmag(i)))
                if (a <= 0) exit
                last(cells) = i
                share(i, cells) = a - b
                speed(i, cells) = (hi - lo)*t%bmag(i)/(2*(a - b))
                xi2(i, cells) = (a**2 + a*b + b**2)/3
            end do
            mass(cells) = sum(share(:, cells)/t%bmag)
        end subroutine add_cell
    end subroutine gk_line_setup

    elemental subroutine leg(a, decay, start, finish, d_decay, d_start, d_finish)
        !! exp(-a) and int_0^1 exp(-a (1 - s)) {1 - s, s} ds with their derivatives in a
        complex(dp), intent(in) :: a
        complex(dp), intent(out) :: decay, start, finish, d_decay, d_start, d_finish
        complex(dp) :: whole, d_whole, term
        integer :: n
        decay = exp(-a)
        d_decay = -decay
        if (abs(a) < 0.5_dp) then
            ! finish = sum (-a)^n/(n + 2)!, whole = sum (-a)^n/(n + 1)!
            finish = 0; whole = 0; d_finish = 0; d_whole = 0
            term = 1
            do n = 0, 12
                whole = whole + term/(n + 1)
                finish = finish + term/((n + 1)*(n + 2))
                d_whole = d_whole - term/(n + 2)
                d_finish = d_finish - term/((n + 2)*(n + 3))
                term = -term*a/(n + 1)
            end do
        else
            whole = (1 - decay)/a
            finish = (1 - whole)/a
            d_whole = (decay - whole)/a
            d_finish = -(d_whole + finish)/a
        end if
        start = whole - finish
        d_start = d_whole - d_finish
    end subroutine leg

    subroutine orbit(t, s, k, e, ky, omega, h, dh, unit, dunit, gyro, phi)
        !! H of (1) on cell k at energy e without collisions, and its derivative in omega. The
        !! columns are the points of the cell where phi = 1, or the terms omega Z/T, f and t of the
        !! source for a given phi. unit: response to a source 1.
        type(gk_line_t), intent(in) :: t
        type(gk_species_t), intent(in) :: s
        integer, intent(in) :: k, e
        real(dp), intent(in) :: ky
        complex(dp), intent(in) :: omega
        complex(dp), intent(out) :: h(:, :, :), dh(:, :, :) !! (column, point, direction)
        complex(dp), intent(out) :: unit(:, :), dunit(:, :) !! (point, direction)
        real(dp), intent(out) :: gyro(:) !! J0
        complex(dp), intent(in), optional :: phi(:)
        complex(dp), dimension(size(gyro) + 1) :: a, decay, start, finish, d_decay, d_start, d_finish
        complex(dp) :: source(3), dsource(3), run(size(h, 1) + 1), drun(size(h, 1) + 1)
        complex(dp) :: total, dtotal, close
        real(dp) :: time(size(gyro) + 1), drift(size(gyro)), u
        integer :: n, m, i, from, to, z, side, lap, laps
        n = size(gyro)
        m = size(h, 1)
        u = sqrt(2*t%energy(e)*s%temperature/s%mass)
        associate (z0 => t%first(k) - 1, v => t%speed(:, k))
            do i = 1, n
                z = z0 + i
                drift(i) = ky*s%temperature/s%charge*t%energy(e) &
                    *((2*t%curvature(z) - t%gradb(z))*t%xi2(z, k) + t%gradb(z))
                gyro(i) = bessel_j0(ky/abs(s%charge)*sqrt(2*t%energy(e)*(1 - t%xi2(z, k)) &
                    *t%wave2(z)*s%temperature*s%mass))
            end do
            ! Steps 2 .. n join neighbours, 1 and n + 1 turn around beyond the ends
            time(1) = t%dl/(u*v(z0 + 1))
            time(n + 1) = t%dl/(u*v(z0 + n))
            a(1) = (0, 1)*(drift(1) - omega)*time(1)
            a(n + 1) = (0, 1)*(drift(n) - omega)*time(n + 1)
            do i = 2, n
                time(i) = t%dl/(2*u)*(1/v(z0 + i - 1) + 1/v(z0 + i))
                a(i) = (0, 1)*((drift(i - 1) + drift(i))/2 - omega)*time(i)
            end do
        end associate
        call leg(a, decay, start, finish, d_decay, d_start, d_finish)
        source = -(0, 1)*[omega*s%charge/s%temperature, cmplx(-ky, 0, dp), &
            cmplx(-ky*(t%energy(e) - 1.5_dp), 0, dp)]
        dsource = [-(0, 1)*cmplx(s%charge/s%temperature, 0, dp), (0.0_dp, 0.0_dp), (0.0_dp, 0.0_dp)]
        if (.not. present(phi)) source(1) = source(1) + s%fprim*source(2) + s%tprim*source(3)
        ! Passing particles enter with H = 0. Trapped ones close after a first round
        run = 0; drun = 0
        total = 1; dtotal = 0
        laps = merge(2, 1, k <= t%trapped)
        do lap = 1, laps
            do side = 1, 2
                do i = 1, n
                    to = merge(i, n + 1 - i, side == 1)
                    z = merge(to, to + 1, side == 1)
                    from = to
                    if (i > 1) from = merge(to - 1, to + 1, side == 1)
                    if (k > t%trapped .and. i == 1) then
                        run = 0; drun = 0
                    else
                        drun = decay(z)*drun - (0, 1)*time(z)*d_decay(z)*run
                        run = decay(z)*run
                        run(m + 1) = run(m + 1) + time(z)*(start(z) + finish(z))
                        drun(m + 1) = drun(m + 1) - (0, 1)*time(z)**2*(d_start(z) + d_finish(z))
                        call add(from, time(z)*start(z), -(0, 1)*time(z)**2*d_start(z))
                        call add(to, time(z)*finish(z), -(0, 1)*time(z)**2*d_finish(z))
                        if (lap == 1) then
                            dtotal = decay(z)*dtotal - (0, 1)*time(z)*d_decay(z)*total
                            total = decay(z)*total
                        end if
                    end if
                    if (lap < laps) cycle
                    h(:, to, side) = run(:m); dh(:, to, side) = drun(:m)
                    unit(to, side) = run(m + 1); dunit(to, side) = drun(m + 1)
                end do
            end do
            if (lap == laps) exit
            close = 1/(1 - total)
            drun = close*(drun + dtotal*close*run)
            run = close*run
        end do
    contains
        subroutine add(i, x, dx)
            integer, intent(in) :: i
            complex(dp), intent(in) :: x, dx
            complex(dp) :: field
            field = gyro(i)
            if (present(phi)) then
                field = field*phi(t%first(k) - 1 + i)
                run(:3) = run(:3) + x*field*source
                drun(:3) = drun(:3) + field*(dx*source + x*dsource)
            else
                run(i) = run(i) + x*field*source(1)
                drun(i) = drun(i) + field*(dx*source(1) + x*dsource(1))
            end if
        end subroutine add
    end subroutine orbit

    subroutine response(t, s, ky, omega, density, slope, heat, phi)
        !! int J0 H F_M d^3v at every point (second index), its derivative in omega and
        !! int E J0 H F_M d^3v, with the columns of orbit as first index
        type(gk_line_t), intent(in) :: t
        type(gk_species_t), intent(in) :: s
        real(dp), intent(in) :: ky
        complex(dp), intent(in) :: omega
        complex(dp), intent(out) :: density(:, :), slope(:, :), heat(:, :)
        complex(dp), intent(in), optional :: phi(:)
        complex(dp), allocatable :: h(:, :, :), dh(:, :, :), closure(:, :), dclosure(:, :)
        complex(dp), allocatable :: mean(:, :), dmean(:, :), back(:, :), dback(:, :)
        complex(dp), allocatable :: unit(:, :), dunit(:, :), x(:), dx(:)
        real(dp) :: gyro(t%nz), w, v, rate, per_orbit
        integer, allocatable :: pivot(:)
        integer :: e, k, i, n, m, nt, z, at, to, info
        density = 0; slope = 0; heat = 0
        m = size(density, 1)
        nt = merge(t%trapped, 0, s%nu > 0)
        allocate (closure(nt, nt), dclosure(nt, nt), pivot(nt), mean(nt, m), dmean(nt, m), &
            back(t%nz, nt), dback(t%nz, nt))
        do e = 1, size(t%energy)
            v = sqrt(t%energy(e))
            rate = s%nu/v**3*(s%zeff + (1 - 1/(2*v**2))*erf(v) + exp(-v**2)/(v*sqrt(acos(-1.0_dp))))
            mean = 0; dmean = 0; back = 0; dback = 0
            do k = 1, t%cells
                n = t%last(k) - t%first(k) + 1
                at = merge(1, t%first(k), present(phi)) - 1
                to = merge(3, n, present(phi))
                allocate (h(to, n, 2), dh(to, n, 2), unit(n, 2), dunit(n, 2))
                call orbit(t, s, k, e, ky, omega, h, dh, unit, dunit, gyro(:n), phi)
                do i = 1, n
                    z = t%first(k) + i - 1
                    x = (h(:, i, 1) + h(:, i, 2))/2
                    dx = (dh(:, i, 1) + dh(:, i, 2))/2
                    w = t%weight(e)*t%share(z, k)*gyro(i)
                    density(at + 1:at + to, z) = density(at + 1:at + to, z) + w*x
                    slope(at + 1:at + to, z) = slope(at + 1:at + to, z) + w*dx
                    heat(at + 1:at + to, z) = heat(at + 1:at + to, z) + w*t%energy(e)*x
                    if (k > nt) cycle
                    per_orbit = t%share(z, k)/t%bmag(z)/t%mass(k)
                    mean(k, at + 1:at + to) = mean(k, at + 1:at + to) + per_orbit*x
                    dmean(k, at + 1:at + to) = dmean(k, at + 1:at + to) + per_orbit*dx
                    back(z, k) = w*sum(unit(i, :))/2
                    dback(z, k) = w*sum(dunit(i, :))/2
                end do
                if (k <= nt) then
                    associate (per => t%share(t%first(k):t%last(k), k) &
                        /t%bmag(t%first(k):t%last(k))/t%mass(k)/2)
                        ! 1 - <unit> C and the derivative of <unit> C
                        closure(k, :) = -rate*sum(per*sum(unit, 2))*t%pitch(k, :)
                        closure(k, k) = closure(k, k) + 1
                        dclosure(k, :) = rate*sum(per*sum(dunit, 2))*t%pitch(k, :)
                    end associate
                end if
                deallocate (h, dh, unit, dunit)
            end do
            if (nt == 0) cycle
            call fortnum_zgetrf(nt, nt, closure, nt, pivot, info)
            call fortnum_zgetrs('N', nt, m, closure, nt, pivot, mean, nt, info)
            dmean = dmean + matmul(dclosure, mean)
            call fortnum_zgetrs('N', nt, m, closure, nt, pivot, dmean, nt, info)
            mean = rate*matmul(t%pitch, mean)
            dmean = rate*matmul(t%pitch, dmean)
            density = density + transpose(matmul(back, mean))
            slope = slope + transpose(matmul(dback, mean) + matmul(back, dmean))
            heat = heat + t%energy(e)*transpose(matmul(back, mean))
        end do
    end subroutine response

    subroutine gk_line_matrix(t, species, ky, omega, matrix, slope)
        !! M(omega) of (2) and its derivative
        type(gk_line_t), intent(in) :: t
        type(gk_species_t), intent(in) :: species(:)
        real(dp), intent(in) :: ky
        complex(dp), intent(in) :: omega
        complex(dp), intent(out) :: matrix(:, :), slope(:, :)
        complex(dp), allocatable :: density(:, :), change(:, :), heat(:, :)
        integer :: j, z
        allocate (density(t%nz, t%nz), change(t%nz, t%nz), heat(t%nz, t%nz))
        matrix = 0; slope = 0
        do j = 1, size(species)
            associate (s => species(j))
                do z = 1, t%nz
                    matrix(z, z) = matrix(z, z) + s%charge**2*s%density/s%temperature
                end do
                if (s%boltzmann .or. s%density <= 0) cycle
                call response(t, s, ky, omega, density, change, heat)
                matrix = matrix - s%charge*s%density*transpose(density)
                slope = slope - s%charge*s%density*transpose(change)
            end associate
        end do
    end subroutine gk_line_matrix

    subroutine gk_line_root(t, species, ky, tolerance, omega, phi, status, steps)
        !! Root of M(omega) phi = 0 near omega by two-sided inverse iteration, third order at the
        !! end, from phi (0: a smooth start). |phi| = 1 at its maximum, status 0 on success
        type(gk_line_t), intent(in) :: t
        type(gk_species_t), intent(in) :: species(:)
        real(dp), intent(in) :: ky, tolerance
        complex(dp), intent(inout) :: omega, phi(:)
        integer, intent(out) :: status
        integer, intent(out), optional :: steps
        integer, parameter :: most = 25
        complex(dp), allocatable :: m(:, :), dm(:, :)
        complex(dp) :: left(t%nz), known(t%nz), top, change
        integer :: pivot(t%nz), it, info
        allocate (m(t%nz, t%nz), dm(t%nz, t%nz))
        if (all(phi == 0)) phi = [(exp(-(2.0_dp*(2*it - t%nz)/t%nz)**2), it=1, t%nz)]
        left = phi
        status = 1
        do it = 1, most
            if (present(steps)) steps = it
            call gk_line_matrix(t, species, ky, omega, m, dm)
            call fortnum_zgetrf(t%nz, t%nz, m, t%nz, pivot, info)
            if (info /= 0) return
            known = matmul(dm, phi)
            phi = known
            call fortnum_zgetrs('N', t%nz, 1, m, t%nz, pivot, phi, t%nz, info)
            left = matmul(left, dm)
            call fortnum_zgetrs('T', t%nz, 1, m, t%nz, pivot, left, t%nz, info)
            left = left/maxval(abs(left))
            top = phi(maxloc(abs(phi), 1))
            phi = phi/top
            ! left M phi/(left dM phi), M phi = known/top
            change = sum(left*known)/top/sum(left*matmul(dm, phi))
            omega = omega - change
            if (.not. abs(omega) < 1e3_dp) return
            if (abs(change) < tolerance*abs(omega)) then
                status = 0
                return
            end if
        end do
    end subroutine gk_line_root

    subroutine gk_line_modes(t, species, ky, centre, axes, nodes, tolerance, omega, phi, count, status)
        !! Roots inside the ellipse with the given centre and semi-axes, by growth rate. The contour
        !! integrals of M^(-1) V and omega M^(-1) V for size(omega) fixed columns V give start
        !! values (Beyn), which gk_line_root refines. More columns than roots are needed, since
        !! resonances outside but near the contour take part. status 0 on success
        type(gk_line_t), intent(in) :: t
        type(gk_species_t), intent(in) :: species(:)
        real(dp), intent(in) :: ky, axes(2), tolerance
        complex(dp), intent(in) :: centre
        integer, intent(in) :: nodes
        complex(dp), intent(out) :: omega(:), phi(:, :)
        integer, intent(out) :: count, status
        real(dp), parameter :: pi = acos(-1.0_dp)
        complex(dp), allocatable :: m(:, :), dm(:, :), x(:, :), v(:, :), zero(:, :), one(:, :), a(:, :)
        complex(dp), allocatable :: b(:, :), alpha(:), beta(:), vr(:, :), work(:), try(:)
        complex(dp) :: w, dw, none(1, 1)
        integer, allocatable :: pivot(:)
        integer :: j, k, i, info, failed, st
        k = min(size(omega), t%nz)
        allocate (v(t%nz, k), zero(t%nz, k), one(t%nz, k))
        ! Columns without symmetry along the line
        v = reshape([(cos(2.0_dp*j**2/7 + j), j=1, t%nz*k)], [t%nz, k])
        zero = 0; one = 0; failed = 0
        !$omp parallel do schedule(dynamic) default(none) reduction(+:zero, one, failed) &
        !$omp shared(t, species, ky, centre, axes, nodes, v, k) &
        !$omp private(w, dw, m, dm, x, pivot, info)
        do j = 1, nodes
            allocate (m(t%nz, t%nz), dm(t%nz, t%nz), pivot(t%nz))
            w = centre + cmplx(axes(1)*cos(2*pi*(j - 0.5_dp)/nodes), &
                axes(2)*sin(2*pi*(j - 0.5_dp)/nodes), dp)
            dw = cmplx(-axes(1)*sin(2*pi*(j - 0.5_dp)/nodes), &
                axes(2)*cos(2*pi*(j - 0.5_dp)/nodes), dp)/nodes/(0, 1)
            call gk_line_matrix(t, species, ky, w, m, dm)
            x = v
            call fortnum_zgetrf(t%nz, t%nz, m, t%nz, pivot, info)
            if (info /= 0) failed = failed + 1
            call fortnum_zgetrs('N', t%nz, k, m, t%nz, pivot, x, t%nz, info)
            zero = zero + dw*x
            one = one + dw*w*x
            deallocate (m, dm, x, pivot)
        end do
        !$omp end parallel do
        omega = 0; phi = 0; count = 0
        status = merge(0, 1, failed == 0)
        if (failed > 0) return
        a = matmul(transpose(v), one)
        b = matmul(transpose(v), zero)
        allocate (alpha(k), beta(k), vr(k, k), work(max(64, 8*k)), try(t%nz))
        block
            real(dp) :: rwork(8*k)
            call fortnum_zggev('N', 'V', k, a, k, b, k, alpha, beta, none, 1, vr, k, work, &
                size(work), rwork, info)
        end block
        do j = 1, k
            if (abs(beta(j)) <= tiny(1.0_dp)) cycle
            w = alpha(j)/beta(j)
            if (outside(1.2_dp)) cycle
            try = matmul(zero, vr(:, j))
            call gk_line_root(t, species, ky, tolerance, w, try, st)
            if (st /= 0) cycle
            if (outside(1.0_dp)) cycle
            if (any(abs(omega(:count) - w) < 10*tolerance*abs(w))) cycle
            i = count
            do while (i > 0)
                if (aimag(omega(i)) >= aimag(w)) exit
                omega(i + 1) = omega(i); phi(:, i + 1) = phi(:, i)
                i = i - 1
            end do
            omega(i + 1) = w; phi(:, i + 1) = try
            count = count + 1
        end do
    contains
        logical function outside(scale)
            real(dp), intent(in) :: scale
            outside = norm2([real(w - centre)/axes(1), aimag(w - centre)/axes(2)]) > scale
        end function outside
    end subroutine gk_line_modes

    subroutine gk_line_flux(t, s, ky, omega, phi, flux)
        !! Flux of particles and of energy, over T_s, of species s per k_y <|phi|^2> and per own
        !! density. The flux is flux(:, 1) + f flux(:, 2) + t flux(:, 3)
        type(gk_line_t), intent(in) :: t
        type(gk_species_t), intent(in) :: s
        real(dp), intent(in) :: ky
        complex(dp), intent(in) :: omega, phi(:)
        real(dp), intent(out) :: flux(2, 3)
        complex(dp) :: density(3, t%nz), slope(3, t%nz), heat(3, t%nz)
        integer :: j
        call response(t, s, ky, omega, density, slope, heat, phi)
        do j = 1, 3
            flux(1, j) = sum(aimag(conjg(phi)*density(j, :))/t%bmag)/sum(abs(phi)**2/t%bmag)
            flux(2, j) = sum(aimag(conjg(phi)*heat(j, :))/t%bmag)/sum(abs(phi)**2/t%bmag)
        end do
    end subroutine gk_line_flux
end module milca_gk_line
