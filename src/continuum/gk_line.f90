module milca_gk_line
    !! Linear gyrokinetics on a field line as an integral equation for phi and A
    !! (docs/gyrokinetics.md, "Integral equation on the line"). Units a, v_ref = sqrt(T_ref/m_ref)
    !! and rho_ref at the reference field. phi = e phi/T_ref ~ exp(-i omega t) and
    !! A = e v_ref A_par/T_ref. Species s has the charge Z, n = n_s/n_e, T = T_s/T_ref, m = m_s/m_ref and at energy E, over
    !! T_s, and pitch lambda = v_perp^2/(v^2 B) the nonadiabatic response H,
    !!   v_par dH/dl + i (omega_d - omega) H
    !!       = -i (omega Z/T + omega_T) J0 (phi - v_par A) + C <H>,                          (1)
    !!   omega_d = k_y (T/Z) E [2 c xi^2 + g (1 - xi^2)],  xi^2 = 1 - lambda B,
    !!   omega_T = -k_y (f + t (E - 3/2) + m v_par g_p/(T B)),
    !!   f = -a d ln n/dx,  t = -a d ln T/dx,  g_p/B = -a dV_par/dx/v_ref,
    !!   sum_s Z n (Z/T phi - int J0 H F_M d^3v) = 0,
    !!   (2/beta) k_perp^2 A - sum_s Z n int v_par J0 H F_M d^3v = 0,                       (2)
    !! beta = 2 mu_0 n_e T_ref/B_ref^2. Without beta A = 0. With compression S = dB_par/B joins phi and A:
    !!   Z J0 (phi - v_par A) + T E (1 - xi^2) L S,  L = 2 J1(x)/x,  J0 = J0(x), in place of Z J0 (phi - v_par A),
    !!   -(2/beta) B^2 S - sum_s n T int E (1 - xi^2) L H F_M d^3v = 0,                      (4)
    !! balance of the perpendicular pressure. Without it the grad-B drift has to be replaced by the
    !! curvature drift, which contains the pressure.
    !! (1) is integrated along the orbit, exactly for J0 phi and omega_d linear in time over a
    !! step, and closed at the turning points of a well. (2) and (4) are then M(omega) (phi, A, S) = 0.
    !! A pitch cell lambda_- .. lambda_+ holds the share xi_- - xi_+ of the Maxwellian and moves
    !! at xi = (lambda_+ - lambda_-) B/(2 share), which conserves particles. Collisions scatter
    !! averages <H> in lambda over one part of the line, for passing particles over one direction and
    !! for trapped ones over both. Without passing cells H = 0 at the trapping boundary.
    !! F_M may be replaced by the slowing-down distribution of fast ions born at E_b,
    !!   F ~ 1/(v^3 + v_c^3) below E_b,  c_s = 3/ln(1 + v_b^3/v_c^3),                            (3)
    !! with -d ln F/dE in place of 1 at omega Z/T, and at E_b the jump of F as a shell of its own.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_lapack_lu, only: fortnum_zgetrf, fortnum_zgetrs
    use fortnum_lapack_ggev, only: fortnum_zggev
    use fortnum_quadrature, only: gauss_gen_laguerre, gauss_legendre_ab
    implicit none
    private
    public :: gk_line_t, gk_species_t, gk_line_setup, gk_line_matrix, gk_line_root, gk_line_modes, &
        gk_line_flux, average_index, leg, response, gk_energy_t, gk_energy, gk_slowing_down, &
        gk_pressure, gk_disc

    type :: gk_species_t
        real(dp) :: charge = 1, density = 1, temperature = 1, mass = 1
        real(dp) :: fprim = 0, tprim = 0 !! f and t of omega_T
        real(dp) :: nu = 0, zeff = 1 !! collisions at thermal speed, charge of the scattering ions
        logical :: boltzmann = .false. !! H = 0
        real(dp) :: sheared = 0 !! g_p of omega_T, B over the reference
        !> E_b and E_c = m v_c^2/2 over the temperature for (3), which takes no collisions. t is then
        !! -a d ln E_c/dx. birth = 0: Maxwellian
        real(dp) :: birth = 0, critical = 0
        !> Energies of a Maxwellian in equal steps of ln E. A drift resonance at E << T then needs as
        !! many as one at T, and the error falls as exp(-2 pi arg(E_res)/step)
        logical :: fast = .false.
    end type gk_species_t

    !> Node of the energy of a species: E over T_s, its weight, and the terms of the source, of
    !! omega Z/T, k_y f and k_y t, over the weight, with the derivatives of all five in birth and
    !! critical (GK_ENERGY order: E, weight, source)
    type :: gk_energy_t
        real(dp) :: e = 0, weight = 0, source(3) = 0
        real(dp) :: change(5, 2) = 0
    end type gk_energy_t

    type :: gk_line_t
        real(dp) :: dl = 0 !! uniform step along the line
        real(dp) :: beta = 0
        logical :: compression = .false. !! S of (4) with beta
        !> B over the reference, |grad y|^2/B^2, drifts c and g per k_y
        real(dp), allocatable :: bmag(:), wave2(:), curvature(:), gradb(:)
        integer :: nz = 0, cells = 0, trapped = 0 !! trapped cells come first
        integer :: fields = 1 !! phi, or phi and A, or phi, A and S
        integer, allocatable :: first(:), last(:)
        integer, allocatable :: part(:), offset(:, :) !! part of a point, (direction, cell)
        real(dp), allocatable :: share(:, :), speed(:, :), xi2(:, :) !! (z, cell)
        !> d_xi (1 - xi^2) d_xi/2 between averages, in the order of average_index, and their weights
        real(dp), allocatable :: pitch(:, :), mass(:)
        real(dp), allocatable :: coupling(:, :) !! entries of a row of pitch
        integer, allocatable :: neighbour(:, :) !! and their columns
        real(dp), allocatable :: energy(:), weight(:)
        real(dp), allocatable :: hot(:), hot_weight(:) !! for species with fast
        real(dp), allocatable :: fast(:), fast_weight(:) !! v over that of birth
        !> Edges lambda_-, lambda_+ of a cell, its step from the trapping boundary or, for passing
        !! ones, from xi = 0 at the largest field, and the cell behind its lower edge (z, cell)
        real(dp), allocatable :: bound(:, :)
        integer, allocatable :: level(:), below(:, :)
        integer :: levels(2) = 0 !! of the trapped and the passing cells
    end type gk_line_t
contains
    pure integer function average_index(t, cell, side, z) result(i)
        !! Average that a particle of a cell and direction at point z belongs to
        type(gk_line_t), intent(in) :: t
        integer, intent(in) :: cell, side, z
        i = t%offset(side, cell) + t%part(z)
    end function average_index

    type(gk_species_t) function gk_slowing_down(charge, mass, density, birth, critical, &
            fprim, tprim) result(s)
        !! Fast ions with (3). birth and critical are E_b and E_c over T_ref, temperature becomes
        !! two thirds of the mean energy
        real(dp), intent(in) :: charge, mass, density, birth, critical, fprim, tprim
        real(dp) :: pressure, slope
        s = gk_species_t(charge=charge, mass=mass, density=density, fprim=fprim, tprim=tprim, &
            birth=birth, critical=critical)
        call gk_pressure(s, pressure, slope)
        s%temperature = pressure/density
        s%birth = birth/s%temperature; s%critical = critical/s%temperature
    end function gk_slowing_down

    subroutine gk_pressure(s, pressure, slope)
        !! Pressure of a species over n_e T_ref and its -a d/dx at fixed E_b
        type(gk_species_t), intent(in) :: s
        real(dp), intent(out) :: pressure, slope
        integer, parameter :: nodes = 40
        type(gk_line_t) :: t
        type(gk_energy_t) :: p
        integer :: i
        pressure = s%density*s%temperature; slope = pressure*(s%fprim + s%tprim)
        if (s%birth <= 0) return
        call set_energies(t, nodes)
        pressure = 0; slope = 0
        do i = 1, nodes
            p = gk_energy(t, s, i)
            ! source(2) leaves out the shell
            pressure = pressure + p%weight*p%e*p%source(2)
            slope = slope + p%weight*p%e*(s%fprim*p%source(2) + s%tprim*p%source(3))
        end do
        pressure = s%density*s%temperature*pressure/1.5_dp
        slope = s%density*s%temperature*slope/1.5_dp
    end subroutine gk_pressure

    subroutine gk_line_setup(t, trapped, passing, energies, parts)
        !! Orbits for the fields of t: numbers of trapped and passing pitch cells, of energies and
        !! of parts of the line, about one per turn (default 1)
        type(gk_line_t), intent(inout) :: t
        integer, intent(in) :: trapped, passing, energies
        integer, intent(in), optional :: parts
        !> The maxima of B on several turns differ by rounding alone, and a cell must not run across
        !! some of them
        real(dp), parameter :: inside = 1 - 1e-10_dp
        real(dp) :: bmax, lo, hi, step, edge
        real(dp), allocatable :: share(:, :), speed(:, :), xi2(:, :), bound(:, :)
        integer, allocatable :: first(:), last(:), below(:, :), level(:)
        integer :: before(size(t%bmag)), z, j, k, a, b, side, most, cells
        t%nz = size(t%bmag)
        t%fields = merge(merge(3, 2, t%compression), 1, t%beta > 0)
        if (t%fields == 2) t%gradb = t%curvature
        bmax = maxval(t%bmag)
        t%part = [(1, z=1, t%nz)]
        if (present(parts)) t%part = [(1 + (z - 1)*parts/t%nz, z=1, t%nz)]
        most = t%nz*trapped + passing
        allocate (first(most), last(most), bound(2, most), below(t%nz, most), level(most))
        allocate (share(t%nz, most), speed(t%nz, most), xi2(t%nz, most), source=0.0_dp)
        cells = 0
        before = 0
        do j = 1, trapped
            step = (1/minval(t%bmag) - 1/bmax)/trapped
            lo = 1/bmax + (j - 1)*step
            hi = lo + step
            z = 1
            do while (z <= t%nz)
                if (lo*t%bmag(z) < inside) then
                    call add_cell(z)
                    below(:, cells) = before
                    z = last(cells)
                end if
                z = z + 1
            end do
            before = 0
            do k = 1, cells
                if (bound(1, k) >= lo) before(first(k):last(k)) = k
            end do
        end do
        t%trapped = cells
        do j = 1, passing
            ! Equal steps of xi at the largest field
            lo = (1 - (real(j, dp)/passing)**2)/bmax
            hi = (1 - (real(j - 1, dp)/passing)**2)/bmax
            call add_cell(1)
        end do
        t%cells = cells
        t%first = first(:cells); t%last = last(:cells)
        t%bound = bound(:, :cells); t%below = below(:, :cells); t%level = level(:cells)
        t%levels = [trapped, passing]
        t%share = share(:, :cells); t%speed = speed(:, :cells); t%xi2 = xi2(:, :cells)
        if (allocated(t%pitch)) deallocate (t%pitch, t%mass, t%energy, t%weight)
        if (allocated(t%offset)) deallocate (t%offset)
        allocate (t%offset(2, cells))
        k = 0
        do j = 1, cells
            do side = 1, 2
                t%offset(side, j) = k + 1 - t%part(first(j))
                if (side == 2 .or. j > t%trapped) k = k + t%part(last(j)) - t%part(first(j)) + 1
            end do
        end do
        allocate (t%pitch(k, k), t%mass(k), source=0.0_dp)
        do k = 1, cells
            do side = 1, 2
                do z = first(k), last(k)
                    a = average_index(t, k, side, z)
                    t%mass(a) = t%mass(a) + share(z, k)/t%bmag(z)/2
                end do
            end do
        end do
        ! Diffusion through the edge between neighbours, trapped cells towards smaller lambda and
        ! passing ones towards larger
        do k = 1, cells
            do z = first(k), last(k)
                if (k <= t%trapped) then
                    j = below(z, k)
                    if (j == 0 .and. passing > 0) j = t%trapped + 1
                    edge = bound(1, k)
                else
                    j = k - 1
                    if (k == t%trapped + 1) cycle
                    edge = bound(2, k)
                end if
                step = (bound(2, k) - bound(1, k))/2
                if (j > 0) step = step + (bound(2, j) - bound(1, j))/2
                do side = 1, 2
                    associate (c => edge*sqrt(max(0.0_dp, 1 - edge*t%bmag(z)))/t%bmag(z)/step/2)
                        a = average_index(t, k, side, z)
                        t%pitch(a, a) = t%pitch(a, a) - c/t%mass(a)
                        if (j == 0) cycle
                        b = average_index(t, j, side, z)
                        t%pitch(a, b) = t%pitch(a, b) + c/t%mass(a)
                        t%pitch(b, a) = t%pitch(b, a) + c/t%mass(b)
                        t%pitch(b, b) = t%pitch(b, b) - c/t%mass(b)
                    end associate
                end do
            end do
        end do
        k = maxval(count(abs(t%pitch) > 0, 2))
        if (allocated(t%coupling)) deallocate (t%coupling, t%neighbour)
        allocate (t%coupling(k, size(t%mass)), source=0.0_dp)
        allocate (t%neighbour(k, size(t%mass)), source=1)
        do j = 1, size(t%mass)
            k = 0
            do a = 1, size(t%mass)
                if (.not. abs(t%pitch(j, a)) > 0) cycle
                k = k + 1
                t%coupling(k, j) = t%pitch(j, a); t%neighbour(k, j) = a
            end do
        end do
        call set_energies(t, energies)
    contains
        subroutine add_cell(start)
            integer, intent(in) :: start
            real(dp) :: a, b
            integer :: i
            cells = cells + 1
            first(cells) = start; level(cells) = j
            bound(:, cells) = [lo, hi]
            do i = start, t%nz
                if (lo*t%bmag(i) >= inside) exit
                a = sqrt(1 - lo*t%bmag(i))
                b = sqrt(max(0.0_dp, 1 - hi*t%bmag(i)))
                last(cells) = i
                share(i, cells) = a - b
                speed(i, cells) = (hi - lo)*t%bmag(i)/(2*(a - b))
                xi2(i, cells) = (a**2 + a*b + b**2)/3
            end do
        end subroutine add_cell
    end subroutine gk_line_setup

    subroutine set_energies(t, energies)
        !! Nodes of a Maxwellian, those in equal steps of ln E, and those of (3) in v/v_b, Gauss points
        !! of its logarithm with the shell at 1 as the last one. Below the lowest nodes lie 1e-4 and,
        !! for E_c > E_b/10, 1e-5 of the density
        type(gk_line_t), intent(inout) :: t
        integer, intent(in) :: energies
        real(dp), parameter :: range(2) = [-6.0_dp, 2.9_dp], depth = -9
        integer :: i
        allocate (t%energy(energies), t%weight(energies))
        call gauss_gen_laguerre(energies, 0.5_dp, t%energy, t%weight)
        t%weight = t%weight/sum(t%weight)
        t%hot = exp([(range(1) + (i - 1)*(range(2) - range(1))/(energies - 1), i=1, energies)])
        t%hot_weight = t%hot**1.5_dp*exp(-t%hot)
        t%hot_weight = t%hot_weight/sum(t%hot_weight)
        if (allocated(t%fast)) deallocate (t%fast, t%fast_weight)
        allocate (t%fast(energies), t%fast_weight(energies))
        call gauss_legendre_ab(energies - 1, depth, 0.0_dp, t%fast, t%fast_weight)
        t%fast = exp(t%fast/2)
        t%fast_weight = t%fast_weight*t%fast/2
        t%fast(energies) = 1; t%fast_weight(energies) = 1
    end subroutine set_energies

    pure type(gk_energy_t) function gk_energy(t, s, i) result(p)
        !! Node i of the energy of a species
        type(gk_line_t), intent(in) :: t
        type(gk_species_t), intent(in) :: s
        integer, intent(in) :: i
        real(dp) :: x, y, ratio, scale, part, d_scale, d_part(2), total, d_total
        if (s%birth <= 0) then
            if (s%fast) then
                p%e = t%hot(i); p%weight = t%hot_weight(i)
            else
                p%e = t%energy(i); p%weight = t%weight(i)
            end if
            p%source = [1.0_dp, 1.0_dp, p%e - 1.5_dp]
            return
        end if
        ! With x = v/v_b and y = (v_c/v_b)^3 the density of (3) is scale x^2 dx/(x^3 + y)
        x = t%fast(i)
        y = (s%critical/s%birth)**1.5_dp
        ratio = log(1 + 1/y)
        scale = 3/ratio
        d_scale = 3/(ratio**2*y*(1 + y))
        p%e = s%birth*x**2
        p%change(1, 1) = x**2
        if (i == size(t%fast)) then
            ! int -dF/dE over the jump
            p%weight = t%fast_weight(i)*scale/(2*s%birth*(1 + y))
            p%source = [1.0_dp, 0.0_dp, 0.0_dp]
            p%change(2, 1) = -p%weight/s%birth
            d_total = p%weight*(d_scale/scale - 1/(1 + y))
        else
            part = 1/(x**3 + y)
            p%weight = t%fast_weight(i)*scale*x**2*part
            d_total = p%weight*(d_scale/scale - part)
            total = scale/(1 + y)
            p%source = [1.5_dp*x/s%birth*part, 1.0_dp, (total - 3*y*part)/2]
            d_part(1) = -1.5_dp*x/s%birth*part**2
            d_part(2) = ((d_scale - total)/(1 + y) - 3*part + 3*y*part**2)/2
            p%change(3, :) = d_part(1)*slopes_of_y()
            p%change(3, 1) = p%change(3, 1) - p%source(1)/s%birth
            p%change(5, :) = d_part(2)*slopes_of_y()
        end if
        p%change(2, :) = p%change(2, :) + d_total*slopes_of_y()
    contains
        pure function slopes_of_y() result(d)
            real(dp) :: d(2)
            d = 1.5_dp*y*[-1/s%birth, 1/s%critical]
        end function slopes_of_y
    end function gk_energy

    elemental real(dp) function gk_disc(x) result(mean)
        !! 2 J1(x)/x, the mean of a wave over the area inside a gyration
        real(dp), intent(in) :: x
        mean = 1
        if (x > 1e-8_dp) mean = 2*bessel_j1(x)/x
    end function gk_disc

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

    subroutine orbit(t, s, k, e, ky, omega, h, unit, gyro, phi, along, dh, dunit)
        !! H of (1) on cell k at energy e without collisions. The columns are the points of the cell
        !! where phi = 1 and then those where A = 1 and S = 1, or the terms omega Z/T with that of g_p, f
        !! and t of the source for given fields phi(z, field). gyro: J0, -|v_par| J0 and T/Z E (1 - xi^2) L. unit:
        !! response to a source 1 in the average of its last index. dh: derivative in omega for the
        !! field along, 0 without it. dunit: that of unit
        type(gk_line_t), intent(in) :: t
        type(gk_species_t), intent(in) :: s
        integer, intent(in) :: k, e
        real(dp), intent(in) :: ky
        complex(dp), intent(in) :: omega
        complex(dp), intent(out) :: h(:, :, :) !! (column, point, direction)
        complex(dp), intent(out) :: unit(:, :, :) !! (point, direction, part)
        real(dp), intent(out) :: gyro(:, :) !! (point, field)
        complex(dp), intent(in), optional :: phi(:, :), along(:, :)
        complex(dp), intent(out) :: dh(:, :), dunit(:, :, :)
        complex(dp), dimension(size(gyro, 1) + 1) :: a, decay, start, finish, &
            d_decay, d_start, d_finish
        complex(dp) :: source(3), dsource, flow(size(gyro, 1)), run(size(h, 1) + size(unit, 3)), &
            drun(1 + size(unit, 3)) !! field along, parts
        complex(dp) :: total, dtotal, close, sum_run !! sum_run: H of the field along
        real(dp) :: time(size(gyro, 1) + 1), drift(size(gyro, 1)), u, x
        type(gk_energy_t) :: p
        integer :: n, m, i, from, to, z, side, way, lap, laps
        n = size(gyro, 1)
        m = size(h, 1)
        p = gk_energy(t, s, e)
        u = sqrt(2*p%e*s%temperature/s%mass)
        associate (z0 => t%first(k) - 1, v => t%speed(:, k))
            do i = 1, n
                z = z0 + i
                drift(i) = ky*s%temperature/s%charge*p%e &
                    *((2*t%curvature(z) - t%gradb(z))*t%xi2(z, k) + t%gradb(z))
                x = ky/abs(s%charge)*sqrt(2*p%e*(1 - t%xi2(z, k))*t%wave2(z)*s%temperature*s%mass)
                gyro(i, 1) = bessel_j0(x)
                if (t%fields >= 2) gyro(i, 2) = -u*v(z)*gyro(i, 1)
                if (t%fields == 3) gyro(i, 3) = s%temperature/s%charge*p%e*(1 - t%xi2(z, k))*gk_disc(x)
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
        source = -(0, 1)*[omega*s%charge/s%temperature, cmplx(-ky, 0, dp), cmplx(-ky, 0, dp)]*p%source
        dsource = -(0, 1)*s%charge/s%temperature*p%source(1)
        if (.not. present(phi)) source(1) = source(1) + s%fprim*source(2) + s%tprim*source(3)
        ! v_par of the flow, so that a cell carries its exact share of the mean of v_par^2
        associate (z0 => t%first(k) - 1)
            flow = (0, 1)*ky*s%sheared*s%mass/s%temperature/t%bmag(z0 + 1:z0 + n) &
                *u*t%xi2(z0 + 1:z0 + n, k)/t%speed(z0 + 1:z0 + n, k)*p%source(1)
        end associate
        ! Passing particles enter with H = 0. Trapped ones close after a first round
        run = 0; drun = 0; sum_run = 0
        total = 1; dtotal = 0
        laps = merge(2, 1, k <= t%trapped)
        do lap = 1, laps
            do side = 1, 2
                way = merge(1, -1, side == 1)
                do i = 1, n
                    to = merge(i, n + 1 - i, side == 1)
                    z = merge(to, to + 1, side == 1)
                    from = to
                    if (i > 1) from = merge(to - 1, to + 1, side == 1)
                    if (k > t%trapped .and. i == 1) then
                        run = 0; drun = 0; sum_run = 0
                    else
                        drun = decay(z)*drun - (0, 1)*time(z)*d_decay(z)*[sum_run, run(m + 1:)]
                        run = decay(z)*run
                        sum_run = decay(z)*sum_run
                        ! v_par of the step covers dl in its time. Before a turning point it has
                        ! the other sign
                        call add(from, merge(-way, way, i == 1)*t%dl/time(z), &
                            time(z)*start(z), -(0, 1)*time(z)**2*d_start(z))
                        call add(to, way*t%dl/time(z), time(z)*finish(z), &
                            -(0, 1)*time(z)**2*d_finish(z))
                        if (lap == 1) then
                            dtotal = decay(z)*dtotal - (0, 1)*time(z)*d_decay(z)*total
                            total = decay(z)*total
                        end if
                    end if
                    if (lap < laps) cycle
                    h(:, to, side) = run(:m); dh(to, side) = drun(1)
                    unit(to, side, :) = run(m + 1:); dunit(to, side, :) = drun(2:)
                end do
            end do
            if (lap == laps) exit
            close = 1/(1 - total)
            drun = close*(drun + dtotal*close*[sum_run, run(m + 1:)])
            run = close*run
            sum_run = close*sum_run
        end do
    contains
        subroutine add(i, v, x, dx)
            integer, intent(in) :: i
            real(dp), intent(in) :: v !! v_par
            complex(dp), intent(in) :: x, dx
            complex(dp) :: field, first, drive
            integer :: part, f
            part = 1 + t%part(t%first(k) - 1 + i) - t%part(t%first(k))
            run(m + part) = run(m + part) + x
            drun(1 + part) = drun(1 + part) + dx
            first = source(1) + flow(i)*sign(1.0_dp, v)
            field = 0
            do f = 1, t%fields
                drive = gyro(i, f)
                if (f == 2) drive = -v*gyro(i, 1)
                if (present(phi)) then
                    field = field + drive*phi(t%first(k) - 1 + i, f)
                else
                    run(i + (f - 1)*n) = run(i + (f - 1)*n) + x*drive*first
                    if (present(along)) field = field + drive*along(t%first(k) - 1 + i, f)
                end if
            end do
            if (present(phi)) run(:3) = run(:3) + x*field*[first, source(2:)]
            if (.not. present(along)) return
            sum_run = sum_run + x*field*first
            drun(1) = drun(1) + field*(dx*first + x*dsource)
        end subroutine add
    end subroutine orbit

    subroutine response(t, s, ky, omega, density, heat, phi, along, slope)
        !! int J0 H F_M d^3v, - int v_par J0 H F_M d^3v and T/Z int E (1 - xi^2) L H F_M d^3v at every
        !! point (second index), the same with a factor E if present, with the columns of orbit as
        !! first index, those of A after all of phi and those of S last. slope: derivative of the first in omega for the
        !! field along
        type(gk_line_t), intent(in) :: t
        type(gk_species_t), intent(in) :: s
        real(dp), intent(in) :: ky
        complex(dp), intent(in) :: omega
        complex(dp), intent(out) :: density(:, :)
        complex(dp), intent(out), optional :: heat(:, :), slope(:)
        complex(dp), intent(in), optional :: phi(:, :), along(:, :)
        complex(dp), allocatable :: h(:, :, :), dh(:, :), closure(:, :), dclosure(:, :)
        complex(dp), allocatable :: mean(:, :), dmean(:, :), carried(:, :), averaged(:, :)
        complex(dp), allocatable :: unit(:, :, :), dunit(:, :, :)
        complex(dp), allocatable :: back(:, :), dback(:, :) !! (average, row)
        real(dp) :: gyro(t%nz, t%fields), w, v, rate, per_orbit
        type(gk_energy_t) :: p
        integer, allocatable :: pivot(:)
        integer :: e, k, i, j, n, m, nt, z, info, side, parts, own, f, row, g, at, wide
        density = 0
        if (present(slope)) slope = 0
        if (present(heat)) heat = 0
        m = size(density, 1)
        nt = merge(size(t%mass), 0, s%nu > 0 .and. s%birth <= 0)
        allocate (closure(nt, nt), dclosure(nt, nt), pivot(nt), averaged(m, nt), dmean(nt, 1), &
            back(nt, size(density, 2)), dback(nt, size(density, 2)))
        do e = 1, size(t%energy)
            p = gk_energy(t, s, e)
            v = sqrt(p%e)
            rate = s%nu/v**3*(s%zeff + (1 - 1/(2*v**2))*erf(v) + exp(-v**2)/(v*sqrt(acos(-1.0_dp))))
            averaged = 0; dmean = 0; back = 0; dback = 0; closure = 0; dclosure = 0
            do k = 1, t%cells
                n = t%last(k) - t%first(k) + 1
                ! Columns of h: for each field the points of the cell, or the three terms with phi
                wide = merge(3, n, present(phi))
                parts = t%part(t%last(k)) - t%part(t%first(k)) + 1
                allocate (h(merge(3, n*t%fields, present(phi)), n, 2), dh(n, 2), &
                    unit(n, 2, parts), dunit(n, 2, parts))
                call orbit(t, s, k, e, ky, omega, h, unit, gyro(:n, :), phi, along, dh, dunit)
                do i = 1, n
                    z = t%first(k) + i - 1
                    do f = 1, t%fields
                        row = z + (f - 1)*t%nz
                        w = p%weight*t%share(z, k)*gyro(i, f)
                        do g = 0, size(h, 1)/wide - 1
                            at = merge(0, g*t%nz + t%first(k) - 1, present(phi))
                            associate (x => w/2*(h(g*wide + 1:(g + 1)*wide, i, 1) &
                                    + (-1)**(f - 1)*h(g*wide + 1:(g + 1)*wide, i, 2)))
                                density(at + 1:at + wide, row) = density(at + 1:at + wide, row) + x
                                if (present(heat)) heat(at + 1:at + wide, row) = &
                                    heat(at + 1:at + wide, row) + p%e*x
                            end associate
                        end do
                        if (present(slope)) &
                            slope(row) = slope(row) + w*(dh(i, 1) + (-1)**(f - 1)*dh(i, 2))/2
                    end do
                    if (nt == 0) cycle
                    do side = 1, 2
                        own = average_index(t, k, side, z)
                        per_orbit = t%share(z, k)/t%bmag(z)/t%mass(own)/2
                        do g = 0, size(h, 1)/wide - 1
                            at = merge(0, g*t%nz + t%first(k) - 1, present(phi))
                            averaged(at + 1:at + wide, own) = averaged(at + 1:at + wide, own) &
                                + per_orbit*h(g*wide + 1:(g + 1)*wide, i, side)
                        end do
                        dmean(own, 1) = dmean(own, 1) + per_orbit*dh(i, side)
                        do j = 1, parts
                            ! The first average of this cell and direction, then along the line
                            associate (from => average_index(t, k, side, t%first(k)) + j - 1)
                                do f = 1, t%fields
                                    row = z + (f - 1)*t%nz
                                    w = p%weight*t%share(z, k)*gyro(i, f) &
                                        *merge(-1, 1, f == 2 .and. side == 2)
                                    back(from, row) = back(from, row) + w*unit(i, side, j)/2
                                    dback(from, row) = dback(from, row) + w*dunit(i, side, j)/2
                                end do
                                closure(own, from) = closure(own, from) + per_orbit*unit(i, side, j)
                                dclosure(own, from) = dclosure(own, from) &
                                    + per_orbit*dunit(i, side, j)
                            end associate
                        end do
                    end do
                end do
                deallocate (h, dh, unit, dunit)
            end do
            if (nt == 0) cycle
            ! 1 - <unit> C and the derivative of <unit> C
            closure = -rate*scattered(closure)
            do k = 1, nt
                closure(k, k) = closure(k, k) + 1
            end do
            call fortnum_zgetrf(nt, nt, closure, nt, pivot, info)
            mean = transpose(averaged)
            call fortnum_zgetrs('N', nt, m, closure, nt, pivot, mean, nt, info)
            if (present(slope)) then
                carried = reshape(matmul(mean, reshape(along, [m])), [nt, 1])
                dmean = dmean + rate*matmul(dclosure, scatter(carried))
                call fortnum_zgetrs('N', nt, 1, closure, nt, pivot, dmean, nt, info)
                slope = slope + rate*matmul(reshape(scatter(carried), [nt]), dback) &
                    + rate*matmul(reshape(scatter(dmean), [nt]), back)
            end if
            averaged = rate*transpose(scatter(mean))
            ! A trapped cell reaches the points of its well alone, so most of back is zero on a line
            ! with many wells
            do row = 1, size(density, 2)
                do own = 1, nt
                    if (.not. abs(back(own, row)) > 0) cycle
                    density(:, row) = density(:, row) + back(own, row)*averaged(:, own)
                    if (present(heat)) heat(:, row) = heat(:, row) &
                        + p%e*back(own, row)*averaged(:, own)
                end do
            end do
        end do
    contains
        ! Products with t%pitch, which has few entries per row and column
        function scatter(x) result(y)
            complex(dp), intent(in) :: x(:, :)
            complex(dp) :: y(size(x, 1), size(x, 2))
            integer :: c, l
            do c = 1, size(x, 2)
                do l = 1, nt
                    y(l, c) = sum(t%coupling(:, l)*x(t%neighbour(:, l), c))
                end do
            end do
        end function scatter

        function scattered(x) result(y)
            complex(dp), intent(in) :: x(:, :)
            complex(dp) :: y(size(x, 1), size(x, 2))
            integer :: c, l
            y = 0
            do c = 1, nt
                do l = 1, size(t%neighbour, 1)
                    if (abs(t%coupling(l, c)) > 0) &
                        y(:, t%neighbour(l, c)) = y(:, t%neighbour(l, c)) + t%coupling(l, c)*x(:, c)
                end do
            end do
        end function scattered
    end subroutine response

    subroutine gk_line_matrix(t, species, ky, omega, matrix, along, slope)
        !! M(omega) of (2) and (4), rows and columns of phi before those of A and S, and, if present,
        !! slope = dM/domega along. With the weight 1/B M nearly equals its transpose
        type(gk_line_t), intent(in) :: t
        type(gk_species_t), intent(in) :: species(:)
        real(dp), intent(in) :: ky
        complex(dp), intent(in) :: omega
        complex(dp), intent(out) :: matrix(:, :)
        complex(dp), intent(in), optional :: along(:)
        complex(dp), intent(out), optional :: slope(:)
        complex(dp), allocatable :: density(:, :), change(:), field(:, :)
        real(dp) :: factor
        integer :: j, z, n, first, last
        n = t%nz*t%fields
        allocate (density(n, n))
        ! Unallocated, change and field are absent below
        if (present(slope)) allocate (change(n))
        if (present(along)) field = reshape(along, [t%nz, t%fields])
        matrix = 0
        if (t%fields >= 2) then
            do z = 1, t%nz
                matrix(t%nz + z, t%nz + z) = 2/t%beta*ky**2*t%wave2(z)*t%bmag(z)**2
                if (t%fields == 3) matrix(2*t%nz + z, 2*t%nz + z) = -2/t%beta*t%bmag(z)**2
            end do
        end if
        if (present(slope)) slope = 0
        do j = 1, size(species)
            associate (s => species(j))
                do z = 1, t%nz
                    matrix(z, z) = matrix(z, z) + s%charge**2*s%density/s%temperature*still(t, s)
                end do
                if (s%boltzmann .or. s%density <= 0) cycle
                call response(t, s, ky, omega, density, along=field, slope=change)
                do z = 1, t%fields
                    ! The second moment of response has the factor -v_par, (2) has v_par. Signs make M symmetric
                    first = (z - 1)*t%nz + 1; last = z*t%nz
                    factor = (-1)**z*s%charge*s%density
                    matrix(first:last, :) = matrix(first:last, :) &
                        + factor*transpose(density(:, first:last))
                    if (present(slope)) slope(first:last) = slope(first:last) &
                        + factor*change(first:last)
                end do
            end associate
        end do
    end subroutine gk_line_matrix

    pure real(dp) function still(t, s)
        !! int -T dF/dE d^3v over the density: response to phi of a species at rest, 1 for a Maxwellian
        type(gk_line_t), intent(in) :: t
        type(gk_species_t), intent(in) :: s
        type(gk_energy_t) :: p
        integer :: i
        still = 1
        if (s%birth <= 0) return
        still = 0
        do i = 1, size(t%energy)
            p = gk_energy(t, s, i)
            still = still + p%weight*p%source(1)
        end do
    end function still

    subroutine gk_line_root(t, species, ky, tolerance, omega, phi, status, steps, floor, known)
        !! Root of M(omega) phi = 0 near omega by Newton steps for omega and phi, from phi (0: a
        !! smooth start). phi contains A and S behind the electrostatic potential, whose maximum is 1.
        !! status 0 on success.
        !! The search ends without a root once it settles to 1 % at a growth rate below floor or at
        !! a known root. Damped modes would else take all steps, as M is not smooth there
        type(gk_line_t), intent(in) :: t
        type(gk_species_t), intent(in) :: species(:)
        real(dp), intent(in) :: ky, tolerance
        complex(dp), intent(inout) :: omega, phi(:)
        integer, intent(out) :: status
        integer, intent(out), optional :: steps
        real(dp), intent(in), optional :: floor
        complex(dp), intent(in), optional :: known(:)
        integer, parameter :: most = 25
        real(dp), parameter :: settled = 0.01_dp
        complex(dp), allocatable :: m(:, :)
        complex(dp) :: next(size(phi)), change
        real(dp) :: volume(size(phi))
        integer :: pivot(size(phi)), it, info, n
        n = size(phi)
        volume = [(1/t%bmag, it=1, t%fields)]
        allocate (m(n, n))
        if (all(phi == 0)) phi(:t%nz) = [(exp(-(2.0_dp*(2*it - t%nz)/t%nz)**2), it=1, t%nz)]
        status = 1
        do it = 1, most
            if (present(steps)) steps = it
            ! phi' = domega M^(-1) M' phi. Its size follows from phi as left vector, since M nearly
            ! equals its transpose, with the weight 1/B of the volume
            call gk_line_matrix(t, species, ky, omega, m, phi, next)
            call fortnum_zgetrf(n, n, m, n, pivot, info)
            if (info /= 0) return
            call fortnum_zgetrs('N', n, 1, m, n, pivot, next, n, info)
            change = sum(phi**2*volume)/sum(phi*next*volume)
            phi = next/next(maxloc(abs(next(:t%nz)), 1))
            omega = omega - change
            if (.not. abs(omega) < 1e3_dp) return
            if (abs(change) < tolerance*abs(omega)) then
                status = 0
                return
            end if
            if (abs(change) > settled*abs(omega)) cycle
            if (present(floor)) then
                if (aimag(omega) < floor) return
            end if
            if (present(known)) then
                if (any(abs(known - omega) < settled*abs(omega))) return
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
        complex(dp), allocatable :: m(:, :), x(:, :), v(:, :), zero(:, :), one(:, :), a(:, :)
        complex(dp), allocatable :: b(:, :), alpha(:), beta(:), vr(:, :), work(:), try(:)
        complex(dp) :: w, dw, none(1, 1)
        integer, allocatable :: pivot(:)
        integer :: j, k, i, info, failed, st, n
        n = t%nz*t%fields
        k = min(size(omega), n)
        allocate (v(n, k), zero(n, k), one(n, k))
        ! Columns without symmetry along the line
        v = reshape([(cos(2.0_dp*j**2/7 + j), j=1, n*k)], [n, k])
        zero = 0; one = 0; failed = 0
        !$omp parallel do schedule(dynamic) default(none) reduction(+:zero, one, failed) &
        !$omp shared(t, species, ky, centre, axes, nodes, v, k, n) &
        !$omp private(w, dw, m, x, pivot, info)
        do j = 1, nodes
            allocate (m(n, n), pivot(n))
            w = centre + cmplx(axes(1)*cos(2*pi*(j - 0.5_dp)/nodes), &
                axes(2)*sin(2*pi*(j - 0.5_dp)/nodes), dp)
            dw = cmplx(-axes(1)*sin(2*pi*(j - 0.5_dp)/nodes), &
                axes(2)*cos(2*pi*(j - 0.5_dp)/nodes), dp)/nodes/(0, 1)
            call gk_line_matrix(t, species, ky, w, m)
            x = v
            call fortnum_zgetrf(n, n, m, n, pivot, info)
            if (info /= 0) failed = failed + 1
            call fortnum_zgetrs('N', n, k, m, n, pivot, x, n, info)
            zero = zero + dw*x
            one = one + dw*w*x
            deallocate (m, x, pivot)
        end do
        !$omp end parallel do
        omega = 0; phi = 0; count = 0
        status = merge(0, 1, failed == 0)
        if (failed > 0) return
        a = matmul(transpose(v), one)
        b = matmul(transpose(v), zero)
        allocate (alpha(k), beta(k), vr(k, k), work(max(64, 8*k)), try(n))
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
            call gk_line_root(t, species, ky, tolerance, w, try, st, &
                floor=aimag(centre) - axes(2), known=omega(:count))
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
        !! density, by the fields of gk_line_root. It is flux(:, 1) + f flux(:, 2) + t flux(:, 3)
        type(gk_line_t), intent(in) :: t
        type(gk_species_t), intent(in) :: s
        real(dp), intent(in) :: ky
        complex(dp), intent(in) :: omega, phi(:)
        real(dp), intent(out) :: flux(2, 3)
        complex(dp) :: density(3, size(phi)), heat(3, size(phi))
        real(dp) :: volume(size(phi))
        integer :: j
        call response(t, s, ky, omega, density, heat=heat, phi=reshape(phi, [t%nz, t%fields]))
        volume = [(1/t%bmag, j=1, t%fields)]/sum(abs(phi(:t%nz))**2/t%bmag)
        do j = 1, 3
            flux(1, j) = sum(aimag(conjg(phi)*density(j, :))*volume)
            flux(2, j) = sum(aimag(conjg(phi)*heat(j, :))*volume)
        end do
    end subroutine gk_line_flux
end module milca_gk_line
