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
    use fortnum_blas, only: fortnum_zgemm
    use fortnum_lapack_lu, only: fortnum_zgetrf, fortnum_zgetrs
    use fortnum_lapack_ggev, only: fortnum_zggev
    use fortnum_quadrature, only: gauss_gen_laguerre, gauss_legendre_ab
    !$ use omp_lib, only: omp_in_parallel
    implicit none
    private
    public :: gk_line_t, gk_species_t, gk_line_setup, gk_line_matrix, gk_line_root, gk_line_modes, &
        gk_line_flux, average_index, leg, response, gk_energy_t, gk_energy, gk_slowing_down, &
        gk_pressure, gk_disc, gk_line_work_t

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

    !> Large arrays of gk_line_matrix, kept from call to call. The system would else map and clear their
    !! memory every time
    type :: gk_line_work_t
        complex(dp), allocatable :: density(:, :), mean(:, :, :), scattered(:, :, :)
    end type gk_line_work_t

    !> Averages of a pitch cell in the tree of cells, all with the energy as first index
    type :: gk_branch_t
        integer :: parent = 0
        integer :: first = 0, n = 0 !! average before the first one of the cell, and their number
        !> Averages for a source 1 in an average, (energy, average, source), and d/domega
        complex(dp), allocatable :: closure(:, :, :), dclosure(:, :, :)
        complex(dp), allocatable :: inverse(:, :, :) !! of the diagonal block after the elimination
        complex(dp), allocatable :: up(:, :, :), down(:, :, :) !! to and from the parent
        !> Moments for a source 1, (energy and average, point, field), and d/domega. Those of the
        !! first passing cell hold all passing ones
        complex(dp), allocatable :: back(:, :, :), dback(:, :, :)
    end type gk_branch_t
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

    pure subroutine leg(n, a, decay, start, finish, d_decay, d_start, d_finish)
        !! exp(-a) and int_0^1 exp(-a (1 - s)) {1 - s, s} ds with their derivatives in a
        integer, intent(in) :: n
        complex(dp), intent(in) :: a(n)
        complex(dp), dimension(n), intent(out) :: decay, start, finish, d_decay, d_start, d_finish
        !> 1/(k + 2)!
        real(dp), parameter :: c(0:13) = 1/[2.0_dp, 6.0_dp, 24.0_dp, 120.0_dp, 720.0_dp, 5040.0_dp, &
            40320.0_dp, 362880.0_dp, 3628800.0_dp, 39916800.0_dp, 479001600.0_dp, 6227020800.0_dp, &
            87178291200.0_dp, 1307674368000.0_dp]
        real(dp) :: x, y, r, br, bi, er, ei, wr, wi, fr, fi, vr, vi, gr, gi, pr, pi, qr, qi, t
        integer :: i, k
        logical :: near
        do i = 1, n
            ! In real numbers without branches, which compilers turn into vector instructions
            x = real(a(i)); y = aimag(a(i))
            ! finish = sum (-a)^k/(k + 2)! for small a by Horner with its derivative in -a
            pr = c(13); pi = 0; qr = 0; qi = 0
            !GCC$ unroll 13
            do k = 12, 0, -1
                t = pr - (qr*x - qi*y); qi = pi - (qr*y + qi*x); qr = t
                t = c(k) - (pr*x - pi*y); pi = -(pr*y + pi*x); pr = t
            end do
            near = x**2 + y**2 < 0.25_dp
            r = 1/max(x**2 + y**2, 0.25_dp)
            br = x*r; bi = -y*r
            er = exp(-x)*cos(y); ei = -exp(-x)*sin(y)
            ! whole = (1 - decay)/a, finish = (1 - whole)/a and their derivatives
            wr = (1 - er)*br + ei*bi; wi = (1 - er)*bi - ei*br
            fr = (1 - wr)*br + wi*bi; fi = (1 - wr)*bi - wi*br
            vr = (er - wr)*br - (ei - wi)*bi; vi = (er - wr)*bi + (ei - wi)*br
            gr = -((vr + fr)*br - (vi + fi)*bi); gi = -((vr + fr)*bi + (vi + fi)*br)
            fr = merge(pr, fr, near); fi = merge(pi, fi, near)
            gr = merge(-qr, gr, near); gi = merge(-qi, gi, near)
            ! whole = 1 - a finish there
            wr = merge(1 - (x*pr - y*pi), wr, near); wi = merge(-(x*pi + y*pr), wi, near)
            vr = merge(-pr + (x*qr - y*qi), vr, near); vi = merge(-pi + (x*qi + y*qr), vi, near)
            decay(i) = cmplx(er, ei, dp); d_decay(i) = cmplx(-er, -ei, dp)
            finish(i) = cmplx(fr, fi, dp); d_finish(i) = cmplx(gr, gi, dp)
            start(i) = cmplx(wr - fr, wi - fi, dp); d_start(i) = cmplx(vr - gr, vi - gi, dp)
        end do
    end subroutine leg

    subroutine response(t, s, ky, omega, density, heat, phi, along, slope, work)
        !! int J0 H F_M d^3v, - int v_par J0 H F_M d^3v and T/Z int E (1 - xi^2) L H F_M d^3v at every
        !! point (second index), the same with a factor E if present. First index: the points where
        !! phi = 1, then those where A = 1 and last those where S = 1, or for given fields
        !! phi(z, field) the terms of the source omega Z/T with that of g_p, f and t. slope:
        !! derivative of the first in omega for the field along.
        !! Collisions couple the averages of a cell to those of the cells at its edges alone. Wells
        !! merge as lambda falls, so the cells form a tree with the passing ones at its root, and an
        !! elimination from its leaves creates no further couplings.
        type(gk_line_t), intent(in) :: t
        type(gk_species_t), intent(in) :: s
        real(dp), intent(in) :: ky
        complex(dp), intent(in) :: omega
        complex(dp), intent(out) :: density(:, :)
        complex(dp), intent(out), optional :: heat(:, :), slope(:)
        complex(dp), intent(in), optional :: phi(:, :), along(:, :)
        type(gk_line_work_t), intent(inout), optional, target :: work
        type(gk_line_work_t), target :: local
        type(gk_line_work_t), pointer :: w
        type(gk_energy_t) :: p(size(t%energy))
        type(gk_branch_t), allocatable :: branch(:)
        !> Averages (column, energy, average) of H for the field along and d/domega. Those for the
        !! columns are in w%mean, and w%scattered is C <H>
        complex(dp), dimension(1, size(t%energy), size(t%mass)) :: push, dmean, turned
        real(dp) :: rate(size(t%energy)), v
        integer :: e, k, last, m, nt, ne
        ne = size(t%energy); m = size(density, 1)
        nt = merge(size(t%mass), 0, s%nu > 0 .and. s%birth <= 0)
        w => local
        if (present(work)) w => work
        if (allocated(w%mean)) then
            if (any(shape(w%mean) /= [m, ne, nt])) deallocate (w%mean, w%scattered)
        end if
        if (.not. allocated(w%mean)) allocate (w%mean(m, ne, nt), w%scattered(m, ne, nt))
        density = 0
        if (present(slope)) slope = 0
        if (present(heat)) heat = 0
        do e = 1, ne
            p(e) = gk_energy(t, s, e)
            v = sqrt(p(e)%e)
            rate(e) = s%nu/v**3*(s%zeff + (1 - 1/(2*v**2))*erf(v) + exp(-v**2)/(v*sqrt(acos(-1.0_dp))))
        end do
        allocate (branch(t%cells))
        w%mean = 0; push = 0; dmean = 0
        k = 1
        do while (k <= t%cells)
            ! The passing cells all span the line and are taken together
            last = merge(t%cells, k, k > t%trapped)
            call cells(t, s, p, k, last, nt > 0, ky, omega, branch, m, density, w%mean, heat, &
                phi, along, slope, push, dmean)
            k = last + 1
        end do
        if (nt == 0) return
        call factor_tree(t, rate, branch)
        call solve_tree(t, branch, rate, w%mean, w%scattered, present(phi))
        if (present(slope)) then
            call solve_tree(t, branch, rate, push, turned, .true.)
            push = turned
            do k = 1, t%cells
                associate (b => branch(k))
                    do last = 1, b%n
                        do e = 1, ne
                            dmean(1, e, b%first + last) = dmean(1, e, b%first + last) &
                                + sum(b%dclosure(e, last, :)*push(1, e, b%first + 1:b%first + b%n))
                        end do
                    end do
                end associate
            end do
            call solve_tree(t, branch, rate, dmean, turned, .true.)
            dmean = turned
        end if
        k = 1
        do while (k <= t%cells)
            last = merge(t%cells, k, k > t%trapped)
            call add_scattered(branch(k))
            k = last + 1
        end do
    contains
        subroutine add_scattered(b)
            !! Response to the source C <H> in the averages of one cell or of the passing ones
            type(gk_branch_t), intent(in) :: b
            integer :: q, n, f, row, i, first
            q = size(b%back, 1); n = size(b%back, 2)
            first = b%first + 1
            do f = 1, t%fields
                row = (f - 1)*t%nz + t%first(k)
                call fortnum_zgemm('N', 'N', m, n, q, (1.0_dp, 0.0_dp), w%scattered(:, :, first:), m, &
                    b%back(:, :, f), q, (1.0_dp, 0.0_dp), density(:, row:), m)
                if (present(heat)) call fortnum_zgemm('N', 'N', m, n, q, (1.0_dp, 0.0_dp), &
                    w%scattered(:, :, first:), m, spread([(p%e, i=1, q/ne)], 2, n)*b%back(:, :, f), q, &
                    (1.0_dp, 0.0_dp), heat(:, row:), m)
                if (.not. present(slope)) cycle
                do i = 1, n
                    slope(row + i - 1) = slope(row + i - 1) &
                        + sum(b%back(:, i, f)*reshape(dmean(1, :, first:first + q/ne - 1), [q])) &
                        + sum(b%dback(:, i, f)*reshape(push(1, :, first:first + q/ne - 1), [q]))
                end do
            end do
        end subroutine add_scattered
    end subroutine response

    subroutine cells(t, s, p, low, high, collide, ky, omega, branch, wide, density, mean, heat, &
            phi, along, slope, push, dmean)
        !! Adds H of (1) without collisions, for cells low .. high of one extent and all energies, to
        !! the arrays of response. An orbit q is an energy of a cell. Along an orbit a source at
        !! point j reaches i as the product of the decays between them, so that
        !!   sum_q c_q(i) H_q(i, j) = sum_q [c_q(i) prod_(i0+1 .. i)] [prod_(j+2 .. i0) sigma_q(j)]  (5)
        !! for a block of rows i >= i0 is a product of two matrices. sigma is what a source leaves one
        !! step behind it. Sources inside the block are followed step by step.
        type(gk_line_t), intent(in) :: t
        type(gk_species_t), intent(in) :: s
        type(gk_energy_t), intent(in) :: p(:)
        integer, intent(in) :: low, high, wide !! wide: size of the first index
        logical, intent(in) :: collide
        real(dp), intent(in) :: ky
        complex(dp), intent(in) :: omega
        type(gk_branch_t), intent(inout) :: branch(:)
        complex(dp), intent(inout) :: density(wide, *), mean(:, :, :), push(:, :, :), dmean(:, :, :)
        complex(dp), intent(inout), optional :: heat(wide, *), slope(:)
        complex(dp), intent(in), optional :: phi(:, :), along(:, :)
        integer, parameter :: rows = 16
        complex(dp), dimension((high - low + 1)*size(p), t%last(low) - t%first(low) + 2) :: &
            decay, start, finish, d_decay, d_start, d_finish !! (orbit, step)
        complex(dp), dimension((high - low + 1)*size(p), t%last(low) - t%first(low) + 1) :: flow
        real(dp) :: time((high - low + 1)*size(p), t%last(low) - t%first(low) + 2)
        real(dp) :: gyro((high - low + 1)*size(p), t%last(low) - t%first(low) + 1, t%fields)
        real(dp), dimension((high - low + 1)*size(p), t%last(low) - t%first(low) + 1) :: weigh, share
        complex(dp), dimension((high - low + 1)*size(p)) :: source, dsource
        complex(dp) :: terms((high - low + 1)*size(p), 3)
        real(dp) :: energy((high - low + 1)*size(p))
        integer :: own((high - low + 1)*size(p), 2) !! average before the first one of the cell
        integer :: ne, nq, n, q, k, e, i, z, z0, parts, f
        logical :: trapped
        ne = size(p); nq = (high - low + 1)*ne
        n = t%last(low) - t%first(low) + 1
        z0 = t%first(low) - 1
        parts = t%part(z0 + n) - t%part(z0 + 1) + 1
        trapped = low <= t%trapped
        call steps()
        if (collide) call couple()
        if (present(phi) .or. present(along)) call given()
        if (.not. present(phi)) call columns()
    contains
        subroutine steps()
            !! Steps 2 .. n join neighbours, 1 and n + 1 turn around beyond the ends
            real(dp) :: u, drift(n), x
            complex(dp) :: a(nq, n + 1)
            do k = low, high
                do e = 1, ne
                    q = (k - low)*ne + e
                    u = sqrt(2*p(e)%e*s%temperature/s%mass)
                    energy(q) = p(e)%e
                    associate (v => t%speed(:, k))
                        do i = 1, n
                            z = z0 + i
                            drift(i) = ky*s%temperature/s%charge*p(e)%e &
                                *((2*t%curvature(z) - t%gradb(z))*t%xi2(z, k) + t%gradb(z))
                            x = ky/abs(s%charge)*sqrt(2*p(e)%e*(1 - t%xi2(z, k))*t%wave2(z)*s%temperature*s%mass)
                            gyro(q, i, 1) = bessel_j0(x)
                            if (t%fields >= 2) gyro(q, i, 2) = -u*v(z)*gyro(q, i, 1)
                            if (t%fields == 3) gyro(q, i, 3) = s%temperature/s%charge*p(e)%e*(1 - t%xi2(z, k))*gk_disc(x)
                            ! v_par of the flow, so that a cell carries its exact share of the mean of v_par^2
                            flow(q, i) = (0, 1)*ky*s%sheared*s%mass/s%temperature/t%bmag(z) &
                                *u*t%xi2(z, k)/v(z)*p(e)%source(1)
                            weigh(q, i) = p(e)%weight*t%share(z, k)
                            share(q, i) = t%share(z, k)/t%bmag(z)/2 &
                                /t%mass(average_index(t, k, 1, z))
                        end do
                        time(q, 1) = t%dl/(u*v(z0 + 1))
                        time(q, n + 1) = t%dl/(u*v(z0 + n))
                        a(q, 1) = (0, 1)*(drift(1) - omega)*time(q, 1)
                        a(q, n + 1) = (0, 1)*(drift(n) - omega)*time(q, n + 1)
                        do i = 2, n
                            time(q, i) = t%dl/(2*u)*(1/v(z0 + i - 1) + 1/v(z0 + i))
                            a(q, i) = (0, 1)*((drift(i - 1) + drift(i))/2 - omega)*time(q, i)
                        end do
                    end associate
                    terms(q, :) = -(0, 1)*[omega*s%charge/s%temperature, cmplx(-ky, 0, dp), cmplx(-ky, 0, dp)]*p(e)%source
                    source(q) = terms(q, 1) + s%fprim*terms(q, 2) + s%tprim*terms(q, 3)
                    dsource(q) = -(0, 1)*s%charge/s%temperature*p(e)%source(1)
                    own(q, :) = [(average_index(t, k, i, z0 + 1) - 1, i=1, 2)]
                end do
            end do
            call leg(size(a), a, decay, start, finish, d_decay, d_start, d_finish)
        end subroutine steps

        subroutine follow(width, strength, d_strength, h, dh)
            !! H and its derivative in omega for sources given at every point, by (1) step by step.
            !! strength(orbit, source, point, term, way): term 1 acts over the time of a step, term 2
            !! over its length, which has the sign of v_par. way: direction 1 or 2
            integer, intent(in) :: width
            complex(dp), intent(in) :: strength(nq, width, n, 2, 2), d_strength(nq, width, n, 2, 2)
            complex(dp), intent(out) :: h(nq, width, n, 2), dh(nq, width, n, 2)
            complex(dp) :: run(nq, width), drun(nq, width), total(nq), dtotal(nq), close
            complex(dp) :: here, there, d_here, d_there, w
            integer :: lap, laps, side, back, to, from, step, c, i
            real(dp) :: sign
            run = 0; drun = 0; total = 1; dtotal = 0
            laps = merge(2, 1, trapped)
            do lap = 1, laps
                do side = 1, 2
                    sign = merge(t%dl, -t%dl, side == 1)
                    do i = 1, n
                        to = merge(i, n + 1 - i, side == 1)
                        step = merge(to, to + 1, side == 1)
                        from = merge(to, merge(to - 1, to + 1, side == 1), i == 1)
                        ! Before a turning point v_par has the other sign
                        back = merge(3 - side, side, i == 1)
                        if (.not. trapped .and. i == 1) then
                            run = 0; drun = 0
                        else
                            do c = 1, width
                                do q = 1, nq
                                    here = time(q, step)*strength(q, c, from, 1, back) &
                                        + merge(-sign, sign, i == 1)*strength(q, c, from, 2, back)
                                    there = time(q, step)*strength(q, c, to, 1, side) &
                                        + sign*strength(q, c, to, 2, side)
                                    d_here = time(q, step)*d_strength(q, c, from, 1, back) &
                                        + merge(-sign, sign, i == 1)*d_strength(q, c, from, 2, back)
                                    d_there = time(q, step)*d_strength(q, c, to, 1, side) &
                                        + sign*d_strength(q, c, to, 2, side)
                                    w = -(0, 1)*time(q, step)
                                    drun(q, c) = decay(q, step)*drun(q, c) &
                                        + start(q, step)*d_here + finish(q, step)*d_there + w*( &
                                        d_decay(q, step)*run(q, c) + d_start(q, step)*here &
                                        + d_finish(q, step)*there)
                                    run(q, c) = decay(q, step)*run(q, c) + start(q, step)*here &
                                        + finish(q, step)*there
                                end do
                            end do
                            if (lap == 1) then
                                dtotal = decay(:, step)*dtotal - (0, 1)*time(:, step)*d_decay(:, step)*total
                                total = decay(:, step)*total
                            end if
                        end if
                        if (lap < laps) cycle
                        h(:, :, to, side) = run; dh(:, :, to, side) = drun
                    end do
                end do
                if (lap == laps) exit
                ! Trapped particles close after a first round
                do c = 1, width
                    do q = 1, nq
                        close = 1/(1 - total(q))
                        drun(q, c) = close*(drun(q, c) + dtotal(q)*close*run(q, c))
                        run(q, c) = close*run(q, c)
                    end do
                end do
            end do
        end subroutine follow

        subroutine couple()
            !! Averages of H and its moments for a source 1 in each average of a cell
            complex(dp), dimension(nq, parts, n, 2, 2) :: strength, none
            complex(dp), dimension(nq, parts, n, 2) :: h, dh
            integer :: side, a, b, l, sides, j
            strength = 0; none = 0
            do i = 1, n
                strength(:, t%part(z0 + i) - t%part(z0 + 1) + 1, i, 1, :) = 1
            end do
            call follow(parts, strength, none, h, dh)
            ! Passing particles of the two directions have averages of their own
            sides = parts*merge(1, 2, trapped)
            do k = low, high
                associate (x => branch(k))
                    x%first = own((k - low)*ne + 1, 1); x%n = sides
                    allocate (x%closure(ne, sides, sides), x%dclosure(ne, sides, sides), &
                        source=(0.0_dp, 0.0_dp))
                    do side = 1, 2
                        l = merge(0, (side - 1)*parts, trapped)
                        do i = 1, n
                            b = t%part(z0 + i) - t%part(z0 + 1) + 1
                            do a = 1, parts
                                do e = 1, ne
                                    q = (k - low)*ne + e
                                    x%closure(e, l + b, l + a) = x%closure(e, l + b, l + a) &
                                        + share(q, i)*h(q, a, i, side)
                                    x%dclosure(e, l + b, l + a) = x%dclosure(e, l + b, l + a) &
                                        + share(q, i)*dh(q, a, i, side)
                                end do
                            end do
                        end do
                    end do
                end associate
            end do
            associate (x => branch(low))
                allocate (x%back(ne*sides*(high - low + 1), n, t%fields), source=(0.0_dp, 0.0_dp))
                if (present(slope)) allocate (x%dback, source=x%back)
                do f = 1, t%fields
                    do i = 1, n
                        do side = 1, 2
                            do a = 1, parts
                                do k = low, high
                                    j = ((k - low)*sides + merge(0, (side - 1)*parts, trapped) + a - 1)*ne
                                    do e = 1, ne
                                        q = (k - low)*ne + e
                                        x%back(j + e, i, f) = x%back(j + e, i, f) + weigh(q, i) &
                                            *gyro(q, i, f)/2*merge(-1, 1, f == 2 .and. side == 2) &
                                            *h(q, a, i, side)
                                        if (.not. present(slope)) cycle
                                        x%dback(j + e, i, f) = x%dback(j + e, i, f) + weigh(q, i) &
                                            *gyro(q, i, f)/2*merge(-1, 1, f == 2 .and. side == 2) &
                                            *dh(q, a, i, side)
                                    end do
                                end do
                            end do
                        end do
                    end do
                end do
            end associate
        end subroutine couple

        subroutine given()
            !! Response to given fields: the three terms of the source for phi, their sum for along
            complex(dp), allocatable, dimension(:, :, :, :, :) :: strength, d_strength
            complex(dp), allocatable, dimension(:, :, :, :) :: h, dh
            complex(dp) :: field(t%nz, t%fields), even, odd, first, x
            integer :: side, width, c, row, a
            if (present(phi)) then
                field = phi; width = 3
            else
                field = along; width = 1
            end if
            allocate (strength(nq, width, n, 2, 2), d_strength(nq, width, n, 2, 2), &
                h(nq, width, n, 2), dh(nq, width, n, 2))
            d_strength = 0
            do side = 1, 2
                do i = 1, n
                    do q = 1, nq
                        even = gyro(q, i, 1)*field(z0 + i, 1)
                        if (t%fields == 3) even = even + gyro(q, i, 3)*field(z0 + i, 3)
                        odd = 0
                        if (t%fields >= 2) odd = -gyro(q, i, 1)*field(z0 + i, 2)
                        first = flow(q, i)*merge(1, -1, side == 1)
                        if (width == 3) then
                            strength(q, :, i, 1, side) = even*[terms(q, 1) + first, terms(q, 2), terms(q, 3)]
                            strength(q, :, i, 2, side) = odd*[terms(q, 1) + first, terms(q, 2), terms(q, 3)]
                        else
                            strength(q, 1, i, 1, side) = even*(source(q) + first)
                            strength(q, 1, i, 2, side) = odd*(source(q) + first)
                        end if
                        d_strength(q, 1, i, 1, side) = even*dsource(q)
                        d_strength(q, 1, i, 2, side) = odd*dsource(q)
                    end do
                end do
            end do
            call follow(width, strength, d_strength, h, dh)
            do side = 1, 2
                do i = 1, n
                    do q = 1, nq
                        do f = 1, t%fields
                            row = z0 + i + (f - 1)*t%nz
                            x = weigh(q, i)*gyro(q, i, f)/2*merge(-1, 1, f == 2 .and. side == 2)
                            if (present(phi)) then
                                density(:, row) = density(:, row) + x*h(q, :, i, side)
                                if (present(heat)) heat(:, row) = heat(:, row) + x*energy(q)*h(q, :, i, side)
                            end if
                            if (present(slope)) slope(row) = slope(row) + x*dh(q, 1, i, side)
                        end do
                        if (.not. collide) cycle
                        e = mod(q - 1, ne) + 1
                        a = own(q, side) + t%part(z0 + i) - t%part(z0 + 1) + 1
                        do c = 1, merge(3, 0, present(phi))
                            mean(c, e, a) = mean(c, e, a) + share(q, i)*h(q, c, i, side)
                        end do
                        if (.not. present(slope)) cycle
                        push(1, e, a) = push(1, e, a) + share(q, i)*h(q, 1, i, side)
                        dmean(1, e, a) = dmean(1, e, a) + share(q, i)*dh(q, 1, i, side)
                    end do
                end do
            end do
        end subroutine given

        subroutine columns()
            !! Response to a field at each point by (5). Points are counted along the flight
            complex(dp), dimension(nq, n, t%fields, 2) :: arrive, left, whole !! whole: after a full pass
            complex(dp) :: entry(nq, n, t%fields, 2), tail(nq), total(nq, 2), close(nq)
            complex(dp) :: lever(nq, rows), state(nq, n), inside(nq, rows), last(nq, parts), here(nq)
            complex(dp) :: coefficient(nq, rows, t%fields), x
            integer :: side, i, g, c, to, step, i0, i1, lo, hi, a, at, j, r
            ! arrive: H at the source, left: one step behind it
            arrive = 0; left = 0
            do side = 1, 2
                do g = 1, t%fields
                    do i = 1, n
                        to = point(i, side); step = behind(i, side)
                        ! Passing particles enter with H = 0
                        if (trapped .or. i > 1) then
                            call source_at(to, step, g, side, here)
                            arrive(:, i, g, side) = finish(:, step)*here
                        end if
                        if (trapped .and. i == 1) then
                            ! Before the turning point v_par has the other sign
                            call source_at(to, step, g, 3 - side, here)
                            arrive(:, 1, g, side) = arrive(:, 1, g, side) + start(:, step)*here
                        end if
                        if (i == n) cycle
                        step = behind(i + 1, side)
                        call source_at(to, step, g, side, here)
                        left(:, i, g, side) = decay(:, step)*arrive(:, i, g, side) &
                            + start(:, step)*here
                    end do
                end do
            end do
            entry = 0
            if (trapped) then
                do side = 1, 2
                    whole(:, n, :, side) = arrive(:, n, :, side)
                    tail = 1
                    do i = n - 1, 1, -1
                        do g = 1, t%fields
                            whole(:, i, g, side) = tail*left(:, i, g, side)
                        end do
                        tail = tail*decay(:, behind(i + 1, side))
                    end do
                    total(:, side) = tail*decay(:, behind(1, side))
                end do
                ! What enters a direction left the other one, rounds summed
                close = 1/(1 - total(:, 1)*total(:, 2))
                do side = 1, 2
                    do g = 1, t%fields
                        do i = 1, n
                            entry(:, i, g, side) = close*(whole(:, n + 1 - i, g, 3 - side) &
                                + total(:, 3 - side)*whole(:, i, g, side))
                        end do
                    end do
                end do
            end if
            do side = 1, 2
                do g = 1, t%fields
                    at = (g - 1)*t%nz + z0
                    do j = 1, n
                        do q = 1, nq
                            state(q, j) = decay(q, behind(1, side))*entry(q, point(j, side), g, side)
                        end do
                    end do
                    ! state is now indexed by points of the line, entry and arrive by the flight
                    do i0 = 1, n, rows
                        i1 = min(n, i0 + rows - 1)
                        lever(:, 1) = 1
                        do i = i0 + 1, i1
                            lever(:, i - i0 + 1) = lever(:, i - i0)*decay(:, behind(i, side))
                        end do
                        lo = min(point(i0, side), point(i1, side)); hi = max(point(i0, side), point(i1, side))
                        do f = 1, t%fields
                            do i = i0, i1
                                to = point(i, side)
                                do q = 1, nq
                                    coefficient(q, to - lo + 1, f) = lever(q, i - i0 + 1)*weigh(q, to) &
                                        *gyro(q, to, f)/2*merge(-1, 1, f == 2 .and. side == 2)
                                end do
                            end do
                        end do
                        ! Columns that have a value: all for trapped particles, those passed for others
                        j = merge(1, merge(1, hi + 1, side == 1), trapped)
                        c = merge(n, merge(lo - 1, n, side == 1), trapped) - j + 1
                        if (c > 0) then
                            do f = 1, t%fields
                                r = (f - 1)*t%nz + z0 + lo
                                call fortnum_zgemm('T', 'N', c, hi - lo + 1, nq, (1.0_dp, 0.0_dp), &
                                    state(:, j:), nq, coefficient(:, :, f), nq, (1.0_dp, 0.0_dp), &
                                    density(at + j, r), wide)
                                if (present(heat)) call fortnum_zgemm('T', 'N', c, hi - lo + 1, nq, &
                                    (1.0_dp, 0.0_dp), state(:, j:), nq, &
                                    spread(energy, 2, rows)*coefficient(:, :, f), nq, &
                                    (1.0_dp, 0.0_dp), heat(at + j, r), wide)
                            end do
                        end if
                        ! Sources inside the block
                        do i = i0, i1
                            to = point(i, side)
                            do j = i0, i - 1
                                if (j == i - 1) then
                                    inside(:, j - i0 + 1) = left(:, j, g, side)
                                else
                                    inside(:, j - i0 + 1) = inside(:, j - i0 + 1)*decay(:, behind(i, side))
                                end if
                            end do
                            inside(:, i - i0 + 1) = arrive(:, i, g, side)
                            do f = 1, t%fields
                                r = (f - 1)*t%nz + z0 + to
                                do j = i0, i
                                    x = 0
                                    do q = 1, nq
                                        x = x + weigh(q, to)*gyro(q, to, f)*inside(q, j - i0 + 1)
                                    end do
                                    x = x/2*merge(-1, 1, f == 2 .and. side == 2)
                                    density(at + point(j, side), r) = density(at + point(j, side), r) + x
                                    if (.not. present(heat)) cycle
                                    x = 0
                                    do q = 1, nq
                                        x = x + energy(q)*weigh(q, to)*gyro(q, to, f)*inside(q, j - i0 + 1)
                                    end do
                                    x = x/2*merge(-1, 1, f == 2 .and. side == 2)
                                    heat(at + point(j, side), r) = heat(at + point(j, side), r) + x
                                end do
                            end do
                        end do
                        if (i1 == n) exit
                        lever(:, 1) = lever(:, i1 - i0 + 1)*decay(:, behind(i1 + 1, side))
                        do j = 1, n
                            state(:, j) = lever(:, 1)*state(:, j)
                        end do
                        do j = i0, i1
                            to = point(j, side)
                            if (j == i1) then
                                state(:, to) = state(:, to) + left(:, j, g, side)
                            else
                                state(:, to) = state(:, to) + inside(:, j - i0 + 1)*decay(:, behind(i1 + 1, side))
                            end if
                        end do
                    end do
                    if (.not. collide) cycle
                    ! Averages over the parts: last is the weight of H at a point in them, from the end
                    last = 0
                    do i = n, 1, -1
                        to = point(i, side)
                        do a = 1, parts
                            call add_mean(at + to, side, a, last(:, a)*left(:, i, g, side))
                            last(:, a) = decay(:, behind(i + 1, side))*last(:, a)
                        end do
                        a = t%part(z0 + to) - t%part(z0 + 1) + 1
                        call add_mean(at + to, side, a, share(:, to)*arrive(:, i, g, side))
                        last(:, a) = last(:, a) + share(:, to)
                    end do
                    if (.not. trapped) cycle
                    do a = 1, parts
                        last(:, a) = decay(:, behind(1, side))*last(:, a)
                        do i = 1, n
                            call add_mean(at + point(i, side), side, a, last(:, a)*entry(:, i, g, side))
                        end do
                    end do
                end do
            end do
        end subroutine columns

        subroutine source_at(to, step, g, way, x)
            !! Source of a field 1 at a point over a step, which covers dl in its time
            integer, intent(in) :: to, step, g, way
            complex(dp), intent(out) :: x(nq)
            real(dp) :: sign
            integer :: q
            sign = merge(1, -1, way == 1)
            if (g == 2) then
                do q = 1, nq
                    x(q) = -sign*t%dl*gyro(q, to, 1)*(source(q) + sign*flow(q, to))
                end do
            else
                do q = 1, nq
                    x(q) = time(q, step)*gyro(q, to, g)*(source(q) + sign*flow(q, to))
                end do
            end if
        end subroutine source_at

        subroutine add_mean(column, side, a, x)
            integer, intent(in) :: column, side, a
            complex(dp), intent(in) :: x(nq)
            integer :: q, e
            do q = 1, nq
                e = mod(q - 1, ne) + 1
                mean(column, e, own(q, side) + a) = mean(column, e, own(q, side) + a) + x(q)
            end do
        end subroutine add_mean

        pure integer function point(i, side)
            !! Point of the i-th one along the flight, and the reverse
            integer, intent(in) :: i, side
            point = merge(i, n + 1 - i, side == 1)
        end function point

        pure integer function behind(i, side)
            !! Step into the i-th point along the flight
            integer, intent(in) :: i, side
            behind = merge(i, n + 2 - i, side == 1)
        end function behind
    end subroutine cells

    subroutine factor_tree(t, rate, branch)
        !! Blocks of 1 - <unit> nu C between a cell and its parent, and the elimination of the cells
        !! from the leaves
        type(gk_line_t), intent(in) :: t
        real(dp), intent(in) :: rate(:)
        type(gk_branch_t), intent(inout) :: branch(:)
        integer :: i, k, e, j
        do k = 1, t%cells
            associate (b => branch(k))
                b%parent = k - 1
                if (k <= t%trapped) b%parent = t%below(t%first(k), k)
                if (k <= t%trapped .and. b%parent == 0 .and. t%cells > t%trapped) b%parent = t%trapped + 1
                if (k == t%trapped + 1) b%parent = 0
                allocate (b%inverse(size(rate), b%n, b%n))
                do e = 1, size(rate)
                    b%inverse(e, :, :) = -rate(e)*matmul(b%closure(e, :, :), pitch(b, b))
                    do j = 1, b%n
                        b%inverse(e, j, j) = b%inverse(e, j, j) + 1
                    end do
                end do
            end associate
        end do
        do k = 1, t%cells
            if (branch(k)%parent == 0) cycle
            associate (b => branch(k), p => branch(branch(k)%parent))
                allocate (b%up(size(rate), b%n, p%n), b%down(size(rate), p%n, b%n))
                do e = 1, size(rate)
                    b%up(e, :, :) = -rate(e)*matmul(b%closure(e, :, :), pitch(b, p))
                    b%down(e, :, :) = -rate(e)*matmul(p%closure(e, :, :), pitch(p, b))
                end do
            end associate
        end do
        do i = 1, t%cells
            k = leaf(t, i)
            associate (b => branch(k))
                do e = 1, size(rate)
                    call invert(b%inverse(e, :, :))
                    if (b%parent == 0) cycle
                    b%up(e, :, :) = matmul(b%inverse(e, :, :), b%up(e, :, :))
                    associate (p => branch(b%parent))
                        p%inverse(e, :, :) = p%inverse(e, :, :) - matmul(b%down(e, :, :), b%up(e, :, :))
                    end associate
                end do
            end associate
        end do
    contains
        function pitch(a, b)
            type(gk_branch_t), intent(in) :: a, b
            real(dp) :: pitch(a%n, b%n)
            pitch = t%pitch(a%first + 1:a%first + a%n, b%first + 1:b%first + b%n)
        end function pitch

        pure subroutine invert(a)
            !! Gauss-Jordan elimination with row pivots
            complex(dp), intent(inout) :: a(:, :)
            complex(dp) :: w(size(a, 1), 2*size(a, 1)), row(2*size(a, 1))
            integer :: n, i, j
            n = size(a, 1)
            w = 0
            w(:, :n) = a
            do i = 1, n
                w(i, n + i) = 1
            end do
            do i = 1, n
                j = i - 1 + maxloc(abs(w(i:, i)), 1)
                row = w(j, :)/w(j, i); w(j, :) = w(i, :); w(i, :) = row
                do j = 1, n
                    if (j /= i) w(j, :) = w(j, :) - w(j, i)*row
                end do
            end do
            a = w(:, n + 1:)
        end subroutine invert
    end subroutine factor_tree

    pure integer function leaf(t, i)
        !! Order of elimination: wells from the deepest, then passing cells towards the trapping
        !! boundary. Cells come with falling lambda within both
        type(gk_line_t), intent(in) :: t
        integer, intent(in) :: i
        leaf = merge(t%trapped + 1 - i, t%cells + t%trapped + 1 - i, i <= t%trapped)
    end function leaf

    subroutine solve_tree(t, branch, rate, x, y, dense)
        !! x := (1 - <unit> nu C)^(-1) x and y = nu C x for columns (column, energy, average). Unless
        !! dense, columns are points of the line, and x holds values for the points of the own cell
        !! alone. One energy after the other stays in the cache
        type(gk_line_t), intent(in) :: t
        type(gk_branch_t), intent(in) :: branch(:)
        real(dp), intent(in) :: rate(:)
        complex(dp), intent(inout) :: x(:, :, :)
        complex(dp), intent(out) :: y(:, :, :)
        logical, intent(in) :: dense
        complex(dp) :: own(size(x, 1), maxval(branch%n))
        integer :: i, k, e, a, c, g, lo, hi
        do e = 1, size(x, 2)
            do i = 1, t%cells
                k = leaf(t, i)
                associate (b => branch(k))
                    do g = 1, merge(1, t%fields, dense)
                        lo = merge(1, (g - 1)*t%nz + t%first(k), dense)
                        hi = merge(size(x, 1), (g - 1)*t%nz + t%last(k), dense)
                        do a = 1, b%n
                            own(lo:hi, a) = b%inverse(e, a, 1)*x(lo:hi, e, b%first + 1)
                            do c = 2, b%n
                                own(lo:hi, a) = own(lo:hi, a) + b%inverse(e, a, c)*x(lo:hi, e, b%first + c)
                            end do
                        end do
                        do a = 1, b%n
                            x(lo:hi, e, b%first + a) = own(lo:hi, a)
                        end do
                        if (b%parent == 0) cycle
                        associate (p => branch(b%parent))
                            do a = 1, p%n
                                do c = 1, b%n
                                    if (.not. abs(b%down(e, a, c)) > 0) cycle
                                    x(lo:hi, e, p%first + a) = x(lo:hi, e, p%first + a) &
                                        - b%down(e, a, c)*own(lo:hi, c)
                                end do
                            end do
                        end associate
                    end do
                end associate
            end do
            do i = t%cells, 1, -1
                k = leaf(t, i)
                associate (b => branch(k))
                    if (b%parent == 0) cycle
                    associate (p => branch(b%parent))
                        do a = 1, b%n
                            do c = 1, p%n
                                if (.not. abs(b%up(e, a, c)) > 0) cycle
                                x(:, e, b%first + a) = x(:, e, b%first + a) &
                                    - b%up(e, a, c)*x(:, e, p%first + c)
                            end do
                        end do
                    end associate
                end associate
            end do
            do a = 1, size(x, 3)
                y(:, e, a) = rate(e)*t%coupling(1, a)*x(:, e, t%neighbour(1, a))
                do c = 2, size(t%neighbour, 1)
                    if (abs(t%coupling(c, a)) > 0) &
                        y(:, e, a) = y(:, e, a) + rate(e)*t%coupling(c, a)*x(:, e, t%neighbour(c, a))
                end do
            end do
        end do
    end subroutine solve_tree

    subroutine gk_line_matrix(t, species, ky, omega, matrix, along, slope, work)
        !! M(omega) of (2) and (4), rows and columns of phi before those of A and S, and, if present,
        !! slope = dM/domega along. With the weight 1/B M nearly equals its transpose
        type(gk_line_t), intent(in) :: t
        type(gk_species_t), intent(in) :: species(:)
        real(dp), intent(in) :: ky
        complex(dp), intent(in) :: omega
        complex(dp), intent(out) :: matrix(:, :)
        complex(dp), intent(in), optional :: along(:)
        complex(dp), intent(out), optional :: slope(:)
        type(gk_line_work_t), intent(inout), optional, target :: work
        type(gk_line_work_t), target :: local
        type(gk_line_work_t), pointer :: w
        complex(dp), allocatable :: change(:), field(:, :)
        real(dp) :: factor
        integer :: j, z, n, first, last
        n = t%nz*t%fields
        w => local
        if (present(work)) w => work
        if (allocated(w%density)) then
            if (size(w%density, 1) /= n) deallocate (w%density)
        end if
        if (.not. allocated(w%density)) allocate (w%density(n, n))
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
                call response(t, s, ky, omega, w%density, along=field, slope=change, work=w)
                do z = 1, t%fields
                    ! The second moment of response has the factor -v_par, (2) has v_par. Signs make M symmetric
                    first = (z - 1)*t%nz + 1; last = z*t%nz
                    factor = (-1)**z*s%charge*s%density
                    matrix(first:last, :) = matrix(first:last, :) &
                        + factor*transpose(w%density(:, first:last))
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
        type(gk_line_work_t) :: work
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
            call gk_line_matrix(t, species, ky, omega, m, phi, next, work)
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

    subroutine gk_line_modes(t, species, ky, centre, axes, nodes, tolerance, omega, phi, count, status, &
            wanted, coarse, known)
        !! Roots inside the ellipse with the given centre and semi-axes, by growth rate. The contour
        !! integrals of M^(-1) V and omega M^(-1) V for size(omega) fixed columns V give start
        !! values (Beyn), which gk_line_root refines. More columns than roots are needed, since
        !! resonances outside but near the contour take part. status 0 on success.
        !! wanted: the search ends once this many modes grow faster than every start value left.
        !! coarse: the same line with fewer pitch cells and energies and with every first, second or
        !! further point for the contour, whose start values need no more accuracy. known: modes that count among the wanted ones and are not returned
        !! again
        type(gk_line_t), intent(in) :: t
        type(gk_species_t), intent(in) :: species(:)
        real(dp), intent(in) :: ky, axes(2), tolerance
        complex(dp), intent(in) :: centre
        integer, intent(in) :: nodes
        complex(dp), intent(out) :: omega(:), phi(:, :)
        integer, intent(out) :: count, status
        integer, intent(in), optional :: wanted
        type(gk_line_t), intent(in), optional :: coarse
        complex(dp), intent(in), optional :: known(:)
        real(dp), parameter :: pi = acos(-1.0_dp), margin = 1.3_dp !! error of a start value
        complex(dp), allocatable :: v(:, :), zero(:, :), one(:, :), a(:, :)
        complex(dp), allocatable :: b(:, :), alpha(:), beta(:), vr(:, :), work(:), try(:)
        complex(dp) :: w, none(1, 1), near(size(omega)) !! roots of the coarse line
        integer :: j, k, i, info, failed, st, n, most, met
        logical, allocatable :: left(:)
        logical :: inside
        complex(dp), allocatable :: before(:)
        n = t%nz*t%fields
        if (present(coarse)) n = coarse%nz*coarse%fields
        k = min(size(omega), n)
        allocate (v(n, k), zero(n, k), one(n, k))
        ! Columns without symmetry along the line
        v = reshape([(cos(2*real(j, dp)**2/7 + j), j=1, n*k)], [n, k])
        zero = 0; one = 0; failed = 0
        ! Tasks, because many of these integrals run at the same time and last unequally long
        inside = .true.
        !$ inside = omp_in_parallel()
        if (inside) then
            call integrate()
        else
            !$omp parallel
            !$omp single
            call integrate()
            !$omp end single
            !$omp end parallel
        end if
        omega = 0; phi = 0; count = 0; met = 0
        status = merge(0, 1, failed == 0)
        if (failed > 0) return
        a = matmul(transpose(v), one)
        b = matmul(transpose(v), zero)
        allocate (alpha(k), beta(k), vr(k, k), work(max(64, 8*k)))
        block
            real(dp) :: rwork(8*k)
            call fortnum_zggev('N', 'V', k, a, k, b, k, alpha, beta, none, 1, vr, k, work, &
                size(work), rwork, info)
        end block
        left = abs(beta) > tiny(1.0_dp)
        where (left) alpha = alpha/beta
        most = k
        if (present(wanted)) most = min(wanted, k)
        before = [complex(dp) ::]
        if (present(known)) before = pack(known, aimag(known) > 0)
        do while (any(left))
            j = maxloc(aimag(alpha), 1, mask=left)
            left(j) = .false.
            w = alpha(j)
            if (count_faster(margin*aimag(w)) >= most) exit
            if (outside(1.2_dp)) cycle
            try = matmul(zero, vr(:, j))
            if (present(coarse)) then
                ! Most start values fail or meet a root that is known, at a fraction of the cost here
                call gk_line_root(coarse, species, ky, 1e-3_dp, w, try, st, &
                    floor=aimag(centre) - 1.1_dp*axes(2), known=near(:met))
                if (st /= 0) cycle
                if (outside(1.1_dp)) cycle
                if (any(abs(near(:met) - w) < 0.01_dp*abs(w))) cycle
                met = met + 1
                near(met) = w
                try = on_line(try)
            end if
            call gk_line_root(t, species, ky, tolerance, w, try, st, &
                floor=aimag(centre) - axes(2), known=[omega(:count), before])
            if (st /= 0) cycle
            if (outside(1.0_dp)) cycle
            if (any(abs([omega(:count), before] - w) < 10*tolerance*abs(w))) cycle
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
        subroutine integrate()
            integer :: part, parts
            parts = (nodes + 1)/2 ! shares of two nodes keep the work arrays once
            !$omp taskloop grainsize(1) default(shared) private(part)
            do part = 1, parts
                call nodes_of(part, parts)
            end do
            !$omp end taskloop
        end subroutine integrate

        pure function on_line(x) result(y)
            !! Fields between the points of the contour integrals
            complex(dp), intent(in) :: x(:)
            complex(dp) :: y(t%nz*t%fields)
            real(dp) :: weight
            integer :: every, points, f, z, c
            points = n/t%fields
            every = (t%nz + points - 1)/points
            do f = 0, t%fields - 1
                do z = 1, t%nz
                    c = (z - 1)/every + 1
                    weight = real(z - 1, dp)/every - (c - 1)
                    y(f*t%nz + z) = (1 - weight)*x(f*points + c) + weight*x(f*points + min(c + 1, points))
                end do
            end do
        end function on_line

        subroutine nodes_of(part, parts)
            integer, intent(in) :: part, parts
            type(gk_line_work_t) :: work
            complex(dp), allocatable :: m(:, :), x(:, :)
            complex(dp) :: first(n, k), second(n, k), w, dw
            integer :: pivot(n), j, info, bad
            allocate (m(n, n))
            first = 0; second = 0; bad = 0
            do j = part, nodes, parts
                w = centre + cmplx(axes(1)*cos(2*pi*(j - 0.5_dp)/nodes), &
                    axes(2)*sin(2*pi*(j - 0.5_dp)/nodes), dp)
                dw = cmplx(-axes(1)*sin(2*pi*(j - 0.5_dp)/nodes), &
                    axes(2)*cos(2*pi*(j - 0.5_dp)/nodes), dp)/nodes/(0, 1)
                if (present(coarse)) then
                    call gk_line_matrix(coarse, species, ky, w, m, work=work)
                else
                    call gk_line_matrix(t, species, ky, w, m, work=work)
                end if
                x = v
                call fortnum_zgetrf(n, n, m, n, pivot, info)
                if (info /= 0) bad = bad + 1
                call fortnum_zgetrs('N', n, k, m, n, pivot, x, n, info)
                first = first + dw*x
                second = second + dw*w*x
            end do
            !$omp critical (milca_gk_line_moments)
            zero = zero + first; one = one + second; failed = failed + bad
            !$omp end critical (milca_gk_line_moments)
        end subroutine nodes_of

        pure integer function count_faster(growth)
            !! Modes found or known that grow faster
            real(dp), intent(in) :: growth
            integer :: i
            count_faster = sum([(merge(1, 0, aimag(omega(i)) > growth), i=1, count)]) &
                + sum([(merge(1, 0, aimag(before(i)) > growth), i=1, size(before))])
        end function count_faster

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
