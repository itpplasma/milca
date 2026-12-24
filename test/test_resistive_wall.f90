program test_resistive_wall
    ! Thin resistive wall around an ideal or resistive plasma
    ! (docs/stability-flux-coordinates.md, resistive wall), mu0 = 1:
    !   shell   decay rates of the wall currents and vacuum energy of a growing field,
    !           slender torus against the cylinder (Bessel functions)
    !   kink    external (2, 1) kink of a uniform current from the ideal to the wall
    !           time scale against the dispersion relation of a large aspect ratio
    !   distant wall at 2.5 a that leaves the kink unstable even if it is ideal
    !   plasma  wall currents as unknowns of the resistive solver against the vacuum
    !           energy at the growth rate, and the ideal plasma for eta -> 0
    !   panels  triangulated wall without openings against the closed wall, and with
    !           openings between that and no wall, families n = 3 and 0
    !   linked  family n = 0 with the net currents of the wall: decay rates against axisymmetric
    !           current rings and the closed form of the poloidal current, static field against
    !           no wall
    !   feedback  kink between saddle coils, each with the voltage -K times the flux of a loop on
    !           its own wire. Induction and voltage are then both proportional to the flux
    !           of the coil, and every rate shifts by -K
    !   coils   shorted ring against its closed form, rings against narrow strips
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_ideal_flux, only: flux_space_t, flux_space_init
    use milca_flux_chart, only: flux_point_t
    use milca_vacuum_family, only: vacuum_matrix
    use milca_resistive_families, only: resistive_modes
    use milca_resistive_wall, only: wall_growth, feedback_growth
    use milca_coils_3d, only: coil_set_t, coil_set_from_polylines
    use milca_coil_circuits, only: coil_circuits_t, feedback_loop_t, coil_family
    use milca_ideal_families, only: family_mode_t, family_lowest
    use ideal_flux_charts, only: cylinder_t, torus_t
    use fortnum_special_bessel, only: bessel_in, bessel_kn
    use fortnum_lapack_syev, only: fortnum_zhegv
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    ! External kink in units of the plasma radius 0.8825 m: wall radius 1.2 m, major
    ! radius 10 m, safety factor on the axis.
    real(dp), parameter :: rw = 1.2_dp/0.8825_dp, major = 10/0.8825_dp, q0 = 1.1_dp
    ! Growth rates of panels
    real(dp), parameter :: rates(4) = [0.1_dp, 1.0_dp, 10.0_dp, 1e8_dp]
    character(32) :: mode
    mode = 'all'
    if (command_argument_count() > 0) call get_command_argument(1, mode)
    if (mode == 'all' .or. mode == 'shell') call shell()
    if (mode == 'all' .or. mode == 'kink') call kink()
    if (mode == 'all' .or. mode == 'distant') call distant()
    if (mode == 'all' .or. mode == 'plasma') call plasma()
    if (mode == 'all' .or. mode == 'panels') then
        call panels([2, 1, 3], [-1, 3, -5])
        call panels([0, 1, 2], [0, 0, -4])
    end if
    if (mode == 'all' .or. mode == 'coils') call coils()
    if (mode == 'all' .or. mode == 'linked') call linked()
    if (mode == 'all' .or. mode == 'feedback') call feedback()
    print '(a)', 'PASS resistive wall ('//trim(mode)//')'
contains
    !> Phi = c1 I_2(k r) + c2 K_2(k r) inside the wall and c3 K_2(k r) outside, with
    !> dPhi/dr = b on the wall and gamma s b = (k^2 + 4/r^2) (Phi_out - Phi_in).
    subroutine shell()
        real(dp), parameter :: wall = 1.5_dp, s = 0.7_dp, rates(4) = [0.0_dp, 0.3_dp, &
            3.0_dp, 1e6_dp]
        type(torus_t) :: torus
        complex(dp), allocatable :: v(:, :), c(:, :), open(:, :)
        real(dp), allocatable :: d(:)
        real(dp) :: skew, x, y, det, inner, transfer, field, k2, want, exact, got, &
            err(2, 5), limit(2)
        integer :: j, i, ok, nfp
        do j = 1, 2
            nfp = 20*j
            torus%r0 = nfp; torus%iota = 0.3_dp*nfp
            call vacuum_matrix(torus, nfp, [2], [nfp + 1], 24, 24, 1.0_dp, .false., v, &
                skew, ok, wall=wall, conductance=s, coupling=c, decay=d)
            if (ok /= 0) error stop 'shell'
            x = (nfp + 1)/torus%r0; y = wall*x
            ! Units k = 1: Phi on the wall for b = 1 and zero field at the edge, and
            ! b = 0 on the wall for unit field at the edge.
            det = di(y)*dk(x) - dk(y)*di(x)
            inner = (bessel_in(2, y)*dk(x) - bessel_kn(2, y)*di(x))/det
            transfer = (bessel_in(2, x)*dk(x) - bessel_kn(2, x)*di(x))/det
            field = (bessel_kn(2, x)*di(y) - bessel_in(2, x)*dk(y))/det
            k2 = x**2*(1 + 4/y**2)
            exact = k2*(inner - bessel_kn(2, y)/dk(y))/x/s
            i = minloc(abs(d - exact), 1)
            err(j, 5) = abs(d(i)/exact - 1)
            print '(a,i4,3es14.6)', 'shell: R0/a, decay rate, cylinder, difference', nfp, &
                d(i), exact, err(j, 5)
            do i = 1, 4
                ! b from the jump condition with -(x/y) transfer, the field potential on
                ! the wall by Green's theorem, then Phi at the edge for unit field there
                want = field + transfer**2*k2/y/s/(rates(i) + exact)
                want = -want*(2*torus%iota + nfp + 1)**2/x/torus%r0**3*(2*pi)**2/nfp
                got = real(v(1, 1)) - sum(abs(c(1, :))**2/(rates(i) + d))
                err(j, i) = abs(got/want - 1)
                print '(a,es8.1,3es14.6)', '  growth rate, energy, cylinder, difference', &
                    rates(i), got, want, err(j, i)
            end do
            call vacuum_matrix(torus, nfp, [2], [nfp + 1], 24, 24, 1.0_dp, .false., open, &
                skew, ok)
            limit(j) = abs((real(v(1, 1)) - sum(abs(c(1, :))**2/d))/real(open(1, 1)) - 1)
        end do
        print '(a,2es10.2)', 'shell: static field against no wall', limit
        if (any(err(2, :) > 5e-3_dp) .or. any(err(2, :) > err(1, :)/3)) &
            error stop 'shell: cylinder limit'
        if (any(limit > 1e-3_dp)) error stop 'shell: static field'
    end subroutine shell

    subroutine panels(m, n)
        integer, intent(in) :: m(3), n(3)
        type(torus_t) :: torus
        complex(dp), allocatable :: v(:, :), c(:, :), open(:, :), got(:, :), want(:, :), &
            coarse(:, :)
        real(dp), allocatable :: d(:)
        logical, allocatable :: kept(:, :)
        real(dp) :: skew, err(4, 2), part(4), limit
        integer :: i, j, g, ok
        torus%r0 = 3; torus%iota = 0.3_dp
        do j = 1, 2
            g = 10 + 10*j
            allocate (kept(g, g), source=.true.)
            call vacuum_matrix(torus, 4, m, n, g, g, 1.0_dp, .false., v, skew, ok, wall=1.5_dp, &
                conductance=0.7_dp, coupling=c, decay=d)
            if (ok /= 0) error stop 'panels: closed wall'
            want = energies(v, c, d)
            call vacuum_matrix(torus, 4, m, n, g, g, 1.0_dp, .false., v, skew, ok, wall=1.5_dp, &
                conductance=0.7_dp, coupling=c, decay=d, kept=kept)
            if (ok /= 0) error stop 'panels: triangles'
            got = energies(v, c, d)
            do i = 1, 4
                err(i, j) = maxval(abs(got(:, 3*i - 2:3*i) - want(:, 3*i - 2:3*i))) &
                    /maxval(abs(want(:, 3*i - 2:3*i)))
            end do
            print '(a,i4,4es10.2,a,es9.1)', 'panels: grid, difference at four growth rates', g, &
                err(:, j), ', asymmetry', skew
            deallocate (kept)
            if (j == 1) coarse = got - want
        end do
        if (any(err(3:, 2) > 0.5_dp*err(3:, 1))) error stop 'panels: closed wall'
        ! Flat triangles are wrong in proportion to the square of their size.
        coarse = (9*(got - want) - 4*coarse)/5
        limit = maxval(abs(coarse(:, 10:)))/maxval(abs(want(:, 10:)))
        print '(a,es10.2)', 'panels: difference extrapolated in the grid', limit
        if (limit > 1e-3_dp) error stop 'panels: limit'
        want = got
        allocate (kept(g, g), source=.true.)
        kept(:g/3, :g/3) = .false.
        call vacuum_matrix(torus, 4, m, n, g, g, 1.0_dp, .false., v, skew, ok, wall=1.5_dp, &
            conductance=0.7_dp, coupling=c, decay=d, kept=kept)
        if (ok /= 0) error stop 'panels: openings'
        ! The sparse factorization needs Hermitian matrices without rounding errors.
        if (any(v /= conjg(transpose(v)))) error stop 'panels: not Hermitian'
        call vacuum_matrix(torus, 4, m, n, g, g, 1.0_dp, .false., open, skew, ok)
        got = energies(v, c, d)
        do i = 1, 4
            part(i) = real(got(1, 3*i - 2) - open(1, 1))/real(want(1, 3*i - 2) - open(1, 1))
        end do
        print '(a,4f8.4)', 'panels: energy added with openings over that without', part
        if (any(part < 0.5_dp) .or. any(part > 0.99_dp)) error stop 'panels: openings'
    end subroutine panels

    !> Coils: decay of a shorted ring against its closed form, and rings around the plasma
    !> against the same conductors as narrow strips of the triangulated wall.
    subroutine coils()
        integer, parameter :: m(3) = [2, 1, 3], n(3) = [-1, 3, -5], points = 240
        real(dp), parameter :: wire = 0.02_dp, ring = 0.5_dp, sheet = 0.7_dp
        type(torus_t) :: torus
        type(coil_circuits_t) :: circuits
        complex(dp), allocatable :: v(:, :), c(:, :), got(:, :), want(:, :), none(:, :), &
            l(:, :), r(:, :), b(:, :, :)
        real(dp), allocatable :: d(:), stations(:, :), along(:, :)
        integer, allocatable :: coil(:)
        logical, allocatable :: kept(:, :)
        real(dp) :: skew, exact, err(2), width
        integer :: i, j, g, ok
        circuits%radius = wire; circuits%resistance = 0.3_dp
        call rings(3, 50.0_dp, ring, 0.0_dp, circuits%coils)
        call coil_family(circuits, 3, 1, 1.0_dp, reshape([0.0_dp, 0.0_dp, 0.0_dp], [3, 1]), &
            l, r, b, stations, along, coil, ok)
        if (ok /= 0 .or. size(l) /= 1) error stop 'coils: ring'
        exact = ring*(log(8*ring/wire) - 1.75_dp)/(2*pi*ring*circuits%resistance)
        print '(a,2f12.8)', 'coils: decay time of a ring, exact', real(l(1, 1)/r(1, 1)), exact
        if (abs(real(l(1, 1)/r(1, 1))/exact - 1) > 1e-3_dp) error stop 'coils: ring'
        ! A ring around the axis of symmetry belongs to all three periods, one third to each.
        call coil_set_from_polylines(circuits%coils, [points], reshape([([ring*cos(2*pi*i/points), &
            ring*sin(2*pi*i/points), 0.1_dp], i=1, points)], [3, points]), status=ok)
        call coil_family(circuits, 3, 0, 1.0_dp, reshape([0.0_dp, 0.0_dp, 0.0_dp], [3, 1]), &
            l, r, b, stations, along, coil, ok)
        if (ok /= 0 .or. size(l) /= 1) error stop 'coils: ring around the axis'
        exact = ring*(log(8*ring/wire) - 1.75_dp)/3
        print '(a,2f12.8)', 'coils: inductance per period, exact', real(l(1, 1)), exact
        if (abs(real(l(1, 1))/exact - 1) > 1e-3_dp .or. abs(real(r(1, 1)) &
            /(2*pi*ring*circuits%resistance/3) - 1) > 1e-3_dp) error stop 'coils: share'
        torus%r0 = 3; torus%iota = 0.3_dp
        call vacuum_matrix(torus, 4, m, n, 32, 32, 1.0_dp, .false., none, skew, ok)
        do j = 1, 2
            g = 16*j
            allocate (kept(32, g), source=.false.)
            kept(:, 1) = .true.
            call vacuum_matrix(torus, 4, m, n, 32, g, 1.0_dp, .false., v, skew, ok, &
                wall=1.5_dp, conductance=sheet, coupling=c, decay=d, kept=kept)
            if (ok /= 0) error stop 'coils: strips'
            want = energies(v, c, d) - energies(none, c(:, :0), d(:0))
            ! A strip of this width with a uniform current has the geometric mean distance
            ! width exp(-3/2), a round wire radius exp(-1/4).
            width = 3*pi/2/g
            circuits%radius = width*exp(-1.25_dp); circuits%resistance = 1/(sheet*width)
            call rings(4, 3.0_dp, 1.5_dp, pi/4/g, circuits%coils)
            call vacuum_matrix(torus, 4, m, n, 32, 32, 1.0_dp, .false., v, skew, ok, &
                coupling=c, decay=d, circuits=circuits)
            if (ok /= 0) error stop 'coils: wires'
            got = energies(v, c, d) - energies(none, c(:, :0), d(:0))
            err(j) = maxval(abs(got - want))/maxval(abs(want))
            print '(a,f6.3,2es10.2,a,es9.1)', 'coils: strip width, difference, energy added', &
                width, err(j), maxval(abs(want)), ', asymmetry', skew
            deallocate (kept)
        end do
        if (err(2) > 0.03_dp .or. err(2) > 0.7_dp*err(1)) error stop 'coils: strips'
        ! The next strip but one as a coil beside the first as a wall, against both as a wall
        allocate (kept(32, g), source=.false.)
        kept(:, [1, 3]) = .true.
        call vacuum_matrix(torus, 4, m, n, 32, g, 1.0_dp, .false., v, skew, ok, &
            wall=1.5_dp, conductance=sheet, coupling=c, decay=d, kept=kept)
        if (ok /= 0) error stop 'coils: two strips'
        want = energies(v, c, d) - energies(none, c(:, :0), d(:0))
        kept(:, 3) = .false.
        call rings(4, 3.0_dp, 1.5_dp, 5*pi/4/g, circuits%coils)
        call vacuum_matrix(torus, 4, m, n, 32, g, 1.0_dp, .false., v, skew, ok, &
            wall=1.5_dp, conductance=sheet, coupling=c, decay=d, kept=kept, circuits=circuits)
        if (ok /= 0) error stop 'coils: strip and wire'
        got = energies(v, c, d) - energies(none, c(:, :0), d(:0))
        err(1) = maxval(abs(got - want))/maxval(abs(want))
        print '(a,es10.2)', 'coils: a strip beside a wire against two strips, difference', err(1)
        if (err(1) > 0.03_dp) error stop 'coils: strip and wire'
    end subroutine coils

    subroutine linked()
        integer, parameter :: m(5) = [0, 1, 2, 1, 2], n(5) = [0, 0, 0, 4, -4], points = 160
        real(dp), parameter :: r0 = 3, wall = 1.5_dp, s = 0.7_dp
        type(torus_t) :: torus
        complex(dp), allocatable :: v(:, :), c(:, :), open(:, :)
        real(dp), allocatable :: d(:)
        real(dp) :: skew, limit(2), ring(points), want, dev
        integer :: i, j, l, g, ok
        torus%r0 = r0; torus%iota = 0.3_dp
        do j = 1, 2
            g = 12 + 12*j
            call vacuum_matrix(torus, 4, m, n, g, g/2, 1.0_dp, .false., open, skew, ok)
            if (ok /= 0) error stop 'linked: no wall'
            call vacuum_matrix(torus, 4, m, n, g, g/2, 1.0_dp, .false., v, skew, ok, wall=wall, &
                conductance=s, coupling=c, decay=d)
            if (ok /= 0) error stop 'linked: wall'
            do l = 1, size(d)
                v = v - matmul(c(:, l:l), conjg(transpose(c(:, l:l))))/d(l)
            end do
            limit(j) = maxval(abs(v - open))/maxval(abs(open))
            print '(a,i4,2es10.2)', 'linked: grid, static field against no wall, asymmetry', g, &
                limit(j), skew
        end do
        if (limit(2) > 1e-4_dp .or. limit(2) > 0.1_dp*limit(1)) error stop 'linked: static field'
        ! Only the wall currents that a displacement with n = 0 excites
        call vacuum_matrix(torus, 4, [0, 1, -1, 2, -2], [0, 0, 0, 0, 0], 48, 24, 1.0_dp, .false., v, &
            skew, ok, wall=wall, conductance=s, coupling=c, decay=d)
        if (ok /= 0) error stop 'linked: axisymmetric'
        ! A poloidal current I has the field I/(2 pi R) between edge and wall.
        want = wall/sqrt(r0**2 - wall**2)/s/(sqrt(r0**2 - 1) - sqrt(r0**2 - wall**2))
        dev = minval(abs(d/want - 1))
        print '(a,es14.6,es10.2)', 'linked: decay of the poloidal current, difference', want, dev
        if (dev > 1e-5_dp) error stop 'linked: poloidal current'
        call ring_rates(r0, wall, s, ring)
        do i = 1, 5
            dev = minval(abs(d/ring(i) - 1))
            print '(a,es14.6,es10.2)', 'linked: decay of the toroidal currents, difference', &
                ring(i), dev
            if (dev > 1e-4_dp) error stop 'linked: toroidal currents'
        end do
        call potential(torus)
        call hoop(torus)
    end subroutine linked

    !> Decay rate of a shorted ring around the axis of symmetry next to an ideal edge of
    !> radius 1, against filaments
    subroutine hoop(torus)
        type(torus_t), intent(in) :: torus
        integer, parameter :: points = 480, k = 200
        real(dp), parameter :: wire = 0.02_dp, at(2) = [4.3_dp, 0.8_dp]
        type(coil_circuits_t) :: circuits
        complex(dp), allocatable :: v(:, :), c(:, :)
        real(dp), allocatable :: d(:)
        real(dp) :: l(k, k), b(k), x(2, k), t, skew, want, self
        integer :: i, j, ok
        circuits%radius = wire; circuits%resistance = 0.3_dp
        call coil_set_from_polylines(circuits%coils, [points], reshape([([at(1)*cos(2*pi*i/points), &
            at(1)*sin(2*pi*i/points), at(2)], i=1, points)], [3, points]), status=ok)
        call vacuum_matrix(torus, 4, [1], [0], 48, 24, 1.0_dp, .false., v, skew, ok, &
            coupling=c, decay=d, circuits=circuits)
        if (ok /= 0) error stop 'hoop'
        do i = 1, k
            t = 2*pi*i/k
            x(:, i) = [torus%r0 + cos(t), sin(t)]
        end do
        do j = 1, k
            do i = 1, k
                if (i /= j) l(i, j) = mutual(x(:, i), x(:, j))
            end do
            l(j, j) = x(1, j)*(log(8*x(1, j)) + log(real(k, dp)) - 2)
            b(j) = mutual(x(:, j), at)
        end do
        self = at(1)*(log(8*at(1)/wire) - 1.75_dp)
        do j = 1, k
            self = self - b(j)**2/l(j, j)
            do i = j + 1, k
                b(i) = b(i) - l(i, j)/l(j, j)*b(j)
                l(i, j + 1:) = l(i, j + 1:) - l(i, j)/l(j, j)*l(j, j + 1:)
            end do
        end do
        want = 2*pi*at(1)*circuits%resistance/self
        print '(a,2es14.6,es10.2)', 'linked: decay of a ring next to the edge, filaments', d(1), &
            want, d(1)/want - 1
        if (abs(d(1)/want - 1) > 1e-3_dp) error stop 'linked: ring'
    end subroutine hoop

    !> The displacement D^rho = e^(i m theta) of an ideal edge moves its field like the vector
    !> potential a_theta = -D^rho B^zeta, a_zeta = D^rho B^theta.
    subroutine potential(torus)
        type(torus_t), intent(in) :: torus
        integer, parameter :: top = 10, points = 48
        integer :: m(2*top + 1), n(2*top + 1), h, i, k, ok, j
        type(flux_point_t) :: e
        complex(dp), allocatable :: v(:, :), c(:, :), move(:, :), energy(:, :)
        real(dp), allocatable :: d(:)
        real(dp) :: skew, jac, t, dev
        complex(dp) :: wave
        m = [(h, h=-top, top)]; n = 0
        do j = 1, 2
            if (j == 1) call vacuum_matrix(torus, 4, m, n, points, 24, 1.0_dp, .false., v, skew, ok, &
                flux=.true.)
            if (j == 2) call vacuum_matrix(torus, 4, m, n, points, 24, 1.0_dp, .false., v, skew, ok, &
                wall=1.5_dp, conductance=0.7_dp, flux=.true., coupling=c, decay=d)
            if (ok /= 0) error stop 'potential: vacuum'
            energy = v
            if (j == 2) then
                do k = 1, size(d)
                    energy = energy - matmul(c(:, k:k), conjg(transpose(c(:, k:k))))/(1 + d(k))
                end do
            end if
            k = size(m)
            ! columns: a_theta and a_zeta harmonics of the displacements m = -1, 0, 1
            if (.not. allocated(move)) allocate (move(2*k + 1, 3))
            move = 0
            do i = 1, points
                t = 2*pi*(i - 1)/points
                call torus%evaluate(1.0_dp, t, 0.0_dp, e)
                jac = dot_product(e%xu(:, 1), [e%xu(2, 2)*e%xu(3, 3) - e%xu(3, 2)*e%xu(2, 3), &
                    e%xu(3, 2)*e%xu(1, 3) - e%xu(1, 2)*e%xu(3, 3), &
                    e%xu(1, 2)*e%xu(2, 3) - e%xu(2, 2)*e%xu(1, 3)])
                do h = 1, k
                    wave = exp(cmplx(0, -m(h)*t, dp))/points/jac*e%psi1
                    if (m(h) /= 0) wave = wave*cmplx(0, m(h), dp)
                    move(k + h, :) = move(k + h, :) + wave*(e%iota - e%lam(2)) &
                        *exp(cmplx(0, [-1, 0, 1]*t, dp))
                    if (m(h) == 0) move(2*k + 1, :) = move(2*k + 1, :) - wave*(1 + e%lam(1)) &
                        *exp(cmplx(0, [-1, 0, 1]*t, dp))
                end do
            end do
            move = matmul(energy, move)
            dev = maxval(abs(move(top:top + 2, :) - energy(top:top + 2, top:top + 2))) &
                /maxval(abs(energy(top:top + 2, top:top + 2)))
            print '(a,i2,es10.2)', 'linked: displacement against its vector potential', j, dev
            if (dev > 1e-6_dp) error stop 'linked: vector potential'
        end do
    end subroutine potential

    !> Decay rates of toroidal currents in a wall of radius wall and conductance s around an
    !> ideal conductor of radius 1, both at major radius r0, from filaments (mu0 = 1)
    subroutine ring_rates(r0, wall, s, rate)
        real(dp), intent(in) :: r0, wall, s
        real(dp), intent(out) :: rate(:)
        complex(dp), allocatable :: l(:, :), r(:, :), work(:)
        real(dp), allocatable :: rwork(:)
        real(dp) :: x(2, 2*size(rate)), radius(2*size(rate)), t
        integer :: k, i, j, info
        k = size(rate)
        allocate (l(2*k, 2*k), r(k, k), work(66*k), rwork(6*k))
        do i = 1, 2*k
            radius(i) = merge(1.0_dp, wall, i <= k); t = 2*pi*i/k
            x(:, i) = [r0 + radius(i)*cos(t), radius(i)*sin(t)]
        end do
        do j = 1, 2*k
            do i = 1, 2*k
                if (i /= j) l(i, j) = mutual(x(:, i), x(:, j))
            end do
            ! sum of log|2 sin(t/2)| over the other filaments is log k, its integral 0
            l(j, j) = x(1, j)*(log(8*x(1, j)/radius(j)) + log(real(k, dp)) - 2)
        end do
        ! The flux through the ideal conductor stays zero.
        do j = 1, k
            do i = j + 1, 2*k
                l(i, j + 1:) = l(i, j + 1:) - l(i, j)/l(j, j)*l(j, j + 1:)
            end do
        end do
        l(:k, :k) = l(k + 1:, k + 1:); l(:k, :k) = (l(:k, :k) + transpose(l(:k, :k)))/2
        r = 0
        do i = 1, k
            r(i, i) = x(1, k + i)*k/(s*wall)
        end do
        ! L z = R z/rate, the largest eigenvalue last
        call fortnum_zhegv(1, 'N', 'U', k, l, 2*k, r, k, rate, work, size(work), rwork, info)
        if (info /= 0) error stop 'ring_rates'
        rate = 1/rate(k:1:-1)
    end subroutine ring_rates

    !> Mutual inductance of two coaxial circles (R, Z), elliptic integrals by the
    !> arithmetic-geometric mean
    real(dp) function mutual(p, q)
        real(dp), intent(in) :: p(2), q(2)
        real(dp) :: k2, a, b, c, sum_c, power, first, second
        k2 = 4*p(1)*q(1)/((p(1) + q(1))**2 + (p(2) - q(2))**2)
        a = 1; b = sqrt(1 - k2); sum_c = k2/2; power = 0.5_dp
        do while (abs(a - b) > 1e-15_dp*a)
            c = (a - b)/2; power = 2*power; sum_c = sum_c + power*c**2
            c = (a + b)/2; b = sqrt(a*b); a = c
        end do
        first = pi/(2*a); second = first*(1 - sum_c)
        mutual = sqrt(p(1)*q(1)/k2)*((2 - k2)*first - 2*second)
    end function mutual

    !> Circles of the given radius around the section centre at major radius r0, one in
    !> each of count periods at the toroidal angle phi
    subroutine rings(count, r0, radius, phi, set)
        integer, intent(in) :: count
        real(dp), intent(in) :: r0, radius, phi
        type(coil_set_t), intent(out) :: set
        integer, parameter :: points = 240
        real(dp) :: x(3, points*count), t, p, r
        integer :: i, k, ok
        do k = 1, count
            p = phi + 2*pi*(k - 1)/count
            do i = 1, points
                t = 2*pi*(i - 1)/points
                r = r0 + radius*cos(t)
                x(:, i + points*(k - 1)) = [r*cos(p), r*sin(p), radius*sin(t)]
            end do
        end do
        call coil_set_from_polylines(set, spread(points, 1, count), x, status=ok)
        if (ok /= 0) error stop 'rings'
    end subroutine rings

    !> The energy at the four growth rates of panels, one after the other
    function energies(v, c, d) result(e)
        complex(dp), intent(in) :: v(:, :), c(:, :)
        real(dp), intent(in) :: d(:)
        complex(dp) :: e(3, 12)
        integer :: k, l
        do k = 1, 4
            e(:, 3*k - 2:3*k) = v
            do l = 1, size(d)
                e(:, 3*k - 2:3*k) = e(:, 3*k - 2:3*k) - matmul(c(:, l:l), &
                    conjg(transpose(c(:, l:l))))/(rates(k) + d(l))
            end do
        end do
    end function energies

    subroutine kink()
        real(dp), parameter :: ratios(5) = [1.0_dp, 10.0_dp, 1e2_dp, 1e3_dp, 1e4_dp]
        type(flux_space_t) :: space
        type(family_mode_t) :: fam
        real(dp) :: got(2), want, change, value
        integer :: i, j
        do i = 1, size(ratios)
            want = relation(ratios(i))
            do j = 1, 2
                call kink_space(major*j, ratios(i), .false., space)
                call wall_growth(space, kink_plasma(major*j), 5.0_dp/3, 1.0_dp, 1e-8_dp, &
                    fam, got(j), change)
                if (fam%status /= 0) error stop 'kink: no growth rate'
                got(j) = got(j)*major*j
            end do
            ! The relation drops terms of second order in 1/R0.
            value = (4*got(2) - got(1))/3
            print '(a,es8.1,4es13.5,es10.2)', 'kink: tau_w/tau_A, gamma tau_A at R0 and '// &
                '2 R0, limit, relation, difference', ratios(i), got, value, want, value/want - 1
            if (abs(value/want - 1) > 0.01_dp) error stop 'kink: dispersion relation'
        end do
    end subroutine kink

    !> A wall at 2.5 a leaves the kink unstable even if it is ideal. The rate with a
    !> resistive wall exceeds that with an ideal one in proportion to 1/tau_w.
    subroutine distant()
        real(dp), parameter :: ratios(2) = [1e4_dp, 1e6_dp], wall = 2.5_dp
        type(flux_space_t) :: space
        type(family_mode_t) :: fam
        real(dp) :: excess(2, 2), rate, change, limit, want
        integer :: i, j
        do j = 1, 2
            do i = 1, 2
                call kink_space(major*j, ratios(i), .false., space, wall)
                call family_lowest(space, kink_plasma(major*j), 5.0_dp/3, 1.0_dp, 1e-8_dp, fam)
                if (fam%status /= 0 .or. fam%below /= 1) error stop 'distant: ideal wall'
                limit = sqrt(-fam%lambda)
                call wall_growth(space, kink_plasma(major*j), 5.0_dp/3, 1.0_dp, 1e-8_dp, &
                    fam, rate, change)
                if (fam%status /= 0) error stop 'distant: no growth rate'
                excess(i, j) = (rate - limit)*major*j*ratios(i)
            end do
        end do
        ! The relation at finite and at infinite wall time, without 1/R0^2
        want = (relation(1e4_dp, wall) - relation(1e30_dp, wall))*1e4_dp
        print '(a,6es12.4)', 'distant: (gamma - ideal) tau_w at R0 and 2 R0, limit, relation', &
            excess, (4*excess(1, 2) - excess(1, 1))/3, want
        if (any(abs(excess(2, :)/excess(1, :) - 1) > 0.01_dp)) &
            error stop 'distant: not proportional to 1/tau_w'
        if (abs((4*excess(1, 2) - excess(1, 1))/3/want - 1) > 0.05_dp) &
            error stop 'distant: dispersion relation'
    end subroutine distant

    subroutine feedback()
        integer, parameter :: rows = 8, nfp = nint(2*major)
        real(dp), parameter :: wire = 5e-4_dp, radius = 1.15_dp
        complex(dp), parameter :: gain(4) = [(0.0_dp, 0.0_dp), (3e-5_dp, 0.0_dp), &
            (0.0_dp, 3e-5_dp), (-2e-5_dp, 1e-5_dp)]
        type(torus_t) :: torus
        type(flux_space_t) :: space
        type(coil_circuits_t) :: circuits
        type(feedback_loop_t) :: loop
        complex(dp), allocatable :: v(:, :), c(:, :)
        real(dp), allocatable :: d(:)
        complex(dp) :: rate(size(gain), 2), mean(size(gain)), turn
        real(dp) :: change(size(gain)), bz, skew, error
        integer :: ok, below, i, j
        bz = sqrt(1 - 2/(q0*major)**2)
        torus%r0 = major; torus%iota = 1/(q0*bz)
        circuits%coils = saddles(rows, nfp, radius, 0)
        ! Slow rates, at which the inertia of the plasma does not matter
        circuits%radius = wire; circuits%resistance = 2e-5_dp
        do i = 1, 2
            ! The loop lies at the geometric mean distance of the wire, inside and outside of
            ! it, and is listed from the next period on, which multiplies its flux by the
            ! phase of the family.
            circuits%sensors = saddles(rows, nfp, radius + (2*i - 3)*wire*exp(-0.25_dp), 1)
            call vacuum_matrix(torus, nfp, [2], [-1], 32, 24, 1.0_dp, .false., v, skew, ok, &
                coupling=c, decay=d, circuits=circuits, loop=loop)
            if (ok /= 0) error stop 'feedback: vacuum'
            ! B_z = 1 at the edge of the torus
            v = v*bz**2; c = c*bz; loop%edge = loop%edge*bz
            call flux_space_init(space, [(real(j, dp)/16, j=0, 16)], 3, [2], [-1], nfp, 8, 1, &
                ok, vacuum=v, wall_coupling=c, wall_decay=d)
            if (ok /= 0) error stop 'feedback: space'
            call feedback_growth(space, kink_plasma(major), 5.0_dp/3, 1.0_dp, 1e-8_dp, loop, &
                gain, below, rate(:, i), change)
            if (below /= 0 .or. any(change > 1e-6_dp)) error stop 'feedback: rate'
        end do
        mean = sum(rate, 2)/2
        turn = exp(cmplx(0, -2*pi/nfp, dp))
        do j = 1, size(gain)
            error = abs(mean(j) - mean(1) + gain(j)*turn)
            print '(a,6es12.4,es10.2)', 'feedback: K, rate, shifted rate, difference', gain(j), &
                mean(j), mean(1) - gain(j)*turn, error
            ! second order in the distance between loop and wire
            if (error > 2e-3_dp*abs(gain(j))) error stop 'feedback: shift'
        end do
        if (.not. real(mean(1)) > 0) error stop 'feedback: stable kink'
    end subroutine feedback

    !> rows x count rectangular loops on the circular torus of this radius that nearly touch,
    !> from period first on
    function saddles(rows, count, radius, first) result(set)
        integer, intent(in) :: rows, count, first
        real(dp), intent(in) :: radius
        type(coil_set_t) :: set
        integer, parameter :: side = 12
        real(dp), parameter :: part = 0.9_dp
        real(dp) :: x(3, 4*side*rows*count), u, theta, phi, r
        integer :: i, j, k, q, ok
        q = 0
        do k = 0, count - 1
            do j = 1, rows
                do i = 0, 4*side - 1
                    u = real(modulo(i, side), dp)/side
                    select case (i/side)
                    case (0); theta = u; phi = 0
                    case (1); theta = 1; phi = u
                    case (2); theta = 1 - u; phi = 1
                    case default; theta = 0; phi = 1 - u
                    end select
                    theta = 2*pi*(j + part*theta)/rows; phi = 2*pi*(k + first + part*phi)/count
                    r = major + radius*cos(theta); q = q + 1
                    x(:, q) = [r*cos(phi), r*sin(phi), radius*sin(theta)]
                end do
            end do
        end do
        call coil_set_from_polylines(set, spread(4*side, 1, rows*count), x, status=ok)
        if (ok /= 0) error stop 'saddles'
    end function saddles

    subroutine plasma()
        type(flux_space_t) :: space, frozen
        type(cylinder_t) :: cyl
        type(family_mode_t) :: fam
        complex(dp) :: rate(1), again(1)
        complex(dp), allocatable :: x(:, :), energy(:, :)
        real(dp) :: ideal, change, residual(1), dev(3), eta
        integer :: j, l, ok
        cyl = kink_plasma(major)
        call kink_space(major, 10.0_dp, .false., space)
        call wall_growth(space, cyl, 5.0_dp/3, 1.0_dp, 1e-8_dp, fam, ideal, change)
        if (fam%status /= 0) error stop 'plasma: ideal'
        call kink_space(major, 10.0_dp, .true., space)
        do j = 1, 3
            eta = 1e-4_dp/10**j
            if (allocated(x)) deallocate(x)
            allocate(x(space%ndof, 1))
            call resistive_modes(space, cyl, 5.0_dp/3, 1.0_dp, eta, &
                cmplx(1.02_dp*ideal, 0, dp), rate, x, residual, ok)
            if (ok /= 0 .or. residual(1) > 1e-6_dp) error stop 'plasma: resistive'
            dev(j) = real(rate(1))/ideal - 1
            print '(a,es8.1,2es14.6,es11.3)', 'plasma: eta, growth rate, ideal, deviation', &
                eta, real(rate(1)), ideal, dev(j)
            if (j > 1) cycle
            energy = space%vacuum
            do l = 1, size(space%wall_decay)
                energy = energy - matmul(space%wall_coupling(:, l:l), &
                    conjg(transpose(space%wall_coupling(:, l:l)))) &
                    /(real(rate(1)) + space%wall_decay(l))
            end do
            call flux_space_init(frozen, space%edges, 3, [2], [-1], space%nfp, 8, 1, ok, &
                resistive=.true., vacuum=energy)
            if (ok /= 0) error stop 'plasma: space'
            deallocate(x); allocate(x(frozen%ndof, 1))
            call resistive_modes(frozen, cyl, 5.0_dp/3, 1.0_dp, eta, &
                1.2_dp*rate(1), again, x, residual, ok)
            print '(a,4es12.4,es10.2)', 'plasma: wall currents against the energy at gamma', &
                rate(1), again(1), abs(again(1)/rate(1) - 1)
            if (ok /= 0 .or. abs(again(1)/rate(1) - 1) > 1e-6_dp) &
                error stop 'plasma: wall currents'
        end do
        if (abs(dev(3)) > 0.02_dp .or. any(abs(dev(2:)) > 0.5_dp*abs(dev(:2)))) &
            error stop 'plasma: ideal limit'
    end subroutine plasma

    !> Uniform current with safety factor q0 on the axis and B = 1 there.
    function kink_plasma(r0) result(cyl)
        real(dp), intent(in) :: r0
        type(cylinder_t) :: cyl
        cyl = cylinder_t(a=1.0_dp, r0=r0, profile=6, twist=1/(q0*r0))
    end function kink_plasma

    !> The cylinder with the vacuum of a torus of radius r0 in 2 r0 equal periods.
    subroutine kink_space(r0, ratio, resistive, space, wall)
        real(dp), intent(in) :: r0, ratio
        logical, intent(in) :: resistive
        type(flux_space_t), intent(out) :: space
        real(dp), intent(in), optional :: wall
        type(torus_t) :: torus
        complex(dp), allocatable :: v(:, :), c(:, :)
        real(dp), allocatable :: scale(:)
        real(dp), allocatable :: d(:)
        real(dp) :: edges(0:16), skew, bz, radius
        integer :: ok, nfp, j
        radius = rw
        if (present(wall)) radius = wall
        nfp = nint(2*r0)
        bz = sqrt(1 - 2/(q0*r0)**2)
        torus%r0 = r0; torus%iota = 1/(q0*bz)
        ! tau_w = conductance rw/2, tau_A = r0
        call vacuum_matrix(torus, nfp, [2], [-1], 24, 16, 1.0_dp, .false., v, skew, ok, &
            wall=radius, flux=resistive, conductance=2*ratio*r0/radius, coupling=c, decay=d)
        if (ok /= 0) error stop 'kink: vacuum'
        ! The torus has B_z = 1 at its edge, and its angles are left-handed, which
        ! reverses the flux of the potential.
        scale = [bz, -1.0_dp]
        do j = 1, size(v, 1)
            v(j, :) = v(j, :)*scale(j); v(:, j) = v(:, j)*scale(j); c(j, :) = c(j, :)*scale(j)
        end do
        edges = [(real(j, dp)/16, j=0, 16)]
        call flux_space_init(space, edges, 3, [2], [-1], nfp, 8, 1, ok, &
            resistive=resistive, vacuum=v, wall_coupling=c, wall_decay=d)
        if (ok /= 0) error stop 'kink: space'
    end subroutine kink_space

    !> gamma tau_A of the (2, 1) mode for uniform current, a thin wall and large aspect
    !> ratio: (gamma tau_A q0)^2/(2 D^2) = 1/D - 1/(1 - x g), D = m - n q0,
    !> x = rw^(-2m), g = gamma tau_w/(gamma tau_w + m).
    real(dp) function relation(ratio, wall)
        real(dp), intent(in) :: ratio
        real(dp), intent(in), optional :: wall
        real(dp), parameter :: delta = 2 - q0
        real(dp) :: lo, hi, g, x
        integer :: j
        x = (1/rw)**4
        if (present(wall)) x = (1/wall)**4
        lo = 0; hi = 1
        do j = 1, 200
            relation = (lo + hi)/2
            g = relation*ratio/(relation*ratio + 2)
            if ((relation*q0/delta)**2/2 < 1/delta - 1/(1 - x*g)) then
                lo = relation
            else
                hi = relation
            end if
        end do
    end function relation

    pure real(dp) function di(z)
        real(dp), intent(in) :: z
        di = (bessel_in(1, z) + bessel_in(3, z))/2
    end function di

    pure real(dp) function dk(z)
        real(dp), intent(in) :: z
        dk = -(bessel_kn(1, z) + bessel_kn(3, z))/2
    end function dk
end program test_resistive_wall
