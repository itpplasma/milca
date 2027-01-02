module milca_ic_tail
    ! Steady velocity distribution of ions between heating by waves at a harmonic of their
    ! gyrofrequency and collisions with a Maxwellian plasma, averaged over their orbits on a flux
    ! surface (docs/ion-cyclotron-tail.md, equation numbers from there). f depends on the speed v and on the pitch
    ! x = |v_par|/v at the lowest field of the surface and is even in v_par: waves of both
    ! directions in equal parts, no driven current. Orbits have no width.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_lapack_lu, only: fortnum_dgbtrf, fortnum_dgbtrs
    use fortnum_quadrature, only: gauss_legendre, gauss_lobatto_legendre
    use milca_beam_fusion, only: slowing_time
    use milca_coulomb_logarithm, only: coulomb_electron, coulomb_fast
    use milca_ic_dielectric, only: IC_C, IC_E, IC_EPS0, IC_U, ic_species_t
    use milca_ion_cyclotron_leaves, only: ic_collision, ic_collision_jvp, ic_segment, ic_direction
    implicit none
    private
    public :: tail_background_t, tail_surface_t, tail_wave_t, tail_grid_t, tail_result_t, tail_slopes_t
    public :: tail_background, tail_uniform, tail_surface, tail_solve, tail_weights, tail_heating
    public :: tail_value

    real(dp), parameter :: pi = acos(-1.0_dp)

    !> Maxwellian species of the plasma
    type :: tail_background_t
        real(dp) :: density = 0, temperature = 0 !! [m^-3], [eV]
        type(ic_species_t) :: species
        real(dp) :: logarithm = 0 !! Coulomb logarithm with the heated ions, tail_background sets it
    end type tail_background_t

    !> Pieces of field lines with a linear field between their ends. Empty: uniform field that
    !> resonates everywhere
    type :: tail_surface_t
        real(dp) :: lowest = 1 !! Lowest field [T]
        real(dp), allocatable :: low(:), high(:) !! Field at the ends over the lowest one
        real(dp), allocatable :: weight(:) !! Share of the volume of the surface
        real(dp), allocatable :: slope(:) !! |d ln B/dl| times B over the lowest field [1/m]
    end type tail_surface_t

    !> Left- and right-handed amplitudes [V/m] of the field Re E exp(-i omega t),
    !> E_pm = (E_x pm i E_y)/sqrt 2, and wave numbers [1/m], one value or one of every piece
    type :: tail_wave_t
        real(dp) :: omega = 0, parallel = 0
        integer :: harmonic = 1
        real(dp), allocatable :: plus(:), minus(:), perpendicular(:)
    end type tail_wave_t

    !> Polynomials of `degree` on `speeds` times `pitches` elements up to the energy `largest` [eV]
    type :: tail_grid_t
        integer :: degree = 4, speeds = 24, pitches = 8
        real(dp) :: largest = 0 !! 0: from the heating
        real(dp) :: isotropic = 0 !! Scattering added [1/s], makes f isotropic if fast
    end type tail_grid_t

    type :: tail_result_t
        integer :: status = 0
        real(dp), allocatable :: v(:), x(:), f(:, :) !! Nodes [m/s], [1], f [s^3/m^6]
        real(dp), allocatable :: edge_v(:), edge_x(:)
        integer :: degree = 0
        real(dp) :: factor = 0 !! On the squared amplitudes of the wave
        real(dp) :: absorbed = 0, defect = 0 !! [W/m^3], absorbed less collisional power over it
        real(dp), allocatable :: collisional(:) !! To every background [W/m^3]
        real(dp) :: energy = 0, parallel = 0, perpendicular = 0 !! [J/m^3], pressures [Pa]
        real(dp) :: largest = 0 !! Value of f at the largest speed over that at rest. Not small: cut
    end type tail_result_t

    !> Derivatives with the mesh of the solution. Rows: energy, pressure along and across the field, factor on the
    !> squared amplitudes, power to every background. Columns of the last three: backgrounds
    type :: tail_slopes_t
        real(dp), allocatable :: density(:) !! In that of the heated ions
        !> In the absorbed power, or in the factor if the amplitudes are given
        real(dp), allocatable :: drive(:)
        real(dp), allocatable :: background(:, :), temperature(:, :), logarithm(:, :)
    end type tail_slopes_t
contains
    type(tail_background_t) function tail_background(species, density, temperature, electrons, &
            electron_temperature, ion) result(o)
        !! With the Coulomb logarithm of an ion `ion` of ten times the temperature, in the plasma
        !! with the density and temperature of the electrons
        type(ic_species_t), intent(in) :: species, ion
        real(dp), intent(in) :: density, temperature, electrons, electron_temperature
        o%species = species; o%density = density; o%temperature = temperature
        if (species%charge < 0) then
            call coulomb_electron(electrons, electron_temperature, o%logarithm)
        else
            call coulomb_fast(electrons, electron_temperature, 10*temperature, ion%mass/IC_U, &
                species%charge*ion%charge, species%mass/IC_U, o%logarithm)
        end if
    end function tail_background

    type(tail_surface_t) function tail_uniform(field) result(o)
        real(dp), intent(in) :: field
        o%lowest = field
        allocate (o%low(0), o%high(0), o%weight(0), o%slope(0))
    end function tail_uniform

    type(tail_surface_t) function tail_surface(field, weight, slope) result(o)
        !! Closed lines along the first index: field [T] and its slope along the line [T/m] at the
        !! points, weight: volume that belongs to them
        real(dp), intent(in) :: field(:, :), weight(:, :), slope(:, :)
        integer :: i, j, k, n, next
        n = size(field)
        o%lowest = minval(field)
        allocate (o%low(n), o%high(n), o%weight(n), o%slope(n))
        k = 0
        do j = 1, size(field, 2)
            do i = 1, size(field, 1)
                next = mod(i, size(field, 1)) + 1
                k = k + 1
                o%low(k) = min(field(i, j), field(next, j))/o%lowest
                o%high(k) = max(field(i, j), field(next, j))/o%lowest
                o%weight(k) = (weight(i, j) + weight(next, j))/2
                o%slope(k) = (abs(slope(i, j)) + abs(slope(next, j)))/(2*o%lowest)
            end do
        end do
        o%weight = o%weight/sum(o%weight)
    end function tail_surface

    pure function tail_weights(surface, x) result(g)
        !! (2): volume in velocity space, scattering and parallel energy at the pitch x
        type(tail_surface_t), intent(in) :: surface
        real(dp), intent(in) :: x
        real(dp) :: g(3), h, s1, s2, share, out(3)
        integer :: i
        if (size(surface%weight) == 0) then
            g = [1.0_dp, 1.0_dp, x**2]
            return
        end if
        g = 0
        h = 1 - x**2
        do i = 1, size(surface%weight)
            s1 = 1 - h*surface%low(i)
            if (s1 <= 0) cycle
            s1 = sqrt(s1)
            s2 = sqrt(max(0.0_dp, 1 - h*surface%high(i)))
            share = 1/(s1 + s2)
            if (s2 <= 0) share = s1/(h*(surface%high(i) - surface%low(i)))
            call ic_segment(x, h, s1, s2, share, out(1), out(2), out(3))
            g = g + surface%weight(i)*out
        end do
    end function tail_weights

    pure real(dp) function tail_heating(surface, wave, species, v, x) result(d)
        !! (4), (5): diffusion coefficient [m^2/s^3] times the weight of the volume, without the
        !! direction. Every crossing of the resonance counts with the time that the ion spends there,
        !! at most with that of a turning point on it
        type(tail_surface_t), intent(in) :: surface
        type(tail_wave_t), intent(in) :: wave
        type(ic_species_t), intent(in) :: species
        real(dp), intent(in) :: v, x
        real(dp) :: h, s1, s2, span, c, kappa, root, s, slope, least, kick, y0
        integer :: i, k, sign
        y0 = wave%harmonic*species%charge*IC_E*surface%lowest/(species%mass*wave%omega)
        kick = pi/4*(species%charge*IC_E/species%mass)**2
        if (size(surface%weight) == 0) then
            ! Uniform in the sense of Stix: the resonance has the width omega
            c = 1/(1 - x**2)
            d = kick/wave%omega*(1 - x**2)*amplitude(1, x)**2
            return
        end if
        d = 0
        h = 1 - x**2
        if (.not. h > 0) return
        c = y0/h
        do i = 1, size(surface%weight)
            s1 = 1 - h*surface%low(i)
            if (s1 <= 0) cycle
            s1 = sqrt(s1)
            s2 = sqrt(max(0.0_dp, 1 - h*surface%high(i)))
            span = h*(surface%high(i) - surface%low(i))
            if (.not. span > 0) cycle
            least = 1.262_dp*c**(2/3.0_dp)*(v*h*surface%slope(i)/(2*wave%omega))**(1/3.0_dp)
            do sign = -1, 1, 2
                if (sign == 1 .and. .not. abs(wave%parallel) > 0) cycle
                kappa = sign*wave%parallel*v/wave%omega
                ! 1 - c (1 - s^2) - kappa s = 0
                root = kappa**2 - 4*c*(1 - c)
                if (root < 0) cycle
                do k = -1, 1, 2
                    s = (kappa + k*sqrt(root))/(2*c)
                    if (s < s2 .or. s >= s1) cycle
                    slope = max(abs(2*c*s - kappa), least)
                    d = d + merge(1.0_dp, 0.5_dp, .not. abs(wave%parallel) > 0)*surface%weight(i) &
                        *kick/wave%omega*2*x*(1 - s**2)/(h*span*slope)*(1 - s**2) &
                        *amplitude(i, s)**2
                end do
            end do
        end do
    contains
        pure real(dp) function amplitude(i, s)
            ! E+ J_(n-1) + E- J_(n+1) at the perpendicular speed v sqrt(1 - s^2)
            integer, intent(in) :: i
            real(dp), intent(in) :: s
            real(dp) :: z
            integer :: p, q, r
            p = min(i, size(wave%plus)); q = min(i, size(wave%minus))
            r = min(i, size(wave%perpendicular))
            ! The gyrofrequency there is omega c (1 - s^2)/n
            z = wave%perpendicular(r)*v*wave%harmonic/(wave%omega*c*sqrt(1 - s**2))
            amplitude = wave%plus(p)*bessel_jn(wave%harmonic - 1, z) &
                + wave%minus(q)*bessel_jn(wave%harmonic + 1, z)
        end function amplitude
    end function tail_heating

    subroutine tail_solve(species, density, backgrounds, surface, waves, grid, result, power, slopes)
        !! For the amplitudes of the wave, or for the absorbed power [W/m^3], which then sets their
        !! common factor
        type(ic_species_t), intent(in) :: species
        real(dp), intent(in) :: density
        type(tail_background_t), intent(in) :: backgrounds(:)
        type(tail_surface_t), intent(in) :: surface
        type(tail_wave_t), intent(in) :: waves(:) !! Their heating adds up
        type(tail_grid_t), intent(in) :: grid
        type(tail_result_t), intent(out) :: result
        real(dp), intent(in), optional :: power
        type(tail_slopes_t), intent(out), optional :: slopes
        real(dp), allocatable :: matrix(:, :)
        integer, allocatable :: pivot(:)
        real(dp), allocatable :: node(:), deriv(:, :), value(:, :), y(:), w(:)
        real(dp), allocatable :: collide(:, :), heat(:, :), volume(:), push(:, :), gain(:), along(:)
        real(dp) :: unit, top, hot, s0, s1, p0, p1, s2, stix
        integer :: p, nv, nx, n, band, iteration, electrons
        p = grid%degree
        unit = sqrt(2*maxval(backgrounds%temperature)*IC_E/species%mass)
        top = grid%largest
        if (.not. top > 0) then
            electrons = minloc(backgrounds%species%charge, 1)
            stix = 0
            if (present(power)) stix = power/(3*density)*slowing(backgrounds(electrons)) &
                /(backgrounds(electrons)%temperature*IC_E)
            hot = maxval(backgrounds%temperature)*(1 + stix)
            top = 25*hot
        end if
        call mesh(top)
        nv = size(result%v); nx = size(result%x); n = nv*nx; band = p*nx + p
        allocate (collide(3*band + 1, n), heat(3*band + 1, n), volume(n), source=0.0_dp)
        allocate (push(n, size(backgrounds)), gain(n), along(n), source=0.0_dp)
        call assemble()
        call assemble_heating()
        allocate (result%f(nx, nv), result%collisional(size(backgrounds)))
        if (.not. present(power)) then
            call steady(1.0_dp, p1)
            result%factor = 1
        else
            ! Absorption grows with the amplitude, slower than its square
            s0 = 0; p0 = 0
            call steady(1.0e-30_dp, p1)
            s1 = power/(p1/1.0e-30_dp)
            call steady(s1, p1)
            do iteration = 1, 60
                if (abs(p1 - power) <= 1.0e-10_dp*power .or. result%status /= 0) exit
                if (p1 < power) then
                    s0 = s1; p0 = p1
                    s2 = s1*(power/p1)**1.5_dp
                else
                    s2 = s0 + (s1 - s0)*(power - p0)/(p1 - p0)
                end if
                s1 = s2
                call steady(s1, p1)
            end do
            if (abs(p1 - power) > 1.0e-8_dp*power) result%status = 1
            result%factor = s1
        end if
        result%absorbed = p1
        result%defect = (p1 - sum(result%collisional))/max(abs(p1), tiny(1.0_dp))
        if (present(slopes) .and. result%status == 0) call differentiate(slopes)
    contains
        real(dp) function slowing(e) result(t)
            ! Time of (7) on the electrons [s]
            type(tail_background_t), intent(in) :: e
            t = slowing_time(species%mass/IC_U, species%charge, e%temperature/1000, &
                e%density, e%logarithm)
        end function slowing

        subroutine mesh(top)
            real(dp), intent(in) :: top
            real(dp), allocatable :: edges(:)
            real(dp) :: trapped
            integer :: k, i, m
            result%degree = p
            call lobatto(p, node, y, w, value, deriv)
            allocate (result%edge_v(0:grid%speeds))
            do k = 0, grid%speeds
                result%edge_v(k) = sqrt(2*top*IC_E/species%mass)*(k/real(grid%speeds, dp))**1.5_dp
            end do
            edges = [(k/real(grid%pitches, dp), k=0, grid%pitches)]
            if (size(surface%high) > 0) then
                ! The nearest inner edge moves to the pitch between trapped and passing ions
                trapped = sqrt(1 - 1/maxval(surface%high))
                i = minloc(abs(edges(2:size(edges) - 1) - trapped), 1) + 1
                edges(i) = trapped
            end if
            allocate (result%edge_x(0:grid%pitches), source=edges)
            allocate (result%v(grid%speeds*p + 1), result%x(grid%pitches*p + 1))
            do k = 1, grid%speeds
                do m = 0, p
                    result%v((k - 1)*p + m + 1) = at(result%edge_v(k - 1), result%edge_v(k), node(m + 1))
                end do
            end do
            do k = 1, grid%pitches
                do m = 0, p
                    result%x((k - 1)*p + m + 1) = at(result%edge_x(k - 1), result%edge_x(k), node(m + 1))
                end do
            end do
        end subroutine mesh

        subroutine assemble()
            ! (1): weak form. Row: test function, column: f
            real(dp) :: g(3, size(y), grid%pitches), z(size(y)), wz(size(y)), vz(size(y), p + 1)
            real(dp) :: dz(size(y), p + 1), v, x, hv, hx, weight
            real(dp) :: energy(0:size(backgrounds)), friction(0:size(backgrounds)), scatter(0: &
                size(backgrounds))
            real(dp) :: f_v, f_x, f_0, g_v, g_x, gamma
            integer :: i, j, k, l, a, b, c, d, row, col, s
            ! Points that crowd at the edges, one of which is the logarithm of the weights at the
            ! pitch between trapped and passing ions
            z = (3*y - y**3)/2; wz = w*1.5_dp*(1 - y**2)
            do l = 1, size(y)
                do b = 1, p + 1
                    call lagrange(node, b, z(l), vz(l, b), dz(l, b))
                end do
                do j = 1, grid%pitches
                    g(:, l, j) = tail_weights(surface, at(result%edge_x(j - 1), result%edge_x(j), z(l)))
                end do
            end do
            !$omp parallel do collapse(2) schedule(dynamic) default(none) &
            !$omp reduction(+:collide, volume, push, along) &
            !$omp shared(grid, y, w, z, wz, vz, dz, result, g, backgrounds, species, value, deriv, p, &
            !$omp band, nx) &
            !$omp private(v, x, hv, hx, weight, energy, friction, scatter, f_v, f_x, f_0, g_v, &
            !$omp g_x, gamma, i, j, k, l, a, b, c, d, row, col, s)
            do i = 1, grid%speeds
                do j = 1, grid%pitches
                    hv = result%edge_v(i) - result%edge_v(i - 1)
                    hx = result%edge_x(j) - result%edge_x(j - 1)
                    do k = 1, size(y)
                        v = at(result%edge_v(i - 1), result%edge_v(i), y(k))
                        do s = 1, size(backgrounds)
                            associate (o => backgrounds(s))
                                gamma = o%density*(species%charge*o%species%charge)**2*IC_E**4 &
                                    *o%logarithm/(4*pi*(IC_EPS0*species%mass)**2)
                                call ic_collision(gamma, v, sqrt(2*o%temperature*IC_E/o%species%mass), &
                                    species%mass/o%species%mass, erf(v/sqrt(2*o%temperature*IC_E &
                                    /o%species%mass)), energy(s), friction(s), scatter(s))
                            end associate
                        end do
                        energy(0) = sum(energy(1:)); friction(0) = sum(friction(1:))
                        scatter(0) = sum(scatter(1:)) + grid%isotropic*v**2
                        do l = 1, size(y)
                            x = at(result%edge_x(j - 1), result%edge_x(j), z(l))
                            weight = 4*pi*w(k)*wz(l)*hv*hx/4
                            do c = 1, p + 1
                                do d = 1, p + 1
                                    row = ((i - 1)*p + c - 1)*nx + (j - 1)*p + d
                                    g_v = deriv(k, c)*2/hv*vz(l, d)
                                    g_x = value(k, c)*dz(l, d)*2/hx
                                    volume(row) = volume(row) + weight*v**2*g(1, l, j) &
                                        *value(k, c)*vz(l, d)
                                    along(row) = along(row) + weight*v**2*g(3, l, j) &
                                        *value(k, c)*vz(l, d)*species%mass*v**2
                                    ! Powers: test function m v^2/2
                                    push(row, :) = push(row, :) + weight*v**2*g(1, l, j) &
                                        *(energy(1:)*g_v + friction(1:)*value(k, c)*vz(l, d)) &
                                        *species%mass*v
                                    do a = 1, p + 1
                                        do b = 1, p + 1
                                            col = ((i - 1)*p + a - 1)*nx + (j - 1)*p + b
                                            f_0 = value(k, a)*vz(l, b)
                                            f_v = deriv(k, a)*2/hv*vz(l, b)
                                            f_x = value(k, a)*dz(l, b)*2/hx
                                            collide(2*band + 1 + row - col, col) = &
                                                collide(2*band + 1 + row - col, col) + weight &
                                                *(v**2*g(1, l, j)*(energy(0)*f_v &
                                                + friction(0)*f_0)*g_v &
                                                + scatter(0)*(1 - x**2)*g(2, l, j)*f_x*g_x)
                                        end do
                                    end do
                                end do
                            end do
                        end do
                    end do
                end do
            end do
            !$omp end parallel do
        end subroutine assemble

        subroutine assemble_heating()
            ! Part of (1) of the wave. Its coefficient grows like 1/sqrt(x - turn(1)) above the
            ! lowest pitch that reaches the resonance and jumps at turn(2): the root is the variable
            ! of the integration
            real(dp) :: v, x, hv, weight, dv, dx, coefficient, turn(2), from, to, t, along_f, along_g
            real(dp) :: across(p + 1), slope(p + 1)
            integer :: i, j, k, l, a, b, c, d, row, col, part, m
            !$omp parallel do collapse(4) schedule(dynamic) default(none) &
            !$omp reduction(+:heat, gain) shared(grid, y, w, result, species, surface, waves, value, &
            !$omp deriv, node, p, band, nx) private(v, x, hv, weight, dv, dx, coefficient, turn, from, &
            !$omp to, t, along_f, along_g, across, slope, i, j, k, l, a, b, c, d, row, col, part, m)
            do m = 1, size(waves)
            do i = 1, grid%speeds
                do j = 1, grid%pitches
                    do k = 1, size(y)
                        hv = result%edge_v(i) - result%edge_v(i - 1)
                        v = at(result%edge_v(i - 1), result%edge_v(i), y(k))
                        turn = tangent(waves(m), v)
                        do part = 1, 3
                            ! Below both, between them and above
                            associate (e0 => result%edge_x(j - 1), e1 => result%edge_x(j))
                                if (part == 1) then
                                    from = e0; to = min(e1, turn(1))
                                else
                                    from = merge(turn(1), turn(2), part == 2)
                                    to = merge(turn(2), e1, part == 2)
                                    from = sqrt(max(0.0_dp, max(e0, from) - turn(1)))
                                    to = sqrt(max(0.0_dp, min(e1, to) - turn(1)))
                                end if
                            end associate
                            if (to <= from) cycle
                            do l = 1, size(y)
                                t = at(from, to, y(l))
                                x = t; weight = pi*w(k)*w(l)*hv*(to - from)*v**2
                                if (part > 1) then
                                    x = turn(1) + t**2; weight = 2*t*weight
                                end if
                                coefficient = tail_heating(surface, waves(m), species, v, x)
                                if (.not. coefficient > 0) cycle
                                coefficient = weight*coefficient
                                call ic_direction(v, x, waves(m)%omega*species%mass/(waves(m)%harmonic &
                                    *species%charge*IC_E*surface%lowest), dv, dx)
                                ! In a uniform field there is no moment to conserve: kicks across it
                                if (size(surface%weight) == 0) dx = -x/v
                                do d = 1, p + 1
                                    associate (e0 => result%edge_x(j - 1), e1 => result%edge_x(j))
                                        call lagrange(node, d, 2*(x - e0)/(e1 - e0) - 1, across(d), &
                                            slope(d))
                                        slope(d) = slope(d)*2/(e1 - e0)
                                    end associate
                                end do
                                do c = 1, p + 1
                                    do d = 1, p + 1
                                        row = ((i - 1)*p + c - 1)*nx + (j - 1)*p + d
                                        along_g = dv*deriv(k, c)*2/hv*across(d) &
                                            + dx*value(k, c)*slope(d)
                                        gain(row) = gain(row) - coefficient*along_g*species%mass*v
                                        do a = 1, p + 1
                                            do b = 1, p + 1
                                                col = ((i - 1)*p + a - 1)*nx + (j - 1)*p + b
                                                along_f = dv*deriv(k, a)*2/hv*across(b) &
                                                    + dx*value(k, a)*slope(b)
                                                heat(2*band + 1 + row - col, col) = &
                                                    heat(2*band + 1 + row - col, col) &
                                                    + coefficient*along_f*along_g
                                            end do
                                        end do
                                    end do
                                end do
                            end do
                        end do
                    end do
                end do
            end do
            end do
            !$omp end parallel do
        end subroutine assemble_heating

        pure function tangent(wave, v) result(x)
            ! Lowest pitch of an ion that meets the resonance, (4), and that of an ion that turns on
            ! it, where the ions against the wave begin
            type(tail_wave_t), intent(in) :: wave
            real(dp), intent(in) :: v
            real(dp) :: x(2), kappa, y0
            x = 0
            if (size(surface%weight) == 0) return
            kappa = wave%parallel*v/wave%omega
            y0 = wave%harmonic*species%charge*IC_E*surface%lowest/(species%mass*wave%omega)
            x(2) = sqrt(max(0.0_dp, 1 - y0))
            if (abs(kappa) < 1) x(1) = sqrt(max(0.0_dp, 1 - 2*y0/(1 + sqrt(1 - kappa**2))))
        end function tangent

        subroutine steady(factor, absorbed)
            real(dp), intent(in) :: factor
            real(dp), intent(out) :: absorbed
            real(dp), allocatable :: b(:, :)
            integer :: info, col
            real(dp) :: scale
            matrix = collide + factor*heat
            ! The rows add up to zero, so that the first one is free for f(0) = 1
            do col = 1, band + 1
                matrix(2*band + 2 - col, col) = 0
            end do
            scale = maxval(abs(matrix))
            matrix(2*band + 1, 1) = scale
            allocate (b(n, 1), source=0.0_dp); b(1, 1) = scale
            if (.not. allocated(pivot)) allocate (pivot(n))
            call fortnum_dgbtrf(n, n, band, band, matrix, 3*band + 1, pivot, info)
            if (info == 0) call fortnum_dgbtrs('N', n, band, band, 1, matrix, 3*band + 1, pivot, b, n, info)
            result%status = info
            absorbed = 0
            if (info /= 0) return
            scale = density/dot_product(volume, b(:, 1))
            b = b*scale
            result%f = reshape(b, [nx, nv])
            result%collisional = matmul(b(:, 1), push)
            absorbed = factor*dot_product(gain, b(:, 1))
            result%energy = species%mass/2*dot_product(volume*reshape(spread(result%v**2, 1, nx), &
                [n]), b(:, 1))
            result%parallel = dot_product(along, b(:, 1))
            result%perpendicular = result%energy - result%parallel/2
            result%largest = maxval(abs(result%f(:, nv)))/result%f(1, 1)
        end subroutine steady

        subroutine differentiate(o)
            ! Derivative of the equations at the solution f, with the factors of its last step: the matrix
            ! is the same, the change of its coefficients times f goes to the right-hand side. The first
            ! row is f(0) = 1 of the scaled solution, and any multiple of f keeps it: the density fixes it
            type(tail_slopes_t), intent(out) :: o
            real(dp), allocatable :: change(:, :), direct(:, :), df(:, :), out(:, :), f(:)
            real(dp) :: dfactor
            integer :: info, k, s, rows, kinds
            kinds = size(backgrounds); rows = 4 + kinds
            f = reshape(result%f, [n])
            ! Columns: density, temperature and logarithm of every background, then the factor
            allocate (change(n, 3*kinds + 1), direct(kinds, 3*kinds), source=0.0_dp)
            call collisions_changed(f, change, direct)
            call band_times(heat, f, change(:, 3*kinds + 1))
            df = -change
            df(1, :) = 0
            call fortnum_dgbtrs('N', n, band, band, size(df, 2), matrix, 3*band + 1, pivot, df, n, info)
            if (info /= 0) then
                result%status = info
                return
            end if
            allocate (out(rows, 3*kinds + 1))
            do k = 1, size(df, 2)
                df(:, k) = df(:, k) - dot_product(volume, df(:, k))/density*f
                out(:, k) = moments(df(:, k))
                if (k <= 3*kinds) out(5:, k) = out(5:, k) + direct(:, k)
            end do
            allocate (o%density(rows), o%drive(rows), o%background(rows, kinds), o%temperature(rows, kinds), &
                o%logarithm(rows, kinds))
            ! Equations are linear in f: all but the factor grow with the density
            o%density = moments(f)/density
            o%drive = out(:, 3*kinds + 1)
            o%drive(4) = 1
            if (present(power)) then
                ! The factor follows from factor gain.f = power
                dfactor = 1/(dot_product(gain, f) + result%factor*dot_product(gain, df(:, 3*kinds + 1)))
                o%drive = o%drive*dfactor
                o%density = o%density - o%drive*power/density
            end if
            do k = 1, 3*kinds
                s = mod(k - 1, kinds) + 1
                if (present(power)) out(:, k) = out(:, k) - o%drive*result%factor*dot_product(gain, df(:, k))
                if (k <= kinds) o%background(:, s) = out(:, k)
                if (k > kinds .and. k <= 2*kinds) o%temperature(:, s) = out(:, k)
                if (k > 2*kinds) o%logarithm(:, s) = out(:, k)
            end do
        end subroutine differentiate

        function moments(g) result(m)
            ! Energy, pressures, nothing for the factor, power to the backgrounds: linear in f
            real(dp), intent(in) :: g(:)
            real(dp) :: m(4 + size(backgrounds))
            m(1) = species%mass/2*dot_product(volume*reshape(spread(result%v**2, 1, nx), [n]), g)
            m(2) = dot_product(along, g); m(3) = m(1) - m(2)/2; m(4) = 0
            m(5:) = matmul(g, push)
        end function moments

        subroutine band_times(a, f, y)
            real(dp), intent(in) :: a(:, :), f(:)
            real(dp), intent(out) :: y(:)
            integer :: col, low, high
            y = 0
            do col = 1, n
                low = max(1, col - band); high = min(n, col + band)
                y(low:high) = y(low:high) + a(2*band + 1 + low - col:2*band + 1 + high - col, col)*f(col)
            end do
        end subroutine band_times

        subroutine collisions_changed(f, change, direct)
            ! Collisions in the weak form of assemble on f, with the derivatives of the coefficients of one
            ! background in its density, temperature and logarithm. direct: of its power at this f
            real(dp), intent(in) :: f(:)
            real(dp), intent(out) :: change(:, :), direct(:, :)
            real(dp) :: z(size(y)), wz(size(y)), vz(size(y), p + 1), dz(size(y), p + 1), &
                g(3, size(y), grid%pitches), v, x, hv, hx, weight, &
                thermal, ratio, gamma, e, rate(3, size(backgrounds), 3), nodes(p + 1, p + 1), f_0, f_v, f_x, flux(2), &
                unused(3)
            integer :: i, j, k, l, b, c, d, s, q, row, kinds
            kinds = size(backgrounds)
            z = (3*y - y**3)/2; wz = w*1.5_dp*(1 - y**2)
            do l = 1, size(y)
                do b = 1, p + 1
                    call lagrange(node, b, z(l), vz(l, b), dz(l, b))
                end do
                do j = 1, grid%pitches
                    g(:, l, j) = tail_weights(surface, at(result%edge_x(j - 1), result%edge_x(j), z(l)))
                end do
            end do
            change = 0; direct = 0
            do i = 1, grid%speeds
                hv = result%edge_v(i) - result%edge_v(i - 1)
                do k = 1, size(y)
                    v = at(result%edge_v(i - 1), result%edge_v(i), y(k))
                    do s = 1, kinds
                        associate (o => backgrounds(s))
                            gamma = o%density*(species%charge*o%species%charge)**2*IC_E**4 &
                                *o%logarithm/(4*pi*(IC_EPS0*species%mass)**2)
                            thermal = sqrt(2*o%temperature*IC_E/o%species%mass); ratio = species%mass/o%species%mass
                            e = erf(v/thermal)
                            call ic_collision(gamma, v, thermal, ratio, e, unused(1), unused(2), unused(3))
                            rate(:, s, 1) = unused/o%density
                            rate(:, s, 3) = unused/o%logarithm
                            call ic_collision_jvp(gamma, v, thermal, ratio, e, 0.0_dp, 0.0_dp, &
                                thermal/(2*o%temperature), 0.0_dp, -exp(-(v/thermal)**2)*v &
                                /(sqrt(pi)*thermal*o%temperature), rate(1, s, 2), rate(2, s, 2), rate(3, s, 2))
                        end associate
                    end do
                    do j = 1, grid%pitches
                        hx = result%edge_x(j) - result%edge_x(j - 1)
                        do c = 1, p + 1
                            row = ((i - 1)*p + c - 1)*nx + (j - 1)*p
                            nodes(:, c) = f(row + 1:row + p + 1)
                        end do
                        do l = 1, size(y)
                            x = at(result%edge_x(j - 1), result%edge_x(j), z(l))
                            weight = 4*pi*w(k)*wz(l)*hv*hx/4
                            f_0 = dot_product(vz(l, :), matmul(nodes, value(k, :)))
                            f_v = dot_product(vz(l, :), matmul(nodes, deriv(k, :)))*2/hv
                            f_x = dot_product(dz(l, :), matmul(nodes, value(k, :)))*2/hx
                            do q = 1, 3
                                do s = 1, kinds
                                    flux = weight*[v**2*g(1, l, j)*(rate(1, s, q)*f_v + rate(2, s, q)*f_0), &
                                        rate(3, s, q)*(1 - x**2)*g(2, l, j)*f_x]
                                    direct(s, (q - 1)*kinds + s) = direct(s, (q - 1)*kinds + s) + flux(1)*species%mass*v
                                    do c = 1, p + 1
                                        do d = 1, p + 1
                                            row = ((i - 1)*p + c - 1)*nx + (j - 1)*p + d
                                            change(row, (q - 1)*kinds + s) = change(row, (q - 1)*kinds + s) &
                                                + flux(1)*deriv(k, c)*2/hv*vz(l, d) + flux(2)*value(k, c)*dz(l, d)*2/hx
                                        end do
                                    end do
                                end do
                            end do
                        end do
                    end do
                end do
            end do
        end subroutine collisions_changed
    end subroutine tail_solve

    elemental real(dp) function at(a, b, y)
        real(dp), intent(in) :: a, b, y
        at = a + (b - a)*(1 + y)/2
    end function at

    subroutine lobatto(p, node, y, w, value, deriv)
        !! Nodes of Gauss and Lobatto on [-1, 1], and at p + 3 points of Gauss the polynomials that
        !! are 1 at one node, with their derivatives
        integer, intent(in) :: p
        real(dp), allocatable, intent(out) :: node(:), y(:), w(:), value(:, :), deriv(:, :)
        real(dp) :: ends(p + 1)
        integer :: i, k
        allocate (node(p + 1), y(p + 3), w(p + 3), value(p + 3, p + 1), deriv(p + 3, p + 1))
        call gauss_legendre(p + 3, y, w)
        call gauss_lobatto_legendre(p + 1, node, ends)
        do i = 1, p + 3
            do k = 1, p + 1
                call lagrange(node, k, y(i), value(i, k), deriv(i, k))
            end do
        end do
    end subroutine lobatto

    pure subroutine lagrange(node, k, y, value, deriv)
        real(dp), intent(in) :: node(:), y
        integer, intent(in) :: k
        real(dp), intent(out) :: value, deriv
        real(dp) :: factor, sum
        integer :: i, j
        value = 1; deriv = 0
        do i = 1, size(node)
            if (i == k) cycle
            value = value*(y - node(i))/(node(k) - node(i))
            sum = 1/(node(k) - node(i))
            do j = 1, size(node)
                if (j == k .or. j == i) cycle
                factor = (y - node(j))/(node(k) - node(j))
                sum = sum*factor
            end do
            deriv = deriv + sum
        end do
    end subroutine lagrange

    pure real(dp) function tail_value(r, v, x) result(f)
        !! f at the speed v [m/s] and the pitch x, zero beyond the mesh
        type(tail_result_t), intent(in) :: r
        real(dp), intent(in) :: v, x
        real(dp) :: node(r%degree + 1), a(r%degree + 1), b(r%degree + 1), slope
        integer :: i, j, k, p
        f = 0; p = r%degree
        if (v > r%edge_v(ubound(r%edge_v, 1))) return
        i = min(max(1, count(r%edge_v <= v)), ubound(r%edge_v, 1))
        j = min(max(1, count(r%edge_x <= x)), ubound(r%edge_x, 1))
        node = r%v((i - 1)*p + 1:i*p + 1)
        do k = 1, p + 1
            call lagrange(node, k, v, a(k), slope)
        end do
        node = r%x((j - 1)*p + 1:j*p + 1)
        do k = 1, p + 1
            call lagrange(node, k, x, b(k), slope)
        end do
        f = dot_product(b, matmul(r%f((j - 1)*p + 1:j*p + 1, (i - 1)*p + 1:i*p + 1), a))
    end function tail_value
end module milca_ic_tail
