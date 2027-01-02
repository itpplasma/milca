module milca_neutral_beam
    ! Deposition of a neutral beam along straight lines through nested flux surfaces and the steady
    ! slowing down of its ions on the surface of their birth: power to electrons and ions, pressure,
    ! driven current and torque (docs/neutral-beams.md, equation numbers from there).
    ! Units: density 10^20 m^-3, temperature and energies keV, particles 10^20, power MW, energy MJ,
    ! lengths m, field T, current A, torque N m.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_legendre
    use milca_beam_fusion, only: fast_rule_t, fast_rule, fast_target, fast_yield, fast_yield_t
    use milca_beam_source, only: beam_grid_t, grid_lines, line_on_wall
    use milca_beam_stopping, only: beam_stopping_t, beam_cross_section
    use milca_bootstrap_current, only: bootstrap_surface_t, bootstrap_chart_surfaces, &
        bootstrap_collisionality
    use milca_coulomb_logarithm, only: coulomb_electron, coulomb_fast
    use milca_fast_ions, only: fast_ion_profiles_t, fast_ion_profiles, LOSS_SHINE, LOSS_BESIDE
    use milca_edge_targets, only: edge_mesh_t
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t, flux_field
    use milca_fusion_channels, only: channels, isotope_mass, TRITIUM
    use milca_flux_label, only: flux_label_build
    use milca_flux_line, only: flux_space_t, line_plasma_t, line_integral, line_spread, &
        line_bundle
    use milca_neutral_beam_leaves, only: beam_slowing, beam_slowing_jvp, beam_partition, &
        beam_partition_jvp, beam_moments, beam_moments_jvp, beam_outputs, beam_outputs_jvp, &
        beam_shield, beam_shield_jvp
    use milca_bootstrap_leaves, only: bootstrap_l31, bootstrap_l31_jvp
    use milca_profile_geometry, only: shell_volumes
    implicit none
    private
    public :: beam_t, beam_plasma_t, beam_space_t, beam_line_t, beam_result_t, beam_slowing_t
    public :: beam_space_build, beam_lines, beam_walls, beam_heat, beam_slow, beam_speed, beam_profiles, beam_births, beam_shielding

    real(dp), parameter :: dalton = 1.66053906892e-27_dp, elementary = 1.602176634e-19_dp
    real(dp), parameter :: electron = 9.1093837015e-31_dp, eps0 = 8.8541878128e-12_dp
    real(dp), parameter :: pi = acos(-1.0_dp)
    !> MJ for 10^20 particles of 1 keV, charge [C] of 10^20 ions
    real(dp), parameter :: unit_energy = elementary*1.0e17_dp, unit_charge = elementary*1.0e20_dp
    !> Slowing-down time (6) [s] of ions of 1 u at 10^20 m^-3, 1 keV and a logarithm of 1
    real(dp), parameter :: unit_time = 3*(2*pi)**1.5_dp*eps0**2*dalton &
        *(1.0e3_dp*elementary)**1.5_dp/(sqrt(electron)*elementary**4*1.0e20_dp)

    !> Inputs of the derivatives: logarithms of factors of the density and of the temperature, Zeff,
    !> logarithms of the energy of the beam and of a factor of the stopping cross section
    integer, parameter, public :: beam_inputs = 5
    !> Outputs in every shell: births [10^20/s], power to electrons and ions [MW], parallel and
    !> perpendicular pressure times the volume [MJ], fast ions [10^20], current of the fast ions
    !> and with the electrons [A], torque [N m]
    integer, parameter, public :: BEAM_BIRTH = 1, BEAM_ELECTRONS = 2, BEAM_IONS = 3, &
        BEAM_PARALLEL = 4, BEAM_PERPENDICULAR = 5, BEAM_FAST = 6, BEAM_UNSHIELDED = 7, &
        BEAM_CURRENT = 8, BEAM_TORQUE = 9, BEAM_QUANTITIES = 9

    !> Gaussian beam of hydrogen atoms (line_bundle), or the lines of a grid, with the shares of the power in the energies E,
    !> E/2 and E/3
    type :: beam_t
        real(dp) :: energy = 0, mass = 2.014_dp, power = 0
        real(dp) :: share(3) = [1.0_dp, 0.0_dp, 0.0_dp]
        real(dp) :: position(3) = 0, direction(3) = [1.0_dp, 0.0_dp, 0.0_dp]
        real(dp) :: radius = 0, focus = 0
        integer :: rings = 1, spokes = 1
        type(beam_grid_t) :: grid
    end type beam_t

    !> Hydrogen ions of the mass ion and one impurity, that of stopping
    type, extends(line_plasma_t) :: beam_plasma_t
        real(dp) :: zeff = 1, ion = 2.014_dp
        type(beam_stopping_t) :: stopping
    end type beam_plasma_t

    !> Equal shells of the label rho, the root of the toroidal flux
    type, extends(flux_space_t) :: beam_space_t
        real(dp) :: unit = 1 !! field [T] of the chart
        real(dp), allocatable :: volume(:), flux(:) !! flux [T m^2] along phi through the shell
        type(bootstrap_surface_t), allocatable :: surface(:) !! at the centres of the shells
    end type beam_space_t

    !> A line, and its passages through the plasma, each at the same odd number of equidistant points.
    !> beam_lines gives the first one, beam_walls those that follow in front of the wall
    type :: beam_line_t
        real(dp) :: weight = 0, lever = 0 !! radius of tangency, positive along phi
        real(dp), allocatable :: step(:) !! of each passage
        logical :: inside = .false.
        real(dp) :: along(3) = 0, origin(3) = 0 !! at the launcher
        integer :: triangle = 0 !! of the wall, 0: none
        real(dp) :: wall = 0 !! its distance from origin
        real(dp) :: stopped = huge(1.0_dp) !! distance of a frame that stops it (milca_beam_duct)
        !> Distance from origin of each point, label, v . B/(v B) and field
        real(dp), allocatable :: way(:), label(:), pitch(:), field(:)
    end type beam_line_t

    type :: beam_slowing_t
        !> Slowing-down time [s], speed over the critical speed, pitch-angle scattering (9), share of
        !> the energy to the ions (10), life over tau, moments (11) and (12)
        real(dp) :: tau = 0, x = 0, kappa = 0, share = 0, rest = 0, flow = 0, skew = 0
        real(dp), dimension(beam_inputs) :: dtau = 0, dx = 0, dkappa = 0, dshare = 0, drest = 0, &
            dflow = 0, dskew = 0
    end type beam_slowing_t

    type :: beam_result_t
        !> Shares of the power that cross the plasma and that miss it
        real(dp) :: shine = 0, missed = 0
        !> Atoms that cross the plasma [10^20/s]
        real(dp) :: crossed = 0
        real(dp) :: dshine(beam_inputs) = 0
        !> Share of the ions born on trapped orbits, current [A] without them, mean of v . B/(v B)
        real(dp) :: trapped = 0, passing = 0, pitch = 0
        !> Power [MW] of 3 T/2 per ion, which the ions keep and the powers contain
        real(dp) :: thermal = 0
        real(dp), allocatable :: shell(:, :), derivative(:, :, :) !! (output, shell, input)
        !> Reactions with one target ion per volume, by channel and shell [10^20 m^3/s]
        real(dp), allocatable :: yield(:, :)
        !> Share of the power of the beam that is left on a line behind the plasma and its
        !> derivatives: (0:beam_inputs, line)
        real(dp), allocatable :: behind(:, :)
    end type beam_result_t
contains
    elemental real(dp) function beam_speed(energy, mass)
        !! [m/s] at the energy [keV] and mass [u]
        real(dp), intent(in) :: energy, mass
        beam_speed = sqrt(2.0e3_dp*elementary*energy/(mass*dalton))
    end function beam_speed

    subroutine beam_space_build(eq, nfp, unit, shells, space, status, axisymmetric)
        !! eq has to outlive space, its label is the root of the toroidal flux.
        class(flux_equilibrium_t), intent(in), target :: eq
        integer, intent(in) :: nfp, shells
        real(dp), intent(in) :: unit
        type(beam_space_t), intent(out) :: space
        integer, intent(out) :: status
        logical, intent(in), optional :: axisymmetric
        type(flux_point_t) :: p
        integer :: k
        if (present(axisymmetric)) space%axisymmetric = axisymmetric
        call flux_label_build(eq, nfp, space%label, space%axisymmetric)
        space%unit = unit
        space%volume = shell_volumes(eq, nfp, [(k/real(shells, dp), k=0, shells)])
        call bootstrap_chart_surfaces(eq, nfp, unit, [((k - 0.5_dp)/shells, k=1, shells)], 64, &
            merge(1, 32, space%axisymmetric), space%surface, status)
        if (status /= 0) return
        call eq%evaluate(0.5_dp, 0.0_dp, 0.0_dp, p)
        associate (b => flux_field(p))
            space%flux = sign(2*pi, unit*(p%x(1)*b(2) - p%x(2)*b(1)))*abs(space%surface%psi_s) &
                *[((2*k - 1)/real(shells, dp)**2, k=1, shells)]
        end associate
    end subroutine beam_space_build

    subroutine beam_lines(space, beam, n, lines)
        !! The lines of the beam with 2 n + 1 points each
        type(beam_space_t), intent(in) :: space
        type(beam_t), intent(in) :: beam
        integer, intent(in) :: n
        type(beam_line_t), allocatable, intent(out) :: lines(:)
        real(dp), allocatable :: weight(:), x0(:, :), d0(:, :)
        real(dp) :: along(3), enter, leave
        integer :: k, status
        if (beam%grid%lines > 0) then
            call grid_lines(beam%grid, beam%position, beam%direction, weight, x0, d0, status)
            if (status /= 0) error stop 'beam_lines: seed'
        else
            call line_bundle(beam%position, beam%direction, beam%radius, beam%focus, beam%rings, &
                beam%spokes, weight, x0, d0)
        end if
        allocate (lines(size(weight)))
        !$omp parallel do default(none) schedule(dynamic) shared(space, n, lines, weight, x0, d0) &
        !$omp private(along, enter, leave, status)
        do k = 1, size(lines)
            lines(k)%weight = weight(k); lines(k)%origin = x0(:, k)
            lines(k)%along = d0(:, k)/norm2(d0(:, k))
            call space%chord(x0(:, k), x0(:, k) + d0(:, k), along, enter, leave, status)
            if (status /= 0) cycle
            lines(k)%inside = .true.
            lines(k)%lever = x0(1, k)*along(2) - x0(2, k)*along(1)
            allocate (lines(k)%step(0), lines(k)%way(0:-1), lines(k)%label(0:-1), &
                lines(k)%pitch(0:-1), lines(k)%field(0:-1))
            call add_passage(space, enter, leave, n, lines(k))
        end do
        !$omp end parallel do
    end subroutine beam_lines

    subroutine add_passage(space, enter, leave, n, line)
        !! The way from enter to leave through the plasma at 2 n + 1 points
        type(beam_space_t), intent(in) :: space
        real(dp), intent(in) :: enter, leave
        integer, intent(in) :: n
        type(beam_line_t), intent(inout) :: line
        real(dp) :: way(0:2*n), label(0:2*n), pitch(0:2*n), field(0:2*n), u(3), b(3), miss, step
        type(flux_point_t) :: p
        integer :: i, last
        step = (leave - enter)/(2*n)
        do i = 0, 2*n
            way(i) = enter + i*step
            call space%find(line%origin + way(i)*line%along, u, p, miss)
            b = space%unit*flux_field(p)
            label(i) = u(1); field(i) = norm2(b)
            pitch(i) = dot_product(b, line%along)/field(i)
        end do
        last = size(line%way) + 2*n
        line%step = [line%step, step]
        call append(line%way, way); call append(line%label, label)
        call append(line%pitch, pitch); call append(line%field, field)
    contains
        subroutine append(all, more)
            real(dp), allocatable, intent(inout) :: all(:)
            real(dp), intent(in) :: more(0:)
            real(dp), allocatable :: both(:)
            allocate (both(0:last))
            both(:last - size(more)) = all; both(last - size(more) + 1:) = more
            call move_alloc(both, all)
        end subroutine append
    end subroutine add_passage

    pure subroutine line_depth(line, rate, depth)
        !! Integral of rate along the line, which is 0 between the passages
        type(beam_line_t), intent(in) :: line
        real(dp), intent(in) :: rate(0:)
        real(dp), intent(out) :: depth(0:)
        integer :: k, m, first
        m = size(line%label)/size(line%step)
        do k = 1, size(line%step)
            first = (k - 1)*m
            call line_integral(rate(first:first + m - 1), line%step(k), depth(first:first + m - 1))
            if (k > 1) depth(first:first + m - 1) = depth(first:first + m - 1) + depth(first - 1)
        end do
    end subroutine line_depth

    subroutine beam_walls(space, mesh, port, lines, status)
        !! Finds the triangle that each line meets beyond port (line_on_wall), and the passages
        !! through the plasma after the first one. What
        !! stands in front of the plasma takes the line out of it. status: number of lines on
        !! which the plasma begins before port or reaches beyond the wall
        type(beam_space_t), intent(in) :: space
        type(edge_mesh_t), intent(in) :: mesh
        real(dp), intent(in) :: port
        type(beam_line_t), intent(inout) :: lines(:)
        integer, intent(out) :: status
        real(dp) :: enter, leave, along(3), from(3), ahead
        integer :: k, none
        status = 0
        !$omp parallel do private(enter, leave, along, from, ahead, none) reduction(+:status) &
        !$omp schedule(dynamic)
        do k = 1, size(lines)
            associate (o => lines(k))
                call line_on_wall(mesh, o%origin, o%along, port, o%wall, o%triangle)
                if (.not. o%inside) cycle
                enter = o%way(0); leave = o%way(ubound(o%way, 1))
                if (o%wall <= enter) then
                    o%inside = .false.
                else if (enter < port .or. o%wall < leave) then
                    status = status + 1
                else
                    do
                        ! off the edge by more than the tolerance of chord
                        ahead = leave + 1.0e-6_dp*space%label%size
                        from = o%origin + ahead*o%along
                        call space%chord(from, from + o%along, along, enter, leave, none)
                        enter = enter + ahead; leave = leave + ahead
                        if (none /= 0 .or. o%triangle > 0 .and. enter >= o%wall) exit
                        if (o%triangle > 0 .and. leave > o%wall) status = status + 1
                        call add_passage(space, enter, leave, ubound(o%label, 1)/(2*size(o%step)), o)
                    end do
                end if
            end associate
        end do
        !$omp end parallel do
    end subroutine beam_walls

    pure subroutine beam_slow(plasma, energy, mass, n, t, slow)
        !! (6) to (12) for ions born at the energy
        type(beam_plasma_t), intent(in) :: plasma
        real(dp), intent(in) :: energy, mass, n, t
        type(beam_slowing_t), intent(out) :: slow
        integer, parameter :: nodes = 24
        real(dp), parameter :: dn(beam_inputs) = [1, 0, 0, 0, 0], dt(beam_inputs) = [0, 1, 0, 0, 0]
        real(dp), parameter :: dz(beam_inputs) = [0, 0, 1, 0, 0], de(beam_inputs) = [0, 0, 0, 1, 0]
        real(dp) :: y(nodes), w(nodes), z, me, a, b
        real(dp), dimension(beam_inputs) :: le, li, lz, dle, dli, dlz, da, db
        integer :: i
        z = plasma%stopping%charge; me = electron/dalton
        associate (n1 => n*1.0e20_dp, t1 => t*1.0e3_dp, e1 => energy*1.0e3_dp)
            call coulomb_electron(n1, t1, le, n1*dn, t1*dt, dle)
            call coulomb_fast(n1, t1, e1, mass, 1.0_dp, plasma%ion, li, n1*dn, t1*dt, e1*de, dli)
            call coulomb_fast(n1, t1, e1, mass, z, 2*z, lz, n1*dn, t1*dt, e1*de, dlz)
        end associate
        call beam_slowing(n, t, plasma%zeff, energy, mass, plasma%ion, z, le(1), li(1), lz(1), me, &
            unit_time, slow%tau, slow%x, slow%kappa)
        call beam_slowing_jvp(n, t, plasma%zeff, energy, mass, plasma%ion, z, le(1), li(1), lz(1), me, &
            unit_time, n*dn, t*dt, dz, energy*de, 0.0_dp, 0.0_dp, 0.0_dp, dle, dli, dlz, &
            0.0_dp, 0.0_dp, slow%dtau, slow%dx, slow%dkappa)
        call beam_partition(slow%x, slow%share, slow%rest)
        call beam_partition_jvp(slow%x, slow%dx, slow%dshare, slow%drest)
        call gauss_legendre(nodes, y, w)
        do i = 1, nodes
            y(i) = (1 + y(i))/2
            call beam_moments(y(i), slow%x, slow%kappa, a, b)
            call beam_moments_jvp(y(i), slow%x, slow%kappa, 0.0_dp, slow%dx, slow%dkappa, da, db)
            slow%flow = slow%flow + w(i)/2*a; slow%skew = slow%skew + w(i)/2*b
            slow%dflow = slow%dflow + w(i)/2*da; slow%dskew = slow%dskew + w(i)/2*db
        end do
    end subroutine beam_slow

    subroutine beam_heat(space, lines, beam, plasma, result)
        type(beam_space_t), intent(in) :: space
        type(beam_line_t), intent(in) :: lines(:)
        type(beam_t), intent(in) :: beam
        type(beam_plasma_t), intent(in) :: plasma
        type(beam_result_t), intent(out) :: result
        !> Births, their sums of the pitch, of its second Legendre polynomial, of the pitch on
        !> passing orbits, of the lever arm, and the births on trapped orbits
        integer, parameter :: moments = 6
        real(dp) :: born(moments, size(space%volume), 0:beam_inputs)
        real(dp), allocatable :: left(:, :)
        real(dp) :: crossed(0:beam_inputs), rate, energy, share, atoms(3)
        type(fast_rule_t) :: rule
        integer :: j, k
        allocate (left(0:beam_inputs, size(lines)))
        allocate (result%shell(BEAM_QUANTITIES, size(space%volume)), source=0.0_dp)
        allocate (result%derivative(BEAM_QUANTITIES, size(space%volume), beam_inputs), &
            source=0.0_dp)
        allocate (result%behind(0:beam_inputs, size(lines)), source=0.0_dp)
        allocate (result%yield(channels, size(space%volume)), source=0.0_dp)
        rule = fast_rule()
        do k = 1, size(lines)
            if (lines(k)%inside) cycle
            result%missed = result%missed + lines(k)%weight
            result%behind(0, k) = lines(k)%weight
        end do
        atoms = 0
        do j = 1, 3
            if (.not. beam%share(j) > 0) cycle
            energy = beam%energy/j; share = beam%share(j)
            born = 0; left = 0
            !$omp parallel do default(none) shared(space, lines, beam, plasma, energy, left) &
            !$omp reduction(+:born)
            do k = 1, size(lines)
                if (lines(k)%inside .and. lines(k)%weight > 0) &
                    call attenuate(space, lines(k), plasma, energy, beam%mass, born, left(:, k))
            end do
            !$omp end parallel do
            result%behind = result%behind + share*left
            crossed = sum(left, 2)
            result%shine = result%shine + share*crossed(0)
            result%dshine = result%dshine + share*crossed(1:)
            rate = beam%power*share/(energy*unit_energy)
            result%crossed = result%crossed + rate*crossed(0)
            born = rate*born
            atoms = atoms + sum(born([1, 2, 6], :, 0), 2)
            ! The power is given and the rate falls with the energy
            born(:, :, 4) = born(:, :, 4) - born(:, :, 0)
            do k = 1, size(space%volume)
                call relax(space, k, plasma, energy, beam%mass, born(:, k, :), &
                    result%shell(:, k), result%derivative(:, k, :), result%passing, &
                    result%thermal)
                call fuse(rule, (k - 0.5_dp)/size(space%volume), plasma, energy, beam%mass, born(1, k, 0), &
                    result%yield(:, k))
            end do
        end do
        if (.not. atoms(1) > 0) return
        result%pitch = atoms(2)/atoms(1); result%trapped = atoms(3)/atoms(1)
    end subroutine beam_heat

    subroutine beam_births(space, lines, beam, plasma, n, x, v, weight, status)
        !! n births of ions with nearly the same power: place [m], velocity [m/s] and ions per second. They
        !! are equally spaced in the power deposited along one line after the other, in every
        !! energy, so that their sums converge faster than random ones. status /= 0: no births, or too few for
        !! all energies
        type(beam_space_t), intent(in) :: space
        type(beam_line_t), intent(in) :: lines(:)
        type(beam_t), intent(in) :: beam
        type(beam_plasma_t), intent(in) :: plasma
        integer, intent(in) :: n
        real(dp), allocatable, intent(out) :: x(:, :), v(:, :), weight(:)
        integer, intent(out) :: status
        real(dp), allocatable :: sum_to(:), depth(:), rate(:)
        real(dp) :: total, target, energy, dens, temp, sigma, d(4), low, high, part, of_energy
        integer :: i, j, k, m, points, start, last, of(n)
        points = 0
        do k = 1, size(lines)
            if (lines(k)%inside) points = max(points, ubound(lines(k)%label, 1))
        end do
        status = 1
        if (points < 1 .or. n < 1) return
        ! power absorbed up to each point, points after lines after energies
        allocate (sum_to(0:3*size(lines)*points), source=0.0_dp)
        allocate (depth(0:points), rate(0:points))
        do j = 1, 3
            energy = beam%energy/j
            do k = 1, size(lines)
                start = ((j - 1)*size(lines) + k - 1)*points
                sum_to(start + 1:start + points) = sum_to(start)
                if (.not. (lines(k)%inside .and. beam%share(j) > 0 .and. lines(k)%weight > 0)) cycle
                last = ubound(lines(k)%label, 1)
                do i = 0, last
                    call plasma%at(lines(k)%label(i), dens, temp)
                    call beam_cross_section(plasma%stopping, energy/beam%mass, dens, temp, &
                        plasma%zeff, sigma, d)
                    rate(i) = dens*sigma
                end do
                call line_depth(lines(k), rate(:last), depth(:last))
                depth(last:) = depth(last)
                sum_to(start + 1:start + points) = sum_to(start) + beam%share(j)*lines(k)%weight &
                    *(1 - exp(-depth(1:)))
            end do
        end do
        total = sum_to(ubound(sum_to, 1))
        if (.not. total > 0) return
        allocate (x(3, n), v(3, n), weight(n))
        m = 0
        do i = 1, n
            target = (i - 0.5_dp)/n*total
            do while (sum_to(m + 1) < target)
                m = m + 1
            end do
            j = 1 + m/(size(lines)*points)
            k = 1 + mod(m/points, size(lines))
            low = sum_to(m); high = sum_to(m + 1)
            part = (target - low)/(high - low)
            associate (o => lines(k), at => mod(m, points))
                x(:, i) = o%origin + ((1 - part)*o%way(at) + part*o%way(at + 1))*o%along
            end associate
            v(:, i) = beam_speed(beam%energy/j, beam%mass)*lines(k)%along
            of(i) = j
        end do
        ! power and number of every energy are exact, the births of one energy share its power
        do j = 1, 3
            of_energy = sum_to(j*size(lines)*points) - sum_to((j - 1)*size(lines)*points)
            if (.not. of_energy > 0) cycle
            if (count(of == j) == 0) return
            where (of == j) weight = beam%power*of_energy/count(of == j) &
                /(beam%energy/j*unit_energy)*1.0e20_dp
        end do
        status = 0
    end subroutine beam_births

    real(dp) function beam_shielding(space, k, plasma, charge) result(shield)
        !! Share (16) of the current of fast ions of the charge number in the shell k that the
        !! electrons leave
        type(beam_space_t), intent(in) :: space
        integer, intent(in) :: k
        type(beam_plasma_t), intent(in) :: plasma
        real(dp), intent(in) :: charge
        real(dp) :: n, t, nue, qr, l31
        call plasma%at((k - 0.5_dp)/size(space%volume), n, t)
        call bootstrap_collisionality(space%surface(k), 0.0_dp, n*1.0e20_dp, t*1.0e3_dp, &
            plasma%zeff, nue, qr)
        call bootstrap_l31(space%surface(k)%trapped, nue, plasma%zeff, &
            sqrt(max(plasma%zeff - 1, 0.0_dp)), l31)
        call beam_shield(charge, plasma%zeff, l31, shield)
    end function beam_shielding

    type(fast_ion_profiles_t) function beam_profiles(space, beam, plasma, result) result(o)
        !! The steady slowing down without orbits as profiles for the transport. The ions of (13)
        !! receive the energy 3 T/2 with which an ion joins the plasma, here it is separate.
        type(beam_space_t), intent(in) :: space
        type(beam_t), intent(in) :: beam
        type(beam_plasma_t), intent(in) :: plasma
        type(beam_result_t), intent(in) :: result
        real(dp) :: n, t
        integer :: k, shells
        shells = size(space%volume)
        o = fast_ion_profiles([(k/real(shells, dp), k=0, shells)], space%volume)
        o%power = beam%power*1.0e6_dp
        o%source = beam%power*sum(beam%share*[1, 2, 3])/(beam%energy*unit_energy)*1.0e20_dp
        o%lost([LOSS_SHINE, LOSS_BESIDE]) = o%power*[result%shine, result%missed]
        o%escaped(LOSS_SHINE) = result%crossed*1.0e20_dp
        o%escaped(LOSS_BESIDE) = o%source*result%missed
        do k = 1, shells
            call plasma%at((k - 0.5_dp)/shells, n, t)
            associate (s => result%shell(:, k), v => space%volume(k))
                o%particles(k) = s(BEAM_BIRTH)*1.0e20_dp/v
                o%thermal(k) = 1.5_dp*t*unit_energy*s(BEAM_BIRTH)*1.0e6_dp/v
                o%electrons(k) = s(BEAM_ELECTRONS)*1.0e6_dp/v
                o%ions(k) = s(BEAM_IONS)*1.0e6_dp/v - o%thermal(k)
                o%parallel(k) = s(BEAM_PARALLEL)*1.0e6_dp/v
                o%perpendicular(k) = s(BEAM_PERPENDICULAR)*1.0e6_dp/v
                o%density(k) = s(BEAM_FAST)*1.0e20_dp/v
                o%unshielded(k) = s(BEAM_UNSHIELDED)*sqrt(space%surface(k)%b2)/space%flux(k)
                o%current(k) = s(BEAM_CURRENT)*sqrt(space%surface(k)%b2)/space%flux(k)
                ! The fast ions have taken the place of thermal ones
                associate (z => plasma%stopping%charge)
                    o%reactions(:, k) = result%yield(:, k)*1.0e40_dp/v &
                        *max(n*(z - plasma%zeff)/(z - 1) - s(BEAM_FAST)/v, 0.0_dp)
                end associate
            end associate
        end do
        o%mass = beam%mass; o%charge = 1; o%charges = o%density
    end function beam_profiles

    pure subroutine attenuate(space, line, plasma, energy, mass, born, through)
        !! (1), (4), (5): adds the births of a beam of one atom, and what crosses the plasma, with
        !! their derivatives
        type(beam_space_t), intent(in) :: space
        type(beam_line_t), intent(in) :: line
        type(beam_plasma_t), intent(in) :: plasma
        real(dp), intent(in) :: energy, mass
        real(dp), intent(inout) :: born(:, :, 0:), through(0:)
        real(dp) :: rate(0:ubound(line%label, 1), 0:beam_inputs)
        real(dp) :: depth(0:ubound(line%label, 1), 0:beam_inputs)
        real(dp) :: atoms(0:ubound(line%label, 1), 0:beam_inputs)
        real(dp) :: left(0:ubound(line%label, 1)), value(0:ubound(line%label, 1), size(born, 1))
        real(dp) :: n, t, sigma, d(4), shells(size(born, 2)), lost
        integer :: i, k, m, last, s
        last = ubound(line%label, 1); s = size(born, 2)
        do i = 0, last
            call plasma%at(line%label(i), n, t)
            call beam_cross_section(plasma%stopping, energy/mass, n, t, plasma%zeff, sigma, d)
            rate(i, 0) = n*sigma
            rate(i, 1:) = n*[sigma + d(2), d(3), d(4), d(1), sigma]
            associate (xi => line%pitch(i), &
                top => space%surface(min(s, 1 + int(line%label(i)*s)))%top)
                value(i, :) = [1.0_dp, xi, 1.5_dp*xi**2 - 0.5_dp, xi, line%lever, 0.0_dp]
                if (xi**2 < 1 - line%field(i)/top) value(i, [4, 6]) = [0.0_dp, 1.0_dp]
            end associate
        end do
        do k = 0, beam_inputs
            call line_depth(line, rate(:, k), depth(:, k))
        end do
        atoms(:, 0) = line%weight*exp(-depth(:, 0))
        do k = 1, beam_inputs
            atoms(:, k) = -atoms(:, 0)*depth(:, k)
        end do
        do k = 0, beam_inputs
            do m = 1, size(born, 1)
                left(0) = 0
                do i = 1, last
                    left(i) = left(i - 1) - (atoms(i - 1, k) - atoms(i, k)) &
                        *(value(i - 1, m) + value(i, m))/2
                end do
                call line_spread(line%label, left, shells, lost)
                born(m, :, k) = born(m, :, k) + shells
            end do
            through(k) = through(k) + atoms(last, k)
        end do
    end subroutine attenuate

    pure subroutine fuse(rule, rho, plasma, energy, mass, born, yield)
        !! Adds the reactions of the births born [10^20/s] while they slow down, (3) of docs/beam-fusion.md
        type(fast_rule_t), intent(in) :: rule
        type(beam_plasma_t), intent(in) :: plasma
        real(dp), intent(in) :: rho, energy, mass, born
        real(dp), intent(inout) :: yield(:)
        type(beam_slowing_t) :: slow
        type(fast_yield_t) :: y
        real(dp) :: n, t
        integer :: k, fast, target
        fast = hydrogen_isotope(mass); target = hydrogen_isotope(plasma%ion)
        if (min(fast, target) == 0) return
        call plasma%at(rho, n, t)
        call beam_slow(plasma, energy, mass, n, t, slow)
        call fast_yield(rule, fast, [(fast_target(k, fast) == target, k=1, channels)], energy, t, &
            energy/slow%x**2, y)
        yield = yield + born*slow%tau*y%rate
    end subroutine fuse

    pure integer function hydrogen_isotope(mass) result(k)
        !! 0 for a mixture, whose shares the plasma of the beam does not know
        real(dp), intent(in) :: mass
        k = minloc(abs(isotope_mass(:TRITIUM) - mass), 1)
        if (abs(isotope_mass(k) - mass) > 0.05_dp) k = 0
    end function hydrogen_isotope

    pure subroutine relax(space, k, plasma, energy, mass, born, shell, derivative, &
            passing, thermal)
        !! (13) to (18): adds the outputs of the births in the shell k
        type(beam_space_t), intent(in) :: space
        integer, intent(in) :: k
        type(beam_plasma_t), intent(in) :: plasma
        real(dp), intent(in) :: energy, mass, born(:, 0:)
        real(dp), intent(inout) :: shell(:), derivative(:, :), passing, thermal
        type(beam_slowing_t) :: slow
        real(dp) :: n, t, nue, qr, l31, shield, root, v, e, area, momentum, out(6)
        real(dp), dimension(beam_inputs) :: le, dnue, dle, dl31, dshield, dv, de
        real(dp) :: dout(6, beam_inputs)
        call plasma%at((k - 0.5_dp)/size(space%volume), n, t)
        call beam_slow(plasma, energy, mass, n, t, slow)
        associate (z => plasma%zeff, ft => space%surface(k)%trapped)
            call bootstrap_collisionality(space%surface(k), 0.0_dp, n*1.0e20_dp, t*1.0e3_dp, z, &
                nue, qr)
            call coulomb_electron(n*1.0e20_dp, t*1.0e3_dp, le, n*1.0e20_dp*[1, 0, 0, 0, 0], &
                t*1.0e3_dp*[0, 1, 0, 0, 0], dle)
            dnue = nue*([1.0_dp, -2.0_dp, 1/z, 0.0_dp, 0.0_dp] + dle/le)
            root = sqrt(max(z - 1, 0.0_dp))
            call bootstrap_l31(ft, nue, z, root, l31)
            ! The slope of the root at Zeff = 1 has no limit and is left out there
            call bootstrap_l31_jvp(ft, nue, z, root, 0.0_dp, dnue, [0, 0, 1, 0, 0]*1.0_dp, &
                merge(1/(2*max(root, 1.0e-6_dp)), 0.0_dp, root > 1.0e-6_dp)*[0, 0, 1, 0, 0], dl31)
            call beam_shield(1.0_dp, z, l31, shield)
            call beam_shield_jvp(1.0_dp, z, l31, 0.0_dp, [0, 0, 1, 0, 0]*1.0_dp, dl31, dshield)
        end associate
        v = beam_speed(energy, mass); dv = v/2*[0, 0, 0, 1, 0]
        e = energy*unit_energy; de = e*[0, 0, 0, 1, 0]
        call beam_outputs(born(1, 0), born(2, 0), born(3, 0), e, slow%tau, slow%share, &
            slow%flow, slow%skew, v, unit_charge, shield, out(1), out(2), out(3), out(4), out(5), &
            out(6))
        call beam_outputs_jvp(born(1, 0), born(2, 0), born(3, 0), e, slow%tau, slow%share, &
            slow%flow, slow%skew, v, unit_charge, shield, born(1, 1:), born(2, 1:), born(3, 1:), &
            de, slow%dtau, slow%dshare, slow%dflow, slow%dskew, dv, 0.0_dp, dshield, dout(1, :), &
            dout(2, :), dout(3, :), dout(4, :), dout(5, :), dout(6, :))
        ! Current through the poloidal plane: <j . B>/<B^2>^(1/2) times flux over volume
        area = space%flux(k)/(space%volume(k)*sqrt(space%surface(k)%b2))
        momentum = mass*dalton*1.0e20_dp*v
        passing = passing + area*shield*unit_charge*v*slow%tau*slow%flow*born(4, 0)
        thermal = thermal + 1.5_dp*t*unit_energy*born(1, 0)
        shell = shell + [born(1, 0), out(1:4), born(1, 0)*slow%tau*slow%rest, area*out(5:6), &
            momentum*born(5, 0)]
        derivative(BEAM_BIRTH, :) = derivative(BEAM_BIRTH, :) + born(1, 1:)
        derivative(BEAM_ELECTRONS:BEAM_PERPENDICULAR, :) = &
            derivative(BEAM_ELECTRONS:BEAM_PERPENDICULAR, :) + dout(1:4, :)
        derivative(BEAM_FAST, :) = derivative(BEAM_FAST, :) + born(1, 1:)*slow%tau*slow%rest &
            + born(1, 0)*(slow%dtau*slow%rest + slow%tau*slow%drest)
        derivative(BEAM_UNSHIELDED:BEAM_CURRENT, :) = &
            derivative(BEAM_UNSHIELDED:BEAM_CURRENT, :) + area*dout(5:6, :)
        derivative(BEAM_TORQUE, :) = derivative(BEAM_TORQUE, :) + momentum*(born(5, 1:) &
            + born(5, 0)*[0.0_dp, 0.0_dp, 0.0_dp, 0.5_dp, 0.0_dp])
    end subroutine relax
end module milca_neutral_beam
