!> Frames, gas and coils on the way of a beam to the plasma against error functions, exponentials
!> and the geometry of a circle (docs/beam-loads.md).
program test_beam_duct
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_beam_duct
    use milca_beam_source, only: beam_grid_t, grid_lines
    use milca_coils_3d, only: coil_set_t, coil_set_from_polylines
    use milca_neutral_beam, only: beam_t, beam_line_t
    implicit none
    integer, parameter :: n = 200000
    real(dp), parameter :: pi = acos(-1.0_dp), kev = 1.602176634e-16_dp
    type(beam_t) :: beam
    type(beam_line_t), allocatable :: lines(:)
    call source()
    call frames()
    call gas()
    call coils()
    print '(a)', 'beam duct: passed'
contains
    !> Point source with two divergences, along a direction that is no axis
    subroutine source()
        real(dp), allocatable :: weight(:), x0(:, :), d0(:, :)
        integer :: k, status
        beam%energy = 80; beam%mass = 2; beam%power = 3; beam%share = [0.5_dp, 0.3_dp, 0.2_dp]
        beam%position = [5.0_dp, 1.0_dp, 0.3_dp]; beam%direction = [-0.8_dp, 0.5_dp, 0.1_dp]
        beam%grid = beam_grid_t(n, 3, [0.0_dp, 0.0_dp], [0.0_dp, 0.0_dp], [0.01_dp, 0.02_dp])
        call grid_lines(beam%grid, beam%position, beam%direction, weight, x0, d0, status)
        allocate (lines(n))
        do k = 1, n
            lines(k)%weight = weight(k); lines(k)%origin = x0(:, k)
            lines(k)%along = d0(:, k)/norm2(d0(:, k)); lines(k)%inside = .true.
        end do
    end subroutine source

    !> The horizontal and the vertical angle are independent: the part that passes an opening is a
    !> product of error functions. The second frame lies in the shadow of the first but for its left
    !> edge, which is cut further.
    subroutine frames()
        type(beam_duct_t) :: duct
        real(dp), allocatable :: scraped(:)
        real(dp) :: first, second, upright, ionised, sigma, slope, near_gas, all_gas
        real(dp) :: axis(3), left(3), at(3), place(2), seen(2, 2)
        real(dp), allocatable :: x(:, :), v(:, :), weight(:)
        integer :: j
        duct%frame = [2.0_dp, 4.0_dp]
        duct%at = [real(dp) ::]; duct%gas = [real(dp) ::]
        duct%half = reshape([0.02_dp, 0.05_dp, 0.05_dp, 1.0_dp], [2, 2])
        duct%centre = reshape([0.01_dp, 0.0_dp, 0.03_dp, 0.0_dp], [2, 2])
        call duct_frames(duct, beam, lines, scraped, ionised)
        ! horizontal angles from -0.005 to 0.015 pass the first, from -0.005 to 0.02 the second one
        upright = erf(0.05_dp/2/0.02_dp)
        first = upright*(erf(1.5_dp) + erf(0.5_dp))/2
        call near(scraped(1), 1 - first, 4*sqrt(first*(1 - first)/n), 'first frame')
        call near(ionised, 0.0_dp, 0.0_dp, 'no gas')
        call near(scraped(2), 0.0_dp, 4.0_dp/n, 'frame in the shadow')
        deallocate (scraped)
        duct%centre(1, 2) = 0.06_dp
        lines%stopped = huge(1.0_dp); lines%inside = .true.
        call duct_frames(duct, beam, lines, scraped, ionised)
        ! now from 0.0025
        second = upright*(erf(0.5_dp) + erf(0.25_dp))/2
        call near(scraped(2), second, 4*sqrt(second*(1 - second)/n), 'second frame')
        call near(count(lines%inside)/real(n, dp), 1 - sum(scraped), 1.0e-9_dp, 'lines that are left')
        ! an opening to the left and above: no line that passes is more than half of it from its centre
        deallocate (scraped)
        duct%centre(:, 1) = [0.01_dp, 0.02_dp]; duct%half(:, 2) = 10
        lines%stopped = huge(1.0_dp); lines%inside = .true.
        call duct_frames(duct, beam, lines, scraped, ionised)
        axis = beam%direction/norm2(beam%direction)
        left = [-axis(2), axis(1), 0.0_dp]/norm2(axis(:2))
        seen(:, 1) = huge(1.0_dp); seen(:, 2) = -huge(1.0_dp)
        do j = 1, n
            if (.not. lines(j)%inside) cycle
            at = lines(j)%origin - beam%position + 2*lines(j)%along/dot_product(lines(j)%along, axis)
            at = at - 2*axis
            place = [dot_product(at, left), at(3)/norm2(axis(:2))]
            seen(:, 1) = min(seen(:, 1), place); seen(:, 2) = max(seen(:, 2), place)
        end do
        call near(seen(1, 1), -0.01_dp, 1.0e-4_dp, 'right edge'); call near(seen(1, 2), 0.03_dp, 1.0e-4_dp, 'left edge')
        call near(seen(2, 1), -0.03_dp, 1.0e-4_dp, 'lower edge'); call near(seen(2, 2), 0.07_dp, 1.0e-3_dp, 'upper edge')
        duct%centre(:, 1) = [0.01_dp, 0.0_dp]
        ! gas in front of the first frame, 10^19 m^-2, and behind it, 4 10^19 m^-2, which meets only
        ! the lines that are left
        deallocate (scraped)
        duct%frame = [2.0_dp]; duct%half = duct%half(:, :1); duct%centre = duct%centre(:, :1)
        duct%at = [1.0_dp, 2.0_dp, 4.0_dp]; duct%gas = [0.0_dp, 2.0e19_dp, 2.0e19_dp]
        lines%stopped = huge(1.0_dp); lines%inside = .true.
        call duct_frames(duct, beam, lines, scraped, ionised)
        near_gas = 0; all_gas = 0
        do j = 1, 3
            call gas_cross_section(beam%energy/j/beam%mass, sigma, slope)
            near_gas = near_gas + beam%share(j)*exp(-1.0e19_dp*sigma)
            all_gas = all_gas + beam%share(j)*exp(-5.0e19_dp*sigma)
        end do
        call near(scraped(1), (1 - first)*near_gas, 4*sqrt(first*(1 - first)/n), 'frame behind gas')
        call near(ionised, (1 - first)*(1 - near_gas) + first*(1 - all_gas), 4*sqrt(first*(1 - first)/n), 'gas and frame')
        call gas_births(duct, beam, lines, n, x, v, weight)
        call near(sum(weight*norm2(v, 1)**2)*beam%mass*1.66053906892e-27_dp/2/3.0e6_dp, ionised, 1.0e-3_dp, &
            'ions in front of the frame')
        lines%stopped = huge(1.0_dp); lines%inside = .true.
    end subroutine frames

    subroutine gas()
        type(beam_duct_t) :: duct
        real(dp), allocatable :: x(:, :), v(:, :), weight(:), way(:), energy(:)
        real(dp) :: sigma, slope, high, low, unused, lost(3), e(3), whole
        integer, parameter :: ions = 20000
        integer :: j
        ! 1 - exp(-sigma N) at 10^19 m^-2: about 10 % after the same report
        do j = 1, 6
            call gas_cross_section(20.0_dp*j, sigma, slope)
            call near(1 - exp(-sigma*1.0e19_dp), 0.12_dp, 0.035_dp, 'loss of the report')
            call gas_cross_section(20.0_dp*j*1.001_dp + 1, high, unused)
            call gas_cross_section(20.0_dp*j*0.999_dp + 1, low, unused)
            call gas_cross_section(20.0_dp*j + 1, sigma, slope)
            call near(slope, (high - low)/0.002_dp*((20*j + 1)/(20.0_dp*j)), 2.0e-3_dp*sigma + 1.0e-3_dp*abs(slope), &
                'slope in the energy')
        end do
        ! a triangle and a plateau, column 1 * 2/2 + 2 * 2 in 10^19
        duct%frame = [real(dp) ::]; duct%at = [1.0_dp, 2.0_dp, 4.0_dp]
        duct%gas = [0.0_dp, 2.0e19_dp, 2.0e19_dp]
        call near(duct%column(1.5_dp), 0.25e19_dp, 1.0e10_dp, 'column in the triangle')
        call near(duct%column(9.0_dp), 5.0e19_dp, 1.0e10_dp, 'column')
        call gas_births(duct, beam, lines(:ions), ions, x, v, weight)
        weight = weight*n/ions
        way = [(norm2(x(:, j) - beam%position), j=1, ions)]
        energy = beam%mass*1.66053906892e-27_dp*norm2(v, 1)**2/2
        do j = 1, 3
            e(j) = beam%energy/j
            call gas_cross_section(e(j)/beam%mass, sigma, slope)
            lost(j) = beam%share(j)*(1 - exp(-5.0e19_dp*sigma))
            whole = sum(weight*energy, abs(energy/kev - e(j)) < 0.01_dp*e(j))
            call near(whole/3.0e6_dp, lost(j), 2.0e-5_dp, 'power of the ions')
            ! those before the distance 2
            call near(sum(weight*energy, abs(energy/kev - e(j)) < 0.01_dp*e(j) .and. way < 2)/3.0e6_dp, &
                beam%share(j)*(1 - exp(-1.0e19_dp*sigma)), 1.0e-4_dp, 'ions in the triangle')
        end do
    end subroutine gas

    subroutine coils()
        type(coil_set_t) :: ring, wire
        real(dp) :: points(3, 4000), at(3), far, close, axis(3), across(3)
        integer :: k, status
        do k = 1, 4000
            points(:, k) = [2*cos(2*pi*k/4000), 2*sin(2*pi*k/4000), 0.5_dp]
        end do
        call coil_set_from_polylines(ring, [4000], points, status=status)
        if (status /= 0) error stop 'ring'
        ! through the ring at 0.7 of its centre, ending before it, and beside it in its plane
        at = [0.7_dp, 0.0_dp, -3.0_dp]
        call near(line_to_coils(ring, at, [0.0_dp, 0.0_dp, 1.0_dp], 10.0_dp), 1.3_dp, 1.0e-6_dp, 'through a ring')
        call near(line_to_coils(ring, at, [0.0_dp, 0.0_dp, 1.0_dp], 1.0_dp), hypot(1.3_dp, 2.5_dp), 1.0e-6_dp, &
            'line that ends before the ring')
        call near(line_to_coils(ring, [-9.0_dp, 2.5_dp, 0.8_dp], [1.0_dp, 0.0_dp, 0.0_dp], 20.0_dp), &
            hypot(0.5_dp, 0.3_dp), 1.0e-6_dp, 'beside a ring')
        ! upright wire 3 m from the source, 2 cm beside the axis: angles below 0.01 m / 3 m away from it
        axis = beam%direction/norm2(beam%direction)
        across = [-axis(2), axis(1), 0.0_dp]/norm2(axis(:2))
        at = beam%position + 3*axis + 0.02_dp*across
        points(:, 1) = at - [0, 0, 50]; points(:, 2) = at + [0, 0, 50]
        points(:, 3) = points(:, 2) + 90*across; points(:, 4) = points(:, 1) + 90*across
        call coil_set_from_polylines(wire, [4], points(:, :4), status=status)
        if (status /= 0) error stop 'wire'
        close = 0
        do k = 1, n
            far = line_to_coils(wire, lines(k)%origin, lines(k)%along, 20.0_dp)
            if (far < 0.01_dp) close = close + lines(k)%weight
        end do
        far = (erf(1.0_dp) - erf(1/3.0_dp))/2
        ! the upright part of the beam tilts the distance by less than 1e-3
        call near(close, far, 4*sqrt(far*(1 - far)/n) + 1.0e-3_dp, 'power close to a wire')
    end subroutine coils

    subroutine near(value, expected, tolerance, name)
        real(dp), intent(in) :: value, expected, tolerance
        character(*), intent(in) :: name
        print '(a, t36, 3es14.5)', name, value, expected, tolerance
        if (.not. abs(value - expected) <= tolerance) error stop 'beam duct'
    end subroutine near
end program test_beam_duct
