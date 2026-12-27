program test_pellet
    ! Limits, conservation laws and derivatives of docs/pellet-fuelling.md.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use ideal_flux_charts, only: circle_t, torus_t
    use milca_flux_line, only: line_plasma_t, line_spread
    use milca_pellet, only: pellet_t, pellet_chart_t, pellet_path_t, &
        pellet_result_t, pellet_chart_build, pellet_path_build, pellet_ablate, &
        pellet_displaced, pellet_cooling, pellet_inputs, scaled_equilibrium_t
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), dalton = 1.66053907e-27_dp
    type(circle_t), target :: torus, slab
    type(scaled_equilibrium_t), target :: double
    type(line_plasma_t) :: constant, linear, real_plasma
    type(pellet_chart_t) :: chart
    constant = line_plasma_t([0.0_dp, 1.0_dp], [1.0_dp, 1.0_dp], [2.0_dp, 2.0_dp])
    linear = line_plasma_t([0.0_dp, 1.0_dp], [0.8_dp, 0.0_dp], [3.0_dp, 0.0_dp])
    real_plasma = line_plasma_t([0.0_dp, 0.6_dp, 1.0_dp], [0.8_dp, 0.7_dp, 0.2_dp], &
        [3.0_dp, 1.5_dp, 0.1_dp])
    torus = circle_t(major=3.0_dp, tilt=-0.2_dp, iota=0.7_dp)
    slab = circle_t(major=100.0_dp)
    call test_constant
    call test_linear
    call pellet_chart_build(torus, 1, 2.0_dp, chart)
    call test_chart
    call test_drift
    call test_symmetry
    call test_stellarator
    call test_conservation
    call test_derivatives
    call test_slab
    print '(a)', 'pellet: passed'
contains
    subroutine test_constant
        ! 39 g/s at 2 keV, 1e20 m^-3 and 2 mm define the coefficient. The rate falls with the mass M
        ! as M^(4/9), so that the pellet lives 9/5 times its mass over the first rate.
        type(pellet_t) :: pellet
        type(pellet_result_t) :: out, small
        real(dp) :: mass, depth
        integer :: i
        pellet%radius = 2.0e-3_dp
        mass = 4*pi/3*pellet%radius**3*1.0e20_dp*pellet%solid*pellet%mass*dalton
        depth = 1.8_dp*mass/39.0e-3_dp*pellet%speed
        call pellet_ablate(straight(2.0_dp), pellet, constant, out)
        call close(out%depth, depth, 1.0e-12_dp, 'constant plasma')
        call close(out%atoms*1.0e20_dp*pellet%mass*dalton, mass, 1.0e-12_dp, 'atoms')
        ! A pellet that leaves the plasma keeps (1 - used/reach)^(9/5) of its atoms
        call pellet_ablate(straight(depth/2), pellet, constant, out)
        call check(.not. out%burnt, 'pellet through a thin plasma')
        call check(maxval(abs(out%left - out%atoms*[((1 - i/2000.0_dp)**1.8_dp, i=0, 1000)])) &
            < 1.0e-12_dp*out%atoms, 'atoms along the path')
        ! Vanishing size: depth ~ r^(5/3)
        pellet%radius = 1.0e-6_dp
        call pellet_ablate(straight(2.0_dp), pellet, constant, small)
        call close(small%depth, depth*(0.5e-3_dp)**(5.0_dp/3), 1.0e-9_dp, 'vanishing size')
        ! A field of 4 T halves the gain for the exponent 1
        pellet%radius = 2.0e-3_dp; pellet%field_exponent = 1
        call pellet_ablate(straight(3.0_dp, 4.0_dp), pellet, constant, out)
        call close(out%depth, 2*depth, 1.0e-12_dp, 'field')
        ! Mass rate of a species ~ mass^(2/3) at equal density, temperature and radius
        pellet%field_exponent = 0; pellet%mass = 3.016_dp
        call pellet_ablate(straight(3.0_dp), pellet, constant, out)
        call close(out%depth, depth*(3.016_dp/2.014_dp)**(1.0_dp/3), 1.0e-12_dp, 'isotope')
    end subroutine test_constant

    subroutine test_linear
        ! (5), and the regression 0.079 of the pellet database, Damm et al. 2026, table 1
        type(pellet_t) :: pellet
        type(pellet_result_t) :: out
        type(pellet_path_t) :: path
        real(dp), parameter :: a = 0.6_dp
        real(dp) :: c, depth, atoms
        c = 39.0e-3_dp/(2.014_dp*dalton*1.0e20_dp)/(2.0_dp**(5.0_dp/3)*2.0e-3_dp**(4.0_dp/3))
        depth = a*(1.8_dp*4*pi*pellet%solid*pellet%speed*pellet%radius**(5.0_dp/3) &
            /(c*0.8_dp**(1.0_dp/3)*3.0_dp**(5.0_dp/3)*a))**(1.0_dp/3)
        path = straight(a); path%rho = 1 - path%rho/a; path%label = path%rho
        call pellet_ablate(path, pellet, linear, out)
        call close(out%depth, depth, 1.0e-7_dp, 'linear profiles')
        call close(out%rho, 1 - depth/a, 1.0e-7_dp, 'end in linear profiles')
        call check(maxval(abs(out%ddepth/depth - [-1/9.0_dp, -5/9.0_dp, 5/9.0_dp, 1/3.0_dp, &
            -1/3.0_dp, 1/9.0_dp])) < 1.0e-6_dp, 'exponents of the closed form')
        atoms = out%atoms
        call check(abs(log(depth/a/(0.079_dp*3.0_dp**(-0.56_dp)*0.8_dp**(-0.11_dp) &
            *atoms**0.19_dp*pellet%speed**0.33_dp))) < log(1.3_dp), 'pellet database')
    end subroutine test_linear

    subroutine test_chart
        type(pellet_chart_t) :: large
        call close(chart%major, 3.0_dp, 1.0e-10_dp, 'major radius')
        call close(chart%minor, 1.0_dp, 1.0e-10_dp, 'minor radius')
        call close(chart%elongation, 1.0_dp, 1.0e-10_dp, 'elongation')
        call close(chart%volume(50), 2*pi**2*3*0.25_dp, 1.0e-10_dp, 'volume')
        call close(chart%toroidal(50), 0.5_dp, 1.0e-10_dp, 'toroidal flux')
        allocate (double%base, source=torus); double%factor = 2
        call pellet_chart_build(double, 1, 2.0_dp, large)
        call close(large%volume(100), 8*chart%volume(100), 1.0e-10_dp, 'volume at twice the size')
        call close(large%field, chart%field, 1.0e-10_dp, 'field at twice the size')
    end subroutine test_chart

    subroutine test_drift
        ! Large aspect ratio, |B| = 2 T (1 - (R - major)/major): the curvature is that of a circle
        ! of radius major, its normal component at the angle t falls along the line as cos(t + l/qR)
        ! and (9) gives cos(t), relative corrections of the order of rho/major = 0.01
        type(circle_t), target :: thin
        type(pellet_chart_t) :: ring
        type(pellet_path_t) :: path
        real(dp) :: label(0:80), x(2, 0:80), normal(2), c
        integer :: status, i
        thin = circle_t(major=100.0_dp, tilt=-0.01_dp, iota=0.8_dp)
        call pellet_chart_build(thin, 1, 2.0_dp, ring, .true.)
        call pellet_path_build(ring, [101.5_dp, 0.0_dp, 0.4_dp], [100.0_dp, 0.0_dp, 0.2_dp], 40, &
            path, status)
        call check(status == 0, 'path')
        x = path%x([1, 3], :); x(1, :) = x(1, :) - 100
        call close(path%angle, atan2(x(2, 0), x(1, 0)), 1.0e-5_dp, 'angle of the entry')
        call check(maxval(abs(path%label - norm2(x, dim=1))) < 1.0e-6_dp, 'labels on the path')
        call check(maxval(abs(path%field - 2*(1 - 0.01_dp*x(1, :)))) < 1.0e-3_dp, 'field')
        do i = 0, 80
            normal = x(:, i)/norm2(x(:, i)); c = normal(1)
            call check(norm2(path%out([1, 3], i) - c*normal) < 0.03_dp, 'average of the curvature')
        end do
        call check(path%out(1, 0) > 0.8_dp .and. path%out(1, 80) > 0.8_dp, 'drift to large R')
        call pellet_displaced(ring, path, 0.3_dp, label)
        call check(maxval(abs(label - norm2(x + 0.3_dp*path%out([1, 3], :), dim=1))) < 1.0e-6_dp, &
            'displaced labels')
        call check(label(0) > 1.1_dp .and. label(80) < 0.9_dp, 'losses on the outside only')
        call pellet_path_build(ring, [101.5_dp, 0.0_dp, 0.0_dp], [101.5_dp, 1.0_dp, 0.0_dp], 40, &
            path, status)
        call check(status /= 0, 'path beside the plasma')
    end subroutine test_drift

    subroutine test_symmetry
        ! The same tokamak in one plane and in three dimensions, path across the planes
        type(pellet_chart_t) :: plane
        type(pellet_path_t) :: reduced, full
        real(dp) :: label(0:80, 2)
        integer :: status
        call pellet_chart_build(torus, 1, 2.0_dp, plane, .true.)
        call close(plane%volume(70), chart%volume(70), 1.0e-12_dp, 'volume from one plane')
        call close(plane%minor, chart%minor, 1.0e-12_dp, 'minor radius from one plane')
        call pellet_path_build(plane, [2.0_dp, 4.0_dp, 0.3_dp], [2.8_dp, 1.0_dp, 0.0_dp], 40, &
            reduced, status)
        call check(status == 0, 'path in one plane')
        call pellet_path_build(chart, [2.0_dp, 4.0_dp, 0.3_dp], [2.8_dp, 1.0_dp, 0.0_dp], 40, &
            full, status)
        call check(status == 0, 'path in three dimensions')
        call check(maxval(abs(reduced%label - full%label)) < 1.0e-9_dp, 'labels in one plane')
        call check(maxval(abs(reduced%field - full%field)) < 1.0e-9_dp, 'field in one plane')
        call check(maxval(abs(reduced%out - full%out)) < 1.0e-7_dp, 'drift in one plane')
        call pellet_displaced(plane, reduced, 0.2_dp, label(:, 1))
        call pellet_displaced(chart, full, 0.2_dp, label(:, 2))
        call check(maxval(abs(label(:, 1) - label(:, 2))) < 1.0e-7_dp, 'displaced in one plane')
    end subroutine test_symmetry

    subroutine test_stellarator
        ! Rotating section with two periods: the same pellet one period further and mirrored
        ! (Z, phi to -Z, -phi) gives the same depth, drift and source
        type(torus_t), target :: helical
        type(pellet_chart_t) :: field
        type(pellet_path_t) :: path
        type(pellet_result_t) :: out
        type(pellet_t) :: pellet
        real(dp) :: from(3, 3), to(3, 3), shells(10, 3), lost(3), depth(3), drive(3), label(0:160)
        integer :: k, status
        helical = torus_t(r0=3.0_dp, iota=0.4_dp, helix=0.2_dp, nper=2)
        call pellet_chart_build(helical, 2, 2.0_dp, field)
        from(:, 1) = [4.3_dp, 0.9_dp, 0.3_dp]; to(:, 1) = [2.8_dp, 0.5_dp, 0.1_dp]
        from(:, 2) = [-from(1:2, 1), from(3, 1)]; to(:, 2) = [-to(1:2, 1), to(3, 1)]
        from(:, 3) = [from(1, 1), -from(2:3, 1)]; to(:, 3) = [to(1, 1), -to(2:3, 1)]
        do k = 1, 3
            call pellet_path_build(field, from(:, k), to(:, k), 80, path, status)
            call check(status == 0, 'path in a stellarator')
            call pellet_ablate(path, pellet, real_plasma, out, field)
            call pellet_displaced(field, path, 0.3_dp, label)
            call line_spread(label, out%left, shells(:, k), lost(k))
            depth(k) = out%depth; drive(k) = norm2(path%out(:, 20))
            call close(sum(shells(:, k)) + lost(k), out%atoms, 1.0e-12_dp, 'atoms, stellarator')
        end do
        call check(out%burnt .and. lost(1) > 0.01_dp*out%atoms .and. drive(1) > 0.1_dp, &
            'pellet in a stellarator')
        call check(maxval(abs(depth/depth(1) - 1)) < 1.0e-9_dp, 'symmetry of the depth')
        call check(maxval(abs(drive/drive(1) - 1)) < 1.0e-7_dp, 'symmetry of the drift')
        call check(maxval(abs(shells - spread(shells(:, 1), 2, 3))) < 1.0e-6_dp*out%atoms, &
            'symmetry of the source')
    end subroutine test_stellarator

    subroutine test_conservation
        type(pellet_t) :: pellet
        type(pellet_path_t) :: path
        type(pellet_result_t) :: out
        real(dp) :: shells(12), lost, label(0:200), rho(12), volume(12), n(12), t(12)
        real(dp) :: before, na, ta
        integer :: status, i, k
        do k = 1, 2
            ! The second pellet leaves the plasma on the other side
            pellet%radius = merge(2.0e-3_dp, 6.0e-3_dp, k == 1)
            pellet%speed = merge(400, 4000, k == 1)
            call pellet_path_build(chart, [4.2_dp, 0.0_dp, 0.8_dp], [3.0_dp, 0.0_dp, -0.4_dp], &
                100, path, status)
            call check(status == 0, 'inclined path')
            call pellet_ablate(path, pellet, real_plasma, out, chart)
            call check(out%burnt .eqv. k == 1, 'end of the pellet')
            do i = 0, 2
                call pellet_displaced(chart, path, i*0.3_dp, label)
                call line_spread(label, out%left, shells, lost)
                call close(sum(shells) + lost + out%left(200), out%atoms, 1.0e-13_dp, 'atoms')
                call check(minval(shells) >= 0 .and. lost >= 0, 'sign of the source')
                if (i == 0) call check(abs(lost) < 1.0e-6_dp*out%atoms, 'nothing lost')
                if (i == 1) call check(lost > 1.0e-3_dp*out%atoms, 'loss by the drift')
            end do
        end do
        ! Uniform between the ends of the step: labels 0.2 to 0.7 give 0.3/0.5 to [0, 0.5]
        call line_spread([0.2_dp, 0.7_dp], [2.0_dp, 0.0_dp], shells(:2), lost)
        call close(shells(1), 1.2_dp, 1.0e-13_dp, 'inner shell')
        call close(shells(2), 0.8_dp, 1.0e-13_dp, 'outer shell')
        call line_spread([0.9_dp, 1.3_dp], [2.0_dp, 0.0_dp], shells(:2), lost)
        call close(lost, 1.5_dp, 1.0e-13_dp, 'atoms beyond the edge')
        ! Energy: 3 n T of the plasma pays the ionisation
        shells = 0.3_dp
        call pellet_cooling(chart, pellet, real_plasma, shells, rho, volume, n, t)
        call close(sum(volume), 2*pi**2*3, 1.0e-10_dp, 'volume of the shells')
        do i = 1, 12
            call real_plasma%at((i - 0.5_dp)/12, na, ta)
            before = 3*na*ta*volume(i)
            call close(3*n(i)*t(i)*volume(i) + 0.3_dp*15.9e-3_dp, before, 1.0e-10_dp, 'energy')
            call close((n(i) - na)*volume(i), 0.3_dp, 1.0e-10_dp, 'density')
        end do
    end subroutine test_conservation

    subroutine test_derivatives
        ! Central differences in the logarithms, error about step^2 = 1e-8 of the value
        type(pellet_path_t) :: path
        type(pellet_result_t) :: out, up, down
        type(pellet_t) :: pellet
        real(dp), parameter :: h = 1.0e-4_dp
        integer :: i, status
        call pellet_path_build(chart, [4.2_dp, 0.0_dp, 0.8_dp], [3.0_dp, 0.0_dp, -0.4_dp], 100, &
            path, status)
        pellet%field_exponent = 0.35_dp
        call pellet_ablate(path, pellet, real_plasma, out, chart)
        call check(out%burnt, 'burnt')
        do i = 1, pellet_inputs
            up = varied(path, pellet, i, h); down = varied(path, pellet, i, -h)
            call check(abs((up%depth - down%depth)/(2*h) - out%ddepth(i)) < 1.0e-6_dp, 'd depth')
            call check(abs((up%rho - down%rho)/(2*h) - out%drho(i)) < 1.0e-6_dp, 'd rho')
            call check(abs((up%shift - down%shift)/(2*h) - out%dshift(i)) < 1.0e-6_dp, 'd shift')
            call check(maxval(abs((up%left - down%left)/(2*h) - out%dleft(:, i))) &
                < 1.0e-3_dp*out%atoms, 'd atoms')
            call check(maxval(abs(out%ddepth)) > 0.01_dp, 'depth varies')
        end do
    end subroutine test_derivatives

    type(pellet_result_t) function varied(path, pellet, i, h) result(out)
        type(pellet_path_t), intent(in) :: path
        type(pellet_t), intent(in) :: pellet
        integer, intent(in) :: i
        real(dp), intent(in) :: h
        type(pellet_t) :: other
        type(line_plasma_t) :: plasma
        other = pellet; plasma = real_plasma
        select case (i)
        case (1); plasma%density = exp(h)*plasma%density
        case (2); plasma%temperature = exp(h)*plasma%temperature
        case (3); other%radius = exp(h)*other%radius
        case (4); other%speed = exp(h)*other%speed
        case (5); other%coefficient = exp(h)*other%coefficient
        case (6); other%mass = exp(h)*other%mass
        end select
        call pellet_ablate(path, other, plasma, out, chart)
    end function varied

    subroutine test_slab
        ! Major radius of 100 m: a horizontal and a vertical path are the same
        type(pellet_chart_t) :: flat
        type(pellet_path_t) :: path
        type(pellet_result_t) :: across, along
        type(pellet_t) :: pellet
        integer :: status
        call pellet_chart_build(slab, 1, 2.0_dp, flat)
        call pellet_path_build(flat, [101.5_dp, 0.0_dp, 0.0_dp], [100.0_dp, 0.0_dp, 0.0_dp], &
            400, path, status)
        call check(status == 0, 'horizontal path')
        call pellet_ablate(path, pellet, linear, along)
        call pellet_path_build(flat, [100.0_dp, 0.0_dp, 1.5_dp], [100.0_dp, 0.0_dp, 0.0_dp], &
            400, path, status)
        call check(status == 0, 'vertical path')
        call pellet_ablate(path, pellet, linear, across)
        call close(across%depth, along%depth, 1.0e-5_dp, 'orientation in a slab')
    end subroutine test_slab

    function straight(length, field) result(path)
        !! rho is the way, for plasmas without profile
        real(dp), intent(in) :: length
        real(dp), intent(in), optional :: field
        type(pellet_path_t) :: path
        integer :: i
        path%step = length/1000
        path%rho = [(i*path%step, i=0, 1000)]; path%label = path%rho
        allocate (path%field(1001), source=2.0_dp)
        if (present(field)) path%field = field
        call rebase(path%rho); call rebase(path%label); call rebase(path%field)
    end function straight

    subroutine rebase(a)
        real(dp), allocatable, intent(inout) :: a(:)
        real(dp), allocatable :: b(:)
        allocate (b(0:size(a) - 1)); b(:) = a
        call move_alloc(b, a)
    end subroutine rebase

    subroutine close(value, expected, tolerance, name)
        real(dp), intent(in) :: value, expected, tolerance
        character(*), intent(in) :: name
        if (abs(value - expected) <= tolerance*abs(expected)) return
        print '(a, 2es24.16)', name, value, expected
        error stop 1
    end subroutine close

    subroutine check(ok, name)
        logical, intent(in) :: ok
        character(*), intent(in) :: name
        if (ok) return
        print '(a)', name
        error stop 1
    end subroutine check
end program test_pellet
