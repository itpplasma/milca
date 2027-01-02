!> Load of the first wall by 14 MeV neutrons that have not collided (docs/neutron-load.md).
!! Usage: neutron_load INPUT, with INPUT a namelist &neutrons
!! (doc/user/mhd/neutron-load.md, examples/neutron-load/tokamak.nml).
program neutron_load_program
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use milca_chart_file, only: chart_file_read
    use milca_flux_chart, only: flux_equilibrium_t
    use milca_power_ledger, only: reaction_energy, neutron_energy, CHANNEL_DT
    use milca_pellet, only: scaled_equilibrium_t
    use milca_profile_geometry, only: interpolate
    use milca_wall_surface, only: wall_surface_read
    use milca_fusion_reactivity_leaves, only: dt_reactivity
    use milca_neutron_load
    implicit none
    integer, parameter :: nodes = 201
    real(dp), parameter :: joule = 1.602176634e-13_dp, neutron = neutron_energy(CHANNEL_DT)*joule, &
        reaction = reaction_energy(CHANNEL_DT)*joule
    !> Displacements per atom in steel per MW a/m^2: usual value and range of published blankets,
    !> and relative scatter of published loads of whole designs about the model, for the values of
    !> labels below (docs/neutron-load.md)
    real(dp), parameter :: damage(3) = [8.0_dp, 7.0_dp, 12.7_dp], &
        scatter(4) = [0.1_dp, 0.0_dp, 0.1_dp, 0.5_dp]
    real(dp), parameter :: pi = acos(-1.0_dp)
    ! VMEC wout file or G-EQDSK file, scale multiplies its lengths
    character(1024) :: equilibrium = '', map_file = '', wall_file = ''
    real(dp) :: scale = 1
    ! Root of the normalised toroidal flux, density of D + T [m^-3], ion temperature [keV]
    real(dp) :: rho(nodes) = -1, density(nodes) = 0, temperature(nodes) = 0
    ! Shape of the emission instead of density and temperature
    real(dp) :: emission(nodes) = 0
    real(dp) :: tritium_fraction = 0.5_dp
    ! Fusion power [W], 0 takes that of density and temperature
    real(dp) :: fusion_power = 0
    ! Wall: distance from the plasma edge [m], closed polygon (R, Z) [m] or a file
    real(dp) :: wall_distance = 0, wall_r(nodes) = 0, wall_z(nodes) = 0
    ! Damage at which the blanket is replaced [displacements per atom]
    real(dp) :: damage_limit = 20
    ! Relative errors of density, temperature and fusion power, error of the distance [m]
    real(dp) :: errors(4) = 0
    ! Points of the source in rho, theta and per period, of the wall in theta and per period.
    ! An axisymmetric torus has planes of both around it.
    integer :: source_points(3) = [8, 48, 24], wall_points(2) = [48, 24], planes = 120
    namelist /neutrons/ equilibrium, scale, rho, density, temperature, emission, &
        tritium_fraction, fusion_power, wall_distance, wall_r, wall_z, wall_file, damage_limit, &
        errors, source_points, wall_points, planes, map_file
    integer, parameter :: PEAK = 1, MEAN = 2, FACTOR = 3, LEAST = 4
    !> Load, its derivatives in ln density, ln temperature, the distance and, at fixed power,
    !> ln temperature
    type :: result_t
        real(dp), allocatable :: q(:), slope(:, :), knot(:, :)
        real(dp) :: value(4) = 0, change(4, 4) = 0, area = 0, defect = 0, place(3) = 0
        integer :: at = 1, copies = 1
    end type result_t
    type(scaled_equilibrium_t) :: eq
    type(result_t) :: fine, coarse
    type(neutron_wall_t) :: wall
    logical :: axisymmetric, moves
    integer :: nfp, io, status, i, m, corners, clock(2), rate
    real(dp) :: unit, power, input
    character(1024) :: arg, reason
    character(*), parameter :: labels(4) = [character(24) :: 'peak load [MW/m^2]', &
        'mean load [MW/m^2]', 'peaking factor', 'smallest load [MW/m^2]']
    if (command_argument_count() /= 1) call fail('usage: neutron_load INPUT')
    call get_command_argument(1, arg)
    open (newunit=io, file=trim(arg), status='old', action='read', iostat=status)
    if (status /= 0) call fail('cannot open '//trim(arg))
    read (io, nml=neutrons, iostat=status, iomsg=reason)
    if (status /= 0) call fail('namelist neutrons: '//trim(reason))
    close (io)
    call check
    eq%factor = scale
    call chart_file_read(trim(equilibrium), eq%base, nfp, unit, axisymmetric, status, reason)
    if (status /= 0) call fail(trim(equilibrium)//': '//trim(reason))
    call system_clock(clock(1), rate)
    call solve(1, fine)
    call system_clock(clock(2))
    if (map_file /= '') call write_map
    call solve(2, coarse)
    call report
contains
    subroutine check
        m = count(rho >= 0)
        corners = count(wall_r > 0)
        if (m < 2) call fail('two or more nodes rho are needed')
        if (any(rho(2:m) <= rho(:m - 1)) .or. rho(1) > 0 .or. rho(m) < 1) &
            call fail('rho must rise from 0 to 1')
        if (maxval(emission) > 0) then
            if (any(emission(:m) < 0) .or. .not. fusion_power > 0) &
                call fail('emission must not be negative and needs fusion_power')
        else if (any(density(:m) < 0) .or. any(temperature(:m) < 0) &
                .or. .not. maxval(density) > 0) then
            call fail('density and temperature or emission are needed')
        else if (any(temperature(:m) > 100)) then
            call fail('temperature in keV, at most 100')
        end if
        if (count([wall_distance > 0, corners > 0, wall_file /= '']) /= 1) &
            call fail('one of wall_distance, wall_r with wall_z and wall_file is needed')
        if (corners > 0 .and. corners < 3) call fail('three or more corners of the wall are needed')
        if (.not. (scale > 0 .and. damage_limit > 0)) &
            call fail('scale and damage_limit must be positive')
        if (any(source_points < 4) .or. any(wall_points < 4) .or. planes < 8) &
            call fail('at least 4 points in every direction and 8 planes')
    end subroutine check

    subroutine solve(coarser, out)
        !! coarser = 2: half the points of the source and of the wall in every direction
        integer, intent(in) :: coarser
        type(result_t), intent(out) :: out
        type(neutron_source_t) :: source
        type(neutron_load_t) :: load
        real(dp), allocatable :: points(:, :, :), shift(:, :, :), s(:), ds(:, :), shell(:), &
            hat(:), born(:)
        real(dp) :: mean_, dmean, total, slope
        integer :: periods, per, k, l
        periods = nfp; per = max(4, source_points(3)/coarser)
        if (axisymmetric) then
            periods = planes/coarser; per = 1
        end if
        call neutron_source(eq, periods, max(3, source_points(1)/coarser), &
            source_points(2)/coarser, per, source)
        call make_wall(coarser, source%mirrored, points, shift)
        shell = sum(sum(source%volume, dim=1), dim=1)*source%weight
        allocate (s(size(shell)), ds(size(shell), 2), out%knot(m, 2), born(m))
        ds = 0
        do k = 1, size(s)
            if (maxval(emission) > 0) then
                s(k) = interpolate(rho(:m), emission(:m), source%rho(k))
            else
                call reactions(source%rho(k), s(k), ds(k, 2))
                ds(k, 1) = 2*s(k)
            end if
        end do
        total = dot_product(shell, s)*reaction
        power = merge(fusion_power, total, fusion_power > 0)
        s = s*power/total; ds = ds*power/total
        call neutron_load(source, wall, load)
        load%matrix = 1.0e-6_dp*neutron*load%matrix; load%dmatrix = 1.0e-6_dp*neutron*load%dmatrix
        out%q = matmul(load%matrix, s)
        allocate (out%slope(size(out%q), 4))
        out%slope(:, 1:2) = matmul(load%matrix, ds)
        out%slope(:, 3) = matmul(load%dmatrix, s)
        ! At fixed power the emission falls everywhere by the relative rise of the total
        slope = dot_product(shell, ds(:, 2))/dot_product(shell, s)
        out%slope(:, 4) = out%slope(:, 2) - slope*out%q
        out%at = maxloc(out%q, dim=1)
        out%place = wall%centre(:, out%at)
        out%area = load%copies*sum(load%area); out%copies = load%copies
        do k = 1, 4
            if (k /= 3) load%darea = 0
            if (k == 3) load%darea = sum(wall%area*wall%darea, dim=1)/load%area
            call neutron_mean(load, out%q, out%slope(:, k), mean_, dmean)
            out%value(:3) = [out%q(out%at), mean_, out%q(out%at)/mean_]
            out%change(:3, k) = [out%slope(out%at, k), dmean, &
                (out%slope(out%at, k) - out%value(3)*dmean)/mean_]
        end do
        out%value(LEAST) = minval(out%q)
        out%change(LEAST, :) = out%slope(minloc(out%q, dim=1), :)
        out%defect = mean_*out%area*1.0e6_dp/(power*neutron/reaction) - 1
        ! Peak load per relative change of density and temperature at the knots of the profiles
        do l = 1, m
            hat = [(knot_share(l, source%rho(k)), k=1, size(s))]
            out%knot(l, :) = matmul(load%matrix(out%at, :)*hat, ds)
        end do
    end subroutine solve

    subroutine reactions(r, s, slope)
        !! Reactions per volume and time [m^-3 s^-1] and the derivative in ln T
        real(dp), intent(in) :: r
        real(dp), intent(out) :: s, slope
        real(dp) :: n, t, rate_, drate
        n = interpolate(rho(:m), density(:m), r); t = interpolate(rho(:m), temperature(:m), r)
        s = 0; slope = 0
        ! Below the range of the fit, less than 1e-10 of the rate at 10 keV
        if (t < 0.2_dp) return
        call dt_reactivity(t, rate_, drate)
        s = tritium_fraction*(1 - tritium_fraction)*n**2*rate_
        slope = tritium_fraction*(1 - tritium_fraction)*n**2*drate*t
    end subroutine reactions

    real(dp) function knot_share(l, r) result(share)
        !! Hat function of knot l at r
        integer, intent(in) :: l
        real(dp), intent(in) :: r
        real(dp) :: y(m)
        y = 0; y(l) = 1
        share = interpolate(rho(:m), y, r)
    end function knot_share

    subroutine make_wall(coarser, half, points, shift)
        integer, intent(in) :: coarser
        logical, intent(in) :: half !! the source is mirrored, so half of the wall is enough
        real(dp), allocatable, intent(out) :: points(:, :, :), shift(:, :, :)
        real(dp), allocatable :: flat(:, :), again(:, :)
        character(:), allocatable :: message
        integer :: nt, nz, periods
        nt = wall_points(1)/coarser; nz = max(4, wall_points(2)/coarser); periods = nfp
        nz = nz + mod(nz, 2)
        if (axisymmetric) then
            periods = planes/coarser; nz = 1
        end if
        moves = .true.
        if (corners > 0) then
            if (.not. axisymmetric) call fail('wall_r and wall_z need an axisymmetric plasma')
            call polygon(nt, points)
            call neutron_wall_grid(points, periods, wall, reduce=half)
        else if (wall_distance > 0) then
            call neutron_wall_offset(eq, periods, wall_distance, nt, nz, points, shift)
            call neutron_wall_grid(points, periods, wall, shift, half)
        else if (index(wall_file, '.obj') > 0) then
            call neutron_wall_obj(trim(wall_file), 2*pi*maxval(sizes())/nt, wall, status)
            if (status /= 0) call fail('cannot read '//trim(wall_file))
            moves = .false.
        else
            call wall_surface_read(trim(wall_file), nfp, nt, 4, again, message)
            if (message /= '') call fail(message)
            if (axisymmetric .and. any(abs(hypot(again(1, nt + 1:2*nt), again(2, nt + 1:2*nt)) &
                - hypot(again(1, :nt), again(2, :nt))) > 1.0e-9_dp)) &
                call fail('a wall with n /= 0 around an axisymmetric plasma: use an OBJ file')
            call wall_surface_read(trim(wall_file), nfp, nt, nz, flat, message)
            points = reshape(flat, [3, nt, nz])
            call neutron_wall_grid(points, periods, wall, reduce=half)
        end if
    end subroutine make_wall

    function sizes() result(minor)
        !! Largest distance of the plasma edge from the axis, a length for the triangles of a wall
        use milca_flux_chart, only: flux_point_t
        real(dp) :: minor(16)
        type(flux_point_t) :: a, b
        integer :: k
        do k = 1, 16
            call eq%evaluate(1.0e-6_dp, 0.0_dp, 0.0_dp, a)
            call eq%evaluate(1.0_dp, 2*pi*k/16, 0.0_dp, b)
            minor(k) = norm2(b%x - a%x)
        end do
    end function sizes

    subroutine polygon(n, points)
        !! About n points on the polygon, its corners among them
        integer, intent(in) :: n
        real(dp), allocatable, intent(out) :: points(:, :, :)
        real(dp) :: a(2), b(2), length
        integer :: k, j, pieces, at, pass
        length = 0
        do pass = 1, 3
            at = 0
            do k = 1, corners
                a = [wall_r(k), wall_z(k)]
                b = [wall_r(mod(k, corners) + 1), wall_z(mod(k, corners) + 1)]
                if (pass == 1) length = length + norm2(b - a)
                if (pass == 1) cycle
                pieces = max(1, nint(n*norm2(b - a)/length))
                do j = 0, pieces - 1
                    at = at + 1
                    if (pass == 3) points(:, at, 1) = [a(1) + (b(1) - a(1))*j/pieces, 0.0_dp, &
                        a(2) + (b(2) - a(2))*j/pieces]
                end do
            end do
            if (pass == 2) allocate (points(3, at, 1))
        end do
    end subroutine polygon

    subroutine report
        real(dp) :: numerical, load_input(4)
        print '(a, f9.1, a, f9.1, a)', 'fusion power', 1.0e-6_dp*power, ' MW, in neutrons', &
            1.0e-6_dp*power*neutron/reaction, ' MW'
        print '(a, f9.1, a, i0, a, i0)', 'wall area', fine%area, ' m^2, cells ', size(fine%q), &
            ', each for ', fine%copies
        print '(a, f8.4, a, f8.2, a)', 'load of the whole wall over the source - 1:', fine%defect, &
            ', time', real(clock(2) - clock(1), dp)/rate, ' s'
        print '(/, a24, 4a10)', '', 'value', 'numerical', 'input', 'model'
        do i = 1, 4
            numerical = max(abs(fine%value(i) - coarse%value(i)), abs(fine%defect)*fine%value(i))
            load_input = [errors(1:2), errors(4), 0.0_dp]
            if (fusion_power > 0) load_input = [0.0_dp, 0.0_dp, errors(4), errors(2)]
            input = norm2(fine%change(i, :)*load_input)
            if (fusion_power > 0 .and. i /= FACTOR) &
                input = hypot(input, errors(3)*fine%value(i))
            print '(a24, 4f10.4)', labels(i), fine%value(i), numerical, input, &
                scatter(i)*fine%value(i)
        end do
        print '(a, f8.3, a, f8.3, a, f8.2, a)', 'peak at R =', hypot(fine%place(1), &
            fine%place(2)), ' m, Z =', fine%place(3), ' m, toroidal angle', &
            atan2(fine%place(2), fine%place(1))*180/pi, ' degree'
        print '(/, a)', 'damage of steel at the peak, usual value and range of published blankets'
        print '(a, 3f8.2)', 'displacements per atom and year ', damage*fine%value(PEAK)
        print '(a, f6.1, a, 3f8.2)', 'years of full power to', damage_limit, ' per atom ', &
            damage_limit/(damage*fine%value(PEAK))
        print '(/, a)', 'derivatives in ln density, ln temperature, distance [1/m] and, at fixed &
            &power, ln temperature'
        do i = 1, 4
            print '(a24, 4f10.4)', labels(i), fine%change(i, :)
        end do
        if (.not. moves) print '(a)', &
            'An OBJ wall has no direction of motion: the derivative in the distance is not known.'
        if (maxval(emission) > 0) return
        print '(/, a)', 'derivative of the peak load in ln density and ln temperature at rho'
        do i = 1, m
            print '(f8.3, 2f10.5)', rho(i), fine%knot(i, :)
        end do
    end subroutine report

    subroutine write_map
        open (newunit=io, file=trim(map_file), status='replace', action='write', iostat=status)
        if (status /= 0) call fail('cannot write '//trim(map_file))
        write (io, '(a, i0, a)') '# cells of the wall, each stands for ', wall%copies, &
            ' equal ones by symmetry'
        write (io, '(a)') '# x [m], y [m], z [m], area [m^2], load [MW/m^2], derivative in the &
            &distance [MW/m^3], in ln density, in ln temperature [MW/m^2]'
        do i = 1, size(fine%q)
            write (io, '(8es14.6)') wall%centre(:, i), norm2(wall%area(:, i)), fine%q(i), &
                fine%slope(i, [3, 1, 2])
        end do
        close (io)
    end subroutine write_map

    subroutine fail(message)
        character(*), intent(in) :: message
        write (error_unit, '(a)') 'neutron_load: '//message
        error stop 1
    end subroutine fail
end program neutron_load_program
