!> Conversion of an O mode beam into the slow X mode and the electron Bernstein wave in front of an
!! overdense plasma (docs/cyclotron-wave-conversion.md).
!! Usage: ec_conversion INPUT, with INPUT a namelist &conversion
!! (doc/user/mhd/electron-cyclotron-conversion.md, examples/heating/conversion.nml).
program ec_conversion
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use milca_ec_waves, only: EC_O_MODE, EC_X_MODE, EC_REST_ENERGY
    use milca_ec_slab
    use milca_ec_warm_slab, only: ec_warm_t, ec_warm_scatter
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), degree = pi/180, light = 299792458.0_dp
    integer, parameter :: most = 1000
    ! Layer: frequency [Hz], field along the layer [T] with its angle to z [deg] at the nodes,
    ! position [m] and density [m^-3] from the edge inwards, or the scale length [m] of a linear
    ! profile, electron temperature [eV] at the conversion, collision frequency [1/s]
    real(dp) :: frequency = 0, field(most) = 0, pitch(most) = 0, position(most) = -1
    real(dp) :: density(most) = 0, scale_length = 0, temperature = 0, collisions = 0
    character(1) :: mode = 'O'
    ! Beam: index along y and along z (the direction of the field at pitch 0), optimal if above 1,
    ! and 1/e radii of the field [m] along the layer and in the plane of incidence, 0 for infinite
    real(dp) :: ny = 0, nz = 2, waist(2) = 0
    ! Density fluctuations at the cut-off over the density, their correlation length [m] across B
    real(dp) :: fluctuation = 0, correlation = 0.02_dp
    ! Angles around the beam for the map, in points and largest change of the index
    integer :: points = 0
    real(dp) :: span = 0.2_dp, tolerance = 1.0e-9_dp
    namelist /conversion/ frequency, field, pitch, position, density, scale_length, temperature, &
        collisions, mode, ny, nz, waist, fluctuation, correlation, points, span, tolerance
    type(ec_slab_t) :: slab
    type(ec_warm_t) :: warm
    character(1024) :: arg, reason
    real(dp), allocatable :: x(:), dense(:), y(:, :)
    real(dp) :: k0, critical, resonant, power, back(2), formula, lower, ycut, length
    complex(dp) :: into(2, 2), out(2, 2), b(2)
    integer :: io, status, n, i, j, which
    real(dp), parameter :: charge = 1.602176634e-19_dp, mass = EC_REST_ENERGY*charge/light**2
    if (command_argument_count() /= 1) call fail('usage: ec_conversion INPUT')
    call get_command_argument(1, arg)
    open (newunit=io, file=trim(arg), status='old', action='read', iostat=status)
    if (status /= 0) call fail('cannot open '//trim(arg))
    read (io, nml=conversion, iostat=status, iomsg=reason)
    if (status /= 0) call fail('namelist conversion: '//trim(reason))
    close (io)
    if (.not. frequency > 0) call fail('frequency must be positive')
    if (index('OX', mode) == 0) call fail('mode must be O or X')
    which = merge(EC_O_MODE, EC_X_MODE, mode == 'O')
    k0 = 2*pi*frequency/light
    critical = 8.8541878188e-12_dp*mass*(2*pi*frequency/charge)**2
    resonant = 2*pi*frequency*mass/charge
    call layer()
    call ec_slab(x, dense, y, slab, status)
    if (status /= EC_SLAB_OK) call fail('profile of the layer')
    slab%damping = collisions/(2*pi*frequency)
    call cutoff(length, ycut)
    if (nz > 1) nz = sqrt(ycut/(1 + ycut))
    call ec_slab_beam(slab, ny, nz, k0*waist, which, power, back, status, tolerance)
    if (status /= EC_SLAB_OK) call fail('no solution for the layer, status 2 is a resonance on a node')
    call ec_slab_beam(slab, ny, nz, k0*waist, which, lower, back, status, 100*tolerance)
    print '(a, es12.4)', 'k0 times density scale length', length
    print '(a, f12.6)', 'field over resonant field    ', ycut
    print '(a, 2f12.6)', 'index along y and z          ', ny, nz
    print '(a, f12.6, es12.2)', 'converted, numerical error   ', power, abs(power - lower)
    print '(a, f12.6)', 'reflected as O mode          ', back(1)
    print '(a, f12.6)', 'reflected as X mode          ', back(2)
    if (fluctuation > 0) then
        call ec_slab_rough(slab, ny, nz, k0*waist, fluctuation*length/(k0*correlation), which, power, &
            back, status, tolerance)
        if (status /= EC_SLAB_OK) call fail('no solution for the tilted layer')
        print '(a, f12.6)', 'converted, rough cut-off     ', power
    end if
    if (mode == 'O' .and. all(.not. waist > 0)) then
        formula = ec_mjolhus(length, ycut, ny, nz)
        print '(a, f12.6)', 'formula of a long gradient   ', formula
    end if
    if (temperature > 0) then
        call ec_warm_scatter(slab, ny, nz, EC_REST_ENERGY/temperature, 4.0_dp, 0.05_dp, warm, status)
        if (status /= EC_SLAB_OK) call fail('warm plasma')
        call ec_vacuum_mix(ny, nz, y(:, 1), into, out)
        b = matmul(conjg(transpose(out)), matmul(warm%s, into(:, which)))
        print '(a, f12.6)', 'plane wave, warm plasma      ', 1 - sum(abs(b)**2)
    end if
    if (points > 1) then
        print '(a)', '#     N_y       N_z       converted'
        do i = 1, points
            do j = 1, points
                call ec_slab_beam(slab, ny + span*(2.0_dp*(i - 1)/(points - 1) - 1), &
                    nz + span*(2.0_dp*(j - 1)/(points - 1) - 1), k0*waist, which, power, back, &
                    status, tolerance)
                print '(2f10.5, f14.6)', ny + span*(2.0_dp*(i - 1)/(points - 1) - 1), &
                    nz + span*(2.0_dp*(j - 1)/(points - 1) - 1), merge(power, 0.0_dp, &
                    status == EC_SLAB_OK)
            end do
        end do
    end if
contains
    subroutine layer()
        ! Nodes in units of 1/k0, for a linear profile up to where all waves are evanescent
        real(dp) :: field0
        n = count(position >= 0)
        if (scale_length > 0) then
            field0 = field(1)/resonant
            x = [(((1 + field0)*k0*scale_length + 15)*i/3, i=0, 3)]
            dense = x/(k0*scale_length)
            y = spread(field0*[0.0_dp, sin(pitch(1)*degree), cos(pitch(1)*degree)], 2, 4)
        else
            if (n < 4) call fail('position and density need four nodes, or give scale_length')
            x = k0*(position(:n) - position(1)); dense = density(:n)/critical
            allocate (y(3, n))
            y(1, :) = 0
            y(2, :) = field(:n)/resonant*sin(pitch(:n)*degree)
            y(3, :) = field(:n)/resonant*cos(pitch(:n)*degree)
        end if
    end subroutine layer

    subroutine cutoff(length, y0)
        ! Scale length X/X' times k0 and field where X = 1, by bisection
        real(dp), intent(out) :: length, y0
        complex(dp) :: d, v(3)
        real(dp) :: low, high, h
        integer :: k, it
        length = 0; y0 = norm2(y(:, 1))
        k = findloc(dense >= 1, .true., 1) - 1
        if (k < 1) call fail('the density stays below the cut-off of the O mode')
        low = x(k); high = x(k + 1)
        do it = 1, 60
            call ec_slab_point(slab, k, cmplx((low + high)/2, 0, dp), d, v)
            if (real(d) < 1) then
                low = (low + high)/2
            else
                high = (low + high)/2
            end if
        end do
        h = 1.0e-4_dp*(x(k + 1) - x(k))
        y0 = norm2(real(v))
        call ec_slab_point(slab, k, cmplx(low + h, 0, dp), d, v); length = real(d)
        call ec_slab_point(slab, k, cmplx(low - h, 0, dp), d, v); length = 2*h/(length - real(d))
    end subroutine cutoff

    subroutine fail(message)
        character(*), intent(in) :: message
        write (error_unit, '(a)') 'ec_conversion: '//message
        error stop 1
    end subroutine fail
end program ec_conversion
