!> Start of a plasma with electron cyclotron waves: energy of single electrons in the beam and the
!! absorption of a thin cold plasma in one and in many passes (docs/cyclotron-start-up.md).
!! Usage: ec_startup INPUT, with INPUT a namelist &startup
!! (doc/user/mhd/electron-cyclotron-start-up.md, examples/heating/start_up.nml).
program ec_startup
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use milca_ec_waves, only: EC_O_MODE, EC_X_MODE, EC_REST_ENERGY
    use milca_ec_startup
    implicit none
    real(dp), parameter :: ionisation = 13.6_dp ! eV, hydrogen atom
    integer, parameter :: most = 100
    ! Frequency [Hz], power [W] of a beam with the 1/e radius [m] of its field at the resonance, major
    ! radius of the resonance [m], and the fraction that a pass loses outside of the plasma
    real(dp) :: frequency = 0, power = 0, radius = 0, major = 0, loss = 0.02_dp
    ! States of the plasma: density [m^-3] and electron temperature [eV] on the line of sight
    real(dp) :: density(most) = -1, temperature(most) = -1
    namelist /startup/ frequency, power, radius, major, loss, density, temperature
    character(1024) :: arg, reason
    real(dp) :: strength, widest, tau, one
    integer :: io, status, n, i, k
    integer, parameter :: mode(4) = [EC_O_MODE, EC_X_MODE, EC_O_MODE, EC_X_MODE]
    integer, parameter :: harmonic(4) = [1, 2, 2, 3]
    character(2), parameter :: name(4) = ['O1', 'X2', 'O2', 'X3']
    if (command_argument_count() /= 1) call fail('usage: ec_startup INPUT')
    call get_command_argument(1, arg)
    open (newunit=io, file=trim(arg), status='old', action='read', iostat=status)
    if (status /= 0) call fail('cannot open '//trim(arg))
    read (io, nml=startup, iostat=status, iomsg=reason)
    if (status /= 0) call fail('namelist startup: '//trim(reason))
    close (io)
    if (.not. (frequency > 0 .and. power > 0 .and. radius > 0 .and. major > 0)) &
        call fail('frequency, power, radius and major must be positive')
    if (loss <= 0 .or. loss > 1) call fail('loss must be above 0 and at most 1')
    strength = startup_strength(power, radius, frequency)
    print '(a, es12.4)', '# strength of the wave, e E/(m omega c)', strength
    print '(a)', '# X mode across B, electrons at rest, one slow way through the beam'
    print '(a)', '# harmonic   largest gain [eV]   over 13.6 eV   width of the resonance [mm]'
    do n = 1, 3
        widest = startup_window(n, strength)
        print '(i8, f18.2, f16.2, f20.3)', n, 2*widest*EC_REST_ENERGY, &
            2*widest*EC_REST_ENERGY/ionisation, 1.0e3_dp*widest*major
    end do
    n = count(density > 0)
    if (n /= count(temperature > 0)) call fail('density and temperature need the same number of values')
    if (n == 0) stop
    print '(a)', '#  n [m^-3]     T_e [eV]  mode  optical depth   one pass    all passes'
    do i = 1, n
        do k = 1, 4
            tau = startup_depth(mode(k), harmonic(k), frequency, density(i), temperature(i), major)
            one = -expm1_of(-tau)
            ! Geometric series over passes of equal absorption and loss
            print '(es11.3, f12.1, 4x, a, 3es14.4)', density(i), temperature(i), name(k), tau, one, &
                one/(one + (1 - one)*loss)
        end do
    end do
contains
    pure real(dp) function expm1_of(x) result(y)
        real(dp), intent(in) :: x
        y = merge(x + x**2/2, exp(x) - 1, abs(x) < 1.0e-5_dp)
    end function expm1_of

    subroutine fail(message)
        character(*), intent(in) :: message
        write (error_unit, '(a)') 'ec_startup: '//message
        error stop 1
    end subroutine fail
end program ec_startup
