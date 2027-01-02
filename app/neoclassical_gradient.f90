!> Derivatives of the bootstrap current and of the neoclassical fluxes on one surface of a VMEC
!! equilibrium in the harmonics of |B| in Boozer angles, iota, G, I and the gradients
!! (docs/drift-kinetics.md, "Derivatives on a surface").
!! Usage: neoclassical_gradient INPUT, with INPUT the namelist &neoclassical of neoclassical_surfaces
!! and a namelist &gradient.
program neoclassical_gradient_program
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_flux_sfl, only: sfl_flux_t, sfl_flux_init, SFL_BOOZER
    use milca_bootstrap_current, only: bootstrap_plasma_t
    use milca_neoclassical_chart, only: neoclassical_surfaces, neoclassical_options_t, &
        neoclassical_surface_t, neoclassical_geometry, neoclassical_profiles, neoclassical_speeds, &
        neoclassical_coarser
    use milca_dk_ambipolar, only: ambipolar_surface_t, ambipolar_point_t, ambipolar_current, &
        ambipolar_root_t, ambipolar_refine, COARSER, AMBIPOLAR_OK
    use milca_dk_collop, only: COLLOP_FULL, COLLOP_MOMENTUM
    use milca_dk_moment, only: moment_table_t, moment_table, moment_rows_t, full_collisions, &
        MOMENT_OK
    use milca_dk_moment_gradient, only: moment_gradient_t, moment_flux_gradient, &
        moment_surface_gradient, moment_ambipolar, moment_ambipolar_gradient
    use milca_dk_surface, only: SURFACE_OK, SURFACE_NO_GPU
    use milca_dk_surface_adjoint, only: surface_target_t, surface_gradient_t
    use milca_dk_surface_gradient, only: surface_gradients
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), elementary = 1.602176634e-19_dp
    integer, parameter :: targets = 6, others = 7
    character(12), parameter :: names(targets) = [character(12) :: '<j.B>', 'Gamma_e', 'Gamma_i', &
        'Q_e', 'Q_i', 'dPhi/drho']
    character(1024) :: equilibrium = '', path, reason
    real(dp) :: s(100) = -1, density(10) = 0, electron_temperature(10) = 0, ion_temperature(10) = 0
    real(dp) :: effective_charge = 1, impurity_charge(10) = 0, impurity_mass(10) = 0
    integer :: helicity = 0, boozer(2) = [16, 12]
    logical :: classical = .true.
    type(neoclassical_options_t) :: options
    namelist /neoclassical/ equilibrium, s, density, electron_temperature, ion_temperature, &
        effective_charge, helicity, boozer, options, impurity_charge, impurity_mass, classical
    ! Harmonics cos(m theta - n nfp phi) of |B| [T] in right-handed (psi, theta, phi). step:
    ! central differences of solved surfaces with this relative change, 0: none. collisions: full,
    ! or momentum for the operator of the moment form. moment: the moment form instead. errors: of
    ! the resolution, from three coarser solutions
    integer :: m(50) = -1, n(50) = 0
    real(dp) :: step = 0
    character(16) :: collisions = 'full'
    logical :: moment = .false., errors = .true.
    namelist /gradient/ m, n, step, collisions, moment, errors
    type(vmec_flux_t) :: source
    type(sfl_flux_t) :: chart
    type(bootstrap_plasma_t) :: plasma
    type(neoclassical_options_t) :: given
    type(neoclassical_surface_t), allocatable :: found(:)
    type(ambipolar_surface_t) :: base
    real(dp) :: b0, asymmetry, er, values(targets), up(targets), down(targets), h, table_time
    real(dp), allocatable :: d(:, :), fine(:, :), band(:, :)
    integer :: io, status, k, nfp, count_, harmonics, solutions, direction
    integer(8) :: t0, t1, hz
    logical :: estimating = .false.
    if (command_argument_count() /= 1) call fail('usage: neoclassical_gradient INPUT')
    call get_command_argument(1, path)
    open (newunit=io, file=trim(path), status='old', action='read', iostat=status)
    if (status /= 0) call fail('cannot open '//trim(path))
    read (io, nml=neoclassical, iostat=status, iomsg=reason)
    if (status /= 0) call fail('namelist neoclassical: '//trim(reason))
    rewind (io)
    read (io, nml=gradient, iostat=status, iomsg=reason)
    if (status /= 0) call fail('namelist gradient: '//trim(reason))
    close (io)
    if (any(options%ion_charge /= 0)) call fail('derivatives only for one kind of ions')
    if (s(1) <= 0 .or. s(1) > 1) call fail('surface outside of 0 < s <= 1')
    if (collisions /= 'full' .and. collisions /= 'momentum') call fail('collisions: full or momentum')
    if (moment .and. options%gpu%bits /= 0) call fail('the moment form runs on the CPU only')
    ! Its speeds do not couple by scattering, which the Gauss points need
    if (moment .and. options%elements == 0) options%elements = 6
    call vmec_flux_read(trim(equilibrium), 1.0_dp, source, status, reason)
    if (status /= 0) call fail(trim(equilibrium)//': '//trim(reason))
    nfp = source%state%nfp
    call sfl_flux_init(chart, source, SFL_BOOZER, nfp, 51, boozer(1), boozer(2), 4*boozer(1) + 1, &
        4*boozer(2) + 1, status)
    if (status /= 0) call fail('Boozer angles')
    plasma = bootstrap_plasma_t(density, electron_temperature, ion_temperature, effective_charge, &
        helicity)
    options%symmetry = 0
    call surface_of(options)
    if (options%ambipolar) then
        call neoclassical_surfaces(chart, nfp, source%b0, [sqrt(s(1))], plasma, options, found, status)
        if (status /= 0) call fail('no electric field')
        er = -found(1)%potential
    else
        er = -2*sqrt(s(1))*sum([(k*options%potential(k + 1)*s(1)**(k - 1), k=1, 9)])
    end if
    harmonics = count(m >= 0)
    count_ = harmonics + others
    allocate (d(count_, targets))
    call derive()
    if (moment) print '(a, f9.2)', '# time of the table [s] ', table_time
    print '(a, f9.2, a, i6)', '# time of the derivatives [s] ', real(t1 - t0, dp)/hz, &
        ', FGMRES iterations ', solutions
    print '(a, f8.5, a, 3f12.6, es14.6)', '# s ', s(1), ', iota, G, I [T m], dPhi/drho [V] ', iota(), &
        covariant(), -er
    print '(a)', '# <j.B> [T A/m^2], <Gamma.grad rho> [m^-3 s^-1], <Q.grad rho> [W/m^3], dPhi/drho [V]'
    if (.not. options%ambipolar) print '(a)', '# dPhi/drho fixed'
    print '(a16, *(a15))', '', names
    print '(a16, *(es15.6))', 'value', values
    do k = 1, count_
        print '(a16, *(es15.6))', label(k), d(k, :)
        if (step > 0 .and. .not. moment) then
            h = step*size_of(k)
            call solved(changed(base, k, h), b0_of(k, h), up)
            call solved(changed(base, k, -h), b0_of(k, -h), down)
            print '(a16, *(es15.6))', '  difference', (up - down)/(2*h)
        end if
    end do
    if (errors) call error_lines()
contains
    subroutine surface_of(opt)
        ! Surface, profiles and speed grid with the resolution opt
        type(neoclassical_options_t), intent(in) :: opt
        call neoclassical_speeds(opt, base%grid, status)
        if (status /= 0) call fail('speed grid')
        base%n_leg = opt%legendre; base%gpu = opt%gpu
        base%model = merge(COLLOP_FULL, COLLOP_MOMENTUM, collisions == 'full')
        call neoclassical_geometry(chart, nfp, source%b0, sqrt(s(1)), 0, opt, base, b0, asymmetry, &
            status)
        if (status == 0) call neoclassical_profiles(plasma, opt, sqrt(s(1)), base, status)
        if (status /= 0) call fail('surface')
    end subroutine surface_of

    subroutine derive()
        ! values and d on base, with the electric field next to er
        type(ambipolar_point_t) :: p
        call system_clock(t0, hz)
        if (moment) then
            call fast()
        else
            if (options%ambipolar) then
                call ambipolar_refine(base, er, 1.0e-7_dp*abs(er), p, status)
                if (status /= AMBIPOLAR_OK) call fail('electric field')
            end if
            call derivatives(base, values, d)
        end if
        call system_clock(t1)
    end subroutine derive

    subroutine error_lines()
        ! Twice the sum of the changes with coarser_resolution, of the values and the derivatives
        real(dp) :: field
        estimating = .true.; field = er
        fine = reshape([values, transpose(d)], [targets, count_ + 1])
        allocate (band(targets, count_ + 1), source=0.0_dp)
        do direction = 1, COARSER
            given = options; er = field
            call neoclassical_coarser(direction, given, status)
            if (status /= 0) call fail('the resolution is the lowest')
            call surface_of(given)
            call derive()
            band = band + 2*abs(reshape([values, transpose(d)], [targets, count_ + 1]) - fine)
        end do
        print '(a)', '# Numerical errors of the resolution in the same columns, estimated'
        do k = 0, count_
            if (k == 0) print '(a, a10, *(es15.6))', '# error ', 'value', band(:, 1)
            if (k > 0) print '(a, a15, *(es15.6))', '# error ', label(k), band(:, k + 1)
        end do
    end subroutine error_lines

    pure real(dp) function iota()
        iota = 1/base%q
    end function iota

    pure function covariant() result(gi)
        ! G and I [T m] from kappa = iota b0/(G + iota I)
        real(dp) :: gi(2)
        gi(1) = b0/(base%q*base%kappa)/(1 + base%i_over_g/base%q)
        gi(2) = gi(1)*base%i_over_g
    end function covariant

    character(16) function label(i)
        integer, intent(in) :: i
        character(16), parameter :: rest(others) = [character(16) :: 'iota', 'G', 'I', &
            'd ln n_e/drho', 'd ln n_i/drho', 'd ln T_e/drho', 'd ln T_i/drho']
        if (i <= harmonics) then
            write (label, '(a, i0, a, i0, a)') 'B(', m(i), ',', n(i), ')'
        else
            label = rest(i - harmonics)
        end if
    end function label

    pure real(dp) function size_of(i)
        integer, intent(in) :: i
        real(dp) :: gi(2)
        gi = covariant()
        size_of = b0
        if (i == harmonics + 1) size_of = iota()
        if (i == harmonics + 2 .or. i == harmonics + 3) size_of = gi(1)
        if (i > harmonics + 3) size_of = 1
    end function size_of

    function wave(i) result(c)
        integer, intent(in) :: i
        real(dp) :: c(size(base%b, 1), size(base%b, 2))
        integer :: j, l
        do l = 1, size(c, 2)
            do j = 1, size(c, 1)
                c(j, l) = cos(2*pi*(m(i)*(j - 1)/real(size(c, 1), dp) - n(i)*(l - 1)/real(size(c, 2), dp)))
            end do
        end do
    end function wave

    real(dp) function b0_of(i, h)
        integer, intent(in) :: i
        real(dp), intent(in) :: h
        b0_of = b0
        if (i <= harmonics) b0_of = b0 + h*sum(wave(i))/size(base%b)
    end function b0_of

    function changed(from, i, h) result(c)
        type(ambipolar_surface_t), intent(in) :: from
        integer, intent(in) :: i
        real(dp), intent(in) :: h
        type(ambipolar_surface_t) :: c
        real(dp) :: gi(2), io, field
        c = from; gi = covariant(); io = iota(); field = b0_of(i, h)
        if (i <= harmonics) c%b = (b0*from%b + h*wave(i))/field
        select case (i - harmonics)
        case (1); io = io + h
        case (2, 3); gi(i - harmonics - 1) = gi(i - harmonics - 1) + h
        case (4, 5); c%dln_n(i - harmonics - 3) = c%dln_n(i - harmonics - 3) + h
        case (6, 7); c%dln_t(i - harmonics - 5) = c%dln_t(i - harmonics - 5) + h
        end select
        c%q = 1/io; c%i_over_g = gi(2)/gi(1); c%kappa = io*field/(gi(1) + io*gi(2))
    end function changed

    function wanted() result(w)
        ! W in the units of ambipolar_surface_t
        type(surface_target_t) :: w(targets)
        integer :: i
        do i = 1, targets
            allocate (w(i)%particle(2), w(i)%energy(2), w(i)%flow(2), source=0.0_dp)
        end do
        w(1)%flow = b0*elementary*base%species%z*base%species%n
        w(2)%particle(1) = 1/base%psi_r; w(3)%particle(2) = 1/base%psi_r
        w(4)%energy(1) = 1/base%psi_r; w(5)%energy(2) = 1/base%psi_r
        w(6)%field = -1
    end function wanted

    function physical(g, value, current) result(row)
        ! From b = B/b0, q, I/G and kappa to the harmonics, iota, G and I
        class(surface_gradient_t), intent(in) :: g
        real(dp), intent(in) :: value
        logical, intent(in) :: current
        real(dp) :: row(count_), gi(2), io, mean
        integer :: i
        gi = covariant(); io = iota()
        do i = 1, harmonics
            mean = sum(wave(i))/size(base%b)
            row(i) = sum(g%b*(wave(i) - base%b*mean))/b0 + g%kappa*base%kappa*mean/b0
            if (current) row(i) = row(i) + value*mean/b0
        end do
        associate (r => row(harmonics + 1:), total => gi(1) + io*gi(2))
            r(1) = -g%q/io**2 + g%kappa*base%kappa*(1/io - gi(2)/total)
            r(2) = -g%i_over_g*base%i_over_g/gi(1) - g%kappa*base%kappa/total
            r(3) = g%i_over_g/gi(1) - g%kappa*base%kappa*io/total
            r(4:5) = g%dln_n
            r(6:7) = g%dln_t
        end associate
    end function physical

    subroutine derivatives(at, value, rows)
        type(ambipolar_surface_t), intent(in) :: at
        real(dp), intent(out) :: value(:), rows(:, :)
        type(surface_gradient_t) :: g(targets)
        integer :: i, last
        last = merge(targets, targets - 1, options%ambipolar)
        value = 0; rows = 0
        associate (w => wanted())
            call surface_gradients(at, er, w(:last), options%ambipolar, value(:last), g(:last), &
                solutions, status)
        end associate
        if (status == SURFACE_NO_GPU) call fail('options%gpu: no GPU in this build or too little memory')
        if (status /= SURFACE_OK) call fail('derivatives')
        do i = 1, last
            rows(:, i) = physical(g(i), value(i), i == 1)
        end do
        if (.not. options%ambipolar) value(targets) = -er
    end subroutine derivatives

    subroutine solved(at, field, value)
        ! Values of a changed surface with its own electric field
        type(ambipolar_surface_t), intent(in) :: at
        real(dp), intent(in) :: field
        real(dp), intent(out) :: value(:)
        type(ambipolar_point_t) :: p
        type(surface_gradient_t) :: g(1)
        real(dp) :: x
        integer :: its
        x = er
        if (options%ambipolar) call ambipolar_refine(at, x, 1.0e-7_dp*abs(x), p, status)
        if (status /= AMBIPOLAR_OK) call fail('electric field')
        call ambipolar_current(at, x, p, status)
        if (status /= AMBIPOLAR_OK) call fail('difference')
        associate (w => wanted())
            call surface_gradients(at, x, w(1:1), .false., value(1:1), g, its, status)
        end associate
        if (status /= SURFACE_OK) call fail('difference')
        value(1) = value(1)*field/b0
        value(2:3) = p%gamma_r; value(4:5) = p%q_r; value(6) = -x
    end subroutine solved

    subroutine fast()
        ! The moment form, with its own electric field
        type(moment_table_t) :: table
        type(moment_gradient_t) :: g
        type(ambipolar_root_t) :: r
        type(moment_rows_t) :: rows
        real(dp) :: low, high
        integer :: i, last, nodes
        integer(8) :: a
        call system_clock(a)
        call full_collisions(base%species, base%lnlambda, base%grid, rows, status)
        if (status /= MOMENT_OK) call fail('collisions')
        ! Four nodes per decade around the collisionalities of the plasma
        low = log10(minval(rows%nu)) - 0.5_dp; high = log10(maxval(rows%nu)) + 0.5_dp
        nodes = ceiling(4*(high - low))
        call moment_table(base%b, base%nper, base%q, base%i_over_g, base%kappa, base%n_leg, &
            [(10**(low + (high - low)*i/nodes), i=0, nodes)], &
            [(abs(base%kappa)*10**(-5 + i/5.0_dp), i=0, 30)], table, status)
        if (status /= MOMENT_OK) call fail('table: a collisionality below what the harmonics and Legendre polynomials resolve')
        if (options%ambipolar) then
            call moment_ambipolar(base, table, [(er*i/8.0_dp, i=merge(-24, 24, er > 0), &
                merge(24, -24, er > 0), merge(1, -1, er > 0))], 1.0e-6_dp*abs(er), r, status)
            if (status /= AMBIPOLAR_OK) call fail('electric field of the moment form')
            er = r%er
        end if
        call system_clock(t0)
        table_time = real(t0 - a, dp)/hz
        last = merge(targets, targets - 1, options%ambipolar)
        values = 0; d = 0; solutions = 0
        associate (w => wanted())
            do i = 1, last
                if (options%ambipolar) then
                    call moment_ambipolar_gradient(base, table, er, w(i), values(i), g, status)
                else
                    call moment_flux_gradient(base, table, er, w(i), values(i), g, status)
                    if (status == MOMENT_OK) call moment_surface_gradient(base, table, g, status)
                end if
                if (status /= MOMENT_OK) call fail('derivatives of the moment form')
                d(:, i) = physical(g, values(i), i == 1)
            end do
        end associate
        if (.not. options%ambipolar) values(targets) = -er
    end subroutine fast

    subroutine fail(message)
        character(*), intent(in) :: message
        if (estimating) then
            print '(a)', '# error unknown: '//message
            stop
        end if
        write (error_unit, '(a)') 'neoclassical_gradient: '//message
        error stop 1
    end subroutine fail
end program neoclassical_gradient_program
