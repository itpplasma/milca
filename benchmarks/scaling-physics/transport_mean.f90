!! Energy confinement time calculated by profile_transport for every row of a table of tokamak discharges
!! and its changes with the inputs that the table does not hold (protocol.md, section 3).
!!
!! Usage: transport_mean groups.csv OUTPUT.csv [RADII PER_DEVICE [CELLS]]. RADII > 0: fluxes from linear gyrokinetic
!! modes at so many radii, for PER_DEVICE rows of each device next to the quantiles of ln(tau/tau_IPB98).
!! PER_DEVICE = 0: all rows. CELLS: of the profiles, default 60.
!! Columns added: TAUSIM [s], and S_... = d ln TAUSIM for one standard deviation of each input.
!! No coefficient is fitted to confinement times.
program transport_mean
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use milca_profile_case, only: profile_case_t, profile_case_build, profile_case_solve
    use milca_profile_geometry, only: profile_geometry_t
    use milca_profile_transport, only: profile_input_t, profile_state_t, profile_observables, inputs, observables, &
        composition
    use scaling_table, only: read_table, split
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4e-7_dp*pi, qe = 1.602176634e-19_dp, edge = 0.9_dp
    integer, parameter :: known = 7, varied = 4
    !> Standard deviations: the published ranges of spread_input, and 0.5 of ln of the edge pressure: 0.35
    !! against four measured heights and 1.6 times 0.32 between the calculated ones and the law below
    integer, parameter :: which(known) = [6, 7, 8, 9, 10, 11, 0]
    real(dp), parameter :: one(known) = [0.3_dp, 0.68_dp, 0.25_dp, 0.92_dp, 0.69_dp, 0.2_dp, 0.5_dp]
    character(*), parameter :: header = ',TAUSIM,S_LIMIT_I,S_STIFF_I,S_LIMIT_E,S_STIFF_E,S_RESIDUAL,S_COLLISION,' &
        //'S_EDGE,S_SHARE,S_ZEFF,S_WIDTH,S_PEAK'
    character(1024) :: source, target, argument
    character(4096), allocatable :: lines(:)
    character(32), allocatable :: cell(:)
    integer :: io, n, k, radii, per, failed, cells
    real(dp), allocatable :: v(:, :), tau(:, :)
    logical, allocatable :: wanted(:)
    character(8), parameter :: names(10) = [character(8) :: 'IP', 'BT', 'NEL', 'PLTH', 'RGEO', 'DELTA1', 'KAPPAA', &
        'EPS', 'MEFF', 'TAUTH']
    call get_command_argument(1, source); call get_command_argument(2, target)
    radii = 0; per = 0; cells = 60
    if (command_argument_count() >= 4) then
        call get_command_argument(3, argument); read (argument, *) radii
        call get_command_argument(4, argument); read (argument, *) per
        call get_command_argument(5, argument)
        if (argument /= '') read (argument, *) cells
    end if
    call read_table(source, names, lines, v)
    n = size(v, 2); allocate (tau(1 + known + varied, n), wanted(n)); wanted = .true.
    v = abs(v)
    if (per > 0) call choose()
    tau = 0; failed = 0
    !$omp parallel do schedule(dynamic) reduction(+:failed)
    do k = 1, n
        if (wanted(k)) call row(v(:, k), tau(:, k))
        if (wanted(k) .and. .not. tau(1, k) > 0) failed = failed + 1
    end do
    !$omp end parallel do
    open (newunit=io, file=target, status='replace', action='write')
    write (io, '(a)') trim(lines(1))//header
    do k = 1, n
        if (tau(1, k) > 0) write (io, '(a, *(",", es12.5))') trim(lines(k + 1)), tau(:, k)
    end do
    close (io)
    write (error_unit, '(i0, a, i0)') count(wanted), ' rows, no steady state in ', failed
contains
    subroutine row(x, result)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: result(:)
        real(dp) :: ln_tau, slope(inputs + 1), other, unused(inputs + 1)
        integer :: i
        logical :: good
        real(dp), parameter :: normal(varied) = [0.5_dp, 2.0_dp, 0.4_dp, 0.3_dp], change(varied) = [0.2_dp, 1.0_dp, 0.1_dp, 0.2_dp]
        real(dp) :: p(varied)
        result = 0
        call steady(x, normal, radii, ln_tau, slope, good)
        if (.not. good) return
        result(1) = exp(ln_tau)
        ! The modes keep the sensitivities of the closed laws
        if (radii > 0) call steady(x, normal, 0, ln_tau, slope, good)
        if (.not. good) result(1) = 0
        if (.not. good) return
        result(2:known) = slope(which(:known - 1))*one(:known - 1)
        result(1 + known) = slope(inputs + 1)*one(known)
        do i = 1, varied
            p = normal; p(i) = p(i) + change(i)
            call steady(x, p, 0, other, unused, good)
            if (.not. good) result(1) = 0
            result(1 + known + i) = other - ln_tau
        end do
    end subroutine row

    subroutine steady(x, p, modes, ln_tau, slope, good)
        !! x: as names. p: share of the heat for the electrons, Z_eff, width of the heating, drop of the density
        !! to rho = 1. slope: d ln tau/d ln input, last one: temperature at the edge
        real(dp), intent(in) :: x(:), p(:)
        integer, intent(in) :: modes
        real(dp), intent(out) :: ln_tau, slope(:)
        logical, intent(out) :: good
        type(profile_case_t) :: case
        type(profile_geometry_t) :: g
        type(profile_input_t) :: input
        type(profile_state_t) :: state
        character(:), allocatable :: message
        real(dp) :: a, power, bp, q, pressure, main, ions, pair, n0, n1, value(observables), change(observables, inputs), w
        good = .false.; ln_tau = 0; slope = 0
        a = x(8)*x(5); power = x(4)*1e6_dp
        case%major = x(5); case%minor = a; case%elongation = x(7); case%field = x(2); case%edge = edge; case%cells = cells
        q = pi*a**2*x(2)*(1 + x(7)**2)/(mu0*x(5)*x(1)*1e6_dp)
        case%iota(:2) = [1.0_dp, 1/q - 1]
        ! The line average of 1 - p rho^2
        n0 = x(3)*1e19_dp/(1 - p(4)/3); n1 = n0*(1 - p(4)*edge**2)
        case%density(:2) = [n0, -n0*p(4)]
        case%power_e = p(1)*power; case%power_i = (1 - p(1))*power; case%width_e = p(3); case%width_i = p(3)
        case%model%mass = x(9); case%model%zeff = p(2); case%model%impurity_charge = 6
        call composition(case%model, main, ions, pair)
        ! Pressure of an edge barrier with the width 0.076 beta_p^0.5 of EPED and beta_N = 8.12 width^(3/4), the
        ! mean of the heights that MILCA calculates for ITER, JET, Alcator C-Mod and two DIII-D plasmas
        bp = mu0*x(1)*1e6_dp/(2*pi*a*sqrt((1 + x(7)**2)/2))
        pressure = (8.12_dp*0.076_dp**0.75_dp*x(1)*x(2)/(100*a)*bp**(-0.75_dp))**1.6_dp/(2*mu0)
        case%edge_te = pressure/(n1*(1 + ions)*qe); case%edge_ti = case%edge_te; case%centre = 3*case%edge_te
        case%mode_radii = modes
        call profile_case_build(case, case%cells, g, input, message)
        if (message /= '') return
        call profile_case_solve(case, g, input, state, message)
        if (message /= '') return
        call profile_observables(g, case%model, input, state, value, change)
        ! Outside of the edge the pressure falls linearly in rho to zero: mean over the volume
        ! integral_e^1 (1 - r)/(1 - e) 2 r dr = (1 - e)(1 + 2 e)/3
        w = 1.5_dp*pressure*2*pi**2*x(5)*a**2*x(7)*(1 - edge)*(1 + 2*edge)/3
        ln_tau = log((value(4) + w)/power)
        slope(:inputs) = change(4, :)*value(4)/(value(4) + w)
        slope(inputs + 1) = slope(4) + slope(5) + w/(value(4) + w)
        good = .true.
    end subroutine steady

    subroutine choose()
        ! For each device the rows at equally spaced quantiles of tau over IPB98(y,2)
        real(dp) :: h(n)
        character(32) :: device(n)
        integer, allocatable :: at(:)
        integer :: i, j, m, place
        logical :: done(n)
        h = log(v(10, :)) - matmul([0.93_dp, 0.15_dp, 0.41_dp, -0.69_dp, 1.97_dp, 0.0_dp, 0.78_dp, 0.58_dp, 0.19_dp], log(v(:9, :)))
        cell = split(lines(1)); place = findloc(cell, 'DEVICE', 1)
        do i = 1, n
            cell = split(lines(i + 1)); device(i) = cell(place)
        end do
        done = .false.; wanted = .false.
        do i = 1, n
            if (done(i)) cycle
            at = pack([(j, j=1, n)], device == device(i)); done(at) = .true.
            do m = 1, per
                ! The row whose rank is next to the quantile (m - 1/2)/per
                j = minloc([(abs(count(h(at) < h(at(j))) - nint((m - 0.5_dp)/per*size(at) - 0.5_dp)), j=1, size(at))], 1)
                wanted(at(j)) = .true.
            end do
        end do
    end subroutine choose
end program transport_mean
