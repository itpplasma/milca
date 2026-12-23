!> COBRAVMEC files in MILCA.
!!   milca_cobravmec IN_COBRA.EXT [F]                  runs a COBRAVMEC case in place of
!!       xcobravmec: reads wout_EXT.nc, writes cobra_grate.EXT, F: no screen output
!!   milca_cobravmec to-milca IN_COBRA.EXT INPUT       input file of mhd_stability
!!   milca_cobravmec from-milca INPUT IN_COBRA.EXT     files of COBRAVMEC
program milca_cobravmec
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_stability_driver, density_of_cells => pack
    use milca_ideal_flux, only: flux_point_t
    use milca_ideal_flux_vmec, only: vmec_flux_t
    use milca_vmec_state, only: vmec_state_jet
    use milca_local_ballooning, only: ballooning_t, local_ballooning
    use milca_cobravmec_files
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), degree = pi/180
    character(1024) :: args(3) = ''
    integer :: k
    do k = 1, min(3, command_argument_count())
        call get_command_argument(k, args(k))
    end do
    select case (args(1))
    case ('', '-h', '/h')
        call usage()
    case ('to-milca')
        if (command_argument_count() /= 3) call usage()
        call to_milca(trim(args(2)), trim(args(3)))
    case ('from-milca')
        if (command_argument_count() /= 3) call usage()
        call from_milca(trim(args(2)), trim(args(3)))
    case default
        call run(trim(args(1)), scan(args(2)(1:1), 'fF') == 0)
    end select
contains
    subroutine run(input, screen)
        character(*), intent(in) :: input
        logical, intent(in) :: screen
        type(cobra_t) :: c
        type(vmec_flux_t) :: eq
        type(flux_point_t) :: pt
        type(ballooning_t) :: r
        real(dp) :: length, field, rho, zeta, theta, alpha, rate, rj(10), zj(10), lj(10)
        integer :: i, j, l, ns, unit, status
        integer, allocatable :: list(:)
        call open_case(input, c, eq, length, field, ns)
        list = pack(c%surface, c%surface > 1)
        open(newunit=unit, file='cobra_grate.'//trim(c%extension), status='replace', &
            action='write', iostat=status)
        if (status /= 0) call fail('cannot write cobra_grate.'//trim(c%extension))
        do i = 1, size(c%theta)
            do j = 1, size(c%zeta)
                zeta = mod(c%zeta(j), 360.0_dp); theta = mod(c%theta(i), 360.0_dp)
                write(unit, '(1p,2e10.3,i5)') merge([zeta, theta], [theta, zeta], &
                    c%geometric), size(list)
                if (screen) print '(2(a,f9.3))', merge('zeta ', 'alpha', c%geometric), &
                    merge(zeta, theta, c%geometric), merge(', theta ', ', zeta_k', &
                    c%geometric), merge(theta, zeta, c%geometric)
                do l = 1, size(list)
                    rate = 0
                    if (list(l) < ns) then
                        rho = sqrt(real(list(l) - 1, dp)/(ns - 1))
                        call eq%evaluate(rho, 0.0_dp, 0.0_dp, pt)
                        alpha = theta*degree
                        if (c%geometric) then
                            call vmec_state_jet(eq%state, rho, theta*degree, zeta*degree, &
                                rj, zj, lj)
                            alpha = alpha + lj(1) - pt%iota*zeta*degree
                        end if
                        call local_ballooning(eq, rho, alpha, zeta*degree, pi*(2*c%wells &
                            - 1)/(2*eq%state%nfp*abs(pt%iota)), points, 1.0_dp, r, status)
                        if (status /= 0) call fail('local_ballooning')
                        rate = sign(sqrt(abs(r%gamma2))*eq%b0*length/field, r%gamma2)
                    end if
                    write(unit, '(i4,1p,2e16.8)') list(l), real(list(l) - 1, dp)/(ns - 1), rate
                    if (screen) print '(i6,f9.4,es16.8)', list(l), &
                        real(list(l) - 1, dp)/(ns - 1), rate
                end do
            end do
        end do
        close(unit)
    end subroutine run

    subroutine open_case(input, c, eq, length, field, ns)
        character(*), intent(in) :: input
        type(cobra_t), intent(out) :: c
        type(vmec_flux_t), intent(out) :: eq
        real(dp), intent(out) :: length, field
        integer, intent(out) :: ns
        integer :: status
        call cobra_read(input, c, status)
        if (status /= 0) call fail('cannot read '//input)
        if (c%mode /= 1) call fail('only the most unstable mode, kth = 1')
        if (c%tokamak .and. .not. c%geometric) &
            call fail('lines in tokamak labels (l_tokamak_input = T) are not read')
        call program_defaults()
        call load('wout_'//trim(c%extension)//'.nc', eq)
        call cobra_units('wout_'//trim(c%extension)//'.nc', length, field, ns, status)
        if (status /= 0) call fail('cannot read wout_'//trim(c%extension)//'.nc')
        if (any(c%surface < 1 .or. c%surface > ns)) call fail('surface outside the grid')
    end subroutine open_case

    subroutine to_milca(input, output)
        character(*), intent(in) :: input, output
        type(cobra_t) :: c
        type(vmec_flux_t) :: eq
        real(dp) :: length, field
        integer :: ns, unit, status
        call open_case(input, c, eq, length, field, ns)
        ! The grid of mhd_stability starts at 0 and covers all lines and one period in zeta_k.
        if (c%geometric .or. .not. uniform(c%theta, 360.0_dp) .or. &
            .not. uniform(c%zeta, 360.0_dp/eq%state%nfp)) call fail( &
            'mhd_stability needs alpha = 360 i/n and zeta_k = 360 j/(m nfp) degrees')
        open(newunit=unit, file=output, status='replace', action='write', iostat=status)
        if (status /= 0) call fail('cannot write '//output)
        write(unit, '(a)') '&stability', "  equilibrium = 'wout_"//trim(c%extension)//".nc'", &
            '  mass_density = 3.34e-7   ! kg/m^3, not in the files of COBRAVMEC', &
            "  problem = 'ballooning', chart = 'vmec'"
        write(unit, '(3(a,i0))') '  wells = ', c%wells, ', nalpha = ', size(c%theta), &
            ', nzeta0 = ', size(c%zeta)
        write(unit, '(a,*(f11.8,:,","))') '  surfaces = ', pack(real(c%surface - 1, dp) &
            /(ns - 1), c%surface > 1 .and. c%surface < ns)
        write(unit, '(a)') '/'
        close(unit)
    end subroutine to_milca

    logical function uniform(list, period)
        real(dp), intent(in) :: list(:), period
        integer :: i
        uniform = size(list) > 0
        if (uniform) uniform = all(abs(list - [(period*i/size(list), &
            i = 0, size(list) - 1)]) < 1e-3_dp)
    end function uniform

    subroutine from_milca(input, output)
        ! The extension of OUTPUT names wout_EXT.nc, the equilibrium with the entries
        ! that COBRAVMEC reads, next to OUTPUT.
        character(*), intent(in) :: input, output
        type(cobra_t) :: c
        type(vmec_flux_t) :: eq
        type(flux_point_t) :: pt
        real(dp) :: length, field
        character(:), allocatable :: target_file
        integer :: ns, status, i, n, slash, dot
        call read_program_input(input)
        call load(trim(equilibrium_file), eq)
        call cobra_units(trim(equilibrium_file), length, field, ns, status)
        if (status /= 0) call fail('needs a VMEC wout file, not '//trim(equilibrium_file))
        slash = index(output, '/', back=.true.)
        dot = index(output(slash + 1:), '.')
        if (dot == 0) call fail('the name '//output//' has no extension')
        c%extension = output(slash + dot + 1:)
        n = count(surfaces > 0)
        if (n == 0) call fail('surfaces are missing in '//input)
        c%surface = [(min(ns - 1, max(2, nint(surfaces(i)*(ns - 1)) + 1)), i = 1, n)]
        c%wells = wells
        if (wells == 0) then
            call eq%evaluate(sqrt(surfaces((n + 1)/2)), 0.0_dp, 0.0_dp, pt)
            c%wells = max(1, nint(turns*eq%state%nfp*abs(pt%iota) + 0.5_dp))
        end if
        c%theta = [(360.0_dp*i/nalpha, i = 0, nalpha - 1)]
        c%zeta = [(360.0_dp*i/(eq%state%nfp*nzeta0), i = 0, nzeta0 - 1)]
        call cobra_write(output, c, status)
        if (status /= 0) call fail('cannot write '//output)
        target_file = output(:slash)//'wout_'//trim(c%extension)//'.nc'
        call cobra_equilibrium(trim(equilibrium_file), target_file, status)
        if (status /= 0) call fail('cannot write '//target_file// &
            ', which needs a stellarator-symmetric equilibrium')
    end subroutine from_milca

    subroutine usage()
        call fail('usage: milca_cobravmec IN_COBRA.EXT [F], or to-milca IN_COBRA.EXT INPUT, '// &
            'or from-milca INPUT IN_COBRA.EXT')
    end subroutine usage
end program milca_cobravmec
