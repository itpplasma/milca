module milca_cobravmec_files
    ! Input file of COBRAVMEC (STELLOPT, MIT licence) and its units. On every surface it
    ! lists growth rates gamma sqrt(mu0 rho) r0/b0, negative when stable, with r0 the
    ! centre of the edge in R and b0 = sqrt(2 mu0 p(0)/betaxis).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use netcdf
    implicit none
    private
    public :: cobra_t, cobra_read, cobra_write, cobra_units, cobra_equilibrium

    real(dp), parameter :: twopi = 2*acos(-1.0_dp), mu0 = 4e-7_dp*acos(-1.0_dp)

    type :: cobra_t
        character(256) :: extension = ''
        !> Helical wells of a line, number of the eigenvalue.
        integer :: wells = 10, mode = 1
        !> Lines through (zeta, theta), or alpha = q (theta + lambda) - zeta with theta_k.
        logical :: geometric = .false., tokamak = .false.
        !> Degrees. Default: zeta = zeta_k and theta = alpha = theta + lambda - iota zeta.
        real(dp), allocatable :: zeta(:), theta(:)
        !> Surfaces of the full grid, 1 on the axis.
        integer, allocatable :: surface(:)
    end type cobra_t
contains
    subroutine cobra_read(path, c, status)
        character(*), intent(in) :: path
        type(cobra_t), intent(out) :: c
        integer, intent(out) :: status
        integer :: unit, n
        open(newunit=unit, file=path, status='old', action='read', iostat=status)
        if (status /= 0) return
        read(unit, *, iostat=status) c%extension
        if (status == 0) read(unit, *, iostat=status) c%wells, c%mode
        if (status == 0) read(unit, *, iostat=status) c%geometric, c%tokamak
        call angles(c%zeta)
        call angles(c%theta)
        n = 0
        if (status == 0) read(unit, *, iostat=status) n
        allocate(c%surface(n))
        if (status == 0) read(unit, *, iostat=status) c%surface
        close(unit)
    contains
        subroutine angles(list)
            real(dp), allocatable, intent(out) :: list(:)
            n = 0
            if (status == 0) read(unit, *, iostat=status) n
            allocate(list(n))
            if (status == 0) read(unit, *, iostat=status) list
        end subroutine angles
    end subroutine cobra_read

    subroutine cobra_write(path, c, status)
        character(*), intent(in) :: path
        type(cobra_t), intent(in) :: c
        integer, intent(out) :: status
        integer :: unit
        open(newunit=unit, file=path, status='replace', action='write', iostat=status)
        if (status /= 0) return
        write(unit, '(a)') trim(c%extension)
        write(unit, '(2i5)') c%wells, c%mode
        write(unit, '(2l2)') c%geometric, c%tokamak
        write(unit, '(i5)') size(c%zeta)
        write(unit, '(6f12.6)') c%zeta
        write(unit, '(i5)') size(c%theta)
        write(unit, '(6f12.6)') c%theta
        write(unit, '(i5)') size(c%surface)
        write(unit, '(10i7)') c%surface
        close(unit)
    end subroutine cobra_write

    subroutine cobra_units(wout, r0, b0, ns, status)
        ! VMEC++ files lack rmax_surf, rmin_surf and betaxis: r0 then follows from the
        ! edge and b0 is 1 T, as after cobra_equilibrium.
        character(*), intent(in) :: wout
        real(dp), intent(out) :: r0, b0
        integer, intent(out) :: ns, status
        real(dp), allocatable :: p(:), high(:), low(:), beta(:)
        real(dp) :: range(2)
        integer :: ncid
        r0 = 0; b0 = 0; ns = 0
        status = nf90_open(wout, NF90_NOWRITE, ncid)
        if (status /= NF90_NOERR) return
        p = numbers(ncid, 'pres'); ns = size(p)
        high = numbers(ncid, 'rmax_surf'); low = numbers(ncid, 'rmin_surf')
        beta = numbers(ncid, 'betaxis')
        status = 1
        if (ns >= 4) then
            status = 0
            if (size(high) == 1 .and. size(low) == 1) then
                r0 = (high(1) + low(1))/2
            else
                call edge_range(ncid, range)
                r0 = sum(range)/2
            end if
            if (size(beta) /= 1) beta = mu0*[3*p(2) - p(3)]
            if (beta(1) > 0) then
                b0 = sqrt(mu0*(3*p(2) - p(3))/beta(1))
            else
                ! COBRAVMEC then uses the pressure betaxis (1 - s)/mu0 of a tiny betaxis.
                b0 = sqrt(2 - 1.0_dp/(ns - 1))
            end if
        end if
        ns = merge(ns, 0, nf90_close(ncid) == NF90_NOERR)
    end subroutine cobra_units

    subroutine cobra_equilibrium(wout, target, status)
        ! Writes the entries of wout that COBRAVMEC reads, with those that the files of VMEC++
        ! lack. Without version_ it takes the pressure in Pa for mu0 p. Entries that it
        ! reads without use are zero if absent.
        character(*), intent(in) :: wout, target
        integer, intent(out) :: status
        character(16), parameter :: counts(8) = [character(16) :: 'nfp', 'ns', 'mpol', &
            'ntor', 'mnmax', 'mnmax_nyq', 'signgs', 'ier_flag']
        character(16), parameter :: flags(4) = [character(16) :: 'lasym__logical__', &
            'lrecon__logical__', 'lfreeb__logical__', 'lrfp__logical__']
        character(16), parameter :: radial(28) = [character(16) :: 'iotaf', 'q-factor', &
            'presf', 'phi', 'phipf', 'jcuru', 'jcurv', 'iotas', 'mass', 'pres', 'beta_vol', &
            'buco', 'bvco', 'vp', 'specw', 'phips', 'over_r', 'jdotb', 'bdotb', &
            'bdotgradv', 'DMerc', 'DShear', 'DWell', 'DCurr', 'DGeod', 'equif', 'fsqt', 'wdot']
        character(16), parameter :: tables(10) = [character(16) :: 'rmnc', 'zmns', 'lmns', &
            'gmnc', 'bmnc', 'bsubumnc', 'bsubvmnc', 'bsubsmns', 'bsupumnc', 'bsupvmnc']
        type :: entry_t
            character(16) :: name = ''
            integer :: kind = NF90_DOUBLE
            integer, allocatable :: dims(:)
            real(dp), allocatable :: values(:, :)
        end type entry_t
        type(entry_t) :: entries(80)
        real(dp), allocatable :: xm(:), xn(:), xmn(:), xnn(:), p(:), axis(:, :), one(:), &
            two(:, :)
        real(dp) :: range(2)
        integer :: ncid, out, k, j, used, ns, dim(6), lengths(6), ids(80)
        character(2), parameter :: profiles(3) = ['am', 'ac', 'ai']
        used = 0
        status = nf90_open(wout, NF90_NOWRITE, ncid)
        if (status /= NF90_NOERR) return
        xm = numbers(ncid, 'xm'); xn = numbers(ncid, 'xn'); p = numbers(ncid, 'pres')
        xmn = numbers(ncid, 'xm_nyq'); xnn = numbers(ncid, 'xn_nyq')
        ns = size(p)
        do k = 1, size(counts)
            one = numbers(ncid, trim(counts(k)))
            if (counts(k) == 'mnmax') one = [real(size(xm), dp)]
            if (counts(k) == 'mnmax_nyq') one = [real(size(xmn), dp)]
            if (counts(k) == 'ier_flag') one = [0.0_dp]
            if (size(one) /= 1) status = 1
            if (status == 0) call add(counts(k), NF90_INT, [integer ::], reshape(one, [1, 1]))
        end do
        do k = 1, size(flags)
            one = numbers(ncid, trim(flags(k)))
            if (size(one) /= 1) one = [0.0_dp]
            if (k == 1 .and. nint(one(1)) /= 0) status = 1
            call add(flags(k), NF90_INT, [integer ::], reshape(one, [1, 1]))
        end do
        if (status /= 0 .or. ns < 4) then
            status = 1
            k = nf90_close(ncid)
            return
        end if
        lengths = [size(xm), size(xmn), ns, nint(entries(4)%values(1, 1)) + 1, 21, 101]
        call edge_range(ncid, range)
        call scalar('rmax_surf', range(2)); call scalar('rmin_surf', range(1))
        call scalar('betaxis', mu0*(3*p(2) - p(3)))
        call scalar('aspect', 10.0_dp); call scalar('version_', 9.0_dp)
        call add('xm', NF90_DOUBLE, [1], reshape(xm, [size(xm), 1]))
        call add('xn', NF90_DOUBLE, [1], reshape(xn, [size(xn), 1]))
        call add('xm_nyq', NF90_DOUBLE, [2], reshape(xmn, [size(xmn), 1]))
        call add('xn_nyq', NF90_DOUBLE, [2], reshape(xnn, [size(xnn), 1]))
        do k = 1, size(radial)
            one = numbers(ncid, trim(radial(k)))
            if (size(one) /= ns) one = spread(0.0_dp, 1, ns)
            call add(radial(k), NF90_DOUBLE, [3], reshape(one, [ns, 1]))
        end do
        do k = 1, size(tables)
            j = merge(1, 2, k <= 3)
            two = table(ncid, trim(tables(k)), lengths(j))
            if (size(two, 1) /= lengths(j) .or. size(two, 2) /= ns) then
                status = 1
            else
                call add(tables(k), NF90_DOUBLE, [j, 3], two)
            end if
        end do
        allocate(axis(0:lengths(4) - 1, 2), source=0.0_dp)
        two = table(ncid, 'rmnc', size(xm))
        axis(:, 1) = axis_row(two(:, 1))
        two = table(ncid, 'zmns', size(xm))
        axis(:, 2) = axis_row(two(:, 1))
        k = nf90_close(ncid)
        if (status /= 0) return
        call add('raxis_cc', NF90_DOUBLE, [4], axis(:, 1:1))
        call add('zaxis_cs', NF90_DOUBLE, [4], axis(:, 2:2))
        do k = 1, 3
            call add(profiles(k), NF90_DOUBLE, [5], reshape([(0.0_dp, j = 1, 21)], [21, 1]))
            do j = 1, 2
                call add(profiles(k)//'_aux_'//merge('s', 'f', j == 1), NF90_DOUBLE, [6], &
                    spread(spread(0.0_dp, 1, 101), 2, 1))
            end do
        end do
        status = nf90_create(target, NF90_CLOBBER, out)
        if (status /= NF90_NOERR) return
        call check(nf90_def_dim(out, 'mn_mode', lengths(1), dim(1)))
        call check(nf90_def_dim(out, 'mn_mode_nyq', lengths(2), dim(2)))
        call check(nf90_def_dim(out, 'radius', lengths(3), dim(3)))
        call check(nf90_def_dim(out, 'n_tor', lengths(4), dim(4)))
        call check(nf90_def_dim(out, 'preset', lengths(5), dim(5)))
        call check(nf90_def_dim(out, 'ndfmax', lengths(6), dim(6)))
        do k = 1, used
            call check(nf90_def_var(out, trim(entries(k)%name), entries(k)%kind, &
                dim(entries(k)%dims), ids(k)))
        end do
        call check(nf90_enddef(out))
        do k = 1, used
            associate (e => entries(k))
                if (e%kind == NF90_INT) then
                    call check(nf90_put_var(out, ids(k), nint(e%values(1, 1))))
                else if (size(e%dims) == 0) then
                    call check(nf90_put_var(out, ids(k), e%values(1, 1)))
                else if (size(e%dims) == 1) then
                    call check(nf90_put_var(out, ids(k), e%values(:, 1)))
                else
                    call check(nf90_put_var(out, ids(k), e%values))
                end if
            end associate
        end do
        call check(nf90_close(out))
    contains
        subroutine check(code)
            integer, intent(in) :: code
            if (status == NF90_NOERR) status = code
        end subroutine check

        subroutine add(name, kind, dims, values)
            character(*), intent(in) :: name
            integer, intent(in) :: kind, dims(:)
            real(dp), intent(in) :: values(:, :)
            used = used + 1
            entries(used) = entry_t(name, kind, dims, values)
        end subroutine add

        subroutine scalar(name, default)
            character(*), intent(in) :: name
            real(dp), intent(in) :: default
            real(dp), allocatable :: found(:)
            found = numbers(ncid, name)
            if (size(found) /= 1) found = [default]
            call add(name, NF90_DOUBLE, [integer ::], reshape(found, [1, 1]))
        end subroutine scalar

        function axis_row(row) result(values)
            real(dp), intent(in) :: row(:)
            real(dp) :: values(0:lengths(4) - 1)
            integer :: n
            do n = 0, size(values) - 1
                values(n) = sum(row, mask=nint(xm) == 0 .and. &
                    nint(xn) == n*nint(entries(1)%values(1, 1)))
            end do
        end function axis_row
    end subroutine cobra_equilibrium

    subroutine edge_range(ncid, range)
        integer, intent(in) :: ncid
        real(dp), intent(out) :: range(2)
        real(dp), allocatable :: xm(:), xn(:), r(:), nfp(:), all(:, :)
        real(dp) :: here
        integer :: i, j
        xm = numbers(ncid, 'xm'); xn = numbers(ncid, 'xn'); nfp = numbers(ncid, 'nfp')
        all = table(ncid, 'rmnc', size(xm))
        r = all(:, size(all, 2))
        range = [huge(here), -huge(here)]
        do j = 0, 179
            do i = 0, 359
                here = sum(r*cos(xm*twopi*i/360 - xn*twopi*j/(180*nfp(1))))
                range = [min(range(1), here), max(range(2), here)]
            end do
        end do
    end subroutine edge_range

    function numbers(ncid, name) result(values)
        ! Empty if the file has no such scalar or vector.
        integer, intent(in) :: ncid
        character(*), intent(in) :: name
        real(dp), allocatable :: values(:)
        integer :: id, nd, dims(NF90_MAX_VAR_DIMS), length, ok
        real(dp) :: one
        allocate(values(0))
        if (nf90_inq_varid(ncid, name, id) /= NF90_NOERR) return
        if (nf90_inquire_variable(ncid, id, ndims=nd, dimids=dims) /= NF90_NOERR) return
        if (nd == 0) then
            if (nf90_get_var(ncid, id, one) == NF90_NOERR) values = [one]
        else if (nd == 1) then
            ok = nf90_inquire_dimension(ncid, dims(1), len=length)
            deallocate(values); allocate(values(length))
            if (nf90_get_var(ncid, id, values) /= NF90_NOERR) values = [real(dp) ::]
        end if
    end function numbers

    function table(ncid, name, modes) result(values)
        ! Coefficients (mode, surface) for either order of the dimensions.
        integer, intent(in) :: ncid, modes
        character(*), intent(in) :: name
        real(dp), allocatable :: values(:, :)
        integer :: id, dims(2), n1, n2, ok
        allocate(values(0, 0))
        if (nf90_inq_varid(ncid, name, id) /= NF90_NOERR) return
        ok = nf90_inquire_variable(ncid, id, dimids=dims)
        ok = nf90_inquire_dimension(ncid, dims(1), len=n1)
        ok = nf90_inquire_dimension(ncid, dims(2), len=n2)
        deallocate(values); allocate(values(n1, n2))
        if (nf90_get_var(ncid, id, values) /= NF90_NOERR) values = values(:0, :0)
        if (size(values, 1) /= modes) values = transpose(values)
    end function table
end module milca_cobravmec_files
