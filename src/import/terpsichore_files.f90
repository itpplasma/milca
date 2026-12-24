module milca_terpsichore_files
    ! Input files of TERPSICHORE 1.2 (Apache-2.0, https://gitlab.epfl.ch/spc/public/terpsichore):
    ! the equilibrium on unit 18 and the deck on unit 5. The equilibrium holds, for
    ! every full-grid surface and Nyquist mode, m, n, R, Z and the half-grid Jacobian of
    ! VMEC with phases m theta - n phi, then iota, mass, mu0 p, -phips and V' on the half
    ! grid. It has no lambda, which follows from J^s = 0 (stream_function).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use netcdf, only: nf90_open, nf90_close, nf90_inq_varid, nf90_get_var, &
        nf90_inquire_variable, nf90_inquire_dimension, NF90_NOWRITE, NF90_NOERR
    use fortnum_cholesky, only: cholesky_factorization_t
    use fortnum_status, only: fortnum_status_t, FORTNUM_OK
    use milca_vmec_state, only: vmec_state_t, vmec_state_set, vmec_state_jet, spline_moments
    use milca_ideal_flux_vmec, only: vmec_flux_t
    implicit none
    private
    public :: deck_t, deck_read, deck_write, terpsichore_equilibrium_read, &
        terpsichore_equilibrium_write

    real(dp), parameter :: twopi = 2*acos(-1.0_dp), mu0 = 4e-7_dp*acos(-1.0_dp)

    type :: deck_t
        character(8) :: title = 'MILCA'
        !> Boozer table m <= mm, nmin <= n <= nmax, angle grid nj x nk, vacuum cells.
        integer :: mm = 24, nmin = -8, nmax = 8, nj = 96, nk = 64, ivac = 0
        !> Wall factor, smoothing of the parallel current, kinetic energy, field periods
        !> per stability period, wall selection.
        real(dp) :: awall = 2, deltajp = 1e-5_dp
        !> Parity of the displacement in the families n = 0 and nfp/2: 0 or 0.5.
        real(dp) :: parfac = 0
        integer :: modelk = 2, nsta = 1, nowall = -1
        !> Eigenvalue shift omega^2 mu0 rho [T^2/m^2].
        real(dp) :: al0 = 0
        !> Displacement harmonics, phase m theta - n phi, n over the full torus.
        integer, allocatable :: m(:), n(:)
    end type deck_t
contains
    subroutine deck_read(unit, deck, status)
        integer, intent(in) :: unit
        type(deck_t), intent(out) :: deck
        integer, intent(out) :: status
        integer :: flags(0:55), skip(8), k, n, nsmin, nsmax, mms, nev, nitmax
        real(dp) :: x(6)
        allocate(deck%m(0), deck%n(0))
        read(unit, '(15x,a8,//)', iostat=status) deck%title; if (status /= 0) return
        read(unit, '(5x,8i6,//)', iostat=status) deck%mm, deck%nmin, deck%nmax, mms, &
            nsmin, nsmax, skip(1:2); if (status /= 0) return
        read(unit, '(5x,5i6,2i7,/////)', iostat=status) deck%nj, deck%nk, deck%ivac, &
            skip(1:4); if (status /= 0) return
        do n = deck%nmin, deck%nmax
            read(unit, '(a)', iostat=status); if (status /= 0) return
        end do
        ! Five pairs of a heading and print switches, then the wall settings.
        read(unit, '(//,4i12,//,4i12,//,4i12,//,4i12,//,4i12)', iostat=status) &
            (skip(1:4), k = 1, 5); if (status /= 0) return
        read(unit, '(//,6e12.4,5x,i2)', iostat=status) x, deck%nowall; if (status /= 0) return
        deck%parfac = x(2)
        read(unit, '(//,6e12.4,5x,i2)', iostat=status) x, skip(1); if (status /= 0) return
        deck%awall = x(1)
        read(unit, '(//,5e12.4)', iostat=status) x(1:5); if (status /= 0) return
        deck%deltajp = x(3)
        ! Columns as in TERPSICHORE, where a shifted digit reads as 0.
        read(unit, '(/,71x,i6)', iostat=status) deck%modelk; if (status /= 0) return
        read(unit, '(/,71x,i6)', iostat=status) deck%nsta; if (status /= 0) return
        read(unit, '(///)', iostat=status); if (status /= 0) return
        do n = nsmin, nsmax
            read(unit, '(5x,56i2)', iostat=status) flags; if (status /= 0) return
            ! m = 0 counts in the rows n > 0 only.
            do k = merge(0, 1, n > 0), 55
                if (flags(k) == 0) cycle
                deck%m = [deck%m, k]; deck%n = [deck%n, n]
            end do
        end do
        read(unit, '(//,2i7,e12.3)', iostat=status) nev, nitmax, deck%al0
    end subroutine deck_read

    subroutine deck_write(unit, deck)
        integer, intent(in) :: unit
        type(deck_t), intent(in) :: deck
        character(*), parameter :: ruler = ' 0 1 2 3 4 5 6 7 8 9'
        integer :: flags(0:55), n, k, ns
        ns = max(1, maxval(abs(deck%n)))
        write(unit, '(15x,a8,/,a)') deck%title, 'C'
        write(unit, '(a)') 'C        MM  NMIN  NMAX   MMS NSMIN NSMAX NPROCS INSOL'
        write(unit, '(5x,8i6)') deck%mm, deck%nmin, deck%nmax, maxval(deck%m), -ns, ns, 1, 0
        write(unit, '(a,/,a)') 'C', 'C        NJ    NK  IVAC  LSSL  LSSD MMAXDF NMAXDF'
        write(unit, '(5x,5i6,2i7)') deck%nj, deck%nk, deck%ivac, 20000, 20000, 120, 40
        write(unit, '(a)') 'C', 'C     TABLE OF FOURIER COEFFIENTS FOR BOOZER COORDINATES', &
            'C', 'C', 'C M= '//repeat(ruler, 3)//' 0 1 2 3 4 5 6  N'
        do n = deck%nmin, deck%nmax
            flags = merge(1, 0, [(k <= deck%mm .and. (k > 0 .or. n >= 0), k = 0, 55)])
            write(unit, '(5x,37i2,i3)') flags(0:36), n
        end do
        write(unit, '(a)') 'C', '      LLAMPR      LVMTPR      LMETPR      LFOUPR'
        write(unit, '(4i12)') 0, 0, 0, 0
        write(unit, '(a)') '      LLHSPR      LRHSPR      LEIGPR      LEFCPR'
        write(unit, '(4i12)') 0, 0, 1, 1
        write(unit, '(a)') '      LXYZPR      LIOTPL      LDW2PL      LEFCPL'
        write(unit, '(4i12)') 0, 0, 0, 1
        write(unit, '(a)') '      LCURRF      LMESHP      LMESHV      LITERS'
        write(unit, '(4i12)') 1, 1, 2, 1
        write(unit, '(a)') '      LXYZPL      LEFPLS      LEQVPL      LPRESS'
        write(unit, '(4i12)') 0, 0, 0, 0
        write(unit, '(a)') 'C', &
            'C    PVAC        PARFAC      QONAX        QN         DSVAC       QVAC    NOWALL'
        ! The vacuum label must not reach the wall. WCT = -99 leaves the wall in place.
        write(unit, '(6es12.4,5x,i2)') 1.6001_dp, deck%parfac, 0.65_dp, 0.0_dp, &
            min(1.0_dp, max(deck%awall - 1, 0.01_dp)), 1.6001_dp, deck%nowall
        write(unit, '(/,a)') &
            'C    AWALL       EWALL       DWALL       GWALL       DRWAL       DZWAL   NPWALL'
        write(unit, '(6es12.4,5x,i2)') deck%awall, 1.5_dp, -1.5_dp, 5.5_dp, 0.0_dp, 0.0_dp, 0
        write(unit, '(a)') 'C', 'C    RPLMIN       XPLO      DELTAJP      WCT        CURFAC'
        write(unit, '(5es12.4)') 1e-5_dp, 1e-6_dp, deck%deltajp, -99.0_dp, 1.0_dp
        write(unit, '(a,/,a,61x,a,i7,/,a)') 'C', 'C', 'MODELK =', deck%modelk, 'C'
        write(unit, '(a,i7)') &
            'C     NUMBER OF EQUILIBRIUM FIELD PERIODS PER STABILITY PERIOD: NSTA =', deck%nsta
        write(unit, '(a)') 'C', &
            'C     TABLE OF FOURIER COEFFIENTS FOR STABILITY DISPLACEMENTS', 'C', &
            'C M= '//repeat(ruler, 5)//' 0 1 2 3 4 5  N'
        do n = -ns, ns
            flags = merge(1, 0, [(any(deck%m == k .and. deck%n == n), k = 0, 55)])
            write(unit, '(5x,56i2,i3)') flags, n
        end do
        write(unit, '(a)') 'C', 'C   NEV NITMAX         AL0      EPSPAM IGREEN MPINIT'
        write(unit, '(2i7,2es12.3,2i7)') 1, 1500, deck%al0, 1e-4_dp, 0, 0
    end subroutine deck_write

    subroutine terpsichore_equilibrium_write(wout, target, nyquist, status)
        ! nyquist: number of Nyquist modes, which the Boozer table of the deck must exceed.
        character(*), intent(in) :: wout, target
        integer, intent(out) :: nyquist, status
        real(dp), allocatable :: xm(:), xn(:), xmn(:), xnn(:), r(:, :), z(:, :), g(:, :), &
            iota(:), mass(:), pres(:), phips(:), vp(:), rn(:, :), zn(:, :), one(:)
        real(dp) :: wb(1), gamma(1)
        integer :: dims(4), ncid, unit, ns, nfp, k, j, at
        logical :: ok
        character(4), parameter :: names(4) = ['nfp ', 'mpol', 'ntor', 'ns  ']
        nyquist = 0; status = 1
        if (nf90_open(wout, NF90_NOWRITE, ncid) /= NF90_NOERR) return
        ok = .true.
        do k = 1, 4
            one = vector(trim(names(k)))
            if (.not. ok) return
            dims(k) = nint(one(1))
        end do
        nfp = dims(1); ns = dims(4)
        xm = vector('xm'); xn = vector('xn'); xmn = vector('xm_nyq'); xnn = vector('xn_nyq')
        ! its tables hold stellarator-symmetric harmonics only
        one = vector('lasym__logical__'); if (ok) ok = nint(one(1)) == 0
        if (.not. ok) return
        one = vector('wb'); if (ok) wb = one(1)
        one = vector('gamma'); if (ok) gamma = one(1)
        iota = vector('iotas'); mass = vector('mass'); pres = vector('pres')
        phips = vector('phips'); vp = vector('vp')
        r = matrix('rmnc'); z = matrix('zmns'); g = matrix('gmnc')
        k = nf90_close(ncid)
        if (.not. ok) return
        allocate(rn(size(xmn), ns), zn(size(xmn), ns), source=0.0_dp)
        do k = 1, size(xm)
            at = findloc(nint(xmn) == nint(xm(k)) .and. nint(xnn) == nint(xn(k)), .true., 1)
            if (at == 0) return
            rn(at, :) = r(k, :); zn(at, :) = z(k, :)
        end do
        open(newunit=unit, file=target, status='replace', action='write', iostat=status)
        if (status /= 0) return
        write(unit, '(1x,es22.12,1x,3es12.5,8i4,i1)') wb, gamma, 1.0_dp/nfp, 0.0_dp, &
            size(xmn), ns, dims(2), dims(3), size(xm), 1, 0, 0, 0
        do j = 1, ns
            do k = 1, size(xmn)
                write(unit, '(1x,5es22.14)') xmn(k), xnn(k), rn(k, j), zn(k, j), g(k, j)
                write(unit, '(1x,4es22.14)') merge(1, 0, nint(xmn(k)) == 0 .and. &
                    nint(xnn(k)) == 0)*[1.0_dp, 1.0_dp, 0.0_dp, 0.0_dp]
            end do
        end do
        iota(1) = 0; mass(1) = 0; pres(1) = 0; phips(1) = 0; vp(1) = 0
        write(unit, '(1x,5es22.14)') (iota(j), mass(j), mu0*pres(j), -phips(j), vp(j), &
            j = 1, ns)
        close(unit)
        nyquist = size(xmn); status = 0
    contains
        function vector(name) result(values)
            character(*), intent(in) :: name
            real(dp), allocatable :: values(:)
            integer :: id, nd, ids(4), length, l
            allocate(values(0))
            ok = ok .and. nf90_inq_varid(ncid, name, id) == NF90_NOERR
            if (.not. ok) return
            ok = nf90_inquire_variable(ncid, id, ndims=nd, dimids=ids) == NF90_NOERR
            length = 1
            if (nd == 1) l = nf90_inquire_dimension(ncid, ids(1), len=length)
            deallocate(values); allocate(values(length))
            if (nd == 0) then
                ok = ok .and. nf90_get_var(ncid, id, values(1)) == NF90_NOERR
            else
                ok = ok .and. nf90_get_var(ncid, id, values) == NF90_NOERR
            end if
        end function vector

        function matrix(name) result(values)
            character(*), intent(in) :: name
            real(dp), allocatable :: values(:, :)
            integer :: id, ids(4), n1, n2, l
            allocate(values(0, 0))
            ok = ok .and. nf90_inq_varid(ncid, name, id) == NF90_NOERR
            if (.not. ok) return
            l = nf90_inquire_variable(ncid, id, dimids=ids)
            l = nf90_inquire_dimension(ncid, ids(1), len=n1)
            l = nf90_inquire_dimension(ncid, ids(2), len=n2)
            deallocate(values); allocate(values(n1, n2))
            ok = nf90_get_var(ncid, id, values) == NF90_NOERR
            if (n2 /= ns) values = transpose(values)
        end function matrix
    end subroutine terpsichore_equilibrium_write

    subroutine terpsichore_equilibrium_read(path, r0, eq, status, reason)
        ! r0 = 0: the mean major radius of the axis.
        character(*), intent(in) :: path
        real(dp), intent(in) :: r0
        type(vmec_flux_t), intent(out) :: eq
        integer, intent(out) :: status
        character(*), intent(out) :: reason
        real(dp), allocatable :: xm(:), xn(:), r(:, :), z(:, :), half(:, :), lam(:, :), &
            f(:), full(:)
        integer, allocatable :: keep(:)
        real(dp) :: head(4), row(5)
        integer :: unit, mpnt, ns, mpol, ntor, rest(5), j, k, nfp
        reason = 'cannot read TERPSICHORE equilibrium '//path
        open(newunit=unit, file=path, status='old', action='read', iostat=status)
        if (status /= 0) return
        read(unit, '(1x,e22.12,1x,3e12.5,8i4,i1)', iostat=status) head, mpnt, ns, mpol, &
            ntor, rest
        if (status /= 0) return
        status = 1
        if (mpnt < 1 .or. ns < 5 .or. .not. head(3) > 0) return
        nfp = nint(1/head(3))
        allocate(xm(mpnt), xn(mpnt), r(mpnt, ns), z(mpnt, ns), half(5, ns))
        do j = 1, ns
            do k = 1, mpnt
                read(unit, '(1x,5e22.14)', iostat=status) row
                if (status /= 0) return
                xm(k) = row(1); xn(k) = row(2); r(k, j) = row(3); z(k, j) = row(4)
                read(unit, '(a)', iostat=status)
                if (status /= 0) return
            end do
        end do
        read(unit, '(1x,5e22.14)', iostat=status) half
        close(unit)
        if (status /= 0) return
        ! R and Z fill the Nyquist table with zeros outside m < mpol, |n| <= ntor.
        keep = pack([(k, k = 1, mpnt)], nint(xm) < mpol .and. nint(abs(xn)) <= ntor*nfp)
        xm = xm(keep); xn = xn(keep); r = r(keep, :); z = z(keep, :)
        allocate(lam(size(xm), ns), source=0.0_dp)
        ! phips = signgs Phi'/(2 pi), the sign of the Jacobian is in it.
        call vmec_state_set(eq%state, nfp, xm, xn, r, z, lam, -twopi*half(4, ns))
        call stream_function(eq%state, half(1, :), half(4, :), lam, f, status)
        if (status /= 0) then
            reason = 'no lambda from J^s = 0 in '//path; return
        end if
        call vmec_state_set(eq%state, nfp, xm, xn, r, z, lam, -twopi*half(4, ns))
        eq%r0 = r0
        if (.not. r0 > 0) eq%r0 = sum(r(:, 1), mask=nint(xm) == 0 .and. nint(xn) == 0)
        eq%b0 = abs(1.5_dp*f(ns) - 0.5_dp*f(ns - 1))/eq%r0
        if (.not. eq%b0 > 0) then
            status = 1; reason = 'vanishing poloidal-current function'; return
        end if
        eq%phis = -half(4, ns)/eq%b0
        full = on_full(half(1, :))
        eq%state%iotaf = full; eq%iota = reshape(full, [1, ns])
        full = on_full(half(3, :))
        eq%state%presf = full/mu0; eq%pres = reshape(full/eq%b0**2, [1, ns])
        allocate(eq%iota_m(1, ns), eq%pres_m(1, ns))
        call spline_moments(eq%state%sf, eq%iota(1, :), eq%iota_m(1, :))
        call spline_moments(eq%state%sf, eq%pres(1, :), eq%pres_m(1, :))
        status = 0
    contains
        function on_full(h) result(v)
            ! Fourth order inside, from the parabola through three values at the ends.
            real(dp), intent(in) :: h(:)
            real(dp) :: v(size(h))
            integer :: i, n
            n = size(h)
            v(1) = (15*h(2) - 10*h(3) + 3*h(4))/8
            v(2) = (3*h(2) + 6*h(3) - h(4))/8
            do i = 3, n - 2
                v(i) = (9*(h(i) + h(i + 1)) - h(i - 1) - h(i + 2))/16
            end do
            v(n - 1) = (3*h(n) + 6*h(n - 1) - h(n - 2))/8
            v(n) = (15*h(n) - 10*h(n - 1) + 3*h(n - 2))/8
        end function on_full
    end subroutine terpsichore_equilibrium_read

    subroutine stream_function(st, iota, phip, lam, f, status)
        ! lambda = sum_k l_k sin(m_k theta - n_k phi) of every half-grid surface from
        ! J^s = 0, the stationary point of int B^2 sqrt(g) in lambda, with
        ! B = phip [(iota - lambda_phi) e_theta + (1 + lambda_theta) e_phi]/sqrt(g). f
        ! is the mean covariant B_phi.
        type(vmec_state_t), intent(in) :: st
        real(dp), intent(in) :: iota(:), phip(:)
        real(dp), intent(inout) :: lam(:, :)
        real(dp), allocatable, intent(out) :: f(:)
        integer, intent(out) :: status
        integer, allocatable :: free(:)
        integer :: j, k, nt, np, bad
        free = pack([(k, k = 1, st%mnmax)], nint(st%xm) /= 0 .or. nint(st%xn) /= 0)
        nt = max(16, 4*maxval(st%m) + 2)
        np = max(1, 4*nint(maxval(abs(st%xn))/st%nfp) + 2)
        if (maxval(abs(st%xn)) < 0.5_dp) np = 1
        allocate(f(st%ns), source=0.0_dp)
        bad = 0
        !$omp parallel do schedule(dynamic) reduction(+:bad)
        do j = 2, st%ns
            call surface(j, bad)
        end do
        !$omp end parallel do
        status = merge(1, 0, bad > 0)
    contains
        subroutine surface(j, bad)
            integer, intent(in) :: j
            integer, intent(inout) :: bad
            real(dp) :: rj(10), zj(10), lj(10), th, ze, jac, tt, tz, zz, c(size(free)), &
                u(size(free), 2*nt*np), v(size(free), 2*nt*np), e(2*nt*np), &
                a(size(free), size(free)), x(size(free)), slope(2), w(3, nt*np)
            type(cholesky_factorization_t) :: factor
            type(fortnum_status_t) :: info
            integer :: it, ip, q
            q = 0
            do ip = 0, np - 1
                do it = 0, nt - 1
                    q = q + 1
                    th = twopi*it/nt; ze = twopi*ip/(np*st%nfp)
                    call vmec_state_jet(st, sqrt(st%sh(j)), th, ze, rj, zj, lj)
                    jac = abs(rj(1)*(rj(2)*zj(3) - rj(3)*zj(2)))
                    tt = (rj(3)**2 + zj(3)**2)/jac
                    tz = (rj(3)*rj(4) + zj(3)*zj(4))/jac
                    zz = (rj(1)**2 + rj(4)**2 + zj(4)**2)/jac
                    w(:, q) = [tt, tz, zz]
                    c = cos(st%xm(free)*th - st%xn(free)*ze)
                    ! (-lambda_phi, lambda_theta) of every harmonic.
                    u(:, 2*q - 1) = st%xn(free)*c; u(:, 2*q) = st%xm(free)*c
                    v(:, 2*q - 1) = tt*u(:, 2*q - 1) + tz*u(:, 2*q)
                    v(:, 2*q) = tz*u(:, 2*q - 1) + zz*u(:, 2*q)
                    e(2*q - 1) = iota(j); e(2*q) = 1
                end do
            end do
            a = matmul(u, transpose(v))
            x = -matmul(v, e)
            call factor%factorize(a, info)
            if (info%code == FORTNUM_OK) call factor%solve_vector(x, info)
            if (info%code /= FORTNUM_OK) then
                bad = bad + 1; return
            end if
            lam(free, j) = x
            do q = 1, nt*np
                slope = e(2*q - 1:2*q) + matmul(x, u(:, 2*q - 1:2*q))
                f(j) = f(j) + phip(j)*(w(2, q)*slope(1) + w(3, q)*slope(2))/(nt*np)
            end do
            ! The jets are in rho, d s = 2 rho d rho.
            f(j) = f(j)*2*sqrt(st%sh(j))
        end subroutine surface
    end subroutine stream_function
end module milca_terpsichore_files
