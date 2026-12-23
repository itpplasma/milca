program test_terpsichore_files
    ! deck DECK: a deck with which TERPSICHORE 1.2 ran is read and written back.
    ! lambda: the angle of straight field lines of a circular torus from the equilibrium file.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_terpsichore_files
    use milca_ideal_flux_vmec, only: vmec_flux_t
    use milca_vmec_state, only: vmec_state_jet
    implicit none
    character(256) :: name, path
    call get_command_argument(1, name)
    call get_command_argument(2, path)
    if (name == 'deck') call check_deck(trim(path))
    if (name == 'lambda') call check_lambda()
contains
    subroutine require(ok, message)
        logical, intent(in) :: ok
        character(*), intent(in) :: message
        if (ok) return
        print '(a)', 'FAIL '//message
        error stop 1
    end subroutine require

    subroutine check_deck(path)
        character(*), intent(in) :: path
        type(deck_t) :: a, b
        integer :: unit, status
        open(newunit=unit, file=path, status='old', action='read')
        call deck_read(unit, a, status)
        close(unit)
        call require(status == 0, 'deck not read')
        call require(all([a%mm, a%nmin, a%nmax, a%nj, a%nk, a%ivac, a%modelk, a%nsta, &
            a%nowall] == [24, -8, 8, 96, 48, 0, 2, 10, -1]), 'integers of the deck')
        call require(all(abs([a%awall, a%deltajp*1e5_dp, a%al0*1e4_dp] - &
            [2.0_dp, 1.0_dp, -2.0_dp]) < 1e-12_dp), 'reals of the deck')
        ! Rows n = -12 with m = 2 to 11, n = 8 with 0 to 9, n = -2 with 1 to 15 and (0, 2).
        call require(size(a%m) == 36 .and. count(a%n == -12) == 10 .and. &
            count(a%n == 8) == 10 .and. count(a%n == -2) == 15 .and. &
            count(a%n == 2 .and. a%m == 0) == 1 .and. &
            sum(a%m, mask=a%n == -12) == 65, 'harmonics of the deck')
        open(newunit=unit, status='scratch', action='readwrite')
        a%ivac = 32; a%awall = 1.3_dp; a%parfac = 0.5_dp
        call deck_write(unit, a)
        rewind(unit)
        call deck_read(unit, b, status)
        close(unit)
        call require(status == 0, 'written deck not read')
        call require(all([a%mm, a%nmin, a%nmax, a%nj, a%nk, a%ivac, a%modelk, a%nsta, &
            a%nowall] == [b%mm, b%nmin, b%nmax, b%nj, b%nk, b%ivac, b%modelk, b%nsta, &
            b%nowall]) .and. abs(a%awall - b%awall) < 1e-12_dp .and. &
            abs(a%parfac - b%parfac) < 1e-12_dp .and. abs(a%al0 - b%al0) < 1e-12_dp, &
            'written settings')
        call require(size(a%m) == size(b%m), 'written harmonics')
        call require(all(a%m == b%m .and. a%n == b%n), 'written harmonics')
    end subroutine check_deck

    subroutine check_lambda()
        ! R + iZ = R0 + a rho e^{iu}, u = theta - eps sin(N phi), so that theta varies
        ! with phi. The straight angle is 2 atan(sqrt((1 - e)/(1 + e)) tan(u/2)), e =
        ! a rho/R0, and B_phi = 2 R0 phip sqrt(1 - e^2)/a^2, for any iota.
        integer, parameter :: ns = 21, mpol = 7, ntor = 4, nfp = 5
        real(dp), parameter :: r0 = 3, a = 0.6_dp, eps = 0.1_dp, phip = 0.3_dp
        character(*), parameter :: file = 'terpsichore_torus.18'
        type(vmec_flux_t) :: eq
        character(256) :: reason
        real(dp) :: rj(10), zj(10), lj(10), rho, th, ph, u, e, exact, error, g, bphi
        integer :: unit, j, m, n, k, status
        open(newunit=unit, file=file, status='replace', action='write')
        write(unit, '(1x,es22.12,1x,3es12.5,8i4,i1)') 1.0_dp, 0.0_dp, 1.0_dp/nfp, 0.0_dp, &
            mpol*(2*ntor + 1) - ntor, ns, mpol, ntor, 0, 1, 0, 0, 0
        do j = 1, ns
            rho = sqrt(real(j - 1, dp)/(ns - 1))
            do m = 0, mpol - 1
                do n = merge(0, -ntor, m == 0), ntor
                    ! e^{-i eps sin x} = sum_n J_n(eps) e^{-i n x}
                    g = 0
                    if (m == 1) g = a*rho*bessel_jn(abs(n), eps)*merge(-1, 1, &
                        n < 0 .and. modulo(n, 2) == 1)
                    write(unit, '(1x,5es22.14)') real(m, dp), real(n*nfp, dp), &
                        g + merge(r0, 0.0_dp, m == 0 .and. n == 0), g, 0.0_dp
                    write(unit, '(1x,4es22.14)') 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp
                end do
            end do
        end do
        write(unit, '(1x,5es22.14)') (0.7_dp, 0.0_dp, 0.0_dp, phip, 1.0_dp, j = 1, ns)
        close(unit)
        call terpsichore_equilibrium_read(file, 0.0_dp, eq, status, reason)
        call require(status == 0, trim(reason))
        error = 0
        do j = 2, ns
            do k = 0, 40
                th = 0.37_dp*k; ph = 0.11_dp*k
                call vmec_state_jet(eq%state, sqrt(eq%state%sh(j)), th, ph, rj, zj, lj)
                u = th - eps*sin(nfp*ph); e = a*sqrt(eq%state%sh(j))/r0
                exact = 2*atan2(sqrt(1 - e)*sin(u/2), sqrt(1 + e)*cos(u/2)) - th
                error = max(error, abs(sin((lj(1) - exact)/2)))
            end do
        end do
        ! F at the edge, extrapolated from the last two half surfaces.
        bphi = 2*r0*phip*sqrt(1 - (a/r0)**2)/a**2
        print '(a,2es10.2)', 'error of the angle, of F', error, eq%b0*eq%r0/bphi - 1
        call require(error < 1e-5_dp, 'angle of straight field lines')
        call require(abs(eq%b0*eq%r0/bphi - 1) < 1e-4_dp, 'poloidal-current function')
    end subroutine check_lambda
end program test_terpsichore_files
