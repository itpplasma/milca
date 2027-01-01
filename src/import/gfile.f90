module milca_gfile
    !! Complete content of a G-EQDSK file in SI units, its conversion between sign conventions
    !! (COCOS, O. Sauter and S. Yu. Medvedev, Comput. Phys. Commun. 184, 293 (2013)) and the
    !! checks that find a wrongly stated convention (docs/plasma-bundle.md#sign-conventions).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    private
    public :: gfile_t, gfile_read, gfile_write, gfile_convert, gfile_check, gfile_radius, cocos_signs, &
        cocos_known

    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4.0e-7_dp*pi

    type :: gfile_t
        character(48) :: header = ''
        integer :: cocos = 0
        !> Edges of the grid, place of the vacuum field, axis [m]
        real(dp) :: r_min = 0, r_max = 0, z_min = 0, z_max = 0, r_centre = 0, axis(2) = 0
        !> Vacuum field [T] at r_centre, plasma current [A], flux on the axis and at the boundary
        real(dp) :: b_centre = 0, current = 0, psi_axis = 0, psi_edge = 0
        !> On equal steps of the flux from axis to boundary: R B_phi [T m], pressure [Pa], their
        !! derivatives F F' and p' in the flux of the file, safety factor
        real(dp), allocatable :: f(:), p(:), ff(:), pp(:), q(:)
        real(dp), allocatable :: psi(:, :) !! (R, Z)
        real(dp), allocatable :: boundary(:, :), limiter(:, :) !! (2, points), R and Z [m]
    end type gfile_t
contains
    pure logical function cocos_known(cocos)
        integer, intent(in) :: cocos
        cocos_known = cocos >= 1 .and. cocos <= 8 .or. cocos >= 11 .and. cocos <= 18
    end function cocos_known

    pure subroutine cocos_signs(cocos, flux, phi, theta, turns)
        !! Table I of Sauter and Medvedev: sigma_Bp, sigma_RphiZ, sigma_rhothetaphi, e_Bp
        integer, intent(in) :: cocos
        integer, intent(out) :: flux, phi, theta, turns
        integer :: k
        k = mod(cocos, 10)
        flux = merge(1, -1, any(k == [1, 2, 5, 6]))
        phi = merge(1, -1, mod(k, 2) == 1)
        theta = merge(1, -1, any(k == [1, 2, 7, 8]))
        turns = merge(1, 0, cocos > 10)
    end subroutine cocos_signs

    pure subroutine gfile_convert(g, cocos)
        !! The same plasma in the convention cocos. The coordinates turn, the plasma does not.
        type(gfile_t), intent(inout) :: g
        integer, intent(in) :: cocos
        integer :: flux(2), phi(2), theta(2), turns(2), turned, kept
        real(dp) :: factor
        call cocos_signs(g%cocos, flux(1), phi(1), theta(1), turns(1))
        call cocos_signs(cocos, flux(2), phi(2), theta(2), turns(2))
        turned = product(phi); kept = turned*product(flux)
        ! Exact for a change of signs alone
        factor = kept
        if (turns(2) > turns(1)) factor = kept*2*pi
        if (turns(2) < turns(1)) factor = kept/(2*pi)
        g%psi_axis = factor*g%psi_axis; g%psi_edge = factor*g%psi_edge
        g%psi = factor*g%psi
        g%ff = g%ff/factor; g%pp = g%pp/factor
        g%f = turned*g%f; g%b_centre = turned*g%b_centre; g%current = turned*g%current
        g%q = product(theta)*g%q
        g%cocos = cocos
    end subroutine gfile_convert

    subroutine gfile_read(path, cocos, g, message)
        !! message is empty on success
        character(*), intent(in) :: path
        integer, intent(in) :: cocos
        type(gfile_t), intent(out) :: g
        character(:), allocatable, intent(out) :: message
        character(256) :: line
        character(64) :: word
        real(dp) :: v(20)
        integer :: io, status, nr, nz, corners(2), k, last(2)
        message = ''
        open (newunit=io, file=path, status='old', action='read', iostat=status)
        if (status /= 0) then
            message = 'cannot open '//path
            return
        end if
        read (io, '(a)', iostat=status) line
        last = 0
        ! The last two numbers of the first line. Its text may hold spaces
        if (status == 0) then
            do k = 1, 2
                line = adjustl(line); last(1) = len_trim(line)
                last(2) = index(line(:last(1)), ' ', back=.true.)
                word = line(last(2) + 1:last(1))
                if (k == 1) read (word, *, iostat=status) nz
                if (k == 2) read (word, *, iostat=status) nr
                if (status /= 0) exit
                line(last(2) + 1:) = ''
            end do
        end if
        if (status /= 0 .or. min(nr, nz) < 5) then
            ! Without spaces between them in the columns of the format
            rewind (io)
            read (io, '(52x, 2i4)', iostat=status) nr, nz
        end if
        if (status /= 0) then
            call fail('the first line does not end with the numbers of points in R and Z')
            return
        end if
        g%header = line(:len(g%header))
        if (min(nr, nz) < 5 .or. max(nr, nz) > 100000) then
            call fail('the numbers of points in R and Z in the first line are no grid')
            return
        end if
        read (io, '(5e16.9)', iostat=status) v
        if (status /= 0) then
            call fail('lines 2 to 5 do not hold 20 numbers of 16 characters')
            return
        end if
        g%r_min = v(4); g%r_max = v(4) + v(1); g%z_min = v(5) - v(2)/2; g%z_max = v(5) + v(2)/2
        g%r_centre = v(3); g%axis = v(6:7); g%psi_axis = v(8); g%psi_edge = v(9)
        g%b_centre = v(10); g%current = v(11)
        allocate (g%f(nr), g%p(nr), g%ff(nr), g%pp(nr), g%q(nr), g%psi(nr, nz))
        read (io, '(5e16.9)', iostat=status) g%f
        if (status == 0) read (io, '(5e16.9)', iostat=status) g%p
        if (status == 0) read (io, '(5e16.9)', iostat=status) g%ff
        if (status == 0) read (io, '(5e16.9)', iostat=status) g%pp
        if (status == 0) read (io, '(5e16.9)', iostat=status) g%psi
        if (status == 0) read (io, '(5e16.9)', iostat=status) g%q
        if (status == 0) read (io, *, iostat=status) corners
        if (status /= 0) then
            call fail('ends or breaks before the boundary. Is the file complete?')
            return
        end if
        if (corners(1) < 8 .or. corners(2) < 0 .or. maxval(corners) > 100000) then
            call fail('a boundary of at least 8 points is missing behind the safety factor')
            return
        end if
        allocate (g%boundary(2, corners(1)), g%limiter(2, corners(2)))
        read (io, '(5e16.9)', iostat=status) g%boundary
        if (status == 0 .and. corners(2) > 0) read (io, '(5e16.9)', iostat=status) g%limiter
        if (status /= 0) then
            call fail('ends or breaks within the boundary or the limiter')
            return
        end if
        close (io)
        g%cocos = cocos
    contains
        subroutine fail(text)
            character(*), intent(in) :: text
            message = path//': '//text
            close (io)
        end subroutine fail
    end subroutine gfile_read

    subroutine gfile_write(path, g, message)
        !! The format holds ten digits
        character(*), intent(in) :: path
        type(gfile_t), intent(in) :: g
        character(:), allocatable, intent(out) :: message
        integer :: io, status, nr, nz
        message = ''
        nr = size(g%psi, 1); nz = size(g%psi, 2)
        open (newunit=io, file=path, status='replace', action='write', iostat=status)
        if (status /= 0) then
            message = 'cannot write '//path
            return
        end if
        if (max(nr, nz) < 1000) then
            write (io, '(a48, 3i4)') g%header, 0, nr, nz
        else
            write (io, '(a48, 3i6)') g%header, 0, nr, nz
        end if
        write (io, '(5es16.9)') g%r_max - g%r_min, g%z_max - g%z_min, g%r_centre, g%r_min, &
            (g%z_min + g%z_max)/2, g%axis, g%psi_axis, g%psi_edge, g%b_centre, g%current, &
            g%psi_axis, 0.0_dp, g%axis(1), 0.0_dp, g%axis(2), 0.0_dp, g%psi_edge, 0.0_dp, 0.0_dp
        write (io, '(5es16.9)') g%f
        write (io, '(5es16.9)') g%p
        write (io, '(5es16.9)') g%ff
        write (io, '(5es16.9)') g%pp
        write (io, '(5es16.9)') g%psi
        write (io, '(5es16.9)') g%q
        write (io, '(2i5)') size(g%boundary, 2), size(g%limiter, 2)
        write (io, '(5es16.9)') g%boundary
        if (size(g%limiter, 2) > 0) write (io, '(5es16.9)') g%limiter
        close (io, iostat=status)
        if (status /= 0) message = 'cannot write '//path
    end subroutine gfile_write

    subroutine gfile_check(g, message, note, ratio)
        !! message: the content contradicts itself or the stated convention. note: what is odd and
        !! has no effect. ratio: current from the poloidal field on the boundary over that stated.
        type(gfile_t), intent(in) :: g
        character(:), allocatable, intent(out) :: message, note
        real(dp), intent(out) :: ratio
        integer :: flux, phi, theta, turns, found
        real(dp) :: enclosed, tolerance
        message = ''; note = ''; ratio = 0
        if (.not. cocos_known(g%cocos)) then
            message = 'cocos is missing. State the convention of the file, 1 to 8 (flux per radian)'// &
                ' or 11 to 18 (flux per turn), docs/plasma-bundle.md#sign-conventions'
            return
        end if
        if (.not. (all(ieee_is_finite(g%psi)) .and. all(ieee_is_finite(g%f)) &
                .and. all(ieee_is_finite(g%p)) .and. all(ieee_is_finite(g%q)) &
                .and. all(ieee_is_finite(g%ff)) .and. all(ieee_is_finite(g%pp)) &
                .and. all(ieee_is_finite(g%boundary)) .and. all(ieee_is_finite(g%limiter)))) then
            message = 'the flux, a profile or the boundary is not finite'
            return
        end if
        if (.not. (g%r_min >= 0 .and. g%r_max > g%r_min .and. g%z_max > g%z_min)) then
            message = 'the grid in R and Z has no extent or reaches R < 0'
            return
        end if
        if (g%axis(1) <= g%r_min .or. g%axis(1) >= g%r_max .or. g%axis(2) <= g%z_min &
                .or. g%axis(2) >= g%z_max) then
            message = 'the magnetic axis lies outside of the grid'
            return
        end if
        if (any(g%boundary(1, :) < g%r_min) .or. any(g%boundary(1, :) > g%r_max) .or. &
                any(g%boundary(2, :) < g%z_min) .or. any(g%boundary(2, :) > g%z_max)) then
            message = 'the boundary leaves the grid. Are both in metres?'
            return
        end if
        if (.not. (abs(g%current) > 0 .and. abs(g%b_centre) > 0)) then
            message = 'the plasma current or the vacuum field is zero, so that no sign can be checked'
            return
        end if
        if (.not. g%r_centre > 0) then
            message = 'the radius that belongs to the vacuum field is missing'
            return
        end if
        if (.not. abs(g%psi_edge - g%psi_axis) > 0) then
            message = 'the flux is equal on the axis and at the boundary'
            return
        end if
        if (g%f(size(g%f))*g%b_centre <= 0) then
            message = 'F = R B_phi at the boundary and the vacuum field have opposite signs'
            return
        end if
        call cocos_signs(g%cocos, flux, phi, theta, turns)
        if ((g%psi_edge - g%psi_axis)*g%current*flux < 0) then
            message = 'the flux '//trim(merge('falls', 'rises', g%psi_edge < g%psi_axis))// &
                ' outwards with this sign of the current, which cocos = '//number(g%cocos)// &
                ' excludes. It fits cocos = '//alternatives(-flux, turns)
            return
        end if
        ! Ampere's law on the boundary. A factor of 2 pi is the unit of the flux
        ratio = boundary_current(g)*merge(1/(2*pi), 1.0_dp, turns == 1)/abs(g%current)
        found = nint(log(max(ratio, tiny(1.0_dp)))/log(2*pi))
        enclosed = ratio/(2*pi)**found
        tolerance = 0.1_dp
        if (abs(enclosed - 1) > tolerance .or. abs(found) > 1) then
            message = 'the poloidal field at the boundary belongs to '//percent(ratio)// &
                ' % of the stated plasma current'
            return
        end if
        if (found /= 0) then
            message = 'the flux is given per '//trim(merge('radian', 'turn  ', found < 0))// &
                ', which cocos = '//number(g%cocos)//' excludes. Use cocos = '// &
                number(g%cocos + merge(-10, 10, found < 0))
            if (.not. cocos_known(g%cocos + merge(-10, 10, found < 0))) &
                message = 'the flux has a factor of 2 pi that no cocos explains'
            return
        end if
        if (g%q(size(g%q))*g%current*g%b_centre*theta < 0) note = 'the sign of the safety factor '// &
            'does not fit cocos = '//number(g%cocos)//'. The signs of current and field are used instead'
    end subroutine gfile_check

    pure function gfile_radius(g) result(rho)
        !! Root of the normalised toroidal flux at the equal steps of the poloidal flux, the
        !! integral of q of the parabola through three nodes
        type(gfile_t), intent(in) :: g
        real(dp) :: rho(size(g%q))
        integer :: k, n
        n = size(g%q)
        rho(1) = 0
        do k = 2, n
            if (k < n) then
                rho(k) = rho(k - 1) + (5*g%q(k - 1) + 8*g%q(k) - g%q(k + 1))/12
            else
                rho(k) = rho(k - 1) + (5*g%q(k) + 8*g%q(k - 1) - g%q(k - 2))/12
            end if
        end do
        rho = sqrt(max(rho/rho(n), 0.0_dp))
    end function gfile_radius

    function alternatives(flux, turns) result(text)
        integer, intent(in) :: flux, turns
        character(:), allocatable :: text
        integer :: k, a, b, c, e
        text = ''
        do k = 1, 8
            call cocos_signs(k + 10*turns, a, b, c, e)
            if (a /= flux) cycle
            if (text /= '') text = text//', '
            text = text//number(k + 10*turns)
        end do
    end function alternatives

    real(dp) function boundary_current(g) result(current)
        !! |grad psi|/(mu0 R) along the boundary. The normal derivative uses points inside of the
        !! plasma only, because some codes write a constant flux outside.
        type(gfile_t), intent(in) :: g
        real(dp) :: a(2), x(2), b(2), normal(2), h, turn
        integer :: k, n
        n = size(g%boundary, 2)
        h = maxval([g%r_max - g%r_min, g%z_max - g%z_min]/(shape(g%psi) - 1))
        current = 0; turn = 0
        do k = 1, n
            a = g%boundary(:, k); b = g%boundary(:, mod(k, n) + 1)
            turn = turn + (a(1)*b(2) - a(2)*b(1))
        end do
        do k = 1, n
            ! Corners lie on the boundary, the chords between them inside of it
            a = g%boundary(:, mod(k - 2 + n, n) + 1); x = g%boundary(:, k)
            b = g%boundary(:, mod(k, n) + 1)
            if (.not. norm2(b - a) > 0) cycle
            normal = sign(1.0_dp, turn)*[a(2) - b(2), b(1) - a(1)]/norm2(b - a)
            ! Second order at the boundary from the flux at distances of 2 and 4 cells
            current = current + (norm2(x - a) + norm2(b - x))/2* &
                abs(3*g%psi_edge - 4*flux_at(g, x + 2*h*normal) + flux_at(g, x + 4*h*normal)) &
                /(4*h*mu0*x(1))
        end do
    end function boundary_current

    pure real(dp) function flux_at(g, x) result(value)
        !! Parabolas through the three nearest nodes in each direction
        type(gfile_t), intent(in) :: g
        real(dp), intent(in) :: x(2)
        real(dp) :: u(2), w(3, 2)
        integer :: k(2)
        u = (x - [g%r_min, g%z_min])/([g%r_max - g%r_min, g%z_max - g%z_min]/(shape(g%psi) - 1)) + 1
        k = min(max(nint(u), 2), shape(g%psi) - 1)
        u = u - k
        w(1, :) = u*(u - 1)/2; w(2, :) = 1 - u**2; w(3, :) = u*(u + 1)/2
        value = dot_product(w(:, 1), matmul(g%psi(k(1) - 1:k(1) + 1, k(2) - 1:k(2) + 1), w(:, 2)))
    end function flux_at

    function number(k) result(text)
        integer, intent(in) :: k
        character(:), allocatable :: text
        character(12) :: buffer
        write (buffer, '(i0)') k
        text = trim(buffer)
    end function number

    function percent(x) result(text)
        real(dp), intent(in) :: x
        character(:), allocatable :: text
        character(16) :: buffer
        write (buffer, '(f0.1)') 100*min(x, 1.0e6_dp)
        text = trim(buffer)
    end function percent
end module milca_gfile
