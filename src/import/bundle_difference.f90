module milca_bundle_difference
    !! What two plasma bundles do not share. The comparison of two results begins with it
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_bundle, only: bundle_t
    use milca_gfile, only: gfile_t, gfile_convert
    implicit none
    private
    public :: bundle_difference

    !> G-EQDSK files hold ten digits
    real(dp), parameter :: equal = 1.0e-8_dp
contains
    subroutine bundle_difference(io, a, b, same)
        !! One line of a table for each difference above 1e-8 of the larger value. same is for the
        !! inputs with stated errors. Another format of the equilibrium alone does not change it
        integer, intent(in) :: io
        type(bundle_t), intent(in) :: a, b
        logical, intent(out) :: same
        type(gfile_t) :: g, h
        integer :: k, j
        same = .true.
        write (io, '(a)') '## Input', '', '| Quantity | Largest difference [%] |', '|---|---|'
        if (a%device /= b%device) call other('device', trim(a%device)//' and '//trim(b%device))
        if (a%format /= b%format) write (io, '(a)') '| format of the equilibrium | '//trim(a%format)// &
            ' and '//trim(b%format)//', the values are not compared |'
        if (allocated(a%gfile) .and. allocated(b%gfile)) then
            g = a%gfile; h = b%gfile
            call gfile_convert(g, 17); call gfile_convert(h, 17)
            call numbers('plasma current', [g%current], [h%current])
            call numbers('vacuum field', [g%b_centre*g%r_centre], [h%b_centre*h%r_centre])
            call numbers('magnetic axis', g%axis, h%axis)
            call numbers('poloidal flux', [g%psi_edge - g%psi_axis], [h%psi_edge - h%psi_axis])
            call lists('pressure of the equilibrium', steps(size(g%p)), g%p, steps(size(h%p)), h%p)
            call lists('safety factor', steps(size(g%q)), g%q, steps(size(h%q)), h%q)
        else if (allocated(a%wout) .and. allocated(b%wout)) then
            call numbers('toroidal flux', [a%wout%phiedge], [b%wout%phiedge])
            call numbers('radius at the boundary', [a%rho_boundary], [b%rho_boundary])
            call numbers('periods', [real(a%wout%nfp, dp)], [real(b%wout%nfp, dp)])
            call lists('rotational transform', a%wout%sf, a%wout%iotaf, b%wout%sf, b%wout%iotaf)
            call lists('pressure of the equilibrium', a%wout%sf, a%wout%presf, b%wout%sf, b%wout%presf)
        end if
        if (allocated(a%ampere_turns) .neqv. allocated(b%ampere_turns)) then
            call other('coils', 'only in one of them')
        else if (allocated(a%ampere_turns)) then
            call numbers('ampere-turns of the coils', a%ampere_turns, b%ampere_turns)
        end if
        if (allocated(a%rho) .neqv. allocated(b%rho)) then
            call other('profiles', 'only in one of them')
        else if (allocated(a%rho)) then
            call lists('electron density', a%rho, a%density, b%rho, b%density)
            call lists('electron temperature', a%rho, a%temperature, b%rho, b%temperature)
            do k = 1, size(a%ions)
                do j = 1, size(b%ions)
                    if (abs(a%ions(k)%z - b%ions(j)%z) < 0.5_dp .and. abs(a%ions(k)%a - b%ions(j)%a) &
                        < 0.5_dp) exit
                end do
                if (j > size(b%ions)) then
                    call other('ion '//trim(a%ions(k)%name), 'only in the first')
                    cycle
                end if
                call lists('density of '//trim(a%ions(k)%name), a%rho, a%ions(k)%density, b%rho, &
                    b%ions(j)%density)
                call lists('temperature of '//trim(a%ions(k)%name), a%rho, a%ions(k)%temperature, b%rho, &
                    b%ions(j)%temperature)
                call lists('charge of '//trim(a%ions(k)%name), a%rho, filled(a%ions(k)%charge, a%ions(k)%z, &
                    size(a%rho)), b%rho, filled(b%ions(j)%charge, b%ions(j)%z, size(b%rho)))
                call lists('fast '//trim(a%ions(k)%name), a%rho, filled(a%ions(k)%fast, 0.0_dp, &
                    size(a%rho)), b%rho, filled(b%ions(j)%fast, 0.0_dp, size(b%rho)))
            end do
            if (size(b%ions) > size(a%ions)) call other('ions', 'more in the second')
        end if
        if (size(a%sources) /= size(b%sources)) then
            call other('sources', 'unlike numbers')
        else if (allocated(a%rho) .and. allocated(b%rho)) then
            do k = 1, size(a%sources)
                associate (u => a%sources(k), v => b%sources(k), n => size(a%rho), m => size(b%rho))
                    if (u%name /= v%name) then
                        call other('source '//trim(u%name), trim(v%name)//' in the second')
                        cycle
                    end if
                    call lists('source '//trim(u%name)//', to electrons', a%rho, &
                        filled(u%electrons, 0.0_dp, n), b%rho, filled(v%electrons, 0.0_dp, m))
                    call lists('source '//trim(u%name)//', to ions', a%rho, filled(u%ions, 0.0_dp, n), &
                        b%rho, filled(v%ions, 0.0_dp, m))
                    call lists('source '//trim(u%name)//', particles', a%rho, &
                        filled(u%particles, 0.0_dp, n), b%rho, filled(v%particles, 0.0_dp, m))
                    call lists('source '//trim(u%name)//', current', a%rho, &
                        filled(u%current, 0.0_dp, n), b%rho, filled(v%current, 0.0_dp, m))
                end associate
            end do
        end if
        if (size(a%beams) /= size(b%beams)) then
            call other('beams', 'unlike numbers')
        else
            do k = 1, size(a%beams)
                associate (u => a%beams(k), v => b%beams(k))
                    call numbers('beam '//trim(u%name)//', energy', [u%energy], [v%energy])
                    call numbers('beam '//trim(u%name)//', power', [u%power], [v%power])
                    call numbers('beam '//trim(u%name)//', mass, charge and shares', [u%a, u%z, u%shares], &
                        [v%a, v%z, v%shares])
                    call numbers('beam '//trim(u%name)//', place and direction', [u%position, &
                        u%toroidal_angle, u%poloidal_angle, u%radius, u%focus], [v%position, &
                        v%toroidal_angle, v%poloidal_angle, v%radius, v%focus])
                end associate
            end do
        end if
        if (size(a%launchers) /= size(b%launchers)) then
            call other('launchers', 'unlike numbers')
        else
            do k = 1, size(a%launchers)
                associate (u => a%launchers(k), v => b%launchers(k))
                    if (u%mode /= v%mode) call other('launcher '//trim(u%name), 'unlike modes')
                    call numbers('launcher '//trim(u%name)//', frequency', [u%frequency], [v%frequency])
                    call numbers('launcher '//trim(u%name)//', power', [u%power], [v%power])
                    call numbers('launcher '//trim(u%name)//', place and direction', [u%position, &
                        u%toroidal_angle, u%poloidal_angle, u%radius, u%focus], [v%position, &
                        v%toroidal_angle, v%poloidal_angle, v%radius, v%focus])
                end associate
            end do
        end if
        if (size(a%antennas) /= size(b%antennas)) then
            call other('antennas', 'unlike numbers')
        else if (size(a%antennas) > 0) then
            call numbers('frequency of the antennas', a%antennas%frequency, b%antennas%frequency)
            call numbers('power of the antennas', a%antennas%power, b%antennas%power)
        end if
        if (size(a%walls) /= size(b%walls)) then
            call other('walls', 'unlike numbers')
        else
            do k = 1, size(a%walls)
                if (allocated(a%walls(k)%outline) .and. allocated(b%walls(k)%outline)) then
                    call numbers('wall '//trim(a%walls(k)%name), reshape(a%walls(k)%outline, &
                        [size(a%walls(k)%outline)]), reshape(b%walls(k)%outline, [size(b%walls(k)%outline)]))
                else
                    call numbers('extent of wall '//trim(a%walls(k)%name), reshape(a%walls(k)%box, [6]), &
                        reshape(b%walls(k)%box, [6]))
                end if
            end do
        end if
        if (same) write (io, '(a)') '| stated input | none above 1e-6 % |'
    contains
        subroutine other(name, text)
            character(*), intent(in) :: name, text
            write (io, '(a)') '| '//name//' | '//text//' |'
            same = .false.
        end subroutine other

        subroutine numbers(name, x, y)
            character(*), intent(in) :: name
            real(dp), intent(in) :: x(:), y(:)
            real(dp) :: largest
            if (size(x) /= size(y)) then
                call other(name, 'unlike numbers of values')
                return
            end if
            largest = maxval(abs(x - y))/max(maxval(abs(x)), maxval(abs(y)), tiny(1.0_dp))
            if (largest <= equal) return
            write (io, '(a, es10.3, a)') '| '//name//' | ', 100*largest, ' |'
            same = .false.
        end subroutine numbers

        subroutine lists(name, x, y, u, v)
            !! On the nodes of the first
            character(*), intent(in) :: name
            real(dp), intent(in) :: x(:), y(:), u(:), v(:)
            integer :: i
            call numbers(name, y, [(between(u, v, x(i)), i=1, size(x))])
        end subroutine lists
    end subroutine bundle_difference

    pure function filled(y, constant, n) result(x)
        !! y, or its default at n nodes if the bundle does not give it
        real(dp), allocatable, intent(in) :: y(:)
        real(dp), intent(in) :: constant
        integer, intent(in) :: n
        real(dp) :: x(n)
        x = constant
        if (allocated(y)) x = y
    end function filled

    pure function steps(n) result(x)
        integer, intent(in) :: n
        real(dp) :: x(n)
        integer :: k
        x = [((k - 1.0_dp)/(n - 1), k=1, n)]
    end function steps

    pure real(dp) function between(x, y, at) result(value)
        real(dp), intent(in) :: x(:), y(:), at
        integer :: k
        k = min(max(count(x <= at), 1), size(x) - 1)
        value = y(k) + min(max((at - x(k))/(x(k + 1) - x(k)), 0.0_dp), 1.0_dp)*(y(k + 1) - y(k))
    end function between
end module milca_bundle_difference
