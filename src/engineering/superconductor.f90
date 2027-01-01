module milca_superconductor
    !! Critical current density of NbTi, Nb3Sn and REBCO tapes, current-sharing temperature and
    !! strain margin with derivatives (docs/magnets.md).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_magnet_leaves, only: critical_nbti, critical_nbti_jvp, critical_nb3sn, &
        critical_nb3sn_jvp, limit_nb3sn, critical_tape, critical_tape_jvp
    implicit none
    private
    public :: superconductor_t, superconductor, critical_current, sharing_temperature, &
        critical_strain

    integer, parameter :: NBTI = 1, NB3SN = 2, TAPE = 3
    real(dp), parameter :: pi = acos(-1.0_dp)

    type :: superconductor_t
        character(8) :: name = ''
        integer :: kind = 0
        !> Coefficients in the order of the leaf, scale in A/m^2 of the section without copper, for
        !> a tape of its whole section
        real(dp) :: c(8) = 0, scale = 0
        !> Applied strain at which the strain of the filaments vanishes (Nb3Sn)
        real(dp) :: offset = 0
        !> Range of the measurements: field [T], temperature [K], strain. Relative error inside
        real(dp) :: field(2) = 0, temperature(2) = 0, strain(2) = 0, error = 0
    end type superconductor_t
contains
    subroutine superconductor(name, s, status, density, exponent, slope)
        !! density [A/m^2]: measured on the own strand or tape at 4.2 K and 5 T (NbTi), 12 T at the
        !! strain -0.25 % (Nb3Sn), 19 T across the tape (REBCO). Tapes: exponent of the field and
        !! slope of the exponential in temperature [K]
        character(*), intent(in) :: name
        type(superconductor_t), intent(out) :: s
        integer, intent(out) :: status
        real(dp), intent(in), optional :: density, exponent, slope
        real(dp) :: j
        status = 0
        s%name = name
        select case (name)
        case ('NbTi') ! LHC dipole strand
            s%kind = NBTI
            s%c = [27.04_dp, 0.57_dp, 0.9_dp, 2.32_dp, 14.5_dp, 9.2_dp, 0.0_dp, 0.0_dp]
            s%scale = 3.0e9_dp
            s%field = [1.0_dp, 11.0_dp]; s%temperature = [1.9_dp, 6.0_dp]
            s%strain = [-0.005_dp, 0.005_dp]; s%error = 0.1_dp
        case ('Nb3Sn') ! Strand of the ITER central solenoid insert: 0.83 mm, half copper
            s%kind = NB3SN
            s%c = [45.74_dp, 4.431_dp, 0.00232_dp, 29.39_dp, 16.48_dp, 0.556_dp, 1.698_dp, 0.0_dp]
            s%scale = 21851/(pi/8*0.83e-3_dp**2)
            s%offset = 0.00061_dp
            s%field = [5.0_dp, 15.0_dp]; s%temperature = [4.2_dp, 12.0_dp]
            s%strain = [-0.009_dp, 0.003_dp]
            ! Strands of other makers carry up to 30 % less or more
            s%error = merge(0.1_dp, 0.3_dp, present(density))
        case ('REBCO')
            s%kind = TAPE
            s%scale = 1.0e9_dp; s%c(1) = 0.65_dp; s%c(2) = 25
            if (present(density)) s%scale = density
            if (present(exponent)) s%c(1) = exponent
            if (present(slope)) s%c(2) = slope
            s%field = [0.5_dp, 19.0_dp]; s%temperature = [4.2_dp, 40.0_dp]
            s%strain = [-0.002_dp, 0.004_dp]; s%error = 0.1_dp
        case default
            status = 1
        end select
        if (.not. present(density) .or. s%kind == TAPE) return
        call critical_current(s, merge(5.0_dp, 12.0_dp, s%kind == NBTI), 4.2_dp, &
            merge(0.0_dp, -0.0025_dp, s%kind == NBTI), j)
        s%scale = s%scale*density/j
    end subroutine superconductor

    !> Current density [A/m^2] and its derivatives in the field, the temperature and the strain.
    !! Zero beyond the critical surface. error is relative and grows by 100 % per width of the
    !! measured range outside of it.
    subroutine critical_current(s, b, t, strain, j, dj, error, inside)
        type(superconductor_t), intent(in) :: s
        real(dp), intent(in) :: b, t, strain
        real(dp), intent(out) :: j
        real(dp), intent(out), optional :: dj(3), error
        logical, intent(out), optional :: inside
        real(dp) :: d(3), far
        integer :: i
        j = 0
        d = 0
        if (b > 0 .and. t > 0 .and. t < critical_temperature(s, b, strain)) then
            associate (c => s%c)
                select case (s%kind)
                case (NBTI)
                    call critical_nbti(b, t, c(1), c(2), c(3), c(4), c(5), c(6), j)
                    do i = 1, 2
                        call critical_nbti_jvp(b, t, c(1), c(2), c(3), c(4), c(5), c(6), unit(1), &
                            unit(2), 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, d(i))
                    end do
                case (NB3SN)
                    call critical_nb3sn(b, t, strain - s%offset, 1.0_dp, c(1), c(2), c(3), c(4), &
                        c(5), c(6), c(7), j)
                    do i = 1, 3
                        call critical_nb3sn_jvp(b, t, strain - s%offset, 1.0_dp, c(1), c(2), c(3), &
                            c(4), c(5), c(6), c(7), unit(1), unit(2), unit(3), 0.0_dp, 0.0_dp, &
                            0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, d(i))
                    end do
                case (TAPE)
                    call critical_tape(b, t, 1.0_dp, c(1), 19.0_dp, 4.2_dp, c(2), j)
                    do i = 1, 2
                        call critical_tape_jvp(b, t, 1.0_dp, c(1), 19.0_dp, 4.2_dp, c(2), unit(1), &
                            unit(2), 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, d(i))
                    end do
                end select
            end associate
            j = s%scale*j
            d = s%scale*d
        end if
        if (present(dj)) dj = d
        far = outside(b, s%field) + outside(t, s%temperature) + outside(strain, s%strain)
        if (present(error)) error = s%error + far
        if (present(inside)) inside = .not. far > 0
    contains
        pure real(dp) function unit(k)
            integer, intent(in) :: k
            unit = merge(1.0_dp, 0.0_dp, i == k)
        end function unit
        pure real(dp) function outside(x, range)
            real(dp), intent(in) :: x, range(2)
            outside = max(range(1) - x, x - range(2), 0.0_dp)/(range(2) - range(1))
        end function outside
    end subroutine critical_current

    !> Temperature at which the critical current vanishes [K]
    real(dp) function critical_temperature(s, b, strain) result(t)
        type(superconductor_t), intent(in) :: s
        real(dp), intent(in) :: b, strain
        real(dp) :: f, tc, bc
        select case (s%kind)
        case (NBTI)
            t = s%c(6)*max(0.0_dp, 1 - b/s%c(5))**(1/1.7_dp)
        case (NB3SN)
            call limit_nb3sn(1.0_dp, strain - s%offset, s%c(1), s%c(2), s%c(3), s%c(4), s%c(5), f, tc, bc)
            t = 0
            if (f > 0) t = tc*max(0.0_dp, 1 - b/(s%c(4)*f))**(1/1.52_dp)
        case default
            ! The fit ends where the exponential does, far below the critical temperature
            t = 77
        end select
    end function critical_temperature

    !> Temperature at which the critical current density is j [K], and its derivatives in field,
    !! strain and j. Zero if the conductor does not carry j at 1 K.
    subroutine sharing_temperature(s, b, strain, j, t, dt)
        type(superconductor_t), intent(in) :: s
        real(dp), intent(in) :: b, strain, j
        real(dp), intent(out) :: t, dt(3)
        real(dp) :: low, high, f, df(3)
        integer :: i
        dt = 0
        low = 1; high = critical_temperature(s, b, strain)
        t = 0
        if (high <= low) return
        call critical_current(s, b, low, strain, f)
        if (f < j) return
        ! Newton steps in ln j, every third step halves the bracket so that it always shrinks
        t = 0.5_dp*(low + high)
        do i = 1, 200
            call critical_current(s, b, t, strain, f, df)
            if (abs(f - j) < 1.0e-13_dp*j .or. high - low < 1.0e-14_dp*high) exit
            if (f > j) then
                low = t
            else
                high = t
            end if
            if (f > 0) t = t - log(f/j)*f/df(2)
            if (mod(i, 3) == 0 .or. .not. (t > low .and. t < high)) t = 0.5_dp*(low + high)
        end do
        call critical_current(s, b, t, strain, f, df)
        if (df(2) < 0) dt = [-df(1), -df(3), 1.0_dp]/df(2)
    end subroutine sharing_temperature

    !> The compressive and the tensile strain at which Nb3Sn just carries j, 0 if it never does.
    !! The other conductors return the range of their measurements.
    subroutine critical_strain(s, b, t, j, strain)
        type(superconductor_t), intent(in) :: s
        real(dp), intent(in) :: b, t, j
        real(dp), intent(out) :: strain(2)
        real(dp) :: f, df(3), best, edge, mid, low
        integer :: side, i
        strain = s%strain
        if (s%kind /= NB3SN) return
        ! The maximum lies where the strain function has its maximum
        best = s%offset
        do i = 1, 60
            call critical_current(s, b, t, best, f, df)
            best = best + sign(0.01_dp*0.7_dp**i, df(3))
        end do
        strain = 0
        call critical_current(s, b, t, best, f)
        if (f < j) return
        do side = 1, 2
            low = best; edge = best + merge(-0.03_dp, 0.03_dp, side == 1)
            do i = 1, 60
                mid = 0.5_dp*(low + edge)
                call critical_current(s, b, t, mid, f)
                if (f > j) then
                    low = mid
                else
                    edge = mid
                end if
            end do
            strain(side) = low
        end do
    end subroutine critical_strain
end module milca_superconductor
