!> Quasilinear fluxes of milca_gk_turbulent_flux for published nonlinear runs (README.md).
!! usage: turbulent_flux_runs cgyro CGYRO_CSV
!!        turbulent_flux_runs stella STELLA_CSV DEVICE [WOUT MINOR_RADIUS LENGTH]
!!        turbulent_flux_runs electron ELECTRON_CSV WOUT MINOR_RADIUS LENGTH
!!        turbulent_flux_runs cases FILE (cgyro | stella) ...
!! CBC needs no file. LENGTH: two poloidal turns of the line over the minor radius. The third form
!! writes the cases for line_modes.f90 instead of solving them, those of stella with a further
!! number POINTS behind LENGTH and with the runs with Boltzmann electrons
program turbulent_flux_runs
    use, intrinsic :: iso_fortran_env, only: dp => real64, int32
    use milca_flux_chart, only: flux_point_t
    use milca_gk_line, only: gk_species_t
    use milca_gk_miller, only: gk_miller_t, gk_miller_line
    use milca_gk_turbulent_flux, only: gk_turbulent_flux, gk_electron_scale
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_itg_lines, only: field_line
    implicit none
    real(dp), parameter :: unit = 2*sqrt(2.0_dp) !! thermal speed sqrt(2 T/m) in the flux unit of stella
    character(512) :: mode, path
    character(20) :: name
    character(400) :: row
    real(dp), allocatable :: line(:, :)
    real(dp) :: x(16), f(3), dl, scale, flux(2, 3, 2), turns
    type(gk_species_t) :: s(2)
    integer :: io, status, shift = 0, out, written = 0
    logical :: stellarator = .false.

    call get_command_argument(1, mode)
    if (mode == 'cases') then
        shift = 2
        call get_command_argument(2, path)
        open (newunit=out, file=trim(path), access='stream', form='unformatted', status='replace')
        write (out) [0_int32, 0_int32, 2_int32]
    end if
    call get_command_argument(1 + shift, mode)
    call get_command_argument(2 + shift, path)
    if (mode == 'electron') then
        call electron()
    else if (mode == 'cgyro') then
        open (newunit=io, file=trim(path), status='old')
        read (io, '(a)') row
        allocate (line(8, 75))
        print '(a)', 'case,particles,heat_i,heat_e,cgyro_particles,cgyro_heat_i,cgyro_heat_e'
        do
            read (io, '(a)', iostat=status) row
            if (status /= 0) exit
            name = row(:index(row, ',') - 1)
            read (row(index(row, ',') + 1:), *) x, f
            call gk_miller_line(gk_miller_t(x(1), x(2), x(3), x(4), x(5), x(6), x(7), x(8), x(9)), &
                3.0_dp, 75, dl, line, scale)
            s(1) = gk_species_t(temperature=x(11), mass=x(12), fprim=x(14), tprim=x(15))
            s(2) = gk_species_t(charge=-1.0_dp, mass=x(13), fprim=x(14), tprim=x(16), nu=x(10))
            call fluxes(3.0_dp)
            flux = flux*x(6) ! toroidal-flux radius
            print '(a, 6(",", es11.4))', trim(name), sum(flux(1, :, 1)), sum(flux(2, :, 1)), &
                sum(flux(2, :, 2)), f
        end do
    else
        call stella()
    end if
    if (shift > 0) write (out, pos=1) int([written, size(line, 2)], int32)
contains
    subroutine fluxes(length)
        real(dp), intent(in) :: length
        integer :: j
        if (shift > 0) then
            write (out) length, dl, line, (s(j)%charge, s(j)%density, s(j)%temperature, s(j)%mass, &
                s(j)%fprim, s(j)%tprim, s(j)%nu, merge(1.0_dp, 0.0_dp, s(j)%boltzmann), j=1, 2)
            written = written + 1
            flux = 0
            return
        end if
        call gk_turbulent_flux(line, dl, length, s, flux, status, stellarator=stellarator)
        if (status /= 0) error stop 'modes'
        do j = 1, 2
            flux(:, 2, j) = flux(:, 2, j)*s(j)%fprim
            flux(:, 3, j) = flux(:, 3, j)*s(j)%tprim
        end do
    end subroutine fluxes

    subroutine electron()
        !! In units of the electrons, m_ref = m_e
        real(dp) :: y(7), heat
        open (newunit=io, file=trim(path), status='old')
        read (io, '(a)') row
        print '(a)', 'case,heat_e,published_heat_e'
        do
            read (io, '(a)', iostat=status) row
            if (status /= 0) exit
            name = row(:index(row, ',') - 1)
            read (row(index(row, ',') + 1:), *) y
            if (y(1) > 0) then
                if (.not. allocated(line)) allocate (line(8, 75))
                turns = 3
                call gk_miller_line(gk_miller_t(r=y(1), major=y(2), q=y(3), shear=y(4)), turns, 75, &
                    dl, line, scale)
            else if (turns > 2) then
                deallocate (line)
                call stellarator_line(3)
            end if
            s(1) = gk_species_t(fprim=y(5), tprim=y(6))
            s(2) = gk_species_t(charge=-1.0_dp, fprim=y(5), tprim=y(6))
            call gk_electron_scale(line, dl, turns, s, heat, status)
            if (status /= 0) error stop 'modes'
            print '(a, 2(",", f0.3))', trim(name), heat, y(7)
        end do
    end subroutine electron

    subroutine stellarator_line(first)
        !! From the arguments WOUT MINOR LENGTH, which start at number first
        integer, intent(in) :: first
        type(vmec_flux_t) :: eq
        type(flux_point_t) :: edge
        character(200) :: reason, wout, word(2)
        real(dp) :: minor, length
        integer :: points
        call get_command_argument(first, wout)
        call get_command_argument(first + 1, word(1)); read (word(1), *) minor
        call get_command_argument(first + 2, word(2)); read (word(2), *) length
        call vmec_flux_read(trim(wout), 1.0_dp, eq, status, reason)
        if (status /= 0) error stop 'equilibrium'
        turns = 2
        points = 2*nint(0.65_dp*length)
        if (shift > 0) then
            call get_command_argument(first + 3, word(1)); read (word(1), *) points
        end if
        allocate (line(8, points))
        dl = length/size(line, 2)
        call eq%evaluate(1.0_dp, 0.0_dp, 0.0_dp, edge)
        call field_line(eq, 0.7_dp, 0.0_dp, 0.0_dp, minor, abs(edge%psi1)/minor**2, dl, line, status)
        if (status /= 0) error stop 'line'
        line(6, :) = line(5, :) ! the runs have no pressure
    end subroutine stellarator_line

    subroutine stella()
        character(200) :: device
        real(dp), parameter :: ti(4) = [3, 3, 0, 3], te(4) = [0, 3, 0, 0]
        integer :: d, k
        call get_command_argument(3 + shift, device)
        if (device == 'CBC') then
            allocate (line(8, 75))
            turns = 3
            call gk_miller_line(gk_miller_t(r=0.5_dp, major=2.77778_dp, q=1.4_dp, shear=0.8_dp), &
                turns, 75, dl, line, scale)
        else
            call stellarator_line(4 + shift)
            stellarator = .true.
        end if
        print '(a)', 'device,electrons,tprim_i,tprim_e,fprim,heat_i,heat_e,stella_heat_i,stella_heat_e'
        do d = 1, merge(4, 3, shift > 0 .or. stellarator)
            do k = 0, 8
                s(1) = gk_species_t(fprim=k/2.0_dp, tprim=ti(d))
                s(2) = gk_species_t(charge=-1.0_dp, mass=1/1836.0_dp, fprim=k/2.0_dp, tprim=te(d), &
                    boltzmann=d == 4)
                call fluxes(turns)
                print '(2a, 7(",", f0.3))', trim(device), ','//trim(merge('adiabatic', 'kinetic  ', d == 4)), ti(d), te(d), k/2.0_dp, &
                    sum(flux(2, :, 1))/unit, sum(flux(2, :, 2))/unit, &
                    published(trim(device), 'Qi', d == 4, ti(d), te(d), k/2.0_dp), &
                    published(trim(device), 'Qe', d == 4, ti(d), te(d), k/2.0_dp)
            end do
        end do
    end subroutine stella

    real(dp) function published(device, what, boltzmann, ti, te, fprim) result(value)
        !! -1 where the figure has no point
        character(*), intent(in) :: device, what
        logical, intent(in) :: boltzmann
        real(dp), intent(in) :: ti, te, fprim
        character(20) :: text(3)
        real(dp) :: number(4)
        value = -1
        open (newunit=io, file=trim(path), status='old')
        read (io, '(a)') row
        do
            read (io, *, iostat=status) text, number
            if (status /= 0) exit
            if (text(1) == device .and. text(2) == what .and. text(3) == merge('adiabatic', 'kinetic  ', boltzmann) .and. &
                all(abs(number(:3) - [ti, te, fprim]) < 0.03_dp)) value = number(4)
        end do
        close (io)
    end function published
end program turbulent_flux_runs
