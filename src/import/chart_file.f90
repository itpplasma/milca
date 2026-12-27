module milca_chart_file
    !! Flux chart from an equilibrium file of any of the readers.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_flux_chart, only: flux_equilibrium_t
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_ideal_flux_tokamak, only: tokamak_chart_t, tokamak_chart_init
    use milca_vacuum_surfaces, only: psi_grid_t, eqdsk_read
    implicit none
    private
    public :: chart_file_read
contains
    subroutine chart_file_read(path, eq, nfp, unit, axisymmetric, status, reason)
        !! VMEC wout file or G-EQDSK file, rho the root of the normalised toroidal flux
        character(*), intent(in) :: path
        class(flux_equilibrium_t), allocatable, intent(out) :: eq
        integer, intent(out) :: nfp, status
        real(dp), intent(out) :: unit !! field [T] of the chart
        logical, intent(out) :: axisymmetric
        character(*), intent(out) :: reason
        type(vmec_flux_t), allocatable :: vmec
        type(tokamak_chart_t), allocatable :: tokamak
        type(psi_grid_t) :: grid
        character(4) :: magic
        integer :: io
        nfp = 1; unit = 1; axisymmetric = .true.; reason = ''
        ! NetCDF files begin with CDF or, on HDF5, with HDF in the second byte
        open (newunit=io, file=path, access='stream', form='unformatted', status='old', &
            action='read', iostat=status)
        if (status /= 0) then
            reason = 'cannot open the file'
            return
        end if
        read (io, iostat=status) magic
        close (io)
        if (magic(1:3) == 'CDF' .or. magic(2:4) == 'HDF') then
            allocate (vmec)
            call vmec_flux_read(path, 1.0_dp, vmec, status, reason)
            if (status /= 0) return
            unit = vmec%b0; nfp = vmec%state%nfp
            axisymmetric = all(abs(vmec%state%xn) < 0.5_dp)
            call move_alloc(vmec, eq)
        else
            allocate (tokamak)
            call eqdsk_read(path, grid, status)
            reason = 'not a VMEC or G-EQDSK file'
            if (status /= 0) return
            ! A separatrix has no regular chart: the plasma ends at 0.99 of the poloidal flux
            call tokamak_chart_init(tokamak, grid, 0.99_dp, 0, 40, 24, 96, 512, 1.0_dp, status, &
                toroidal=.true.)
            reason = 'no flux coordinates'
            if (status /= 0) return
            call move_alloc(tokamak, eq)
        end if
        reason = ''
    end subroutine chart_file_read
end module milca_chart_file
