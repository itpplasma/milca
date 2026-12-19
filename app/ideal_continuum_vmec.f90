!> Alfven and slow continua of the full ideal-MHD operator (milca_ideal_flux,
!! flux_continuum) on surfaces of a VMEC equilibrium, for uniform mass density.
!! Usage: ideal_continuum_vmec INPUT, with INPUT
!!   wout path
!!   r0 [m] (declared major radius) mass density [kg/m^3] adiabatic index
!!   n, m_min, m_max, k_min, k_max: the harmonics m_min..m_max of every
!!     n + k nfp (phase e^{i(m theta + n zeta)})
!!   ntheta nzeta (quadrature over one field period)
!!   angle: 0 VMEC, 1 PEST, or 2 mmax kmax for Boozer angles (milca_flux_sfl)
!!   number of surfaces, then their s (normalized toroidal flux)
!! Prints per surface and branch: s, the frequency omega/(2 pi) [kHz]
!! (negative for omega^2 < 0) and the binormal share of its kinetic energy
!! (1: shear Alfven, 0: slow).
program ideal_continuum_vmec
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_ideal_flux, only: flux_continuum
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_flux_sfl, only: sfl_flux_t, sfl_flux_init, SFL_BOOZER
    use milca_flux_chart, only: flux_equilibrium_t
    implicit none
    real(dp), parameter :: pi = 4*atan(1.0_dp), mu0 = 4e-7_dp*pi
    character(1024) :: path, wout, reason
    character(256) :: line
    type(vmec_flux_t), target :: eq
    type(sfl_flux_t), target :: boozer
    class(flux_equilibrium_t), pointer :: chart
    real(dp) :: r0, rho_mass, gam, scale, s
    real(dp), allocatable :: lambda(:), share(:)
    integer, allocatable :: m(:), n(:)
    integer :: unit, n0, m_min, m_max, k_side(2), ntheta, nzeta, angle, mmax, kmax, &
        ns, i, j, k, ok
    if (command_argument_count() /= 1) error stop 'usage: ideal_continuum_vmec INPUT'
    call get_command_argument(1, path)
    open (newunit=unit, file=trim(path), status='old', action='read')
    read (unit, '(a)') wout
    read (unit, *) r0, rho_mass, gam
    read (unit, *) n0, m_min, m_max, k_side
    read (unit, *) ntheta, nzeta
    read (unit, '(a)') line
    read (line, *) angle
    mmax = 24; kmax = 8
    if (angle == 2) read (line, *) angle, mmax, kmax
    call vmec_flux_read(trim(adjustl(wout)), r0, eq, ok, reason)
    if (ok /= 0) then
        print '(a)', trim(reason)
        error stop 'wout file'
    end if
    eq%straight = angle == 1
    chart => eq
    if (angle == 2) then
        call sfl_flux_init(boozer, eq, SFL_BOOZER, eq%state%nfp, 65, mmax, kmax, &
            4*mmax + 8, 4*kmax + 8, ok)
        if (ok /= 0) error stop 'Boozer chart'
        chart => boozer
    end if
    m = [((j, j=m_min, m_max), k=k_side(1), k_side(2))]
    n = [((n0 + k*eq%state%nfp, j=m_min, m_max), k=k_side(1), k_side(2))]
    allocate (lambda(2*size(m)), share(2*size(m)))
    ! lambda = omega^2 rho mu0/B0^2 with B in units of B0 (vmec_flux_read).
    scale = eq%b0**2/(mu0*rho_mass)
    read (unit, *) ns
    do i = 1, ns
        read (unit, *) s
        call flux_continuum(chart, sqrt(s), m, n, eq%state%nfp, ntheta, nzeta, gam, &
            1.0_dp, lambda, ok, share)
        if (ok /= 0) error stop 'continuum'
        do j = 1, size(lambda)
            print '(f10.6, es16.8, f8.4)', s, &
                sign(sqrt(abs(lambda(j))*scale), lambda(j))/(2*pi*1e3_dp), share(j)
        end do
    end do
    close (unit)
end program ideal_continuum_vmec
