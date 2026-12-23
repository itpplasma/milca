!> Input files of M3D-C1 (linear stellarator runs with a VMEC equilibrium) and mhd_stability.
!!   milca_m3dc1 to-milca C1INPUT INPUT
!!   milca_m3dc1 from-milca INPUT C1INPUT
program milca_m3dc1
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use milca_stability_driver, density_of_cells => pack
    use milca_ideal_flux_vmec, only: vmec_flux_t
    use milca_assignments
    implicit none
    ! Proton mass [kg], as in M3D-C1.
    real(dp), parameter :: mu0 = 4e-7_dp*acos(-1.0_dp), proton = 1.6726e-27_dp
    character(1024) :: args(3) = ''
    integer :: k
    do k = 1, min(3, command_argument_count())
        call get_command_argument(k, args(k))
    end do
    if (command_argument_count() /= 3) call usage()
    select case (args(1))
    case ('to-milca')
        call to_milca(trim(args(2)), trim(args(3)))
    case ('from-milca')
        call from_milca(trim(args(2)), trim(args(3)))
    case default
        call usage()
    end select
contains
    subroutine to_milca(input, output)
        character(*), intent(in) :: input, output
        type(assignments_t) :: c
        real(dp) :: field, length, rho, speed, eta_si, nu_si
        integer :: status, unit
        logical :: full
        call assignments_read(input, c, status)
        if (status /= 0) call fail('cannot read '//input)
        if (nint(c%number('iread_vmec', 0.0_dp)) /= 1) &
            call fail('needs a VMEC equilibrium, iread_vmec = 1')
        if (nint(c%number('numvar', 3.0_dp)) /= 3) call fail('needs full MHD, numvar = 3')
        if (nint(c%number('itwofluid', 0.0_dp)) /= 0) call fail('needs one fluid, itwofluid = 0')
        if (abs(c%number('eta0', 0.0_dp)) > 0) call fail('needs a uniform resistivity, eta0 = 0')
        if (nint(c%number('linear', 0.0_dp)) /= 1) call note('linear = 0: MILCA is linear')
        if (abs(c%number('amuc', 0.0_dp) - c%number('amu', 0.0_dp)) > 0) &
            call note('amuc differs from amu: MILCA has one viscosity, amu')
        if (abs(c%number('amupar', 0.0_dp)) > 0) call note('amupar is left out')
        if (max(c%number('kappat', 0.0_dp), c%number('denm', 0.0_dp)) > &
            0.01_dp*c%number('etar', 0.0_dp) .or. c%number('kappar', 0.0_dp) > 0 .or. &
            c%number('kappa0', 0.0_dp) > 0) call note('heat and particle diffusion are left out')
        field = c%number('b0_norm', 1e4_dp)/1e4_dp
        length = c%number('l0_norm', 100.0_dp)/100
        rho = c%number('n0_norm', 1e14_dp)*1e6_dp*c%number('ion_mass', 1.0_dp)*proton
        speed = field/sqrt(mu0*rho)
        eta_si = c%number('etar', 0.0_dp)*c%number('eta_fac', 1.0_dp)*mu0*speed*length
        nu_si = c%number('amu', 0.0_dp)/c%number('den0', 1.0_dp)*speed*length
        full = nint(c%number('ifull_torus', 0.0_dp)) == 1
        open(newunit=unit, file=output, status='replace', action='write', iostat=status)
        if (status /= 0) call fail('cannot write '//output)
        write(unit, '(a)') '&stability', &
            "  equilibrium = '"//c%word('vmec_filename')//"'"
        write(unit, '(a,es13.6)') '  mass_density = ', rho*c%number('den0', 1.0_dp)
        write(unit, '(a)') "  problem = 'resistive'"
        write(unit, '(a,es13.6)') '  resistivity = ', eta_si, '  viscosity = ', nu_si, &
            '  gam = ', c%number('gam', 5.0_dp/3)
        write(unit, '(a,es10.3,a,es13.6,a)') '  growth = ', 0.02_dp*speed/length, &
            '   ! a guess, 1/s, divided by ', speed/length, ' the rate of M3D-C1'
        ! Four planes per wave of the third-order elements.
        write(unit, '(a,i0,a,i0)') '  nmodes = 4, n0 = ', merge(1, 0, full), ', ksides = ', &
            max(1, nint(c%number('nplanes', 1.0_dp)/(4*merge(c%number('nperiods', 1.0_dp), &
            1.0_dp, full))))
        if (full) write(unit, '(a)') '  ! full torus: n0 = 0, 1, ... up to nfp/2 one by one'
        write(unit, '(a)') '/'
        close(unit)
    end subroutine to_milca

    subroutine from_milca(input, output)
        character(*), intent(in) :: input, output
        type(vmec_flux_t) :: eq
        real(dp) :: speed, rate
        integer :: status, unit, nfp, planes
        logical :: full
        call read_program_input(input)
        if (problem /= 'resistive') call fail("needs problem = 'resistive'")
        if (free) call fail('needs a fixed edge')
        if (.not. any(rows /= 0)) call fail('rows are missing in '//input)
        if (any(abs(density(1:)) > 0) .or. any(abs(conductivity(1:)) > 0)) &
            call fail('needs uniform density and conductivity')
        if (.not. mass_density > 0 .or. .not. growth > 0) &
            call fail('mass_density or growth is missing in '//input)
        if (.not. viscosity > 0) call note('without viscosity M3D-C1 is likely unstable')
        call load(trim(equilibrium_file), eq)
        nfp = eq%state%nfp
        ! Units 1 T, 1 m, protons at the given mass density.
        speed = 1/sqrt(mu0*mass_density)
        rate = growth/speed
        full = any(modulo(rows(1, :), nfp) /= 0)
        planes = max(8, 4*((maxval(abs(rows(1, :))) + nfp - 1)/nfp))
        if (full) planes = planes*nfp
        open(newunit=unit, file=output, status='replace', action='write', iostat=status)
        if (status /= 0) call fail('cannot write '//output)
        write(unit, '(a)') '&inputnl', "  vmec_filename = '"//trim(equilibrium_file)//"'"
        write(unit, '(a,i0)') '  iread_vmec = ', 1, '  igeometry = ', 1, '  nperiods = ', nfp, &
            '  ifull_torus = ', merge(1, 0, full), '  nplanes = ', planes
        write(unit, '(a)') '! Units'
        write(unit, '(a,es14.7)') '  b0_norm = ', 1e4_dp, '  l0_norm = ', 100.0_dp, &
            '  n0_norm = ', mass_density/proton*1e-6_dp, '  ion_mass = ', 1.0_dp, &
            '  den0 = ', 1.0_dp
        write(unit, '(a)') '! Transport'
        write(unit, '(a,es14.7)') '  etar = ', resistivity/(mu0*speed), '  eta0 = ', 0.0_dp, &
            '  amu = ', viscosity/speed, '  amuc = ', viscosity/speed, '  gam = ', gam, &
            '  denm = ', 1e-8_dp, '  kappat = ', 1e-8_dp
        write(unit, '(a)') '! Time: the error of the rate is of first order in dt, so repeat with dt/2'
        write(unit, '(a,es14.7)') '  dt = ', 0.01_dp/rate
        write(unit, '(a)') '  ntimemax = 1000', '  ntimepr = 50', '  integrator = 0', &
            '  thimp = 1.', '  imp_mod = 0', '  isplitstep = 1', '  imp_bf = 1', &
            '! Linear one-fluid MHD, wall on the edge', '  itor = 1', '  linear = 1', &
            '  eqsubtract = 1', '  numvar = 3', '  idens = 1', '  ipres = 0', &
            '  ipressplit = 1', '  itemp = 1', '  itwofluid = 0', &
            '  zeff = 1.', '  inoslip_pol = 1', '  inoslip_tor = 1', '  inonormalflow = 1', &
            '  inocurrent_pol = 0', '  inocurrent_tor = 0', '  iconst_bz = 1', &
            '  iconst_bn = 1', '  com_bc = 0', '  ifixedb = 1', '  nonrect = 1', &
            '! Equilibrium from VMEC and perturbation', '  itaylor = 40', '  bzero = -1.', &
            '  rzero = 1.', '  p0 = 0.01', '  pi0 = 0.005', '  ln = .5', '  eps = 1e-6', &
            ! Added to the pressure everywhere. Sound along the field slows a
            ! tearing mode of a cold plasma already at 1e-5.
            '  pedge = 1e-7', '  idenfunc = 2', '  den_edge = 1.', '  denoff = 1.', &
            '  p1 = -.5', '  p2 = 0', '  basicj_q0 = .6', '  ibasicj_solvep = 1', &
            '! No ohmic heating, surface terms, hyper-resistivity or rescaling', &
            '  iohmic_heating = 0', '  irad_heating = 0', '  isurface = 0', '  ihypeta = 0', &
            '  max_ke = 0.', &
            '! Numerics', '  eta_mod = 1', '  etaoff = 1.', '  deex = 1.', &
            '  iwrite_aux_vars = 1', '  iwrite_transport_coeffs = 1', &
            '  ivform = 1', '  jadv = 1', '  regular = 1e-8', &
            '  int_pts_main = 12', '  int_pts_aux = 12', '  int_pts_diag = 12', &
            '  ike_harmonics = 4', '  ibh_harmonics = 4', &
            '! Mesh of the unit circle, centred at xzero', "  mesh_filename = 'part.smb'", &
            "  mesh_model = 'circle.txt'", '  xzero = 1.4', '  zzero = 0.', '/'
        close(unit)
    end subroutine from_milca

    subroutine note(text)
        character(*), intent(in) :: text
        write(error_unit, '(a)') 'note: '//text
    end subroutine note

    subroutine usage()
        call fail('usage: milca_m3dc1 to-milca C1INPUT INPUT, or from-milca INPUT C1INPUT')
    end subroutine usage
end program milca_m3dc1
