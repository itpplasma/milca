!> Input files of JOREK (stellarator models 180 and 183) and mhd_stability.
!!   milca_jorek to-milca IN1 WOUT INPUT
!!   milca_jorek from-milca INPUT DIRECTORY     namelists, GVEC input and run.sh
program milca_jorek
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use milca_stability_driver, density_of_cells => pack
    use milca_ideal_flux_vmec, only: vmec_flux_t
    use milca_assignments
    implicit none
    ! Model 183 divides the inertia rho grad(Phi) by B^2 and not the viscous force
    ! visco grad(Lap Phi), so that visco is the kinematic viscosity over B^2.
    ! Atomic mass unit of JOREK [kg].
    real(dp), parameter :: mu0 = 4e-7_dp*acos(-1.0_dp), unit_mass = 1.660539040e-27_dp
    integer, parameter :: surfaces_grid = 41, angles_grid = 48
    ! Without treat_axis the solve of the vacuum field leaves derivatives on the axis
    ! undetermined and MUMPS stops. All steps of a run need the same treatment.
    character(*), parameter :: solver(*) = [character(32) :: ' use_mumps = .t.', &
        ' use_mumps_eq = .t.', ' use_mumps_prj = .t.', ' use_strumpack = .f.', &
        ' use_strumpack_eq = .f.', ' use_strumpack_prj = .f.', ' iter_precon = 22', &
        ' gmres_4 = 1.d0', ' gmres_tol = 1.d-8', ' regrid = .f.', ' refinement = .f.', &
        ' nout = 1', ' freeboundary = .f.', ' treat_axis = .t.', &
        ' fix_axis_nodes = .f.']
    character(1024) :: args(4) = ''
    integer :: k
    do k = 1, min(4, command_argument_count())
        call get_command_argument(k, args(k))
    end do
    if (args(1) == 'to-milca' .and. command_argument_count() == 4) then
        call to_milca(trim(args(2)), trim(args(3)), trim(args(4)))
    else if (args(1) == 'from-milca' .and. command_argument_count() == 3) then
        call from_milca(trim(args(2)), trim(args(3))//'/')
    else
        call fail('usage: milca_jorek to-milca IN1 WOUT INPUT, or from-milca INPUT DIRECTORY')
    end if
contains
    subroutine to_milca(input, wout, output)
        character(*), intent(in) :: input, wout, output
        type(assignments_t) :: c
        type(vmec_flux_t) :: eq
        real(dp) :: rho, tau
        integer :: status, unit
        call assignments_read(input, c, status)
        if (status /= 0) call fail('cannot read '//input)
        if (c%holds('eta_T_dependent', .true.) .or. c%holds('visco_T_dependent', .true.)) &
            call note('resistivity and viscosity on the axis are used everywhere')
        if (c%holds('freeboundary', .false.)) call note('the edge is fixed')
        if (max(c%number('D_par', 0.0_dp), c%number('D_perp(1)', c%number('D_perp', 0.0_dp)), &
            c%number('ZK_perp(1)', c%number('ZK_perp', 0.0_dp)), c%number('ZK_par', 0.0_dp)) &
            > 0) call note('heat and particle diffusion are left out')
        rho = c%number('central_density', 1.0_dp)*1e20_dp* &
            c%number('central_mass', 2.01410177811_dp)*unit_mass*c%number('rho_0', 1.0_dp)
        ! Time unit of JOREK, sqrt(mu0 rho) for 1 T and 1 m.
        tau = sqrt(mu0*rho)
        r0 = 0   ! that of the magnetic axis
        call load(wout, eq)
        open(newunit=unit, file=output, status='replace', action='write', iostat=status)
        if (status /= 0) call fail('cannot write '//output)
        write(unit, '(a)') '&stability', "  equilibrium = '"//wout//"'"
        write(unit, '(a,es13.6)') '  mass_density = ', rho
        write(unit, '(a)') "  problem = 'resistive'"
        write(unit, '(a,es13.6)') '  resistivity = ', c%number('eta', 1e-5_dp)*mu0/tau, &
            '  viscosity = ', c%number('visco', 1e-5_dp)/tau* &
            (c%number('F0', eq%b0*r0)/r0)**2, &
            '  gam = ', 5.0_dp/3
        write(unit, '(a,es10.3,a,es13.6,a)') '  growth = ', 0.01_dp/tau, &
            '   ! a guess, 1/s, divided by ', 1/tau, ' the rate of JOREK'
        write(unit, '(a)') '  nmodes = 4, n0 = 1   ! n0: family of the harmonics compiled in', '/'
        close(unit)
    end subroutine to_milca

    subroutine from_milca(input, directory)
        character(*), intent(in) :: input, directory
        type(vmec_flux_t) :: eq
        real(dp) :: tau
        integer :: unit, nfp, step, top, h, ntor, mpol
        call read_program_input(input)
        if (problem /= 'resistive') call fail("needs problem = 'resistive'")
        if (free) call fail('needs a fixed edge')
        if (abs(gam - 5.0_dp/3) > 1e-6_dp) call fail('JOREK has gam = 5/3')
        if (.not. any(rows /= 0)) call fail('rows are missing in '//input)
        if (any(abs(density(1:)) > 0) .or. any(abs(conductivity(1:)) > 0)) &
            call fail('needs uniform density and conductivity')
        if (.not. mass_density > 0 .or. .not. growth > 0) &
            call fail('mass_density or growth is missing in '//input)
        call load(trim(equilibrium_file), eq)
        nfp = eq%state%nfp; tau = sqrt(mu0*mass_density)
        ntor = nint(maxval(abs(eq%state%xn))/nfp); mpol = nint(maxval(eq%state%xm))
        ! Harmonics 0, step, 2 step, ..., top of the full torus.
        step = nfp; top = 0
        do h = 1, size(rows, 2)
            if (all(rows(:, h) == 0)) exit
            step = divisor(step, abs(rows(1, h))); top = max(top, abs(rows(1, h)))
        end do
        call start(unit, directory//'in_init', eq)
        write(unit, '(a)') ' restart = .f.', ' tstep = 1.', ' nstep = 1', &
            ' gvec_grid_import = .true.', ' keep_current_prof = .f.', &
            ' bc_natural_open = .t.', ' gmres_m = 20', ' gmres_max_iter = 200'
        write(unit, '(a,i0)') ' m_pol_bc = ', 2*mpol
        call finish(unit)
        call start(unit, directory//'in_relax', eq)
        write(unit, '(a)') ' restart = .t.', ' tstep_n = 1. 10. 100.', ' nstep_n = 20 20 5', &
            ' init_current_prof = .t.', ' time_evol_scheme = "implicit Euler"'
        call evolution(unit, eq)
        call finish(unit)
        call start(unit, directory//'in_full', eq)
        write(unit, '(a)') ' restart = .t.', ' init_current_prof = .f.', ' nstep = 200'
        write(unit, '(a,es12.5,a)') ' tstep = ', 0.1_dp/(growth*tau), &
            '   ! a tenth of the expected growth time'
        call evolution(unit, eq)
        call finish(unit)
        open(newunit=unit, file=directory//'parameter.ini', status='replace', action='write')
        write(unit, '(a)') '  whichInitEquilibrium = 1', '  ProjectName = case', &
            '  vmecwoutFile = '//trim(equilibrium_file), '  VMECwoutfile_format = 0', &
            '  init_fromBConly = F', '  reinit_BC = -1', '  init_LA = F'
        write(unit, '(a,i0)') '  sgrid_nElems = ', surfaces_grid
        write(unit, '(a)') '  sgrid_grid_type = 4', '  degGP = 7', '  fac_nyq = 4', &
            '  X1X2_deg = 5', '  LA_deg = 4', '  LA_continuity = 3', '  MaxIter = 100000', &
            '  outputIter = 10000', '  logIter = 1000', '  start_dt = 0.5', &
            '  minimize_tol = 1.0e-12', '  PrecondType = 1', '  MinimizerType = 10'
        close(unit)
        open(newunit=unit, file=directory//'run.sh', status='replace', action='write')
        write(unit, '(a)') '#!/bin/bash', &
            '# JOREK=source directory with Makefile.inc GVEC=directory of gvec and', &
            '# convert_gvec_to_jorek (built with COMPILE_GVEC_TO_JOREK) ./run.sh', &
            'set -euo pipefail; : "${JOREK:?}" "${GVEC:?}"', &
            'build() {  # directory, model, settings', &
            '    [ -x "$1/jorek_model$2" ] && return', &
            '    cp -r "$JOREK" "$1"; (cd "$1"; ./util/config.sh model="$2" with_TiTe=.false. \', &
            '        with_vpar=.false. use_domm=.false. l_pol_domm=0 "${@:3}"', &
            '        make -j "${JOBS:-8}" "jorek_model$2" > make.log 2>&1)', '}'
        write(unit, '(4(a,i0),a)') 'period="n_tor=5 n_period=', nfp, ' n_plane=', &
            max(8, 4*ntor), ' n_coord_period=', nfp, ' n_coord_tor=', 2*ntor + 1, '"'
        write(unit, '(5(a,i0),a)') 'torus="n_tor=', 2*(top/step) + 1, ' n_period=', step, &
            ' n_plane=', max(8, 4*ntor, 8*(top/step)), ' n_coord_period=', nfp, ' n_coord_tor=', &
            2*ntor + 1, '"'
        write(unit, '(a)') 'build init 180 $period', 'build relax 183 $period', &
            'build full 183 $torus', '"$GVEC/gvec" parameter.ini > gvec.log'
        write(unit, '(2(a,i0),a)') '"$GVEC/convert_gvec_to_jorek" -r ', surfaces_grid, ' -p ', &
            angles_grid, ' "$(ls case_State_*.dat | tail -1)" gvec2jorek.dat > convert.log'
        write(unit, '(a)') 'mpirun -n 3 init/jorek_model180 < in_init > init.log', &
            'mpirun -n 3 relax/jorek_model183 < in_relax > relax.log'
        write(unit, '(a,i0,a)') 'mpirun -n ', top/step + 1, &
            ' full/jorek_model183 < in_full > full.log'
        close(unit)
    end subroutine from_milca

    subroutine start(unit, path, eq)
        integer, intent(out) :: unit
        character(*), intent(in) :: path
        type(vmec_flux_t), intent(in) :: eq
        integer :: status
        open(newunit=unit, file=path, status='replace', action='write', iostat=status)
        if (status /= 0) call fail('cannot write '//path)
        write(unit, '(a)') '&in1', solver
        write(unit, '(a,es22.15)') ' F0 = ', eq%b0*r0, ' T_0 = ', &
            mu0*eq%state%presf(1)
        write(unit, '(a,es22.15)') ' central_mass = ', 2.01410177811_dp, &
            ' central_density = ', mass_density/(1e20_dp*2.01410177811_dp*unit_mass)
        write(unit, '(a)') ' rho_0 = 1.0', ' rho_1 = 1.0', ' rho_coef(1) = 0.0', &
            ' rho_coef(2) = 0.0', ' rho_coef(3) = 0.0', ' rho_coef(4) = 1.0', &
            ' rho_coef(5) = 5.0'
        write(unit, '(a,i0)') ' n_flux = ', surfaces_grid, ' n_tht = ', angles_grid
    end subroutine start

    subroutine evolution(unit, eq)
        integer, intent(in) :: unit
        type(vmec_flux_t), intent(in) :: eq
        real(dp) :: tau
        tau = sqrt(mu0*mass_density)
        write(unit, '(a)') ' keep_current_prof = .t.', ' bc_natural_open = .f.', &
            ' eta_T_dependent = .f.', ' visco_T_dependent = .f.', &
            ' zkpar_T_dependent = .f.', ' eta_num = 0.', ' visco_num = 1.d-15', &
            ' D_par = 0.', ' D_perp = 0.', ' ZK_par = 0.', ' ZK_perp = 0.', &
            ' heatsource = 0.', ' particlesource = 0.', ' gmres_m = 1000', &
            ' gmres_max_iter = 400'
        write(unit, '(a,es14.7)') ' eta = ', resistivity*tau/mu0, &
            ' visco = ', viscosity*tau/eq%b0**2
    end subroutine evolution

    subroutine finish(unit)
        integer, intent(in) :: unit
        write(unit, '(a)') '/'
        close(unit)
    end subroutine finish

    recursive integer function divisor(a, b) result(d)
        integer, intent(in) :: a, b
        d = a
        if (b > 0) d = divisor(b, mod(a, b))
    end function divisor

    subroutine note(text)
        character(*), intent(in) :: text
        write(error_unit, '(a)') 'note: '//text
    end subroutine note
end program milca_jorek
