program milca_mrxmhd
    ! Multi-region relaxed equilibrium from a SPECTRE input
    ! (docs/equilibrium-mrxmhd.md):
    !     milca_mrxmhd INPUT.toml [mpol ntor nelem degree nperiod]
    ! Fixed boundary, stellarator-symmetric surfaces, lconstraint 0 (mu and
    ! fluxes given) or 3 at zero current. The interfaces of the input start
    ! Newton. Writes the Newton history, mu, the poloidal fluxes and the force
    ! residual to standard output and the interfaces to INPUT.toml.mrx. With
    ! nperiod > 0 also a Poincare section at phi = 0 (8 lines per region over
    ! nperiod field periods) to INPUT.toml.poincare.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_import_desc_spectre, only: spectre_mrx_t, import_spectre_mrx
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_boundary, &
        sf_map_centroid_axis, SF_OK
    use milca_mrx_equilibrium, only: mrx_equilibrium_t, mrx_eq_init, mrx_eq_solve, &
        mrx_eq_circulations, mrx_eq_check, mrx_eq_poincare, mrx_eq_periodic_orbits, MRX_EQ_OK
    implicit none
    type(spectre_mrx_t) :: d
    type(sf_map_t) :: scratch
    type(mrx_equilibrium_t) :: eq
    character(len=:), allocatable :: message
    character(512) :: path, arg
    real(dp), allocatable :: x(:, :, :), psi_t(:), psi_p(:), zero(:), c_out(:), c_in(:)
    real(dp), allocatable :: raxis(:), zaxis(:), bnd(:, :, :)
    integer :: mpol, ntor, nelem, degree, i, status, iterations, u, k, nb, mb, nperiod, l, ip
    real(dp), allocatable :: pts(:, :), orb(:, :)
    integer :: norb
    real(dp) :: t0, t1, jerr
    if (command_argument_count() < 1) error stop 'usage: milca_mrxmhd INPUT.toml [mpol ntor nelem degree]'
    call get_command_argument(1, path)
    call import_spectre_mrx(trim(path), d, message)
    if (len(message) > 0) error stop message
    mpol = d%mpol; ntor = d%ntor; nelem = 8; degree = 3; nperiod = 0
    if (command_argument_count() >= 2) call int_arg(2, mpol)
    if (command_argument_count() >= 3) call int_arg(3, ntor)
    if (command_argument_count() >= 4) call int_arg(4, nelem)
    if (command_argument_count() >= 5) call int_arg(5, degree)
    if (command_argument_count() >= 6) call int_arg(6, nperiod)
    mpol = min(mpol, d%mpol); ntor = min(ntor, d%ntor)
    if (d%lconstraint /= 0 .and. d%lconstraint /= 3) error stop 'lconstraint other than 0 or 3'
    if (d%lconstraint == 3 .and. maxval(abs([d%ivolume, d%isurf])) > 1e-10_dp) &
        error stop 'lconstraint 3 with nonzero current: sign convention not verified'
    call sf_map_init(scratch, d%nfp, mpol, ntor, 4, degree, 0, 0, 0, status)
    if (status /= SF_OK) error stop 'resolution'
    allocate (x(scratch%nmode, 2, d%nvol))
    nb = ntor; mb = mpol
    allocate (bnd(4, -nb:nb, 0:mb))
    do i = 1, d%nvol
        bnd = 0
        bnd(1, :, :) = d%surf(1, -nb:nb, 0:mb, i)
        bnd(4, :, :) = d%surf(2, -nb:nb, 0:mb, i)
        call sf_map_set_boundary(scratch, bnd, nb, status)
        if (status /= SF_OK) error stop 'surface'
        x(:, :, i) = scratch%y(scratch%nbasis, :, 1:2)
        if (i == 1) then
            allocate (raxis(0:ntor), zaxis(0:ntor))
            call sf_map_centroid_axis(scratch, raxis, zaxis)
        end if
    end do
    ! SPECTRE's tflux and pflux are cumulative and normalised by phiedge
    psi_t = d%phiedge*(d%tflux(:d%nvol) - [0.0_dp, d%tflux(:d%nvol - 1)])
    psi_p = d%phiedge*(d%pflux(:d%nvol) - [0.0_dp, d%pflux(:d%nvol - 1)])
    zero = [(0.0_dp, i=1, d%nvol)]
    call cpu_time(t0)
    if (d%lconstraint == 3) then
        call mrx_eq_init(eq, d%nfp, mpol, ntor, nelem, degree, x, raxis, zaxis, d%mu(:d%nvol), &
                         d%pressure(:d%nvol), psi_t, psi_p, status, c_out=zero, c_in=zero)
    else
        call mrx_eq_init(eq, d%nfp, mpol, ntor, nelem, degree, x, raxis, zaxis, d%mu(:d%nvol), &
                         d%pressure(:d%nvol), psi_t, psi_p, status)
    end if
    if (status /= MRX_EQ_OK) error stop 'initial state'
    print '(a,i0,a,i0,a,i0,a,i0,a,i0)', 'regions ', d%nvol, '  mpol ', mpol, '  ntor ', ntor, &
        '  elements ', nelem, '  degree ', degree
    ! six columns spread over the interfaces and the constraint unknowns
    call mrx_eq_check(eq, max(1, (eq%nreg*eq%nmode)/6), 1e-6_dp, jerr, status)
    print '(a,es10.3)', 'Jacobian against central differences, max rel. ', jerr
    call mrx_eq_solve(eq, 1e-10_dp, 20, iterations, status, verbose=.true.)
    call cpu_time(t1)
    print '(a,i0,a,i0,a,f8.1,a)', 'status ', status, '  iterations ', iterations, '  cpu ', t1 - t0, ' s'
    print '(a,3f9.2)', 'wall s: assembly, factorisation, Jacobian columns ', eq%t_assemble, &
        eq%t_factor, eq%t_jacobian
    print '(a,*(es14.6))', 'mu     ', eq%mu
    print '(a,*(es14.6))', 'psi_t  ', eq%psi_t
    print '(a,*(es14.6))', 'psi_p  ', eq%psi_p
    allocate (c_out(d%nvol), c_in(d%nvol))
    call mrx_eq_circulations(eq, c_out, c_in, status)
    print '(a,*(es14.6))', 'circulation inside  ', c_out
    print '(a,*(es14.6))', 'circulation outside ', c_in
    print '(a,es10.3)', 'pointwise max |[[p + B^2/2]]|/<B^2/2> ', eq%force
    do i = 1, d%nvol - 1
        print '(a,i2,a,es10.3,a,f7.4,a,f7.4)', 'interface ', i, '  pointwise max ', eq%force_at(1, i), &
            '  at theta/pi ', eq%force_at(2, i)/acos(-1.0_dp), '  phi nfp/pi ', eq%force_at(3, i)*d%nfp/acos(-1.0_dp)
    end do
    open (newunit=u, file=trim(path)//'.mrx', status='replace', action='write')
    write (u, '(a)') '# interface m n rbc zbs (cos/sin(m theta - n nfp phi))'
    do i = 1, d%nvol
        do k = 1, eq%nmode
            write (u, '(3i5,2es24.16)') i, eq%map(1)%m(k), eq%map(1)%n(k), eq%x(k, :, i)
        end do
    end do
    close (u)
    if (status /= MRX_EQ_OK) error stop 'not converged'
    if (nperiod > 0) then
        allocate (pts(4, nperiod))
        open (newunit=u, file=trim(path)//'.poincare', status='replace', action='write')
        write (u, '(a)') '# region line R Z rho theta at phi = 0, one point per field period'
        do i = 1, d%nvol
            do l = 1, 8
                call mrx_eq_poincare(eq, i, (l - 0.5_dp)/8, 0.0_dp, nperiod, 4*ntor + 16, pts, status)
                if (status /= MRX_EQ_OK) cycle
                do ip = 1, nperiod
                    write (u, '(2i4,4es18.9)') i, l, pts(:, ip)
                end do
            end do
        end do
        close (u)
        ! periodic orbits of one turn on the symmetry lines theta = 0 and pi
        allocate (orb(5, 40))
        do i = 1, d%nvol
            do l = 0, 1
                call mrx_eq_periodic_orbits(eq, i, l*acos(-1.0_dp), 200, 4*ntor + 16, orb, norb, status)
                do ip = 1, norb
                    print '(a,i2,a,f8.5,a,f9.6,a,f9.6,a,f10.6,a,es11.3)', 'periodic orbit region ', i, &
                        '  theta/pi ', orb(2, ip)/acos(-1.0_dp), '  rho ', orb(1, ip), '  R ', orb(3, ip), &
                        '  Z ', orb(4, ip), '  residue ', orb(5, ip)
                end do
            end do
        end do
    end if
contains
    subroutine int_arg(i, v)
        integer, intent(in) :: i
        integer, intent(out) :: v
        call get_command_argument(i, arg)
        read (arg, *) v
    end subroutine
end program milca_mrxmhd
