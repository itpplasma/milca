program milca_mrxmhd
    ! Multi-region relaxed equilibrium from a SPECTRE input
    ! (docs/equilibrium-mrxmhd.md):
    !     milca_mrxmhd INPUT.toml [mpol ntor nelem degree nperiod [COILS CURRENTS]]
    !                  [points=FILE] [steps=N] [mint=K] [stability] [noband] [check] [swept] [x2] [island=T]
    ! Stellarator-symmetric surfaces, lconstraint 0 (mu and fluxes given) or
    ! 3 at zero current. Free boundary (lfreebound 1) adds the vacuum region
    ! up to the computational boundary with SPECTRE's vns, curtor and curpol. The interfaces of the input start
    ! Newton. If it fails with a fixed boundary, flux surfaces of the field without current do. Writes the Newton history, mu, the poloidal fluxes and the force
    ! residual to standard output and the interfaces to INPUT.toml.mrx. With
    ! nperiod > 0 also a Poincare section at phi = 0 (8 lines per region over
    ! nperiod field periods) to INPUT.toml.poincare. With a coil table and
    ! currents (milca_coils_3d formats) a free-boundary solve takes the normal
    ! field and the poloidal current on the computational boundary from the
    ! coils. Stellarator symmetry, which the input's vns assumes, is dropped
    ! when the field of the coils does not have it.
    ! points=FILE (columns phi R Z) writes B_R B_phi B_Z there to FILE.B.
    ! steps=N: RK4 steps per field period of the field-line map (default
    ! 128), the same at every resolution so that residues compare.
    ! mint=K: interface displacement modes m <= K < mpol (default mpol).
    ! stability: lowest eigenvalues of the second variation of the energy over the whole torus.
    ! noband: without the two coarser solves that estimate the error. The program starts itself for them, with level=K.
    ! check: three columns of the Jacobian against central differences, at the cost of about one Newton step each.
    ! swept: unknowns of the interfaces are their swept area instead of the displacement along the normal, with mint < mpol.
    ! island=T: O line and edges of every island that closes after one turn, on Z = 0 at phi = 0, from traces of T turns.
    ! x2 (after COILS CURRENTS) replaces the vacuum region by the boundary-
    ! integral exterior of the plasma boundary, which then moves; curtor must
    ! be zero.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_import_desc_spectre, only: spectre_mrx_t, import_spectre_mrx
    use milca_mrx_beltrami, only: mrx_field_grid, mrx_point_field_at
    use milca_mrx_coils, only: mrx_coil_boundary, mrx_coils_symmetric
    use milca_coils_3d, only: coil_set_t, coil_set_read, coil_read_currents
    use milca_mrx_exterior, only: mrx_coil_field_t
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_boundary, &
        sf_map_centroid_axis, SF_OK
    use milca_mrx_equilibrium, only: mrx_equilibrium_t, mrx_eq_init, mrx_eq_solve, &
        mrx_eq_circulations, mrx_eq_check, mrx_eq_poincare, mrx_eq_periodic_orbits, &
        mrx_eq_fixed_points, mrx_eq_traced_start, mrx_eq_full_torus, mrx_eq_second_variation, MRX_EQ_OK
    use milca_mrx_island, only: mrx_island_t, mrx_eq_islands
    use milca_refinement_band, only: settled_ratio, refinement_band, largest_ratio, print_band, coarser_run, coarse_name
    implicit none
    type(spectre_mrx_t) :: d
    type(sf_map_t) :: scratch
    type(mrx_equilibrium_t) :: eq
    character(len=:), allocatable :: message
    character(512) :: path, arg
    real(dp), allocatable :: x(:, :, :), psi_t(:), psi_p(:), zero(:), c_out(:), c_in(:)
    real(dp), allocatable :: raxis(:), zaxis(:), bnd(:, :, :), bn(:), bnc(:), xa(:, :, :), currents(:)
    type(coil_set_t) :: coils
    logical :: use_coils, use_x2, solved, variation, check, symmetric, swept
    type(mrx_coil_field_t) :: coil_field
    character(len=:), allocatable :: points_file
    integer, parameter :: nt = 64, np = 33  ! angles at which the interfaces are compared
    real(dp) :: c_phi
    integer :: mpol, ntor, nelem, degree, i, status, iterations, u, k, nb, mb, nperiod, l, ip, nreg, moving
    real(dp), allocatable :: pts(:, :), orb(:, :), fx(:, :, :), fb(:, :, :), fj(:, :)
    integer :: norb, il, nstep, mint, level = 0, island_turns = 0
    type(mrx_island_t), allocatable :: islands(:)
    real(dp), allocatable :: crossings(:, :)
    logical :: band = .true.
    real(dp) :: lowest = huge(1.0_dp)
    real(dp) :: t0, t1, jerr, jmin, jmax
    integer(8) :: w0, w1, wrate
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
    use_coils = .false.; use_x2 = .false.
    points_file = ''
    nstep = 128
    mint = -1
    variation = .false.; check = .false.; swept = .false.
    do i = 7, command_argument_count()
        call get_command_argument(i, arg)
        if (trim(arg) == 'x2') then
            use_x2 = .true.
        else if (index(arg, 'points=') == 1) then
            points_file = trim(arg(8:))
        else if (index(arg, 'steps=') == 1) then
            read (arg(7:), *) nstep
        else if (index(arg, 'mint=') == 1) then
            read (arg(6:), *) mint
        else if (index(arg, 'island=') == 1) then
            read (arg(8:), *) island_turns
        else if (arg == 'stability') then
            variation = .true.
        else if (arg == 'check') then
            check = .true.
        else if (arg == 'swept') then
            swept = .true.
        else if (arg == 'noband') then
            band = .false.
        else if (index(arg, 'level=') == 1) then
            read (arg(7:), *) level
        else if (i == 7 .and. command_argument_count() >= 8) then
            use_coils = .true.
        end if
    end do
    if (level > 0) band = .false.
    if (band) call solve_coarser()
    if (level > 0) path = coarse_name(trim(path), level, '')
    if (d%lconstraint /= 0 .and. d%lconstraint /= 3) error stop 'lconstraint other than 0 or 3'
    if (d%lconstraint == 3 .and. maxval(abs([d%ivolume, d%isurf])) > 1e-10_dp) &
        error stop 'lconstraint 3 with nonzero current: sign convention not verified'
    call sf_map_init(scratch, d%nfp, mpol, ntor, 4, degree, 0, 0, 0, status)
    if (status /= SF_OK) error stop 'resolution'
    if (use_x2 .and. .not. (d%freebound .and. use_coils)) error stop 'x2 needs lfreebound 1 and coils'
    if (use_x2 .and. abs(d%curtor) > 0) error stop 'x2 with nonzero curtor: sign convention not verified'
    nreg = d%nvol + merge(1, 0, d%freebound .and. .not. use_x2)
    moving = nreg - merge(0, 1, use_x2)
    allocate (x(scratch%nmode, 2, nreg))
    ! The state may need more harmonics than the surfaces of the input have.
    nb = min(ntor, d%ntor); mb = min(mpol, d%mpol)
    allocate (bnd(4, -nb:nb, 0:mb))
    do i = 1, nreg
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
    psi_t = d%phiedge*(d%tflux(:nreg) - [0.0_dp, d%tflux(:nreg - 1)])
    if (size(d%pflux) < nreg) d%pflux = [d%pflux, (0.0_dp, i=size(d%pflux) + 1, nreg)]
    psi_p = d%phiedge*(d%pflux(:nreg) - [0.0_dp, d%pflux(:nreg - 1)])
    zero = [(0.0_dp, i=1, nreg)]
    call cpu_time(t0)
    call system_clock(w0, wrate)
    if (d%freebound) then
        if (d%lconstraint /= 3) error stop 'free boundary needs lconstraint 3'
        ! b^rho on the computational boundary: vns per map mode (m = 0 combines +-n)
        allocate (bn(scratch%nmode))
        do k = 1, scratch%nmode
            if (scratch%m(k) == 0) then
                bn(k) = 0
                if (scratch%n(k) > 0 .and. scratch%n(k) <= d%ntor) bn(k) = d%vns(scratch%n(k), 0) - d%vns(-scratch%n(k), 0)
            else
                bn(k) = 0
                if (scratch%m(k) <= d%mpol .and. abs(scratch%n(k)) <= d%ntor) &
                    bn(k) = d%vns(scratch%n(k), scratch%m(k))
            end if
        end do
        if (use_coils) then
            call get_command_argument(7, arg)
            call coil_set_read(coils, trim(arg), status)
            if (status /= 0) error stop 'coil table'
            allocate (currents(coils%ncoil))
            call get_command_argument(8, arg)
            call coil_read_currents(trim(arg), coils%ncoil, currents, status)
            if (status /= 0) error stop 'coil currents'
            symmetric = mrx_coils_symmetric(scratch, x(:, :, nreg), coils, currents)
            print '(a,l2)', 'coils with stellarator symmetry', symmetric
            allocate (xa(scratch%nmode, merge(2, 4, symmetric), nreg), bnc(scratch%nmode))
            xa = 0
            xa(:, 1:2, :) = x
            if (use_x2) then
                coil_field%coils = coils
                coil_field%currents = currents
                call mrx_eq_init(eq, d%nfp, mpol, ntor, nelem, degree, xa, raxis, zaxis, d%mu(:nreg), &
                                 d%pressure(:nreg), psi_t, psi_p, status, c_out=zero, c_in=zero, &
                                 rsaxis=0*raxis, zcaxis=0*zaxis, external=coil_field, &
                                 mint=merge(mint, mpol, mint >= 0), swept=swept)
            else
                call mrx_coil_boundary(scratch, xa(:, :, nreg), coils, currents, bn, bnc, c_phi)
                print '(a,es12.4,a,es12.4,a,es12.4)', 'coils: toroidal circulation ', c_phi, &
                    ' (input curpol ', d%curpol, ')  max |vnc|/max |vns| ', &
                    maxval(abs(bnc))/maxval(abs(bn))
                call mrx_eq_init(eq, d%nfp, mpol, ntor, nelem, degree, xa, raxis, zaxis, &
                                 [d%mu(:d%nvol), 0.0_dp], [d%pressure(:d%nvol), 0.0_dp], psi_t, psi_p, &
                                 status, c_out=zero, c_in=zero, bn=bn, c_phi=c_phi, rsaxis=0*raxis, &
                                 zcaxis=0*zaxis, bnc=bnc, mint=merge(mint, mpol, mint >= 0), swept=swept)
            end if
        else
            call mrx_eq_init(eq, d%nfp, mpol, ntor, nelem, degree, x, raxis, zaxis, [d%mu(:d%nvol), 0.0_dp], &
                             [d%pressure(:d%nvol), 0.0_dp], psi_t, psi_p, status, c_out=zero, c_in=zero, &
                             bn=bn, c_phi=d%curpol, mint=merge(mint, mpol, mint >= 0), swept=swept)
        end if
    else
        call fixed_boundary()
    end if
    if (status /= MRX_EQ_OK) error stop 'initial state'
    print '(a,i0,a,i0,a,i0,a,i0,a,i0)', 'regions ', nreg, '  mpol ', mpol, '  ntor ', ntor, &
        '  elements ', nelem, '  degree ', degree
    if (check) then
        ! three columns spread over the interfaces and the constraint unknowns
        call mrx_eq_check(eq, max(1, (eq%nreg*eq%nmode)/3), 1e-6_dp, jerr, status)
        print '(a,es10.3)', 'Jacobian against central differences, max rel. ', jerr
    end if
    call mrx_eq_solve(eq, 1e-10_dp, 20, iterations, status, verbose=.true.)
    if (.not. d%freebound .and. nreg > 1) then
        if (status /= MRX_EQ_OK .or. folded()) call restart_from_surfaces()
    end if
    call cpu_time(t1)
    call system_clock(w1)
    solved = status == MRX_EQ_OK
    print '(a,i0,a,i0,a,f8.1,a,f8.2,a)', 'status ', status, '  iterations ', iterations, '  cpu ', t1 - t0, &
        ' s  wall (setup and solve) ', real(w1 - w0, dp)/wrate, ' s'
    print '(a,4f9.2)', 'wall s: assembly, factorisation, Jacobian columns, exterior ', eq%t_assemble, &
        eq%t_factor, eq%t_jacobian, eq%t_exterior
    print '(a,*(l2))', 'Cholesky factor per region ', [(eq%reg(i)%cholesky, i=1, nreg)]
    if (eq%blend) print '(a)', 'axis region: rho^m map folds, edge-linear profile used'
    do i = 1, nreg
        jmin = huge(1.0_dp); jmax = -huge(1.0_dp)
        allocate (fx(eq%map(i)%ntheta, eq%map(i)%nphi, 3), fb(eq%map(i)%ntheta, eq%map(i)%nphi, 3), &
                  fj(eq%map(i)%ntheta, eq%map(i)%nphi))
        do k = 1, eq%map(i)%nrad
            call mrx_field_grid(eq%reg(i), eq%map(i), k, fx, fb, fj)
            jmin = min(jmin, minval(fj)); jmax = max(jmax, maxval(fj))
        end do
        deallocate (fx, fb, fj)
        print '(a,i2,a,2es11.3,a)', 'region ', i, '  Jacobian min, max ', jmin, jmax, &
            merge('  (folded)', '          ', jmin*jmax <= 0)
        if (jmin*jmax <= 0) solved = .false.
    end do
    print '(a,*(es14.6))', 'mu     ', eq%mu
    print '(a,*(es14.6))', 'psi_t  ', eq%psi_t
    print '(a,*(es14.6))', 'psi_p  ', eq%psi_p
    allocate (c_out(nreg), c_in(nreg))
    call mrx_eq_circulations(eq, c_out, c_in, status)
    print '(a,*(es14.6))', 'circulation inside  ', c_out
    print '(a,*(es14.6))', 'circulation outside ', c_in
    print '(a,es10.3)', 'pointwise max |[[p + B^2/2]]|/<B^2/2> ', eq%force
    do i = 1, size(eq%force_at, 2)
        print '(a,i2,a,es10.3,a,f7.4,a,f7.4)', 'interface ', i, '  pointwise max ', eq%force_at(1, i), &
            '  at theta/pi ', eq%force_at(2, i)/acos(-1.0_dp), '  phi nfp/pi ', eq%force_at(3, i)*d%nfp/acos(-1.0_dp)
    end do
    open (newunit=u, file=trim(path)//'.mrx', status='replace', action='write')
    write (u, '(a)') '# interface m n rbc zbs [rbs zbc] (cos/sin(m theta - n nfp phi))'
    do i = 1, nreg
        do k = 1, eq%nmode
            write (u, '(3i5,*(es24.16))') i, eq%map(1)%m(k), eq%map(1)%n(k), eq%x(k, :, i)
        end do
    end do
    close (u)
    ! B on every third radial quadrature point of every region, for comparisons
    open (newunit=u, file=trim(path)//'.field', status='replace', action='write')
    write (u, '(a)') '# region R phi Z B_R B_phi B_Z'
    do i = 1, nreg
        allocate (fx(eq%map(i)%ntheta, eq%map(i)%nphi, 3), fb(eq%map(i)%ntheta, eq%map(i)%nphi, 3), &
                  fj(eq%map(i)%ntheta, eq%map(i)%nphi))
        do k = 2, eq%map(i)%nrad, 3
            call mrx_field_grid(eq%reg(i), eq%map(i), k, fx, fb, fj)
            do ip = 1, eq%map(i)%nphi
                do l = 1, eq%map(i)%ntheta
                    write (u, '(i3,6es18.9)') i, fx(l, ip, :), fb(l, ip, :)
                end do
            end do
        end do
        deallocate (fx, fb, fj)
    end do
    close (u)
    if (len(points_file) > 0) call field_at_points(points_file)
    if (.not. solved) error stop 'not converged or folded'
    if (variation) call stability()
    if (island_turns > 0 .and. level == 0) call print_islands()
    if (level > 0) call write_results()
    if (band) call report_band()
    if (nperiod > 0) then
        allocate (pts(4, nperiod))
        open (newunit=u, file=trim(path)//'.poincare', status='replace', action='write')
        write (u, '(a)') '# region line R Z rho theta at phi = 0, one point per field period'
        do i = 1, nreg
            do l = 1, 8
                call mrx_eq_poincare(eq, i, (l - 0.5_dp)/8, 0.0_dp, nperiod, nstep, pts, status)
                if (status /= MRX_EQ_OK) cycle
                do ip = 1, nperiod
                    write (u, '(2i4,4es18.9)') i, l, pts(:, ip)
                end do
            end do
        end do
        close (u)
        if (eq%asym) then
            ! no symmetry lines: Newton on the 1- and 2-turn maps from seeds
            allocate (orb(5, 40))
            do i = 1, nreg
                do l = 1, 2
                    call mrx_eq_fixed_points(eq, i, l, nstep, orb, norb, status)
                    do ip = 1, norb
                        print '(a,i2,a,i2,a,f8.5,a,f9.6,a,f9.6,a,f10.6,a,es11.3)', 'fixed point region ', i, &
                            '  turns ', l, '  theta/pi ', orb(2, ip)/acos(-1.0_dp), '  rho ', orb(1, ip), &
                            '  R ', orb(3, ip), '  Z ', orb(4, ip), '  residue ', orb(5, ip)
                    end do
                end do
            end do
            deallocate (orb)
        end if
        ! periodic orbits of one turn on the symmetry lines theta = 0 and pi
        allocate (orb(5, 40))
        do i = 1, nreg
            do l = 0, 1
                call mrx_eq_periodic_orbits(eq, i, l*acos(-1.0_dp), 200, nstep, orb, norb, status)
                do ip = 1, norb
                    print '(a,i2,a,f8.5,a,f9.6,a,f9.6,a,f10.6,a,es11.3)', 'periodic orbit region ', i, &
                        '  theta/pi ', orb(2, ip)/acos(-1.0_dp), '  rho ', orb(1, ip), '  R ', orb(3, ip), &
                        '  Z ', orb(4, ip), '  residue ', orb(5, ip)
                end do
                ! lines through and around each orbit, region code 10 + i
                open (newunit=u, file=trim(path)//'.poincare', status='old', position='append', action='write')
                do ip = 1, norb
                    do il = -3, 3
                        call mrx_eq_poincare(eq, i, orb(1, ip) + 0.005_dp*il, orb(2, ip), nperiod, &
                                             nstep, pts, status)
                        if (status /= MRX_EQ_OK) cycle
                        do k = 1, nperiod
                            write (u, '(2i4,4es18.9)') 10 + i, 10*ip + il, pts(:, k)
                        end do
                    end do
                end do
                close (u)
            end do
        end do
    end if
contains
    subroutine solve_coarser()
        real(dp) :: dropped, all
        character(len=:), allocatable :: rest
        character(len=64) :: numbers, mode
        integer :: m, n, k
        ! Harmonics of the outer boundary that no solve would have
        dropped = 0; all = 0
        do m = 0, d%mpol
            do n = -d%ntor, d%ntor
                if (m <= 1 .and. n == 0) cycle
                associate (a => sum(d%surf(:2, n, m, d%nvol + merge(1, 0, d%freebound))**2))
                    all = all + a
                    if (m > mpol .or. abs(n) > ntor) dropped = dropped + a
                end associate
            end do
        end do
        if (dropped > 0.01_dp*all) then
            print '(a,f5.1,a)', 'error band: none, the boundary has ', 100*sqrt(dropped/all), &
                ' % of its shape in harmonics above MPOL and NTOR'
            band = .false.
        else if (mpol < 4 .or. ntor == 1 .or. ntor == 2) then
            print '(a)', 'error band: none, it needs MPOL >= 4 and NTOR >= 3 (or 0)'
            band = .false.
        end if
        if (.not. band) return
        rest = ''
        do k = 7, command_argument_count()
            call get_command_argument(k, arg)
            if (any([character(7) :: 'points=', 'island=', 'steps=', 'mint='] == arg(:index(arg, '=')))) cycle
            rest = rest//' "'//trim(arg)//'"'
        end do
        do k = 1, 2
            write (numbers, '(5(1x,i0))') mpol - k, max(0, ntor - k), max(2, nint(nelem*(2/3.0_dp)**k)), degree, 0
            mode = ''
            if (mint >= 0) write (mode, '(a,i0)') ' mint=', max(1, mint - k)
            call coarser_run('"'//trim(path)//'"'//trim(numbers)//rest//' level='//achar(48 + k)//mode, trim(path), k)
        end do
    end subroutine solve_coarser

    subroutine write_results()
        integer :: unit, j
        open (newunit=unit, file=coarse_name(trim(path(:index(path, '.coarse', back=.true.) - 1)), level, '.txt'), &
            status='replace', action='write')
        write (unit, *) eq%nmode, size(eq%x, 2)
        write (unit, *) eq%mu, eq%psi_p, lowest
        write (unit, *) (eq%map(1)%m(j), eq%map(1)%n(j), j=1, eq%nmode)
        write (unit, *) eq%x
        close (unit)
    end subroutine write_results

    subroutine report_band()
        ! Bands of the interfaces (root mean square of their normal displacement), mu, the poloidal fluxes and
        ! the lowest energy. No number has one before the interfaces settle.
        real(dp) :: v(2*nreg + 1, 0:2), section(2, nt, np, moving, 0:2), slope(2, nt, np, moving, 0:2), change(2), ratio
        real(dp), allocatable :: y(:, :, :)
        integer, allocatable :: mn(:, :)
        integer :: k, unit, ios, modes, columns
        call surfaces(eq%map(1)%m(:eq%nmode), eq%map(1)%n(:eq%nmode), eq%x, section(:, :, :, :, 0), slope(:, :, :, :, 0))
        v(:, 0) = [eq%mu, eq%psi_p, lowest]
        do k = 1, 2
            open (newunit=unit, file=coarse_name(trim(path), k, '.txt'), status='old', action='read', iostat=ios)
            if (ios /= 0) return
            read (unit, *) modes, columns
            allocate (mn(2, modes), y(modes, columns, nreg))
            read (unit, *) v(:, k)
            read (unit, *) mn
            read (unit, *) y
            close (unit)
            call surfaces(mn(1, :), mn(2, :), y, section(:, :, :, :, k), slope(:, :, :, :, k))
            deallocate (mn, y)
        end do
        if (moving > 0) then
            do k = 1, 2
                associate (d => section(:, :, :, :, k - 1) - section(:, :, :, :, k), t => slope(:, :, :, :, 0))
                    change(k) = sqrt(sum((d(1, :, :, :)*t(2, :, :, :) - d(2, :, :, :)*t(1, :, :, :))**2/sum(t**2, 1))/ &
                        size(d(1, :, :, :)))
                end associate
            end do
            ratio = settled_ratio(change(2), change(1))
            if (ratio > largest_ratio) then
                print '(a,f6.2)', 'error band: none, the changes of the interfaces do not shrink, ratio', ratio
                return
            end if
            print '(a,es12.3)', 'error band of the interfaces, normal displacement (m):', &
                refinement_band(change(2), change(1), ratio)
        end if
        call print_group('mu', v(:nreg, :))
        call print_group('psi_p', v(nreg + 1:2*nreg, :))
        if (variation) call print_band('lowest energy', v(2*nreg + 1:, :), [1.0_dp])
    end subroutine report_band

    subroutine print_group(name, w)
        character(*), intent(in) :: name
        real(dp), intent(in) :: w(:, 0:)
        real(dp) :: scale(size(w, 1))
        scale = 1
        ! prescribed numbers do not change
        if (all(abs(w(:, 1:) - spread(w(:, 0), 2, 2)) <= 1e-12_dp*maxval(abs(w)))) return
        call print_band(name, w, scale)
    end subroutine print_group

    subroutine surfaces(m, n, y, points, slopes)
        integer, intent(in) :: m(:), n(:)
        real(dp), intent(in) :: y(:, :, :)
        real(dp), intent(out) :: points(:, :, :, :), slopes(:, :, :, :)
        real(dp) :: c(size(m)), s(size(m)), angle(size(m))
        integer :: it, ip, is
        do ip = 1, np
            do it = 1, nt
                angle = 2*acos(-1.0_dp)*(m*(it - 0.5_dp)/nt - n*real(ip - 1, dp)/np)
                c = cos(angle); s = sin(angle)
                do is = 1, moving
                    points(:, it, ip, is) = [sum(y(:, 1, is)*c), sum(y(:, 2, is)*s)]
                    slopes(:, it, ip, is) = [-sum(m*y(:, 1, is)*s), sum(m*y(:, 2, is)*c)]
                    if (size(y, 2) < 4) cycle
                    points(:, it, ip, is) = points(:, it, ip, is) + [sum(y(:, 3, is)*s), sum(y(:, 4, is)*c)]
                    slopes(:, it, ip, is) = slopes(:, it, ip, is) + [sum(m*y(:, 3, is)*c), -sum(m*y(:, 4, is)*s)]
                end do
            end do
        end do
    end subroutine surfaces

    subroutine stability()
        interface
            subroutine dsygv(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, info)
                import :: dp
                integer, intent(in) :: itype, n, lda, ldb, lwork
                character, intent(in) :: jobz, uplo
                real(dp), intent(inout) :: a(lda, *), b(ldb, *)
                real(dp), intent(out) :: w(*), work(*)
                integer, intent(out) :: info
            end subroutine dsygv
        end interface
        type(mrx_equilibrium_t) :: full
        real(dp), allocatable :: energy(:, :), area(:, :), values(:), work(:), share(:)
        real(dp) :: skew
        integer :: j, n, nk, at, mode, info
        if (use_coils .or. eq%vacuum) error stop 'stability needs a fixed boundary'
        if (maxval(eq%map(1)%m(eq%kmode)) >= mpol) error stop 'stability needs mint=K below mpol'
        call mrx_eq_full_torus(eq, full, info)
        if (info /= MRX_EQ_OK) error stop 'stability: whole torus'
        call mrx_eq_second_variation(full, 5/3.0_dp, energy, area, skew, info)
        if (info /= MRX_EQ_OK) error stop 'stability: second variation'
        n = size(energy, 1); nk = size(full%kmode)
        allocate (values(n), work(64*n))
        call dsygv(1, 'V', 'U', n, energy, n, area, n, values, work, size(work), info)
        if (info /= 0) error stop 'stability: eigenvalues'
        lowest = values(1)
        print '(a,i0,a,es9.2)', 'unstable displacements ', count(values < 0), ', asymmetry ', skew
        do j = 1, min(n, max(4, min(20, count(values < 0))))
            share = energy(:, j)**2
            at = modulo(maxloc(share, 1) - 1, 2*nk - 1) + 1
            mode = full%kmode(merge(at, at - nk + 1, at <= nk))
            print '(a,es12.4,a,2i4,a,i0)', 'energy per area and displacement^2 (T^2/m) ', values(j), &
                ', (m, n) ', full%map(1)%m(mode), full%map(1)%n(mode), ', interface ', &
                (maxloc(share, 1) - 1)/(2*nk - 1) + 1
        end do
    end subroutine

    subroutine print_islands()
        integer :: region, k
        allocate (crossings(4, d%nfp))
        do region = 1, nreg
            call mrx_eq_islands(eq, region, island_turns, islands)
            do k = 1, size(islands)
                associate (w => islands(k))
                    print '(a,i0,a,f0.1,a,f10.6,a,es11.4,a,i0)', 'island region ', region, '  theta/pi ', &
                        w%theta/acos(-1.0_dp), '  O line R ', w%r, ' m  residue ', w%residue, '  status ', w%status
                    if (w%status /= 0) cycle
                    print '(a,2f11.6,a,f10.6,a,es8.1,a)', '    edges R ', w%edge, ' m  width ', abs(w%edge(2) - w%edge(1)), &
                        ' m, error of the traces ', w%error, ' m'
                    call mrx_eq_poincare(eq, region, w%rho, w%theta, d%nfp, 2*nstep, crossings, status)
                    print '(a,*(2f11.6,:,","))', '    O line in the field periods, R Z ', crossings(:2, :)
                end associate
            end do
        end do
    end subroutine print_islands

    subroutine field_at_points(file)
        ! B at the points (phi R Z) of file: the region and (rho, theta) of each
        ! point by Newton on (R, Z)(rho, theta) at its phi, regions in turn
        character(*), intent(in) :: file
        real(dp) :: p(3), y(2), bc(3), u8(8), det, dr(2)
        integer :: uin, uout, ios, ir, it, found, npt, nmiss, iseed
        open (newunit=uin, file=file, status='old', action='read')
        open (newunit=uout, file=file//'.B', status='replace', action='write')
        write (uout, '(a)') '# phi R Z B_R B_phi B_Z (rad, m, m, T, T, T); milca_mrxmhd'
        npt = 0; nmiss = 0
        do
            read (uin, '(a)', iostat=ios) arg
            if (ios /= 0) exit
            if (arg(1:1) == '#' .or. len_trim(arg) == 0) cycle
            read (arg, *) p
            found = 0
            regions: do ir = 1, eq%nreg
                do iseed = 0, 15
                    y = [0.5_dp, atan2(p(3) - zaxis_at(p(1)), p(2) - raxis_at(p(1))) &
                         + 2*acos(-1.0_dp)*iseed/16]
                    do it = 1, 60
                        call mrx_point_field_at(eq%reg(ir), eq%map(ir), min(max(y(1), 0.0_dp), 1.0_dp), &
                                                y(2), p(1), bc, u8, status)
                        dr = [u8(1) - p(2), u8(5) - p(3)]
                        det = u8(2)*u8(7) - u8(3)*u8(6)
                        if (abs(det) <= 0) exit
                        y = y - [u8(7)*dr(1) - u8(3)*dr(2), -u8(6)*dr(1) + u8(2)*dr(2)]/det
                        if (norm2(dr) < 1e-12_dp) exit
                    end do
                    if (y(1) >= -1e-9_dp .and. y(1) <= 1 + 1e-9_dp .and. norm2(dr) < 1e-9_dp) then
                        found = ir
                        exit regions
                    end if
                end do
            end do regions
            npt = npt + 1
            if (found == 0) then
                nmiss = nmiss + 1
                write (uout, '(3es24.15,a)') p, '  nan nan nan'
            else
                write (uout, '(6es24.15)') p, bc
            end if
        end do
        close (uin); close (uout)
        print '(a,i0,a,i0,a)', 'field at ', npt, ' points (', nmiss, ' not located)'
    end subroutine

    subroutine fixed_boundary()
        if (d%lconstraint == 3) then
            call mrx_eq_init(eq, d%nfp, mpol, ntor, nelem, degree, x, raxis, zaxis, d%mu(:d%nvol), &
                             d%pressure(:d%nvol), psi_t, psi_p, status, c_out=zero, c_in=zero, &
                             mint=merge(mint, mpol, mint >= 0), swept=swept)
        else
            call mrx_eq_init(eq, d%nfp, mpol, ntor, nelem, degree, x, raxis, zaxis, d%mu(:d%nvol), &
                             d%pressure(:d%nvol), psi_t, psi_p, status, &
                             mint=merge(mint, mpol, mint >= 0), swept=swept)
        end if
    end subroutine

    subroutine restart_from_surfaces()
        ! The interfaces of the input can lie too far from the equilibrium for Newton.
        real(dp), allocatable :: traced(:, :, :), ra(:), za(:)
        type(mrx_equilibrium_t) :: first
        integer :: state, steps
        traced = x; ra = raxis; za = zaxis
        scratch%y(scratch%nbasis, :, 1:2) = x(:, :, nreg)
        call sf_map_centroid_axis(scratch, ra, za)
        call mrx_eq_traced_start(d%nfp, mpol, ntor, nelem, degree, x(:, :, nreg), ra, za, &
                                 d%tflux(:nreg - 1)/d%tflux(nreg), traced(:, :, :nreg - 1), state)
        if (state /= MRX_EQ_OK) return
        print '(a)', 'restart from flux surfaces of the field without current'
        first = eq; state = status; steps = iterations
        x = traced; raxis = ra; zaxis = za
        call fixed_boundary()
        if (status == MRX_EQ_OK) call mrx_eq_solve(eq, 1e-10_dp, 20, iterations, status, verbose=.true.)
        if (status == MRX_EQ_OK .or. state /= MRX_EQ_OK) return
        eq = first; status = state; iterations = steps
    end subroutine

    logical function folded()
        ! whether the Jacobian of a region changes sign
        real(dp), allocatable :: xg(:, :, :), bg(:, :, :), jg(:, :)
        real(dp) :: low, high
        integer :: ir, ik
        folded = .false.
        do ir = 1, nreg
            allocate (xg(eq%map(ir)%ntheta, eq%map(ir)%nphi, 3), bg(eq%map(ir)%ntheta, eq%map(ir)%nphi, 3), &
                      jg(eq%map(ir)%ntheta, eq%map(ir)%nphi))
            low = huge(low); high = -huge(high)
            do ik = 1, eq%map(ir)%nrad
                call mrx_field_grid(eq%reg(ir), eq%map(ir), ik, xg, bg, jg)
                low = min(low, minval(jg)); high = max(high, maxval(jg))
            end do
            folded = folded .or. low*high <= 0
            deallocate (xg, bg, jg)
        end do
    end function

    real(dp) function raxis_at(phi)
        real(dp), intent(in) :: phi
        integer :: n
        raxis_at = sum([(raxis(n)*cos(n*d%nfp*phi), n=0, ntor)])
    end function

    real(dp) function zaxis_at(phi)
        real(dp), intent(in) :: phi
        integer :: n
        zaxis_at = -sum([(zaxis(n)*sin(n*d%nfp*phi), n=0, ntor)])
    end function

    subroutine int_arg(i, v)
        integer, intent(in) :: i
        integer, intent(out) :: v
        call get_command_argument(i, arg)
        read (arg, *) v
    end subroutine
end program milca_mrxmhd
