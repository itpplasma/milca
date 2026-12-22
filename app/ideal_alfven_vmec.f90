!> Shear-Alfven eigenmodes of the full ideal-MHD operator (milca_ideal_flux,
!! compressible, with pressure and current) of a VMEC equilibrium: the
!! eigenvalues of A x = lambda M x nearest a target frequency, for uniform
!! mass density. lambda = omega^2 rho mu0/B0^2 [m^-2] (milca_ideal_flux_vmec).
!! Usage: ideal_alfven_vmec INPUT, with INPUT
!!   wout path
!!   r0 [m] (declared major radius) mass density [kg/m^3] adiabatic index
!!   radial elements, degree, optionally rho_in (radial edges uniform in rho on
!!     [rho_in, 1]; rho_in > 0 is a rigid conducting core) and aligned (1: the
!!     unknowns B^2 D^rho, mu, eta of xi = mu B + eta B x grad rho/B^2; needs
!!     Boozer angles)
!!   n, m_min, m_max, optionally k_min k_max: the harmonics m_min..m_max of
!!     every n + k nfp, k = k_min..k_max (one toroidal family, phase
!!     e^{i(m theta + n zeta)}); without k only n
!!   ntheta nzeta
!!   target frequency [kHz], number of eigenvalues
!!   optionally: straight (1: the straight-field-line angle theta + lambda,
!!     2 mmax kmax: Boozer angles from milca_flux_sfl with generating-function
!!     harmonics m <= mmax, |n| <= kmax nfp; else
!!     the VMEC angle)
!!   optionally, to export one mode as the potential of milca_alfven_global
!!   (docs/alfven.md, full ideal-MHD mode):
!!     Boozer .bc path of the same equilibrium
!!     frequency [kHz] near the mode, s_lo s_hi number of rows, m_min m_max
!!     of the table, n of the file chart (e^{i(m theta - n phi_B)})
!!     output table path
!!   The table holds f [kHz], the harmonics and per row s and Re, Im of
!!   phi_m(s) [arbitrary scale], from xi.grad s = (G m + I n_c) phi/(omega
!!   psi' (G + iota I)) on Boozer angles, n_c = chart n.
!! Prints the inertia count below the target, then per eigenpair the
!! frequency [kHz], the residual, the three largest harmonics of the normal
!! density D^rho (aligned: B^2 D^rho) with their shares, the radius of the
!! peak of the first and the radius of the largest tangential unknowns.
program ideal_alfven_vmec
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use fortsparse, only: csc_z_t, fortsparse_status_t, FORTSPARSE_OK, csc_matvec
    use fortnum_eigen, only: eigen_options_t, EIGEN_OK, EIGEN_NEAREST
    use fortfem_bspline_feec, only: evaluate_bspline_basis
    use milca_ideal_flux, only: flux_space_t, flux_space_init, flux_assemble, flux_point_t, &
        density_jets, flux_energy_terms
    use milca_vmec_state, only: vmec_state_jet
    use milca_alfven_global, only: alfven_global_t, alfven_global_assemble, alfven_global_norm
    use milca_alfven_continuum, only: ALFVEN_OK
    use milca_boozer_file, only: boozer_file_t, boozer_surface_t, boozer_frame_t, &
        load_boozer_file, boozer_surface, boozer_frame, BOOZER_OK
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_flux_sfl, only: sfl_flux_t, sfl_flux_init, SFL_BOOZER
    use milca_flux_chart, only: flux_equilibrium_t
    use milca_s0_spectrum, only: s0_pencil_t, s0_report_t, s0_prepare, s0_solve
    implicit none
    real(dp), parameter :: pi = 4*atan(1.0_dp), mu0 = 4e-7_dp*pi
    character(1024) :: path, wout, reason, bc_path, table
    real(dp) :: f_export, s_lo, s_hi
    integer :: nrow, mt_min, mt_max, n_file
    logical :: export
    real(dp) :: dw_terms(5), dw_total
    type(vmec_flux_t) :: eq
    type(flux_space_t) :: space
    type(csc_z_t) :: stiffness, mass
    type(fortsparse_status_t) :: status
    type(s0_pencil_t) :: pencil
    type(s0_report_t) :: report
    type(eigen_options_t) :: options
    real(dp) :: r0, rho_mass, gam, f_target, lambda_t, scale, rho_in
    real(dp), allocatable :: edges(:), residuals(:), share(:), peak(:)
    complex(dp), allocatable :: start(:), vectors(:, :), omega2(:)
    integer, allocatable :: m(:), n(:), order(:)
    integer :: unit, ne, degree, n_tor, m_min, m_max, ntheta, nzeta, nev, ok, j, k, q, top(3), straight
    integer :: k_side(2), bz_mmax, bz_kmax, aligned
    type(sfl_flux_t), target :: boozer
    class(flux_equilibrium_t), pointer :: chart
    type(vmec_flux_t), target :: eq_t
    character(256) :: line

    if (command_argument_count() /= 1) error stop 'usage: ideal_alfven_vmec INPUT'
    call get_command_argument(1, path)
    open (newunit=unit, file=trim(path), status='old', action='read')
    read (unit, '(a)') wout
    read (unit, *) r0, rho_mass, gam
    read (unit, '(a)') line
    rho_in = 0
    aligned = 0
    read (line, *, iostat=ok) ne, degree, rho_in, aligned
    if (ok /= 0) then
        aligned = 0
        read (line, *, iostat=ok) ne, degree, rho_in
        if (ok /= 0) read (line, *) ne, degree
    end if
    read (unit, '(a)') line
    read (line, *, iostat=ok) n_tor, m_min, m_max, k_side
    if (ok /= 0) then
        read (line, *) n_tor, m_min, m_max
        k_side = 0
    end if
    read (unit, *) ntheta, nzeta
    read (unit, *) f_target, nev
    read (unit, '(a)', iostat=ok) line
    if (ok == 0) read (line, *, iostat=ok) straight
    if (ok /= 0) straight = 0
    bz_mmax = 24; bz_kmax = 8
    if (straight == 2) then
        read (line, *, iostat=ok) straight, bz_mmax, bz_kmax
        ok = 0
    end if
    export = .false.
    if (ok == 0) then
        read (unit, '(a)', iostat=ok) bc_path
        if (ok == 0) read (unit, *, iostat=ok) f_export, s_lo, s_hi, nrow, mt_min, &
            mt_max, n_file
        if (ok == 0) read (unit, '(a)', iostat=ok) table
        export = ok == 0
    end if
    close (unit)

    call vmec_flux_read(trim(adjustl(wout)), r0, eq, ok, reason)
    if (ok /= 0) then
        print '(a)', trim(reason)
        error stop 'wout file'
    end if
    eq%straight = straight == 1
    eq_t = eq
    chart => eq_t
    if (straight == 2) then
        call sfl_flux_init(boozer, eq, SFL_BOOZER, eq%state%nfp, 65, bz_mmax, bz_kmax, &
            4*bz_mmax + 8, 4*bz_kmax + 8, ok)
        if (ok /= 0) error stop 'Boozer chart'
        chart => boozer
    end if
    ! The aligned unknowns are compatible only where B_theta, B_zeta are flux
    ! functions (milca_ideal_flux, aligned_jets).
    if (aligned == 1 .and. straight /= 2) error stop 'aligned needs Boozer angles'
    m = [((j, j=m_min, m_max), k=k_side(1), k_side(2))]
    n = [((n_tor + k*eq%state%nfp, j=m_min, m_max), k=k_side(1), k_side(2))]
    edges = [(rho_in + (1 - rho_in)*real(j, dp)/ne, j=0, ne)]
    edges(ne + 1) = 1
    call flux_space_init(space, edges, degree, m, n, eq%state%nfp, ntheta, nzeta, ok, &
        aligned == 1)
    if (ok /= 0) error stop 'space'
    call flux_assemble(space, chart, gam, 1.0_dp, stiffness, mass, status)
    if (status%code /= FORTSPARSE_OK) error stop 'assembly'
    ! lambda = omega^2 rho mu0/B0^2 with B in units of B0 (vmec_flux_read).
    scale = eq%b0**2/(mu0*rho_mass)
    lambda_t = (2*pi*1e3_dp*f_target)**2/scale
    call s0_prepare(pencil, stiffness, mass, cmplx(lambda_t, 0, dp), report)
    if (report%status /= EIGEN_OK) write (error_unit, '(a, 2(i0, a), a)') 'shift-invert setup status ', &
        report%status, ', sparse ', report%sparse_status, ': ', trim(report%message)
    print '(a, i8, a, es12.4, a, i9)', 'unknowns', space%ndof, ' B0', eq%b0, &
        ' eigenvalues below target', report%below
    allocate (start(space%ndof), vectors(space%ndof, nev), omega2(nev), residuals(nev))
    do j = 1, space%ndof
        start(j) = cmplx(sin(1.3_dp*j), cos(0.7_dp*j), dp)
    end do
    options%max_basis = max(4*nev, 40)
    options%max_restarts = 200
    options%which = EIGEN_NEAREST
    call s0_solve(pencil, start, 1e-10_dp, options, omega2, vectors, residuals, report)
    ! Unconverged pairs with a finite residual are still printed; that column
    ! shows their quality.
    if (report%status /= EIGEN_OK) write (error_unit, '(a, i0, 2a)') &
        'eigensolver status ', report%status, ': ', trim(report%message)
    if (.not. any(residuals(:nev) < huge(1.0_dp))) error stop 'no converged eigenpair'
    order = [(j, j=1, nev)]
    call sort_by_frequency()
    allocate (share(space%nh), peak(space%nh))
    do k = 1, nev
        j = order(k)
        if (.not. residuals(j) < huge(1.0_dp)) cycle
        call harmonics(vectors(:, j), share, peak)
        top = largest3(share)
        if (k_side(1) == k_side(2)) then
            print '(a, f12.4, es11.3, 3(i5, f7.3), 2f8.4)', 'mode', &
                sqrt(max(real(omega2(j)), 0.0_dp)*scale)/(2*pi*1e3_dp), residuals(j), &
                (space%m(top(q)), share(top(q)), q=1, 3), peak(top(1)), &
                tangential_peak(vectors(:, j))
        else
            print '(a, f12.4, es11.3, 3(2i5, f7.3), 2f8.4)', 'mode', &
                sqrt(max(real(omega2(j)), 0.0_dp)*scale)/(2*pi*1e3_dp), residuals(j), &
                (space%m(top(q)), space%n(top(q)), share(top(q)), q=1, 3), peak(top(1)), &
                tangential_peak(vectors(:, j))
        end if
    end do
    if (export) then
        if (straight /= 0 .or. aligned == 1) error stop 'export needs the VMEC angle and densities'
        j = minloc(abs(sqrt(max(real(omega2), 0.0_dp)*scale)/(2*pi*1e3_dp) - f_export), 1, &
            mask=residuals < huge(1.0_dp))
        call write_table(vectors(:, j), sqrt(max(real(omega2(j)), 0.0_dp)*scale))
        ! Intuitive delta W terms (bending, compression, sound, current, curvature).
        call flux_energy_terms(space, eq, gam, 1.0_dp, vectors(:, j), dw_terms, dw_total, ok)
        print '(a, 5es12.4, a, es12.4)', 'dW terms (bend, comp, sound, current, curv)', &
            dw_terms, ' total', dw_total
    end if
contains
    !> phi_m(s) on Boozer angles from xi.grad s of the eigenvector x: at each
    !> s the Boozer points (theta_B, phi_B = 0) are located on the VMEC surface
    !> by (R, Z), where xi.grad s = 2 rho D^rho/sqrt(g) of the VMEC chart, and
    !> the theta_B harmonics are divided by (G m + I n_c)/(omega psi' (G + iota I)).
    subroutine write_table(x, omega)
        complex(dp), intent(in) :: x(:)
        real(dp), intent(in) :: omega
        integer, parameter :: nth = 128
        type(boozer_file_t) :: bf
        type(boozer_surface_t) :: surf
        type(boozer_frame_t) :: fr
        type(flux_point_t) :: e
        complex(dp) :: jets(12), xis(nth), c, phi(mt_min:mt_max)
        complex(dp), allocatable :: tab(:, :)
        real(dp), allocatable :: srow(:)
        real(dp) :: s, rho, th, thv, rj(10), zj(10), lj(10), res, jac, d, w_full, w_phi
        integer :: out, r, i, mm, it, st, nc
        call load_boozer_file(trim(adjustl(bc_path)), bf, st)
        if (st /= BOOZER_OK) error stop 'cannot read the Boozer file'
        nc = nint(bf%chart)*n_file
        ! Harmonics are taken at phi_B = 0, exact for one toroidal mode number.
        if (any(bf%d%n /= 0)) error stop 'export needs an axisymmetric equilibrium'
        if (mt_min <= 0 .and. mt_max >= 0) error stop 'export needs m /= 0'
        allocate (tab(nrow, mt_min:mt_max), srow(nrow))
        open (newunit=out, file=trim(table), status='replace', action='write')
        write (out, '(es24.16)') omega/(2*pi*1e3_dp)
        write (out, '(i5)') mt_max - mt_min + 1
        write (out, '(100i5)') [(mm, mm=mt_min, mt_max)]
        do r = 1, nrow
            s = s_lo + (s_hi - s_lo)*(r - 1)/max(nrow - 1, 1)
            rho = sqrt(s)
            call boozer_surface(bf, s, surf, st)
            if (st /= BOOZER_OK) error stop 'Boozer surface'
            thv = 0
            do i = 1, nth
                th = 2*pi*(i - 1)/nth
                fr = boozer_frame(surf, th, 0.0_dp)
                if (i == 1) thv = atan2(fr%z - zaxis(), fr%r - raxis())
                ! theta_V with (R, Z) of the VMEC surface at the Boozer point.
                do it = 1, 50
                    call vmec_state_jet(eq%state, rho, thv, fr%phi, rj, zj, lj)
                    res = (rj(1) - fr%r)*rj(3) + (zj(1) - fr%z)*zj(3)
                    d = rj(3)**2 + zj(3)**2 + (rj(1) - fr%r)*rj(8) + (zj(1) - fr%z)*zj(8)
                    thv = thv - res/d
                    if (abs(res/d) < 1e-13_dp) exit
                end do
                if (hypot(rj(1) - fr%r, zj(1) - fr%z) > 1e-7_dp*fr%r) &
                    error stop 'Boozer point not on the VMEC surface'
                call density_jets(space, x, rho, thv, fr%phi, jets, st)
                call eq%evaluate(rho, thv, fr%phi, e)
                jac = dot_product(e%xu(:, 1), [e%xu(2, 2)*e%xu(3, 3) &
                    - e%xu(3, 2)*e%xu(2, 3), e%xu(3, 2)*e%xu(1, 3) &
                    - e%xu(1, 2)*e%xu(3, 3), e%xu(1, 2)*e%xu(2, 3) - e%xu(2, 2)*e%xu(1, 3)])
                xis(i) = 2*rho*jets(1)/jac
            end do
            do mm = mt_min, mt_max
                c = sum(xis*exp(cmplx(0, -mm*2*pi*[(i - 1, i=1, nth)]/nth, dp)))/nth
                phi(mm) = omega*surf%psi_prime*(surf%g_cov + surf%iota*surf%i_cov)*c &
                    /(surf%g_cov*mm + surf%i_cov*nc)
            end do
            write (out, '(f14.10, 200es18.9)') s, (real(phi(mm)), aimag(phi(mm)), &
                mm=mt_min, mt_max)
            tab(r, :) = phi
            srow(r) = s
        end do
        close (out)
        print '(a, f12.4, 2a)', 'exported mode', omega/(2*pi*1e3_dp), ' kHz to ', trim(table)
        ! (1/2) rho omega^2 int |xi|^2 dV: the energy that tae_drive computes from
        ! the exported potential as int rho |grad phi|^2/(2 B^2) dV.
        w_full = 0.5_dp*rho_mass*omega**2*real(dot_product(x, csc_matvec(mass, x)), dp)
        w_phi = potential_energy(bf, tab, srow)
        print '(a, 2es24.16, a, f10.6)', 'W_J full, of the potential ', w_full, w_phi, &
            ' ratio ', w_phi/w_full
    end subroutine write_table

    !> int rho |grad phi|^2/(2 B^2) dV of the tabulated potential, on the
    !> cubic elements of milca_alfven_global (nodal values interpolated
    !> linearly between the rows).
    real(dp) function potential_energy(bf, tab, srow) result(w)
        type(boozer_file_t), intent(in) :: bf
        complex(dp), intent(in) :: tab(:, mt_min:)
        real(dp), intent(in) :: srow(:)
        type(alfven_global_t) :: sys
        complex(dp), allocatable :: xg(:)
        real(dp) :: t
        integer :: i, a, r, st
        call alfven_global_assemble(bf, [(i, i=mt_min, mt_max)], [(n_file, i=mt_min, mt_max)], &
            rho_mass, srow(1), srow(size(srow)), 100, 3, 64, 1, sys, st)
        if (st /= ALFVEN_OK) error stop 'alfven_global assembly'
        allocate (xg(sys%ndof))
        xg = 0
        do a = 1, sys%nh
            do i = 1, sys%nnode
                if (sys%free(i, a) == 0) cycle
                r = max(1, min(size(srow) - 1, count(srow <= sys%node_s(i))))
                t = (sys%node_s(i) - srow(r))/(srow(r + 1) - srow(r))
                xg(sys%free(i, a)) = (1 - t)*tab(r, mt_min + a - 1) + t*tab(r + 1, mt_min + a - 1)
            end do
        end do
        w = (2*pi)**2*alfven_global_norm(sys, xg)/(2*mu0)
    end function potential_energy

    real(dp) function raxis()
        real(dp) :: rj(10), zj(10), lj(10)
        call vmec_state_jet(eq%state, 1e-6_dp, 0.0_dp, 0.0_dp, rj, zj, lj)
        raxis = rj(1)
    end function raxis

    real(dp) function zaxis()
        real(dp) :: rj(10), zj(10), lj(10)
        call vmec_state_jet(eq%state, 1e-6_dp, 0.0_dp, 0.0_dp, rj, zj, lj)
        zaxis = zj(1)
    end function zaxis

    subroutine sort_by_frequency()
        integer :: a, b, t
        do a = 1, nev - 1
            do b = a + 1, nev
                if (real(omega2(order(b))) < real(omega2(order(a)))) then
                    t = order(a); order(a) = order(b); order(b) = t
                end if
            end do
        end do
    end subroutine sort_by_frequency

    function largest3(v) result(idx)
        real(dp), intent(in) :: v(:)
        integer :: idx(3), q
        real(dp) :: w(size(v))
        w = v
        do q = 1, 3
            idx(q) = maxloc(w, 1)
            w(idx(q)) = -1
        end do
    end function largest3

    !> Share of each harmonic in the normal density D^rho and the radius of
    !> its peak, on 400 radial samples.
    !> Radius of the largest tangential displacement, summed over harmonics:
    !> a continuum mode is singular there. The radius of coefficient k is its
    !> position on the uniform radial mesh, accurate to one element.
    real(dp) function tangential_peak(x) result(rho)
        complex(dp), intent(in) :: x(:)
        real(dp) :: w, best
        integer :: k, h
        best = -1
        rho = 0
        do k = 1, space%nr - 1
            w = 0
            do h = 1, space%nh
                if (space%theta_dof(k, h) /= 0) w = w + abs(x(space%theta_dof(k, h)))**2
                if (space%zeta_dof(k, h) /= 0) w = w + abs(x(space%zeta_dof(k, h)))**2
            end do
            if (w > best) then
                best = w
                rho = space%edges(0) + (1 - space%edges(0))*real(k - 1, dp)/max(space%nr - 2, 1)
            end if
        end do
    end function tangential_peak

    subroutine harmonics(x, sh, pk)
        complex(dp), intent(in) :: x(:)
        real(dp), intent(out) :: sh(:), pk(:)
        integer, parameter :: ns = 400
        real(dp), allocatable :: sv(:), sd(:)
        real(dp) :: rho, best(size(sh)), a
        complex(dp) :: v
        integer :: q, h, r, dof, st
        sh = 0
        best = -1
        pk = 0
        do q = 1, ns
            rho = space%edges(0) + (1 - space%edges(0))*(q - 0.5_dp)/ns
            call evaluate_bspline_basis(space%knots, space%degree, rho, sv, sd, st)
            if (st /= 0) return
            do h = 1, space%nh
                v = 0
                do r = 1, space%nr
                    dof = space%radial_dof(r, h)
                    if (dof /= 0) v = v + x(dof)*sv(r)
                end do
                a = abs(v)**2
                sh(h) = sh(h) + a
                if (a > best(h)) then
                    best(h) = a
                    pk(h) = rho
                end if
            end do
        end do
        if (sum(sh) > 0) sh = sh/sum(sh)
    end subroutine harmonics
end program ideal_alfven_vmec
