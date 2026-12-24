!> Derivatives and ballooning limit of a non-nested equilibrium on Solov'ev.
program test_nonnested_ballooning
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use nn_solovev_fixture, only: r0, minor, ftor, pp, c, mapping, coordinates, exact
    use milca_mhd_mesh, only: flux_mesh_t, flux_mesh_build
    use milca_equilibrium_nonnested, only: free_b_field_t, nn_report_t, nn_build, nn_solve
    use milca_nonnested_gradient, only: nn_gradient_t, nn_gradient
    use milca_local_ballooning, only: ballooning_t, field_line_ballooning
    implicit none
    save
    type(free_b_field_t), target :: field
    type(nn_gradient_t) :: jets
    type(flux_mesh_t) :: fm
    type(nn_report_t) :: report
    type(ballooning_t) :: truth, r
    complex(dp), allocatable :: zero(:)
    real(dp) :: eb(3), eg(3), eq(3), b(3), db(3, 3), be(3), dbe(3, 3), x(3), y(2), norm(2)
    real(dp) :: start(3), gradp(3), wave(3), psi, bp(2)
    integer :: lev, nr, i, j, st
    call mapping(0.6_dp, 0.0_dp, y)
    start = [y(1), 0.0_dp, 0.0_dp]
    call field_exact(start, b, db)
    call exact(y, psi, bp)
    ! grad psi = (R B_Z, 0, -R B_R) and k normal to B and grad psi
    gradp = pp*y(1)*[bp(2), 0.0_dp, -bp(1)]
    wave = [b(2)*gradp(3) - b(3)*gradp(2), b(3)*gradp(1) - b(1)*gradp(3), &
        b(1)*gradp(2) - b(2)*gradp(1)]
    call field_line_ballooning(field_exact, start, gradp, wave, 60.0_dp, 600, truth, st)
    if (st /= 0) error stop 'exact line'
    print '(a,3es16.8)', 'exact gamma^2, balance, error', truth%gamma2, truth%balance, truth%error
    do lev = 1, 3
        nr = 8*2**(lev - 1)
        call flux_mesh_build([(real(i, dp)/nr, i=1, nr)], 8, 1024, 3, mapping, fm, st)
        if (st /= 0) error stop 'mesh'
        call nn_build(fm, 3, 0, [r0, 0.0_dp], minor, ftor, 1.0_dp, field, st)
        if (st /= 0) error stop 'build'
        field%coordinates => coordinates
        if (allocated(zero)) deallocate(zero)
        allocate(zero(field%fs%n0)); zero = 0
        call nn_solve(field, 0, zero, zero, report, st, pprime=pp)
        if (st /= 0) error stop 'solve'
        call nn_gradient(field, jets, st)
        if (st /= 0) error stop 'gradient'
        eb(lev) = 0; eg(lev) = 0; norm = 0
        do i = 2, 6
            do j = 1, 32
                call mapping(0.15_dp*i + 0.013_dp, 0.196_dp*j, y)
                x = [y(1)*cos(0.3_dp*j), y(1)*sin(0.3_dp*j), y(2)]
                call field_exact(x, be, dbe)
                call jets%cartesian(x, b, db)
                ! The toroidal vacuum field is exact and would hide the error.
                eb(lev) = eb(lev) + sum((b - be)**2)
                eg(lev) = eg(lev) + sum((db - dbe)**2)
                call exact(y, psi, bp)
                norm = norm + [sum(bp**2), 2*(16*c*y(1)*y(2))**2 + (8*c*y(1)**2)**2]
            end do
        end do
        eb(lev) = sqrt(eb(lev)/norm(1)); eg(lev) = sqrt(eg(lev)/norm(2))
        call jets%cartesian(start, b, db)
        call field_line_ballooning(field_solved, start, gradp - b*dot_product(b, gradp)/sum(b*b), &
            wave - b*dot_product(b, wave)/sum(b*b), 60.0_dp, 600, r, st)
        if (st /= 0) error stop 'line'
        eq(lev) = abs(r%gamma2 - truth%gamma2)/abs(truth%gamma2)
        print '(a,i3,3es11.3,2es16.8)', 'nr, errors of B, grad B, gamma^2', nr, eb(lev), eg(lev), &
            eq(lev), r%gamma2, r%balance
    end do
    ! P3 elements: the field is of order 3 and its derivative of order 2.
    print '(a,2f6.2)', 'orders of B, grad B', log(eb(1)/eb(3))/log(4.0_dp), &
        log(eg(1)/eg(3))/log(4.0_dp)
    if (eb(3) > eb(1)/4**2.7_dp) error stop 'order of the averaged field'
    if (eg(3) > eg(1)/4**1.8_dp) error stop 'order of the gradient'
    if (any(eq > 1e-3_dp)) error stop 'ballooning rate'
    if (abs(r%balance - r%gamma2) > 1e-4_dp*abs(r%gamma2)) error stop 'force balance on the line'
    print '(a)', 'PASS ballooning on a non-nested equilibrium'
contains
    subroutine field_solved(x, b, db)
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: b(3), db(3, 3)
        call jets%cartesian(x, b, db)
    end subroutine field_solved

    subroutine field_exact(x, b, db)
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: b(3), db(3, 3)
        real(dp) :: r, z, br, bz, bt, e(3), t(3), g(3, 3), turn(3, 3)
        r = norm2(x(:2)); z = x(3)
        e = [x(1), x(2), 0.0_dp]/r; t = [-x(2), x(1), 0.0_dp]/r
        br = -8*c*r*z; bz = 4*c*(r*r - r0*r0 + 2*z*z); bt = ftor/r
        b = br*e + bt*t + [0.0_dp, 0.0_dp, bz]
        g(:, 1) = [-8*c*z, -ftor/r**2, 8*c*r]
        g(:, 2) = [-bt/r, br/r, 0.0_dp]
        g(:, 3) = [-8*c*r, 0.0_dp, 16*c*z]
        turn(:, 1) = e; turn(:, 2) = t; turn(:, 3) = [0, 0, 1]
        db = matmul(turn, matmul(g, transpose(turn)))
    end subroutine field_exact
end program test_nonnested_ballooning
