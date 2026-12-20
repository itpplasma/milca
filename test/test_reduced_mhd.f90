!> Reduced MHD of docs/reduced-mhd-nn2.md.
!!   leaf:            the generated rows and defects against their closed forms
!!                    and the leaf JVP against central differences;
!!   jacobian ORDER:  the assembled Jacobian against central differences of
!!                    the residual;
!!   mms ORDER ORDER_EXPECTED:  manufactured solution in the island field
!!                    (2) of island-heat-jorek on 8, 16, 32 rings, L2 order of
!!                    u, j, p and Phi;
!!   limit:           the island-pressure case at s0 = 0.04, 0.02, 0.01: p and
!!                    Phi of the reduced and the full NN2 model differ by O(beta).
program test_reduced_mhd
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use island_heat_case, only: circle_map, island_b, r0, gauss
    use milca_mhd_mesh, only: flux_mesh_t, flux_mesh_build
    use milca_equilibrium_nonnested, only: free_b_field_t, nn_build
    use milca_nonnested_coupled, only: nc_problem_t, nc_report_t, nc_background, &
        nc_trig, nc_layout_t, nc_layout, nc_continue
    use milca_reduced_mhd, only: rm_layout_t, rm_layout, rm_residual, rm_jacobian, &
        rm_solve, rm_exact_load, rm_fixed, rm_continue
    use milca_reduced_mhd_leaves, only: reduced_rows, reduced_rows_jvp, &
        reduced_defect
    use fortfem_meridian_feec_n, only: meridian_qgrad
    use fortsparse, only: csc_t, csc_matvec
    implicit none
    character(32) :: mode, arg
    integer :: order
    real(dp) :: s0 = 0 ! source amplitude of the limit case
    call get_command_argument(1, mode)
    select case (trim(mode))
    case ('leaf')
        call check_leaf()
    case ('jacobian')
        call get_command_argument(2, arg); read (arg, *) order
        call check_jacobian(order)
    case ('mms')
        call get_command_argument(2, arg); read (arg, *) order
        call check_mms(order)
    case ('limit')
        call check_limit()
    case default
        error stop 'usage: test_reduced_mhd leaf | jacobian ORDER | mms ORDER | limit'
    end select
contains
    subroutine check_leaf()
        ! Closed forms of the reduced rows written from the model equations
        ! of docs/reduced-mhd-nn2.md, not from the NN2 leaves.
        real(dp) :: s(17), bv(3), gu(3), gp(3), gf(3), jc, cpar, cperp, gpar, gperp
        real(dp) :: b(3), bh(3), bv2, ref(11), out(11), d(5), dref(5), e(17), h
        real(dp) :: plus(11), minus(11), dout(11), err, ferr, scale
        integer :: k, i, seed(64)
        seed = 7
        call random_seed(put=seed(:size_seed()))
        err = 0; ferr = 0
        do k = 1, 200
            call random_number(s)
            s(1:13) = 2*s(1:13) - 1
            s(2) = s(2) + 2 ! B_v mostly toroidal, as for a tokamak
            s(4:6) = 0.1_dp*s(4:6)
            s(14:17) = [10 + 90*s(14), 1 + s(15), 1 + 9*s(16), 0.01_dp + s(17)]
            bv = s(1:3); gu = s(4:6); jc = s(7); gp = s(8:10); gf = s(11:13)
            cpar = s(14); cperp = s(15); gpar = s(16); gperp = s(17)
            bv2 = dot_product(bv, bv)
            b = bv + cross(gu, bv)
            bh = b/norm2(b)
            ref(1) = dot_product(b, gf)/bv2 - jc/gpar
            ref(2) = jc*bv2
            ref(3:5) = bv2*gu - dot_product(bv, gu)*bv
            ref(6:8) = cperp*gp + (cpar - cperp)*dot_product(bh, gp)*bh
            ref(9:11) = -jc*b + cross(bv, gp)/bv2 &
                - gperp*(gf - dot_product(bv, gf)*bv/bv2)
            call rows(s, out)
            scale = maxval(abs(ref))
            err = max(err, maxval(abs(out - ref))/scale)
            dref(1) = dot_product(b, gf)*(1/dot_product(b, b) - 1/bv2)
            dref(2) = -dot_product(bv, cross(b, gp)/dot_product(b, b) &
                - gperp*(gf - dot_product(bh, gf)*bh))
            dref(3:5) = cross(b, gp)/dot_product(b, b) - gperp*(gf &
                - dot_product(bh, gf)*bh) - cross(bv, gp)/bv2 &
                + gperp*(gf - dot_product(bv, gf)*bv/bv2)
            call reduced_defect(bv(1), bv(2), bv(3), gu(1), gu(2), gu(3), jc, gp(1), &
                gp(2), gp(3), gf(1), gf(2), gf(3), gpar, gperp, d(1), d(2), d(3), &
                d(4), d(5))
            err = max(err, maxval(abs(d - dref))/scale)
            ! JVP along a random direction against central differences: the
            ! truncation error is O(h^2 f''') ~ 1e-12 and rounding eps/h ~ 1e-10.
            call random_number(e)
            e = 2*e - 1
            h = 1.0e-6_dp
            call rows(s + h*e, plus)
            call rows(s - h*e, minus)
            call reduced_rows_jvp(s(1), s(2), s(3), s(4), s(5), s(6), s(7), s(8), &
                s(9), s(10), s(11), s(12), s(13), s(14), s(15), s(16), s(17), e(1), &
                e(2), e(3), e(4), e(5), e(6), e(7), e(8), e(9), e(10), e(11), e(12), &
                e(13), e(14), e(15), e(16), e(17), dout(1), dout(2), dout(3), &
                dout(4), dout(5), dout(6), dout(7), dout(8), dout(9), dout(10), &
                dout(11))
            do i = 1, 11
                ferr = max(ferr, abs(dout(i) - (plus(i) - minus(i))/(2*h)) &
                    /max(1.0_dp, abs(dout(i))))
            end do
        end do
        print '(a, es10.2, a, es10.2)', 'leaf closed-form error ', err, &
            '  JVP - central difference ', ferr
        if (err > 1.0e-12_dp) error stop 'reduced leaf differs from its closed form'
        if (ferr > 1.0e-7_dp) error stop 'reduced leaf JVP differs from differences'
    end subroutine

    integer function size_seed() result(n)
        call random_seed(size=n)
    end function

    subroutine rows(s, out)
        real(dp), intent(in) :: s(17)
        real(dp), intent(out) :: out(11)
        call reduced_rows(s(1), s(2), s(3), s(4), s(5), s(6), s(7), s(8), s(9), &
            s(10), s(11), s(12), s(13), s(14), s(15), s(16), s(17), out(1), out(2), &
            out(3), out(4), out(5), out(6), out(7), out(8), out(9), out(10), out(11))
    end subroutine

    pure function cross(a, c) result(d)
        real(dp), intent(in) :: a(3), c(3)
        real(dp) :: d(3)
        d = [a(2)*c(3) - a(3)*c(2), a(3)*c(1) - a(1)*c(3), a(1)*c(2) - a(2)*c(1)]
    end function

    subroutine setup(nr, order, modes, field, problem)
        ! The island field (2) of island-heat-jorek as B_v on the disk r <= 1.
        integer, intent(in) :: nr, order, modes
        type(free_b_field_t), intent(out) :: field
        type(nc_problem_t), intent(out) :: problem
        type(flux_mesh_t) :: fm
        real(dp), allocatable :: rings(:)
        integer :: i, st
        rings = [(real(i, dp)/nr, i=1, nr)]
        call flux_mesh_build(rings, 8, 4096, min(order, 3), circle_map, fm, st)
        if (st /= 0) error stop 'mesh'
        call nn_build(fm, order, modes, [r0, 0.0_dp], 1.0_dp, 0.0_dp, 1.0_dp, field, st)
        if (st /= 0) error stop 'build'
        problem%chi_perp = 1; problem%chi_par = 10
        problem%g_par = 1; problem%g_perp = 0.1_dp
        problem%closure%drive = 'V'; problem%voltage = 0
        problem%source => no_source
        call nc_background(field, problem, island_b, st)
        if (st /= 0) error stop 'background'
    end subroutine

    real(dp) function no_source(x) result(s)
        real(dp), intent(in) :: x(2)
        s = 0*x(1)
    end function

    subroutine check_jacobian(order)
        integer, intent(in) :: order
        type(free_b_field_t) :: field
        type(nc_problem_t) :: problem
        type(rm_layout_t) :: lay
        type(csc_t) :: jac
        real(dp), allocatable :: x(:), v(:), rp(:), rm(:), jv(:)
        logical, allocatable :: fixed(:)
        real(dp) :: h, err
        integer :: st, seed(64)
        call setup(3, order, 1, field, problem)
        lay = rm_layout(field)
        allocate (x(lay%n), v(lay%n))
        seed = 11
        call random_seed(put=seed(:size_seed()))
        call random_number(x); call random_number(v)
        x = 0.1_dp*(2*x - 1); v = 2*v - 1
        call rm_jacobian(field, problem, x, jac, st)
        if (st /= 0) error stop 'jacobian'
        ! Central differences: the error falls from 3.5e-7 at h = 4e-5 to
        ! 1e-10 at h = 1e-6, the rounding floor eps |r|/(h |J v|).
        h = 1.0e-6_dp
        call rm_residual(field, problem, x + h*v, rp, st)
        if (st /= 0) error stop 'residual +'
        call rm_residual(field, problem, x - h*v, rm, st)
        if (st /= 0) error stop 'residual -'
        jv = csc_matvec(jac, v)
        fixed = rm_fixed(field)
        where (fixed) jv = 0
        err = maxval(abs(jv - (rp - rm)/(2*h)))/maxval(abs(jv))
        print '(a, i0, a, i0, a, es10.2)', 'P', order, ' unknowns ', lay%n, &
            '  |J v - central difference|/|J v| ', err
        if (err > 1.0e-8_dp) error stop 'Jacobian differs from the residual differences'
    end subroutine

    subroutine exact(x, phi, f, g)
        ! Manufactured u, j, p, Phi with modes 0 and 1 in phi; u, j, Phi vanish
        ! and p = 1e-3 on the wall r = 1.
        real(dp), intent(in) :: x(2), phi
        real(dp), intent(out) :: f(4), g(3, 4)
        real(dp) :: dr, z, w, wr, wz, a(4), ar(4), az(4), ap(4), c, s
        dr = x(1) - r0; z = x(2); c = cos(phi); s = sin(phi)
        w = 1 - dr*dr - z*z; wr = -2*dr; wz = -2*z
        a = [1.0e-2_dp*(dr + 0.5_dp*z*c + 0.3_dp*dr*s), 0.1_dp*(1 + 0.4_dp*z*s), &
            5.0e-2_dp*(1 + 0.2_dp*dr*c), 1.0e-3_dp*(z + 0.5_dp*dr*c)]
        ar = [1.0e-2_dp*(1 + 0.3_dp*s), 0.0_dp, 1.0e-2_dp*c, 5.0e-4_dp*c]
        az = [5.0e-3_dp*c, 4.0e-2_dp*s, 0.0_dp, 1.0e-3_dp]
        ap = [1.0e-2_dp*(-0.5_dp*z*s + 0.3_dp*dr*c), 4.0e-2_dp*z*c, &
            -1.0e-2_dp*dr*s, -5.0e-4_dp*dr*s]
        f = w*a
        g(1, :) = wr*a + w*ar
        g(2, :) = w*ap/x(1)
        g(3, :) = wz*a + w*az
        f(3) = f(3) + 1.0e-3_dp
    end subroutine

    subroutine check_mms(order)
        integer, intent(in) :: order
        integer, parameter :: levels(3) = [8, 16, 32]
        type(free_b_field_t) :: field
        type(nc_problem_t) :: problem
        type(nc_report_t) :: report
        type(rm_layout_t) :: lay
        real(dp), allocatable :: x(:), load(:)
        real(dp) :: err(4, 3), rate(4), expected
        character(32) :: arg
        integer :: l, st
        call get_command_argument(3, arg); read (arg, *) expected
        do l = 1, 3
            call setup(levels(l), order, 1, field, problem)
            lay = rm_layout(field)
            call rm_exact_load(field, problem, exact, load, st)
            if (st /= 0) error stop 'load'
            allocate (x(lay%n))
            x = 0
            x(lay%ip + 1:lay%ip + lay%n0) = merge(1.0e-3_dp, 0.0_dp, &
                field%fs%sp(0)%bnd)
            call rm_solve(field, problem, x, report, st, load=load)
            if (st /= 0) then
                print '(a)', trim(report%message)
                error stop 'manufactured solve'
            end if
            err(:, l) = l2_error(field, problem, x)
            print '(a, i0, a, i0, a, i0, a, 4es11.3)', 'P', order, ' rings ', &
                levels(l), ' Newton ', report%newton_steps, &
                '  relative L2 error u j p Phi ', err(:, l)
            deallocate (x)
        end do
        rate = log(err(:, 2)/err(:, 3))/log(2.0_dp)
        print '(a, 4f6.2, a, f5.2)', 'order (16 -> 32 rings) u j p Phi ', rate, &
            '  expected ', expected
        ! The polar axis fan of the flux mesh limits the observed order as in
        ! the NN2 transport test: P2 within 0.35 of 3, P3 within 0.5 of 4.
        if (any(rate < expected - merge(0.35_dp, 0.5_dp, order == 2))) &
            error stop 'convergence order below expected'
    end subroutine

    real(dp) function heating(x) result(s)
        real(dp), intent(in) :: x(2)
        s = s0*gauss(x)
    end function

    subroutine check_limit()
        ! Both models share the vacuum limit, and the reduction drops terms
        ! of relative order beta (delta B_par, B_p in J_perp and the |B|^2 of
        ! Ohm's law), so p - p_b differs by O(beta) relative
        ! (docs/reduced-mhd-nn2.md, eq. (D9)). Phi differs in addition by the
        ! beta-independent projection of the Ohmic current onto the j space,
        ! a discretisation difference that falls under refinement, so its
        ! O(beta) part is the difference quotient w = (Phi_r - Phi_f)/s0
        ! between successive s0.
        real(dp), parameter :: levels(3) = [0.04_dp, 0.02_dp, 0.01_dp]
        real(dp), allocatable :: w(:, :), wfine(:, :)
        real(dp) :: e(2, 3), rate(2), fine(2)
        integer :: l
        do l = 1, 3
            call compare(6, levels(l), e(:, l), w, l)
        end do
        call compare(12, levels(3), fine, wfine, 1)
        rate(1) = log(e(1, 2)/e(1, 3))/log(2.0_dp)
        rate(2) = log(norm2(w(:, 1) - w(:, 2))/norm2(w(:, 2) - w(:, 3)))/log(2.0_dp)
        print '(a, 2f6.2)', 'order in s0 of the beta part (0.02 -> 0.01) p Phi ', rate
        print '(a, 2es11.3)', 's0  0.010 on 12 rings: p, Phi ', fine
        if (any(abs(rate - 1) > 0.2_dp)) error stop 'reduced-full difference not O(beta)'
        if (fine(2) > e(2, 3)/2) error stop 'Phi difference does not fall under refinement'
    end subroutine

    subroutine compare(nr, amplitude, e, w, column)
        ! Full and reduced state of the island case on nr rings (P2, n <= 1,
        ! chi ratio 1e3, g ratio 1e5); e = relative differences of p - p_b
        ! and Phi, w(:, column) = (Phi_r - Phi_f)/s0.
        integer, intent(in) :: nr, column
        real(dp), intent(in) :: amplitude
        real(dp), intent(out) :: e(2)
        real(dp), allocatable, intent(inout) :: w(:, :)
        real(dp), parameter :: p_b = 1.0e-6_dp
        type(free_b_field_t), target :: field
        type(nc_problem_t) :: problem
        type(nc_report_t) :: report
        type(nc_layout_t) :: lay
        type(rm_layout_t) :: rlay
        real(dp), allocatable :: x(:), y(:)
        integer :: st, k
        s0 = amplitude
        call setup(nr, 2, 1, field, problem)
        problem%chi_par = 1.0e3_dp
        problem%g_par = 1.0e7_dp; problem%g_perp = 1.0e2_dp
        problem%source => heating
        lay = nc_layout(field); rlay = rm_layout(field)
        allocate (x(lay%n), y(rlay%n))
        if (.not. allocated(w)) allocate (w(rlay%nv, 3))
        x = 0; y = 0
        x(lay%ip + 1:lay%ip + lay%n0) = p_b
        y(rlay%ip + 1:rlay%ip + rlay%n0) = p_b
        call nc_continue(field, problem, x, report, st)
        if (st /= 0) error stop 'full solve'
        call rm_continue(field, problem, y, report, st)
        if (st /= 0) error stop 'reduced solve'
        associate (pf => x(lay%ip + 1:lay%ip + lay%nv), &
                pr => y(rlay%ip + 1:rlay%ip + rlay%nv), &
                ff => x(lay%iphi + 1:lay%iphi + lay%nv), &
                fr => y(rlay%iphi + 1:rlay%iphi + rlay%nv))
            e(1) = norm2(pr - pf)/norm2(pf - merge(p_b, 0.0_dp, &
                [(k <= lay%n0, k=1, lay%nv)]))
            e(2) = norm2(fr - ff)/norm2(ff)
            w(:, column) = (fr - ff)/s0
        end associate
        print '(a, i0, a, f6.3, a, 2es11.3)', 'rings ', nr, ' s0 ', s0, &
            '  |p_r - p_f|/|p_f - p_b|, |Phi_r - Phi_f|/|Phi_f| ', e
    end subroutine

    function l2_error(field, problem, x) result(e)
        ! sqrt(int (f_h - f)^2)/sqrt(int f^2) of u, j, p - p_b, Phi with the
        ! residual's quadrature and phi rule.
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: problem
        real(dp), intent(in) :: x(:)
        real(dp) :: e(4)
        type(rm_layout_t) :: lay
        real(dp) :: val(field%fs%nl0), grad(2, field%fs%nl0), xq(2), wq, phi, w
        real(dp) :: f(4), g(3, 4), fh(4), tr(2*ubound(field%b, 2) + 1), &
            dtr(2*ubound(field%b, 2) + 1), num(4), den(4)
        integer :: t, q, j, k, bk, nphi, st
        lay = rm_layout(field)
        nphi = 4*lay%modes + 1
        if (problem%nphi > 0) nphi = problem%nphi
        num = 0; den = 0
        do t = 1, field%fs%mm%topology%n_triangles
            do q = 1, field%fs%nq
                call meridian_qgrad(field%fs, t, q, xq, wq, val, grad, st)
                if (st /= 0) error stop 'quadrature'
                do j = 1, nphi
                    phi = 2*acos(-1.0_dp)*(j - 1)/nphi
                    call nc_trig(lay%modes, phi, tr, dtr)
                    call exact(xq, phi, f, g)
                    f(3) = f(3) - 1.0e-3_dp
                    fh = 0
                    do k = 1, 4
                        do bk = 1, lay%nb
                            fh(k) = fh(k) + tr(bk)*dot_product(val, x((k - 1)*lay%nv &
                                + (bk - 1)*lay%n0 + field%fs%sp(0)%dof(:, t)))
                        end do
                    end do
                    fh(3) = fh(3) - 1.0e-3_dp
                    w = wq/nphi
                    num = num + w*(fh - f)**2
                    den = den + w*f**2
                end do
            end do
        end do
        e = sqrt(num/den)
    end function
end program
