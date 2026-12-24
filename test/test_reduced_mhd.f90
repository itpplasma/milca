!> Reduced MHD of docs/reduced-mhd-nn2.md.
!!   leaf:            the generated rows and defects against their closed forms
!!                    and the leaf JVP against central differences;
!!   jacobian ORDER:  the assembled Jacobian against central differences of
!!                    the residual;
!!   mms ORDER ORDER_EXPECTED:  manufactured solution in the island field
!!                    (2) of island-heat-jorek on 8, 16, 32 rings, L2 order of
!!                    u, j, p and Phi;
!!   limit:           the island-pressure case at s0 = 0.04, 0.02, 0.01: p and
!!                    Phi of the reduced and the full NN2 model differ by O(beta);
!!   advection:       the pressure advection of a given drift in the field
!!                    F/R against v.grad p + gamma p div v, div v = 2 dPhi/dZ/F;
!!   tearing [NR R0 ETA*R0]:  growth rate of the 2/1 tearing mode at large
!!                    aspect ratio against the cylindrical reduced-MHD
!!                    eigenproblem;
!!   fold:            growth rate of an unstable island state against the error field at
!!                    which that state ceases to exist.
program test_reduced_mhd
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use island_heat_case, only: circle_map, island_b, r0, gauss
    use milca_mhd_mesh, only: flux_mesh_t, flux_mesh_build
    use milca_equilibrium_nonnested, only: free_b_field_t, nn_build
    use milca_nonnested_coupled, only: nc_problem_t, nc_report_t, nc_background, &
        nc_trig, nc_layout_t, nc_layout, nc_continue
    use milca_reduced_mhd, only: rm_layout_t, rm_layout, rm_residual, rm_jacobian, &
        rm_solve, rm_exact_load, rm_fixed, rm_continue, rm_motion_t, rm_pencil
    use milca_shift_invert, only: shift_invert_spectrum
    use milca_reduced_mhd_leaves, only: reduced_rows, reduced_rows_jvp, &
        reduced_defect
    use fortfem_meridian_feec_n, only: meridian_qgrad, meridian_lagrange_nodes
    use fortsparse, only: csc_t, csc_matvec
    implicit none
    character(32) :: mode, arg
    integer :: order
    real(dp) :: s0 = 0 ! source amplitude of the limit case
    real(dp) :: r_major = 40 ! major radius of the tearing case, a = 1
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
    case ('advection')
        call check_advection()
    case ('tearing')
        call check_tearing()
    case ('fold')
        call check_fold()
    case default
        error stop 'usage: test_reduced_mhd leaf | jacobian ORDER | mms ORDER | limit | advection | tearing | fold'
    end select
contains
    subroutine check_tearing()
        ! q = 1.4 (1 + (r/0.7)^2), uniform density, zero pressure, times in
        ! R0/v_A. The reference is the largest eigenvalue of
        !   g a = F f + eta L a,  g L f = -F L a + (m/r) j' a,  F = m/q - n,
        ! L = (1/r) d_r r d_r - m^2/r^2, a = f = 0 at r = 1, for m/n = 2/1 and
        ! eta = 1e-3, from a Chebyshev collocation on 60 and 100 radii, which
        ! agree in all digits. The torus differs by O(1/R0^2).
        real(dp), parameter :: exact = 2.276202e-3_dp, q0 = 1.4_dp, rq = 0.7_dp
        type(flux_mesh_t) :: fm
        type(free_b_field_t) :: field
        type(nc_problem_t) :: problem
        type(rm_layout_t) :: lay
        type(rm_motion_t) :: motion
        type(csc_t) :: shifted, mass
        real(dp), allocatable :: x(:), nodes(:, :)
        logical, allocatable :: massless(:)
        complex(dp) :: values(2)
        complex(dp), allocatable :: vectors(:, :)
        real(dp) :: residuals(2), s, eta, rate
        integer :: nr, i, st, clock(3)
        nr = 14; eta = 1.0e-3_dp
        if (command_argument_count() > 1) then
            call get_command_argument(2, arg); read (arg, *) nr
            call get_command_argument(3, arg); read (arg, *) r_major
            call get_command_argument(4, arg); read (arg, *) eta
        end if
        call system_clock(clock(1), clock(3))
        call flux_mesh_build([(real(i, dp)/nr, i=1, nr)], 8, 4096, 3, large_circle, fm, st)
        if (st /= 0) error stop 'mesh'
        call nn_build(fm, 3, 1, [r_major, 0.0_dp], 1.0_dp, r_major, 1.0_dp, field, st)
        if (st /= 0) error stop 'build'
        lay = rm_layout(field)
        problem%g_par = r_major/eta; problem%g_perp = 1.0e-9_dp
        problem%source => heating ! s0 = 0
        problem%closure%drive = 'V'
        allocate (x(lay%n), source=0.0_dp)
        call meridian_lagrange_nodes(field%fs, nodes)
        do i = 1, lay%n0
            s = ((nodes(1, i) - r_major)**2 + nodes(2, i)**2)/rq**2
            x(lay%iu + i) = rq**2/(2*r_major*q0)*log((1 + s)/(1 + 1/rq**2))
            x(lay%ij + i) = 2/(r_major*q0*(1 + s)**2)
        end do
        motion%shift = 2*exact/r_major
        call rm_pencil(field, problem, x, motion, shifted, mass, massless, st)
        if (st /= 0) error stop 'pencil'
        allocate (vectors(lay%n, size(values)))
        call shift_invert_spectrum(shifted, mass, massless, motion%shift, values, vectors, &
            residuals, st)
        if (st /= 0) error stop 'spectrum'
        call system_clock(clock(2))
        rate = maxval(real(values))*r_major
        print '(a, 2(2es13.5, 2x))', 'eigenvalues times R0', values*r_major
        print '(a, i0, a, f7.1, a, es13.6, a, es10.2, a, f6.1)', 'rings ', nr, ' R0 ', r_major, &
            ' rate ', rate, ' error ', rate/exact - 1, ' seconds ', &
            real(clock(2) - clock(1), dp)/clock(3)
        if (command_argument_count() > 1) return
        if (abs(rate/exact - 1) > 0.01_dp) error stop 'tearing growth rate'
    end subroutine

    subroutine check_fold()
        ! The tearing-unstable current profile of check_tearing, more peaked, held by its
        ! own loop voltage, in an error field u = eps r^2 cos(2 theta - phi) on the wall.
        ! The island state that starts from the axisymmetric one is unstable. It meets the
        ! state with the larger, saturated island at eps_c and vanishes there. Near eps_c
        ! its amplitude A at the resonance and its growth rate g obey
        !   (A_c - A)^2 ~ eps_c - eps,   g^2 ~ eps_c - eps.
        ! The nonlinear solutions alone give eps_c from A, the eigenvalues alone from g.
        real(dp), parameter :: q0 = 1.4_dp, rq = 0.5_dp, eta = 1.0e-3_dp
        real(dp), parameter :: level(5) = [1.0e-6_dp, 2.0e-6_dp, 4.4e-6_dp, 4.55e-6_dp, 4.62e-6_dp]
        integer, parameter :: nr = 8
        type(flux_mesh_t) :: fm
        type(free_b_field_t) :: field
        type(nc_problem_t) :: problem
        type(nc_report_t) :: report
        type(rm_layout_t) :: lay
        type(rm_motion_t) :: motion
        type(csc_t) :: shifted, mass
        real(dp), allocatable :: axisymmetric(:), wall(:), x(:), load(:), nodes(:, :)
        logical, allocatable :: massless(:), fixed(:)
        complex(dp) :: values(2)
        complex(dp), allocatable :: vectors(:, :)
        real(dp) :: residuals(2), s, r, th, rs, amplitude(5), rate(4:5), from_rate, from_shape
        integer :: i, k, st, at
        rs = rq*sqrt(2/q0 - 1)
        call flux_mesh_build(packed_rings(nr, rs), 8, 4096, 3, large_circle, fm, st)
        if (st /= 0) error stop 'mesh'
        call nn_build(fm, 3, 1, [r_major, 0.0_dp], 1.0_dp, r_major, 1.0_dp, field, st)
        if (st /= 0) error stop 'build'
        lay = rm_layout(field)
        ! Without g_perp the steady layer of a small island has no width.
        problem%g_par = r_major/eta; problem%g_perp = 1.0e-5_dp
        problem%source => heating ! s0 = 0
        problem%closure%drive = 'V'
        allocate (axisymmetric(lay%n), wall(lay%n), source=0.0_dp)
        allocate (vectors(lay%n, 2))
        call meridian_lagrange_nodes(field%fs, nodes)
        at = 1
        do i = 1, lay%n0
            r = hypot(nodes(1, i) - r_major, nodes(2, i))
            th = atan2(nodes(2, i), nodes(1, i) - r_major)
            s = (r/rq)**2
            axisymmetric(lay%iu + i) = rq**2/(2*r_major*q0)*log((1 + s)/(1 + 1/rq**2))
            axisymmetric(lay%ij + i) = 2/(r_major*q0*(1 + s)**2)
            wall(lay%iu + lay%n0 + i) = r**2*cos(2*th)
            wall(lay%iu + 2*lay%n0 + i) = r**2*sin(2*th)
            if (norm2(nodes(:, i) - [r_major + rs, 0.0_dp]) < &
                norm2(nodes(:, at) - [r_major + rs, 0.0_dp])) at = i
        end do
        fixed = rm_fixed(field)
        call rm_residual(field, problem, axisymmetric, load, st)
        if (st /= 0) error stop 'load'
        x = axisymmetric
        motion%shift = 1.5e-3_dp/r_major
        do k = 1, size(level)
            ! Rounding in the pressure, which is zero, must not keep Newton from converging.
            x(lay%ip + 1:lay%ip + lay%n0) = 1.0e-24_dp
            where (fixed) x = axisymmetric + level(k)*wall
            call rm_solve(field, problem, x, report, st, tol=1.0e-10_dp, load=load)
            if (st /= 0) error stop 'island state'
            if (report%newton_steps > 8) error stop 'Newton steps'
            amplitude(k) = x(lay%iu + lay%n0 + at)
            if (k < 4) cycle
            call rm_pencil(field, problem, x, motion, shifted, mass, massless, st)
            if (st /= 0) error stop 'pencil'
            call shift_invert_spectrum(shifted, mass, massless, motion%shift, values, vectors, &
                residuals, st)
            if (st /= 0) error stop 'spectrum'
            ! The other one shifts the phase of the island and stays unstable.
            rate(k) = minval(real(values))*r_major
            print '(a, es9.2, a, es12.4, a, 2es12.4)', 'error field', level(k), ' amplitude', &
                amplitude(k), ' growth rates', real(values)*r_major
        end do
        from_rate = level(5) + rate(5)**2*(level(5) - level(4))/(rate(4)**2 - rate(5)**2)
        from_shape = fold_of(level(3:5), amplitude(3:5))
        print '(a, 2es12.4)', 'end of the branch from the growth rate, from the amplitude', &
            from_rate, from_shape
        if (abs(from_rate/from_shape - 1) > 0.002_dp) error stop 'fold'
    end subroutine

    real(dp) function fold_of(e, a) result(ec)
        ! e = ec - c (ac - a)^2 through three points.
        real(dp), intent(in) :: e(3), a(3)
        real(dp) :: d1, d2, c, ac
        d1 = (e(2) - e(1))/(a(2) - a(1)); d2 = (e(3) - e(2))/(a(3) - a(2))
        c = -(d2 - d1)/(a(3) - a(1))
        ac = (a(1) + a(2))/2 + d1/(2*c)
        ec = e(3) + c*(ac - a(3))**2
    end function

    function packed_rings(nr, rs) result(u)
        ! Radii with the density 1 + 4 exp(-((r - rs)/0.12)^2).
        integer, intent(in) :: nr
        real(dp), intent(in) :: rs
        integer, parameter :: fine = 2000
        real(dp) :: u(nr), c(0:fine)
        integer :: i, k
        c(0) = 0
        do i = 1, fine
            c(i) = c(i - 1) + 1 + 4*exp(-(((i - 0.5_dp)/fine - rs)/0.12_dp)**2)
        end do
        do k = 1, nr
            u(k) = real(minloc(abs(c - k*c(fine)/nr), 1) - 1, dp)/fine
        end do
    end function

    subroutine check_advection()
        ! v = B x grad Phi/B^2 = (R/F)(Phi_Z, -Phi_R) in B = F/R e_phi. With
        ! x = R - R0, Phi = (1 - r^2) (x + 2 Z), p = 1 + x + Z/2 and the test
        ! function w = 1 - r^2, which vanishes on the wall, the weak row equals
        ! the integral of w (v.grad p + gamma p div v), taken here by the
        ! polar midpoint rule.
        real(dp), parameter :: gam = 5.0_dp/3
        integer, parameter :: nu = 2000, nt = 64
        type(flux_mesh_t) :: fm
        type(free_b_field_t) :: field
        type(nc_problem_t) :: problem
        type(rm_layout_t) :: lay
        type(rm_motion_t) :: motion
        type(csc_t) :: moving, mass, steady
        real(dp), allocatable :: x(:), y(:), w(:), nodes(:, :)
        logical, allocatable :: massless(:)
        real(dp) :: u, th, xx, z, s, pr, exact, got, store, exact_store, area
        integer :: i, j, st
        r_major = 3
        call flux_mesh_build([(real(i, dp)/6, i=1, 6)], 8, 4096, 3, large_circle, fm, st)
        if (st /= 0) error stop 'mesh'
        call nn_build(fm, 4, 0, [r_major, 0.0_dp], 1.0_dp, 2*r_major, 1.0_dp, field, st)
        if (st /= 0) error stop 'build'
        lay = rm_layout(field)
        problem%g_perp = 1.0e-3_dp; problem%source => heating; problem%closure%drive = 'V'
        call meridian_lagrange_nodes(field%fs, nodes)
        allocate (x(lay%n), y(lay%n), w(lay%n), source=0.0_dp)
        do i = 1, lay%n0
            xx = nodes(1, i) - r_major; z = nodes(2, i); s = 1 - xx**2 - z**2
            x(lay%ip + i) = 1 + xx + z/2
            y(lay%iphi + i) = s*(xx + 2*z)
            w(lay%ip + i) = s
        end do
        motion%gamma = gam
        call rm_pencil(field, problem, x, motion, moving, mass, massless, st)
        if (st /= 0) error stop 'pencil'
        call rm_jacobian(field, problem, x, steady, st)
        if (st /= 0) error stop 'jacobian'
        got = dot_product(w, csc_matvec(moving, y) - csc_matvec(steady, y))
        store = dot_product(w, csc_matvec(mass, w))
        exact = 0; exact_store = 0
        do i = 1, nu
            u = (i - 0.5_dp)/nu
            do j = 1, nt
                th = 2*acos(-1.0_dp)*j/nt
                xx = u*cos(th); z = u*sin(th); s = 1 - u*u; pr = 1 + xx + z/2
                area = (r_major + xx)*u*2*acos(-1.0_dp)/nt/nu
                associate (f_r => s - 2*xx*(xx + 2*z), f_z => 2*s - 2*z*(xx + 2*z), &
                        f => 2*r_major)
                    exact = exact + area*s*((r_major + xx)/f*(f_z - f_r/2) &
                        + gam*pr*2*f_z/f)
                end associate
                exact_store = exact_store + area*s*s
            end do
        end do
        print '(a, 2es20.12)', 'advection of p, exact ', got, exact
        print '(a, 2es20.12)', 'mass of p, exact      ', store, exact_store
        if (abs(got/exact - 1) > 1.0e-5_dp) error stop 'pressure advection'
        if (abs(store/exact_store - 1) > 1.0e-5_dp) error stop 'pressure mass'
    end subroutine

    subroutine large_circle(u, theta, x)
        real(dp), intent(in) :: u, theta
        real(dp), intent(out) :: x(2)
        x = [r_major + u*cos(theta), u*sin(theta)]
    end subroutine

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
