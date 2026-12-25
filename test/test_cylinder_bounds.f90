program test_cylinder_bounds
    ! Proven bounds of the growth of a screw pinch against an exact eigenvalue and against
    ! the finite-element solver (docs/stability-flux-coordinates.md, "Bounds in the
    ! cylinder").
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortsparse, only: csc_z_t, fortsparse_status_t, FORTSPARSE_OK
    use fortnum_eigen, only: eigen_options_t, EIGEN_OK, EIGEN_NEAREST
    use milca_ideal_cylinder, only: cylinder_space_t, cylinder_space_init, cylinder_assemble
    use milca_s0_spectrum, only: s0_pencil_t, s0_report_t, s0_prepare, s0_solve
    use milca_cylinder_bounds, only: screw_pinch_t, screw_pinch_bounds
    implicit none
    type(screw_pinch_t) :: pinch
    call uniform_pitch()
    call against_elements(0, [1.0_dp, 0.0_dp], 1.5_dp, bz=[0.3_dp, 0.05_dp])
    call against_elements(1, [1.0_dp, 0.0_dp], -0.55_dp)
    call against_elements(-2, [1.0_dp, 0.0_dp], 1.1_dp)
    call against_elements(1, [1.0_dp, -0.4_dp], -0.4_dp)
    ! Plasma in vacuum, to an ideal wall and to infinity
    call against_elements(2, [1.0_dp, 0.0_dp], -1.1_dp, 1.3_dp)
    call against_elements(1, [1.0_dp, -0.4_dp], -0.3_dp, 2.0_dp)
    call against_elements(2, [1.0_dp, 0.0_dp], -1.1_dp, 0.0_dp)
    call against_elements(-1, [1.0_dp, 0.0_dp], 0.4_dp, 0.0_dp)
    call against_elements(0, [1.0_dp, 0.0_dp], 1.5_dp, 1.3_dp, [0.3_dp, 0.05_dp])
    call against_elements(0, [1.0_dp, 0.0_dp], 1.5_dp, 0.0_dp, [0.3_dp, 0.05_dp])
    call stable()
    print '(a)', 'PASS bounds in the cylinder'
contains
    subroutine uniform_pitch()
        ! B = r e_theta + B_z e_z with uniform B_z, div xi = 0, wall at r = 1. With
        ! F = m + k B_z, A = F^2 - omega^2 and C = 2 F the displacement obeys
        !     A xi = -grad Pi + i C e_z x xi,   Pi = J_m(q r),   q^2 = k^2 (C^2/A^2 - 1),
        ! and xi_r(1) = 0 is  A q J_m'(q) + C m J_m(q) = 0. The first root q grows fastest.
        integer, parameter :: m(4) = [1, 2, -3, 0]
        real(dp), parameter :: k(4) = [0.5_dp, -1.0_dp, 0.7_dp, 1.0_dp], &
            bz(4) = [-1.6_dp, 1.8_dp, 4.1_dp, 0.3_dp]
        real(dp) :: f, q, exact, lower, upper, left, right
        integer :: i, status
        do i = 1, 4
            f = m(i) + k(i)*bz(i)
            q = 0.1_dp; left = condition(m(i), k(i), f, q)
            do
                right = condition(m(i), k(i), f, q + 0.01_dp)
                if (left*right < 0) exit
                q = q + 0.01_dp; left = right
            end do
            q = root(m(i), k(i), f, q, q + 0.01_dp)
            exact = f**2 - 2*abs(f*k(i))/sqrt(k(i)**2 + q**2)
            pinch = screw_pinch_t(b=[1.0_dp], bz=[bz(i)], edge_pressure=0.1_dp, &
                incompressible=.true., m=m(i), k=k(i))
            call screw_pinch_bounds(pinch, lower, upper, status)
            print '(a,i3,a,3es22.14,es10.2)', 'm', m(i), ': bounds and exact', lower, upper, exact, &
                (upper - lower)/abs(exact)
            if (status /= 0) error stop 'no bounds'
            if (lower > exact*(1 - 1e-13_dp) .or. upper < exact*(1 + 1e-13_dp)) &
                error stop 'the exact eigenvalue lies outside'
            if (upper - lower > 5e-6_dp*abs(exact)) error stop 'wide bounds'
        end do
    end subroutine uniform_pitch

    pure real(dp) function condition(m, k, f, q)
        integer, intent(in) :: m
        real(dp), intent(in) :: k, f, q
        integer :: n
        n = abs(m)
        condition = f*abs(k)/sqrt(k**2 + q**2)*q*(bessel_jn(n - 1, q) - bessel_jn(n + 1, q)) &
            + 2*abs(f)*m*bessel_jn(n, q)
    end function condition

    pure real(dp) function root(m, k, f, left, right)
        integer, intent(in) :: m
        real(dp), intent(in) :: k, f, left, right
        real(dp) :: x0, x1
        integer :: it
        x0 = left; x1 = right
        do it = 1, 60
            root = (x0 + x1)/2
            if (condition(m, k, f, x0)*condition(m, k, f, root) <= 0) then
                x1 = root
            else
                x0 = root
            end if
        end do
    end function root

    subroutine against_elements(m, b, k, wall, bz)
        ! Compressible plasma with a sheared field. The elements give a value above the
        ! exact one, up to rounding.
        integer, intent(in) :: m
        real(dp), intent(in) :: b(:), k
        real(dp), intent(in), optional :: wall, bz(:)
        type(cylinder_space_t) :: space
        type(csc_z_t) :: stiffness, mass
        type(fortsparse_status_t) :: ok
        type(s0_pencil_t) :: pencil
        type(s0_report_t) :: report
        type(eigen_options_t) :: options
        complex(dp), allocatable :: start(:), vectors(:, :), omega2(:)
        real(dp), allocatable :: residuals(:)
        real(dp) :: lower, upper, value
        integer :: status, i
        pinch = screw_pinch_t(b=b, bz=[1.5_dp, 0.25_dp], edge_pressure=0.05_dp, m=m, k=k)
        if (present(bz)) pinch%bz = bz
        if (present(wall)) then
            pinch%free = .true.; pinch%wall = wall; pinch%edge_pressure = 0
        end if
        call screw_pinch_bounds(pinch, lower, upper, status)
        if (status /= 0) error stop 'no bounds with shear'
        call cylinder_space_init(space, [(i/64.0_dp, i=0, 64)], 3, m, k, status, wall)
        if (status /= 0) error stop 'space'
        call cylinder_assemble(space, sheared, pinch%gam, 1.0_dp, stiffness, mass, ok)
        if (ok%code /= FORTSPARSE_OK) error stop 'assembly'
        call s0_prepare(pencil, stiffness, mass, cmplx(1.05_dp*lower, 0, dp), report)
        allocate (start(space%ndof), vectors(space%ndof, 1), omega2(1), residuals(1))
        start = [(cmplx(sin(1.3_dp*i), cos(0.7_dp*i), dp), i=1, space%ndof)]
        options%max_basis = 20; options%max_restarts = 40; options%which = EIGEN_NEAREST
        call s0_solve(pencil, start, 1e-12_dp, options, omega2, vectors, residuals, report)
        if (report%status /= EIGEN_OK) error stop 'eigenvalue'
        value = real(omega2(1))
        print '(a,i3,a,3es22.14,es10.2)', 'm', m, ': bounds and elements', lower, upper, value, &
            (upper - lower)/abs(value)
        if (value < lower .or. value > upper + 1e-8_dp*abs(value)) error stop 'elements outside'
        if (upper - lower > 5e-6_dp*abs(value)) error stop 'wide bounds with shear'
    end subroutine against_elements

    pure subroutine sheared(r, bt, btp, bz, bzp, p, pp, rho)
        real(dp), intent(in) :: r
        real(dp), intent(out) :: bt, btp, bz, bzp, p, pp, rho
        real(dp) :: b, slope
        b = pinch%b(1) + pinch%b(2)*r**2; slope = 2*pinch%b(2)*r
        bt = r*b; btp = b + r*slope
        bz = pinch%bz(1) + pinch%bz(2)*r**2; bzp = 2*pinch%bz(2)*r
        pp = -bz*bzp - (bt/r + btp)*bt
        p = pinch%edge_pressure + drop(1.0_dp) - drop(r)
        rho = 1
    end subroutine sheared

    pure real(dp) function drop(r)
        ! B_z^2/2 + int (B_theta/r) d(r B_theta)/dr dr
        real(dp), intent(in) :: r
        associate (c => pinch%b)
            drop = (pinch%bz(1) + pinch%bz(2)*r**2)**2/2 + c(1)**2*r**2 + 1.5_dp*c(1)*c(2)*r**4 &
                + 2*c(2)**2*r**6/3
        end associate
    end function drop

    subroutine stable()
        real(dp) :: lower, upper
        integer :: status
        pinch = screw_pinch_t(b=[0.1_dp], bz=[1.0_dp], m=1, k=1.0_dp)
        call screw_pinch_bounds(pinch, lower, upper, status)
        if (status /= 2) error stop 'growth of a stable pinch'
    end subroutine stable
end program test_cylinder_bounds
