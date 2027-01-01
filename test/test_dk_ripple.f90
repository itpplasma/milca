!> Effective ripple from drift kinetics (docs/drift-kinetics.md, "Effective ripple") in a field with
!! toroidal, helical and mirror harmonics:
!!   differences  derivatives of the limit in b, q, I/G and kappa against differences of solved limits,
!!   field_line   eps_eff^(3/2) and its derivatives in the harmonics of |B| against the integral along a
!!                field line, milca_wells_ripple. Further arguments: points per angle, Legendre
!!                polynomials, factor on the collisionalities, field lines, levels per panel.
program test_dk_ripple
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_boozer_file, only: boozer_surface_t, boozer_point_t, boozer_point
    use milca_dk_ambipolar, only: ambipolar_surface_t
    use milca_dk_ripple, only: ripple_limit, ripple_factor, RIPPLE_OK
    use milca_dk_surface_adjoint, only: surface_gradient_t
    use milca_wells_ripple, only: wells_eps_eff
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), b0 = 2, g0 = 6, i0 = 0.1_dp, iota0 = 0.8723_dp, &
        r0 = 3, minor = 0.5_dp, s0 = 0.5_dp
    integer, parameter :: count_ = 4, nper = 4, m(count_) = [0, 1, 1, 0], n(count_) = [0, 0, 1, 1]
    real(dp), parameter :: bmn(count_) = [1.0_dp, -0.08_dp, -0.06_dp, 0.03_dp]
    character(20) :: which, arg
    integer :: points = 27, legendre = 200, lines = 4, levels = 16
    real(dp) :: scale = 1
    call get_command_argument(1, which)
    if (command_argument_count() > 1) then
        call get_command_argument(2, arg); read (arg, *) points
        call get_command_argument(3, arg); read (arg, *) legendre
    end if
    if (command_argument_count() > 3) then
        call get_command_argument(4, arg); read (arg, *) scale
        call get_command_argument(5, arg); read (arg, *) lines
        call get_command_argument(6, arg); read (arg, *) levels
    end if
    select case (which)
    case ('differences'); call differences()
    case ('field_line'); call field_line()
    case default; error stop 'unknown case'
    end select
contains
    function wave(k, points) result(c)
        integer, intent(in) :: k, points
        real(dp) :: c(points, points)
        integer :: i, j
        do j = 1, points
            do i = 1, points
                c(i, j) = cos(2*pi*(m(k)*(i - 1) - n(k)*(j - 1))/points)
            end do
        end do
    end function wave

    function kinetic_surface(points, legendre) result(s)
        integer, intent(in) :: points, legendre
        type(ambipolar_surface_t) :: s
        integer :: k
        allocate (s%b(points, points), source=0.0_dp)
        do k = 1, count_
            s%b = s%b + bmn(k)*wave(k, points)
        end do
        s%nper = nper; s%q = 1/iota0; s%i_over_g = i0/g0
        s%kappa = iota0*b0/(g0 + iota0*i0); s%n_leg = legendre
    end function kinetic_surface

    subroutine differences()
        type(ambipolar_surface_t) :: s, c
        type(surface_gradient_t) :: g
        real(dp), parameter :: step = 1.0e-3_dp
        real(dp) :: nu(3), products(3), limit, v(-2:2), d, exact, size_, worst
        integer :: i, k, st
        s = kinetic_surface(9, 24)
        nu = s%kappa*[0.1_dp, 0.03_dp, 0.01_dp]
        call ripple_limit(s, nu, products, limit, st, g)
        if (st /= RIPPLE_OK) error stop 'limit'
        worst = 0
        do i = 1, 5
            size_ = merge(s%kappa, merge(0.1_dp, 1.0_dp, i < 4), i == 5)
            do k = -2, 2
                c = s
                associate (h => k*step*size_)
                    select case (i)
                    case (1); c%b = c%b + h*wave(3, 9); exact = sum(g%b*wave(3, 9))
                    case (2); c%b(4, 3) = c%b(4, 3) + h; exact = g%b(4, 3)
                    case (3); c%i_over_g = c%i_over_g + h; exact = g%i_over_g
                    case (4); c%q = c%q + h; exact = g%q
                    case (5); c%kappa = c%kappa + h; exact = g%kappa
                    end select
                end associate
                call ripple_limit(c, nu, products, v(k), st)
                if (st /= RIPPLE_OK) error stop 'changed limit'
            end do
            d = (8*(v(1) - v(-1)) - (v(2) - v(-2)))/(12*step*size_)
            print '(a, i2, 2es18.9, es10.1)', 'input ', i, exact, d, exact/d - 1
            worst = max(worst, abs(exact/d - 1))
        end do
        ! Truncation (step/scale)^4 and rounding 1e-12/step of the solved values
        if (.not. worst < 1.0e-7_dp) error stop 'derivatives'
    end subroutine differences

    subroutine field_line()
        type(ambipolar_surface_t) :: s
        type(surface_gradient_t) :: g
        real(dp) :: nu(3), products(3), limit, factor, line, up, down, d(2), h
        logical :: good
        integer :: k, st
        s = kinetic_surface(points, legendre)
        nu = scale*s%kappa*[3.0e-3_dp, 1.0e-3_dp, 3.0e-4_dp]
        factor = ripple_factor(r0, g0, iota0, average_gradient())
        call ripple_limit(s, nu, products, limit, st, g)
        if (st /= RIPPLE_OK) error stop 'limit'
        line = along_line(bmn)
        print '(a, 3es12.4)', 'eps_eff^(3/2) at three collisionalities ', factor*products
        print '(a, 2es12.4, f8.4)', 'eps_eff^(3/2), its value along the line, ratio ', factor*limit, &
            line, factor*limit/line
        ! Quadratic in nu^(1/2). Three times lower collisionalities move the value by 1 % and the
        ! derivatives by up to 17 %, more levels on the line by 1 % and 6 %
        good = abs(factor*limit/line - 1) < 0.08_dp
        do k = 2, count_
            h = 0.1_dp*bmn(k)
            up = along_line(bmn + h*unit(k)); down = along_line(bmn - h*unit(k))
            d = [factor*sum(g%b*wave(k, points)), (up - down)/(2*h)]
            print '(a, 2i3, 2es12.4, f8.4)', 'derivative in the harmonic ', m(k), n(k), d, d(1)/d(2)
            good = good .and. abs(d(1)/d(2) - 1) < 0.25_dp
        end do
        if (.not. good) error stop 'field line'
    end subroutine field_line

    pure function unit(k) result(u)
        integer, intent(in) :: k
        real(dp) :: u(count_)
        u = 0; u(k) = 1
    end function unit

    real(dp) function along_line(c) result(mean)
        real(dp), intent(in) :: c(:)
        real(dp) :: one
        integer :: k, st
        mean = 0
        do k = 1, lines
            call wells_eps_eff(boozer(c), r0, b0, 2*pi/nper*(k - 0.5_dp)/lines, 40, 8, levels, 32, one, st)
            if (st /= 0) error stop 'field line'
            mean = mean + one/lines
        end do
    end function along_line

    real(dp) function average_gradient() result(mean)
        !! <|grad psi|> [T m]
        type(boozer_surface_t) :: surf
        type(boozer_point_t) :: x
        real(dp) :: volume
        integer :: i, j
        surf = boozer(bmn)
        mean = 0; volume = 0
        do j = 0, 31
            do i = 0, 31
                x = boozer_point(surf, 2*pi*i/32, 2*pi/nper*j/32)
                mean = mean + abs(surf%psi_prime)*x%grad_s/x%bmod**2; volume = volume + 1/x%bmod**2
            end do
        end do
        mean = mean/volume
    end function average_gradient

    function boozer(c) result(surf)
        real(dp), intent(in) :: c(:)
        type(boozer_surface_t) :: surf
        real(dp) :: zero(count_)
        zero = 0
        surf%s = s0; surf%iota = iota0; surf%g_cov = g0; surf%i_cov = i0
        surf%psi_prime = 0.25_dp; surf%nper = 1; surf%chart = 1
        surf%m = m; surf%n = nper*n; surf%bmn = b0*c
        surf%rmn = zero; surf%zmn = zero; surf%vmn = zero; surf%rmn_s = zero; surf%zmn_s = zero
        surf%vmn_s = zero; surf%bmn_s = zero; surf%rma = zero; surf%zma = zero; surf%vma = zero
        surf%bma = zero; surf%rma_s = zero; surf%zma_s = zero; surf%vma_s = zero; surf%bma_s = zero
        surf%rmn(1) = r0; surf%rmn(2) = minor*sqrt(s0); surf%zmn(2) = minor*sqrt(s0)
        surf%rmn_s(2) = minor/(2*sqrt(s0)); surf%zmn_s(2) = minor/(2*sqrt(s0))
    end function boozer
end program test_dk_ripple
