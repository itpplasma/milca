module milca_local_ballooning
    ! Ideal ballooning limit n -> infinity on one surface of a flux-coordinate
    ! equilibrium (docs/stability-flux-coordinates.md, local ballooning limit).
    ! With alpha = theta + lambda - iota zeta, B = grad psi x grad alpha and
    ! k = grad alpha + iota' zeta0 grad psi the growth rate maximizes
    !   gamma^2 = - int [ k^2 (B.grad X)^2/B^2 + D X^2 ] dl/B
    !             / int mu rho k^2 X^2/B^2 dl/B,
    !   D = 2 mu p'(psi) kappa.(B x k)/B^2,
    ! over X(zeta) that vanish at the ends of the field line. Compression and
    ! the parallel displacement are left out: they lower gamma and do not move
    ! the stability limit. A longer line can only raise gamma^2.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t
    use milca_ideal_flux_leaves, only: flux_jets_array, flux_ballooning_array
    implicit none
    private
    public :: ballooning_t, local_ballooning, surface_ballooning, resistive_ballooning
    public :: field_line_ballooning

    !> Largest gamma^2 (units: length of the chart, sqrt(mu rho) and B of the
    !> equilibrium), its discretization error estimate and field line. balance
    !> is gamma^2 with the curvature from grad(p + B^2/2) instead of (B.grad) B:
    !> its distance from gamma2 estimates the error of the equilibrium.
    type :: ballooning_t
        real(dp) :: gamma2 = -huge(1.0_dp), error = huge(1.0_dp)
        real(dp) :: balance = -huge(1.0_dp)
        real(dp) :: alpha = 0, zeta0 = 0
    end type ballooning_t

    abstract interface
        subroutine line_field_t(x, b, db)
            ! B and db(i, j) = dB_i/dx_j at the Cartesian point x
            import :: dp
            real(dp), intent(in) :: x(3)
            real(dp), intent(out) :: b(3), db(3, 3)
        end subroutine line_field_t
    end interface
contains
    subroutine local_ballooning(equilibrium, rho, alpha, zeta0, half, n, mu, r, status)
        ! Field line |zeta - zeta0| <= half with 2 n elements. Second-order
        ! elements on n and 2 n elements, extrapolated to zero width.
        class(flux_equilibrium_t), intent(in) :: equilibrium
        real(dp), intent(in) :: rho, alpha, zeta0, half, mu
        integer, intent(in) :: n
        type(ballooning_t), intent(out) :: r
        integer, intent(out) :: status
        real(dp), allocatable :: bend(:), drive(:, :), mass(:)
        real(dp) :: h
        integer :: i, bad, ok
        status = 1
        if (rho <= 0 .or. rho >= 1 .or. half <= 0 .or. n < 8 .or. mod(n, 2) /= 0) return
        ! Points at quarter widths of the coarse elements: nodes and midpoints
        ! of both meshes.
        h = half/n
        allocate(bend(0:4*n), drive(0:4*n, 2), mass(0:4*n))
        bad = 0
        !$omp parallel do private(ok) reduction(+:bad)
        do i = 0, 4*n
            call line_point(equilibrium, rho, alpha, zeta0, (i - 2*n)*h/2, mu, &
                bend(i), drive(i, :), mass(i), ok)
            bad = bad + ok
        end do
        !$omp end parallel do
        if (bad /= 0) return
        r = extrapolated(bend, drive, mass, h, n)
        r%alpha = alpha; r%zeta0 = zeta0
        status = 0
    end subroutine local_ballooning

    subroutine field_line_ballooning(field, start, gradp, wave, half, n, r, status)
        ! The same limit on a line of any field, so also inside an island and
        ! next to its separatrix. gradp = mu grad p and wave = k at the start
        ! point, both normal to B. half is the length int dl/B to each side.
        ! gamma2 is in units of 1/(mu rho). B.grad f = 0 and div B = 0 carry a
        ! gradient along the line by dk/dt = -(grad B).k with dx/dt = B, and
        ! p'(psi) = B.(grad p x k)/B^2 stays constant.
        procedure(line_field_t) :: field
        real(dp), intent(in) :: start(3), gradp(3), wave(3), half
        integer, intent(in) :: n
        type(ballooning_t), intent(out) :: r
        integer, intent(out) :: status
        integer, parameter :: substeps = 4
        real(dp) :: bend(0:4*n), drive(0:4*n, 2), mass(0:4*n), y(3, 3), b(3), db(3, 3), h, dt, pp
        integer :: i, j, side
        status = 1
        if (half <= 0 .or. n < 8 .or. mod(n, 2) /= 0) return
        call field(start, b, db)
        if (abs(dot_product(b, wave)) > 1e-8_dp*norm2(b)*norm2(wave)) return
        if (abs(dot_product(b, gradp)) > 1e-8_dp*norm2(b)*norm2(gradp)) return
        pp = dot_product(b, cross(gradp, wave))/dot_product(b, b)
        h = half/n
        do side = -1, 1, 2
            y = reshape([start, wave, gradp], [3, 3])
            dt = side*h/(2*substeps)
            call weights(2*n)
            do i = 1, 2*n
                do j = 1, substeps
                    call advance()
                end do
                call weights(2*n + side*i)
            end do
        end do
        if (.not. all(abs(drive) < huge(1.0_dp)) .or. .not. all(mass > 0)) return
        r = extrapolated(bend, drive, mass, h, n)
        status = 0
    contains
        subroutine weights(at)
            integer, intent(in) :: at
            real(dp) :: bb, curvature(3)
            call field(y(:, 1), b, db)
            bb = dot_product(b, b)
            mass(at) = dot_product(y(:, 2), y(:, 2))/bb
            bend(at) = mass(at)
            curvature = matmul(db, b)/bb
            drive(at, 1) = -2*pp*dot_product(curvature, cross(b, y(:, 2)))/bb
            curvature = (y(:, 3) + matmul(b, db))/bb
            drive(at, 2) = -2*pp*dot_product(curvature, cross(b, y(:, 2)))/bb
        end subroutine weights

        subroutine advance()
            real(dp) :: k1(3, 3), k2(3, 3), k3(3, 3), k4(3, 3)
            k1 = slope(y)
            k2 = slope(y + dt/2*k1)
            k3 = slope(y + dt/2*k2)
            k4 = slope(y + dt*k3)
            y = y + dt/6*(k1 + 2*k2 + 2*k3 + k4)
        end subroutine advance

        function slope(z) result(dz)
            real(dp), intent(in) :: z(3, 3)
            real(dp) :: dz(3, 3)
            call field(z(:, 1), dz(:, 1), db)
            dz(:, 2:3) = -matmul(transpose(db), z(:, 2:3))
        end function slope
    end subroutine field_line_ballooning

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function cross

    function extrapolated(bend, drive, mass, h, n) result(r)
        integer, intent(in) :: n
        real(dp), intent(in) :: bend(0:4*n), drive(0:4*n, 2), mass(0:4*n), h
        type(ballooning_t) :: r
        real(dp) :: fine(2), coarse(2), value(2)
        integer :: k
        do k = 1, 2
            call largest_eigenvalue(bend(1::2), drive(2:4*n - 2:2, k), &
                mass(2:4*n - 2:2), h, fine(k))
            call largest_eigenvalue(bend(2::4), drive(4:4*n - 4:4, k), &
                mass(4:4*n - 4:4), 2*h, coarse(k))
        end do
        value = (4*fine - coarse)/3
        r%gamma2 = value(1)
        r%error = abs(fine(1) - coarse(1))/3
        r%balance = value(2)
    end function extrapolated

    subroutine surface_ballooning(equilibrium, rho, nfp, nalpha, nzeta0, half, n, mu, &
            r, status)
        ! Largest value over alpha in [0, 2 pi) and zeta0 in one field period,
        ! which cover all field lines and wave vectors of the surface.
        class(flux_equilibrium_t), intent(in) :: equilibrium
        integer, intent(in) :: nfp, nalpha, nzeta0, n
        real(dp), intent(in) :: rho, half, mu
        type(ballooning_t), intent(out) :: r
        integer, intent(out) :: status
        real(dp), parameter :: twopi = 2*acos(-1.0_dp)
        type(ballooning_t) :: one
        integer :: i, j
        status = 1
        if (nfp < 1 .or. nalpha < 1 .or. nzeta0 < 1) return
        do j = 0, nzeta0 - 1
            do i = 0, nalpha - 1
                call local_ballooning(equilibrium, rho, twopi*i/nalpha, &
                    twopi*j/(nfp*nzeta0), half, n, mu, one, status)
                if (status /= 0) return
                if (one%gamma2 > r%gamma2) r = one
            end do
        end do
    end subroutine surface_ballooning

    subroutine resistive_ballooning(equilibrium, rho, alpha, zeta0, half, n, mu, wave, &
            eta, viscosity, gamma, error, status)
        ! Growth rate at finite wave number for resistivity eta (over mu) and
        ! kinematic viscosity, both in the units of the equilibrium. The mode
        ! is exp(i wave alpha), wave = n/iota, so its wave vector is wave k:
        !   B.grad(k^2/(B^2 (1 + eta wave^2 k^2/gamma)) B.grad X) - D X
        !     = mu rho k^2/B^2 gamma (gamma + viscosity wave^2 k^2) X.
        ! The left side falls and the right side rises with gamma, so one root
        ! gamma > 0 remains, found by bisection. gamma = 0: no growth.
        class(flux_equilibrium_t), intent(in) :: equilibrium
        real(dp), intent(in) :: rho, alpha, zeta0, half, mu, wave, eta, viscosity
        integer, intent(in) :: n
        real(dp), intent(out) :: gamma, error
        integer, intent(out) :: status
        real(dp), allocatable :: bend(:), drive(:, :), mass(:), k2(:)
        real(dp) :: h, fine, coarse
        integer :: i, bad, ok
        status = 1; gamma = 0; error = 0
        if (rho <= 0 .or. rho >= 1 .or. half <= 0 .or. n < 8 .or. mod(n, 2) /= 0) return
        if (eta < 0 .or. viscosity < 0) return
        h = half/n
        allocate(bend(0:4*n), drive(0:4*n, 2), mass(0:4*n), k2(0:4*n))
        bad = 0
        !$omp parallel do private(ok) reduction(+:bad)
        do i = 0, 4*n
            call line_point(equilibrium, rho, alpha, zeta0, (i - 2*n)*h/2, mu, &
                bend(i), drive(i, :), mass(i), ok, k2(i))
            bad = bad + ok
        end do
        !$omp end parallel do
        if (bad /= 0) return
        k2 = wave**2*k2
        call root(2, h, fine)
        call root(4, 2*h, coarse)
        gamma = (4*fine - coarse)/3
        error = abs(fine - coarse)/3
        status = 0
    contains
        subroutine root(step, width, value)
            integer, intent(in) :: step
            real(dp), intent(in) :: width
            real(dp), intent(out) :: value
            real(dp) :: lo, hi, mid
            integer :: it
            lo = 0
            hi = sqrt(max(0.0_dp, maxval(drive(step:4*n - step:step, 1) &
                /mass(step:4*n - step:step))))
            do it = 1, 60
                mid = (lo + hi)/2
                if (mid <= 0) exit
                if (positive(bend(step/2:4*n - step/2:step) &
                    /(1 + eta*k2(step/2:4*n - step/2:step)/mid), &
                    drive(step:4*n - step:step, 1) - mass(step:4*n - step:step)*mid &
                    *(mid + viscosity*k2(step:4*n - step:step)), width)) then
                    lo = mid
                else
                    hi = mid
                end if
            end do
            ! lo = 0: every tried gamma lies above the root, so nothing grows.
            value = merge((lo + hi)/2, 0.0_dp, lo > 0)
        end subroutine root
    end subroutine resistive_ballooning

    pure logical function positive(bend, drive, h)
        ! Whether (bend X')' + drive X with X = 0 at both ends has an
        ! eigenvalue above zero.
        real(dp), intent(in) :: bend(:), drive(:), h
        real(dp) :: pivot
        integer :: i
        positive = .true.
        pivot = drive(1) - (bend(1) + bend(2))/h**2
        do i = 2, size(drive)
            if (pivot >= 0) return
            pivot = drive(i) - (bend(i) + bend(i + 1))/h**2 - (bend(i)/h**2)**2/pivot
        end do
        positive = pivot >= 0
    end function positive

    subroutine line_point(equilibrium, rho, alpha, zeta0, s, mu, bend, drive, mass, status, &
            wave2)
        ! Weights per d zeta at zeta = zeta0 + s: bending, -drive, inertia, and k^2.
        class(flux_equilibrium_t), intent(in) :: equilibrium
        real(dp), intent(in) :: rho, alpha, zeta0, s, mu
        real(dp), intent(out) :: bend, drive(2), mass
        integer, intent(out) :: status
        real(dp), intent(out), optional :: wave2
        type(flux_point_t) :: e
        real(dp) :: theta, zeta, step, jac, b(3), g(3, 3), q(3), t(12, 12), bz, bb, &
            k(0:2), d(0:1), f(0:1), k2
        integer :: it
        status = 1
        bend = 0; drive = 0; mass = 0
        zeta = zeta0 + s
        call equilibrium%evaluate(rho, alpha, zeta, e)
        theta = alpha + e%iota*zeta
        do it = 1, 30
            call equilibrium%evaluate(rho, theta, zeta, e)
            step = (theta + e%lam0(1) - e%iota*zeta - alpha)/(1 + e%lam(1))
            theta = theta - step
            if (abs(step) < 1e-12_dp*(1 + abs(theta))) exit
        end do
        if (it > 30) return
        call equilibrium%evaluate(rho, theta, zeta, e)
        call flux_jets_array(e%xu, e%xuu, e%psi1, e%psi2, e%iota, e%iota1, e%pp, e%lam, &
            jac, b, g, q, t)
        call flux_ballooning_array(e%xu, e%psi1, e%iota, e%iota1, mu*e%pp, e%lam0(2), &
            e%lam(1), e%lam(2), b, g, bz, bb, k, d, f)
        ! grad alpha itself carries -iota' zeta grad psi, so s and not zeta enters.
        k2 = k(0) + s*(k(1) + s*k(2))
        if (present(wave2)) wave2 = k2
        bend = abs(bz)*k2/bb
        drive = -[d(0) + s*d(1), f(0) + s*f(1)]/abs(bz)
        mass = mu*e%density*k2/(bb*abs(bz))
        status = 0
    end subroutine line_point

    pure subroutine largest_eigenvalue(bend, drive, mass, h, value)
        ! (bend X')' + drive X = value mass X, X = 0 at both ends; bend at the
        ! element midpoints, the rest at the inner nodes. Bisection with the
        ! Sturm count of the symmetrized tridiagonal matrix.
        real(dp), intent(in) :: bend(:), drive(:), mass(:), h
        real(dp), intent(out) :: value
        real(dp) :: diag(size(drive)), off2(size(drive)), lo, hi, mid, pivot
        integer :: m, i, it
        logical :: above
        m = size(drive)
        diag = (drive - (bend(1:m) + bend(2:m + 1))/h**2)/mass
        off2(1) = 0
        off2(2:) = (bend(2:m)/h**2)**2/(mass(1:m - 1)*mass(2:m))
        lo = maxval(diag)
        hi = maxval(drive/mass)
        do it = 1, 200
            mid = (lo + hi)/2
            if (hi - lo <= 1e-13_dp*max(abs(lo), abs(hi)) .or. mid == lo .or. mid == hi) exit
            above = .false.
            pivot = 1
            do i = 1, m
                pivot = diag(i) - mid - off2(i)/pivot
                if (pivot >= 0) then
                    above = .true.
                    exit
                end if
            end do
            if (above) then
                lo = mid
            else
                hi = mid
            end if
        end do
        value = (lo + hi)/2
    end subroutine largest_eigenvalue
end module milca_local_ballooning
