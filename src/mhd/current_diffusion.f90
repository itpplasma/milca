module milca_current_diffusion
    !! Diffusion of the current on nested flux surfaces of fixed shape and toroidal flux
    !! (docs/current-diffusion.md). With psi the toroidal flux over 2 pi, I and G the averages of the
    !! covariant components of B along theta and zeta, and <.> the average over a surface,
    !!     d iota/dt = d/dpsi [eta/mu0 (G dI/dpsi - I dG/dpsi) - eta <J_d.B> V'/(4 pi^2)],
    !!     I = dpsi/drho (S11 iota + S12),
    !! J_d the current that is driven without a loop voltage. The shape and G stay those of the start.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t
    use milca_ideal_flux_gradient, only: flux_gradient_t
    implicit none
    private
    public :: current_diffusion_t, current_diffusion_build, current_diffusion_steps, current_diffusion_enclosed
    public :: current_diffusion_gradient_t, current_diffusion_gradient

    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4.0e-7_dp*pi

    !> Cells of equal size in s, the normalised toroidal flux. The state is iota at their centres.
    type :: current_diffusion_t
        real(dp), allocatable :: s(:), iota(:)
        !> I = slope iota + offset at the centres [T m], d iota/dt = matrix iota + source [1/s]
        real(dp), allocatable :: slope(:), offset(:), matrix(:, :), source(:)
        !> Enclosed current [A] at the edge if held, otherwise the loop voltage is
        logical :: current_held = .true.
        real(dp) :: edge_current = 0
        !> Data of the build that its derivatives need: G at the centres and faces, V'/(4 pi^2),
        !> resistivity and driven average at the faces, d psi/ds
        real(dp), allocatable :: g(:), faces(:), volume(:), resistivity(:), driven(:)
        real(dp) :: psi_s = 0
    end type current_diffusion_t

    !> Derivatives of a function of the final iota
    type :: current_diffusion_gradient_t
        !> in iota of the start at fixed edge current, resistivity and driven average at the faces
        real(dp), allocatable :: start(:), resistivity(:), driven(:)
        real(dp) :: voltage = 0
        !> in the equilibrium that sets start, edge current and averages, for vmec_flux_pullback
        type(flux_gradient_t) :: equilibrium
    end type current_diffusion_gradient_t

    integer, parameter :: angles = 64
    !> Stage of the L-stable method of order 2
    real(dp), parameter :: stage = 1 - sqrt(0.5_dp)

    interface
        subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
            import :: dp
            integer, intent(in) :: n, nrhs, lda, ldb
            real(dp), intent(inout) :: a(lda, *), b(ldb, *)
            integer, intent(out) :: ipiv(*), info
        end subroutine dgesv
    end interface
contains
    subroutine current_diffusion_build(eq, nfp, unit, resistivity, driven, voltage, held, self, status)
        !! eq: magnetic field in units of unit [T], lengths in m. resistivity [Ohm m] and driven, the
        !! average <J_d.B> [T A/m^2], at the faces s = 0, 1/n, ..., 1. held: keep the enclosed
        !! current of the start, otherwise the edge has the loop voltage [V] along zeta.
        class(flux_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: nfp
        real(dp), intent(in) :: unit, resistivity(0:), driven(0:), voltage
        logical, intent(in) :: held
        type(current_diffusion_t), intent(out) :: self
        integer, intent(out) :: status
        real(dp), allocatable :: g(:), faces(:), volume(:), flow(:, :), current(:, :)
        real(dp) :: unused(2), psi_s, h, edge(3), g_s
        integer :: n, k
        n = ubound(resistivity, 1); h = 1.0_dp/n
        status = 1
        if (n < 4 .or. size(driven) /= n + 1) return
        allocate (self%iota(n), self%slope(n), self%offset(n), self%source(n), self%matrix(n, n))
        allocate (g(n), faces(0:n), volume(0:n), flow(0:n, 0:n), current(n, 0:n))
        self%s = [((k - 0.5_dp)*h, k=1, n)]
        !$omp parallel do default(shared) private(unused)
        do k = 1, n
            call average(eq, nfp, unit, self%s(k), self%iota(k), self%slope(k), self%offset(k), g(k), unused(1))
        end do
        !$omp end parallel do
        !$omp parallel do default(shared) private(unused)
        do k = 0, n
            ! The averages have no limit in this chart on the axis itself.
            call average(eq, nfp, unit, max(k*h, 1.0e-6_dp*h), unused(1), unused(2), unused(2), faces(k), volume(k))
        end do
        !$omp end parallel do
        psi_s = toroidal_flux(eq, unit)
        self%current_held = held
        ! Columns 1 to n: factors of iota, column 0: constant part
        current = 0
        do k = 1, n
            current(k, k) = self%slope(k); current(k, 0) = self%offset(k)
        end do
        flow = 0
        ! I = 0 on the axis, parabola through the next two centres
        flow(0, :) = faces(0)*(3*current(1, :) - current(2, :)/3)/h
        do k = 1, n - 1
            flow(k, :) = faces(k)*(current(k + 1, :) - current(k, :))/h &
                - (g(k + 1) - g(k))/h*(current(k + 1, :) + current(k, :))/2
        end do
        edge = [8.0_dp/3, -3.0_dp, 1.0_dp/3]/h
        self%edge_current = dot_product([-1.0_dp, 3.0_dp]/2, &
            self%slope(n - 1:)*self%iota(n - 1:) + self%offset(n - 1:))
        g_s = (faces(n) - g(n))*2/h
        flow(n, :) = faces(n)*(edge(2)*current(n, :) + edge(3)*current(n - 1, :))
        flow(n, 0) = flow(n, 0) + (faces(n)*edge(1) - g_s)*self%edge_current
        do k = 0, n
            flow(k, :) = resistivity(k)*flow(k, :)/(mu0*psi_s)
            flow(k, 0) = flow(k, 0) - resistivity(k)*driven(k)*volume(k)
        end do
        if (.not. held) then
            flow(n, :) = 0; flow(n, 0) = voltage/(2*pi)
        end if
        self%g = g; self%psi_s = psi_s
        allocate (self%faces, source=faces)
        allocate (self%volume, source=volume)
        allocate (self%resistivity, source=resistivity)
        allocate (self%driven, source=driven)
        do k = 1, n
            self%matrix(k, :) = (flow(k, 1:) - flow(k - 1, 1:))/(h*psi_s)
            self%source(k) = (flow(k, 0) - flow(k - 1, 0))/(h*psi_s)
        end do
        status = 0
    end subroutine current_diffusion_build

    subroutine current_diffusion_steps(self, duration, steps, status)
        !! L-stable method of order 2 with two implicit stages
        type(current_diffusion_t), intent(inout) :: self
        real(dp), intent(in) :: duration
        integer, intent(in) :: steps
        integer, intent(out) :: status
        real(dp), allocatable :: inverse(:, :), first(:)
        real(dp) :: dt
        integer :: k
        dt = duration/steps
        call stage_inverse(self, dt, inverse, status)
        if (status /= 0) return
        do k = 1, steps
            first = matmul(inverse, self%iota + stage*dt*self%source)
            self%iota = matmul(inverse, self%iota + (1 - stage)/stage*(first - self%iota) + stage*dt*self%source)
        end do
    end subroutine current_diffusion_steps

    subroutine stage_inverse(self, dt, inverse, status)
        type(current_diffusion_t), intent(in) :: self
        real(dp), intent(in) :: dt
        real(dp), allocatable, intent(out) :: inverse(:, :)
        integer, intent(out) :: status
        real(dp), allocatable :: system(:, :)
        integer :: pivots(size(self%iota)), n, k
        n = size(self%iota)
        allocate (system(n, n), inverse(n, n), source=0.0_dp)
        do k = 1, n
            system(k, k) = 1; inverse(k, k) = 1
        end do
        system = system - stage*dt*self%matrix
        call dgesv(n, n, system, n, pivots, inverse, n, status)
    end subroutine stage_inverse

    subroutine current_diffusion_gradient(eq, nfp, unit, self, duration, steps, seed, gradient, status)
        !! Derivatives of dot_product(seed, iota after current_diffusion_steps) by the discrete adjoint.
        !! self is the state from current_diffusion_build(eq, nfp, unit, ...).
        class(flux_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: nfp, steps
        real(dp), intent(in) :: unit, duration, seed(:)
        type(current_diffusion_t), intent(in) :: self
        type(current_diffusion_gradient_t), intent(out) :: gradient
        integer, intent(out) :: status
        ! Column 0 belongs to the source, 1 to n to the matrix. averages: derivatives in iota, slope,
        ! offset, G and V' of a surface
        real(dp), allocatable :: flow(:, :), centres(:, :), sides(:, :)
        real(dp) :: psi
        integer :: n, k
        n = size(self%iota)
        call steps_transpose(self, duration, steps, seed, gradient%start, flow, status)
        if (status /= 0) return
        call build_transpose(self, flow, gradient, centres, sides, psi)
        allocate (gradient%equilibrium%at(3, (2*n + 1)*angles**2 + 1), gradient%equilibrium%point((2*n + 1)*angles**2 + 1))
        associate (at => gradient%equilibrium%at, point => gradient%equilibrium%point, block => angles**2)
            !$omp parallel do default(shared)
            do k = 1, n
                call average_transpose(eq, nfp, unit, self%s(k), centres(:, k), at(:, (k - 1)*block + 1:k*block), &
                    point((k - 1)*block + 1:k*block))
            end do
            !$omp end parallel do
            !$omp parallel do default(shared)
            do k = 0, n
                call average_transpose(eq, nfp, unit, max(real(k, dp), 1.0e-6_dp)/n, sides(:, k), &
                    at(:, (n + k)*block + 1:(n + k + 1)*block), point((n + k)*block + 1:(n + k + 1)*block))
            end do
            !$omp end parallel do
            at(:, size(point)) = [1.0_dp, 0.0_dp, 0.0_dp]
            point(size(point))%psi1 = psi*unit/2
        end associate
    end subroutine current_diffusion_gradient

    subroutine steps_transpose(self, duration, steps, seed, start, change, status)
        type(current_diffusion_t), intent(in) :: self
        real(dp), intent(in) :: duration, seed(:)
        integer, intent(in) :: steps
        real(dp), allocatable, intent(out) :: start(:), change(:, :)
        integer, intent(out) :: status
        real(dp), allocatable :: inverse(:, :), states(:, :, :), first(:), second(:)
        real(dp) :: dt
        integer :: n, k
        n = size(self%iota); dt = duration/steps
        call stage_inverse(self, dt, inverse, status)
        if (status /= 0) return
        ! Result of both stages of each step
        allocate (states(n, 2, 0:steps), change(n, 0:n))
        states(:, 2, 0) = self%iota
        do k = 1, steps
            associate (y => states(:, 2, k - 1))
                states(:, 1, k) = matmul(inverse, y + stage*dt*self%source)
                states(:, 2, k) = matmul(inverse, y + (1 - stage)/stage*(states(:, 1, k) - y) + stage*dt*self%source)
            end associate
        end do
        start = seed; change = 0
        do k = steps, 1, -1
            second = matmul(start, inverse)
            first = (1 - stage)/stage*matmul(second, inverse)
            change(:, 0) = change(:, 0) + stage*dt*(first + second)
            change(:, 1:) = change(:, 1:) + stage*dt*(spread(second, 2, n)*spread(states(:, 2, k), 1, n) &
                + spread(first, 2, n)*spread(states(:, 1, k), 1, n))
            start = (2 - 1/stage)*second + first
        end do
    end subroutine steps_transpose

    subroutine build_transpose(self, change, gradient, centres, sides, psi)
        ! change: derivatives in source (column 0) and matrix. start of gradient: in iota, on return with
        ! the part of the edge current only in centres
        type(current_diffusion_t), intent(in) :: self
        real(dp), intent(in) :: change(:, 0:)
        type(current_diffusion_gradient_t), intent(inout) :: gradient
        real(dp), allocatable, intent(out) :: centres(:, :), sides(:, :)
        real(dp), intent(out) :: psi
        ! flow: derivatives in the fluxes at the faces, value: the fluxes without the driven part
        real(dp), allocatable :: flow(:, :), current(:, :), slot(:, :), total(:, :)
        real(dp) :: h, edge(3), held, g_s, scale
        integer :: n, k
        n = size(self%iota); h = 1.0_dp/n; edge = [8.0_dp/3, -3.0_dp, 1.0_dp/3]/h
        allocate (flow(0:n, 0:n), total(0:n, 0:n), current(n, 0:n), slot(n, 0:n), source=0.0_dp)
        allocate (centres(5, n), sides(5, 0:n), source=0.0_dp)
        allocate (gradient%resistivity(0:n), gradient%driven(0:n))
        do k = 1, n
            current(k, k) = self%slope(k); current(k, 0) = self%offset(k)
            flow(k, :) = flow(k, :) + change(k, :)/(h*self%psi_s)
            flow(k - 1, :) = flow(k - 1, :) - change(k, :)/(h*self%psi_s)
        end do
        psi = -(sum(change(:, 0)*self%source) + sum(change(:, 1:)*self%matrix))/self%psi_s
        if (.not. self%current_held) then
            gradient%voltage = flow(n, 0)/(2*pi); flow(n, :) = 0
        end if
        gradient%driven = -flow(:, 0)*self%resistivity*self%volume
        sides(5, :) = -flow(:, 0)*self%resistivity*self%driven
        ! Each face: total holds eta/(mu0 psi_s) times the part that the averages multiply
        g_s = (self%faces(n) - self%g(n))*2/h
        held = 0
        do k = 0, n
            scale = self%resistivity(k)/(mu0*self%psi_s)
            if (k == 0) then
                total(k, :) = (3*current(1, :) - current(2, :)/3)/h
                sides(4, k) = scale*dot_product(flow(k, :), total(k, :))
                slot(1, :) = slot(1, :) + scale*self%faces(k)*3/h*flow(k, :)
                slot(2, :) = slot(2, :) - scale*self%faces(k)/(3*h)*flow(k, :)
                total(k, :) = self%faces(k)*total(k, :)
            else if (k < n) then
                associate (jump => (self%g(k + 1) - self%g(k))/h, mean => (current(k + 1, :) + current(k, :))/2, &
                        rise => (current(k + 1, :) - current(k, :))/h)
                    total(k, :) = self%faces(k)*rise - jump*mean
                    sides(4, k) = scale*dot_product(flow(k, :), rise)
                    centres(4, k + 1) = centres(4, k + 1) - scale/h*dot_product(flow(k, :), mean)
                    centres(4, k) = centres(4, k) + scale/h*dot_product(flow(k, :), mean)
                    slot(k + 1, :) = slot(k + 1, :) + scale*(self%faces(k)/h - jump/2)*flow(k, :)
                    slot(k, :) = slot(k, :) - scale*(self%faces(k)/h + jump/2)*flow(k, :)
                end associate
            else
                total(k, :) = edge(2)*current(n, :) + edge(3)*current(n - 1, :)
                sides(4, k) = scale*(dot_product(flow(k, :), total(k, :)) &
                    + flow(k, 0)*(edge(1) - 2/h)*self%edge_current)
                centres(4, n) = centres(4, n) + scale*flow(k, 0)*2/h*self%edge_current
                slot(n, :) = slot(n, :) + scale*self%faces(k)*edge(2)*flow(k, :)
                slot(n - 1, :) = slot(n - 1, :) + scale*self%faces(k)*edge(3)*flow(k, :)
                held = scale*flow(k, 0)*(self%faces(k)*edge(1) - g_s)
                total(k, :) = self%faces(k)*total(k, :)
                total(k, 0) = total(k, 0) + (self%faces(k)*edge(1) - g_s)*self%edge_current
            end if
            gradient%resistivity(k) = dot_product(flow(k, :), total(k, :))/(mu0*self%psi_s) &
                - flow(k, 0)*self%driven(k)*self%volume(k)
            psi = psi - scale*dot_product(flow(k, :), total(k, :))/self%psi_s
        end do
        do k = 1, n
            centres(2, k) = slot(k, k); centres(3, k) = slot(k, 0)
        end do
        centres(1, :) = gradient%start
        do k = n - 1, n
            scale = held*merge(-0.5_dp, 1.5_dp, k < n)
            centres(1, k) = centres(1, k) + scale*self%slope(k)
            centres(2, k) = centres(2, k) + scale*self%iota(k)
            centres(3, k) = centres(3, k) + scale
        end do
    end subroutine build_transpose

    pure function current_diffusion_enclosed(self) result(current)
        !! Enclosed toroidal current [A] at the centres and at the edge, positive along zeta for a
        !! right-handed chart (rho, theta, zeta)
        type(current_diffusion_t), intent(in) :: self
        real(dp) :: current(size(self%iota) + 1)
        integer :: n
        n = size(self%iota)
        current(:n) = 2*pi/mu0*(self%slope*self%iota + self%offset)
        current(n + 1) = 1.5_dp*current(n) - 0.5_dp*current(n - 1)
        if (self%current_held) current(n + 1) = 2*pi/mu0*self%edge_current
    end function current_diffusion_enclosed

    real(dp) function toroidal_flux(eq, unit)
        ! d psi/ds
        class(flux_equilibrium_t), intent(in) :: eq
        real(dp), intent(in) :: unit
        type(flux_point_t) :: p
        call eq%evaluate(1.0_dp, 0.0_dp, 0.0_dp, p)
        toroidal_flux = unit*p%psi1/2
    end function toroidal_flux

    subroutine average(eq, nfp, unit, s, iota, slope, offset, g, volume)
        ! I = slope iota + offset, G [T m] and V'/(4 pi^2) [m/T] with ' = d/dpsi, signed as the chart
        class(flux_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: nfp
        real(dp), intent(in) :: unit, s
        real(dp), intent(out) :: iota, slope, offset, g, volume
        type(flux_point_t) :: p
        real(dp) :: jac, f(3), weight
        integer :: i, j
        slope = 0; offset = 0; g = 0; volume = 0; weight = 1.0_dp/angles**2
        do j = 1, angles
            do i = 1, angles
                call eq%evaluate(sqrt(s), 2*pi*i/angles, 2*pi*j/(angles*nfp), p)
                associate (a => p%xu(:, 1), b => p%xu(:, 2), c => p%xu(:, 3))
                    jac = a(1)*(b(2)*c(3) - b(3)*c(2)) + a(2)*(b(3)*c(1) - b(1)*c(3)) + a(3)*(b(1)*c(2) - b(2)*c(1))
                    f = unit*p%psi1/jac*(-p%lam(2)*b + (1 + p%lam(1))*c)
                    slope = slope + weight*unit*p%psi1/jac*dot_product(b, b)
                    offset = offset + weight*dot_product(f, b)
                    g = g + weight*(dot_product(f, c) + unit*p%psi1/jac*p%iota*dot_product(b, c))
                    volume = volume + weight*jac/(unit*p%psi1)
                end associate
            end do
        end do
        iota = p%iota
    end subroutine average

    subroutine average_transpose(eq, nfp, unit, s, seeds, at, point)
        ! Transpose of the derivative of average. seeds: of iota, slope, offset, g and volume
        class(flux_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: nfp
        real(dp), intent(in) :: unit, s, seeds(5)
        real(dp), intent(out) :: at(:, :)
        type(flux_point_t), intent(out) :: point(:)
        type(flux_point_t) :: p
        real(dp) :: jac, q, change, bb, bc, cc, weight, volume(3)
        integer :: i, j, k
        weight = 1.0_dp/angles**2; k = 0
        do j = 1, angles
            do i = 1, angles
                k = k + 1
                at(:, k) = [sqrt(s), 2*pi*i/angles, 2*pi*j/(angles*nfp)]
                call eq%evaluate(at(1, k), at(2, k), at(3, k), p)
                associate (a => p%xu(:, 1), b => p%xu(:, 2), c => p%xu(:, 3), w => weight*seeds, e => point(k))
                    volume = cross(b, c)
                    jac = dot_product(a, volume); q = unit*p%psi1/jac
                    bb = dot_product(b, b); bc = dot_product(b, c); cc = dot_product(c, c)
                    ! w . (iota, q bb, q (f1 bc - f2 bb), q (f1 cc - f2 bc + iota bc), 1/q), f1 = 1 + lam(1), f2 = lam(2)
                    change = w(2)*bb + w(3)*((1 + p%lam(1))*bc - p%lam(2)*bb) &
                        + w(4)*((1 + p%lam(1))*cc + (p%iota - p%lam(2))*bc) - w(5)/q**2
                    e%psi1 = change*unit/jac
                    e%iota = w(1) + w(4)*q*bc
                    e%lam(1) = q*(w(3)*bc + w(4)*cc)
                    e%lam(2) = -q*(w(3)*bb + w(4)*bc)
                    associate (of_bb => q*(w(2) - w(3)*p%lam(2)), of_cc => q*w(4)*(1 + p%lam(1)), &
                            of_bc => q*(w(3)*(1 + p%lam(1)) + w(4)*(p%iota - p%lam(2))), of_jac => -change*q/jac)
                        e%xu(:, 1) = of_jac*volume
                        e%xu(:, 2) = of_jac*cross(c, a) + 2*of_bb*b + of_bc*c
                        e%xu(:, 3) = of_jac*cross(a, b) + 2*of_cc*c + of_bc*b
                    end associate
                end associate
            end do
        end do
    end subroutine average_transpose

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function cross
end module milca_current_diffusion
