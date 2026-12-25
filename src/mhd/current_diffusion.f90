module milca_current_diffusion
    !! Diffusion of the current on nested flux surfaces of fixed shape and toroidal flux
    !! (docs/current-diffusion.md). With psi the toroidal flux over 2 pi, I and G the averages of the
    !! covariant components of B along theta and zeta, and <.> the average over a surface,
    !!     d iota/dt = d/dpsi [eta/mu0 (G dI/dpsi - I dG/dpsi) - eta <J_d.B> V'/(4 pi^2)],
    !!     I = dpsi/drho (S11 iota + S12),
    !! J_d the current that is driven without a loop voltage. The shape and G stay those of the start.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t
    implicit none
    private
    public :: current_diffusion_t, current_diffusion_build, current_diffusion_steps, current_diffusion_enclosed

    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4.0e-7_dp*pi

    !> Cells of equal size in s, the normalised toroidal flux. The state is iota at their centres.
    type :: current_diffusion_t
        real(dp), allocatable :: s(:), iota(:)
        !> I = slope iota + offset at the centres [T m], d iota/dt = matrix iota + source [1/s]
        real(dp), allocatable :: slope(:), offset(:), matrix(:, :), source(:)
        !> Enclosed current [A] at the edge if held, otherwise the loop voltage is
        logical :: current_held = .true.
        real(dp) :: edge_current = 0
    end type current_diffusion_t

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
        real(dp), parameter :: g = 1 - sqrt(0.5_dp)
        real(dp), allocatable :: system(:, :), inverse(:, :), first(:)
        real(dp) :: dt
        integer :: pivots(size(self%iota)), n, k
        n = size(self%iota); dt = duration/steps
        allocate (system(n, n), inverse(n, n), source=0.0_dp)
        do k = 1, n
            system(k, k) = 1; inverse(k, k) = 1
        end do
        system = system - g*dt*self%matrix
        call dgesv(n, n, system, n, pivots, inverse, n, status)
        if (status /= 0) return
        do k = 1, steps
            first = matmul(inverse, self%iota + g*dt*self%source)
            self%iota = matmul(inverse, self%iota + (1 - g)/g*(first - self%iota) + g*dt*self%source)
        end do
    end subroutine current_diffusion_steps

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
        integer, parameter :: angles = 64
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
end module milca_current_diffusion
