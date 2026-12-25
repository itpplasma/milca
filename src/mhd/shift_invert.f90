module milca_shift_invert
    !! Eigenvalues of M dy/dt = -J y nearest a real shift sigma, by Krylov-Schur
    !! on (J + sigma M)^(-1) M: lambda = sigma - 1/theta.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use fortsparse, only: csc_t, csc_matvec, sparse_solver_t, sparse_factor, &
        sparse_solve, sparse_free, fortsparse_status_t, status_ok, FORTSPARSE_LU_SUPERNODAL
    use fortnum_eigen, only: krylov_schur, eigen_options_t, eigen_stats_t, &
        eigen_real_operator_dp_t, EIGEN_LARGEST_MAGNITUDE
    implicit none
    private
    public :: shift_invert_spectrum

    type, extends(eigen_real_operator_dp_t) :: shift_invert_t
        type(csc_t) :: mass, shifted
        real(dp) :: size_of = 0
        type(sparse_solver_t) :: solver
        logical, allocatable :: massless(:)
    contains
        procedure :: apply => shift_invert_apply
    end type
contains
    subroutine shift_invert_spectrum(shifted, mass, massless, sigma, values, vectors, &
            residuals, info)
        !! shifted = J + sigma M. mass covers the leading unknowns, the others
        !! and those marked massless (constraints, fixed values) carry none.
        type(csc_t), intent(in) :: shifted, mass
        logical, intent(in) :: massless(:)
        real(dp), intent(in) :: sigma
        complex(dp), intent(out) :: values(:), vectors(:, :)
        real(dp), intent(out) :: residuals(:)
        integer, intent(out) :: info
        type(shift_invert_t) :: transform
        type(fortsparse_status_t) :: st
        type(eigen_options_t) :: options
        type(eigen_stats_t) :: stats
        real(dp), allocatable :: start(:)
        complex(dp), allocatable :: theta(:)
        integer :: i, n
        info = -1
        n = size(massless)
        transform%mass = mass
        transform%massless = massless
        transform%shifted = shifted
        transform%size_of = maxval(abs(shifted%val))
        transform%solver%options%lu_method = FORTSPARSE_LU_SUPERNODAL
        ! Every solve is refined and checked against the matrix. Replaced pivots and their growth
        ! would otherwise start a serial factorization that takes minutes.
        transform%solver%options%verify_factor = .false.
        transform%solver%options%verify_perturbed = .false.
        transform%solver%options%pivot_growth_limit = huge(1.0_dp)
        call sparse_factor(transform%solver, shifted, st)
        if (.not. status_ok(st)) return
        allocate (start(n), theta(size(values)))
        do i = 1, n
            start(i) = sin(1.7_dp*i) + 0.3_dp*cos(0.37_dp*i*i)
        end do
        where (massless) start = 0
        options%max_basis = max(40, 4*size(values))
        options%retain = max(2*size(values), 20)
        options%max_restarts = 300
        options%which = EIGEN_LARGEST_MAGNITUDE
        call krylov_schur(transform, start, theta, vectors, residuals, 1.0e-10_dp, &
            options, info, stats)
        call sparse_free(transform%solver)
        values = sigma - 1/theta
    end subroutine

    subroutine shift_invert_apply(self, x, y)
        class(shift_invert_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: y(:)
        integer, parameter :: refinements = 10
        real(dp), allocatable :: mx(:), rest(:), step(:)
        type(fortsparse_status_t) :: st
        real(dp) :: error, before
        integer :: n, k
        n = self%mass%ncol
        allocate (mx(size(x)), source=0.0_dp)
        mx(:n) = csc_matvec(self%mass, merge(0.0_dp, x(:n), self%massless(:n)))
        where (self%massless) mx = 0
        allocate (step(size(x)))
        rest = mx; y = 0; before = huge(before)
        ! To rounding: solves accurate to 1e-15 only let one search in seven stall.
        do k = 0, refinements
            call sparse_solve(self%solver, rest, step, st)
            if (.not. status_ok(st)) exit
            y = y + step
            rest = mx - csc_matvec(self%shifted, y)
            error = maxval(abs(rest))/max(maxval(abs(mx)) + self%size_of*maxval(abs(y)), tiny(1.0_dp))
            if (.not. error < before/2) exit
            before = error
        end do
        if (status_ok(st) .and. .not. error < 1.0e-10_dp) y = ieee_value(1.0_dp, ieee_quiet_nan)
        ! A failed solve must not pass as an eigenvector image.
        if (.not. status_ok(st)) y = ieee_value(1.0_dp, ieee_quiet_nan)
    end subroutine
end module milca_shift_invert
