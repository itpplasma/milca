module milca_model_budget
    !! Rough error budget of coupled models (docs/model-budget.md). The logarithms of n
    !! quantities deviate from reality by d = e + A d, with the own error e_i of the model or
    !! input that gives quantity i and the logarithmic sensitivities A_ij = d ln x_i/d ln x_j.
    !! Feedback loops are part of A.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: accuracy_sigma, model_budget_t

    ! Standard deviation of ln(model/reality) of an unknown error, far above every class
    real(dp), parameter, public :: unknown_sigma = 1e3_dp

    type :: model_budget_t
        !! Deviation d = own_part e + measured_part f with the errors f of the measurements
        real(dp), allocatable :: own(:), measured(:), own_part(:, :), measured_part(:, :)
        integer, allocatable :: measured_node(:)
            !! Quantity of each measurement
        integer :: status = -1
            !! 0 ready, 1 bad input, 2 loops without a steady state
    contains
        procedure :: init => budget_init
        procedure :: measure => budget_measure
        procedure :: sigma => budget_sigma
    end type model_budget_t

contains

    pure real(dp) function accuracy_sigma(letter) result(sigma)
        !! Standard deviation of ln(model/reality) of an accuracy class, negative for no class
        character, intent(in) :: letter
        select case (letter)
        case ('A'); sigma = 0.01_dp
        case ('B'); sigma = 0.05_dp
        case ('C'); sigma = 0.2_dp
        case ('D'); sigma = log(2.0_dp)
        case ('E'); sigma = log(10.0_dp)
        case ('?'); sigma = unknown_sigma
        case default; sigma = -1
        end select
    end function accuracy_sigma

    subroutine budget_init(self, power, own)
        !! power(i, j): exponent of quantity j in quantity i. own(i): standard deviation of e_i
        class(model_budget_t), intent(inout) :: self
        real(dp), intent(in) :: power(:, :), own(:)
        real(dp), allocatable :: a(:, :)
        integer, allocatable :: pivot(:)
        integer :: n, i, info
        real(dp) :: norm
        interface
            subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
                import :: dp
                integer, intent(in) :: n, nrhs, lda, ldb
                real(dp), intent(inout) :: a(lda, *), b(ldb, *)
                integer, intent(out) :: ipiv(*), info
            end subroutine dgesv
        end interface
        n = size(own); self%status = 1
        if (allocated(self%measured_node)) deallocate (self%measured_node)
        if (n < 1 .or. any(shape(power) /= n)) return
        if (.not. all(own >= 0)) return
        self%own = own
        self%own_part = 0*power
        self%measured = own(:0); self%measured_part = power(:, :0)
        allocate (self%measured_node(0))
        a = -power
        do i = 1, n
            a(i, i) = a(i, i) + 1; self%own_part(i, i) = 1
        end do
        norm = maxval(abs(a))
        allocate (pivot(n))
        call dgesv(n, n, a, n, pivot, self%own_part, n, info)
        self%status = 2
        if (info /= 0) return
        if (minval([(abs(a(i, i)), i=1, n)]) < 1e-10_dp*norm) return
        self%status = 0
    end subroutine budget_init

    subroutine budget_measure(self, k, sigma)
        !! Best linear estimate after a measurement of quantity k with an independent error of
        !! standard deviation sigma > 0. Every quantity connected with k changes. Values known from
        !! other experiments count as a measurement whose error is their scatter.
        class(model_budget_t), intent(inout) :: self
        integer, intent(in) :: k
        real(dp), intent(in) :: sigma
        real(dp), allocatable :: weight(:), own_row(:), measured_row(:)
        own_row = self%own_part(k, :); measured_row = self%measured_part(k, :)
        weight = matmul(self%own_part, own_row*self%own**2) &
            + matmul(self%measured_part, measured_row*self%measured**2)
        weight = weight/(weight(k) + sigma**2)
        self%own_part = self%own_part - outer(weight, own_row)
        self%measured_part = reshape([self%measured_part - outer(weight, measured_row), weight], &
            [size(weight), size(measured_row) + 1])
        self%measured = [self%measured, sigma]
        self%measured_node = [self%measured_node, k]
    end subroutine budget_measure

    pure real(dp) function budget_sigma(self, i) result(sigma)
        !! Standard deviation of ln(model/reality) of quantity i
        class(model_budget_t), intent(in) :: self
        integer, intent(in) :: i
        sigma = sqrt(sum((self%own_part(i, :)*self%own)**2) &
            + sum((self%measured_part(i, :)*self%measured)**2))
    end function budget_sigma

    pure function outer(a, b) result(c)
        real(dp), intent(in) :: a(:), b(:)
        real(dp) :: c(size(a), size(b))
        c = spread(a, 2, size(b))*spread(b, 1, size(a))
    end function outer
end module milca_model_budget
