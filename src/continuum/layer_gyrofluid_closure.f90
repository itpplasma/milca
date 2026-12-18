!> Closure functions of the gyrofluid layer model (stage LG0 of
!> docs/layer-gyrofluid.md): the ion operators Gamma0, Gamma1, Gamma2 as sums
!> of simple real poles in b = k_perp^2 rho_i^2 on one shared set of poles,
!>     Gamma_n(b) = sum_j a_nj/(1 + b/p_j),
!> and the functions P = 1 - Gamma0, f_n = Gamma1^2 + Gamma2^2,
!> f_T = -Gamma2 (2 Gamma1 + c Gamma2) of the ion charge response at
!> k_par = 0. The residues are fitted to the kinetic functions as described
!> in the specification; value and slope at b = 0 are exact. The table is
!> model data.
module milca_layer_gyrofluid_closure
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_layer_gyrofluid_leaves, only: gyrofluid_pole_term, gyrofluid_pole_term_jvp, &
        gyrofluid_ion_response, gyrofluid_ion_response_jvp, gyrofluid_ion_response_vjp
    implicit none
    private
    public :: lg_closure_c, lg_pole_count, lg_poles, lg_residues
    public :: lg_ion_operators, lg_ion_operators_jvp, lg_ion_operators_vjp
    public :: lg_ion_response, lg_ion_response_jvp, lg_ion_response_vjp

    !> Weight of the perpendicular-temperature advection in the gyrocentre
    !> temperature equation.
    real(dp), parameter :: lg_closure_c = 1
    integer, parameter :: lg_pole_count = 11
    integer :: j_
    !> p_j = 0.2*2.2^j, j = 0..7, then p_7*5^k, k = 1..3.
    real(dp), parameter :: lg_poles(lg_pole_count) = [(0.2_dp*2.2_dp**j_, j_=0, 7), &
        (0.2_dp*2.2_dp**7*5.0_dp**j_, j_=1, 3)]
    !> Residues a_nj; columns Gamma0, Gamma1, Gamma2.
    real(dp), parameter :: lg_residues(lg_pole_count, 3) = reshape([ &
        0.025831244094936933_dp, -0.38727680862492841_dp, 2.1165292247450873_dp, &
        -0.90610187906190554_dp, -0.24744953632908412_dp, 0.53260327401965291_dp, &
        -0.24057953619110301_dp, 0.084914276561489796_dp, 0.012099082364251636_dp, &
        0.0027942827608340068_dp, 0.0066363756607684806_dp, &
        0.17206889005099057_dp, -1.2502122986581234_dp, 3.0635957435436429_dp, &
        -1.3442718756373726_dp, -0.75807624000447038_dp, 1.3379715485421213_dp, &
        -0.52629961473879128_dp, 0.10603482998888472_dp, 0.12745021519400207_dp, &
        -0.053484334268674466_dp, 0.12522313598779022_dp, &
        0.19205127117621459_dp, -1.561341927916571_dp, 5.0195436019867081_dp, &
        -5.0405555799736188_dp, 0.62037039917705017_dp, 2.1771729343988091_dp, &
        -1.999335867618119_dp, 0.73503523393864112_dp, -0.14006012536185217_dp, &
        0.045864289030949176_dp, -0.04874422883821055_dp], [lg_pole_count, 3])
contains
    !> g = [Gamma0, Gamma1, Gamma2] at b >= 0.
    pure subroutine lg_ion_operators(b, g)
        real(dp), intent(in) :: b
        real(dp), intent(out) :: g(3)
        real(dp) :: term(lg_pole_count)
        integer :: n

        do n = 1, 3
            call gyrofluid_pole_term(b, lg_poles, lg_residues(:, n), term)
            g(n) = sum(term)
        end do
    end subroutine

    pure subroutine lg_ion_operators_jvp(b, db, dg)
        real(dp), intent(in) :: b, db
        real(dp), intent(out) :: dg(3)
        real(dp) :: term(lg_pole_count)
        integer :: n

        do n = 1, 3
            call gyrofluid_pole_term_jvp(b, lg_poles, lg_residues(:, n), db, 0.0_dp, 0.0_dp, term)
            dg(n) = sum(term)
        end do
    end subroutine

    !> bbar = gbar . dg/db. One input: the adjoint is the tangent contracted.
    pure subroutine lg_ion_operators_vjp(b, gbar, bbar)
        real(dp), intent(in) :: b, gbar(3)
        real(dp), intent(out) :: bbar
        real(dp) :: dg(3)

        call lg_ion_operators_jvp(b, 1.0_dp, dg)
        bbar = dot_product(gbar, dg)
    end subroutine

    pure subroutine lg_ion_response(b, p, fn, ft)
        real(dp), intent(in) :: b
        real(dp), intent(out) :: p, fn, ft
        real(dp) :: g(3)

        call lg_ion_operators(b, g)
        call gyrofluid_ion_response(g(1), g(2), g(3), lg_closure_c, p, fn, ft)
    end subroutine

    pure subroutine lg_ion_response_jvp(b, db, dp_, dfn, dft)
        real(dp), intent(in) :: b, db
        real(dp), intent(out) :: dp_, dfn, dft
        real(dp) :: g(3), dg(3)

        call lg_ion_operators(b, g)
        call lg_ion_operators_jvp(b, db, dg)
        call gyrofluid_ion_response_jvp(g(1), g(2), g(3), lg_closure_c, dg(1), dg(2), dg(3), &
                                        0.0_dp, dp_, dfn, dft)
    end subroutine

    pure subroutine lg_ion_response_vjp(b, pbar, fnbar, ftbar, bbar)
        real(dp), intent(in) :: b, pbar, fnbar, ftbar
        real(dp), intent(out) :: bbar
        real(dp) :: g(3), gbar(3), cbar

        call lg_ion_operators(b, g)
        call gyrofluid_ion_response_vjp(g(1), g(2), g(3), lg_closure_c, pbar, fnbar, ftbar, &
                                        gbar(1), gbar(2), gbar(3), cbar)
        call lg_ion_operators_vjp(b, gbar, bbar)
    end subroutine
end module milca_layer_gyrofluid_closure
