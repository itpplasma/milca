! NN2 closures as FortSym expressions in physical (R, phi, Z) components: the
! one definition from which gen_nonnested emits the NN2 leaves and
! gen_reduced_mhd derives the reduced-MHD leaves by the lift and ordering of
! docs/reduced-mhd-nn2.md.
module milca_nn2_symbolic
    use fortsym_expr, only: expr_t, operator(+), operator(-), operator(*), &
        operator(/)
    implicit none
    private
    public :: nn2_heat_flux, nn2_current
contains
    !> K grad p with K = cperp I + (cpar - cperp) B B/|B|^2.
    function nn2_heat_flux(b, gp, cpar, cperp) result(flux)
        type(expr_t), intent(in) :: b(3), gp(3), cpar, cperp
        type(expr_t) :: flux(3)
        type(expr_t) :: q, d, bg
        q = b(1)*b(1) + b(2)*b(2) + b(3)*b(3)
        d = (cpar - cperp)/q
        bg = b(1)*gp(1) + b(2)*gp(2) + b(3)*gp(3)
        flux = [cperp*gp(1) + d*bg*b(1), cperp*gp(2) + d*bg*b(2), &
            cperp*gp(3) + d*bg*b(3)]
    end function

    !> J = B x grad p/|B|^2 + gpar b b.E - (gpar b b + gperp (I - b b)) grad Phi
    !> + (boot.grad p) B with E = ephi e_phi. The last term is the bootstrap current, a
    !> multiple of B that follows the pressure gradient.
    function nn2_current(b, gp, gf, ephi, gpar, gperp, boot) result(current)
        type(expr_t), intent(in) :: b(3), gp(3), gf(3), ephi, gpar, gperp
        type(expr_t), intent(in), optional :: boot(3)
        type(expr_t) :: current(3)
        type(expr_t) :: q, bf, coef
        q = b(1)*b(1) + b(2)*b(2) + b(3)*b(3)
        bf = b(1)*gf(1) + b(2)*gf(2) + b(3)*gf(3)
        coef = (gpar*b(2)*ephi - (gpar - gperp)*bf)/q
        if (present(boot)) coef = coef + boot(1)*gp(1) + boot(2)*gp(2) + boot(3)*gp(3)
        current = [(b(2)*gp(3) - b(3)*gp(2))/q + coef*b(1) - gperp*gf(1), &
            (b(3)*gp(1) - b(1)*gp(3))/q + coef*b(2) - gperp*gf(2), &
            (b(1)*gp(2) - b(2)*gp(1))/q + coef*b(3) - gperp*gf(3)]
    end function
end module
