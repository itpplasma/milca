!> Conductivity of Spitzer along the field [S/m], temperature [eV]: (18a) of Sauter, Angioni and
!> Lin-Liu, Phys. Plasmas 6, 2834 (1999).
program gen_spitzer
    use, intrinsic :: iso_fortran_env, only: int64
    use fortsym_expr, only: expr_t, sym, num, rat, operator(+), operator(-), operator(*), &
        operator(/), operator(**)
    use fortsym_engine, only: engine_result_t, VERDICT_TRUE
    use fortsym_engine_native, only: native_engine_t, make_native_engine
    use milca_gen_support, only: leaf_writer_t, fortsym_revision
    implicit none
    type(leaf_writer_t) :: w
    type(expr_t) :: t, z, lnl, sigma
    type(native_engine_t) :: engine
    type(engine_result_t) :: proof
    call w%open('gen_spitzer', 'src/generated/milca_spitzer_leaves.f90')
    call w%line('! GENERATED FILE - DO NOT EDIT. Source: gen/gen_spitzer.f90')
    call w%line('! FortSym '//fortsym_revision)
    call w%line('! Conductivity of Spitzer [S/m], temperature [eV]')
    call w%line('module milca_spitzer_leaves')
    call w%line('    use, intrinsic :: iso_fortran_env, only: dp => real64')
    call w%line('    implicit none')
    call w%line('contains')
    t = sym('t'); z = sym('z'); lnl = sym('lnl')
    sigma = 19012*t**rat(3_int64, 2_int64)/(z*(rat(58_int64, 100_int64) &
        + rat(74_int64, 100_int64)/(rat(76_int64, 100_int64) + z))*lnl)
    call w%emit('spitzer_conductivity', ['t  ', 'z  ', 'lnl'], ['sigma'], [sigma], ad=.true.)
    ! N(1) = 0.58 + 0.74/1.76 of the Z dependence within 0.1 % of 1
    engine = make_native_engine()
    proof = engine%zero_test(rat(58_int64, 100_int64) + rat(74_int64, 100_int64)/(rat(76_int64, &
        100_int64) + num(1)) - rat(4402_int64, 4400_int64))
    if (proof%verdict /= VERDICT_TRUE) error stop 'spitzer: identity unproved'
    call w%line('end module milca_spitzer_leaves')
    call w%close()
    print '(a)', 'PASS spitzer'
end program gen_spitzer
