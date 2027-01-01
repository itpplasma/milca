!> Closures of energy balances, temperatures in eV.
!> - Conductivity of Spitzer along the field [S/m]: (18a) of Sauter, Angioni and Lin-Liu,
!>   Phys. Plasmas 6, 2834 (1999).
!> - Bremsstrahlung over n_e^2 [W m^3] at ions and between electrons: Svensson, Astrophys. J. 258,
!>   335 (1982), as (2) of arXiv:2304.01476, for T below m_e c^2.
!> - Cooling rate that rises as T^low, has its maximum peak at tpeak and falls as T^-high.
program gen_plasma_closures
    use, intrinsic :: iso_fortran_env, only: int64
    use fortsym_expr, only: expr_t, sym, num, rat, sqrt, operator(+), operator(-), operator(*), &
        operator(/), operator(**)
    use fortsym_engine, only: engine_result_t, VERDICT_TRUE
    use fortsym_engine_native, only: native_engine_t, make_native_engine
    use milca_gen_support, only: leaf_writer_t, fortsym_revision
    implicit none
    type(leaf_writer_t) :: w
    type(expr_t) :: t, z, lnl, sigma, x, low, high, rate
    type(native_engine_t) :: engine
    type(engine_result_t) :: proof
    call w%open('gen_plasma_closures', 'src/generated/milca_plasma_closure_leaves.f90')
    call w%line('! GENERATED FILE - DO NOT EDIT. Source: gen/gen_plasma_closures.f90')
    call w%line('! FortSym '//fortsym_revision)
    call w%line('! Closures of energy balances, temperatures in eV')
    call w%line('module milca_plasma_closure_leaves')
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

    ! T over m_e c^2 = 510998.95 eV, factor 5.35e-37 W m^3 at 1 keV
    x = t*rat(100_int64, 51099895_int64)
    call w%emit('bremsstrahlung_rate', ['t', 'z'], ['rate'], [rat(535_int64, 10_int64**18) &
        *rat(1_int64, 10_int64**18)/1000*sqrt(t/1000)*(z*(1 + rat(178_int64, 100_int64) &
        *x**rat(134_int64, 100_int64)) + rat(212_int64, 100_int64)*x*(1 + rat(11_int64, &
        10_int64)*x + x**2 - rat(5_int64, 4_int64)*x**rat(5_int64, 2_int64)))], ad=.true.)

    low = sym('low'); high = sym('high'); x = t/sym('tpeak')
    rate = sym('peak')*(low + high)*x**low/(high + low*x**(low + high))
    call w%emit('two_power_rate', [character(5) :: 't', 'peak', 'tpeak', 'low', 'high'], &
        ['rate'], [rate], ad=.true.)
    call w%line('end module milca_plasma_closure_leaves')
    call w%close()
    print '(a)', 'PASS plasma closures'
end program gen_plasma_closures
