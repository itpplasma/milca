program test_gvec_state
    ! A solved GVEC equilibrium read as input of the stability programs. Position, field, iota
    ! and pressure are compared with GVEC 1.5.1 (gvec.State.evaluate on the same file, made
    ! from parameter.ini next to it).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_flux_chart, only: flux_point_t
    use milca_gvec_state, only: gvec_equilibrium_read, is_gvec_state
    use milca_ideal_flux_vmec, only: vmec_flux_t
    use milca_stability_driver, only: force_error
    implicit none
    real(dp), parameter :: mu0 = 4e-7_dp*acos(-1.0_dp)
    ! rho, theta, zeta, iota, p [Pa], x [m], B [T].
    real(dp), parameter :: ref(11, 6) = reshape([ &
        0.3_dp, 0.4_dp, 0.35_dp, -0.882_dp, 36400.0_dp, &
        5.024628830511e+00_dp, -1.834132699083e+00_dp, 9.813795682582e-02_dp, &
        5.887280041697e-01_dp, 1.688527996135e+00_dp, 8.974123882288e-02_dp, &
        0.3_dp, 2.9_dp, -1.1_dp, -0.882_dp, 36400.0_dp, &
        2.180213150159e+00_dp, 4.283594841635e+00_dp, 8.128592060298e-02_dp, &
        -1.793270186983e+00_dp, 8.753861823236e-01_dp, -7.258527382342e-02_dp, &
        0.55_dp, 0.4_dp, 0.35_dp, -0.8395_dp, 27900.0_dp, &
        5.227866900191e+00_dp, -1.908320385750e+00_dp, 1.765826208310e-01_dp, &
        5.474692527309e-01_dp, 1.625109986358e+00_dp, 1.594635963706e-01_dp, &
        0.55_dp, 2.9_dp, -1.1_dp, -0.8395_dp, 27900.0_dp, &
        2.070203079335e+00_dp, 4.067451492590e+00_dp, 1.464111124230e-01_dp, &
        -1.900264557193e+00_dp, 8.989917501685e-01_dp, -1.313733781522e-01_dp, &
        0.95_dp, 0.4_dp, 0.35_dp, -0.7195_dp, 3900.0_dp, &
        5.533013069927e+00_dp, -2.019707432793e+00_dp, 2.990637328987e-01_dp, &
        4.923042200792e-01_dp, 1.538211493938e+00_dp, 2.511212481668e-01_dp, &
        0.95_dp, 2.9_dp, -1.1_dp, -0.7195_dp, 3900.0_dp, &
        1.884891626293e+00_dp, 3.703359025626e+00_dp, 2.541658490859e-01_dp, &
        -2.113335760728e+00_dp, 9.535930984129e-01_dp, -1.862407142529e-01_dp &
        ], [11, 6])
    type(vmec_flux_t) :: eq
    type(flux_point_t) :: pt
    character(512) :: path
    character(256) :: reason
    real(dp) :: b(3), jac, error
    integer :: status, i
    call get_command_argument(1, path)
    call require(is_gvec_state(path), 'file not recognised')
    call gvec_equilibrium_read(trim(path), 0.0_dp, eq, status, reason)
    call require(status == 0, reason)
    do i = 1, size(ref, 2)
        call eq%evaluate(ref(1, i), ref(2, i), -ref(3, i), pt)
        associate (a => pt%xu)
            jac = dot_product(a(:, 1), [a(2, 2)*a(3, 3) - a(3, 2)*a(2, 3), &
                a(3, 2)*a(1, 3) - a(1, 2)*a(3, 3), a(1, 2)*a(2, 3) - a(2, 2)*a(1, 3)])
            b = eq%b0*pt%psi1/jac*(a(:, 2)*(pt%iota - pt%lam(2)) + a(:, 3)*(1 + pt%lam(1)))
        end associate
        print '(a,5es10.2)', 'x, B, iota, p', norm2(pt%x - ref(6:8, i)), &
            norm2(b - ref(9:11, i)), pt%iota + ref(4, i), pt%p*eq%b0**2/mu0/ref(5, i) - 1
        call require(norm2(pt%x - ref(6:8, i)) < 1e-9_dp, 'position')
        call require(norm2(b - ref(9:11, i)) < 1e-9_dp, 'field')
        call require(abs(pt%iota + ref(4, i)) < 1e-9_dp, 'iota')
        call require(abs(pt%p*eq%b0**2/mu0/ref(5, i) - 1) < 1e-9_dp, 'pressure')
    end do
    ! With twice the pressure gradient J x B balances half of it.
    error = force_error(eq)
    print '(a,es10.2)', 'force error', error
    call require(error < 0.05_dp, 'force balance')
    eq%pres = 2*eq%pres; eq%pres_m = 2*eq%pres_m
    print '(a,es10.2)', 'force error, twice the pressure', force_error(eq)
    call require(abs(force_error(eq) - 0.5_dp) < 0.025_dp, 'imbalance not found')
contains
    subroutine require(ok, message)
        logical, intent(in) :: ok
        character(*), intent(in) :: message
        if (ok) return
        print '(a)', 'FAIL '//message
        error stop 1
    end subroutine require
end program test_gvec_state
