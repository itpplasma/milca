!> Dougherty operator of milca_gk_dougherty: Hermite and Laguerre functions
!! are eigenfunctions (eigenvalues -m nu and -2 l nu) without FLR, and
!! density, momentum and energy of C(h) vanish for a random h: to rounding
!! at B = B_min, and at B = 1.3 B_min up to the error of representing
!! exp(-mu B/2) in the Laguerre functions of the fixed nodes mu B_min.
program test_gk_dougherty
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_hermite, gauss_gen_laguerre
    use milca_gk_flux_tube, only: hermite_functions
    use milca_gk_dougherty, only: dougherty_v_matrix, dougherty_y_derivative, dougherty_apply
    implicit none
    integer, parameter :: nv = 16, nmu = 10
    real(dp), parameter :: pi = 4*atan(1.0_dp), nu = 0.3_dp
    real(dp) :: x(nv), wx(nv), y(nmu), wy(nmu), v(nv), phi(nv, nv), lv(nv, nv), dy(nmu, nmu)
    real(dp) :: w(nv, nmu), sf(nv, nmu), j0(nv, nmu), j1(nv, nmu), lag(nmu, 3), r, err(8)
    complex(dp) :: hq(nv, nmu), c(nv, nmu)
    real(dp) :: re(nv, nmu), im(nv, nmu)
    integer :: k
    call gauss_hermite(nv, x, wx)
    call gauss_gen_laguerre(nmu, 0.0_dp, y, wy)
    v = sqrt(2.0_dp)*x
    phi = hermite_functions(x)
    lv = dougherty_v_matrix(x, wx, phi)
    dy = dougherty_y_derivative(y, wy)
    lag(:, 1) = exp(-y/2); lag(:, 2) = (1 - y)*exp(-y/2)
    lag(:, 3) = ((3 - y)*lag(:, 2) - lag(:, 1))/2
    j0 = 1; j1 = 0
    r = 1
    call weights(r)
    ! psi_3 in v: eigenvalue -3 nu
    hq = cmplx(spread(phi(:, 4), 2, nmu)*spread(lag(:, 1), 1, nv), 0, dp)
    call dougherty_apply(nu, v, y, r, 0.0_dp, j0, j1, w, sf, lv, dy, hq, c)
    err(1) = maxval(abs(c + 3*nu*hq))/maxval(abs(hq))
    ! L_2(y) exp(-y/2): eigenvalue -4 nu
    hq = cmplx(spread(phi(:, 1), 2, nmu)*spread(lag(:, 3), 1, nv), 0, dp)
    call dougherty_apply(nu, v, y, r, 0.0_dp, j0, j1, w, sf, lv, dy, hq, c)
    err(2) = maxval(abs(c + 4*nu*hq))/maxval(abs(hq))
    call random_number(re); call random_number(im)
    call moments(1.0_dp, err(3:5))
    call moments(1.3_dp, err(6:8))
    print '(a, 2es10.2)', 'eigenvalue error Hermite, Laguerre', err(1:2)
    print '(a, 3es10.2)', 'density, momentum, energy of C at B_min    ', err(3:5)
    print '(a, 3es10.2)', 'density, momentum, energy of C at 1.3 B_min', err(6:8)
    if (maxval(err(1:2)) > 1e-12_dp) error stop 'FAIL: eigenfunctions'
    if (maxval(err(3:5)) > 1e-13_dp) error stop 'FAIL: conservation at B_min'
    if (maxval(err(6:8)) > 1e-8_dp) error stop 'FAIL: conservation at 1.3 B_min'
    print '(a)', 'All tests passed!'
contains
    subroutine moments(rr, e)
        real(dp), intent(in) :: rr
        real(dp), intent(out) :: e(3)
        real(dp) :: en(nv, nmu)
        call weights(rr)
        hq = cmplx(re - 0.5_dp, im - 0.5_dp, dp)*sf
        call dougherty_apply(nu, v, y, rr, 0.0_dp, j0, j1, w, sf, lv, dy, hq, c)
        en = spread(v**2/2, 2, nmu) + spread(y*rr, 1, nv)
        e(1) = abs(sum(w*c))/sum(abs(w*c))
        e(2) = abs(sum(w*spread(v, 2, nmu)*c))/sum(abs(w*spread(v, 2, nmu)*c))
        e(3) = abs(sum(w*en*c))/sum(abs(w*en*c))
    end subroutine moments
    !> w: int X h = sum w X Q with h = sqrt(F_shape) Q, F_M normalised to 1;
    !> sf = exp(-v^2/4 - mu B/2) at B = r B_min (B_min = 1).
    subroutine weights(rr)
        real(dp), intent(in) :: rr
        integer :: i
        do k = 1, nmu
            do i = 1, nv
                sf(i, k) = exp(-v(i)**2/4 - y(k)*rr/2)
                w(i, k) = wx(i)/sqrt(pi)*wy(k)*rr*exp(y(k)*(1 - rr))/sf(i, k)
            end do
        end do
    end subroutine weights
end program test_gk_dougherty
