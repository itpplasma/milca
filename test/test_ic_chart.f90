program test_ic_chart
    ! Field, edge and volume of a plane that is read from a G-EQDSK file against the formulas of the
    ! Solov'ev equilibrium in the file. The chart of the file ends at 0.99 of the poloidal flux.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_chart_file, only: chart_file_read
    use milca_flux_chart, only: flux_equilibrium_t
    use milca_ic_section
    implicit none
    type(ic_solovev_t), parameter :: exact = ic_solovev_t(1.7_dp, 0.5_dp, 1.4_dp, 2.0_dp, 2.1_dp)
    character(*), parameter :: file = 'ic_chart.eqdsk'
    class(flux_equilibrium_t), allocatable, target :: source
    type(ic_chart_t) :: chart
    type(ic_contour_t) :: c
    character(200) :: reason
    real(dp) :: unit, rho, label, b(3), b0(3), off(3), volume, reference
    logical :: axisymmetric
    integer :: nfp, status, i, k
    call write_file()
    call chart_file_read(file, source, nfp, unit, axisymmetric, status, reason)
    if (status /= 0) error stop 'file'
    call ic_chart(source, 1, unit, 0.3_dp, axisymmetric, chart)
    off = 0; volume = 0; reference = 0
    do i = 1, 200
        rho = (i - 0.5_dp)/200
        call chart%contour(rho, 64, c)
        volume = volume + sum(c%weight)/200
        do k = 1, 64, 7
            call chart%place(c%at(:, k), label, b)
            call exact%place(c%at(:, k), unit, b0)
            off(1) = max(off(1), abs(label - rho)); off(2) = max(off(2), norm2(b - b0))
        end do
        call exact%contour(rho*sqrt(0.99_dp), 64, c)
        reference = reference + sqrt(0.99_dp)*sum(c%weight)/200
    end do
    call chart%contour(1.0_dp, 64, c)
    do k = 1, 64
        call exact%place(c%at(:, k), label, b0)
        off(3) = max(off(3), abs(label - sqrt(0.99_dp)))
    end do
    print '(a, 3es10.2, a, 2f10.5)', 'label, field [T], edge', off, ' volume [m^3]', volume, reference
    ! Splines on a grid of h = 0.012 m: h^3 d^4 psi/dR^4 is 2.5e-6, and the field is psi'/R
    if (off(1) > 1.0e-8_dp) error stop 'label of a point of the contour'
    if (off(2) > 1.0e-4_dp) error stop 'field'
    if (off(3) > 1.0e-5_dp) error stop 'edge'
    if (abs(volume/reference - 1) > 1.0e-4_dp) error stop 'volume'
    print '(a)', 'PASS'
contains
    subroutine write_file()
        integer, parameter :: n = 129
        real(dp), parameter :: pi = acos(-1.0_dp)
        real(dp) :: r(n), z(n), psi(n, n), q(n), zero(n), slope, edge, s, t
        integer :: io, i, j
        associate (r0 => exact%major, a => exact%minor, k => exact%elongation, f => exact%field, &
                q0 => exact%safety/exact%elongation)
            r = [(0.8_dp + 1.55_dp*(i - 1)/(n - 1), i=1, n)]
            z = [(-1.0_dp + 2.0_dp*(i - 1)/(n - 1), i=1, n)]
            do j = 1, n
                psi(:, j) = f/(2*q0)*((r*z(j)/(r0*k))**2 + (r**2 - r0**2)**2/(4*r0**2))
            end do
            edge = f/(2*q0)*((r0 + a)**2 - r0**2)**2/(4*r0**2)
            do i = 1, n
                s = sqrt((i - 1.0_dp)/(n - 1))*((r0 + a)**2 - r0**2)
                q(i) = 0
                do j = 1, 400
                    t = 2*pi*(j - 0.5_dp)/400
                    q(i) = q(i) + k*q0*r0**3/(r0**2 + s*cos(t))**1.5_dp/400
                end do
            end do
            slope = -f/(2*q0)*(2/(r0*k)**2 + 2/r0**2)/(4.0e-7_dp*pi)
            zero = 0
            open (newunit=io, file=file, status='replace', action='write')
            write (io, '(a48, 3i4)') 'solovev', 0, n, n
            ! The current of the formulas flows against the toroidal angle
            write (io, '(5es16.9)') r(n) - r(1), 2.0_dp, r0, r(1), 0.0_dp, r0, 0.0_dp, 0.0_dp, edge, f, &
                -1.0e6_dp, 0.0_dp, 0.0_dp, r0, 0.0_dp, 0.0_dp, 0.0_dp, edge, 0.0_dp, 0.0_dp
            write (io, '(5es16.9)') zero + f*r0
            write (io, '(5es16.9)') [(slope*edge*((i - 1.0_dp)/(n - 1) - 1), i=1, n)]
            write (io, '(5es16.9)') zero
            write (io, '(5es16.9)') zero + slope
            write (io, '(5es16.9)') psi
            write (io, '(5es16.9)') q
            write (io, '(2i5)') 0, 0
            close (io)
        end associate
    end subroutine write_file
end program test_ic_chart
