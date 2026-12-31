!> Plasma of the edge model at the places of measurement, with slopes in (R, Z) and
!> derivatives in the coefficients, as a fit of the coefficients to probes needs it
!> (docs/transport-3d.md).
module milca_edge_probes
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_field_aligned_mesh, only: fa_mesh_t
    implicit none
    private
    public :: probe_table_t, probe_read, probe_weights, probe_write, sheath_density, along_strip

    !> Quantities of the table, in the order of its columns.
    integer, parameter, public :: P_NE = 1, P_TE = 2, P_TI = 3, P_FLOW = 4, P_PHI = 5

    type :: probe_table_t
        real(dp), allocatable :: x(:, :)              !< (R [m], phi, Z [m]; point)
        character(len=32), allocatable :: surface(:)  !< name of the wall, empty in the plasma
        !> Value, slopes in R and Z and derivatives in ln of the coefficients of the
        !> quantities, (1:3 + coefficients, quantity, point).
        real(dp), allocatable :: v(:, :, :)
    end type
contains

    !> Rows of r_m,phi_rad,z_m,surface.
    subroutine probe_read(file, t, ok)
        character(len=*), intent(in) :: file
        type(probe_table_t), intent(out) :: t
        logical, intent(out) :: ok
        character(len=256) :: line
        character(len=32) :: surface
        real(dp) :: x(3)
        integer :: in, io
        allocate (t%x(3, 0), t%surface(0))
        open (newunit=in, file=file, status='old', action='read', iostat=io)
        ok = io == 0
        if (.not. ok) return
        read (in, '(a)', iostat=io) line
        ok = io == 0 .and. line == 'r_m,phi_rad,z_m,surface'
        do while (ok)
            read (in, '(a)', iostat=io) line
            if (io /= 0) exit
            surface = ''
            read (line, *, iostat=io) x, surface
            ! A row that ends with the comma of an empty name is complete.
            if (is_iostat_end(io)) read (line, *, iostat=io) x
            ok = io == 0
            t%x = reshape([t%x, x], [3, size(t%x, 2) + 1])
            t%surface = [character(len=32) :: t%surface, surface]
        end do
        close (in)
    end subroutine probe_read

    !> Weights w(:, 1:3) of the nodes near for the value and the slopes in R and Z at (r, z):
    !> the plane through them with the least squares, exact for a linear function. The weight
    !> of a node ends 1.5 cells away, or further next to the wall where less than a plane
    !> would remain. The field has to be axisymmetric.
    subroutine probe_weights(m, r, z, near, w, ok)
        type(fa_mesh_t), intent(in) :: m
        real(dp), intent(in) :: r, z
        integer, allocatable, intent(out) :: near(:)
        real(dp), allocatable, intent(out) :: w(:, :)
        logical, intent(out) :: ok
        real(dp) :: h(2), reach, a(3, 3), inv(3, 3), det, p(3)
        real(dp), allocatable :: d(:, :), g(:)
        integer :: i, j
        ok = m%stored == 1
        allocate (near(0), w(0, 3))
        if (.not. ok) return
        h = [m%grid%r(2, 1) - m%grid%r(1, 1), m%grid%z(2, 1) - m%grid%z(1, 1)]
        d = reshape([((m%x(1, i) - r)/h(1), (m%x(3, i) - z)/h(2), i=1, m%n)], [2, m%n])
        reach = 1.5_dp
        do while (reach < 7)
            near = pack([(i, i=1, m%n)], maxval(abs(d), 1) < reach)
            g = product((1 - (d(:, near)/reach)**2)**2, 1)
            a = 0
            do i = 1, size(near)
                p = [1.0_dp, d(:, near(i))]
                do j = 1, 3
                    a(:, j) = a(:, j) + g(i)*p*p(j)
                end do
            end do
            det = a(1, 1)*(a(2, 2)*a(3, 3) - a(2, 3)**2) - a(1, 2)*(a(1, 2)*a(3, 3) - &
                a(2, 3)*a(1, 3)) + a(1, 3)*(a(1, 2)*a(2, 3) - a(2, 2)*a(1, 3))
            if (det > 1e-3_dp*a(1, 1)**3) exit
            reach = 1.3_dp*reach
        end do
        ok = reach < 7
        if (.not. ok) return
        inv(:, 1) = [a(2, 2)*a(3, 3) - a(2, 3)**2, a(1, 3)*a(2, 3) - a(1, 2)*a(3, 3), &
            a(1, 2)*a(2, 3) - a(1, 3)*a(2, 2)]
        inv(:, 2) = [inv(2, 1), a(1, 1)*a(3, 3) - a(1, 3)**2, a(1, 2)*a(1, 3) - a(1, 1)*a(2, 3)]
        inv(:, 3) = [inv(3, 1), inv(3, 2), a(1, 1)*a(2, 2) - a(1, 2)**2]
        inv = inv/det
        deallocate (w)
        allocate (w(size(near), 3))
        do i = 1, size(near)
            w(i, :) = g(i)*matmul(inv, [1.0_dp, d(:, near(i))])/[1.0_dp, h]
        end do
    end subroutine probe_weights

    !> Value and slope along the wall of the positive f(1, :) at the length at, linear in its
    !> logarithm between the middles s of the strips, and of its derivatives f(2:, :).
    pure subroutine along_strip(s, f, at, value, slope)
        real(dp), intent(in) :: s(:), f(:, :), at
        real(dp), intent(out) :: value(:), slope
        real(dp) :: t, ln(2)
        integer :: k
        k = max(1, min(count(s <= at), size(s) - 1))
        t = min(max((at - s(k))/(s(k + 1) - s(k)), 0.0_dp), 1.0_dp)
        ln = log(max(f(1, k:k + 1), tiny(1.0_dp)))
        value(1) = exp((1 - t)*ln(1) + t*ln(2))
        ! d ln f / d ln(coefficient) of the two strips.
        value(2:) = value(1)*((1 - t)*f(2:, k)/max(f(1, k), tiny(1.0_dp)) + &
            t*f(2:, k + 1)/max(f(1, k + 1), tiny(1.0_dp)))
        slope = value(1)*(ln(2) - ln(1))/(s(k + 1) - s(k))
    end subroutine along_strip

    !> Density at the sheath n = flux/c_s, c_s^2 = e (Te + Ti)/mass, for the flux of ions along
    !> the field [1/(m^2 s)] and the temperatures [eV], all with their derivatives.
    pure function sheath_density(flux, te, ti, qe, mass) result(n)
        real(dp), intent(in) :: flux(:), te(:), ti(:), qe, mass
        real(dp) :: n(size(flux))
        n(1) = flux(1)/sqrt(qe*(te(1) + ti(1))/mass)
        n(2:) = n(1)*(flux(2:)/flux(1) - (te(2:) + ti(2:))/(2*(te(1) + ti(1))))
    end function sheath_density

    !> Rows of point, derivative and the quantities. derivative is value, r, z or ln_ and the
    !> name of a coefficient.
    subroutine probe_write(file, names, t)
        character(len=*), intent(in) :: file, names(:)
        type(probe_table_t), intent(in) :: t
        character(len=40) :: kind(3 + size(names))
        integer :: out, i, k
        kind(:3) = [character(len=40) :: 'value', 'r', 'z']
        kind(4:) = 'ln_'//names
        open (newunit=out, file=file, status='replace', action='write')
        write (out, '(a)') 'point,derivative,ne_m3,te_ev,ti_ev,flow_m_s,potential_v'
        do i = 1, size(t%v, 3)
            do k = 1, size(kind)
                write (out, '(i0,",",a,5(",",es23.16))') i, trim(kind(k)), t%v(k, :, i)
            end do
        end do
        close (out)
    end subroutine probe_write
end module milca_edge_probes
