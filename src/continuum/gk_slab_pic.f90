!> GK0 in the particle (delta-f) representation: the electrostatic slab of
!! milca_gk_slab with markers drawn from the Maxwellian instead of Gauss
!! nodes. Marker p carries the complex amplitude a_p of the gyrocentre
!! distribution of one Fourier mode along its unperturbed characteristic,
!!   da_p/dt = -i k_par v_p a_p - i (k_par v_p - omega_T,p) J0_p phi,
!!   phi = (sum_p J0_p a_p/N)/(1 + 1/tau - Gamma0),
!! with Gamma0 = exp(-b) I0(b) exact. The complex frequency is
!! i d log(phi)/dt over the late window, where the most unstable mode
!! dominates; its scatter over seeds is the statistical error, O(N^-1/2).
!! Without drive (omega_star = 0) the marker system conserves the discrete
!! energy (6) of docs/gyrokinetics.md,
!!   W = sum_p |a_p|^2/N + (1 + 1/tau - Gamma0) |phi|^2,
!! exactly in time, so its defect measures the integrator alone.
module milca_gk_slab_pic
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use fortnum_rng, only: rng_t, rng_seed, rng_uniform, rng_normal
    use fortnum_status, only: fortnum_status_t
    use fortnum_special_bessel, only: bessel_in_scaled
    use milca_gk_slab, only: gk_slab_t
    implicit none
    private
    public :: gk_slab_pic_frequency, gk_slab_pic_energy
contains
    !> omega from n markers of seed, RK4 steps dt up to t_end, fitted on the
    !> last fifth of the run.
    subroutine gk_slab_pic_frequency(p, n, seed, dt, t_end, omega, status)
        type(gk_slab_t), intent(in) :: p
        integer, intent(in) :: n
        integer(int64), intent(in) :: seed
        real(dp), intent(in) :: dt, t_end
        complex(dp), intent(out) :: omega
        integer, intent(out) :: status
        real(dp), allocatable :: v(:), j0(:), om(:)
        complex(dp), allocatable :: a(:), k1(:), k2(:), k3(:), k4(:)
        complex(dp) :: phi_a, phi_b
        real(dp) :: den, t, t_a
        integer :: nstep, s, s_a
        status = 1
        call markers(p, n, seed, v, j0, om, den)
        allocate (a(n), k1(n), k2(n), k3(n), k4(n))
        a = j0
        nstep = nint(t_end/dt)
        s_a = nstep - nstep/5
        phi_a = 0; t_a = 0
        do s = 1, nstep
            call rk4(p, v, j0, om, den, dt, a, k1, k2, k3, k4)
            ! Renormalise: only the logarithmic derivative is used.
            if (mod(s, 100) == 0) then
                phi_b = field(a)
                a = a/abs(phi_b)
                if (s >= s_a .and. phi_a /= 0) phi_a = phi_a/abs(phi_b)
            end if
            if (s == s_a) then
                phi_a = field(a); t_a = s*dt
            end if
        end do
        phi_b = field(a); t = nstep*dt
        omega = (0, 1)*log(phi_b/phi_a)/(t - t_a)
        status = 0
    contains
        complex(dp) function field(x) result(f)
            complex(dp), intent(in) :: x(:)
            f = sum(j0*x)/(n*den)
        end function field
    end subroutine gk_slab_pic_frequency

    !> Energy W at t = 0 and t = t_end of the run of gk_slab_pic_frequency.
    subroutine gk_slab_pic_energy(p, n, seed, dt, t_end, w0, w1)
        type(gk_slab_t), intent(in) :: p
        integer, intent(in) :: n
        integer(int64), intent(in) :: seed
        real(dp), intent(in) :: dt, t_end
        real(dp), intent(out) :: w0, w1
        real(dp), allocatable :: v(:), j0(:), om(:)
        complex(dp), allocatable :: a(:), k1(:), k2(:), k3(:), k4(:)
        real(dp) :: den
        integer :: s
        call markers(p, n, seed, v, j0, om, den)
        allocate (a(n), k1(n), k2(n), k3(n), k4(n))
        a = j0
        w0 = energy()
        do s = 1, nint(t_end/dt)
            call rk4(p, v, j0, om, den, dt, a, k1, k2, k3, k4)
        end do
        w1 = energy()
    contains
        real(dp) function energy() result(w)
            w = sum(abs(a)**2)/n + den*abs(sum(j0*a)/(n*den))**2
        end function energy
    end subroutine gk_slab_pic_energy

    subroutine markers(p, n, seed, v, j0, om, den)
        type(gk_slab_t), intent(in) :: p
        integer, intent(in) :: n
        integer(int64), intent(in) :: seed
        real(dp), allocatable, intent(out) :: v(:), j0(:), om(:)
        real(dp), intent(out) :: den
        type(rng_t) :: g
        type(fortnum_status_t) :: st
        real(dp) :: u, y
        integer :: i
        call rng_seed(g, seed, st)
        allocate (v(n), j0(n), om(n))
        do i = 1, n
            call rng_normal(g, v(i))
            call rng_uniform(g, u)
            y = -log(1 - u)
            j0(i) = bessel_j0(sqrt(2*p%b*y))
            om(i) = p%omega_star*(1 + p%eta*(v(i)**2/2 + y - 1.5_dp))
        end do
        den = 1 + 1/p%tau - bessel_in_scaled(0, p%b)
    end subroutine markers

    subroutine rk4(p, v, j0, om, den, dt, a, k1, k2, k3, k4)
        type(gk_slab_t), intent(in) :: p
        real(dp), intent(in) :: v(:), j0(:), om(:), den, dt
        complex(dp), intent(inout) :: a(:)
        complex(dp), intent(out) :: k1(:), k2(:), k3(:), k4(:)
        call rhs(a, k1)
        call rhs(a + dt/2*k1, k2)
        call rhs(a + dt/2*k2, k3)
        call rhs(a + dt*k3, k4)
        a = a + dt/6*(k1 + 2*k2 + 2*k3 + k4)
    contains
        subroutine rhs(x, dx)
            complex(dp), intent(in) :: x(:)
            complex(dp), intent(out) :: dx(:)
            complex(dp) :: f
            f = sum(j0*x)/(size(x)*den)
            dx = -(0, 1)*p%k_par*v*x - (0, 1)*(p%k_par*v - om)*j0*f
        end subroutine rhs
    end subroutine rk4
end module milca_gk_slab_pic
