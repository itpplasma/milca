!> Neoclassical ions on closed axisymmetric surfaces as input of the fluid transport
!> (docs/transport-3d.md): heat diffusivity and coefficient k of the poloidal flow.
module milca_core_closure
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_bootstrap_current, only: bootstrap_surface_t, bootstrap_average, &
        bootstrap_coefficients, bootstrap_collisionality
    use milca_coulomb_logarithm, only: coulomb_electron, coulomb_ion
    use milca_edge_field, only: edge_field_t, FIELD_OK
    use milca_profile_transport_leaves, only: flux_axisymmetric, flux_ripple
    implicit none
    private
    public :: closed_surface_t, surface_follow, neoclassical_ions
    public :: ripple_t, ripple_conduction

    real(dp), parameter :: pi = acos(-1.0_dp), qe = 1.602176634e-19_dp, &
        eps0 = 8.8541878128e-12_dp, me = 9.1093837e-31_dp

    type :: closed_surface_t
        type(bootstrap_surface_t) :: average
        real(dp) :: q = 0, major = 0, minor = 0
        !> Inverse aspect ratio from the poloidal length over that around the torus, and length of
        !> the field line per poloidal turn over 2 pi [m] [Rozhansky et al. 2009, Sec. 3].
        real(dp) :: slender = 0, connection = 0
    end type closed_surface_t

    !> Closed laws of the profile solver for trapped particles in a ripple
    !> (docs/profile-transport.md, (P6)).
    type :: ripple_t
        !> Effective ripple to the power 3/2, toroidal harmonic of |B|/B over the inverse aspect
        !> ratio, E_r in units of T_i/(e minor).
        real(dp) :: ripple = 0, harmonic = 1, electric = 2
        real(dp) :: major = 0, minor = 0, field = 0 !! [m], [T]
    end type ripple_t
contains

    !> Averages on the surface through (r, z) = start about the axis from one poloidal turn of
    !> its field line in steps of the toroidal angle.
    subroutine surface_follow(field, axis, start, step, surface, ok)
        class(edge_field_t), intent(in) :: field
        real(dp), intent(in) :: axis(2), start(2), step
        type(closed_surface_t), intent(out) :: surface
        logical, intent(out) :: ok
        integer, parameter :: turns = 40
        real(dp), allocatable :: b(:, :), w(:, :)
        real(dp) :: x(2), old(2), k(2, 4), at(3), full, turned, last, radius(2), part(2)
        integer :: i, n
        n = ceiling(2*pi*turns/step)
        allocate (b(0:n, 1), w(0:n, 1), source=0.0_dp)
        x = start; turned = 0; full = 0; radius = start(1); part = 0
        do i = 0, n
            call slope(x, k(:, 1), at)
            if (.not. ok) return
            b(i, 1) = norm2(at)
            ! dl/B over the toroidal angle, half of it at the start.
            w(i, 1) = step*x(1)/abs(at(2))*merge(0.5_dp, 1.0_dp, i == 0)
            radius = [min(radius(1), x(1)), max(radius(2), x(1))]
            old = x
            call slope(x + step/2*k(:, 1), k(:, 2), at)
            if (ok) call slope(x + step/2*k(:, 2), k(:, 3), at)
            if (ok) call slope(x + step*k(:, 3), k(:, 4), at)
            if (.not. ok) return
            x = x + step/6*(k(:, 1) + 2*k(:, 2) + 2*k(:, 3) + k(:, 4))
            last = atan2((old(1) - axis(1))*(x(2) - axis(2)) - (old(2) - axis(2))*(x(1) - &
                axis(1)), dot_product(old - axis, x - axis))
            turned = turned + last
            if (abs(turned) < 2*pi) then
                part = part + norm2(x - old)*[1.0_dp, (x(1) + old(1))/2]
                cycle
            end if
            ! The turn ends within this step, where the line is back at its start.
            full = 1 - (abs(turned) - 2*pi)/abs(last)
            w(i, 1) = w(i, 1)*(1 + full)/2
            w(0, 1) = w(0, 1)*(1 + full)
            surface%q = (i + full)*step/(2*pi)
            part = part + full*norm2(x - old)*[1.0_dp, (x(1) + old(1))/2]
            exit
        end do
        ok = surface%q > 0
        if (.not. ok) return
        surface%slender = part(1)**2/(2*pi*part(2))
        surface%connection = sum(b(:i, 1)*w(:i, 1))/(2*pi)
        surface%major = sum(radius)/2; surface%minor = (radius(2) - radius(1))/2
        associate (a => surface%average)
            call bootstrap_average(b(:i, :), w(:i, :), a)
            a%iota = 1/surface%q
            ! int B dl = 2 pi (q G + I) over the turn
            a%g = sum(b(:i, :)**2*w(:i, :))/(2*pi*surface%q)
        end associate
    contains
        subroutine slope(y, dy, c)
            real(dp), intent(in) :: y(2)
            real(dp), intent(out) :: dy(2), c(3)
            integer :: status
            call field%eval([y(1), 0.0_dp, y(2)], c, status)
            ok = status == FIELD_OK .and. abs(c(2)) > 0
            dy = 0
            if (ok) dy = y(1)*[c(1), c(3)]/c(2)
        end subroutine slope
    end subroutine surface_follow

    !> Heat diffusivity [m^2/s] by Chang and Hinton and k of n u_theta ~ k dT_i/dr by Redl et
    !> al. for ions of charge 1 and mass [kg] with n [m^-3] and T [eV].
    subroutine neoclassical_ions(surface, mass, n, te, ti, chi, k)
        type(closed_surface_t), intent(in) :: surface
        real(dp), intent(in) :: mass, n, te, ti
        real(dp), intent(out) :: chi, k
        real(dp) :: nue, nui, qr, log_i, l31, l32, alpha, eps, coll, star, step
        call bootstrap_collisionality(surface%average, 0.0_dp, n, te, 1.0_dp, nue, qr)
        call coulomb_ion(n, ti, 1.0_dp, log_i)
        nui = 4.90e-18_dp*qr*n*log_i/ti**2
        call bootstrap_coefficients(surface%average%trapped, nue, nui, 1.0_dp, l31, l32, alpha)
        k = -alpha
        eps = surface%minor/surface%major
        coll = qe**2.5_dp/(12*pi**1.5_dp*eps0**2*sqrt(mass))
        star = surface%q*surface%major*sqrt(mass/qe)/eps**1.5_dp
        step = surface%q**2*2*mass/(qe*(surface%average%g/surface%major)**2)/eps**1.5_dp
        ! The flux through the area 1/n for a difference of 1 eV about T_i.
        call flux_axisymmetric(ti + 0.5_dp, n, ti - 0.5_dp, n, 1/n, coll, star, step, eps, &
            1.0_dp, log_i, chi)
    end subroutine neoclassical_ions

    !> Heat diffusivities [m^2/s] of electrons and ions of charge 1 on the surface of radius [m].
    subroutine ripple_conduction(r, radius, mass, n, te, ti, chi)
        type(ripple_t), intent(in) :: r
        real(dp), intent(in) :: radius, mass, n, te, ti
        real(dp), intent(out) :: chi(2)
        real(dp) :: log_e, log_i, rate, square, root, gam
        call coulomb_electron(n, te, log_e)
        call coulomb_ion(n, ti, 1.0_dp, log_i)
        rate = qe**2.5_dp/(12*pi**1.5_dp*eps0**2)
        square = r%ripple/(r%field*r%major)**2
        root = 1.22_dp*r%harmonic**2*(radius/r%major)**1.5_dp/sqrt(r%field*r%major) &
            *(r%minor/r%electric)**1.5_dp
        ! The fluxes through the area 1/n for a difference of 1 eV.
        call flux_ripple(te + 0.5_dp, ti + 0.5_dp, n, te - 0.5_dp, ti - 0.5_dp, n, 1/n, &
            21.45_dp*square, 36*square, root, rate*sqrt(2/me), rate/sqrt(mass), 1.0_dp, log_e, &
            log_i, chi(1), chi(2), gam)
    end subroutine ripple_conduction
end module milca_core_closure
