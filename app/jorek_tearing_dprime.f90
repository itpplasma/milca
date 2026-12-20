program jorek_tearing_dprime
    ! Cylindrical oracle for the wall dependence of JOREK's 2/1 tearing growth
    ! (docs/jorek-vacuum-response.md, gate 1). JOREK's analytic FF'(psi_n) =
    ! FF0 (1 - psi_n) in the large-aspect-ratio cylinder gives j ~ J0(k r/a),
    ! k = j_0,1, and q = F0 k x/(R0 FF0 J1(k x)), x = r/a. Prints r_s Delta'
    ! for ideal walls at b/a, the constant-psi ratio (Delta'/Delta'_inf)^(4/5)
    ! and the FKR growth rate in JOREK units (time sqrt(mu0 rho0), rho = 1).
    ! Arguments key=value: F0=10 FF0=1.173 R0=10 amin=1 m=2 n=1 nx=20001
    ! eps=1e-9 (jump of psi' at x_s -+ eps, error 1e-5 relative).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_cylinder_stability, only: cyl_resonant_surface, &
        cyl_tearing_delta_prime, CYL_OK
    implicit none
    real(dp), parameter :: pi = 3.14159265358979323846_dp
    real(dp), parameter :: j01 = 2.404825557695772768621631879_dp
    real(dp), parameter :: walls(10) = [1.0_dp, 1.01_dp, 1.02_dp, 1.05_dp, &
        1.1_dp, 1.2_dp, 1.5_dp, 2.0_dp, 4.0_dp, huge(1.0_dp)]
    real(dp), parameter :: etas(3) = [1e-5_dp, 1e-6_dp, 1e-7_dp]
    character(len=256) :: arg, key, val
    real(dp), allocatable :: q(:), dcur(:)
    real(dp) :: f0, ff0, r0, amin, eps, x, aq, xs, z, dqdx, fprime, cfkr
    real(dp) :: rd(size(walls)), dp_inf, dp_fix, g_inf, g_fix, delta, gap
    integer :: i, k, m, n, nx, rc
    logical :: found

    f0 = 10; ff0 = 1.173_dp; r0 = 10; amin = 1
    m = 2; n = 1; nx = 20001; eps = 1e-9_dp
    do i = 1, command_argument_count()
        call get_command_argument(i, arg)
        k = index(arg, '=')
        if (k == 0) error stop 'jorek_tearing_dprime: arguments are key=value'
        key = arg(:k - 1)
        val = arg(k + 1:)
        select case (trim(key))
        case ('F0'); read (val, *) f0
        case ('FF0'); read (val, *) ff0
        case ('R0'); read (val, *) r0
        case ('amin'); read (val, *) amin
        case ('m'); read (val, *) m
        case ('n'); read (val, *) n
        case ('nx'); read (val, *) nx
        case ('eps'); read (val, *) eps
        case default
            error stop 'jorek_tearing_dprime: unknown argument'
        end select
    end do
    if (f0 <= 0 .or. ff0 <= 0 .or. r0 <= 0 .or. amin <= 0 .or. nx < 8) &
        error stop 'jorek_tearing_dprime: invalid argument'

    ! q and the normalised current gradient J' = -(R0 FF0 k/F0) J1(k x).
    aq = f0*j01/(r0*ff0)
    allocate (q(nx), dcur(nx))
    q(1) = 2*f0/(r0*ff0)
    dcur(1) = 0
    do i = 2, nx
        x = real(i - 1, dp)/real(nx - 1, dp)
        q(i) = aq*x/bessel_j1(j01*x)
        dcur(i) = -(r0*ff0*j01/f0)*bessel_j1(j01*x)
    end do
    call cyl_resonant_surface(nx, q, m, n, xs, found)
    if (.not. found) error stop 'jorek_tearing_dprime: no resonant surface'
    do i = 1, size(walls)
        call cyl_tearing_delta_prime(nx, q, dcur, m, n, walls(i), eps, xs, &
            rd(i), rc)
        if (rc /= CYL_OK) error stop 'jorek_tearing_dprime: Delta'' failed'
    end do
    z = j01*xs
    dqdx = aq*(2*bessel_j1(z) - z*bessel_j0(z))/bessel_j1(z)**2
    print '(a,4f9.4)', 'q(0) q(a) x_s s(x_s): ', q(1), q(nx), xs, xs*dqdx*n/m
    print '(a)', '   b/a     r_s Delta''   (Delta''/Delta''_inf)^(4/5)'
    do i = 1, size(walls)
        if (walls(i) < 10) then
            print '(f7.3,f12.5,f12.5)', walls(i), rd(i), ratio(rd(i))
        else
            print '(a7,f12.5,f12.5)', 'inf', rd(i), ratio(rd(i))
        end if
    end do

    ! Constant-psi FKR rate gamma = (C Delta')^(4/5) eta^(3/5) (F'^2/rho)^(1/5),
    ! C = Gamma(1/4)/(2 pi Gamma(3/4)), F' = d(k.B)/dr at r_s, and the layer
    ! width delta = (gamma eta rho/F'^2)^(1/4). eta/(gamma (a - r_s)^2)
    ! compares resistive diffusion across the gap with the growth time.
    cfkr = gamma(0.25_dp)/(2*pi*gamma(0.75_dp))
    fprime = f0*real(n*n, dp)*dqdx/(real(m, dp)*r0*r0*amin)
    dp_inf = rd(size(walls))/(xs*amin)
    dp_fix = rd(1)/(xs*amin)
    gap = (1 - xs)*amin
    print '(a)', '   eta     gamma_inf   gamma_fix   delta/a  Delta''delta  ' &
        //'eta/(gamma_fix gap^2)'
    do i = 1, size(etas)
        g_inf = fkr(dp_inf, etas(i))
        g_fix = fkr(dp_fix, etas(i))
        delta = (g_inf*etas(i)/fprime**2)**0.25_dp
        print '(es8.1,2es12.4,2f10.4,f12.4)', etas(i), g_inf, g_fix, &
            delta/amin, dp_inf*delta, etas(i)/(g_fix*gap*gap)
    end do
contains
    real(dp) function ratio(r)
        real(dp), intent(in) :: r
        ratio = (max(r, 0.0_dp)/rd(size(walls)))**0.8_dp
    end function
    real(dp) function fkr(dprime, eta)
        real(dp), intent(in) :: dprime, eta
        fkr = (cfkr*max(dprime, 0.0_dp))**0.8_dp*eta**0.6_dp*fprime**0.4_dp
    end function
end program
