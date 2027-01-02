# Multi-region relaxed equilibrium (MRxMHD)

## Question

Find stepped-pressure equilibria with islands and chaotic regions in fixed and
free boundary: N relaxed regions separated by ideal interfaces, each region a
Beltrami field at constant pressure, the interfaces in total-pressure balance.
The model is that of SPEC and SPECTRE [SP26]. The solver reads and writes
SPECTRE input files, so that both codes run the same cases, and uses exact
derivatives, so that the interface Newton iteration and its sensitivities
come from one source.

## Model

Regions $\mathcal V_i$, $i=1..N$. $\mathcal V_1$ contains the magnetic axis
and is bounded by the interface $\mathcal I_1$. $\mathcal V_i$, $i>1$, lies
between $\mathcal I_{i-1}$ and $\mathcal I_i$, and $\mathcal I_N$ is the
plasma boundary. In free boundary a vacuum region $\mathcal V_{N+1}$ lies
between $\mathcal I_N$ and a fixed computational boundary $\mathcal D$. The
energy functional [M12 §II] is

$$F=\sum_{i}\Big[\int_{\mathcal V_i}\Big(\frac{p_i}{\gamma-1}+\frac{B^2}{2\mu_0}\Big)dV-\frac{\mu_i}{2\mu_0}\Big(\int_{\mathcal V_i}A\cdot B\,dV-H_i\Big)\Big], \tag{1}$$

with $B=\nabla\times A$, adiabatic index $\gamma$, $p_iV_i^\gamma$ fixed for
the volume $V_i$ of $\mathcal V_i$, target helicity $H_i$, and the sum over
all regions ($p_{N+1}=0$ and no helicity term in vacuum). The toroidal and
poloidal fluxes $\Psi_{t,i},\Psi_{p,i}$ through $\mathcal V_i$ are imposed
through the interface values of $A$. Variation in $A$ at fixed geometry gives
in every region

$$\nabla\times B=\mu_i B,\qquad B\cdot n=0 \text{ on its interfaces},\qquad B \text{ regular at the axis in } \mathcal V_1, \tag{2}$$

with $\mu_{N+1}=0$. Variation of $\mathcal I_i$ along its normal $n$ gives the
force

$$f_i=\Big[\!\Big[\,p+\frac{B^2}{2\mu_0}\Big]\!\Big]_{\mathcal I_i}=0. \tag{3}$$

The constraints per region are one of

- (a) $\Psi_t$, $\Psi_p$ ($i>1$) and $\mu$ (SPECTRE `lconstraint` 0),
- (b) $\Psi_t$ and the rotational transform on its interfaces (`lconstraint` 1),
- (c) $\Psi_t$, the enclosed toroidal current and the interface sheet currents (`lconstraint` 3),
- (d) $\Psi_t$ and $H$ (`lconstraint` 2).

In $\mathcal V_{N+1}$ the fluxes follow from the net toroidal plasma current
$I_\mathrm{tor}$ (SPECTRE `curtor`) and the poloidal coil current linked by the
torus $I_\mathrm{pol}$ (`curpol`). On $\mathcal D$

$$B\cdot n=(B_\mathrm{coil}+B_\mathrm{plasma})\cdot n, \tag{4}$$

$B_\mathrm{coil}$ the Biot–Savart field of the coils and $B_\mathrm{plasma}$
the field of the plasma currents, by virtual casing of the tangential field on
$\mathcal I_N$ [F20 §II]. $B_\mathrm{plasma}=0$ in the vacuum gates M1–M3.
$B_\mathrm{coil}\cdot n$ is evaluated at the quadrature points of
$\mathcal D$ and enters at the resolution of the field basis.

### Boundary-integral exterior (X2)

Alternatively $\mathcal I_N$ is free in the unbounded exterior $\mathcal E$
([roadmap](equilibrium-roadmap.md) X2), without $\mathcal D$. In $\mathcal E$
the plasma field $B-B_\mathrm{coil}$ is curl- and divergence-free and decays.
The first cohomology of $\mathcal E$ is spanned by the poloidal loop on
$\mathcal I_N$, so

$$B=B_e+\nabla u,\qquad B_e=B_\mathrm{coil}+c\,b_I,\qquad c=\mu_0I_\mathrm{tor}, \tag{10}$$

$b_I$ the field of a closed filament along the axis, inside $\mathcal I_N$,
scaled to $\oint b_I\cdot\partial_\theta X\,d\theta=1$ on $\mathcal I_N$, and
$u$ harmonic, single valued and $O(1/r)$. $B\cdot n=0$ on $\mathcal I_N$, $n$
out of the plasma, gives the exterior Neumann problem, which Green's identity
turns into the direct boundary integral equation with the single- and
double-layer operators $S$, $K$:

$$\partial_nu=g=-B_e\cdot n,\qquad\big(\tfrac12-K\big)u=-S\,g \quad\text{on }\mathcal I_N. \tag{11}$$

On $\mathcal I_N$ the exterior field is tangential,

$$B=B_e-(B_e\cdot n)\,n+\nabla_su, \tag{12}$$

and (3) at $\mathcal I_N$ with $p_{N+1}=0$ reads

$$f_N=\frac{|B|^2_\mathcal E}{2\mu_0}-p_N-\frac{|B|^2_N}{2\mu_0}=0. \tag{13}$$

$S$, $K$ and $\nabla_s$ come from FortFEM's Nyström discretisation with
partition-of-unity polar quadrature [M19, M20] on a uniform grid of one field
period, $n_\theta\ge\max(48,4M+1)$ and $n_\varphi N=n_\theta R_0/a$ (about
equal spacing), summed over the periods. $|B|^2_\mathcal E/2$ is
interpolated to the angular grid of the regions through its Fourier
coefficients up to $(2M,2N_t)$, $M$, $N_t$ the poloidal and toroidal
resolution. $\mathcal I_N$ is then an unknown interface like the others, with
$c$ given; under (c) its inner circulation stays a constraint, and the sheet
current on $\mathcal I_N$ is $(c-C_N)/\mu_0$. Its Jacobian columns are
exact. Along a displacement $\delta X$ of the grid points, with $A$ the area
normal,

$$\delta n=\frac{\delta A-n\,(n\cdot\delta A)}{|A|},\qquad
\delta g=-(\nabla B_e\,\delta X)\cdot n-B_e\cdot\delta n,\qquad
\big(\tfrac12-K\big)\delta u=\delta K\,u-\delta S\,g-S\,\delta g, \tag{14}$$

$\delta S$, $\delta K$ the shape derivatives of the discrete operators and
$\nabla B_e$ the exact coil and filament gradients, including the change of
the scale of $b_I$. All directions of (6a) share one factorisation of
$\tfrac12-K$; the interior part is exact as for every interface.

## Discretisation

In $\mathcal V_i$ the coordinates are $(\rho,\theta,\varphi)$, $\rho\in[0,1]$
from $\mathcal I_{i-1}$ to $\mathcal I_i$, $\varphi$ the geometric toroidal
angle. $R,Z$ are interpolated linearly in $\rho$ between the Fourier
coefficients of the two interfaces, and in $\mathcal V_1$ as
$X_\mathrm{axis}+\rho^m(X_{1,m}-X_\mathrm{axis})$ per poloidal mode $m$
([spline-Fourier](spline-fourier-map.md), initial map). If that map folds
(certified check of $J$ at the start, as on the W7-X standard boundary for
$\rho>0.9$), $\rho^m$ is replaced by $f_m(\rho)=\rho^m e^{(m-1)(1-\rho)}$
for $m>0$. $f_m$ keeps the axis behaviour $\rho^m$ and has $f_m'(1)=1$, so the
shaping is spread inward instead of into an edge layer, and the region then
needs about twice as many radial elements. The axis coefficients
are the centroid of $\mathcal I_1$ in every toroidal plane (SPECTRE
`lrzaxis` 1), not unknowns. The interior map carries no degrees of freedom
and no field-line angle. The vector potential is

$$A=A_\theta(\rho,\theta,\varphi)\nabla\theta+A_\varphi(\rho,\theta,\varphi)\nabla\varphi, \tag{5}$$

$A_\theta,A_\varphi$ clamped B-splines of degree $p$ in $\rho$ times Fourier
series in $(\theta,\varphi)$ with the regular axis basis of
[spline-Fourier](spline-fourier-map.md) (4)–(8) in $\mathcal V_1$, so that
$\nabla\cdot B=0$ holds identically. In $\mathcal V_1$ the regularity at the axis
makes $A_\theta$ of mode $m$ vanish like $\rho^{\max(m,2)}$ at $m=0$ and
$\rho^m$ otherwise, and $A_\varphi$ like $\rho^m$. On a boundary the normal
field fixes one combination per mode $(m,n)$, $m>0$, of the cosine coefficients
$a_\theta,a_\varphi$,

$$m\,a_\varphi+nN a_\theta=-\big[\sqrt g\,B\cdot\nabla\rho\big]_{mn}, \tag{5a}$$

$N$ the number of field periods, zero on an interface and
$\sqrt g\,(B_\mathrm{coil}+B_\mathrm{plasma})\cdot\nabla\rho$ on $\mathcal D$.
The other combination is a surface gradient $\nabla\chi(\theta,\varphi)$.
In $\mathcal V_1$ it is singular at the axis, so it is no gauge there and
stays free. Between two boundaries it is a gauge and is fixed on one of them.
At $m=0$, $a_\theta$ carries the toroidal flux $2\pi a_{\theta,00}$ and
$nNa_{\theta,0n}$ the normal field, and $a_{\varphi,0n}$ is a gauge. With
$\mu\neq0$ this boundary problem converges only for $B\cdot n=0$, as on every
plasma interface: the exact Beltrami field of gate M1 with $B\cdot n\neq0$ in a
rotating ellipse stalls at a relative error 5e-2. Stationarity of
(1) in the free coefficients $a$ of (5) is

$$\big(M_A-\mu_i M_D\big)\,a=b(\mu_i,\Psi_{t,i},\Psi_{p,i};x), \tag{6}$$

$M_A$ and $M_D$ the matrices of the quadratic forms $\int B^2\,dV$ and
$\int A\cdot B\,dV$ in $a$, $b$ their boundary terms, $x$ the interface
coefficients. The element integrands are generated by FortSym, the symbolic
generator of the project, from (1).

## Interface solve and derivatives

Each interface moves transversally in every plane $\varphi$,

$$\delta(R,Z)_i=\xi_i(\theta,\varphi)\,(Z_\theta,-R_\theta)_i,\qquad \xi_i=\sum_k\xi_{ik}\cos(m_k\theta-n_kN\varphi), \tag{6a}$$

with the directions of the current Newton iterate, so the poloidal angle of
the input is kept and no angle condition enters. With the option `swept` the unknowns are the harmonics of the swept area

$$Z_\theta\,\delta R-R_\theta\,\delta Z=\sum_k s_{ik}\cos(m_k\theta-n_kN\varphi), \tag{6b}$$

which fixes the normal part of the displacement only. Among all $\delta R$, $\delta Z$ with harmonics up to the resolution of the field that fulfil
(6b) the solver takes those with the least $\sum_{mn}(1+m^2+(nNa/R_0)^2)^2(|\delta R_{mn}|^2+|\delta Z_{mn}|^2)$, a linear system of the size of
the unknowns of one interface. (6a) leaves the smooth angle of the input where the curvature is high, and a smooth neighbouring surface then needs
many harmonics of $\xi$. For two smooth surfaces (6b) is a product of smooth functions. On W7-X with 14 modes this lowers the field error from 6.5e-4 to
9.3e-5 and the distance to the exact flux surfaces from 0.9 mm to below 0.1 mm
([comparison](../benchmarks/mrxmhd/README.md#vacuum-field-against-biot-savart)). `swept` needs `mint` below the poloidal
resolution and is off by default, so that the published comparisons keep their unknowns. Spectral condensation
[SP26 §2] stalled Newton on VMEC-parametrised W7-X interfaces, because the
input angle violates it far more than the force balance is violated. The
residual stacks the cosine coefficients of $f_i/\langle B^2/2\rangle$ per
interface and, for (c), the circulations
$C=\oint B\cdot\partial_\theta X\,d\theta$ (averaged over $\varphi$, $\mu_0$
times the enclosed toroidal current) just inside every surface and just
outside every interface against their targets. The unknowns are $\xi$,
$\mu_i$ and $\Psi_{p,i}$ ($i>1$) as the constraint set requires. With (c) the
circulations are first solved at fixed interfaces, as SPECTRE does in every
force evaluation. In free boundary $\mathcal V_{N+1}$ has $\mu=0$, its outer
trace from the coil normal field on $\mathcal D$ (SPECTRE's `vns`), and its
toroidal flux in place of $\mu$ as unknown. Its rows are the poloidal
circulation at $\mathcal D$ ($\mu_0 I_\mathrm{tor}$, `curtor`) and the toroidal
circulation $\oint B\cdot\partial_\varphi X\,d\varphi$ ($\mu_0 I_\mathrm{pol}$,
`curpol`). The poloidal circulation is constant across the current-free
vacuum, so its value outside $\mathcal I_N$ needs no row. Every Jacobian column needs the response of $a$,

$$\big(M_A-\mu_i M_D\big)\frac{da}{dy}=\frac{\partial b}{\partial y}-\Big(\frac{\partial M_A}{\partial y}-\mu_i\frac{\partial M_D}{\partial y}\Big)a,\qquad y\in\{x,\Psi_{p,i}\}, \tag{7}$$

and $\partial b/\partial\mu_i+M_Da$ as the right-hand side for $y=\mu_i$. One
factorisation of (6) per region serves all columns. The shape derivatives
$\partial M/\partial x$ come from the same generated integrands as (6), and
the transpose of the same factor gives the adjoint for sensitivities of island
observables. The system is solved by Newton, where SPECTRE minimises the
force by least squares. Where its line search fails, as next to an
interface close to a rational surface, Levenberg–Marquardt steps
$(J^TJ+\lambda\,\mathrm{diag}\,J^TJ)\,s=-J^Tr$ follow. It stops on the resolved coefficients. The pointwise
$\max|f_i|/\langle B^2/2\rangle$ also contains the harmonics beyond the
resolution and is the discretisation error of the balance.

**Start from field lines.** Newton fails when the interfaces of the input lie far from the equilibrium, for example as scaled
copies of the boundary around a strongly shifted axis. With a fixed boundary `milca_mrxmhd` then takes flux surfaces of the
field without current in the whole volume (`mrx_eq_traced_start`):

1. solve the volume as one region with $\mu=0$, find its magnetic axis and solve again with the axis of the map there,
2. trace a line from $(\rho_0,\theta=0)$ and fit $\rho(\theta,\varphi)=\sum_k\rho_k\cos(m_k\theta-n_kN\varphi)$ to its points,
3. choose $\rho_0$ by bisection so that the surface encloses the toroidal flux $\sum_{j\le i}\Psi_{t,j}$.

Without pressure and current these surfaces are the equilibrium. `mrx_traced_start` checks this on a rotating ellipse with a
helical axis, where the total pressure jumps by at most 2.4e-4 of $\langle B^2/2\rangle$ before any Newton step. Example:
SPECTRE's `tests/wrapper/qa_3vol_light.toml`, a precise quasi-axisymmetric vacuum with interfaces at 0.2 and 0.6 of the flux.

| m, n up to | elements | from the input: largest resolved force | from the lines: Newton steps to 1e-10 | pointwise force |
|---|---|---|---|---|
| 8, 6 | 8 | 2.0e-2, not converged | 3 | 1.2e-2 |
| 12, 8 (displacement m $\le$ 8) | 10 | | 2 | 2.8e-3 |

With n $\le$ 4 the surfaces are not resolved, Newton stalls at 5e-5 and the program exits with an error.

## Second variation

The energy $W$ is (1) without the helicity term. At fixed fluxes, helicity and $p_iV_i^\gamma$ in every region
its first variation is $\delta W=\sum_i\int f_i\,\xi_i\cdot dS$, with $f_i$ the outer minus the inner total pressure. In
equilibrium $f_i=0$, so only the change of $f_i$ enters the second variation,

$$2\,\delta W=\xi^TK\xi,\qquad K_{ik,jl}=\int\cos(\alpha_k)\,\frac{\partial f_i}{\partial\xi_{jl}}\bigg|_{\Psi,H,pV^\gamma}w_i\,d\theta\,d\varphi,\qquad w_i=R\,(R_\theta^2+Z_\theta^2), \tag{8}$$

$\alpha_k$ the phase of (6a) and $w_i\cos\alpha_k\,d\theta d\varphi$ the volume that displacement k sweeps, with $w_i=R$ for (6b). Equation (7) gives the
derivative at fixed $\mu$. The helicity fixes $\mu_i$ and the volume $V_i$ fixes $p_i$:

$$K=K_\mu-\sum_i\frac{c_ic_i^T}{\kappa_i}+\sum_i\frac{\gamma p_i}{V_i}\,\frac{\partial V_i}{\partial\xi}\frac{\partial V_i}{\partial\xi}^T,\qquad c_i=\int\cos(\alpha)\,\frac{\partial f}{\partial\mu_i}\,w\,d\theta d\varphi,\qquad \kappa_i=-\frac1{2\mu_0}\frac{\partial}{\partial\mu_i}\int_{\mathcal V_i}A\cdot B\,dV. \tag{9}$$

The state is unstable if K has a negative eigenvalue. The field in a region reconnects freely, so this contains tearing modes
at the rational surfaces inside it. K is symmetric only if the displacements stay below the resolution of the field
in m and n (`mint`). `mrx_eq_second_variation` also returns $\int(\xi\cdot n)^2dS$ as the norm.

`mrx_eq_full_torus` takes the whole torus as one period without stellarator symmetry, so that K contains all mode families.
`milca_mrxmhd INPUT.toml ... mint=K stability` prints its lowest eigenvalues.

`mrx_stability` compares:

| Check | Difference |
|---|---|
| three regions of a circular torus against the screw pinch, whose perturbed field solves $\nabla\times b=\mu b$ in r, m = 1 to 3 | 1.9e-3 at $R_0/a=10$, 4.8e-4 at 20 |
| second difference of W with the fluxes, helicity and $pV^\gamma$ held, twisted torus with pressure | 2e-6 |
| asymmetry of K with m $\le$ 5 and a field up to m = 8 | 9e-8 |
| one period against the whole torus, two periods | 7e-6 |
| the torus turned about its axis, without stellarator symmetry | 2e-12 |

**Island in a stellarator.** W7-X vacuum field with the 5/5 island between two interfaces, `benchmarks/mrxmhd/w7x_island.toml`
with m $\le$ 8 and n $\le$ 4 per period: no unstable displacement over the whole torus, lowest eigenvalue 0.090 T²/m for (1, -1). A vacuum
field has the lowest energy for its fluxes and must be stable.

With pressure steps at the two interfaces, m $\le$ 6, average field 2.45 T ($B^2/2$ = 3.0 T²):

| $\mu_0p$ of core / island region (T²) | unstable displacements | lowest eigenvalue (T²/m) |
|---|---|---|
| 0.0062 / 0.0031 | 0 | 0.0901 |
| 0.031 / 0.0155 | 0 | 0.0912 |
| 0.124 / 0.062 | 0 | 0.0947 |

The last case has an average pressure of 2.9 % of $B^2/2$. Steps with m > 6 are not covered.

**Tearing boundary.** Cylinder with $R_0=10$, a = 1, no pressure, $q=q_0[1+(r/0.81)^2]$, mode (2, 1), a relaxed layer of width w
around q = 2 and N + 1 further regions on each side (`benchmarks/mrxmhd/tearing_cylinder.py`). Marginal $q_0$:

| w | N = 16 | 32 | 64 | 128 | N → ∞ |
|---|---|---|---|---|---|
| 0.1 | 1.020 | 1.031 | | | 1.041 |
| 0.05 | | 1.005 | 1.012 | | 1.019 |
| 0.025 | | | 0.998 | 1.003 | 1.009 |

For $w\to0$ this tends to 0.999. The tearing index $\Delta'$ of the continuous profile vanishes at 0.998. The published value is
1.01 ([L9](stability.md)).

## Input and output

Input: SPECTRE TOML in toroidal geometry (`igeometry` 3) through
[import](equilibrium-import.md), with the interface coefficients as the
initial state. Output: interface coefficients, $\mu_i$, fluxes, the field
coefficients of every region, $f_i$ per interface, and $B$ in cylindrical
components at given points.

`milca_mrxmhd` also solves at two coarser resolutions, with 2/3 and 4/9 of the elements and one and two harmonics fewer in both
angles, and prints an [estimated error](equilibrium-nonnested-nn2.md#error-band-of-the-coil-box) of the interfaces (root mean square
normal displacement), $\mu_i$, the poloidal fluxes and the lowest energy of the second variation. The option `noband` turns this off. No
quantity has a band while the ratio of two successive changes of the interfaces is above 0.8, or when the boundary has more than
10 % of its shape in harmonics that the solve leaves out. The option `x2` after the coils and their currents replaces the vacuum region by the
[exterior](#boundary-integral-exterior-x2), for a plasma without net current. Coils whose field is symmetric under
$(R,\varphi,Z)\to(R,-\varphi,-Z)$ to 1e-9 keep the state stellarator-symmetric, with half the unknowns. The option `check` compares three columns of
the Jacobian with central differences.

| Case, M, N, elements, degree | Band of the interfaces (m) | Distance to a finer solve (m) |
|---|---|---|
| helical axis, 6, 5, 6, 4 | 2.2e-4 | 7.3e-6 (9, 7, 12, 5) |
| W7-X W3, 8, 8, 8, 3 | none, ratio 0.92 | 1.9e-3 (11, 11, 12, 3) |

## Gates

Each gate is one pull request. The comparator is SPECTRE,
[spectre-eq/spectre](https://gitlab.com/spectre-eq/spectre) at commit f4745f7,
run on the same input file, node and thread count. In vacuum the field error
is $\max|B-B_\mathrm{BS}|/|B_\mathrm{BS}|$ over a grid in every region,
$B_\mathrm{BS}$ the Biot–Savart field of the coils. Island width and O-point
phase come from Poincaré sections at $\varphi=0$.

| Gate | Case | Passed when |
|---|---|---|
| M1 | one region with axis, fixed boundary: $B=e_\varphi/R$ with $B\cdot n\neq0$ in a rotating ellipse, the exact toroidal Beltrami field $\psi=RJ_1(kR)\cos(lZ)$, $k^2+l^2=\mu^2$, $B=\nabla\psi\times\nabla\varphi+\mu\psi\nabla\varphi$, $A=B/\mu$, inside its flux surface, and the QA boundary of [nn1-qa](nn1-qa-benchmark.md) with $\mu=0$ against Biot–Savart | $L^2$ error of $B$ decreases at order $p$ in the radial elements and exponentially in the Fourier resolution, $dy/d\mu$ agrees with central differences to 1e-6 relative, QA below 2e-4 at 10 toroidal modes (the coils ripple at $n=8$ per period) |
| M2 | N = 3 regions, fixed boundary, constraint (c) at zero current: interfaces away from low-order rational surfaces (resolution), and W7-X with the 5/5 island inside the plasma (comparison) | resolved coefficients of $f_i/\langle B^2/2\mu_0\rangle$ at most $10^{-8}$, interfaces and $\mu_i$ change by less than 1e-6 under doubled Fourier resolution, central differences of (7) agree to 1e-6 relative, W7-X compared with SPECTRE |
| M3 | free boundary in vacuum: W7-X with the 5/5 island outside, at and inside the edge, and LHD without island divertor coils | field error below 1e-4 in every region, island width within 1 % and O-point phase within 0.01 rad of Biot–Savart |
| M4 | W7-X, free boundary, N = 3, stepped pressure at $\langle\beta\rangle=10^{-3}$ | as M2, island width within 2 % of SPECTRE at its finest converged resolution |
| M5 | LHD with island divertor coils, full torus | as M3 in vacuum and M4 at finite pressure, wall time and peak memory at most those of SPECTRE at the same island width |

**Width of an island.** `mrx_eq_islands` takes the O lines that close after one turn on the symmetry line from Greene's residue and
measures the edges with `neo_island_measure` of [libneo](https://github.com/itpplasma/libneo) (MIT licence). Lines are followed in the
coordinates of the region, drawn as polar coordinates of a plane, so no point has to be located in the map. The magnetic axis closes
after one field period and is left out. In a torus of one period no island next to the axis is therefore found. Test
`mrx_island_width`: a vacuum field between a circle and a surface with the ripple $\cos(2\theta-2\varphi)$ against the helical flux of the
cylinder, 0.21 % at $R_0/a=10$ and 0.06 % at 20.

With the island [inside and at the edge](../benchmarks/mrxmhd/README.md#island-at-and-inside-a-free-boundary) phase (5e-4 rad) and width
(0.8 %) meet M3. The rms field error is 8e-5 beside the island and also below 1e-4 with the island outside, the largest error is 4e-4 and misses the gate. The
field needs at least 4 poloidal modes more than the harmonics of the interfaces. LHD is open.

W7-X W3 does not meet the M2 resolution criterion. Its interfaces lie next
to the 5/5 island in low shear, at rotational transform 0.96 and 1.02. Their
displacements in the (5, −1) family are almost unconstrained
($\sigma/\sigma_1\approx4\cdot10^{-6}$ for the exact Jacobian), and their
shapes need high poloidal modes, as flux surfaces close to a separatrix do.
Doubling mpol from 12 to 24 (interface modes 8 to 16, degree 5, 16 elements)
moves interface 1 by up to 8.9 mm (mean 1.9 mm), interface 2 by up to 1.6 mm
(mean 0.5 mm), the 5/5 O-point by 0.33 mm and the magnetic axis by 0.03 mm.
W3 is therefore the comparison with SPECTRE, and the resolution criterion is
shown on a case without low-order rationals next to the interfaces.

**M2, resolution.** A torus with a helical axis (`benchmarks/mrxmhd/helical_axis.toml`): three field
periods, zero current, interfaces at 0.2 and 0.6 of the toroidal flux. Boundary in m:

$$
R=5+0.4\cos 3\varphi+0.6\cos\theta+0.03\cos(\theta-3\varphi),\qquad
Z=0.4\sin 3\varphi+0.6\sin\theta-0.03\sin(\theta-3\varphi).
$$

The rotational transform is 0.077, at least 0.02 away from every $n/m$ with $m\le10$.
Harmonics $m\le M$, $|n|\le N$, interface modes up to $K$, degree 5:

| M, N, K | radial elements | max of $f/\langle B^2/2\mu_0\rangle$, resolved | pointwise | change of interface 1, 2 (m) | $\sigma_\mathrm{min}$ of the Jacobian |
|---|---|---|---|---|---|
| 6, 4, 6 | 8 | 7e-11 | 4.8e-6 | | 7.171e-5 |
| 8, 6, 8 | 10 | 7e-11 | 7.8e-8 | 5.3e-6, 2.9e-7 | 7.170e-5 |
| 16, 12, 12 | 10 | 7e-11 | 3.9e-10 | 1.2e-9, 1.9e-9 | |

- The multipliers $\mu_i$ stay below 6e-12 1/m, since the current is zero.
- SPECTRE agrees within its own change with resolution. Largest distance of the interfaces 1, 2 from those of
  MILCA (16, 12, 12): 1.9e-4 mm, 3.0e-4 mm with 6 modes and 8e-5 mm, 2e-5 mm with 8 modes, its force error 3e-13.
- The input's own interfaces fail as a start. The solver restarts from traced flux surfaces and needs one step.

## Derivatives and status

Jacobian–vector and vector–Jacobian products of (6) and (7) come from the
same generated integrands. Every solve reports the residual of (3), the
condition estimate of (6) per region. The tests and the option `check` compare (7) with finite differences.
The error band is an estimate, no enclosure is claimed.

## Sources

- **M12:** Hudson et al., PoP 19, 112502 (2012),
  [10.1063/1.4765691](https://doi.org/10.1063/1.4765691). §§II–III: energy
  functional, Beltrami regions, interface force and constraints.
- **F20:** Hudson et al., PPCF 62, 084002 (2020),
  [10.1088/1361-6587/ab9a61](https://doi.org/10.1088/1361-6587/ab9a61). §II:
  vacuum region, computational boundary and virtual casing.
- **L16:** Loizu, Hudson & Nührenberg, PoP 23, 112505 (2016),
  [10.1063/1.4967709](https://doi.org/10.1063/1.4967709). Vacuum island
  verification against Biot–Savart.
- **SP26:** Balkovic et al., PPCF 68, 115021 (2026),
  [10.1088/1361-6587/aebef8](https://doi.org/10.1088/1361-6587/aebef8).
  §§1.2, 2: force representation, angle condition and constraint options.
- SPECTRE, [spectre-eq/spectre](https://gitlab.com/spectre-eq/spectre) commit
  f4745f7 and the fork [krystophny/spectre](https://gitlab.com/krystophny/spectre)
  commit 5e0e706, MIT licence: input format, constraint conventions, comparator.
- **M19:** Malhotra et al., J. Comput. Phys. 397, 108791 (2019),
  [10.1016/j.jcp.2019.06.067](https://doi.org/10.1016/j.jcp.2019.06.067):
  Taylor states in stellarators, high-order boundary integral solver.
- **M20:** Malhotra et al., PPCF 62, 024004 (2020),
  [10.1088/1361-6587/ab57f4](https://doi.org/10.1088/1361-6587/ab57f4):
  high-order singular quadrature on toroidal surfaces, as implemented in
  FortFEM's toroidal Nyström module.
- GVEC, [itpplasma/gvec](https://github.com/itpplasma/gvec), MIT licence:
  spline-Fourier representation, through [spline-Fourier](spline-fourier-map.md).
- simsopt, [hiddenSymmetries/simsopt](https://github.com/hiddenSymmetries/simsopt)
  release v1.11.1, MIT licence: W7-X coils and the QA boundary.
