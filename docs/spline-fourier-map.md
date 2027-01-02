# Spline-Fourier map equilibrium

The unknown is the inverse map from flux coordinates to space, as in VMEC
(Hirshman and Whitson 1983), `direction = 'inverse'` (the default). The
discretisation follows GVEC's representation of a fixed-boundary
equilibrium: $R$, $Z$ and the field-line angle $\lambda$ are B-splines in
$\rho=\sqrt{s}$ times Fourier series in the angles, regular at the magnetic
axis ([GVEC](https://github.com/itpplasma/gvec), MIT licence, its
`docs/user/theory.md`). The solver is MILCA's own: an exact Hessian, Newton
with band Cholesky, and $\lambda$ minimised exactly after every step.
Module `milca_spline_fourier_map`, mode `discretisation = 'spline_fourier'` of
[nested_equilibrium](nested-equilibrium-input.md).

## Question

Find the ideal equilibrium with prescribed $p(s)$ and $\iota(s)$, or the
enclosed toroidal current (`prescribe_current`), as the minimiser of the
frozen-flux energy ([ideal-xi](ideal-xi.md#frozen-in-energy-and-batched-form)), on a tensor-product basis whose Hessian is
block banded in $\rho$.

## Model

Abstract coordinates $s=(\rho,\theta,\varphi)$, $\varphi$ the geometric
toroidal angle. The map is $q=(R,Z,\varphi)$ in the cylindrical chart
$X(q)=(R\cos\varphi,R\sin\varphi,Z)$, which is left-handed, so $\sigma=-1$:

$$W[R,Z,\lambda]=\int_0^1\!\!\int_0^{2\pi}\!\!\int_0^{2\pi}\Big(\frac{|DX\,b|^2}{2\mu_0J}-pJ\Big)\,d\rho\,d\theta\,d\varphi,\qquad J=\sigma\det DX=R\,(R_\rho Z_\theta-R_\theta Z_\rho), \tag{1}$$

$$b=\frac{\Phi'}{2\pi}\Big[(\iota-\lambda_\varphi)\,e_\theta+(1+\lambda_\theta)\,e_\varphi\Big],\qquad \Phi=\Phi_\mathrm{edge}\rho^2 . \tag{2}$$

$b$ is the frozen flux 2-form in $s$, $B=DX\,b/J$, $\mu_0=1$ and $p$ carries
$\mu_0$. Along a field line $d(\theta+\lambda)/d\varphi=\iota$, the
identity proved in `gen/gen_spline_fourier_map.f90`. Each field $U\in\{R,Z,\lambda\}$ is

$$U=\sum_{i=1}^{N_e+p}\sum_k c^U_{ik}B_i(\rho)\,\sigma^U_k(\theta,\varphi),\qquad \sigma^R_k=\cos(m_k\theta-n_k N\varphi),\ \sigma^{Z,\lambda}_k=\sin(m_k\theta-n_kN\varphi), \tag{3}$$

with clamped B-splines $B_i$ of degree $p$ on $N_e$ uniform elements,
$N$ field periods, $k$ over $m=0,\ 0\le n\le n_\mathrm{max}$ and
$1\le m\le m_\mathrm{max},\ |n|\le n_\mathrm{max}$. $R$ and $Z$ are fixed at
$\rho=1$ (last coefficient), $\lambda$ is free there.

## Derivation

**Axis.** A mode $f_m(\rho)e^{im\theta}$ is smooth on the disc iff it is a polynomial in $x+iy=\rho e^{i\theta}$ and its conjugate:

$$f_m(\rho)=\rho^{m}g(\rho^2)\ \Longleftrightarrow\ \partial_\rho^j f_m(0)=0\quad\text{for } j<m \text{ and for } j>m,\ j-m \text{ odd}. \tag{4}$$

$$\partial_\rho^jB_i(0)=0 \text{ for } i>j+1 \ \Rightarrow\ \text{the rows } j\le p \text{ of (4) involve } c_1,\dots,c_{p+1} \text{ only.} \tag{5}$$

$$A_s c_{1..n_d}+A_r c_{n_d+1..p+1}=0\ \Rightarrow\ c_{1..n_d}=E\,c_{n_d+1..p+1},\quad E=-A_s^{-1}A_r, \tag{6}$$

$n_d$ the number of rows ($n_d=p+1$ for $m>p$, all first coefficients zero). The free coefficients carry the regular basis

$$\psi_{s,m}=B_s+\sum_{j\le n_d}E_{j,s-n_d}B_j,\qquad n_d<s\le p+1, \tag{7}$$

$$\operatorname{supp}\psi_{s,m}=\operatorname{supp}B_s\cup\bigcup_{j<s}\operatorname{supp}B_j=[0,\rho_{s}],\ \text{so } \psi_{s,m} \text{ overlaps } B_{s'} \text{ only for } |s-s'|\le p. \tag{8}$$

The axis conditions keep the band width of the Hessian.

**Initial map.** $m=0$: $(1-\rho^2)X_\mathrm{axis}+\rho^2X_b$, $m>0$: $\rho^mX_b$, interpolated at the Greville abscissae and projected by (6), $\lambda=0$. The start axis is the area centroid of the boundary section in $4n_\mathrm{max}+1$ planes. A map that folds about it starts in turn from the deck's axis, from the axis $X_0$ that maximises $\min_\theta (X_b-X_0)\times\partial_\theta X_b$ per plane (VMEC's guess), and from the straight map $X_0+\rho(X_b-X_0)$ in every mode, which cannot fold for a section star-shaped about $X_0$. A section star-shaped about no point (ARIES-CS at $\varphi=0$), and a given axis whose start folds, start from the harmonic map (`milca_spline_fourier_start`). In every plane $\varphi_j$ of the quadrature the section $\Omega_j$ is the image of the unit disc under the Winslow map $X_j$, whose inverse $y_j$ solves

$$\Delta y_j=0\ \text{in}\ \Omega_j,\qquad y_j\big(X_b(\theta,\varphi_j)\big)=(\cos\theta,\sin\theta). \tag{7a}$$

The disc is convex and $\Omega_j$ is a Jordan domain, so $y_j$ is a diffeomorphism (Radó–Kneser–Choquet after a conformal map of the disc onto $\Omega_j$), and $X_j=y_j^{-1}$ has $J>0$ whether or not $\Omega_j$ is star-shaped. $X_j$ is the minimiser of $\int|DX|^2/\det DX\,dy$ on cubic triangles with $\max(16,2m_\mathrm{max})$ boundary vertices (`milca_winslow_seed`), each plane started from its neighbour and the planes beyond the middle one given by stellarator symmetry. Its samples at $(\rho_r,\theta_i,\varphi_j)$ give the mode amplitudes $a_k(\rho_r)$ by the discrete transform, and per mode

$$\min_{y}\sum_rw_r\Big(\sum_sy_s\psi_{s,m_k}(\rho_r)-a_k(\rho_r)\Big)^2 \tag{7b}$$

over the free slots of (7), the boundary slot held, with $\lambda=0$. The projection converges to $X_j$ with the resolution, so it can fold only below a resolution that resolves $X_j$, and (19) decides. With 8 elements and $m\le6$ the certified bound of $J/\max J$ is 0.32 on n3are and 0.26 on a crescent of half-width 0.3 m bent by $\pm1.8$ rad.

**Quadrature.** $p+3$ Gauss points per element, $n_\theta\times n_\varphi$ uniform points per period at half-step offsets:

$$W_h=\sum_r w_r\,\frac{4\pi^2}{n_\theta n_\varphi}\sum_{i,j}w(u_{rij}),\qquad u=(R,R_\rho,R_\theta,R_\varphi,Z,Z_\rho,Z_\theta,Z_\varphi,\lambda_\theta,\lambda_\varphi). \tag{9}$$

$w(u)$, $\partial w/\partial u$ and $\partial^2w/\partial u^2$ are FortSym leaves of (1) to (2) composed with the chart (`milca_spline_fourier_leaves`).

**Sum factorisation.** With $\hat c_k=a_k(\rho_r)\,(im_k)^{d_\theta}(-in_kN)^{d_\varphi}$ and $a_k=\sum_i c_{ik}\psi^{(d_\rho)}_i(\rho_r)$:

$$u(\theta_i,\varphi_j)=\operatorname{Re}/\operatorname{Im}\sum_m e^{im\theta_i}\sum_n \hat c_{mn}e^{-inN\varphi_j}, \tag{10}$$

$$\frac{\partial W_h}{\partial c_{ik}}=\sum_r w_r\Delta\,\psi_i^{(d_\rho)}(\rho_r)\operatorname{Re}/\operatorname{Im}\Big[F_k\,G_k\Big],\quad G_k=\sum_{i,j}\frac{\partial w}{\partial u}e^{i(m_k\theta_i-n_kN\varphi_j)} . \tag{11}$$

Both are two matrix products per radial point, plane first.

**Hessian.** With $f_k=\operatorname{Re}(F_ke^{i\phi_k})$ or $\operatorname{Im}(F_ke^{i\phi_k})$, write $f_k=A_ke^{i\phi_k}+\bar A_ke^{-i\phi_k}$, $A_k=F_k/2$ or $F_k/(2i)$:

$$\sum_{ij}h\,f_kf_{k'}=\sum_{ij}h\big(A_kA_{k'}e^{i(\phi_k+\phi_{k'})}+A_k\bar A_{k'}e^{i(\phi_k-\phi_{k'})}+\text{c.c.}\big) \tag{12}$$

$$=2\operatorname{Re}\big[A_kA_{k'}H(k+k')+A_k\bar A_{k'}H(k-k')\big],\qquad H(M,N')=\sum_{ij}h\,e^{i(M\theta_i-N'N\varphi_j)}. \tag{13}$$

(13) holds for the discrete sums exactly, aliasing included. $H$ is one 2D
transform per radial point and pair of local variables, $|M|\le2m_\mathrm{max}$, $|N'|\le2n_\mathrm{max}$.
The radial sum couples $\psi_s$ and $\psi_{s'}$ for $|s-s'|\le p$ by (8):
ordering the unknowns slot-major, the Hessian is a band matrix with
half-width $(p+1)n_v-1$, $n_v$ unknowns per slot, factored by LAPACK `dpbtrf`.

**$\lambda$ elimination.** $b$ is linear in $\lambda$ and $w$ quadratic in $b$ at fixed $X$:

$$W(X,\lambda+\delta\lambda)=W+g_\lambda\delta\lambda+\tfrac12\delta\lambda^TH_{\lambda\lambda}\delta\lambda\ \text{(exact)}\ \Rightarrow\ \lambda^*=\lambda-H_{\lambda\lambda}^{-1}g_\lambda . \tag{14}$$

At $g_\lambda=0$ the joint step $H(\delta X,\delta\lambda)=-(g_X,0)$ gives
$\delta X=-(H_{XX}-H_{X\lambda}H_{\lambda\lambda}^{-1}H_{\lambda X})^{-1}g_X$, the Newton step of $\min_\lambda W$ (15).

**Gauge.** The relabelling $\theta\to\theta+\eta(\rho,\theta,\varphi)$ with $\eta(1,\cdot)=0$ and

$$X'=X\circ\psi,\qquad \lambda'=\lambda\circ\psi+\eta,\qquad \psi=(\rho,\theta+\eta,\varphi) \tag{16}$$

leaves (1) unchanged: `gen/gen_spline_fourier_map.f90` proves $\delta w=\partial_\theta(\eta w)$. The truncation of (3) breaks it only at the truncation
level, so the spline-$\lambda$ energy has a flat valley: Hessian eigenvalues
near zero, with eigenvectors almost entirely in $\lambda$. A harmonic
$\lambda$ on top of a held reference $\lambda_0$ removes the $\eta$ freedom:

$$\lambda=\lambda_0(\rho,\theta,\varphi)+\sum_k \rho^{m_k}l_k\sin(m_k\theta-n_kN\varphi), \tag{17}$$

regular by (4). By (16) a small $\eta$ changes $\lambda$ by $(1+\lambda_\theta)\eta$. If this stays in the space (17),

$$(1+\lambda_\theta)\,\eta=\sum_k\rho^{m_k}\delta l_k\sin(m_k\theta-n_kN\varphi),\qquad \eta(1,\cdot)=0\ \Rightarrow\ \delta l_k=0\ \Rightarrow\ \eta=0, \tag{17a}$$

because $1+\lambda_\theta>0$. No relabelling is left, whatever $\lambda_0$ is. $\lambda_0=0$ is the default. $l$ couples to every slot, so the Hessian is a band block $A$
(R, Z) with a border $B$ and corner $C$:

$$S=C-B^TA^{-1}B,\qquad S\,\delta l=-B^TA^{-1}(-g_X),\qquad \delta X=-A^{-1}(g_X+B\,\delta l), \tag{18}$$

$n_\mathrm{mode}$ extra band solves per factorisation.

**States without stellarator symmetry.** A boundary with `rbs` or `zbc` adds a second set of the same $(m,n)$,

$$\sigma^R_k=\sin(m_k\theta-n_kN\varphi),\qquad \sigma^{Z,\lambda}_k=-\cos(m_k\theta-n_kN\varphi), \tag{18a}$$

the waves of (3) at the angle $m_k\theta-n_kN\varphi-\pi/2$, so the transforms, gradient, Hessian and exterior terms stay those of (3) with the
factor $-i$ per mode. The relabelling $\eta(\rho)$ then has $\lambda'=\lambda+\eta(\rho)$ in (16), which (1) does
not see, since only $\lambda_\theta$ and $\lambda_\varphi$ enter. (17) does not remove it. The gauge is

$$\int_0^{2\pi}\!\!\int_0^{2\pi}R\sin\theta\,d\theta\,d\varphi=0\quad\text{on every surface}, \tag{18b}$$

one coefficient fixed at zero. The input boundary meets it after $\theta\to\theta-\operatorname{atan2}(R^s_{10},R^c_{10})$, VMEC's step for `LASYM`. On a free
boundary this coefficient has neither a row nor a column in the exterior stiffness. The direct map needs stellarator symmetry.

**Surfaces with a sheet current.** At given surfaces $\rho_j$ the profiles $\iota$ and $p$ may jump. $R$ and $Z$ stay continuous with a free
jump of their slopes, by a knot of multiplicity $p_s$, the degree. $\psi$ in (16) is continuous there, so the jump of $\lambda$ is no gauge and
(17) holds with coefficients $l_k$ of its own in every region between two such surfaces. Stationarity in the position of $\rho_j$ gives

$$[\![p+B^2/2\mu_0]\!]=0,\qquad K=n\times[\![B]\!]/\mu_0. \tag{18c}$$

Input `sheet_s`, `sheet_iota`, `sheet_pressure`, results and tests in [current sheets](current-sheet-equilibrium.md#interfaces-in-the-map).

**Curved valley.** The relabelling (16) composes the map with $\psi$, so it is nonlinear in the coefficients and its valley is curved there. With a free spline $\lambda$ the physics settles within about ten Newton steps, and up to 200 more move the angle at the level of the truncation. On many elements the angle lines then bunch until the map folds.

<a id="reference-angle"></a>
**Reference angle.** $\lambda_0$ selects the angle, and the truncated $R$, $Z$ represent some angles better than others. `angle_elements` $=n$ takes $\lambda_0$ and the start from a solve with the free spline $\lambda$ on $n$ elements, where the energy itself selects the angle. The solve on `radial_elements` then has no freedom in the angle and converges quadratically. $W$ is an upper bound of the true minimum up to quadrature, so the lower value is the better one:

| Relative excess of $W$, 16 elements | Modes | $\lambda_0=0$ | $n=2$ | 4 | 8 |
|---|---|---|---|---|---|
| tokamak, elongation 2.4 | (12, 0) | 5.9e-6 | 1.6e-6 | 2.5e-7 | 6.4e-8 |
| W7-X | (8, 6) | 5.2e-7 | 4.4e-7 | 2.4e-7 | 1.4e-7 |
| bean | (8, 6) | 5.5e-7 | 4.1e-7 | 5.1e-7 | 0 |

Against the lowest $W$ found: 48 elements for the tokamak, (12, 10) modes for W7-X, $n=8$ for the bean.

- In mild shapes (rotating ellipse, circular tokamak) it gains nothing, so it is off by default. A [displaced core](../benchmarks/helical-core/README.md) is not resolved with $\lambda_0=0$ and needs $n=12$.
- Many elements also give $\lambda_0$ the roughness of the truncation, which a coarser or differently placed mesh cannot follow. In a tokamak with three sheets, two or three elements in the regions between them, $n=9$ raises $W$ by 9e-7 and makes stable directions unstable, $n=2$ gives the lowest $W$ in a third of the time.
- $n$ between 4 and 12, with $1/n$ no shorter than the longest element of the fine mesh, which otherwise cannot follow $\lambda_0$.
- With `angle_elements` $=$ `radial_elements` the state is the free minimum, which agrees with GVEC to $10^{-10}$ in $W$ on seven public decks.
- The coarse solve needs the full `tolerance`. At a relative gradient of 1e-4 it leaves $\lambda_0$ rough, and the force error of the rotating ellipse is 1.7 instead of 0.02.
- With sheets the coarse solve ignores them, so $\lambda_0$ is smooth and only the harmonic part jumps.
- Freeing $\lambda$ on the solved map of the displaced core lowers $W$ by 1e-8 of it.
- Worse choices of $\lambda_0$: its free minimum at fixed $R$, $Z$, repeated, creeps along the valley. The relabelling of least $\int|\nabla X|^2$ costs more energy at (8, 4) modes than the displacement of the core gains. A Dirichlet term on $\lambda$ in the coarse solve raises the force error.

<a id="packed-elements"></a>
**Packed elements.** `radial_breaks` $=0,x_1,\dots,x_K=1$ places the elements at a steep layer. They are uniform in the label $u$ with

$$\rho(u)\ \text{linear between}\ \rho(k/K)=x_k , \tag{17b}$$

so $x=(0,1)$ is the uniform mesh, and sheets keep their place. Two conditions hold in a layer of width $w$ in $\rho$:

- About ten elements in $w$. For the edge of a tokamak with $w=0.16$ the mean radial force error is 0.3, 0.1 and 0.015 of the largest pressure gradient with 3, 6 and 13 elements in $w$.
- The output holds $4/h+1$ surfaces uniform in $s$, $h$ the smallest element, and at least 401. With $w=0.045$, 60 elements and $h=0.0017$ the cubic splines through 401 surfaces leave an error of 0.15, those through 2355 leave 0.006.

With 12 elements the packing (0, 0.3, 0.6, 0.8, 0.88, 0.94, 1) lowers the force error of a pressure $1-s/2-s^{12}/2$ from 0.24 to 0.026 and the distance of the surfaces from the solution with 60 uniform elements from 3.3e-6 m to 3.9e-7 m (`test/test_packed_elements.f90`).

**Newton.** $(H+\delta\,\mathrm{diag}H_{XX})d=-g$, $\delta$ raised on a failed
Cholesky or a rejected ratio test with the predicted decrease
$-\tfrac12g^Td+\tfrac12\delta\,d^T\mathrm{diag}(H)d$ (`inertia_newton_t`).
Stop at $|g|\le\mathrm{tol}\,|g_0|$, or after three steps inside the
roundoff band of $W$ with $|g|\le\mathrm{tol}^{1/2}|g_0|$ (the valley).
With the harmonic $\lambda$, which fixes the angle, both need more: the last step has $\delta=0$ or
an indefinite Hessian, and the step with $\delta=0$ gains no ulp of $W$, folds or has an indefinite Hessian. A step with $\delta>0$ makes
$|g|$ small and leaves the soft directions. At the edge barrier of JET it stopped with $W$ too high
by $2\cdot10^{-11}$ of it and a force error of 0.23 instead of 0.01 of the largest pressure
gradient. There $\delta$ starts at a third of the last $\delta>0$, also after a step with $\delta=0$,
and inside the roundoff band of $W$ the decrease is $-\tfrac12(g+g')^Td$ with the gradient $g'$
after the step.
The stopped state is a minimum only where the reduced Hessian is positive
definite ([unstable decks](#unstable-decks)).

**Folds.** $J=R\,(R_\rho Z_\theta-R_\theta Z_\rho)$ is a polynomial of degree $3p-1$ in $\rho$ on each element (and $J/\rho$ on the first), so its values at $3p$ Chebyshev nodes give its Bernstein coefficients $\beta_j$ and

$$\min_{\rho\in[\rho_{e-1},\rho_e]}J\ \ge\ \min_j\beta_j . \tag{19}$$

`sf_map_fold_check` evaluates (19) on an angular grid twice as fine as the quadrature, halving an inconclusive segment by de Casteljau up to six times. A Newton trial that fails it is rejected and damped, a folded start fails, and a folded converged map ends the app with exit 1. A map positive at every Gauss point but folded between two of them is flagged.

**Fold barrier.** $W$ is singular only where $J$ vanishes at a quadrature point, while (19) also covers $\rho=1$ and the angles between quadrature points, so a minimisation of the free boundary can run into a fold there at finite energy. The trust-region solve (`sf_trust_solve`) therefore follows the minimisers of

$$F+\mu B,\qquad B=\sum_q w_q\,(-\log J_q), \tag{20}$$

with $F$ the free-boundary energy and $q$ the points of (19), the $3p$ Chebyshev nodes and the outer end of every element on its angular grid, $w_q$ the element width over $3p+1$ times the angular weight. Stage $k$ starts with $\mu_k|\nabla B|=t_k|\nabla F|$ and ends at $|\nabla(F+\mu_kB)|\le t_k|\nabla F|$, both gradients taken at the start, with $t_1=10^{-1}$ and $t_{k+1}=\min(t_k/10,\,t_k^{3/2})$. The last stage has $\mu=0$, so the returned state minimises $F$ itself. $B$ is finite wherever (19) passes, and $-\log J$ with its exact gradient and Hessian comes from `gen/gen_spline_fourier_map.f90`.

## Coarse-to-fine start

A cold start in fixed boundary is solved first on fewer elements and harmonics, down to 8 elements, to a relative gradient of $10^{-4}$, and each solution starts the next grid (`nested_ladder`). Far
from the minimum a step gains as much on the poor space and costs far less. The result is the same: the energies agree to 15 digits. If a poorer space has no solution, the solve starts on the full
grid.

N3ARE stellarator with prescribed current, tolerance $10^{-8}$, 12 threads of an Apple M3 Ultra, with output and without error band:

| Elements, degree, harmonics $(m, n)$ | Trust region from the cold start | Trust region with coarse grids | Newton with coarse grids |
|---|---|---|---|
| 16, 3, (10, 8) | 41 s | 21 s | 8.7 s |
| 16, 5, (12, 10) | | 76 s | 30 s |

## Prescribed current

With a prescribed enclosed toroidal current $I_*(\rho)$ (`prescribe_current`,
`free_solver = 'trust'`, harmonic $\lambda$), $\chi_r=\iota\Phi'/2\pi$ at the
radial points $\rho_r$ of (9) becomes an unknown next to $\lambda$. The
pointwise leaves (`gen/gen_spline_fourier_map.f90`, proved there) are

$$\frac{\partial w}{\partial\chi}=\frac{(DX\,b)\cdot(DX\,e_\theta)}{\mu_0J}=\frac{B\cdot X_\theta}{\mu_0},\qquad \frac{\partial^2w}{\partial v_i\partial v_j}=\frac{(DX\,\partial_{v_i}b)\cdot(DX\,\partial_{v_j}b)}{\mu_0J},\quad v=(\lambda_\theta,\lambda_\varphi,\chi), \tag{21}$$

so $W_h$ is a convex quadratic in $(\lambda,\chi)$ with $\partial^2W_h/\partial\chi_r^2=w_r\Delta\sum_{ij}|X_\theta|^2/(\mu_0J)>0$. By (9) and (21), with $\Delta=4\pi^2/(n_\theta n_\varphi)$,

$$\frac{\partial W_h}{\partial\chi_r}=w_r\,\frac{2\pi}{\mu_0}\,\Big\langle\oint B\cdot X_\theta\,d\theta\Big\rangle_\varphi=w_r\,2\pi\,\frac{\mu_{0,\mathrm{SI}}}{\mu_0}\,I(\rho_r), \tag{22}$$

$\langle\cdot\rangle_\varphi$ the mean over the planes of the grid and $I$ in A as in `sf_map_enclosed_current`. The Legendre transform in $\iota$

$$W_I(x)=\min_{\lambda,\chi}\Big[W_h(x,\lambda,\chi)-\sum_r w_r\,2\pi\,\frac{\mu_{0,\mathrm{SI}}}{\mu_0}\,I_*(\rho_r)\,\chi_r\Big] \tag{23}$$

is, also with [sheet currents](#model) between the points, stationary in $\chi_r$ exactly where $I(\rho_r)=I_*(\rho_r)$, and its minimiser is one positive definite solve, the corner of (18) extended by $\chi$ (diagonal $\chi\chi$ block). By the envelope theorem $\nabla_xW_I=\partial_xW_h$, and its Hessian is (18) with the border $B$ of $n\times(n_\mathrm{mode}+n_\mathrm{rad})$:

$$B_{g,n_\mathrm{mode}+r}=\frac{\partial^2W_h}{\partial x_g\,\partial\chi_r},\qquad \nabla^2W_I=A-BC^{-1}B^T. \tag{24}$$

The fixed boundary is one Newton solve of $W_I$ (`sf_map_solve`), with interfaces one trust-region solve, the free boundary one solve of $W_I-W_v$ at the circulation $\mu_{0,\mathrm{SI}}I_*(1)$: no $\iota$ loop, no circulation passes. Between the radial points $\iota$ is the cubic Hermite in $s$ through $\chi_r/\Phi'_r$ (`current_iota`).

With `prescribe_current` and `free_solver = 'trust'` (needed in free boundary only), $W_I$ is the default (`current_method = 'legendre'`). `current_method = 'iota_loop'` runs the $\iota$ loop (`nested_match_current`) instead: Broyden's method on $\iota$ at `iota_nodes` surfaces, with the map solved again at fixed $\iota$ in every step. `free_solver = 'newton'` always runs the loop.

| deck, 16 threads | $\iota$ loop | $W_I$, trust region | $\Delta r_\mathrm{axis}$ | $\Delta W_B/W_B$ | $\Delta\iota_\mathrm{edge}$ |
|---|---|---|---|---|---|
| `spline-fourier-tokamak-current` | 0.56 s | 0.43 s | $1\times10^{-8}$ m | $9\times10^{-9}$ | $9\times10^{-7}$ |
| `qi-nfp2-current-free`, map modes 6, 4, 8 elements | 16.2 s | 14.0 s | $2.1\times10^{-4}$ m | $1.3\times10^{-6}$ | $1.7\times10^{-2}$ |

The $\iota$ loop matches $I$ in the plane $\varphi=0$ only. On the QI deck the
solved state carries 1.0 kA through the mean plane at $\rho=0.95$ while
$I(\varphi=0)\approx0$, and the state of (23) carries $8\times10^{-6}$ A in
the mean and $-1.0$ kA at $\varphi=0$: the harmonic $\lambda$ satisfies
$j^\rho=0$ only weakly. With the loop on the plane mean both agree to
$2\times10^{-6}$ m in the axis, $5\times10^{-9}$ in $W_B$ and $2\times10^{-5}$ in
the edge $\iota$ (the loop's polynomial $\iota$ on 8 surfaces).

## Anisotropic pressure

A species with the temperatures $T_\parallel$ and $T_\perp$ along and across the field adds the parallel pressure $h(s,B)$. The energy becomes

$$W=\int\Big(\frac{B^2}{2\mu_0}-p(s)-h(s,B)\Big)dV,\qquad p_\perp=h-B\,\partial_Bh, \tag{24a}$$

and with $\tau=1-\mu_0(p_\parallel-p_\perp)/B^2$ its stationary points satisfy

$$\nabla\cdot\Big[\Big(p+p_\perp+\frac{B^2}{2\mu_0}\Big)\mathsf I-\frac{\tau}{\mu_0}BB\Big]=0 . \tag{24b}$$

The distribution $F\propto\exp(-\mu B_c/T_\perp-|E-\mu B_c|/T_\parallel)$, $E$ the energy, $\mu$ the magnetic moment and $B_c$ a constant field, gives with $b=B/B_c$, $t=T_\perp/T_\parallel$ and $u=t(1-b)$

$$h=p_h(s)\,b\,f(u),\qquad f=\begin{cases}1/(1-u),&b\ge1\\(1+u-2u^{5/2})/(1-u^2),&b<1 .\end{cases} \tag{24c}$$

For $t=1$ and $b\ge1$ everywhere $h=p_h(s)$ is isotropic.

With $e=B^2/2\mu_0$, the point energy $w_0=Je$ of the field alone, $\tau=1-h_e$ and $p_*=(p+h-eh_e)/\tau$, the derivatives of $w=w_0-J(p+h)$ are

$$dw=\tau\,(dw_0-p_*\,dJ),\qquad d^2w=\tau\,(d^2w_0-p_*\,d^2J)-\frac{h_{ee}}J\,q\otimes q,\qquad q=dw_0-e\,dJ . \tag{24d}$$

Both brackets and $q$ are those of the isotropic energy at the pressures $p_*$ and $e$, so no further leaves of the map are needed (`milca_hot_pressure`). $W$ is no longer quadratic in $\lambda$, and the elimination iterates Newton's method.

- $\tau>0$ excludes the firehose instability. The Hessian in $\lambda$ stays positive definite as long as $\tau-2e\,h_{ee}>0$, the mirror criterion, and the elimination fails beyond it.
- A prescribed current is that of $\tau B$. It equals the current of $B$ at an edge without anisotropic pressure.
- $f$ has a singular third derivative at $b=1$. Where $B$ crosses $B_c$ the solution converges algebraically.
- The second variation of (24a) gives the [ideal modes with the periods of the equilibrium](stability-benchmarks.md#hessian-of-the-map-energy), a lower bound with respect to the kinetic response of the fast particles for $\partial F/\partial E<0$. Modes of any mode number, with resistivity and a free edge, come from the [flux-coordinate solver](stability-flux-coordinates.md#anisotropic-pressure). `wout_file` holds the species as additional variables `hot_pressure`, `hot_anisotropy` and `hot_critical_field`, and `presf` stays $p$ alone. Programs of MILCA that need $p=p(s)$ refuse such a file.

Checks (`hot_pressure`): $h$ and $p_\perp$ of (24c) against velocity integrals of $F$, $10^{-8}$. (24b) on solved equilibria by finite differences, relative to $\nabla B^2/2$. The stellarator is a rotating ellipse with two field periods and $\iota=0.447+0.012s$, free of resonances with $m<22$. With $\iota=0.42+0.06s$, across 4/9, the residual stays at 1.5e-3.

| $m_\mathrm{max}$, elements | 4, 6 | 6, 8 | 8, 10 | isotropic pressure instead |
| --- | --- | --- | --- | --- |
| $B>B_c$, $t=3$ | 2.3e-3 | 9.2e-4 | 1.9e-4 | 4.1e-2 |
| $B<B_c$, $t=3$ | 2.9e-3 | 1.2e-3 | 2.4e-4 | 3.5e-2 |

| stellarator, $B<B_c$, $t=3$: $m_\mathrm{max}$, elements | 5, 6 | 7, 9 | 10, 14 | 13, 18 | isotropic pressure instead |
| --- | --- | --- | --- | --- | --- |
| $n_\mathrm{max}=3$ | 2.1e-3 | 7.9e-4 | 2.4e-4 | 6.7e-5 | 4.1e-2 |

ANIMEC, the version of VMEC with anisotropic pressure in [STELLOPT](https://github.com/PrincetonUniversity/STELLOPT), uses (24c) too. Rotating ellipse
with two field periods, $R_0=3$ m, $a=1$ m, edge flux 3 T m², $\iota=0.447+0.012s$, $p=p_h=20$ kPa $(1-s)$ and $t=3$
([inputs and numbers](https://github.com/itpplasma/milca-benchmark-data/tree/main/benchmarks/equilibrium-anisotropic)). Shift in mm against isotropic
pressure of 40 kPa $(1-s)$ at $\varphi=0$:

| | $B_c=1$ T, ANIMEC | $B_c=1$ T, MILCA | $B_c=2$ T, ANIMEC | $B_c=2$ T, MILCA |
| --- | --- | --- | --- | --- |
| axis | 49.7 | 49.6 | -22.6 | -22.9 |
| $s=1/4$, outboard | 17.1 | 17.4 | -21.9 | -21.9 |
| $s=1/4$, inboard | 49.9 | 49.5 | -9.1 | -9.1 |
| $s=1/2$, outboard | 4.7 | 4.2 | -18.6 | -18.8 |
| $s=1/2$, inboard | 33.5 | 33.8 | -0.4 | -0.8 |

- With 201 surfaces the axis of ANIMEC lies 1.5 to 1.8 mm inside that of MILCA, for isotropic pressure too. Twice the surfaces halve the
  error of ANIMEC there, and the extrapolated axis differs by 0.4 mm in all three cases.
- With 20 instead of 14 elements MILCA changes by at most 0.15 mm, and by up to 1.1 mm at $B_c=1$ T, where the field crosses $B_c$.

The derivatives (25) and (26) in the edge, $\iota$, $p$, $p_h$ and the edge flux agree with differences of solved equilibria to $2\cdot10^{-8}$.

## Adiabatic pressure

With an adiabatic index $\gamma > 0$ the mass function $K(s)$ per flux surface is fixed instead of the pressure. The equilibrium minimises the Kruskal--Kulsrud energy

$$W[R,Z,\lambda] = \int\frac{|B|^2}{2\mu_0}\,dV + \int_0^1 K(s)\,f(V'(s))\,ds,\qquad p(s)=\frac{K(s)}{V'(s)^\gamma}, \tag{24e}$$

$$f(v)=\frac{v^{1-\gamma}-1}{\gamma-1},\qquad f'(v)=-v^{-\gamma},\qquad \lim_{\gamma\to1}f(v)=-\ln v, \tag{24f}$$

with $V'(s)=dV/ds$ over the full torus and $K$ carrying $\mu_0$.

At every radial quadrature point $\rho_r$ ($s_r=\rho_r^2$, $ds=2\rho\,d\rho$) the discrete differential volume is

$$v_r = \frac{4\pi^2}{n_\theta n_\varphi}\sum_{i,j}J_{rij},\qquad V'_r = \frac{v_r}{2\rho_r},\qquad p_r = \frac{K(s_r)}{(V'_r)^\gamma}. \tag{24g}$$

Because $V'_r$ depends only on the map coefficients active on the element of $\rho_r$, the thermal energy $W_{\mathrm{th},r}=w_r\,2\rho_r\,K(s_r)\,f(V'_r)$ has gradient and Hessian

$$\frac{\partial W_{\mathrm{th},r}}{\partial x} = -w_r\frac{4\pi^2}{n_\theta n_\varphi}p_r\sum_{i,j}\frac{\partial J_{rij}}{\partial x}, \tag{24h}$$

$$\frac{\partial^2 W_{\mathrm{th},r}}{\partial x^2} = -w_r\frac{4\pi^2}{n_\theta n_\varphi}p_r\sum_{i,j}\frac{\partial^2 J_{rij}}{\partial x^2} + w_r\frac{\gamma\,p_r}{v_r}\left(\frac{\partial v_r}{\partial x}\right)\!\left(\frac{\partial v_r}{\partial x}\right)^T. \tag{24i}$$

The first term of (24i) and all of (24h) are the frozen-pressure derivatives at $p=p_r$; the volume gradient $\partial J/\partial u$ is `sf_point_gradient` at $\Phi'=\chi'=0$, $p=-1$ (proved in `gen/gen_spline_fourier_map.f90`). The rank-1 stiffening term in (24i) couples only the $p+1$ active spline slots of $\rho_r$, so it enters `point_classes` directly and preserves the band structure of the Hessian. Since $V'_r$ is independent of $\lambda$ and $\chi$, $\lambda$ and prescribed-current elimination remain exact quadratic minimisations, and `sf_map_adiabatic_pressure` stores the solved $p(s)$ as a cubic Hermite profile in `map%profile` after the solve.

In `nested_equilibrium` (`gamma > 0`), $K(s)$ follows VMEC's normalisation $K(s)=\mu_0 P(s)\,(2\pi|\Phi_\mathrm{edge}|R_{00})^\gamma$, where $P$ is the `pressure` profile and $R_{00}=\mathrm{rbc}(0,0)$, and `milca_import` imports `GAMMA` from VMEC `INDATA` files.

Checks (`spline_fourier_adiabatic`) on a two-period rotating ellipse ($\gamma = 5/3$, $\gamma = 1$, $\gamma = 1 + 10^{-7}$) and an axisymmetric tokamak with prescribed current:

- directional gradient against energy finite differences: $\le 5.6\cdot 10^{-10}$ ($2.8\cdot 10^{-11}$ at $\gamma = 5/3$);
- band Hessian action against gradient finite differences: $\le 4.2\cdot 10^{-10}$, with positive stiffening over the frozen-pressure Hessian;
- at a solved fixed-pressure state with $K = p^* (V'^*)^\gamma$, the adiabatic gradient and kinetic integral match and Newton from the cold start recovers the state and $p(s)$ in 9--10 iterations to $< 10^{-8}$;
- trust-region solve (`sf_trust_solve`) with prescribed current and mass-continuation tangent (`sf_trust_tangent`) agree with finite differences to $1.5\cdot 10^{-9}$.

## Error bands

Let \(u_0,u_1,u_2\) be equilibria in three successively richer spaces. A step has 3/2 the elements, two more poloidal and one
more toroidal harmonic and, at sheets, one more halving. If every refinement reduces the distance to the exact equilibrium \(u\)
at least by a factor \(q<1\), the triangle inequality gives

\[
\lVert u-u_2\rVert\le\frac{q}{1-q}\,\lVert u_2-u_1\rVert ,
\]

since \(\lVert u-u_2\rVert\le q\lVert u-u_1\rVert\le q\,(\lVert u-u_2\rVert+\lVert u_2-u_1\rVert)\).
`nested_error_band` measures \(q=\lVert u_2-u_1\rVert/\lVert u_1-u_0\rVert\) as the root mean square normal distance of the
flux surfaces, takes at least 1/2, and gives no band above 0.8. Unresolved bending at a resonance has \(q=2^{-1/2}\) per
halving in the norm of the energy. The assumption that q holds beyond \(u_2\) is not proved, so the band is an indicator.

- The solved state is \(u_2\) first. The two poorer spaces cost less than its solve. Where they cannot hold the edge or the
  distances do not shrink, it becomes \(u_1\) and then \(u_0\), and its own distance to \(u_2\) adds to the band.
- With a fixed edge each state starts from its neighbour by Newton steps with the exact Hessian. Where they fail or end
  at a saddle point, the solver of the given state takes over. That solver is used from the start with a free edge, which moves too far for
  Newton steps, Fewer harmonics move the slice angle of a free
  edge, and the interior moves with it by \(\rho^m\) in every harmonic, or the map folds.
- A result \(f\) derived from the equilibrium, such as a growth rate, has the band
  \(\lvert f(u_1)-f(u_2)\rvert\,q/(1-q)\) around \(f(u_2)\). `nested_equilibrium` writes the neighbour and the factor next to `wout_file`.
- `direction = 'direct'` takes the same rule from two coarser solves. With a fixed edge its chart keeps the harmonics of the edge and only the
  direct map loses some. For precise QA with 8 elements and 6 harmonics the band of the surfaces is 2.3e-5 m, the distance to 12 elements and 8
  harmonics is 1.4e-5 m, and the axis is 8e-7 m from that of the inverse map with 18 elements.
- Elements and harmonics change together. For a rotating ellipse (N = 5, iota from 0.86 to 0.96) more elements move the surfaces by
  8e-6 m at m <= 4 and by 4.3e-4 m at m <= 9, so bands of separate refinements do not add up.

| Rotating ellipse with pressure, m <= 6, 4 elements | band of the surfaces (m) | distance to m <= 10, 8 elements (m) |
|---|---|---|
| smooth iota | 1.1e-3 | 4.0e-4 |
| sheet with a step 0.02 of iota | 1.4e-3 | 1.1e-3 |

## Derivatives in the data

With $y$ the free coefficients and $\vartheta$ the edge coefficients, the
coefficients of $\iota$ and $\mu_0p$ and the edge flux, the solution has
$W_y(y,\vartheta)=0$. For an observable $J(y,\vartheta)$:

$$W_{yy}\,\delta y=-W_{y\vartheta}\,\delta\vartheta, \tag{25}$$

$$\frac{dJ}{d\vartheta}=J_\vartheta-\mu^TW_{y\vartheta},\qquad W_{yy}\,\mu=J_y . \tag{26}$$

$W_{yy}$ is the exact Hessian with border and corner of (18), factored once.
The iteration that found $y$ does not enter.

$W_{y\vartheta}$ needs the mixed derivatives of $w$ in $u$ and the fluxes
$(f,g)=(\Phi',\iota\Phi')/2\pi$. The magnetic part of $w$ is quadratic in $(f,g)$ and the
other part linear in $\mu_0p$:

$$f\,\partial_fw_u+g\,\partial_gw_u=2\,w_u|_{p=0},\qquad
\partial_{\mu_0p}w_u=w_u|_{f=g=0,\ \mu_0p=1}. \tag{27}$$

With a prescribed current $I(s)$, $\iota$ at the radial points belongs to $y$ and $I$ to
$\vartheta$. In free boundary the edge belongs to $y$ as well, and $W$ contains the
vacuum energy $E(y,B_e)$ at fixed circulation of (F1). Rows that fix the poloidal
angle border $W_{yy}$, with multipliers from least squares. The exterior field
enters only through

$$W_{y\vartheta}\,\delta\vartheta=E_y(B_e+\delta B_e)-E_y(B_e)\ \text{to first order}
=\tfrac12\big[E_y(B_e+\delta B_e)-E_y(B_e-\delta B_e)\big]. \tag{28}$$

The difference is exact because $E$ is quadratic in $B_e$.

- `sf_linear_t` (`milca_spline_fourier_sensitivity`) holds the factor, `tangent` is
  (25) and `adjoint` (26), for the harmonic $\lambda$, prescribed $\iota$ or current, fixed
  or free boundary (prescribed current only).
- `sf_external_load` (`milca_spline_fourier_free_boundary`) is (28) for a change of
  the coil field and of the circulation. In free boundary `adjoint` returns the
  factor $-\mu$ of this load.
- `sf_external_pullback` transposes (28): it turns $-\mu$ into weights $a_k$, $m_k$ at
  fixed points $x_k$ on and inside the edge,

  $$dJ=\sum_k a_k\cdot\delta B_e(x_k)+m_k:\nabla\delta B_e(x_k), \tag{29}$$

  and `coil_set_b_pullback` (`milca_coils_3d`) gives from them the derivatives in the
  current and every polyline point of each coil. One adjoint solve so serves any
  number of coil parameters: shape, displacement, tilt, current. The points $x_k$ cover all
  field periods, so the change of a single coil gives the response to its mean over the
  periods. Numbers that keep their value under the rotation by a period have no other response of
  first order, such as the growth rate of a [family](stability-flux-coordinates.md) $n_0$ with
  $2n_0$ a multiple of the field periods. In the other families $n_0$ and $-n_0$ have the same
  rate, and an error with the toroidal number $2n_0$ splits it in first order.
- `sf_flux_pullback` (`milca_spline_fourier_flux`) gives the derivatives of a
  [growth rate or ballooning limit](stability-flux-coordinates.md#derivatives-of-the-growth-rate).
- `coil_growth` (`milca_coil_growth`) joins these steps: growth rate of the fastest ideal mode
  with a free edge, its derivatives in the logarithm of every coil current and in every
  coil point. `nested_equilibrium` writes them with
  [`coil_growth_file`](../doc/user/nested-equilibrium.md).
- `coil_symmetry` does the same for the [deviation from quasi-symmetry](stability-flux-coordinates.md#deviation-from-quasi-symmetry).
- `sf_edge_tangent` and `sf_edge_pullback` do the same for the
  [field on the plasma edge](#field-on-the-plasma-edge).
- `sf_linear_t%follow` goes from a state to the one in a changed exterior field, for example of displaced coils, by the steps
  $W_{yy}\,\delta y=-W_y$. A step is halved until the next correction with the same factor is shorter, and the factor is renewed when the
  corrections shrink by less than a factor of three.
  The state may be a saddle point of the energy, which a [minimisation](#vacuum-energy-and-its-exact-hessian) leaves. Every equilibrium
  with an ideal instability is one once its symmetry allows the mode.
- `nested_unfold` writes a state on several of its field periods, without stellarator symmetry if asked, on the same points. It
  solves the same discrete equations. Followed from there, the state takes errors that break its symmetry.

`spline_fourier_sensitivity` checks a torus with two field periods against
re-solved equilibria, by differences of fourth order in the step. The state
agrees to $4\times10^{-10}$, the growth rate and the ballooning limit to
$5\times10^{-9}$, and (25) and (26) agree with each other to $10^{-11}$. `spline_fourier_sensitivity_asymmetric`
repeats this with the origin of $\varphi$ off the symmetry plane, in the space without stellarator symmetry (18a). The growth
rate and the ballooning limit change by $10^{-13}$. `spline_fourier_sensitivity_anisotropic` adds a species with
$T_\perp=2T_\parallel$, whose pressure is a further group of data. The ideal growth rate agrees to $7\times10^{-8}$ and that of a resistive mode with ion
drift to $9\times10^{-8}$ at half the step.
`spline_fourier_current_sensitivity_fixed` and `_free` do the same with a prescribed
current, the second between a wire, two loops and two window coils whose currents
change. The state agrees to $3\times10^{-10}$, the growth rate and the ballooning
limit to $2\times10^{-8}$. The re-solved states keep the exterior source surface of
the unchanged state. Placing it anew changes the difference quotients by 1 to 3 %.
The second test also displaces all coil points and compares the derivatives from (29)
with re-solved equilibria: $4\times10^{-7}$ in the growth rate, $10^{-7}$ in the
ballooning limit. `spline_fourier_current_sensitivity_kink` checks `coil_growth` on an external
kink (2, -1) to $4\times10^{-5}$, the error of the vacuum matrix on 48 x 24 points. `coil_pullback` checks (29) against (28) to $10^{-14}$ for the
currents and $2\times10^{-10}$ for the shape.

## Field on the plasma edge

Outside the plasma its currents give the field of the sheet current

$$\mu_0\mathbf K=\mathbf n\times\mathbf B,\qquad
\mu_0\mathbf K\,dS=(\mathbf x_\theta\times\mathbf x_\varphi)\times\mathbf B\,d\theta\,d\varphi \tag{30}$$

on the edge, up to the orientation of $\mathbf n$. The signal $s$ of a magnetic sensor is therefore a function of the position
$\mathbf x$, its derivatives $\mathbf x_\theta,\mathbf x_\varphi$ and the field $\mathbf B$ there:

- `sf_edge` (`milca_spline_fourier_edge`) returns these four vectors at given angles,
  `sf_edge_tangent` their change with the state (25).
- `sf_edge_pullback` takes $\partial s/\partial(\mathbf x,\mathbf x_\theta,\mathbf x_\varphi,\mathbf B)$ and returns
  $ds/d\vartheta$ through (26).

[TIAGO](../benchmarks/tiago-provider/README.md#magnetic-sensors) computes $s$ and these partial derivatives.

The tests of the [data derivatives](#derivatives-in-the-data) include a weighted sum of the four vectors. It agrees
with re-solved equilibria to $10^{-9}$, and (25) with (26) to $10^{-10}$, in fixed and free boundary, with prescribed
$\iota$ and prescribed current, with and without stellarator symmetry, and for currents and shape of the coils.

## Sections normal to a curve

The axis of a figure-eight is no function of $\varphi$, and the planes $\varphi=$ const cut the plasma badly. The sections then lie in the
planes normal to a closed curve $\Gamma(\varphi)$, where $\varphi$ is only a parameter of the curve. With the unit tangent $T$ and two unit
normals $N$, $B$ (`curve_chart_t`)

$$X=\Gamma+q_1N+q_2B,\qquad X_\rho=q_{1\rho}N+q_{2\rho}B,\qquad X_\theta=q_{1\theta}N+q_{2\theta}B,$$

$$X_\varphi=\underbrace{(c_1+c_2q_1+c_3q_2)}_{h}\,T+(q_{1\varphi}-c_4q_2)\,N+(q_{2\varphi}+c_4q_1)\,B, \tag{31}$$

$$c_1=|\Gamma'|,\quad c_2=N'\cdot T,\quad c_3=B'\cdot T,\quad c_4=N'\cdot B .$$

- In cylindrical coordinates $X_\varphi=R\,e_\varphi+R_\varphi e_R+Z_\varphi e_Z$. The energy density (1) depends only on lengths and angles of the
  tangents, so it is the same function after $R\to h$, $R_\varphi\to q_{1\varphi}-c_4q_2$ and $Z_\varphi\to q_{2\varphi}+c_4q_1$. No new kernels are needed.
- The replacement is linear in the local variables. The gradient takes its transpose, the Hessian the transpose from both sides, and the derivatives in the data
  follow the same way.
- $\iota$ counts turns about $\Gamma$ relative to $N$. If $N$ turns $k$ times about a circle, $\iota$ becomes $k-\iota$ of cylindrical coordinates.
- Fixed boundary only. The free boundary, the VMEC file and with it the stability programs need $R$, $Z$.

| Check | Difference |
|---|---|
| rotating ellipse with 2 % beta in a frame that turns with it, against cylindrical coordinates (`spline_fourier_curve`) | energy 2e-12, axis 4e-8, field on the edge 8e-6 |
| [figure-eight](../benchmarks/figure-eight/README.md) against GVEC | magnetic energy 3e-11, axis 3.0e-6 m of 0.18 m minor radius, field on the edge 3.0e-5 |

## GVEC conventions

GVEC's $\zeta=-\varphi$, so a GVEC Fourier mode $(m,n_G)$ is $(m,-n_G/N)$ here, an
$m=0$ sine coefficient changes sign, and $\iota=-\iota_\mathrm{GVEC}$. GVEC's
$W$ is $\mu_0$ times the energy, equal to $W$ here. With the same elements,
degree, modes, quadrature and profiles, quadrature, basis values, profiles,
axis rows, initial map, geometry, energy and gradient agree with GVEC traces
(`test/data/gvec-match/<case>`) to roundoff. GVEC stops when its $\lambda$
step falls below $10^{-9}$, so both solvers stop on the valley (16): the
converged states agree to about $10^{-10}$ in $W$ and in geometry to the
truncation error.

## Start axis of the W7-X decks

The simsopt W7-X decks are current-free in VMEC. Here $\iota$ is a degree-7
fit to the VMEC profile and the boundary is cut to $m\le6$, $\lvert n\rvert\le6$.
On the W7-X standard configuration the start map folds about the section
centroid. The deck's axis (`deck_raxis_cc`, `deck_zaxis_cs`, written by
`milca_import`) is then the start axis.

GVEC's W7-X example prescribes $\iota=-0.863\ldots-1.004$, while the vacuum
transform of its boundary is $+0.875\ldots+1.049$. The prescribed $\iota$ then
needs a toroidal current of about 1.9 MA, and the state is Mercier-unstable
on every surface ($D_\mathrm{Merc}<0$, $D_\mathrm{Well}<0$). No code converges
on it, and $W$ falls with every resolution level. With $\iota$ reversed the
deck is well posed. The deck as given is no accuracy reference.

## Free boundary

`free_boundary` with `discretisation = 'spline_fourier'`
([input](nested-equilibrium-input.md#free-boundary)): the coefficients of the
last slot ($\rho=1$) become unknowns, module
`milca_spline_fourier_free_boundary`. Outside the plasma boundary $\Gamma$

$$B=B_e+\nabla u,\qquad B_e=B_\mathrm{coil}+\Gamma_I\,b_I,\qquad \partial_nu=-B_e\cdot n\ \text{on}\ \Gamma,\qquad u\to0, \tag{F1}$$

$B_\mathrm{coil}=\sum_k\mathrm{EXTCUR}_k\,b_k$ the mgrid groups, $b_I$ the
field of a closed filament along the magnetic axis with circulation one around
$\Gamma$, and $\Gamma_I=\oint B\cdot\partial_\theta X\,d\theta$ the
circulation of the plasma field at $\rho=1$ (mean over the planes). $b_I$ is
curl free outside the plasma, so $B$ is the unique decaying exterior field
with $B\cdot n=0$ and circulation $\Gamma_I$, and the filament's position does
not enter. The force on a boundary coefficient $c$ is the shape derivative of
minus the exterior magnetic energy at fixed coil currents,

$$F_c=\int_\Gamma\frac{|B_t|^2}{2}\,\frac{\partial X}{\partial c}\cdot n\,dA,\qquad
\frac{\partial W}{\partial c}+F_c=\int_\Gamma\frac{|B_t|^2-|B_\mathrm{in}|^2-2\mu_0p}{2}\,\frac{\partial X}{\partial c}\cdot n\,dA, \tag{F2}$$

so a zero gradient is pressure balance. $u$ is a sum of point sources on
$\Gamma$ with its $m>0$ coefficients scaled by $\alpha=0.6$ (method of
fundamental solutions), $n_\theta$ lines in $\theta$, each with a strength
that is a trigonometric polynomial of degree $n_h$ in $N_\mathrm{fp}\varphi$,
repeated over the field periods. The strengths fit $\partial_nu=-B_e\cdot n$
in least squares on $2n_\theta\times\max(8,2(2n_h+1))$ points of a period.
$B_t$ is evaluated on the angular quadrature grid of the map.

Newton (`sf_map_solve` with a boundary force):

- Jacobian: the exact Hessian of $W$ plus the derivative of the discrete
  $F$. With $N=\partial_\varphi X\times\partial_\theta X$, $n=N/|N|$,
  the fit $Aq\approx b$ ($A=QR$, $b=-B_e\cdot n$ at the collocation
  points) and a boundary motion $\delta X$:

  $$\begin{aligned}
  \delta n&=(I-nn^T)\,\delta N/|N|,\\
  \delta q&=R^{-1}Q^T(\delta b-\delta A\,q)+R^{-1}R^{-T}\delta A^T(b-Aq),\\
  \delta B&=(\nabla B_e+\nabla\nabla u)\,\delta X+\nabla u(\delta q),\\
  \delta F_c&=\sum w\Big[\big(B_t\cdot\delta B-(B\cdot n)\,B_t\cdot\delta n\big)\,
  \partial_cX\cdot N+\tfrac12|B_t|^2\,\partial_cX\cdot\delta N\Big],
  \end{aligned}\tag{F3}$$

  $w$ the grid weight. $\nabla B_e$ is a central difference of the coil
  field, the rest is exact. `differenced` switches to central differences
  of $F$, each column refitting $u$.
- $\Gamma_I$ is held during a solve, so that $F$ is a gradient, and then
  corrected by secant steps on $f(\Gamma_I)=\Gamma_\mathrm{plasma}-\Gamma_I$
  until $|f|\le\mathrm{tol}\,|\Gamma_I|$.
- Gauge: a relabelling $\theta\to\theta+\eta$ of the boundary keeps its
  shape and is a near-null direction. The boundary step is restricted to
  $\int(\delta R\,R_\theta+\delta Z\,Z_\theta)\sin(m\theta-nN_\mathrm{fp}\varphi)=0$
  for every sine mode, and the convergence norm uses the gradient in that
  complement. Without the restriction Newton stalls.
- Angle remap: the steps move the boundary normal to itself, which
  bunches its points where it moves far (CTH-like deck at zero current from
  its own boundary: $|x_\theta|$ fell to $2.5\times10^{-4}$ against a mean
  of 0.15, then the edge folded). The boundary at the first free-boundary
  solve is the reference $x_0$. When min/max of $|x_\theta|/|x_{0,\theta}|$
  falls below 1/2 at an accepted state, $\theta$ is remapped in every plane
  so that the arc length grows like that of $x_0$, $s(\theta_\mathrm{old})=
  s_0(\theta)$, and the shift $\eta=\theta_\mathrm{old}-\theta$ is composed
  through all slots with the radial profile of the start map
  (`sf_gauge_retract`). Relabelling is no exact symmetry of the harmonic
  $\lambda$, so it happens at accepted states only. Equal arc length as the
  target instead of $x_0$ moved the QA and HSX boundaries by up to 9 mm
  through the truncation of the relabelled spectrum.
- A step is accepted when it lowers that norm.
- Radial degree: a boundary error $\xi$ in a mode with parallel wave number
  $k_\parallel$ changes the pressure balance by about $B^2k_\parallel^2\xi$,
  so near a resonance the radial error of the edge field sets $\xi$. On a
  manufactured vacuum ellipse at edge $\iota=0.987$ (the $(5,1)$ mode,
  map $(10,8)$) the boundary is 82 / 33 / 9.7 / 6.5 µm from the exact one at 8
  / 16 / 32 / 64 cubic elements and 16 µm at 8 quintic ones. On the exact
  Solov'ev deck (mpol 22) 8 elements give 224 µm at degree 3 and 3.2 µm at
  degree 5. The default degree of `spline_fourier` is 5.

With `free_solver = 'trust'` the boundary minimises $W+e$ instead, $e=V-E$
the exterior energy at fixed coil currents and circulation up to a constant,

$$E=-\tfrac12\oint_\Gamma u\,B_e\cdot n\,dA,\qquad V=\tfrac12\int_S|B_e|^2\,dV,\qquad X=P+s(\Gamma-P),\quad P=A+\tfrac12(\Gamma_0-A),$$

$S$ the shell swept from $P$ to $\Gamma$ in each plane, $A$ the centre curve of
the filament and $\Gamma_0$ the boundary at the last rebase (below). The part of
the plasma inside $P$, where the filament field is singular, adds a constant
to $V$ and is never formed, so the integrand over $S$ is smooth and 16 Gauss
points in $s$ resolve it. A cut-off band around the filament in a volume swept
from the filament moves with $\Gamma$, and its quadrature error entered the
gradient at a level that no grid refinement removed. The gradient of $e$ is
exact for the discrete $V$ and agrees with the force (F2) as the grid is
refined.

### Vacuum energy and its exact Hessian

The trust-region solve (`free_solver = trust`) minimises $W+e$ with
$e=V-E$ (`sf_vacuum_energy`) at fixed coil currents and $\Gamma_I$. On the
uniform $n_\theta\times n_\varphi$ grid of a period with weight $w$, at each
node $X$, $N=\partial_\varphi X\times\partial_\theta X$, $g=-B_e\cdot N/|N|$
and $G=g|N|$:

$$E=\frac w2\sum_iu_iG_i,\qquad (\tfrac12-K)\,u=-S\,g, \tag{F4}$$

$S$, $K$ the Nyström single- and double-layer matrices (FortFEM toroidal
Nyström), and $V$ the shell integral above. With the adjoint $v$ of the
Lagrangian $L=\frac w2\sum uG+v^T(-Sg-(\tfrac12-K)u)$ and boundary
coefficients $x$:

$$\begin{aligned}
(\tfrac12-K)^Tv&=\tfrac w2\,G,\qquad
\dot u_c=(\tfrac12-K)^{-1}(\dot K_c u-\dot S_c g-S\dot g_c),\\
\frac{\partial E}{\partial x_c}&=v^T(\tfrac12-K)\,\dot u_c+\tfrac w2\,u^T\dot G_c,\\
\frac{\partial^2E}{\partial x_c\partial x_e}&=v^T\ddot K_{ce}u-v^T\ddot S_{ce}g
-(\dot S_c^Tv)^T\dot g_e-(\dot S_e^Tv)^T\dot g_c
+\sum_i\big(\tfrac w2u_i\ddot G_{i,ce}-(S^Tv)_i\,\ddot g_{i,ce}\big)\\
&\quad+P_c^T\dot u_e+P_e^T\dot u_c,\qquad P_c=\tfrac w2\dot G_c+\dot K_c^Tv,
\end{aligned}\tag{F5}$$

dots the derivatives along $\partial X/\partial x_c$ (no $\ddot u$ term:
$L$ is linear in $u$). $\dot S$, $\dot K$, $\dot S^T v$, $\dot K^T v$ and the
contractions $v^T\ddot S g$, $v^T\ddot K u$ are FortFEM's operator shape
derivatives; $g$, $G$ and the integrand of $V$ are generated with their
first and second derivatives in the local variables
$(R,R_\theta,R_\varphi,Z,Z_\theta,Z_\varphi)$ of each node
(`gen/gen_sf_vacuum.f90`, $B_e$ entering by its second-order jet). The trust
region takes (F5) minus the Hessian of $V$ as the boundary block of its model
Hessian.

On the same grid and Gauss points $s_q$ with weights $w_q$ in $s$,

$$V_h=w\sum_i\sum_q w_q\,\phi(X_{iq})\,J_{iq},\qquad \phi=\tfrac12|B_e|^2,\qquad J=\sigma R\,(R_sZ_\theta-R_\theta Z_s), \tag{V1}$$

$\sigma=\pm1$ the orientation, $R_s=\Gamma_R-P_R$, $Z_s=\Gamma_Z-P_Z$ and
$R_\theta=\partial_\theta P_R+s(\partial_\theta\Gamma_R-\partial_\theta P_R)$,
$Z_\theta$ alike. $P$ is fixed, so at node $i$ the integrand depends only on
$v=(\Gamma_R,\Gamma_Z,\partial_\theta\Gamma_R,\partial_\theta\Gamma_Z)$ there, and
$X$ is linear in $v$ with $X_a=\partial X/\partial v_a=s\,(e_R,e_Z,0,0)_a$.
With $J_a=\partial J/\partial v_a$, $J$ cubic in $v$,

$$\frac{\partial^2(\phi J)}{\partial v_a\partial v_b}=\big[(\nabla B_e X_a)\cdot(\nabla B_e X_b)+B_e\cdot\nabla\nabla B_e[X_a,X_b]\big]J+(B_e\cdot\nabla B_eX_a)\,J_b+(B_e\cdot\nabla B_eX_b)\,J_a+\phi\,J_{ab}. \tag{V2}$$

$v$ is linear in $x$, so the Hessian of $V_h$ in $x$ is (V2) summed with
weights and contracted with $\partial v/\partial x$, without further terms.
The generator proves (V2) against its symbolic second derivative.

The coil field is the tensor B-spline quasi-interpolant of the mgrid
(`sf_mgrid_field_t`), $C^{p-1}$ in $(R,\varphi,Z)$, so $E-V$ is twice
continuously differentiable in $x$. Each of its coefficients comes from 7
nodes per direction. The B-spline through all nodes would carry every coil
that crosses the grid along each grid line, decaying by a factor of 0.43 per
node at $p=5$. Tests: the remainder
$|e(x+h\delta)-e-h\nabla e\cdot\delta-\frac{h^2}2\delta^T\nabla^2e\,\delta|$
falls as $h^{3.00}$ for $h=10^{-2}\ldots10^{-4}$ m with outside dipoles,
with the filament 0.1 off centre and with the dipole field from a coarse
mgrid. The Hessian agrees with central differences of the exact gradient to
$5\times10^{-8}$, and to $1.4\times10^{-9}$ without the filament.

### Rebase of the vacuum term

The trust region minimises $F_c=W+e_c$, where $e_c$ depends on choices $c$
frozen between rebases: the filament, here the magnetic axis of the map, its
centre curve $A$, the inner surface $P=A+\frac12(\Gamma_0-A)$ and the Nyström
grid. With $W_v=\frac12\int_\mathrm{ext}|B_e+\nabla u|^2dV$, independent of $c$
because the exterior field is unique, and $W_v=\frac12\int_{\mathbb R^3}|B_e|^2dV
+E-V$:

$$e_c(\Gamma)=V_S-E=-W_v(\Gamma)+C(c),\qquad C(c)=\tfrac12\int_{\text{outside }P}|B_e|^2\,dV. \tag{R1}$$

$C$ does not depend on $\Gamma$. A rebase $c\to c'$ at an accepted point $x_k$
therefore changes the continuum energy by a constant, and the discrete one
($e_{h,c}$) by the difference of two quadrature errors $\varepsilon_h$:

$$e_{h,c'}(\Gamma)-e_{h,c}(\Gamma)=C(c')-C(c)+\varepsilon_h(c',\Gamma)-\varepsilon_h(c,\Gamma). \tag{R2}$$

The offset $o$ keeps the value at the rebase point:

$$F_{c'}(x)=W(x)+e_{h,c'}(\Gamma(x))+o',\qquad o'=o+e_{h,c}(\Gamma(x_k))-e_{h,c'}(\Gamma(x_k)),\qquad F_{c'}(x_k)=F_c(x_k). \tag{R3}$$

$c'$ and $o'$ are constants of $F_{c'}$, so (F5), (V1) and (V2) with $c'$ in
place of $c$ are its exact gradient and Hessian, and fortopt evaluates them at
$x_k$ after the rebase (`rebase` hook) before the next model. By (R1) the
gradients of all $e_{h,c}$ converge to $-\nabla W_v$ with the grid, and the
accepted values $F(x_k)$ fall monotonically across rebases by (R3).

A rebase is due when the boundary has moved a quarter of the way from
$\Gamma_0$ to $A$ at some grid point $i$:

$$t=\min_i\frac{(\Gamma_i-A_i)\cdot(P_i-A_i)}{|P_i-A_i|^2}<\frac32,\qquad t(\Gamma_0)=2,\qquad \text{the shell exists for } t>1. \tag{R4}$$

Each rebase needs a displacement of at least $\frac14|\Gamma_0-A|$, so
iterates that converge rebase finitely often, and the convergence theorems of
the trust region (Nocedal and Wright, Theorems 4.5, 4.6 and 4.9) hold for the
last $F_c$.

### Pressure continuation

At finite pressure the energy solve from the vacuum flux surface
(`free_solver = 'trust'`, `free_start = 'flux_surface'`, `free_continuation`,
all defaults with the trust region) starts at zero pressure and follows the
minimisers $x(\tau)$ of

$$F(x;\tau)=W_I(x;\tau p)+e(x),\qquad \tau:0\to1. \tag{P1}$$

$W_I$ is affine in $\tau$ at fixed $x$, and its minimisers in $(\lambda,\chi)$
do not depend on $p$, so the derivative of the gradient is the exact difference

$$g_\tau=\partial_\tau\nabla F=\nabla F(x;\tau+1)-\nabla F(x;\tau). \tag{P2}$$

On the slice $c(x)=0$ with Jacobian $A$, least-squares multipliers $\mu$ and
$K=\nabla^2F+\sum_j\mu_j\nabla^2c_j$, the derivative of the optimality
conditions $\nabla F+A^T\mu=0$, $c=0$ gives the tangent

$$\begin{pmatrix}K&A^T\\A&0\end{pmatrix}\begin{pmatrix}\dot x\\\dot\nu\end{pmatrix}=\begin{pmatrix}-g_\tau\\0\end{pmatrix},\qquad \dot x=-K_\rho^{-1}(g_\tau+A^T\dot\nu),\quad \dot\nu=-(AK_\rho^{-1}A^T)^{-1}AK_\rho^{-1}g_\tau, \tag{P3}$$

$K_\rho=K+\rho A^TA$ with the least $\rho\in\{0,\rho_0,10\rho_0,\dots\}$ that
makes it positive definite (`sf_trust_tangent`). $K_\rho\dot x=K\dot x$ for
$A\dot x=0$, so $\rho$ does not change $\dot x$. If no $\rho$ up to $10^5\rho_0$
does, $K$ has a negative or zero direction on the null space of $A$: the state
is no strict minimum, and the continuation stops there with that diagnosis.
Otherwise the predictor $x+\Delta\tau\,\dot x$ starts the trust region at
$\tau+\Delta\tau$, solved to $10^{-6}$ of the gradient scale before the
last step. $\Delta\tau$ starts at $\frac14$, doubles after a corrector of at
most 8 steps (up to $\frac12$) and halves after a failed one.

The predictor error is $O(\Delta\tau^2)$: on the spring boundary of
`spline_fourier_map_derivatives` the remainder $|x(\tau+t)-x(\tau)-t\dot x|$
falls as $t^{2.00}$ for $t=0.04$ to $0.01$, against $t^{1.00}$ for
$|x(\tau+t)-x(\tau)|$.

### Convergence statement of the pressure-balance Newton

The run prints, and `summary.json` holds as `boundary_correction_m` and
`newton_h`, the largest displacement of the boundary along its section normal
in the last accepted Newton step and $h=2|\delta x_k|/|\delta x_{k-1}|$ of the
last two steps ($-1$ unless both were full Newton steps). With $h<\frac12$ the
solve is inside the region of quadratic convergence and the boundary of the
discrete problem is within about twice the correction. Both numbers are
estimates, and they hold at any pressure.

They do not include the discretisation. A defect $\epsilon_B$ of the resolved
pressure balance moves the softest boundary mode by
$\epsilon_B\,k/(k_\parallel^2(1+\coth ka))$
([derivation](resonant-boundary-certificate.md), equation (7a)). On the QA
coils (2400 m per unit $\epsilon_B$ in the mode (5,2)) the solve ends with a
correction of $1.0\times10^{-9}$ m and $h=0.05$, while the boundary is 0.70 mm
from the traced flux surface, 0.28 mm of it in that mode:

| changed from map modes 10, 6, 8 radial elements, $101^2$ field grid of degree 5 | (5,2) amplitude (mm) | max (mm) |
|---|---|---|
| nothing | 0.276 | 0.70 |
| field grid $201^2$ | 0.276 | 0.70 |
| field grid degree 3 | 0.278 | 0.70 |
| 12 radial elements | 0.274 | 0.69 |
| $\iota$ raised by $10^{-4}$ | 0.275 | 0.70 |
| toroidal map modes 8 | 0.276 | 0.67 |
| exterior grid $100\times60$ | 0.325 | 0.79 |
| poloidal map modes 12 | 0.208 | 0.57 |
| map modes 14, 8 | 0.142 | 0.41 |

The error is the poloidal resolution of the pressure balance, map modes and
the exterior grid that follows them, of $1.2\times10^{-7}$ to
$6\times10^{-8}$ in $\epsilon_B$, times the amplification. It is a floor of the
pressure-balance form at these mode numbers, not a defect of the field, the
radial resolution or the profile. The flux-surface closure below leaves
0.009 mm in the same mode. The shares of the map truncation and of the
exterior grid are not separated.

At finite pressure, on the exact Solov'ev free boundary of
`benchmarks/free-boundary-exact` (beta 1.7 %, start 0.22 m from the exact
boundary $\psi=\psi_b$, 8 radial elements), the distance is
$(\psi-\psi_b)/|\nabla\psi|$:

| poloidal map modes | last correction (m) | $h$ | max distance (mm) | rms (mm) | wall time, 8 threads |
|---|---|---|---|---|---|
| 8 | $4.4\times10^{-10}$ | 0.06 | 17.4 | 6.2 | 1.6 s |
| 12 | $7.9\times10^{-10}$ | 0.01 | 0.98 | 0.39 | 2.2 s |

The correction certifies the discrete solve in both runs. The distance to the
exact boundary is the discretisation, and only the change between the two
resolutions shows it.

### Flux-surface closure for vacuum fields

With `free_closure = 'flux_surface'` and zero pressure the boundary is not
closed by pressure balance. It is the flux surface of the coil field that
encloses `phiedge` ([derivation](resonant-boundary-certificate.md), equations
(2) to (4)), and the interior is then solved at that boundary. Each boundary
point moves by $w$ on the ray from the centroid of its start section through
its start position. Where a start section is not star-shaped about its centroid,
as the bean of W7-X, the points move along the normals of the sections instead.
The Fourier coefficients of $w$ minimise

$$
\frac{\sum_{ij}(\mathbf B\cdot\mathbf N)_{ij}^2}{\sum_{ij}\big(|\mathbf B|^2|\mathbf N|^2\big)_{0,ij}}+\Big(\frac{\Phi-\Phi_0}{\Phi_0}\Big)^2
$$

on a grid of four points per mode, with $\mathbf N=\mathbf x_\theta\times\mathbf x_\varphi$ from
spectral derivatives, $\Phi$ the enclosed toroidal flux and the subscript 0 the
start boundary. The minimiser is the trust-region Levenberg–Marquardt method of
fortopt (Moré 1978) with the exact Jacobian

$$
\delta(\mathbf B\cdot\mathbf N)=(\nabla\mathbf B\,\delta\mathbf x)\cdot\mathbf N+\mathbf B\cdot(\delta\mathbf x_\theta\times\mathbf x_\varphi+\mathbf x_\theta\times\delta\mathbf x_\varphi)
$$

and the exact first variation of the discrete flux integral. A trial step on
which the direction of motion is no longer transverse to a section, or a section
leaves the field grid, is rejected and the trust region shrinks. Where the interior of the deck folds under the new
boundary, the map starts again from it about the centroid axis. `flux_surface_modes` sets the poloidal and toroidal mode
numbers of $w$, by default $\max(20,2M+4)$ and $\max(12,2N+4)$ for map modes
$M,N$. The far start is first solved with half of them, where its many steps
are cheap, and the full modes take a few steps from there, since each step
factors a dense Jacobian at a cost that grows as the cube of the modes. The run
prints, for both stages, the trust-region steps, the rejected ones, the last
change of $w$ in metres and the wall time with its share in the Jacobians.

The closed surface keeps the angle of the start, which has a wide spectrum. It
enters the map in the slice angle of the trust region (`free_solver = 'trust'`)
instead. In every plane $\varphi_j$, with $X$ the trigonometric interpolant of
the samples in $\theta$, the relabelling $\eta_j(\theta)$ of harmonics below
the number of samples $n_\theta$ solves

$$
\min_{\eta_j}\ \frac12\int_0^{2\pi}\big|Y_{\theta\theta}\big|^2\,d\theta+\frac12\big(R_{1s}-Z_{1c}\big)^2,
\qquad Y=X(\theta+\eta_j,\varphi_j),
$$

$$
Y_{\theta\theta}=X_{uu}(1+\eta_\theta)^2+X_u\,\eta_{\theta\theta},\qquad u=\theta+\eta_j,
$$

where $\int|Y_{\theta\theta}|^2=\pi\sum m^4(R_m^2+Z_m^2)$ is the spectral width
of the whole section and $R_{1s}$, $Z_{1c}$ are the $\sin\theta$ part of $R$ and
the $\cos\theta$ part of $Z$. A rotation of the plane leaves the width
unchanged. $R_{1s}=Z_{1c}$ in every plane is the polar condition
$R_{1,n}-R_{1,-n}+Z_{1,n}-Z_{1,-n}=0$ of the slice for all $n$, so it holds
exactly at the minimum. The minimiser is the trust-region Newton method of
fortopt with the exact Hessian, the integral is the trapezoidal sum on
$2n_\theta$ points, so that the composition does not alias, and the harmonics of
$\eta_j$ are doubled from 4, each stage from the last, because the full set
started from the sample angle ends in poorer local minima. The width of the map
modes alone is no objective, since it drops when the spectrum moves past the
map's modes. The map boundary is the projection of $Y$ on the map modes, and
the run prints the largest part of $Y$ normal to the surface that the map modes
leave out. Only the angle moves, so the boundary is the surface up to this
truncation. It satisfies the slice conditions up to it, and the retraction of
the trust region closes the remainder.

With `free_solver = 'trust'` and `free_closure = 'pressure'` the closure is the
start of the energy solve at any pressure: the boundary in the slice angle, the
interior solved at it and, with a prescribed current, the iota that matches it.
At zero pressure this start is the vacuum equilibrium up to the discretisation,
and at finite pressure it is the vacuum end of a pressure continuation.

- A torus of circles about a helical axis, sampled in an angle distorted in
  $\theta$ and $\varphi$, comes back as its exact modes in the uniform angle,
  which minimises the width of a circle, to $5\times10^{-11}$ of its radius and
  on the slice, $|c|=4\times10^{-10}$; the modes in the sample angle are off by
  $0.1$ of the radius (`spline_fourier_map_derivatives`).
- The energy trust region from this start converges linearly on the zero-beta
  free boundary: its model Hessian holds the derivative of the pressure-balance
  force in place of the Hessian of the vacuum energy.

- On the flux surface the Jacobian has the singular values $\Phi'|m\iota-n|$. Pressure balance has $(m\iota-n)^2$.
- With pressure or plasma current the exterior field is tangent to every boundary by construction, so $\mathbf B\cdot\mathbf N=0$ closes nothing and pressure balance remains the closure. The deck is refused.
- The coil field is interpolated locally in $R$, $Z$ and $\varphi$ (degree `mgrid_degree`). At fixed $(R,Z)$ the toroidal Fourier series of a modular-coil field does not converge where the circle passes a coil: for the QA coils below, 36 planes and harmonics up to 17 give a field wrong by up to 30 % on the boundary.
- The toroidal flux is integrated on the rays from the centroid of each section with the sign of their Jacobian, so it holds for sections that are not star-shaped as long as the coil field is regular on the rays.
- Along the normals the closure needs a start near the surface: from a bean in place of a circle, 0.1 m away at a minor radius of 0.2 m, it stops in a local minimum with $\mathbf B\cdot\mathbf N/|\mathbf B||\mathbf N|$ of 5 %. Above 1 % the run fails.

Distance of the boundary from the field-line-traced flux surface, in the
poloidal planes, 8 radial elements of degree 3:

| Case | map modes | closure modes | max (mm) | rms (mm) | trust-region steps (rejected) | wall time |
|---|---|---|---|---|---|---|
| QA (Landreman–Paul coils, edge $\iota=0.4157$) | 10, 6 | 24, 16 | 0.23 | 0.04 | 5 (1) | 9 s, 8 threads |
| HSX (edge $\iota=1.0633$) | 12, 10 | 24, 16 | 0.19 | 0.06 | 3 (0) | 22 s, 8 threads |
| HSX | 12, 12 | 20, 16 | 0.10 | 0.03 | 3 (0) | 30 s, 16 threads |

The table was measured with closure modes 24 and 16 and the boundary in the
closure's start angle, before the slice angle, and has not been rerun. The map
modes left out 0.55, 0.26 and 0.11 mm of the flux surface. Free-boundary
VMEC2000 boundaries of the same fields are 0.75 to 2.3 mm (QA) and 5.2 to 5.5 mm
(HSX) from the traced surface.

### Direct map

The direct flux map $u=(x,y)$ ([flux-map.md](flux-map.md), `direction = 'direct'`) lives on a chart $q(\rho,\theta,\varphi)=(R,Z)$, a
spline-Fourier map whose last slot is $\Gamma$. With the boundary free, the
last-slot coefficients $c$ of the chart are unknowns next to those of $u$,
and the exterior (F1)–(F3) acts on them unchanged. Per point the energy
density in chart coordinates is

$$\tilde w(v,q)=\sigma\,d\,\Big(\tfrac12|B|^2-\mu_0p\Big)R,\qquad
d=R_\rho Z_\theta-R_\theta Z_\rho, \tag{F4}$$

$\sigma=\operatorname{sign}d$, with $B$ from the cylindrical gradient of $u$,

$$\begin{aligned}
x_R&=(Z_\theta x_\rho-Z_\rho x_\theta)/d,\qquad x_Z=(R_\rho x_\theta-R_\theta x_\rho)/d,\\
x_\varphi\big|_{R,Z}&=x_\varphi+\big[(Z_\varphi R_\theta-R_\varphi Z_\theta)x_\rho+(R_\varphi Z_\rho-Z_\varphi R_\rho)x_\theta\big]/d,
\end{aligned}\tag{F5}$$

and the same for $y$. $v$ is the 1-jet of $u$ in chart coordinates and
$q=(R,R_\rho,R_\theta,R_\varphi,Z,\dots,Z_\varphi)$ the chart jet. A
step of $c$ moves the whole chart with the radial profile
$W_c(\rho)=\sum_s w_{s,c}B_s(\rho)$, $w_{s,c}$ the interpolant of
$\rho^{\max(m,1)}$ ($\rho^2$ for $m=0$) at the Greville abscissae, $w=1$ on
the last slot and $0$ on the axis slots, so

$$\partial_c q=\big(W_c,W_c',W_c\partial_\theta,W_c\partial_\varphi\big)\,e_c(\theta,\varphi), \tag{F6}$$

$e_c$ the angular basis function of $c$. A step of the last slot alone
shears the last element, and $H_{uu}$ turns indefinite after one step. The leaf `flux_map_energy_chart` gives $\tilde w$ with its gradient
and Hessian in $(v,q)$. Newton solves

$$\begin{pmatrix}H_{uu}&H_{uc}\\H_{cu}&H_{cc}+K\end{pmatrix}
\begin{pmatrix}\delta u\\\delta c\end{pmatrix}=-\begin{pmatrix}g_u\\g_c+F\end{pmatrix}, \tag{F7}$$

$H_{uu}$ the banded Hessian of the fixed-chart direct map, $K$ the exterior
stiffness (F3), through the Schur complement
$S=H_{cc}+K-H_{cu}H_{uu}^{-1}H_{uc}$:
$S\,\delta c=-(g_c+F)+H_{cu}H_{uu}^{-1}g_u$, then
$\delta u=-H_{uu}^{-1}(g_u+H_{uc}\delta c)$. Column $c$ of $H_{uc}$ is the
assembly of $\partial_v\partial_q\tilde w\,\partial_cq$ like a gradient.

## Unstable decks

A deck whose nested state is ideal-unstable has no energy minimum near it:
the minimiser leaves the state along its unstable directions once the
resolution admits them, and $W$ falls with every refinement (heliotron
$\beta=10\,\%$, NCSX beyond $s\approx0.45$). The number of unstable
directions is the inertia of the reduced Hessian
$H_r=A-BC^{-1}B^T$ of $\min_\lambda W$ over the free $R$, $Z$
coefficients, $A$, $B$, $C$ the blocks of the exact Hessian $K$ in $(R,Z)$
and the harmonic $\lambda$. $C$ is positive definite (Cholesky), so by
Haynsworth's inertia additivity

$$\mathrm{In}(K)=\mathrm{In}(C)+\mathrm{In}(H_r),\qquad k=n_-(H_r)=n_-(K). \tag{U1}$$

$K$ is factored as $P^TDKDP=LB_dL^T$ by the sparse Bunch–Kaufman
$LDL^T$ of FortSparse ($1\times1$ and $2\times2$ pivots, natural order,
which keeps the band), $D=\mathrm{diag}(\max_j|K_{ij}|)^{-1/2}$. $DKD$ is
congruent to $K$, so $k$ is the number of negative eigenvalues of $B_d$
(Sylvester), each compared with its rounding threshold. The axis and
boundary conditions are eliminated by the regular basis (7), so $k$ is the
count on the constraint null space. Free-boundary gauge and slice rows are
not covered.

**Minimiser.** By the second-order conditions (Nocedal and Wright,
Theorems 2.3 and 2.4) a stationary state is a minimum when $H_r$ is
positive definite there. The Cholesky factor of the last Newton step at
$\delta=0$ certifies that, and where it failed, $k$ is computed at the
returned state. $k>0$ ends the run with "no minimum, $k$ negative
directions". Three accepted steps inside the roundoff band of $W$ with
$|g|>\mathrm{tol}^{1/2}|g_0|$ end it the same way with $k$ there, instead of
raising $\delta$ without end. $k=0$ is reported as no minimum when the
undamped Newton step folds the map, else as not converged.

**Rippled minimum.** The precise quasi-axisymmetric boundary with
$p=p_0(1-s)$, $\langle\beta\rangle=1\,\%$ and 8 to 16 elements is unstable to
ballooning modes. More harmonics admit them, and the energy minimum moves to a
rippled state. $\epsilon$ is the largest surface mean of
$|(J\times B-\nabla p)_\rho|/|p'|$ on $s=0.1$ to $0.9$, $\gamma$ the free-edge
growth rate of `examples/stability/free_edge.nml`:

| state | $\epsilon$ | $\gamma$ (1/s) |
|---|---|---|
| VMEC++, $m\le8$, $n\le6$ | 0.024 | 1.788e5 |
| MILCA, $m\le8$, $n\le6$ | 0.036 | 1.794e5 |
| MILCA, $m\le12$, $n\le10$ | 1.7 | 1.15e5 |
| GVEC, $m\le10$, $n\le8$, 20000 iterations | 0.004 | 1.791e5 |
| GVEC, $m\le8$, $n\le6$, 60000 iterations | 0.45 | 1.723e5 |

At 0.4 % the refinement converges. More quadrature points do not change the
rippled state.

The cause is an ideal mode with the periodicity of the machine. At
$\langle\beta\rangle=0.9\,\%$ ($\iota=0.413$ to 0.426)
the smooth state with $m\le6$, $n\le5$ has a non-resonant $(5,-2)$ mode with
$\omega^2R_0^2/v_A^2=-8.7\times10^{-4}$ in the family $n=0$. From $m\le6$ to $m\le8$ to $m\le10$
the largest changes of the map are the $(4,2)$, $(6,2)$ and $(3,2)$ harmonics, the
sidebands of this mode, by 0.7 and 2.6 mm.

**Known saddle.** A circular tokamak ($R_0=1$ m, $a=0.3$ m) with
$\iota=-2$ on every surface and $p=10^5(1-s)$ Pa
(`examples/nested-equilibrium/spline-fourier-saddle.nml`): $(m,n)=(1,2)$
displacements have $k\cdot B=0$ everywhere, so field-line bending does not
oppose the pressure drive. The energy is invariant under rotation in
$\varphi$, so the axisymmetric equilibrium is stationary for the 3D map.
With 8 elements, $m\le4$, $n\le2$ the minimiser stops with "no minimum, 2
negative directions", and the smooth solve from $m\le4$, $n=0$ returns $W$ of the map
without toroidal modes to $10^{-16}$ with $k=2$, the count of negative
eigenvalues of the dense $H_r$.

### Smooth state

$K$ is the Hessian of $\min_\lambda W$ and $K_0$ that at the minimum without pressure, positive definite. The modes

$$K\,x_j=\mu_jK_0\,x_j,\qquad x_i^TK_0x_j=\delta_{ij} \tag{U2}$$

have $\mu=1$ where the pressure does not act and $\mu<0$ where it wins. $\mu$ does not depend on the mesh. A truncation
force $h$ displaces a mode by $-h/\mu$, so soft modes, $\mu_j<0.05$, turn a small $h$ into the ripple. They keep the
amplitude they have in the state with fewer harmonics, all other directions solve the force balance:

$$K\,d=-g+K_0X\,s,\qquad X^TK_0\,d=0,\qquad X=(x_1,x_2,\dots). \tag{U3}$$

The Newton steps end when $g-K_0X\,X^Tg$ vanishes. The remaining force $X^Tg$ (`held_force`) is the error of the held
amplitudes. `smooth_start = m, n` starts from the minimum with these harmonics and adds two of each per level. The minimum
has to exist and be smooth. Each level takes 2 to 6 Newton steps.

$\epsilon$ is the largest surface mean of $|(J\times B-\nabla p)_\rho|/|p'|$ on $s=0.1$ to 0.9 (`force_error`), $\gamma$ the
free-edge growth rate of `examples/stability/free_edge.nml` for the precise quasi-axisymmetric case above:

| harmonics $m$, $n$ up to | 6, 5 | 8, 6 | 10, 8 | 12, 10 |
|---|---|---|---|---|
| minimum, $\epsilon$ | 0.009 | 0.036 | | 1.7 |
| minimum, $\gamma$ (1/s) | 1.789e5 | 1.794e5 | | 1.15e5 |
| smooth state, $\epsilon$ | | 0.0021 | 0.0011 | 0.0011 |
| smooth state, $\gamma$ (1/s) | | 1.789e5 | 1.789e5 | 1.789e5 |

VMEC++ gives 1.788e5. In the quasi-helical case at 5 % beta $\epsilon$ stays at 0.02 to 0.05 and grows with the number of
elements, because the held modes have thin layers, while $X^Tg$ is constant.
The [growth rate](stability-benchmarks.md#quasi-helical-interchange-4-4) changes by 0.3 % between the starting levels.

## Reference solutions

- GVEC traces of a tokamak, a rotating ellipse and QA, step by step.
- Gradient and Hessian (band, border, corner, boundary slot free) against
  Richardson differences, axis regularity, exact $\lambda$ elimination.
- Moved origins of $\theta$ and $\varphi$ turn a stellarator-symmetric boundary into one
  with all four kinds of coefficients and leave the equilibrium unchanged: points and field
  agree to 5e-13, the energy to roundoff. A torus with `LASYM` agrees with VMEC2000 to the five printed digits of the energy.
- A tokamak against PARVMEC and the exact volume $2\pi^2R_0ab$.
- Public GVEC and simsopt decks against GVEC in $W$ and axis.
- Free-boundary exterior field (F1): dipoles inside the plasma give zero
  exterior field, and the filament gives circulation one.
- The W7-X standard configuration from the deck's axis against VMEC++ in mean
  axis radius, $W_B$ and volume.

## Sources

- S. P. Hirshman and J. C. Whitson, Phys. Fluids 26, 3553 (1983),
  [doi:10.1063/1.864116](https://doi.org/10.1063/1.864116): the inverse map
  with Fourier moments in the angles.
- GVEC, github.com/itpplasma/gvec at 5fff2dbda36d0048e587c85ea678a6488b68373d,
  MIT licence: `docs/user/theory.md` (representation, axis conditions,
  quadrature) and the trace fixtures of the matching cases.
- J. Nocedal and S. J. Wright, Numerical Optimization, 2nd ed., Springer
  (2006), ch. 19: the log-barrier path (20) with a decreasing barrier weight.
- simsopt, github.com/itpplasma/simsopt at 631cbe7361927a4800691645b5cc86a9abeab95c, MIT
  licence: `tests/test_files/input.W7-X_standard_configuration` and
  `input.W7-X_without_coil_ripple_beta0p05_d23p4_tm` with its reference wout,
  and `input.n3are_R7.75B5.7_lowres` (ARIES-CS-like, the harmonic start).
