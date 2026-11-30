# Spline-Fourier map equilibrium

The discretisation follows GVEC's representation of a fixed-boundary
equilibrium: $R$, $Z$ and the field-line angle $\lambda$ are B-splines in
$\rho=\sqrt{s}$ times Fourier series in the angles, regular at the magnetic
axis ([GVEC](https://github.com/itpplasma/gvec), MIT licence, its
`docs/user/theory.md`). The solver is MILCA's own: an exact Hessian, Newton
with band Cholesky, and $\lambda$ minimised exactly after every step.
Module `milca_spline_fourier_map`, mode `discretisation = 'spline_fourier'` of
[nested_equilibrium](nested-equilibrium-input.md).

## Question

Find the fixed-boundary ideal equilibrium with prescribed $\iota(s)$ and
$p(s)$ as the minimiser of the frozen-flux energy of the map lane
([ideal-map-3d](ideal-map-3d.md)), on a tensor-product basis whose Hessian is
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

**Initial map.** $m=0$: $(1-\rho^2)X_\mathrm{axis}+\rho^2X_b$, $m>0$: $\rho^mX_b$, interpolated at the Greville abscissae and projected by (6), $\lambda=0$. The start axis is the area centroid of the boundary section in $4n_\mathrm{max}+1$ planes.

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

leaves (1) unchanged. The truncation of (3) breaks it only at the truncation
level, so the spline-$\lambda$ energy has a flat valley. At the tokamak case
the Hessian has eigenvalues $-4\times10^{-6}$ to $4\times10^{-5}$ with
eigenvectors 98 % in $\lambda$, against $3\times10^3$ at the top. The
harmonic $\lambda$ removes the $\eta$ freedom:

$$\lambda=\sum_k \rho^{m_k}l_k\sin(m_k\theta-n_kN\varphi), \tag{17}$$

regular by (4). $l$ couples to every slot, so the Hessian is a band block $A$
(R, Z) with a border $B$ and corner $C$:

$$S=C-B^TA^{-1}B,\qquad S\,\delta l=-B^TA^{-1}(-g_X),\qquad \delta X=-A^{-1}(g_X+B\,\delta l), \tag{18}$$

$n_\mathrm{mode}$ extra band solves per factorisation.

**Curved valley.** The relabelling (16) composes the map with $\psi$, so it is nonlinear in the coefficients and its valley is curved there. An exact trust-region step (Moré–Sorensen on the band Hessian) on the tokamak deck ran with shifts $\mu=10^{-6}$ to $10^{-5}$ and ended almost every step on the boundary. Doubling the scaled radius beyond about $10^{-2}$ gave ratios of actual to predicted decrease between $-10$ and $-0.4$. Negative curvature does not limit the step: the quadratic model holds only in a small region along the valley. In GVEC's space Newton therefore needs 31 to 202 steps on the public decks at L1, and 98 to 180 at L2.

**Floor of the harmonic $\lambda$.** Its space lacks the radial freedom of $\lambda$, so its minimum lies above the spline-$\lambda$ one, at 9 to 27 Newton steps:

| deck | $W_\mathrm{harm}/W_\mathrm{spline}-1$, L1 | L2 |
|---|---|---|
| qa_lowres | $1.2\times10^{-11}$ | $-7\times10^{-12}$ (valley) |
| qh_reactor_lowres | $1.0\times10^{-8}$ | $7.3\times10^{-10}$ |
| li383_lowres | $3.9\times10^{-6}$ | $7.9\times10^{-7}$ |
| w7x | $1.6\times10^{-6}$ | $6.5\times10^{-6}$ |

The floor falls by 5 to 14 times from L1 to L2 on li383 and QH. On W7-X, $W$ in GVEC's space itself moves by $6.5\times10^{-6}$ from L1 to L2, so L2 does not yet resolve it, and GVEC's L2 run folds.

**Newton.** $(H+\delta\,\mathrm{diag}H_{XX})d=-g$, $\delta$ raised on a failed
Cholesky or a rejected ratio test with the predicted decrease
$-\tfrac12g^Td+\tfrac12\delta\,d^T\mathrm{diag}(H)d$ (`inertia_newton_t`).
Stop at $|g|\le\mathrm{tol}\,|g_0|$, or after three steps inside the
roundoff band of $W$ with $|g|\le\mathrm{tol}^{1/2}|g_0|$ (the valley).

**Folds.** $J=R\,(R_\rho Z_\theta-R_\theta Z_\rho)$ is a polynomial of degree $3p-1$ in $\rho$ on each element (and $J/\rho$ on the first), so its values at $3p$ Chebyshev nodes give its Bernstein coefficients $\beta_j$ and

$$\min_{\rho\in[\rho_{e-1},\rho_e]}J\ \ge\ \min_j\beta_j . \tag{19}$$

`sf_map_fold_check` evaluates (19) on an angular grid twice as fine as the quadrature, halving an inconclusive segment by de Casteljau up to six times. A Newton trial that fails it is rejected and damped, a folded start fails, and a folded converged map ends the app with exit 1. A map positive at every Gauss point but folded between two of them is flagged (`spline_fourier_map_derivatives`). The check costs 0.3 s of a 17-step QA solve.

## Matching GVEC

Same elements, degree, modes, quadrature and profiles; fixtures in
`test/data/gvec-match/<case>` (GVEC traces of the cases below, run by
itpplasma/gvec `match/milca-trace-20261129`). Conventions: GVEC's
$\zeta=-\varphi$, so a GVEC mode $(m,n_G)$ is $(m,-n_G/N)$ here, an $m=0$ sine
coefficient changes sign, and $\iota=-\iota_\mathrm{GVEC}$. GVEC's $W$ is
$\mu_0$ times the energy, equal to $W$ here.

| step | tokamak | rotating ellipse | QA | tolerance |
|---|---|---|---|---|
| Gauss points, weights | 3e-17 | 1e-16 | 1e-16 | 1e-15 |
| B-spline values, slopes/$N_e$ | 2e-16 | 6e-16 | 6e-16 | 1e-13 |
| $\Phi'$, $\chi'$, $\mu_0p$ | 2e-15 | 2e-15 | 2e-15 | 1e-14 |
| axis rows $E$ | 2e-16 | 2e-16 | 2e-16 | 1e-13 |
| initial $R$, $Z$ coefficients / $R_0$ | 7e-16 | 5e-16 | 7e-16 | 1e-13 |
| $R,Z$, derivatives, $J$, $g_{\theta\theta}$, $g_{\theta\zeta}$, $g_{\zeta\zeta}$, $\lvert B\rvert^2$ (scaled) | 3e-14 | 4e-15 | 2e-14 | 1e-12 |
| $W$, $W_\mathrm{mag}$, $W_\mathrm{pres}$ initial / $W$ | 7e-18 | 2e-16 | 2e-16 | 1e-12 |
| $\partial W/\partial c$, free coefficients / max | 1e-12 | 2e-12 | 4e-13 | 1e-10 |
| converged $W$, relative | 4e-12 | 6e-11 | 9e-13 | 1e-10 |
| converged axis / $a$ | 4e-7 | 1e-5 | 4e-6 | 1e-4 |
| converged $\rho=1/2$ surface distance / $a$ | 2e-5 | 5e-5 | 3e-5 | 1e-4 |

The first eight rows are roundoff: the same sums of the same terms. GVEC
stops when its $\lambda$ step falls below $10^{-9}$, and its $W$ then moves
by $1.5\times10^{-10}$ (its README): both solvers stop on the valley (16), so the
converged state agrees to $10^{-10}$ in $W$ and the geometry to the
truncation error. No GVEC defect was found.

Newton against GVEC at the same resolution, one thread, workstation
(GVEC: serial, `MinimizerType=10`, `minimize_tol=1e-9`):

| case | GVEC iterations, s | spline $\lambda$: Newton, s | harmonic $\lambda$: Newton, s | $W_\mathrm{harm}/W_\mathrm{spline}-1$ |
|---|---|---|---|---|
| tokamak ($N_e$ 8, $m$ 4) | 31243, 4.6 | 36, 0.13 | 8, 0.03 | 3e-10 |
| rotating ellipse ($N_e$ 6, $m$ 3, $n$ 2) | 36082, 21.2 | 48, 1.1 | 10, 0.18 | 1.4e-8 |
| QA ($N_e$ 6, $m$ 4, $n$ 3) | 20767, 21.4 | 57, 4.4 | 12, 0.58 | 1.6e-6 |

On the rotating ellipse at $N_e=12$, $m=6$, $n=4$ (8 threads) the spline
$\lambda$ takes 123 Newton steps in 76 s, the harmonic one 16 in 5.5 s, and
their difference falls to $2\times10^{-10}$ in $W$ and 0.14 mm on the axis
(from $1.4\times10^{-8}$ and 0.97 mm). `lambda_form = 'harmonic'` is the
default, `'spline'` is GVEC's space.

Public decks at GVEC's resolution, GVEC's $\lambda$ space, workstation, 8 threads
(`test/data/gvec-match/public`; the simsopt decks carry a degree-8 iota fitted to PARVMEC, GVEC
on aCluster, 8 threads):

| deck | elements, degree, $m$, $n$ | $W/W_\mathrm{GVEC}-1$ | axis max $\lvert\Delta\rvert$ | Newton steps, s | GVEC iterations, s |
|---|---|---|---|---|---|
| `analytic_gs_elliptok` | 11, 5, 5, 0 | 6e-12 | (GVEC export empty) | 118, 0.5 | 23139, 9.5 |
| `tokamak_gvecrun` | 5, 5, 3, 0 | 1.1e-11 | 2.2 µm | 31, 0.06 | 90472, 20.9 |
| `qa_lowres` | 8, 3, 6, 6 | 2.6e-11 | 3.8 µm | 51, 7.0 | 24759, 35.1 |
| `li383_lowres` | 8, 3, 6, 6 | 2.0e-11 | 2.1 µm | 67, 9.3 | 43112, 60.3 |
| `w7x` (GVEC's example) | 8, 3, 6, 6 | 1.8e-11 | 21 µm | 202, 26.5 | 110071, 140.5 |
| `qh_reactor_lowres` | 8, 3, 6, 6 | −2.0e-11 | 26 µm | 109, 25.6 | 95262, 140.4 |
| `label_qa` | 8, 3, 6, 6 | −2.8e-11 | 2.3 µm | 98, 28.0 | 24717, 35.2 |

`analytic_gs_elliptok` uses GVEC's grid type 4 and $\lambda$ degree 4, MILCA a uniform grid
and degree 5. With the harmonic $\lambda$ the same decks take 9 to 19 Newton steps and
0.02 to 1.6 s, with $W$ above GVEC's by up to $4\times10^{-6}$ (li383, W7-X).

## W7-X decks

Ladder L1 to L4 and REF as in [benchmarks/spline-fourier](../benchmarks/spline-fourier/README.md),
aCluster, 8 cores. Distance: maximum over 64 planes of one period of the
$s=0.5$ surface from the reference run.

| deck | reference | GVEC mode L3 | CEMV L4 | triangle `tri-fine` | VMEC++ |
|---|---|---|---|---|---|
| W7-X standard configuration, $\beta=0$ (simsopt test file) | GVEC mode REF | L4: 0.09 mm | REF: 0.14 mm | 0.16 mm | ns 201: 3.6 mm |
| W7-X $\beta=4.5\,\%$ without coil ripple (simsopt test file, $\gamma=0$) | GVEC mode L4 | 0.29 mm | 0.43 mm | 1.8 mm | ns 101: 3.1 mm |
| GVEC's W7-X example with the sign of $\iota$ reversed | GVEC mode L4 | 0.40 mm | 0.90 mm | 0.82 mm | ns 201: 0.73 mm |

Both simsopt decks are current-free in VMEC; here $\iota$ is a degree-7
fit to the VMEC profile and the boundary is cut to $m\le6$, $\lvert n\rvert\le6$.
On the standard configuration the start map folds about the section
centroid; the deck's axis (`deck_raxis_cc`, `deck_zaxis_cs`, written by
`milca_import`) is then the start axis.

GVEC's W7-X example (`w7x`, as given) prescribes $\iota=-0.863\ldots-1.004$.
The vacuum transform of its boundary is $+0.875\ldots+1.049$ (VMEC++ at zero
current and pressure), so the prescribed $\iota$ needs a toroidal current of
1.88 MA (VMEC++, ns 201), and the state is Mercier-unstable at every surface
($D_\mathrm{Merc}=-0.34\ldots-0.09$, $D_\mathrm{Well}<0$). No code converges
on it: the surfaces of the GVEC mode move away from VMEC++ by 4, 59, 106 and
108 mm at L2, L3, L4 and REF, CEMV by 15 and 62 mm at L4 and REF, `tri-fine`
by 201 mm, and $W$ falls with every level. With $\iota$ reversed every code
converges and they agree to 1 mm. This deck is not used as an accuracy gate.

## Free boundary

`free_boundary` with `discretisation = 'spline_fourier'`
([input](nested-equilibrium-input.md#free-boundary)): the coefficients of the
last slot ($\rho=1$) become unknowns, module
`milca_spline_fourier_free_boundary`. Outside the plasma boundary $\Gamma$

$$B=B_e+\nabla u,\qquad B_e=B_\mathrm{coil}+\Gamma_I\,b_I,\qquad \partial_nu=-B_e\cdot n\ \text{on}\ \Gamma,\qquad u\to0, \tag{F1}$$

$B_\mathrm{coil}=\sum_k\mathrm{EXTCUR}_k\,b_k$ the mgrid groups, $b_I$ the
field of a closed filament along the start axis with circulation one around
$\Gamma$, and $\Gamma_I=\oint B\cdot\partial_\theta X\,d\theta$ the
circulation of the plasma field at $\rho=1$ (mean over the planes). $b_I$ is
curl free outside the plasma, so $B$ is the unique decaying exterior field
with $B\cdot n=0$ and circulation $\Gamma_I$; the filament's position does
not enter. The force on a boundary coefficient $c$ is the shape derivative of
minus the exterior magnetic energy at fixed coil currents,

$$F_c=\int_\Gamma\frac{|B_t|^2}{2}\,\frac{\partial X}{\partial c}\cdot n\,dA,\qquad
\frac{\partial W}{\partial c}+F_c=\int_\Gamma\frac{|B_t|^2-|B_\mathrm{in}|^2-2\mu_0p}{2}\,\frac{\partial X}{\partial c}\cdot n\,dA, \tag{F2}$$

so a zero gradient is pressure balance. $u$ is a sum of point sources on
$\Gamma$ with its $m>0$ coefficients scaled by $\alpha=0.6$ (method of
fundamental solutions), $n_\theta$ lines in $\theta$, each with a strength
that is a trigonometric polynomial of degree $n_h$ in $N_\mathrm{fp}\varphi$,
repeated over the field periods; the strengths fit $\partial_nu=-B_e\cdot n$
in least squares on $2n_\theta\times\max(8,2(2n_h+1))$ points of a period.
$B_t$ is evaluated on the angular quadrature grid of the map.

Newton (`sf_map_solve` with a boundary force):

- Jacobian: the exact Hessian of $W$ plus $\partial F/\partial c$ by central
  differences (each column refits $u$), symmetric to $2\times10^{-5}$.
- $\Gamma_I$ is held during a solve, so that $F$ is a gradient, and then
  corrected by secant steps on $f(\Gamma_I)=\Gamma_\mathrm{plasma}-\Gamma_I$
  until $|f|\le\mathrm{tol}\,|\Gamma_I|$.
- Gauge: a relabelling $\theta\to\theta+\eta$ of the boundary keeps its
  shape and is a near-null direction. The boundary step is restricted to
  $\int(\delta R\,R_\theta+\delta Z\,Z_\theta)\sin(m\theta-nN_\mathrm{fp}\varphi)=0$
  for every sine mode, and the convergence norm uses the gradient in that
  complement. Without the restriction Newton stalls at $|g|/|g_0|=4\times10^{-2}$.
- A step is accepted when it lowers that norm.

Evidence ([benchmarks/free-boundary-sf](../benchmarks/free-boundary-sf/README.md),
aCluster, 8 cores), VMEC++'s Solov'ev free-boundary deck with its mgrid:

| run | boundary from L4 / mm | volume / m$^3$ | $R_\mathrm{axis}$ / m | wall / s |
|---|---:|---:|---:|---:|
| GVEC mode L1, L2, L3 (8, 12, 16 elements) | 2.73, 0.20, 0.089 | 128.661, 128.814, 128.820 | 4.0935, 4.0960, 4.0961 | 10, 30, 60 |
| GVEC mode L4 (24 elements, degree 5, $m\le12$) | 0 | 128.826 | 4.0962 | 110 |
| triangle mode, 24, 32, 48 nodes | | 128.49, 128.59, 128.74 | 4.0910, 4.0924, 4.0948 | 15, 20, 46 |
| VMEC++ ns 201, 401 ($m\le15$) | 0.71, 0.73 | 128.802, 128.802 | 4.0957, 4.0958 | 10, 11 |

On the CTH-like deck (VMEC++ test data, its current replaced by the iota of
its reference wout, $N_\mathrm{fp}=5$) L1 (8 elements, $m,|n|\le6$)
converges to $|g|/|g_0|=10^{-11}$ in 7 current rounds; the enclosed current
is 42.7 kA against 43.4 kA of VMEC++ (ns 301, $m\le15$, $|n|\le10$). Its
boundary lies 5.4 mm from VMEC++ ns 301 ($a\approx0.2$ m), while VMEC++
itself moves by 4.5 and 2.0 mm from ns 101 and 201 to 301. There the source
fit leaves 9 % of the Neumann data ($n_\theta=16$, $n_h=14$), and the
differenced stiffness takes most of the 11 min on 8 threads.

Newton converges quadratically to $|g|/|g_0|=10^{-10}$ in 6 to 14 steps per
current round. The source surface ($\alpha=0.45$ instead of 0.6) moves the
L3 boundary by 0.05 mm, the field interpolation (bilinear instead of
degree 5) by 0.41 mm. VMEC++ is converged in ns and stays 0.7 mm from the
GVEC mode; the cause is open.


## Tests

- `spline_fourier_gvec_{tokamak,rotating_ellipse,qa}`: the table above.
- `spline_fourier_map_derivatives`: gradient and Hessian (band, border,
  corner) against Richardson differences to 1e-9 and 1e-8, axis regularity,
  exact $\lambda$ elimination, Newton convergence, both $\lambda$ forms.
- `equilibrium_nested_spline-fourier-tokamak`: the app against PARVMEC
  (ns 201) and the exact volume $2\pi^2R_0ab$.
- `spline_fourier_leaves_regeneration`: the leaves from FortSym.
- `equilibrium_nested_sf-gvec-<deck>`: the public decks above, $W$ to $10^{-10}$ and the axis to 50 µm.
- `spline_fourier_map_derivatives` also checks gradient and Hessian with
  the boundary slot free.
- `spline_fourier_free_boundary_exterior`: the exterior field (F1) of
  dipoles inside the plasma vanishes (below $2\times10^{-3}$ of $B_e$ at 64
  source lines), and the filament gives circulation one.
- `equilibrium_nested_spline-fourier-w7x-standard`: the W7-X standard
  configuration from the deck's axis against VMEC++ (ns 201): mean axis
  radius, $W_B$ and volume.

## Open

- Periodic B-splines in $\theta$, $\varphi$ instead of Fourier.
- Resolution ladders and error control as in the triangle mode.
- Prescribed current, the deck chart.
- Free boundary in the CEMV direction.
- The QA benchmark against the triangle mode and VMEC++ ([benchmarks](benchmarks.md)).

## Sources

- GVEC, github.com/itpplasma/gvec at 5fff2dbda36d0048e587c85ea678a6488b68373d,
  MIT licence: `docs/user/theory.md` (representation, axis conditions,
  quadrature) and the trace fixtures of the matching cases.
- simsopt, github.com/itpplasma/simsopt at 631cbe7361927a4800691645b5cc86a9abeab95c, MIT
  licence: `tests/test_files/input.W7-X_standard_configuration` and
  `input.W7-X_without_coil_ripple_beta0p05_d23p4_tm` with its reference wout.
