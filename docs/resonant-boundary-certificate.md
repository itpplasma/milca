# Boundary error of a vacuum free-boundary solve near a rational rotational transform

Status: theory note (2026-12-07). The radius (12) is proved for the toy model
(9) on a finite mode set. For a real coil field the note gives an estimate, not
a bound. Code: `src/core/newton_certificate.f90`,
`test/test_resonant_surface_certificate.f90`, `gen/check_resonant_boundary.f90`,
`proof/Milca/NewtonCertificate.lean`, `benchmarks/resonant-boundary/`.

## Question

A current-free, pressure-free free-boundary equilibrium with prescribed
toroidal flux is the flux surface of the coil field that encloses this flux.
Solvers stop on a small residual.

- By how much can the boundary be wrong when the residual is small and a
  boundary mode $(m,n)$ is nearly resonant, $m\iota-n\approx 0$, with $\iota$
  the edge rotational transform?
- Which computable quantity bounds the boundary error, and when can no bound
  exist?

## Model

- $\mathbf B$: coil field, $\nabla\cdot\mathbf B=0$.
- Candidate boundary $\mathbf x(\theta,\varphi)$ with tangents
  $\mathbf x_\theta,\mathbf x_\varphi$, $\mathbf N=\mathbf x_\theta\times\mathbf x_\varphi$,
  unit normal $\mathbf n=\mathbf N/|\mathbf N|$ and
  $\mathbf B=B^\theta\mathbf x_\theta+B^\varphi\mathbf x_\varphi+(\mathbf B\cdot\mathbf n)\mathbf n$.
- Residual and constraint, with $\Phi$ the enclosed toroidal flux:

$$
b(\mathbf x)=\mathbf B\cdot\mathbf N=0,\qquad \Phi(\mathbf x)=\Phi_0. \tag{1}
$$

- $w(\theta,\varphi)$: displacement of the boundary along $\mathbf n$, in metres.
- Bold $\mathbf x$ is a position. From (10) on, $x$, $y$, $x_0$ are surfaces of the toy model.

## Derivation

**Linearisation.** For a surface moving with velocity $\mathbf v$ in a static
divergence-free field, $\frac{d}{dt}\int\mathbf B\cdot d\mathbf S=-\oint(\mathbf v\times\mathbf B)\cdot d\mathbf l$.
Applied to a coordinate patch with $\mathbf v=w\mathbf n$:

$$
\delta b=-\partial_\theta\big(|\mathbf N|B^\theta w\big)-\partial_\varphi\big(|\mathbf N|B^\varphi w\big)+O(b\,w), \tag{2}
$$

$$
\delta\Phi=\oint|\mathbf N|B^\varphi w\,d\theta . \tag{3}
$$

The first Newton correction of (1) is the solution $w$ of

$$
\partial_\theta\big(|\mathbf N|B^\theta w\big)+\partial_\varphi\big(|\mathbf N|B^\varphi w\big)=b,\qquad
\langle|\mathbf N|B^\varphi w\rangle=0 . \tag{4}
$$

**Spectrum.** On a flux surface with label $s$, straight-field-line angles
$(\vartheta,\varphi)$ and $\Phi'=d\Phi/(2\pi\,ds)$, one has
$|\mathbf N|B^\vartheta=\iota\Phi'|\nabla s|$ and $|\mathbf N|B^\varphi=\Phi'|\nabla s|$.
With $u=w|\nabla s|$ (displacement in $s$), (2) becomes

$$
\delta b=-\Phi'(\iota\,\partial_\vartheta+\partial_\varphi)u,\qquad
\delta b_{mn}=-i\,\Phi'(m\iota-n)\,u_{mn} \tag{5}
$$

for $u=\sum u_{mn}e^{i(m\vartheta-n\varphi)}$. The Jacobian of (1) at a
solution has the singular values $\Phi'|m\iota-n|$, whatever the field off the
surface. A residual $b_{mn}$ therefore hides the displacement

$$
|u_{mn}|=\frac{|b_{mn}|}{\Phi'\,|m\iota-n|}. \tag{6}
$$

**Force form.** A solver that balances the pressure $B^2/2\mu_0$ across the
boundary sees the factor of (5) twice. The displacement creates the normal
field (5). Vacuum potentials on both sides cancel it, and the pressure jump
is $\mathbf B\cdot\nabla$ of these potentials. In a slab $0<x<a$ with a uniform
field $\mathbf B$ on both sides, a surface $x=a+\xi$, $\xi=\xi_0\cos ky$,
$\mathbf k=k\,\hat{\mathbf y}$, and $[\,\cdot\,]$ the outer minus the inner value,

$$
\Big[\frac{\mathbf B\cdot\delta\mathbf B}{\mu_0}\Big]=\frac{(\mathbf k\cdot\mathbf B)^2}{\mu_0k}\,(1+\coth ka)\,\xi . \tag{7}
$$

With $\mathbf k\cdot\mathbf B\propto m\iota-n$ the stiffness of the boundary
mode scales like $(m\iota-n)^2$, and a force residual $g_{mn}$ hides a
displacement $\propto|g_{mn}|/(m\iota-n)^2$. Toroidal geometry is open.

With $k_\parallel=\mathbf k\cdot\mathbf B/B$, a relative defect $\epsilon_B$ of the
field strength in the pressure balance, $[\mathbf B\cdot\delta\mathbf B]=\epsilon_BB^2$,
and a relative normal field $\epsilon_n=b/(|\mathbf N|B)$ in (6) displace the mode by

$$
\xi_{\rm force}=\frac{k}{k_\parallel^2\,(1+\coth ka)}\,\epsilon_B,\qquad
\xi_{\rm flux}=\frac{\epsilon_n}{k_\parallel}. \tag{7a}
$$

For $ka\gg1$ the force form amplifies $k/(2k_\parallel)$ times more. The
estimates below use $k=m/a$ and $k_\parallel=(m\iota-n)/R$ with minor and major
radius $a$, $R$.

**Exact reduction.** In canonical coordinates $(\psi,\theta,\zeta)$ of a field
with $B^\zeta\neq0$ the field lines obey $d\theta/d\zeta=\partial_\psi\chi$,
$d\psi/d\zeta=-\partial_\theta\chi$ with a Hamiltonian $\chi(\psi,\theta,\zeta)$.
A surface $\psi=f(\theta,\zeta)$ is a flux surface iff

$$
F(f)=\partial_\zeta f+\partial_\theta\big[\chi(f,\theta,\zeta)\big]=0,\qquad\langle f\rangle=\psi_0 . \tag{8}
$$

The toy model is

$$
\chi=\iota_0\psi+\tfrac12\iota'\psi^2+\sum_j\varepsilon_j\cos(m_j\theta-n_j\zeta),\qquad\psi_0=0, \tag{9}
$$

with Jacobian $J(f)v=\partial_\zeta v+\partial_\theta[(\iota_0+\iota'f)v]$,
on Fourier coefficients without the mode $(0,0)$, which $\langle f\rangle=0$
removes. $J(0)$ is diagonal with entries $i(m\iota_0-n)$, and for two surfaces
$x$, $y$

$$
J(x)-J(y)=\iota'\,\partial_\theta\big[(x-y)\,\cdot\,\big]. \tag{10}
$$

**Certificate.** Let $\|v\|=\sum_{mn}|v_{mn}|$, which is submultiplicative,
with its induced operator norm, $x_0$ a candidate on a finite mode set,
$A=J(x_0)^{-1}$ and

$$
\eta=\|A\,F(x_0)\|,\qquad \omega=|\iota'|\,\|A\,\partial_\theta\|\ \ \big(=|\iota'|\max_{mn}\tfrac{|m|}{|m\iota_0-n|}\text{ at }x_0=0\big),\qquad h=\omega\eta . \tag{11}
$$

By (10), $\|A(J(x)-J(y))\|\le\omega\|x-y\|$. For $T(x)=x-AF(x)$ and $x$, $y$
within $r$ of $x_0$,

$$
T(x)-T(y)=A\int_0^1\big[J(x_0)-J(y+t(x-y))\big](x-y)\,dt,\qquad\|T(x)-T(y)\|\le\omega r\,\|x-y\|,
$$

and $\|T(x_0)-x_0\|=\eta$. For $h\le\frac14$ the radius $r_-$ below satisfies
$\eta=(1-\omega r_-)r_-$, so $T$ maps the ball of radius $r_-$ into itself and
contracts. The Banach fixed-point theorem gives exactly one zero $x^*$ of $F$
in that ball, on that mode set:

$$
\|x^*-x_0\|\le r_-=\frac{2\eta}{1+\sqrt{1-4h}}\le2\eta,\qquad\text{no other zero within }\frac{1+\sqrt{1-4h}}{2\omega}. \tag{12}
$$

Kantorovich's theorem sharpens this to $h\le\frac12$ and
$2\eta/(1+\sqrt{1-2h})$. It is stated in
[free-boundary-iterations.md](../theory/derivations/free-boundary-iterations.md), section 3, and not re-proved here.

**One harmonic.** For $\chi=\iota_0\psi+\frac12\iota'\psi^2+\varepsilon\cos u$,
$u=m\theta-n\zeta$, $\delta=m\iota_0-n$, the surfaces are

$$
f(u)=\frac{-\delta+\sqrt{C-2m^2\iota'\varepsilon\cos u}}{m\iota'}, \tag{13}
$$

and one with $\langle f\rangle=0$ exists iff

$$
h=\frac{m^2|\iota'|\varepsilon}{\delta^2}\le\frac{\pi^2}{16}\approx0.617 . \tag{14}
$$

On the harmonics of $(m,n)$, $\eta=\varepsilon m/|\delta|$ and $\omega=m|\iota'|/|\delta|$, so the $h$
of (11) is the $h$ of (14). With the island half-width $2\sqrt{\varepsilon/|\iota'|}$
and the distance $|\delta|/(m|\iota'|)$ of the resonant surface,
$h=(\text{half-width}/2\,\text{distance})^2$.

**No bound.** For $\delta\to0$ at fixed $\varepsilon$, $h\to\infty$ and by (14)
there is no surface to converge to. On the full mode set
$\max_{|m|\le M}|m|/|m\iota_0-n|\to\infty$ with $M$ for every irrational
$\iota_0$, because $|m\iota_0-n|<1/m$ has infinitely many solutions. Statement (12) is
therefore a statement about the mode set on which $\eta$ and $\omega$ are
evaluated. A continuum statement needs the residual spectrum to decay faster
than $\omega$ grows, the small-divisor condition of Kolmogorov–Arnold–Moser
theory.

**Floor.** A defect $\tau_{mn}$ of the residual evaluation (truncation, field
interpolation, round-off) moves the solution by (6) with $b=\tau$. A stopping
tolerance on the residual does not remove it.

## Proof status

FortSym is our symbolic algebra library, Lean the proof assistant.

| Statement | Evidence |
|---|---|
| (2) | derivation above. Finite difference on the boundaries of the last result: $\delta b$ differs from (2) by $2\times10^{-5}$ of its maximum |
| mode factor in (5), (7), (13), (14) | FortSym zero tests and one exact integral, `gen/check_resonant_boundary.f90` |
| $\Vert v\Vert\le\Vert Jv\Vert/\sigma$ for a lower bound $\sigma$ of $J$, as in (6) | Lean, `error_le_residual_div` |
| (12) from the contraction | Lean, `newton_certificate` |
| contraction factor $\omega r$ | derivation above |
| $\eta$, $\omega$ in floating point | not enclosed by interval arithmetic |

## Results

Residuals, displacements and radii of the toy model are norms $\|\cdot\|$ of
(11) in units of $\psi$.

One harmonic, $m=5$, $\iota'=1$, $\varepsilon=10^{-4}$, 64 harmonics
(`test_resonant_surface_certificate`), against (13):

Figure `resonant-single-harmonic.png` ([recipe](../benchmarks/resonant-boundary/README.md)): residual, exact displacement and radii against h for one harmonic.

- The residual of the unperturbed surface is $5\times10^{-4}$ for every $\delta$. The displacement grows from $6.3\times10^{-4}$ at $h=0.004$ to $1.06\times10^{-2}$ at $h=0.58$.
- The radius (12) bounds the displacement in all six cases with $h\le\frac14$ and exceeds it by 0.3 % at $h=0.004$ and by 85 % at $h=\frac14$. Kantorovich's radius bounds it in all nine cases with $h\le\frac12$.
- Newton from the unperturbed surface reaches (13) to $10^{-9}$ in all ten cases with $h\le0.58$. At $h=0.7$ and $h=1$, where no surface exists, it does not converge within 40 iterations.
- The certified distance $1/(4\omega)=|\delta|/(4m|\iota'|)$ of a start from the solution shrinks linearly with $\delta$, and the certified residual $\delta^2/(4m|\iota'|)$ quadratically. As an existence limit, $h\le\frac14$ is within a factor 2.5 of (14).

Several harmonics, $\varepsilon_{mn}=2\times10^{-4}e^{-0.45(m+|n|)}$ for
$m\le6$, $|n|\le3$, $\iota'=0.3$. The candidate is solved with $m\le4$, $|n|\le2$
to a residual below $5\times10^{-13}$ and certified on $m\le15$, $|n|\le6$
(`benchmarks/resonant-boundary/field_line_toy.py`). The reference is the
solution on the fine set, accepted where a traced field line stays within
$10^{-4}$ of it:

Figure `resonant-several-harmonics.png` ([recipe](../benchmarks/resonant-boundary/README.md)): residual, displacement, Newton correction and radius against the distance from the 5/2 resonance.

- The residual on the fine set is $9.7\times10^{-4}$ for all twelve values of $\delta=5\iota_0-2$ from 0.3 to 0.004. The displacement grows from $6.6\times10^{-4}$ at $\delta=0.3$ to $4.7\times10^{-3}$ at $\delta=0.012$.
- $\eta$ agrees with the displacement within 0.1 % at $\delta=0.3$ and 14 % at $\delta=0.012$. The radius (12) bounds it in the six certified cases, $\delta=0.3$, 0.2, 0.12, 0.05, 0.03, 0.02.
- At $\delta=0.079$ the mode $(12,5)$ with $|12\iota_0-5|=0.010$ raises $h$ to 0.37 and no radius is issued, although a traced field line stays within $7\times10^{-9}$ of the reference.
- For $\delta\le0.008$, $h$ is between 1.1 and 4.3. Newton on the fine set fails, or returns a state from which a field line departs by $2\times10^{-2}$. The coarse solve converges in every case.

Coils of the quasi-axisymmetric (QA) stellarator of Landreman and Paul (two field periods, edge $\iota=0.4157$, traced
surface as reference) and three free-boundary boundaries of the equilibrium code VMEC++ (zero current,
vacuum field of the same coils, force residual $10^{-11}$)
(`benchmarks/resonant-boundary/displacement_estimate.py`, equation (4) on
$128\times64$ points and modes $|m|\le20$, $|n|/2\le14$):

Figure `resonant-boundary-estimate.png` ([recipe](../benchmarks/resonant-boundary/README.md)): estimated against measured normal distance of three VMEC++ boundaries, and their rms normal field.

| Poloidal modes | rms $\lvert\mathbf B\cdot\mathbf n\rvert/\lvert\mathbf B\rvert$ | measured rms, max (mm) | estimated rms, max (mm) | rms of the difference (mm) |
|---|---|---|---|---|
| 8 | $6.2\times10^{-4}$ | 0.48, 1.45 | 0.47, 1.44 | 0.02 |
| 12 | $6.0\times10^{-4}$ | 0.68, 2.52 | 0.62, 2.19 | 0.10 |
| 16 | $4.1\times10^{-4}$ | 0.86, 3.26 | 0.79, 2.96 | 0.15 |

- The smallest singular values of (4) are 0.0040, 0.0081 to 0.0088 and 0.011 to 0.013 T: close to the ratios 1 : 2 : 3 of $|k(5\iota-2)|=0.079\,k$ in (5).
- The normal field falls by a third from 8 to 16 poloidal modes while the rms boundary error grows by a factor 1.8. The estimated rms is 2 to 9 % below the measured one.
- $\omega$ of (11) is not evaluated for this geometry, so these are estimates, not certified radii.

Force form (7a) for the softest boundary mode of two vacuum cases, with
VMEC's own final edge pressure mismatch DEL-BSQ (mean
$|B^2_{\rm in}-B^2_{\rm vac}|/B^2$ on its grid) at a force residual of $10^{-11}$:

| Case | mode, $m\iota-n$ | $\xi_{\rm flux}/\epsilon_n$ | $\xi_{\rm force}/\epsilon_B$ | $\epsilon_B$ for 1 mm | DEL-BSQ |
|---|---|---|---|---|---|
| QA | (5,2), 0.079 | 13 m | 2400 m | $4\times10^{-7}$ | $1.7\times10^{-4}$ to $6.0\times10^{-4}$ |
| HSX | (4,4), 0.253 | 4.8 m | 480 m | $2\times10^{-6}$ | $5.5\times10^{-4}$ to $2.5\times10^{-3}$ |

HSX coil field (four field periods, 48 coils, edge $\iota=1.0633$, traced
surface as reference) and free-boundary VMEC2000 boundaries with 8 to 16
poloidal modes:

- Every boundary is 1.7 to 1.8 mm rms and 5.2 to 5.5 mm at most from the traced surface, with 2.2 to 2.3 mm in the mode (4,4). By (7a) this is $\epsilon_B=5\times10^{-6}$.
- The estimate (4) gives 1.61 mm rms and 4.96 mm at most for 8 modes (measured 1.73 and 5.47) and 1.52 and 4.70 mm for 16 (measured 1.67 and 5.40). The rms of the difference is 0.18 and 0.19 mm.
- On the 8-mode boundary the field strength of VMEC and of the coils agree within $10^{-5}$ in every mode with $m\le6$ and at most two toroidal periods, and differ by up to $1.3\times10^{-3}$ in the unresolved coil ripple, 12 periods per field period. A 2.3 mm error is invisible in the resolved pressure balance.
- The (4,4) amplitude of 2.34 mm stays within 1 % for 72 instead of 36 toroidal planes (2.34), a vacuum update every iteration instead of every sixth (2.32) and a $101^2$ instead of a $201^2$ field grid (2.34).
- A fixed-boundary solve on the traced surface gives the edge $\iota=1.0631$, against 1.0633 traced and 1.0650 of the free-boundary solves. The interior solve is accurate, and the edge $\iota$ error follows the boundary error.
- The defect sits in the vacuum field. On the traced surface the (4,4) part of $(B_{\rm coil}^2-B_{\rm in}^2)/2\langle B^2\rangle$ of the fixed-boundary interior is $3\times10^{-8}$ (ns 201), and that of NESTOR's vacuum field, three iterations after the vacuum solve starts on the traced surface (boundary within 0.52 mm of it), is $1.2\times10^{-5}$. By (7a) the vacuum defect alone gives about 6 mm in (4,4), the interior less than 0.1 mm. NESTOR's $B^2$ also misses the coil ripple by $1.6\times10^{-3}$ rms there (modes (2,48), (3,36), (2,40)), so its vacuum field does not resolve the ripple; which part of NESTOR puts the error into (4,4) is not separated.

The QA drift and the HSX bias have the same structure: a small defect in the
resolved pressure balance, two to three orders below DEL-BSQ, times the
amplification (7a) of the softest mode. They differ in the defect. In QA it
changes with the mode numbers. In HSX it changed with no numerical parameter
varied and is located in NESTOR's vacuum field.

## Convergence criterion

1. Evaluate the residual independently of the solver: $b=\mathbf B\cdot\mathbf N$ of the coil field on the boundary, on a finer grid and mode set than the solve.
2. Solve (4). $\max|w|$ is the estimated boundary error in metres.
3. Refine until $\max|w|$ is below the requested accuracy. It cannot fall below the floor.
4. Where a bound $\omega$ exists, so far for (9) only: if $h=\omega\eta\le\frac14$, report the radius (12). Otherwise report the estimate as uncertified.

For a vacuum case, adding $w$ to the boundary is one Newton step of (1) in the
flux form. It leaves 0.02 to 0.15 mm rms of 0.48 to 0.86 mm (QA) and 0.18 mm
of 1.73 mm (HSX).

## Open

- $\omega$ for a boundary in real space, where $\mathbf B$ and the geometry add second derivatives to (10).
- The tail beyond the certified mode set.
- (7) in toroidal geometry, and the Hessian of a spline-Fourier map lane.
- Finite pressure. The Pfirsch–Schlüter current solves a magnetic differential equation with the same divisor, and resonant pressure-driven currents open islands (Reiman and Boozer 1984). The amplification of a residual is not derived here.
- The growth of the VMEC++ boundary error with the poloidal mode number.
- Which part of NESTOR puts the HSX defect into (4,4), and whether VMEC returns to the same boundary from a start on the other side of the traced surface: from the traced surface minus the measured error, VMEC2000 did not converge in 50 min.
- The basin of Newton's method around an existing surface, which (12) bounds from below only, and the stall of MILCA's free-boundary Newton on the QA case.
- Interval evaluation of $\eta$ and $\omega$.

## Sources

- A. H. Reiman and A. H. Boozer, Island formation and destruction of flux surfaces in three-dimensional MHD equilibria, Princeton Plasma Physics Laboratory report PPPL-2062 (1984).
- Coils of the QA case and Biot-Savart field: [simsopt](https://github.com/hiddenSymmetries/simsopt) (MIT), commit 05258a65d5673ae66475fa7eef951bca0e6d123b, `examples/1_Simple/inputs/biot_savart_opt.json`.
- VMEC++: [proximafusion/vmecpp](https://github.com/proximafusion/vmecpp) (MIT).
- HSX coils: `hsx.coils` of [doi:10.5281/zenodo.20834749](https://doi.org/10.5281/zenodo.20834749), fitted with simsopt `load_coils_from_makegrid_file(order=40, ppp=20)`.
- VMEC2000: [hiddenSymmetries/VMEC2000](https://github.com/hiddenSymmetries/VMEC2000) (MIT), with cubic instead of linear interpolation of the field grid.
