# Thermal test ions and wall loads

Reference cases for collisional losses of thermal ions to walls and the energy
they deposit, computed twice in MILCA: as a steady continuum solution
(`milca_edge_wall_slab`) and by Monte Carlo along guiding-centre
characteristics (`milca_edge_wall_mc`). `edge_wall_losses` runs the benchmark
cases; the floating sheath and the B1 background are in
[edge background](edge-background.md).

## Model

Test ions of the background species (mass \(m\), charge \(e\)) are born
uniformly in \(-l<z<l\) at the rate \(S\) per volume with the background
Maxwellian \(F\) (density \(n\), temperature \(T\)), move along
\(\mathbf B=B\mathbf e_z\), collide with the Maxwellian background and are
absorbed at \(z=\mp l\):

$$v\xi\,\partial_zf=C[f]+S\,F/n,\qquad f(\mp l,v,\pm\xi>0)=0. \tag{1}$$

\(C\) is the test-particle Landau operator on a Maxwellian of the same
temperature (Helander and Sigmar 2002, Ch. 3), \(x=v/v_t\), \(v_t=\sqrt{2T/m}\):

$$C[f]=\frac{\nu_D}{2}\partial_\xi(1-\xi^2)\partial_\xi f
+\frac{1}{v^2}\partial_v\Bigl[v^2K F\partial_v\frac fF\Bigr],\quad
\nu_D=\hat\nu\frac{{\rm erf}\,x-G(x)}{x^3},\quad K=\hat\nu v_t^2\frac{G(x)}{x}, \tag{2}$$

with the Chandrasekhar function \(G\) and
\(\hat\nu=ne^4\ln\Lambda/(4\pi\varepsilon_0^2m^2v_t^3)\). The collisionality is
\(\nu_*=2l/\lambda\), \(\lambda=v_t/\hat\nu\).

Observables, with the inventory \(N\), the outflow \(\Gamma\) and the energy
outflow \(Q\) per wall area:

$$\tau=\frac{N}{2lS},\qquad \varepsilon=\frac{Q}{\Gamma T},\qquad q_w=Sl\,\varepsilon T. \tag{3}$$

In steady state \(\Gamma=Sl\) per wall, \(\tau\) is the mean time from birth to
loss and \(\varepsilon T\) the mean energy of a lost ion.

## Continuum

\(f=Fh\), continuous Galerkin elements in \(x\) (the speed basis and the
Galerkin blocks of `milca_dk_collop`), Gauss–Legendre ordinates in \(\xi\).
With the even and odd pitch parts \(e,o\) of \(h\), (1) becomes

$$Ve'=To,\qquad Vo'=Se+R, \tag{4}$$

where \(S\) and \(T\) are the even and odd collision blocks, \(V\) the streaming
block and \(R\) the source. Its solution is exact in \(z\):

$$e=az^2\mathbf 1+w+c_0\mathbf1+\sum_k\alpha_k\bigl(e^{\lambda_k(z-l)}+e^{-\lambda_k(z+l)}\bigr)\hat e_k,
\qquad (-S)\hat e_k=\lambda_k^2(-VT^{-1}V)\hat e_k. \tag{5}$$

The Maxwellian \(\mathbf1\) spans the null space of \(S\); \(a\) and \(w\) are the
diffusive particular solution, and the absorbing conditions fix
\(c_0,\alpha_k\). The modes span about 17 decades of \(\lambda_k\) (slow ions at
high Legendre degree), so they are computed from the reciprocal pencil on
the complement of \(\mathbf1\), which keeps the slowly decaying modes accurate;
rates beyond \(10^6\) times the slowest are capped, which changes the
observables below the resolution error. The outflow equals the source to
\(10^{-12}\).

The same discretization gives the diffusive coefficient
\(D=-\langle v\xi\,C^{-1}(v\xi F)\rangle/n\).

## Monte Carlo

Per marker, in units \(v_t/\hat\nu\), \(1/\hat\nu\) and \(T\): exact streaming
over a step, then the Itô kicks of (2),

$$\xi\leftarrow\xi-\nu_D\xi\Delta t+\sqrt{\nu_D(1-\xi^2)\Delta t}\,N_1,\qquad
x\leftarrow x+a\Delta t+\sqrt{2k\Delta t}\,N_2,\quad k=\frac{G}{x},\ a=k'+k\Bigl(\frac2x-2x\Bigr), \tag{6}$$

with reflection at \(\xi=\pm1\) and \(x=0\) and
\(\Delta t=c\min(1,1/\nu_D,x^2/k)\). The generator proves that
\(x^2e^{-x^2}\) is stationary for the speed process. The scheme is first order
in \(c\); runs at \(c\) and \(c/2\) are extrapolated linearly.

## Limits

- collisionless, \(\nu_*\to0\): \(\varepsilon\to3/2\), every ion leaves with its
  birth energy;
- diffusive, \(\nu_*\to\infty\): \(\tau\to l^2/(3D)\) with a correction of first
  order in \(1/\nu_*\) from the extrapolation length at each wall. The mean
  free path grows as \(x^4\), so this limit is reached only for
  \(\nu_*\gtrsim10^3\).

## Checks

`test_edge_wall_losses`: particle balance, pitch convergence, the
collisionless energy, the diffusive limit and its \(1/\nu_*\) correction,
Monte Carlo against the continuum at \(\nu_*=0.3\) and 3 (four standard
errors), the sheath sample against \(e^{-\phi}\) and \(\gamma_e=2+\phi\).

## Benchmark cases

`edge_wall_losses --config CASE` reads the benchmark case groups
`&benchmark_case`, `&background`, `&geometry`, `&scan`, `&acceptance` and
the MILCA resolution group `&milca`, and writes `<csv_dir>/<case_id>.csv`:

| kind | case | content |
|---|---|---|
| `sheath` | W01 | floating-sheath drop, \(\gamma_e\), Monte Carlo electrons |
| `slab` | W03 | \(\tau\), \(\varepsilon\), \(q_w\) over a \(\nu_*\) scan |
| `cylinder` | W04 | end-plate particle and energy flux densities over radius for \(n(r)\), \(T(r)\) flat inside \(r_{\rm lcfs}\) and exponential outside, source \(\propto n(r)\) |

Open: the torus with a wall, where drifts and mirror trapping enter.

## Sources

- P. Helander and D. J. Sigmar, Collisional Transport in Magnetized Plasmas
  (Cambridge, 2002), Ch. 3: test-particle operator and frequencies.
- D. Power et al., [arXiv:2208.10862](https://arxiv.org/abs/2208.10862), Eq. (2):
  floating sheath.
