# First 1X1V laboratory

A deterministic prescribed-field kinetic problem: a source-balanced stationary
state solved directly, and free streaming with an exact characteristic
reference. The [steady laboratory](steady-laboratory.md) adds Poisson–FP.

## Mathematical problem

Dimensionless thermal velocity, streaming time and spatial coordinate:
$x\in\mathbb R/(2\pi\mathbb Z)$, $v\in[-4,4]$, $E=0$. The streaming problem is

\[
\partial_t f+v\partial_x f=0,\qquad
f(x,v,0)=e^{-v^2/2}(1+A\cos x),\quad A=1/2,
\]

with exact solution $f^*(x,v,t)=e^{-v^2/2}[1+A\cos(x-vt)]$.
Velocity does not advect, so the finite velocity boundary needs no inflow
condition. The omitted tails $|v|>4$ are outside the model.

The state is the three Fourier coefficients $m(v),a(v),b(v)$ with
piecewise-linear velocity reconstruction. The exact streaming subflow rotates
$(a,b)$ at each velocity node. The single Fourier harmonic is exact in space.

The direct stationary problem is

\[
 v\partial_x f+\nu(f-M)=S,\quad M=e^{-v^2/2},\quad
 S=\nu A M\cos x-v A M\sin x.
\]

Each velocity node gives a two-by-two system for $(a,b)$ with exact solution
$a=AM,b=0$ at $\nu=3/4$. This is a manufactured open-system steady state, not a
self-consistent kinetic equilibrium.

## Continuous snapshot bound

The candidate $f_h$ is the continuous Fourier/piecewise-linear
reconstruction. FortNum encloses the exact node coefficients, and
$\eta_{\rm node}$ is the largest sum of their absolute discrepancies. For a cell
$K$ of width $h_K$, let $V=\max |v|$ over the cell and let $M_+$ enclose its
largest Maxwellian value. Differentiating the exact flow gives

\[
 |\partial_v^2 f^*|\le
 M_+\{(1+A)(V^2+1)+2A|t|V+A t^2\}=B_K.
\]

The linear-interpolation remainder is bounded by $h_K^2B_K/8$, so

\[
 \sup_{x,v}|f_h-f^*|\le
 \eta_{\rm node}+\max_K h_K^2B_K/8.
\]

Radius and band endpoints use outward interval arithmetic with FortNum
Taylor/remainder enclosures of the transcendental functions. Generated Fortran
is compiled without fast math or floating-point contraction. The bound holds at
each recorded floating-point time, not between snapshots. It is not a
formally checked theorem.

## Symbolic source

`gen/gen_laboratory.f90` defines the expressions. FortSym emits primal and
JVP/VJP leaves for initialization, interpolation, reconstruction, streaming
factors, steady source/solve/residual, the `real128` characteristic reference
and the interval leaves into `src/generated/milca_leaves.f90`. The test
`characteristic_and_steady_oracles` checks them against the exact solutions.
