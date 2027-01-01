# Ideal equilibria with current sheets at rational surfaces (class b)

Formulation of weak ideal MHD equilibria, class (b) of the
[solution-space contract](equilibria-inference.md#solution-classes),
in the frozen-in map lane. The plasma energy and its discretization are in
[ideal-xi.md](ideal-xi.md#frozen-in-energy-and-batched-form), the plasma–vacuum interface in
[free-boundary-theory.md](free-boundary-theory.md), the linear per-n response
with shielding sheets in [mhd-linear-response.md](mhd-linear-response.md).

## 1. Problem

Three-dimensional ideal equilibria with nested surfaces and sheared rotational
transform generally have no smooth solution. At a rational surface
ι = n/m the resonant normal field must vanish (ideal shielding). This needs a
surface current K = n × [[B]], so B is tangentially discontinuous there. Force
balance across the surface is [[p + B²/2]] = 0 (μ0 = 1 on this page). The
Pfirsch–Schlüter current ∝ p'/(mι − n) diverges unless p' = 0 at the rational
or the surface carries a pressure jump. A smooth discretization cannot
represent such a state: under refinement its residual or error stalls at a
floor, or decreases at a fractional rate set by the singularity rather than
by the element order.

Goal: a formulation whose discrete solutions converge at the design order of
the element to a well-defined weak (class (b)) solution, for tokamaks with
RMPs and for stellarators, plus a quantified relation to the classical ideal
shielding limit.

## 2. The frozen-in map and its interfaces

The map lane minimizes

    W[X] = ∫ ( |DX b|²/(2J) − p J ) ds,    B = DX b/J,   J = det DX,

over maps X from reference coordinates s into space, with a frozen closed
2-form b and frozen pressure p(s) (γ = 0, Kruskal–Kulsrud). Facts used below,
all exact consequences of this definition:

1. **Labels are material.** A reference surface S = {s1 = s1*} is mapped to
   X(S). The toroidal and poloidal fluxes enclosed by every label surface equal
   their reference values for every admissible map. Hence ι(s1) is fixed by b,
   and so is the label s1* of every rational surface. Placing an interface at
   a rational label is therefore preserved exactly by ideal motion. No
   tracking or remeshing is needed.
2. **B·n = 0 on interfaces is built in** whenever b is tangent to the label
   surfaces (b¹ = 0). It holds on both sides, for every map.
3. **B ∈ H(div) for C⁰ maps.** If X is continuous across S and b·n is
   continuous (here zero), B is divergence free in the sense of distributions:
   face fluxes are reference fluxes.
4. **Tangential discontinuity.** If X is only C⁰ across S (broken normal
   derivative), DX b/J differs on the two sides, so B can jump tangentially.
   The surface current K = n × [[B]] is then represented without smoothing.
   An ideal tangential discontinuity also lets the two sides **slide** along
   S: only the normal displacement must be continuous. A C⁰ map forbids this
   slip (§4).
5. **Force balance on S is the natural interface condition.** Varying X by
   δX supported near S and integrating by parts on each side gives
   δW = ∫ (−∇p + J×B)·δX dV + ∮_S [[p + B²/2]] (n·δX) dA, using B·n = 0 on
   S. Stationarity enforces [[p + B²/2]] = 0 weakly on S, exactly as the
   plasma boundary map equations do at the plasma–vacuum interface
   ([free-boundary-theory.md](free-boundary-theory.md)). Nothing has to be
   added to the energy. The pressure jump of a sheet is allowed and balanced.

The interface-aware current is J = curl B on each side plus K δ_S, which is
the class (b) "J = curl B in an interface-aware sense".

## 3. Smooth ι

Ideal MHD conserves ι on every surface, so the state that a perturbation makes from nested surfaces with a smooth ι has a smooth ι.
At finite amplitude it is a C⁰ map: the surfaces bunch at the rational such that the resonant field jumps from one sign to the
other, over a layer whose half width is half the jump of the linear displacement
([Zhou et al. 2019](https://doi.org/10.1063/1.5068778)). The [spline-Fourier map](spline-fourier-map.md) solves this case, with cells smaller than that layer.

In the linear limit the layer has no width. The idea "interface at the rational label, C⁰ map, smooth elsewhere" then
fails. The linear ideal
response then has a **step** in the normal displacement at the rational
(Hahm & Kulsrud 1985 and §5.1 below): ξ_n → ±C on the two sides. A step is
not a C⁰ map, and the C⁰ constraint is not closed in the energy: near the
resonance the bending energy is ∫ F² ξ'² with F = k·B ≈ F' x. A layer of width
ε that joins the two values costs ∫₀^ε F'²x² (C/ε)² dx = F'² C² ε/3 → 0. The
infimum over C⁰ maps equals the infimum over step functions and is not
attained. Discrete C⁰ solutions form a layer of width ~h, and their error
decreases like h^(1/2) independently of the element order and of interface
alignment.

A broken (double-valued) normal displacement at the rational would represent
the linear step exactly, but it opens a gap or an overlap of plasma at finite
amplitude. It is admissible for the linear response only, as in the
shielding sheets of the per-n response.

## 4. Interfaces with a frozen ι jump

The slab and pinch maps of §8 use this formulation. It changes the input and is an alternative to smooth ι, not a
consequence of ideal MHD.

Loizu, Hudson, Bhattacharjee, Lazerson and Helander
([Phys. Plasmas 22, 090704, 2015](https://doi.org/10.1063/1.4931094)) showed
that ideal equilibria with continuously nested surfaces exist, perturbatively
and nonlinearly (SPEC), when ι is **discontinuous** across the resonant
surface. In the map lane this is a property of the frozen data:

- The interface label s1 = σ carries a jump of the frozen ι,
  ι(σ−) < n/m < ι(σ+) (or reversed). No surface is exactly resonant. The jump
  is an equilibrium sheet current K₀ = n × [[B₀]] already in the unperturbed
  state, balanced by [[p + B₀²/2]] = 0 (a pressure jump is allowed).
- Away from interfaces b, p are smooth. At the interface b may jump in its
  tangential components (b¹ = 0 on both sides, so div b = 0 holds).
- The normal displacement is continuous across σ and the tangential
  displacement may jump (sliding interface). With mesh faces on σ the exact
  solution is piecewise smooth on the element partition, and Lagrange
  elements of order k converge at their design order (k + 1 for the map in
  L2, k for B).

**Need for sliding.** In the slab of §5.1 the linear solution has
ξ_y = −ξ'/k on each side (incompressible), and [[F²ξ']] = 0 gives
[[ξ']] ≠ 0 whenever |F(σ+)| ≠ |F(σ−)|. A C⁰ map then has to absorb the
tangential jump in a layer at the element scale, which costs compression
energy B_z²(∇·ξ)²: the same non-closed-constraint mechanism as §3, with the
same h^(1/2) field error. Only the symmetric jump (|F(σ+)| = |F(σ−)|, no
tangential jump) converges at design order with a plain C⁰ map (§8).

**Sliding-interface map.** Each region has its own Lagrangian map in a
chart in which the interface labels are fixed surfaces, and the interface
geometry is an unknown surface shared by the adjacent regions (as SPEC's
interface geometry is). In the map lane: X = H_G(q) per region, with the
chart H_G blending the unknown interface surfaces G (Fourier) and the
outer boundary, q continuous inside each region, the interface value of the
normal chart coordinate pinned on both sides and the tangential values of q
independent on the two sides. Normal continuity and B·n = 0 are exact for
every state. The two sides share the interface as a set, so no gap or
overlap opens at finite amplitude. [[p + B²/2]] = 0 stays the natural
condition of W, now also with respect to the interface-shape unknowns G.

The jump size Δι is a model input, like the pressure profile. Two limits make
it physically interpretable:

- **Classical shielding limit.** As Δι → 0 the solution outside a layer of
  width O(Δι) converges to the singular continuous-ι ideal solution, and the
  sheet current converges to the classical ideal shielding current (§5). In the symmetric
  slab K1/B_y(a) is exactly independent of Δ, otherwise the deviation is
  O(Δ).
- **Finite amplitude.** The linear layer has |∂ξ_n/∂s1| ≈ C/(Δ a), which
  suggests that the admissible amplitude shrinks with the jump. This is a
  linear estimate, not a nonlinear bound. Nonlinear existence for a given
  jump is therefore measured per case, not assumed.

**Pressure.** With Δι > 0, p may be smooth through the interface: the
Pfirsch–Schlüter current is finite, of order p'/(mΔι), because mι − n is
bounded away from zero on both sides. To approach the Δι → 0 limit with
bounded currents use p' = 0 in a neighbourhood of the interface, or put the
pressure gradient into a pressure jump at the interface balanced by [[B²]].
Both are frozen-data choices, and the solver is unchanged.

**Discrete requirements.** The existing P_k continuous Lagrange map is
C⁰ with broken derivatives across every element face, which is enough only
for interfaces without tangential slip. Required changes:

1. reference meshes whose faces lie on the interface labels (for the 2D
   triangle × Fourier lane: an internal chain on the curve χ = χ_σ, as the
   free-boundary lane already does for Γ̂_p), with the interface nodes
   duplicated per side for the tangential unknowns;
1a. interface-shape unknowns G (Fourier surfaces) and a per-region chart
   blending them, so that the interface is a fixed chart surface;
2. frozen data b, p evaluated per region (cell tag), never by thresholding a
   label value, so that the jump is sharp under curved-geometry approximation;
3. a sheet-current diagnostic: traces of B from both sides of interface
   faces, K = n × [[B]], resolved in the Fourier harmonics of the rational;
4. gauges: the transversal direction ∇χ/|∇χ| is continuous across χ_σ, and the
   ω (toroidal relabelling) moments are taken per region.

## 5. Analytic references

### 5.1 Slab (Hahm & Kulsrud 1985 geometry, with jump)

Plasma −a < x < a between walls, z invariant, B₀ = (0, B_y(x), B_z(x)),
B_y = B0 (x/a + Δ± ), Δ+ ≥ 0 for x > 0 and −Δ− ≤ 0 for x < 0 (Δ± = 0:
Hahm–Kulsrud, iota continuous with the resonance k·B = 0 at x = 0). Any B_z(x),
p(x) with p + (B_y² + B_z²)/2 piecewise constant and [[p + B²/2]] = 0 is an
equilibrium. Walls x = ±a + δ± cos ky. With γ = 0 (or incompressible) the
marginal ideal displacement ξ_x = ξ(x) cos ky satisfies Newcomb's slab
equation (F²ξ'/k²)' = F²ξ, F = k B_y, independent of B_z and p. With
ψ = Fξ and F'' = 0 on each side, ψ'' = k²ψ. Interface conditions at x = 0:
ξ continuous (material interface) and continuity of the Lagrangian total
pressure perturbation, which here is [[F²ξ']] = 0. Then

    ψ+(x) = [F+ ξ0 sinh k(a − x) + ψa+ sinh kx]/sinh ka,
    ψ−(x) = [F− ξ0 sinh k(a + x) − ψa− sinh kx]/sinh ka,

with F± = ±k B0 Δ±, ψa± = F(±a) δ±, and ξ0 from

    F+(ψ+'(0) − F'ξ0) = F−(ψ−'(0) − F'ξ0),   F' = k B0/a,

a scalar linear equation. The Lagrangian field perturbation is
(−k B_y ξ sin ky, −B_y ξ' cos ky, 0) (it is incompressible, B1z = 0), and the
sheet-current perturbation is K1_z = [[B_Ly]] = −[[B_y ξ']] cos ky.

- Hahm–Kulsrud (Δ± = 0): ψ(0) = 0, ψ = ψa sinh(k|x|)/sinh(ka) for symmetric
  walls δ+ = −δ− = −δ, ξ steps by ±a ψa'(0)/(k B0) at 0.
  The Lagrangian jump [[B_Ly]] vanishes (B_y(0) = 0), and the sheet current
  is carried by the Eulerian jump [[B1y]] = 2 k B0 δ/sinh(ka) (cos ky
  amplitude).
- Symmetric jump Δ+ = Δ− = Δ, symmetric walls: ξ0 = 0, ψ(0) = 0 on both sides,
  K1 = 2 k B0 (1 + Δ) δ/sinh(ka) — the Hahm–Kulsrud sheet current (with the
  wall value B_y(a) = B0(1 + Δ)): K1/B_y(a) is independent of Δ, and ξ is
  continuous and joins the step over a layer of width Δ a.
- General walls: as Δ± → 0 at fixed ratio,
  ξ0 → k a (Δ+δ+ + Δ−δ−)/((Δ+ + Δ−) sinh ka) and ψ(0±) = O(Δ), so the
  shielding condition ψ(0) = 0 is recovered at rate O(Δ). The interface
  position inside the step depends on how the jump is split between the
  sides, the field outside the layer does not.

### 5.2 Screw pinch with a resonant wall perturbation

Annulus r0 < r < b, periodic length 2πR0, a current-free plasma
B_θ = c±/r, B_z = Bz± constant on each side of the interface r = σ, p
constant on each side, [[c²/σ² + Bz² + 2p]] = 0. Perturbation phase
α = mθ + kz, F = m B_θ/r + k B_z, q = r B_z/(R0 B_θ). Inner wall fixed,
outer wall r = b + δ cos α. Static ideal response with γ = 0 in a
current-free, constant-pressure region is a vacuum field B1 = ∇χ,
χ = χ̂(r) sin α, χ̂ = A I_m(|k| r) + B K_m(|k| r), and ξ_r = ξ̂ cos α with
χ̂' = −F ξ̂. Four conditions fix (A±, B±):

    χ̂−'(r0) = 0,   χ̂+'(b) = −F+(b) δ,
    χ̂−'(σ)/F−(σ) = χ̂+'(σ)/F+(σ) = −ξ̂σ,
    [[F χ̂ − ξ̂σ B_θ²/r]](σ) = 0    (Lagrangian total pressure).

Sheet current: K = r̂ × [[B_L]] with [[B_Lθ]] = [[(m/r) χ̂ − ξ̂ B_θ/r]],
[[B_Lz]] = [[k χ̂]] (cos α amplitudes). Continuous ι (F(σ) = 0, ideal
shielding χ̂'(σ) = 0): the inner region is fully shielded (χ̂− ≡ 0), the outer
χ̂+ has χ̂+'(σ) = 0, χ̂+'(b) = −F(b)δ, the Eulerian sheet current is
((m/σ) χ̂+(σ), k χ̂+(σ)) and ξ̂ steps from 0 to −χ̂+''(σ)/F'(σ). With a jump,
χ̂±'(σ) = O(Δ) and the sheet current converges to the shielding value at
rate O(Δ). I_m, K_m are evaluated by series and recurrence (a documented
hand-written exception: FortSym has no Bessel functions), checked by the
Wronskian I_m K_m' − I_m' K_m = −1/x.

### 5.3 Published nonlinear results

Loizu et al. ([Phys. Plasmas 22, 022501, 2015](https://doi.org/10.1063/1.4906888):
slab Hahm–Kulsrud with SPEC, ideal limit, δ-function and 1/x currents;
[090704](https://doi.org/10.1063/1.4931094): nonlinear existence with
discontinuous ι) are context for a matched-model comparison, not an oracle
. SPEC solves MRxMHD
with a finite number of Taylor regions. Only its ideal limit (many
interfaces, μ → ideal) matches this model.

## 6. Composition

- **Fixed and free boundary.** Interior interfaces and the plasma boundary
  are the same kind of object: a material label surface with B·n = 0 and the
  natural traction [[p + B²/2]] = 0. The free-boundary coupling
  (shell potential, Steklov map, coils) is untouched. RMP coils enter as the
  n ≠ 0 exterior drive. A tokamak RMP case puts interfaces at the q = m/n
  labels with frozen jumps.
- **Linear per-n response.** In the small-amplitude limit the map-lane sheet
  current must agree with the shielding sheets of
  [mhd-linear-response.md](mhd-linear-response.md) as Δι → 0 (rate O(Δι),
  §5).
- **FEEC non-nested lane.** Its Eulerian A ∈ H(curl) on a fixed mesh cannot
  hold a moving sheet. It does not represent class (b) states. A map-lane
  class (b) state can be its initial guess or comparator, but NN results are
  class (c) or regularized states and are labelled so.
- **Island seeding and resistive lanes** change topology. They are
  a different model class and are not compared with class (b) except in
  limits stated per case.

## 7. Proven, assumed, open

Proven on this page (exact or elementary): items 1–5 of §2, the C⁰
non-closure argument of §3 and its tangential analogue in §4, the slab and
screw-pinch linear solutions and
their Δ → 0 limits (§5.1, §5.2).

Assumed: existence of nonlinear minimizers with Δι > 0 at the amplitudes
used (supported by Loizu et al. and by the slab and pinch continuation, not
proven here), and the interface condition for curved interfaces in 3D,
which follows from item 5 but whose discrete consistency is unmeasured.

Open, with the known obstruction:

- **Many rationals in 3D.** A stellarator boundary drives every rational in
  the ι range. Only rationals resolved by the Fourier set (|m| ≤ M) can be
  forced, but their number grows like M². Interfaces are placed at the
  low-order rationals with significant resonant forcing. Higher ones need
  p' = 0 locally, or the h-convergence holds at fixed M only. Convergence
  in M remains open.
- **Close rationals.** Two interfaces closer than their layers Δι-width
  interact, and the element size between them bounds the resolution.
- **Choice of Δι.** It is a model parameter. Results are reported at several
  Δι with the extrapolation Δι → 0 at the derived rate.
- **Islands.** The map preserves topology by construction, so island formation
  is outside class (b) as a model property.

## 8. Discrete convergence and code

Oracles of §5.1–5.2: `src/mhd/current_sheet_oracles.f90`, test
`test/test_current_sheet_oracles.f90`. Nonlinear frozen-in map of §4 for the
slab and the helical screw pinch: `src/mhd/sheet_slab_map.f90`
(`milca_sheet_slab_map`), with pointwise energy, gradient and Hessian leaves
from `gen/gen_current_sheet.f90`, tests `test/test_sheet_slab_map.f90` and
`test/test_sheet_pinch_map.f90`. The linear limit is the central difference in
the wall amplitude against the oracles.

- With a sliding interface and an asymmetric ι jump, ξ, B and the sheet
  current K1 converge at design order (k + 1, k, k) for P2 and P3, in the slab
  and in the pinch.
- A C⁰ map with an asymmetric jump, a C⁰ map with the interface inside an
  element, and continuous ι (Hahm–Kulsrud) even with sliding all give the h^(1/2) field floor
  of §3, independent of interface alignment.
- The symmetric jump needs no slip (ξ0 = 0), so the C⁰ map converges at
  design order there.
- In the double limit h ~ Δ → 0 the map K1 follows the oracle, whose distance
  to the continuous-ι shielding current falls as O(Δ).
- At finite wall amplitude the slab and pinch self-converge at design order
  in K1, and the energy W at order approaching 2k.

## 9. Plan for the toroidal solver

Sheets enter the production solver, the [spline-Fourier map](spline-fourier-map.md). The slab and pinch of §8 stay as
references. All cases below run in the toroidal solver, straight ones at large aspect ratio $R_0/a$.

**Need.** For a displaced window coil with $\iota$ from 0.375 to 0.163, the harmonics $(4,-1)$ and $(5,-1)$ of the
[linear response](stability-flux-coordinates.md#free-plasma-edge) and of the re-solved free boundary differ by more than
their size, all others by 1e-3. Neither lets the resonant displacement jump at $\iota=n/m$.

**Space.** With the frozen flux $b=\frac{\Phi'}{2\pi}[(\iota-\lambda_\varphi)e_\theta+(1+\lambda_\theta)e_\varphi]$ the energy density
depends on

$$w=w(R,R_\rho,R_\theta,R_\varphi,Z_\rho,Z_\theta,Z_\varphi,\lambda_\theta,\lambda_\varphi;\iota,p). \tag{9.1}$$

$\lambda_\rho$ does not occur. At the interface $\rho_*$, $\iota(\rho_*)=n/m$,

$$[\![R]\!]=[\![Z]\!]=0,\qquad R_\rho,\ Z_\rho,\ \lambda,\ \iota,\ p\ \text{free to jump}, \tag{9.2}$$

is therefore a conforming space, and $\delta W=0$ in $R$, $Z$ at $\rho_*$ gives $[\![p+B^2/2\mu_0]\!]=0$. The jump of
$\lambda$ carries the tangential slip of §4: at fixed surfaces and fluxes, (9.1) admits every divergence-free tangential
field on each side. No sliding chart is needed. In the splines (9.2) is a knot of multiplicity $p_s$, the degree, for
$R$ and $Z$, and separate coefficients of $\lambda$ on the two sides. The relabelling of $\theta$ is continuous at $\rho_*$, so the
harmonic $\lambda=\rho^ml$ needs one set of coefficients per region and no more.

**Size of the jump.** With $\xi_s$ the displacement at the interface, surfaces of the *linear* solution stay nested for

$$\Delta\iota\ \ge\ \Delta\iota_\mathrm{min}=2\,|\iota'|\,\xi_s \tag{9.3}$$

([Loizu et al. 2015](https://doi.org/10.1063/1.4931094)). This is no condition for existence. Below it the solution is
nonlinear and has to be sought without expansion in the amplitude
([erratum 2022](https://doi.org/10.1063/5.0095548)). At $\Delta\iota=0$ the surfaces of the slab bulge as
$x\sim x_0^{2/3}$ where they are widest, $x_0$ the initial distance from the resonance, and the convergence is algebraic
([Huang et al. 2022](https://doi.org/10.1063/5.0067898)). The limits are taken in this order: amplitude to zero at fixed
$\Delta\iota$, from the exact Hessian, then $\Delta\iota\to0$. At $p'\ne0$ the second limit is singular in linear theory (§4),
so linear results are compared at equal $\Delta\iota$ or with $p'=0$ around the interface. The nonlinear slab keeps an
integrable current with $p'\ne0$ and continuous $\iota$
([Huang et al. 2023](https://arxiv.org/abs/2303.02107)).

**Second order.** Two resonant harmonics of size $\varepsilon$ drive $(m_1+m_2,n_1+n_2)$ at $\varepsilon^2$. $(2m,2n)$ has the
same interface. Other sums are resonant elsewhere and form a weaker sheet there, not an island, because the map
keeps its surfaces. A jump removes all rationals inside its gap. The others get an interface once their
$\xi_s$ exceeds the error sought, and the rest is a measured error floor.

### Interfaces in the map

`nested_equilibrium` solves (9.2) for given $\iota$ and fixed boundary (`sheet_s` in the [input](nested-equilibrium-input.md)).
Test `test/test_spline_fourier_interface.f90`: $\iota=0.6-0.2s$ and $p\mu_0/B^2=0.04-0.03s$, jumps of 0.1 and $-0.008$ at $s=1/2$,
16 elements.

Relative deviation of the torus from the screw pinch (A1), a factor 4 per doubling of $R_0/a$ as expected of the curvature:

| $R_0/a$ | radius of the sheet | $K_\varphi$ | $K_\theta$ |
|---|---|---|---|
| 25 | 1.49e-4 | 7.8e-5 | 5.14e-4 |
| 50 | 3.7e-5 | 1.9e-5 | 1.30e-4 |

Aspect ratio 3 (A2), degree 6, from the field of the solution by differences:

| Harmonics $m\le$ | $\nabla p-j\times B$ beside the sheet, in $B^2/\mu_0a$ | $[\![p+B^2/2\mu_0]\!]$ relative to its mean |
|---|---|---|
| 6 | 4.1e-5 | 6.8e-6 |
| 9 | 2.0e-6 | 1.6e-7 |

- Without a jump the energy agrees with that of the map without interface to 5e-10, and $\mu_0K\le3\cdot10^{-6}B$.
- Ramps of width 0.02 in $s$ instead of the jumps move the axis by 0.1 mm of 3.16 m and the magnetic energy by 1.9e-6
  (`sheet-tokamak.nml`, `ramp-tokamak.nml`).

### Resonant perturbation of the pinch

Case A3, linear: `test/test_spline_fourier_shielding.f90`, $R_0/a=100$, 100 field periods, $\iota=0.6-0.2s\pm\Delta\iota/2$ per
period, boundary displacement $\cos(2\theta-N\varphi)$, response from the exact Hessian. The reference integrates the linearised force
balance of the pinch with $\xi$ and $\Pi-\xi B_\theta^2/r$ continuous at the sheet, $\Pi$ the perturbed total pressure. Largest deviation of $\xi_{21}$
at seven surfaces, relative to the boundary displacement, degree 7:

| Elements | Halvings at the sheet | $\Delta\iota=10^{-2}$ | $\Delta\iota=1.4\cdot10^{-3}$ |
|---|---|---|---|
| 8 | 0 | 1.9e-2 | 1.2e-1 |
| 8 | 1 | 1.2e-3 | 6.4e-2 |
| 8 | 2 | 4.5e-4 | 4.6e-2 |
| 8 | 4 | 2.1e-4 | 4.8e-3 |
| 6 | 5 | | 1.5e-3 |
| 16 | 2 | 3.4e-4 | 2.2e-2 |

- Continued across the sheet, $m\iota-n$ vanishes at the distance $\Delta\iota/2|\iota'|$, 0.018 $a$ and 0.0025 $a$. Elements beside the sheet
  have to resolve it. They shrink by $\sqrt2$ from one to the next. By 2 the splines, smooth to order $p_s-1$, gain only one coefficient
  per octave, and the deviation at the smaller jump stayed at 1.7e-2.
- Field-line bending at the sheet is of relative size $(m\Delta\iota/2)^2$, and errors elsewhere grow by its inverse. At $\Delta\iota=0.1$
  degree 5 with 8 elements leaves only the curvature of the torus, 1e-4.
- The gradient has to fall to 1e-9 of its initial value. The trust region gets there, the Newton stops earlier at the rounding
  of the energy, so equilibria with sheets use the trust region.
- The resonant harmonic is soft, with a stiffness that vanishes with $\Delta\iota$. At $\Delta\iota=1.4\cdot10^{-3}$ its amplitude in the
  unperturbed torus was up to 6e-6 $a$ at that gradient and spoiled the response by up to 0.09 in 2 of 12 runs. The trust region
  therefore also asks for a Newton step below $10^{-10}$ of the state.
- With the current of the state prescribed instead of $\iota$, the map returns $\iota$ and its jump to 1e-14 and the same displacement
  (8 elements, 4 halvings). Free boundary takes sheets in the same way.
- Without a jump the interface still helps: elements graded towards it lower the error of a continuous displacement through their size.
  An axisymmetric state is then solved without toroidal harmonics, which leaves the soft resonant one at zero.
- The vacuum grid of a free boundary needs about equal spacing in both angles. 12 instead of 96 planes per period reversed the sign of
  the displacement of a tokamak near an external kink.

### Relaxed region

Between two interfaces $\rho_1<\rho_*<\rho_2$ the ideal energy is replaced by that of a Taylor state, so that field lines
reconnect there and the resonance opens into an island:

$$E(X)=\min_{\mathbf A}\int\frac{B^2}{2}dV-pV,\qquad \Delta\Phi,\ \Delta\chi,\ H\ \text{fixed}, \tag{9.4}$$

$$\Delta\Phi=\Phi(\rho_2)-\Phi(\rho_1),\qquad \Delta\chi=\int\iota\,d\Phi,\qquad
|H|=\Big|\int(\Phi-\Phi_1)\,d\chi-(\chi-\chi_1)\,d\Phi\Big|. \tag{9.5}$$

$X$ are the coefficients of $R$ and $Z$ at the two faces, $\Phi$ and $\chi$ the toroidal and poloidal flux with $d\chi=\iota\,d\Phi$, $H$
the helicity and $p$ the mean of $\mu_0p$ over $\Phi$. The minimum has $\nabla\times\mathbf B=\mu\mathbf B$ with one constant $\mu$ and is computed by the
[Beltrami solver](equilibrium-mrxmhd.md). With $y$ the coefficients of $\mathbf A$, $K(X,\mu)$ the matrix of the constrained energy
$W=\tfrac12y^TKy$ and $y_\mu=dy/d\mu$:

$$\delta E=\tfrac12y^T\delta K\,y-p\,\delta V, \tag{9.6}$$

$$\delta^2E=\tfrac12y^T\delta^2K\,y-p\,\delta^2V-(\delta K\,y)^TK^{-1}(\delta K\,y)-\frac{(y_\mu^T\delta K\,y)^2}{W_{\mu\mu}}. \tag{9.7}$$

Both faces lie within the band of the Hessian. The poloidal angles on the two sides are independent, so one set of harmonic $\lambda$ serves
both. Input: `relaxed` of `sf_map_init`, solution by `nested_fixed_boundary`, linear response by `sf_linear_t`. Limits:
stellarator symmetry, prescribed $\iota$, cylindrical coordinates.

Test `test/test_spline_fourier_relaxed.f90`: pinch of length $2\pi R_0$ as a torus with $R_0=100a$ and 100 periods, no pressure, relaxed
region $0.45<s<0.55$, edge displaced by $\cos(m\theta-N\varphi)$, $\iota=N/m$ at $s=1/2$. Reference: ordinary differential equations of the pinch,
ideal outside and Taylor state inside. Normal displacement relative to that of the edge:

| $m$, $d\iota/ds$ | code | $s=0.1$ | 0.3 | 0.43 | 0.57 | 0.7 | 0.9 | negative eigenvalues |
|---|---|---|---|---|---|---|---|---|
| 5, $-5$ | equations | -0.0253 | -0.3707 | -1.6502 | 1.3240 | 0.8299 | 0.9127 | |
| | torus | -0.0259 | -0.3681 | -1.6451 | 1.3213 | 0.8289 | 0.9122 | 0 |
| 2, $-20$ | equations | 0.3866 | 0.8062 | 1.3480 | 0.6078 | 0.8396 | 0.9547 | |
| | torus | 0.3866 | 0.8061 | 1.3480 | 0.6077 | 0.8395 | 0.9547 | 1 |

- For $m=5$ the deviation falls from 3.1e-3 to 5e-4 of the largest value at $R_0=400a$. It is the curvature of the torus.
- For $m=2$ the axisymmetric state is a saddle point: one tearing mode is unstable at fixed boundary.
- Finite amplitude, $m=5$, $R_0=400a$, edge displaced by $10^{-4}a$: $-1.644$ at $s=0.43$ against $-1.650$ of the linear equations with harmonics
  up to $2(m,N)$, but $-0.66$ with the first alone. Without the second harmonic the surfaces cannot follow the displacement to
  second order, and this costs more than the weak field-line bending beside the resonance.

The unstable $m=2$ case relaxes into a state with an island.

**Islands of given width.** The island grows with the region without a maximum, so the relaxed state does not select its width. The
[currents of the saturated island](resonance-range.md#saturated-island) do. `nested_islands` puts a region at every resonance with such an
island into a solved nested state and changes the widths of the regions until the islands have those of `saturated_islands`. The full width in
$\rho$ follows from the harmonic $h=|\langle b^\rho e^{-i(m\vartheta+n\zeta)}\rangle|$ of the flux density $b^i=\sqrt gB^i$ in the middle of
the region, in the straight angle $\vartheta$ of the nested state and with the shear in the region, $x$ the coordinate across it:

$$W=\frac4{|\Phi'|/2\pi}\sqrt{\frac{2h}{m\,\iota_a}},\qquad
\iota_a=\frac{\big|\big\langle\partial_x(b^\theta+\tfrac nm\,b^\zeta)\big\rangle\big|}{\langle(b^\zeta)^2/(\partial_\theta\vartheta)^2\rangle_\vartheta}. \tag{9.8}$$

- **Shear.** The helicity is fixed. Faces displaced by $\pm\epsilon$ half widths of the region towards an island lower $\iota_a$ by
  $1+\tfrac32\epsilon^2$, 30 % in the test below. With the shear of the nested state (9.8) gives 0.20 for an island of 0.24.
- **Test `nested_islands`**, the pinch above, island of 0.2: the separatrix of the helical flux in the region has the width (9.8) within 3 %. This is
  the change of the shear across the island.
- **Pinch**, mode (2, 1), two harmonics:

| Island in $\rho$ | 0.10 | 0.20 | 0.30 | 0.39 | 0.46 |
|---|---|---|---|---|---|
| region in $\rho$ | 0.074 | 0.126 | 0.179 | 0.227 | 0.266 |

- The width at saturation is 0.39, range 0.36 to 0.46. It is more than twice the widths that simulations of cylinders confirm.
- **Tokamak**, $R_0=3a$, mode (2, 1): the island of 0.229 needs a region of 0.184 with the toroidal harmonics n = 0 to 2, but of 0.28 with n = 0
  and 1. As in the pinch the second harmonic is needed.
- The displacement beside the region still grows with the harmonics, by a factor 1.8 from two to three in the pinch at a region of 0.32.
- **No thin (1, 1) island.** The same pinch with $q=1$ at $s=1/2$, $q(0)=0.83$, no pressure: with regions of 0.32 and 0.20 in $\rho$ (four harmonics) the
  island is 0.77 and 0.48 wide, more than the region. Below 0.2 the two faces touch and no state is found, for islands of 0.1 to 0.4 and two or
  four harmonics. The mode $m=1$ shifts the core as a whole. A relaxed region that contains
  the axis is not built.
- Limits: those of the relaxed region, prescribed $\iota$ and no overlap of regions. Each island takes 2 to 4 solutions of the equilibrium.

### Free boundary

`equilibrium_nested_free-boundary-sheet`: tokamak with 50 kA and coils, $p$ from 600 Pa to zero with a step of $-300$ Pa at $s=1/2$, against
a ramp of width 0.02 in $s$ without interface (60 elements). The axis agrees to 0.04 mm and the edge $\iota$ to 4.5e-5. Ramps of width
0.1, 0.05 and 0.02 put the axis 0.28, 0.06 and 0.04 mm inside that of the step.

### Tokamak, finite amplitude and grading without a sheet

$\langle|\Delta\xi|\rangle$ is the mean over $0.03<s<0.97$, relative to the displacement of the edge.

- Tokamak of elongation 1.5, aspect ratio 3, $n=2$, edge displaced with $m=3,4,5$, sheets at $\iota=2/3,1/2,2/5$ and smooth $\iota$:
  $\langle|\Delta\xi|\rangle$ to GPEC is 8.1e-3 without halvings, 2.8e-3 with two and 6.6e-4 with six, with 14 poloidal harmonics.
- The same graded elements without the sheet leave 2 to 6 times the error at smooth $\iota$. With the jump $\Delta\iota=10^{-2}$ in the
  pinch they leave 60 to 110 times the error (2.4e-2 against 2.3e-4 with two halvings).
- Finite displacement of the pinch edge by up to 0.03 $a$ at smooth $\iota$: the state with sheets has a lower energy than every grid
  without them, and the jump of the displacement becomes a layer that widens with the amplitude.
- Free edge with window coils and prescribed current: the rms difference from GPEC over $m=-16\dots20$ is 15 % with sheets and 38 %
  without. GPEC changes by 8 % between two grids. The edge is close to an $m=6$ external kink, which amplifies all errors.

### Steps

CS1 is done, of CS2 the linear case A3 at both jumps and part of the nonlinear cases, of CS4 and CS5 the first tokamak. Each step starts when the gate of the previous one has passed. CS0 and CS3 run in parallel to the others, CS0 up to the gate
of CS2. Cases A to T are listed below. Deviations are at most 1 %
with both error bands below 1 % ([rule](error-control-strategy.md#comparison-of-two-results)).

| Step | Content | Gate |
|---|---|---|
| CS0 | MRxMHD for the comparison of the four solvers: `milca_mrxmhd` with constraint (d) helicity, (b) $\iota$ on both sides of an interface, and (c) with current. Today it takes (a), and (c) without current. SPEC in torus and cylinder with (d), documented there as unfinished | unperturbed A3 in SPEC, SPECTRE and MILCA for every constraint. $\mu$, $\iota$ and fluxes agree with the equation of the pinch |
| CS1 | interfaces (9.2) in the fixed-boundary solver with prescribed $\iota$: knots, $\lambda$ per region, one-sided $\iota$ and $p$, readback of $K=n\times[\![B]\!]/\mu_0$ | A1, A2. Without a jump and a perturbation the state is unchanged |
| CS2 | resonant boundary perturbation in the straight limit, linear by the Hessian and nonlinear | A3 to A7, the [published case](#published-case-of-lazerson-et-al) and the [four solvers](#comparison-of-spec-spectre-mrxmhd-and-the-spline-fourier-map) on A3, A5, A7. Field converges at order $p_s$ instead of 1/2 |
| CS3 | GPEC-like sheet in the linear 3D solver (`ideal_flux`): resonant displacement free to jump at $\iota=n/m$ | A4, and A3 with a jump of $\iota$. The two approach each other at rate $O(\Delta\iota)$ |
| CS4 | tokamak at fixed edge displacement taken from `gs_response_3d`, one rational, then all of them | T1 to T3, every row of the table of observables marked CS4 |
| CS5 | free boundary with coils, then prescribed current, where $\rho_*$ moves with $\iota$ | T1 to T3 with coils, rows marked CS5. The window coil above agrees in $(4,-1)$ and $(5,-1)$ |
| CS6 | several harmonics at finite amplitude | A8. Sheet at the sum harmonic $\propto\varepsilon^2$, its interface restores the order of convergence |
| CS7 | stellarator: rotating ellipse with one low-order rational, then the window-coil case with pressure | against CS3 and against SPEC, SPECTRE and `milca_mrxmhd` with an ideal interface at $\rho_*$ and an increasing number of regions |

CS1, CS2 and CS4 are the shortest way to a tokamak with resonant perturbations.

### Analytic and semi-analytic cases

| Case | Problem | Reference |
|---|---|---|
| A1 | axisymmetric jump of $\iota$ and $p$, no perturbation, $R_0/a\to\infty$ | radial force balance of the screw pinch with $[\![p+B^2/2\mu_0]\!]=0$, an ordinary differential equation |
| A2 | the same at finite $R_0/a$ | $\nabla p=j\times B$ on both sides, from the field of the solution by differences, and $[\![p+B^2/2\mu_0]\!]=0$ at every angle |
| A3 | $(2,1)$ perturbation of a pinch without pressure, $\iota=0.6-0.2s\pm\Delta\iota/2$, $a=1$ m, amplitude $10^{-4}a$, the case of [Lazerson et al. 2016](https://doi.org/10.1063/1.4939881) with a jump $\Delta\iota=10^{-2}$ and $1.4\cdot10^{-3}$ | Newcomb's equation, integrated by separate code that first reproduces the Bessel solution of §5.2. That one has an inner wall, which the toroidal solver cannot have |
| A4 | A3 with $\Delta\iota\to0$ | Newcomb's equation outside the resonance with zero normal field there: no perturbation inside, step of $\xi$, sheet current |
| A5 | A3 with $p'\ne0$ below Suydam's limit | Newcomb's equation with pressure, amplification of $\xi_s$. $p=p_0(1-r^2/a^2)^2$, $\beta$ from 0 to 1.1 % at $\Delta\iota=1.4\cdot10^{-3}$ as in [Loizu et al. 2016, Fig. 6](https://doi.org/10.1063/1.4944818) |
| A6 | non-resonant $(2,-1)$ perturbation of A3 | Newcomb's equation, full order of convergence without an interface |
| A7 | A3 at finite amplitude, above and below (9.3) | helical pinch of `sheet_slab_map`, extended to these profiles, with its inner wall moved to the axis. At $\Delta\iota=0$ the exponent 2/3 of the slab |
| A8 | pinch of A3 with $\iota=0.6-0.3s$, perturbations $(2,1)$ at $s=1/3$ and $(3,1)$ at $s=8/9$, sum harmonic $(5,2)$ at $s=2/3$ | second-order perturbation of the pinch away from the sheets. Helical solvers do not hold two helicities |

In A1 and A3 to A8 the torus has $N$ field periods and $R_0=Na$, $N=100$. One period stands for a cylinder of length
$2\pi a$. $\iota$ and $n$ count per period, $\iota$ of the whole torus is $N$ times larger. The error of the approximation
is measured with $N=25$, 50, 100 at $R_0/(Na)=1$.

### Published case of Lazerson et al.

[Lazerson et al. 2016](https://doi.org/10.1063/1.4939881) compute A3 with VMEC and continuous $\iota$. Input: $R_0=100$ m,
$a=1$ m, 100 field periods, $p=0$, toroidal flux 6.28 Wb, $m\le9$, $|n|\le3$, $\delta=10^{-4}$ m, and at the boundary

$$R=R_0+a\cos\theta+\tfrac\delta2\big[\cos(3\theta-N\varphi)+\cos(\theta-N\varphi)\big],\quad
Z=a\sin\theta+\tfrac\delta2\big[\sin(3\theta-N\varphi)-\sin(\theta-N\varphi)\big]. \tag{9.8}$$

| Published result | Runs here |
|---|---|
| $\xi_{21}(\rho)$ at 64 to 2048 surfaces (Fig. 2) steepens at $s=1/2$ up to the finest grid. Mean relative difference to 2048 surfaces falls with exponent $-1.8$ (Fig. 3) | VMEC++ and spline-Fourier map with continuous $\iota$ on the same grids. The published curves, digitised, within reading accuracy |
| non-resonant boundary, $n\to-n$: exponent $-2.2$, difference three orders of magnitude smaller | same runs, A6 |
| Newcomb's solution fitted to VMEC: $\Delta\iota$ from 0.13 at 64 to 0.012 at 2048 surfaces (Fig. 5) | same fit. The jump falls with the grid, so it belongs to the discretisation |
| $\iota$ slope from $-0.2$ to $-0.9$ at $\iota(1/2)=1/2$, 512 surfaces (Fig. 4) | same scan, continuous and with a jump |
| no run with a prescribed jump | A3 with the four solvers below and Newcomb's equation |

(9.3) gives $\Delta\iota_\mathrm{min}\approx4\cdot10^{-5}$, as in the text of the paper. The caption of its Fig. 4 gives
$4\cdot10^{-4}$. The finest VMEC run corresponds to a jump 300 times $\Delta\iota_\mathrm{min}$.

### Comparison of SPEC, SPECTRE, MRxMHD and the spline-Fourier map

SPEC, SPECTRE and `milca_mrxmhd` relax the field in $N_V$ regions between ideal interfaces, one of them at $\rho_*$. The
spline-Fourier map is ideal everywhere. They describe the same state for $N_V\to\infty$. The regions get their fluxes, $\mu$, helicity,
pressure and $\iota$ on both sides of each interface from one integration of the unperturbed state, so all codes start
from the same numbers.

| Solver | Geometry | Constraints per region ([letters](equilibrium-mrxmhd.md)) | Refinement |
|---|---|---|---|
| SPEC | cylinder, torus | (a), (b), (c), (d) after CS0 | $N_V$, radial and Fourier modes |
| SPECTRE | cylinder, torus | (a) to (d) | $N_V$, radial and Fourier modes |
| `milca_mrxmhd` | torus | (a), (b) to (d) after CS0 | $N_V$, elements and Fourier modes |
| spline-Fourier map | torus | $\iota(s)$ and fluxes on every surface | elements and Fourier modes |

A3 runs in the torus with all four and in the cylinder with SPEC and SPECTRE, which separates the error of
the aspect ratio from that of the code.

| Case | Jump and amplitude | Constraint of the three region codes |
|---|---|---|
| A3 | $\Delta\iota=10^{-2}$ and $1.4\cdot10^{-3}$, $\delta=10^{-4}a$ | (a), (b) and (d). They agree to first order, because one harmonic changes $\mu$ and $\iota$ of the pinch only at second order |
| A5 | $\Delta\iota=1.4\cdot10^{-3}$, $\beta$ up to 1.1 % | (d) |
| A7 | $\Delta\iota=10^{-2}$, $\delta$ from $10^{-4}a$ until (9.3) is violated, then beyond it | (d). Newton starts from the solution at the next smaller $\delta$ |
| A7 | $\Delta\iota=0$ | (d). SPEC reaches this state only with the helicity prescribed instead of $\iota$ and a careful start ([erratum 2022](https://doi.org/10.1063/5.0095548)) |
| T1, fixed edge | (2,1) displacement of the edge from `gs_response_3d` | (d) |
| rotating ellipse (CS7) | one low-order rational | (d) |

$N_V=8$, 16, 32, 64, 128, uniform in the first series and halved towards $\rho_*$ in the second. In the slab this gave
errors $N_V^{-1.5}$ in the field at the sheet and, for the uniform series, $N_V^{-3}$ in the surfaces
([Huang et al. 2022](https://doi.org/10.1063/5.0067898)).

| Compared quantity | Gate |
|---|---|
| $\xi_{mn}$ of the interfaces at equal toroidal flux, $\xi_s$ | 1 % between any two codes and against the reference of the case, each extrapolated in its own refinement with an error band below 1 % |
| sheet current $K=n\times[\![B]\!]/\mu_0$ at $\rho_*$, amplitude and phase | same |
| $\iota$ on both sides of $\rho_*$ and between the interfaces, islands left in the regions | $\iota$ as prescribed. Island width falls with $N_V$ |
| energy change $W(\delta)-W(0)$ | 1 %, same extrapolation |
| $[\![p+B^2/2\mu_0]\!]$ | reported relative to $B^2/2\mu_0$, below the discretisation error |
| wall time, cores and memory at 1 % error in $\xi_s$ and $K$ | reported, same node and thread count |

A code that finds no solution is listed with its last converged $\delta$, $\Delta\iota$ and $N_V$. Inputs, scripts and results go to
`benchmarks/current-sheets`. Runs go to the cluster.

### Comparison with GPEC and the axisymmetric response solver

| Case | Equilibrium | Codes |
|---|---|---|
| T1 | circular, $R_0/a=10$: `shield_torus_a10` and GPEC's `a10_ideal_example` | `gs_response_3d`, GPEC, MARS-F where available |
| T2 | shaped Solov'ev, several rationals: GPEC's `solovev_ideal_example` | `gs_response_3d`, GPEC, MEPHIT |
| T3 | synthetic DIII-D-like H-mode, cut inside the separatrix: GPEC's `DIIID_ideal_example` | `gs_response_3d`, GPEC |

All codes read the same G-EQDSK file, for T2 written from the analytic solution, cut at the same flux. The nested
solver first reproduces its flux surfaces and $q$, and that error is reported beside the response. Its $q$ has the gaps $\Delta\iota$, so its results are extrapolated to
$\Delta\iota\to0$. `gs_response_3d` is qualified against GPEC on each case first.

| Observable | `gs_response_3d` | GPEC | Nested solver |
|---|---|---|---|
| vacuum spectrum of the coils on flux surfaces | yes | yes | CS5 |
| $\xi_n$ and $\delta B_n$, amplitude and phase per $(m,n)$ and radius, PEST and Hamada angles | yes | yes | CS4 |
| resonant sheet current, shielding field (GPEC's `singcur`, `singflx`) at equal `sing_spot` | `sheet`, `frobenius` | yes | CS4 |
| $\delta\lvert B\rvert$ along the displacement, $\kappa\cdot\xi$ for the torque by non-ambipolar transport | yes | yes | CS4 |
| displacement of the edge, field at sensors outside | field | yes | CS5 |
| energy $\delta W$ of the least stable mode, amplification towards the limit without a wall | no | DCON | CS5, inertia and eigenvalues of the Hessian |
| response matrix from external to total field at the edge, coupling to the resonant fields, dominant mode | by columns | yes | CS5, one solve per column with one factorisation |
| finite amplitude, coupling of toroidal harmonics | no | no | CS6, checked by A7, A8 and quadratic departure from the linear result |
| $\Delta'$, resistive, kinetic and reconnected layers | yes | resistive | outside ideal nested surfaces. The [layer models](response-unified.md) take the outer field |

T1 runs in the nightly tests with stored reference values and their provenance. T2 and T3 are benchmark directories.
