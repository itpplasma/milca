# Current driven by electron cyclotron waves

Which current does an absorbed beam drive in a tokamak or stellarator, and on which flux surfaces? `ec_heating` with `effective_charge` adds it to the
[absorbed power](electron-cyclotron-waves.md) of one pass, or to that of the [Bernstein wave](cyclotron-wave-conversion.md).

## Equations

Momentum $p$ in units of $mc$, $\gamma^2 = 1 + p^2$, $\xi = p_\parallel/p$, $\theta = T_e/mc^2$, $b = B/B_{max}$ on the flux surface,
$\lambda = (1-\xi^2)/b$, $\sigma$ the sign of $p_\parallel$, $F = e^{-\gamma/\theta}$ and $\langle\cdot\rangle$ the average over the volume between neighbouring surfaces.
Electrons with $\lambda > 1$ are trapped.

**Response.** The current that an electron leaves behind until collisions have stopped it is $g$. $g$ solves the adjoint of the linear relativistic collision operator $C$ [1, 2].
With few collisions per bounce it is constant along the field, odd in $\sigma$ and zero for trapped electrons, and

$$\Big\langle\frac{b}{|\xi|}\,C(gF)\Big\rangle = -\nu_0\,\sigma\,\frac p\gamma\,\langle b^2\rangle\,F,\qquad
\nu_0 = \frac{n_ee^4\ln\Lambda}{4\pi\varepsilon_0^2m^2c^3}. \tag{C1}$$

$C$ holds diffusion in energy and pitch on Maxwellian electrons, pitch-angle scattering on ions of the charge $Z$ and what the other electrons take up, from the
Beliaev-Budker kernel in the Legendre degrees 1, 3 and 5. The solution is

$$g = \sigma\sum_{k=1}^5H^{2k-1}(\lambda)\,K_k(p),\qquad H = \int_\lambda^1\frac{d\lambda'}{2\langle\sqrt{1-\lambda'b}\rangle}, \tag{C2}$$

$K_k$ splines of order 5 on 24 elements up to a kinetic energy of 45 $T_e$. $C$ is self-adjoint, so the matrix is symmetric and positive.

**Kick.** At the harmonic $n$ an electron that takes the energy $d\gamma$ gains $du_\parallel = N_\parallel d\gamma$ and $u_\perp du_\perp = nY\,d\gamma$. With the power $w$ that each resonant electron
takes from the field $E$ of the hot wave, $w\propto|E\cdot\Pi|^2F$ with $\Pi$ of [(W5)](electron-cyclotron-waves.md),

$$\Big\langle\frac{dg}{d\gamma}\Big\rangle_w = \frac{\int w\,(N_\parallel\partial_{u_\parallel} + nYu_\perp^{-1}\partial_{u_\perp})\,g}{\int w},\qquad
\langle j_\parallel b\rangle = -\frac{e}{mc\nu_0}\Big\langle\frac{dg}{d\gamma}\Big\rangle_wP, \tag{C3}$$

with the absorbed power density $P$. The derivatives along the path are exact. The integral is split where the electrons become trapped.
For the Bernstein wave $E\parallel N$ and $w\,du_\parallel\propto\gamma^2J_n^2(N_\perp u_\perp/Y)\,e^{-\gamma/\theta}du_\parallel$ for $n=-1$ to 4, the weights of its damping.

**Current of a shell.** Without sources $j_\parallel/B$ relaxes to a constant on the surface, and with the toroidal flux $\Phi$

$$dI = \frac{\langle j_\parallel B\rangle}{\langle B^2\rangle}\,d\Phi. \tag{C4}$$

$I$ is the current through a poloidal section, positive along increasing toroidal angle. It has one value per shell, as the power.

## Limits and balances

`test_current_drive`, `ec_waves_kick` and `model_pairs_resistance`:

| Check | Result | Deviation |
|---|---|---|
| conductivity of a uniform field, $\theta = 0.01$ to 1, $Z = 1$, 2, 10 | table of Braams and Karney [3] | 3e-6 up to 25 keV, 2e-5 above with 48 elements |
| momentum of a kick | arrives at the ions | 3e-8 |
| conductivity with trapped electrons, two fields with one and several wells | finite elements in momentum and pitch of the [runaway solver](runaway-kinetics.md), degree 1 in both | 3e-4 |
| $g$ of single electrons, 2 to 6 thermal momenta | the same finite elements | 1e-3 |
| conductivity, trapped fraction 0.25, 0.46, 0.75 | collision operator of the drift-kinetic solver, degrees 1 to 11 in both | 1.3e-4, 2.1e-4, 3.3e-4 |
| the same with degrees 1, 3 and 5 as in the program | | 1.0e-3, 0.6e-3, 1.2e-3 |
| kick of both modes at 0.5 keV | response $g = u_\parallel$ gives $N_\parallel$, resonance with few electrons | 1e-9, 1e-3 |
| current per unit kick in a torus with a helical axis, both signs of the field | flux, volume and field of the torus in closed form, collision frequency from the radius of the electron | 3e-8 |
| kick of the Bernstein wave, $\lvert N_\parallel\rvert=0.35$ to 1.2, 1 to 5 keV | sum over momentum and pitch with a resonance of finite width | 2e-5 to 2e-4 |
| shells | add up to the current | rounding |

## Errors

| Error | Size | Origin |
|---|---|---|
| beam | 0.1 to 1 %, in the output | one ring of rays less, wider tolerance |
| input | in the output | the program runs again with each input changed by its error |
| splines and powers of $H$ | 1e-5 in the conductivity, below 3e-3 in $g$ and its derivatives | 36 elements and 7 powers |
| Legendre degrees above 5 | 1e-3 in the conductivity. Degree 1 alone changes the current at $\rho = 0.65$ in ITER by 2 % | 1 to 6 degrees |
| absorption rate | [up to 10 % at 20 keV](electron-cyclotron-waves.md#errors), shifts the place of absorption | |
| Coulomb logarithm | $I\propto1/\ln\Lambda$, 2 % between the formulas of two codes | |

No derivative of the current is available. The program differentiates by repeated runs. The equation itself is smooth and its matrix symmetric, so one solve would give them.

One surface takes 0.07 s on one core. The [example](../examples/heating/tokamak_current.nml) solves 24 surfaces six times for the input errors and takes 1.7 s on eight cores, against 0.14 s without the current.

## Comparison with other codes

[Script, settings and commits](../benchmarks/electron-cyclotron-waves/README.md#driven-current). ITER, O mode at 170 GHz, files of the benchmark of Prater et al. [4], full absorption, kA/MW:

| Code | Centre, $\rho = 0.1$ | $q = 3/2$, $\rho = 0.65$ |
|---|---|---|
| MILCA, one ray | 24.07 | 8.86 |
| CQL3D, Fokker-Planck [4] | 24.0 | 8.82, from the profile 8.92 |
| GENRAY, adjoint, Coulomb logarithm of MILCA | 25.26 | 8.49 |
| GENRAY, Lin-Liu with conserved momentum, the same | 24.95 | 9.03 |
| GENRAY, Lin-Liu without, the same | 12.70 | 8.78 |
| CQL3D without conserved momentum [4] | 15.7 | |
| TORAY-GA [4] | 10.1 to 11.6 | 7.5 to 8.5 |
| other codes [4] | | 7.8 to 10.9 |

- $g$ of GENRAY's adjoint solver, a different code for the same equation, agrees with MILCA within 0.4 % in the centre and 0.3 % at $q = 3/2$, from 1 to 6 thermal momenta and up to three quarters of the
  way to perpendicular.
- The currents differ by 5 % in the centre and 4 % at $q = 3/2$, with opposite signs. Power at the second harmonic, which MILCA counts with its opposite current, is 1 % of the first. The cause of
  the rest is not known: undecided.
- In the centre, where few electrons are trapped, collisions that do not conserve the momentum of the electrons lower the current by a third to a half.
- Bernstein wave in an analytic tokamak with R = 1 m, 18 GHz, $Z=1$, kA per absorbed MW at three pairs of angles ([script](../benchmarks/electron-cyclotron-waves/README.md#current-of-the-bernstein-wave)): MILCA -229, -212 and -237,
  GENRAY's adjoint solver at equal Coulomb logarithm -242, -220 and -246. The places differ by up to 0.008 in $\rho$ and the last $N_\parallel$ by 0.02. 4 to 5 % remain: undecided.
- The Coulomb logarithm of the CQL3D runs is not stated in [4], so the agreement within 0.7 % may be partly chance. The authors give 5 % as the spread of the best models
  at $q = 3/2$.

## Range of validity

| Assumption | Fails |
|---|---|
| few collisions per bounce | edge, where electrons collide before they bounce and trapping no longer takes its full share |
| linear response | power density above $0.5\,(n_e/10^{19}\,\mathrm{m^{-3}})^2$ MW/m³ [4] |
| $g$ of a closed surface | electrons of stellarators that drift off the surface while trapped |
| one pass | the program refuses more |

The loop voltage and the bootstrap current are separate. The time until the current has diffused is not part of the calculation.

## Open points

- Finite collision frequency.
- Measured driven currents.
- Several passes.
- The remaining 3 to 5 % to GENRAY.

## References

1. T. M. Antonsen and K. R. Chu, Physics of Fluids 25 (1982) 1295, [doi](https://doi.org/10.1063/1.863883), cited by 2
2. C. F. F. Karney and N. J. Fisch, Physics of Fluids 28 (1985) 116, [arXiv:physics/0501066](https://arxiv.org/abs/physics/0501066)
3. B. J. Braams and C. F. F. Karney, Physics of Fluids B 1 (1989) 1355, [arXiv:plasm-ph/9502001](https://arxiv.org/abs/plasm-ph/9502001)
4. R. Prater et al., Nuclear Fusion 48 (2008) 035006, [doi](https://doi.org/10.1088/0029-5515/48/3/035006)
