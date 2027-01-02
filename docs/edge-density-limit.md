# Edge thermal density limit as a radiative fold

**Question:** For prescribed current density, edge heat transport, impurity
radiation and heating, at what **local edge electron density** does the hot
steady electron-temperature branch disappear?

The model is a 0D edge-shell energy balance. It does **not** derive a universal
Greenwald coefficient and does not predict disruptions. The
empirical Greenwald line-averaged density is reported as a **separate
reference quantity**, not substituted for the model's local-edge threshold.
The same turning point with full profiles: [density limit from the profiles](density-limit.md).

## Governing equation and units

At fixed edge density `n` and local current density `j_parallel`, write
the electron energy-balance residual in W/m³:

```math
C_e \dot T_e = F(T_e,n)
= P_{\rm ext} + \eta_{\parallel}(T_e)j_{\parallel}^2
- \frac{3}{2} n e\,\frac{\chi_e}{\delta^2}(T_e-T_{\rm sink})
- n^2\left[f_Z L_Z(T_e)+L_{\rm D,ff}(T_e)\right].
```

Here `T_e` and `T_sink` are in **eV**, `e` converts eV to joules,
`chi_e` is a constant prescribed electron heat diffusivity (m²/s),
`delta` is the shell's transport length (m), `P_ext` is deposition in
the shell (W/m³), and `f_Z=n_Z/n_e` is a constant trace-impurity fraction.
The coefficient `C_e>0` is an effective electron heat capacity. Its value does
not affect the steady fold or the sign of linear thermal growth.

The resistivity is the Spitzer-like closure

```math
\eta_\parallel = 5.22\times 10^{-5}
\frac{F(Z_{\rm eff})\ln\Lambda}{T_e^{3/2}}\quad[\Omega\,\mathrm{m}],\qquad
F(Z)=\frac{Z}{0.51}\left(0.29+\frac{0.457}{1.077+Z}\right),
```

and the free-free cooling rate is

```math
L_{\rm D,ff} = 5.35\times 10^{-37}Z_{\rm eff}
\sqrt{T_e[\mathrm{keV}]}\quad[\mathrm{W\,m^3}].
```

Impurity radiation is a smooth, tunable **surrogate**, not an atomic-physics
calculation:

```math
L_Z(T) = L_{\rm peak}\,
\frac{(a+b)(T/T_p)^a}{b+a(T/T_p)^{a+b}}.
```

This has peak exactly `L_peak` at `T_p` and low/high-temperature
asymptotic slopes `a` and `-b`. These values **must be fitted to
declared atomic cooling-rate measurements or tables** for predictive use.
The defaults are a synthetic carbon-like illustration, not a physical fit.
Uncertainties in emissivities, charge-state balance and radial transport
dominate the numerical error.

## Density threshold

Let `Q(T)=P_ext+eta(T) j^2`, `D(T)=(3/2)e chi_e (T-T_sink)/delta²`,
and `L(T)=f_Z L_Z(T)+L_D,ff(T)`. The steady equation is

```math
Q(T)-nD(T)-n^2L(T)=0.
```

Solving this quadratic without subtractive cancellation gives

```math
n_{\rm eq}(T) = \frac{2Q(T)}{D(T)+\sqrt{D(T)^2+4L(T)Q(T)}}.
```

A fixed-density electron-temperature perturbation is locally stable if
`F_T(T,n_eq)<0`. The solver tracks the **hot stable branch toward lower
temperature** and detects its first fold `F_T=0` by log-temperature
bracketing and bisection. The threshold is `n_eq(T_fold)`, in m⁻³.

No hot stable branch, invalid input, and no detected fold on the requested
temperature interval have distinct statuses. **No fold does not mean an
infinite density limit**. A fold is a local thermal instability of the
selected energy-balance model, not by itself a terminal tokamak disruption.
Current redistribution, magnetic islands, particle transport, atomic-rate
non-equilibrium, neutrals, H-mode physics, profile evolution and MHD modes
are outside the model.

For comparison only,

```math
n_{\rm GW} = 10^{20}\frac{I_p[\mathrm{MA}]}{\pi a^2[\mathrm m^2]}
\quad[\mathrm{m^{-3}}]
```

is the **empirical line-averaged** Greenwald reference for a circular plasma.
`n_edge` and `n_GW` are different observables, and converting edge density to
line-averaged density needs a separately specified density profile. The
`j_parallel` of the Ohmic term is a **local** current density, not
automatically `I_p/(pi*a²)`. The predicted threshold need not follow the
empirical Greenwald scaling in power, impurity fraction or transport length.

## Illustrative input

```text
I_p=1.0 MA, a=1 m, j_parallel=I_p/(pi a²) (uniform-current assumption)
P_ext=3e5 W/m³, chi_e=1 m²/s, delta=0.1 m, T_sink=2 eV
Z_eff=1, lnLambda=15, f_Z=0.005
synthetic L_peak=1e-31 W m³, T_peak=15 eV, a=2, b=1
scan 5...800 eV
```

This is not a device prediction, and the radiative coefficients and transport
inputs are illustrative. The solver has constant storage, no I/O and a
`bind(C)` interface whose 14-input ABI is documented in the source.

## Checks

- The equilibrium density satisfies the independent balance on substitution.
- `F_T=0` holds at the fold, and the hot branch loses stability across it.
- Threshold variation with power, impurity fraction and transport length.

## Public sources

- [NRL/Spitzer resistivity](https://www-internal.psfc.mit.edu/research/MFEFormulary/files/MFEFormulary.pdf),
  and F. F. Chen, *Introduction to Plasma Physics and Controlled Fusion*.
- Q. Teng, D. P. Brennan, L. Delgado-Aparicio, D. A. Gates et al.,
  [*A predictive model for the tokamak density limit*](https://collaborate.princeton.edu/en/publications/a-predictive-model-for-the-tokamak-density-limit/),
  Nuclear Fusion **56** (2016), radiative thermo-resistive mechanism.
- A. D. Maris et al., [*Correlation of the L-mode density limit with edge collisionality*](https://doi.org/10.1088/1741-4326/ad90f0),
  Nuclear Fusion **65** (2025): Greenwald does not fully predict all regimes.
- [Tokamak density limit review](https://link.springer.com/article/10.1007/s41614-024-00178-z)
  on heating, radiation and thermal collapse.
