# Drift-wave turbulence: spectra and transport coefficients

## Consumer

Models of the plasma response to a resonant magnetic perturbation resolve a
thin layer around a rational surface. Inside that layer the perturbed electron
motion along the field competes with cross-field transport supplied by
turbulence, which present layer models take as a hand-chosen constant
diffusivity or viscosity. The layer model needs, at the parameters of one
rational surface,

- the fluctuation spectrum \(S(k_x,k_y,\omega)\) of the electrostatic
  potential (later also of the parallel vector potential), with the cross
  spectra that fix the fluxes
- correlation times and lengths, since a layer narrower than a correlation
  length, or a response faster than a correlation time, does not see a
  diffusion
- particle, heat and momentum fluxes and the derived diffusivities, each with
  a statistical standard error
- the same quantities from a cheap quasilinear rule calibrated against the
  nonlinear runs where both apply.

Spectra are given in the frame without mean \(E\times B\) flow. The consumer
applies the Doppler shift \(\omega+k_yV_E\). The closure contract is that of
[transport-multiscale.md](transport-multiscale.md).

## Model ladder

| Stage | Model | Geometry | Role |
|---|---|---|---|
| L | local linear roots of the fluid models below | one wave vector | linear oracle, quasilinear rule |
| HW | Hasegawa--Wakatani, original and modified | doubly periodic \((x,y)\) | verification of bracket, ledger, statistics and output, calibration case |
| DA | electromagnetic drift-Alfvén, isothermal electrons, gyrofluid ions | homogeneous \(k_\parallel\), then sheared slab \(k_\parallel=k_yx/L_s\) | first model with electron inertia, \(A_\parallel\) and magnetic shear |
| K | kinetic local dispersion (gyrokinetic ions, drift-kinetic electrons) | one wave vector | quasilinear provider where no collisional fluid closure holds |

The linear spectrum precedes the nonlinear run. Stage K derives its model and
ledger before code.

## Regime

The Hasegawa--Wakatani model describes resistive drift waves with a single
constant parallel wave number. Its control parameter is the adiabaticity
\(\alpha\) divided by the drive \(\kappa\), and it is strongly turbulent for
\(\alpha/\kappa\) of order one. At the top of an H-mode pedestal the electrons
are nearly collisionless, \(\alpha/\kappa\gg1\), the electron skin depth is
comparable to \(\rho_s\) and \(\nu_{*e}<1\). There the parallel electron
response is inductive and inertial, not resistive, and trapped electrons are
not detrapped by collisions. Stage HW is therefore a verification and
calibration case, not a predictor of pedestal-top transport. Stage DA contains
the electromagnetic and inertial response but no trapped particles, curvature,
temperature-gradient dynamics or microtearing. Every output names its model
and carries the claim label `candidate`.

## Stage HW: equations and ledger

Normalisation of Numata, Ball and Dewar, Phys. Plasmas 14, 102312 (2007):
lengths in \(\rho_s=c_s/\Omega_i\), time in \(1/\Omega_i\),
\(\phi=e\varphi/T_e\), \(n=n_1/n_0\), vorticity \(\zeta=\nabla^2\phi\),
\(\{a,b\}=\partial_xa\,\partial_yb-\partial_ya\,\partial_xb\),

\[
\partial_t\zeta+\{\phi,\zeta\}=\alpha(\phi-n)-D(-\nabla^2)^p\zeta,\qquad
\partial_tn+\{\phi,n\}=\alpha(\phi-n)-\kappa\,\partial_y\phi-D(-\nabla^2)^pn .
\]

Here \(\kappa=-\mathrm d\ln n_0/\mathrm dx=\rho_s/L_n\), so a positive flux
\(\Gamma_n\) runs down the gradient. Numata et al. use \(p=2\). The modified
model applies the coupling \(\alpha(\phi-n)\) only to the non-zonal parts
(\(k_y\neq0\)). With \(n=\kappa n'\), \(\phi=\kappa\phi'\), \(t=t'/\kappa\)
the equations depend on \(\alpha/\kappa\) and \(D/\kappa\) alone. The
normalisation of Camargo, Biskamp and Scott, Phys. Plasmas 2, 48 (1995), is
the case \(\kappa=1\).

Energy and potential enstrophy per unit area, with \(\langle\cdot\rangle\) the
box average,

\[
E=\tfrac12\langle n^2+|\nabla\phi|^2\rangle,\qquad
W=\tfrac12\langle(n-\zeta)^2\rangle,
\]
\[
\dot E=\Gamma_n-D_\alpha-D_E,\qquad \dot W=\Gamma_n-D_W,\qquad
\Gamma_n=-\kappa\langle n\,\partial_y\phi\rangle,\qquad
D_\alpha=\alpha\langle(n-\phi)^2\rangle .
\]

\(D_E\) and \(D_W\) are the hyperviscous sinks. The discrete bracket satisfies
\(\langle f\{g,f\}\rangle=0\) after dealiasing, so both balances hold
discretely, and every run reports both balance residuals.

Linear modes \(\exp[i(k_xx+k_yy-\omega t)]\), \(k_y\ne0\), obey

\[
\mu^2+b\mu+ib\omega_*=0,\qquad \mu=-i\omega+Dk^{2p},\qquad
b=\alpha\frac{1+k^2}{k^2},\qquad \omega_*=\frac{k_y\kappa}{1+k^2},
\]

Eq. (8) of Numata et al. for \(p=2\). For \(D=0\) and \(\alpha\to\infty\),
\(\omega\to\omega_*+i\omega_*^2k^2/[\alpha(1+k^2)]\). The eigenvector is
\(n/\phi=1+k^2\mu/\alpha\).

## Stage L: fluid roots

`milca_drift_dispersion` provides, for one wave vector,

- `hw_linear_roots`: both Hasegawa--Wakatani roots in closed form, written so
  that the growth rate keeps its relative accuracy for \(\alpha\to\infty\),
  and `hw_linear_roots_jvp`, the tangent in \(\alpha,\kappa,D,k_x,k_y\)
- `drift_alfven_roots`: the three roots of the homogeneous drift-Alfvén
  dispersion relation of stage DA for cold ions without the sound wave,

  \[
  \omega^2\left[\hat\beta(\omega-k_y)+\hat\mu k^2\omega+iCk^2\right]
  =k_\parallel^2\left[(1+k^2)\omega-k_y\right],
  \]

  in the units of stage DA (lengths \(\rho_s\), time \(L_n/c_s\),
  parallel length \(L_\parallel\),
  \(\hat\beta=(\beta_e/2)(L_\parallel/L_n)^2\),
  \(\hat\mu=(m_e/m_i)(L_\parallel/L_n)^2\),
  \(C=0.51\,(\nu_eL_n/c_s)\hat\mu\)), with the residual of each root, and
  `drift_alfven_root_tangent`, the implicit-function tangent at a simple root.

Limits: for \(\hat\beta,\hat\mu\to0\) the cubic reduces to Hasegawa--Wakatani
with \(\alpha=k_\parallel^2/C\), \(\kappa=1\). For \(k_\parallel\to\infty\)
one root tends to the drift wave \(k_y/(1+k^2)\). For \(k_y=0\), \(C=0\) the
roots are \(0\) and the kinetic or inertial Alfvén wave
\(\pm k_\parallel[(1+k^2)/(\hat\beta+\hat\mu k^2)]^{1/2}\). The formulas are
leaves of `gen/gen_drift_fluid.f90`. The roots are checked against binary128
eigenvalues of the linearised equations and these limits.

## Periodic spectral grid

`milca_drift_spectral` holds a real field on a doubly periodic box by its
Fourier coefficients. Per direction the modes \(|m|\le(n-1)/3\) are retained,
which removes aliases of quadratic products. `drift_bracket` evaluates

\[
\{\phi,f\}=\tfrac13\left[\phi_xf_y-\phi_yf_x
+\partial_x(\phi f_y-\phi_yf)+\partial_y(\phi_xf-\phi f_x)\right],
\]

the average of the advective and the two conservative forms, with pointwise
products from the leaf `bracket_split_products`. Summation by parts of the
collocated derivative gives
\(\langle\{\phi,f\}\rangle=\langle f\{\phi,f\}\rangle=\langle\phi\{\phi,f\}\rangle=0\)
term by term. Under the box average the adjoint of the bilinear bracket in
\(f\) is \(g\mapsto-\{\phi,g\}\) and in \(\phi\) is \(g\mapsto\{f,g\}\). A
collocated advective bracket on untruncated fields violates the quadratic
invariant.

## Stage HW: time integration

`milca_hasegawa_wakatani` advances the coefficients of \(\zeta\) and \(n\). One
step is the Strang composition of the exact per-mode propagator
\(\exp[(M-\nu)\,\Delta t/2]\), the bracket terms over \(\Delta t\) with
third-order strong-stability-preserving Runge--Kutta, and the propagator
again. Coupling, drive and hyperviscosity thus carry no time-step error for a
single mode, and the scheme is second order for the coupled system. After
every step the mirror symmetry \(\hat f(-k)=\hat f(k)^*\) of both fields is
restored exactly, because rounding leaves a part of the opposite symmetry that
the linear instability amplifies to order one after about
\(37/\gamma_{\max}\). The propagator, \(M\) and the per-mode ledger terms are
leaves of `gen/gen_drift_fluid.f90`. `hw_ledger` returns \(E\), \(W\),
\(\Gamma_n\), \(D_\alpha\), \(D_E\), \(D_W\) and the zonal share of the kinetic
energy. `hw_rhs`, `hw_rhs_jvp` and `hw_rhs_vjp` give the right-hand side with
tangent and adjoint under the box average.

References: seeded eigenmodes of both roots in the hydrodynamic, intermediate
and adiabatic regimes, conservation of \(E\) and \(W\) for
\(\alpha=\kappa=D=0\) with third-order convergence of the drift, and closure
of both balances in a driven dissipative state with second-order convergence.

## Stage DA: equations and ledger

Units of stage L, with fluctuations \(\phi=e\varphi/T_e\) and \(n=n_1/n_0\)
times \(L_n/\rho_s\). Electrons are isothermal with inertia and
\(A_\parallel\). Ions are cold without parallel motion (no sound wave). With
\(\zeta=\nabla_\perp^2\phi\), \(J=-\nabla_\perp^2A\),
\(\nabla_\parallel f=\partial_zf-\hat\beta\{A,f\}\) and the drive \(\kappa\),

\[
\begin{aligned}
\partial_t\zeta+\{\phi,\zeta\}&=\nabla_\parallel J,\\
\partial_tn+\{\phi,n\}+\kappa\,\partial_y\phi&=\nabla_\parallel J,\\
\hat\beta\,\partial_tA+\hat\mu\,(\partial_t J+\{\phi,J\})
&=\nabla_\parallel(n-\phi)-\hat\beta\kappa\,\partial_yA-CJ .
\end{aligned}
\]

The term \(-\hat\beta\kappa\,\partial_yA=-\hat\beta\{A,n_0\}\) is the
background density gradient along the perturbed field line. For
\(\nabla_\parallel\to ik_\parallel\) these equations give the cubic of stage
L. The energy

\[
E=\tfrac12\langle n^2+|\nabla\phi|^2+\hat\beta|\nabla A|^2+\hat\mu J^2\rangle,
\qquad \dot E=\Gamma_n-C\langle J^2\rangle,\qquad
\Gamma_n=-\kappa\langle n\,\partial_y\phi\rangle,
\]

follows because \(\nabla_\parallel\) is antisymmetric under the average,
\(\langle\phi\{\phi,\zeta\}\rangle=\langle n\{\phi,n\}\rangle=\langle J\{\phi,J\}\rangle=0\)
and \(\langle J\,\partial_yA\rangle=0\). The potential enstrophy
\(W=\tfrac12\langle(n-\zeta)^2\rangle\) obeys \(\dot W=\Gamma_n\), since
\(\nabla_\parallel J\) cancels in \(n-\zeta\). Damping adds the sinks \(D_E\)
and \(D_W\).

**Homogeneous two-dimensional step.** One parallel wave number and no
magnetic shear: \(\phi,n\propto\cos k_\parallel z\) and
\(A,J\propto\sin k_\parallel z\), with products truncated to that harmonic.
Then \(\nabla_\parallel J\to k_\parallel J\),
\(\nabla_\parallel(n-\phi)\to-k_\parallel(n-\phi)\), the magnetic
nonlinearity \(\hat\beta\{A,\cdot\}\) drops out because it couples to
\(2k_\parallel\), and on the doubly periodic box

\[
\begin{aligned}
\partial_t\zeta+\{\phi,\zeta\}&=k_\parallel J-\nu\zeta,\\
\partial_tn+\{\phi,n\}&=k_\parallel J-\kappa\,\partial_y\phi-\nu n,\\
\partial_t\psi+\hat\mu\{\phi,J\}&=-k_\parallel(n-\phi)-\hat\beta\kappa\,\partial_yA-CJ-\nu\psi,
\end{aligned}
\qquad \psi=\hat\beta A+\hat\mu J,
\]

with \(\nu=D(-\nabla^2)^p\) on every field. The HW ledger carries over with
\(D_\alpha\) replaced by \(D_C=C\langle J^2\rangle\):
\(\dot E=\Gamma_n-D_C-D_E\), \(\dot W=\Gamma_n-D_W\). Linear modes obey the
cubic of stage L exactly. For \(\hat\beta,\hat\mu\to0\) at fixed \(C\),
\(J\to-k_\parallel(n-\phi)/C\) and the system becomes the original
Hasegawa--Wakatani model with \(\alpha=k_\parallel^2/C\), nonlinearly and not
only for the roots.

**Sheared slab.** Step 2a is single-helicity: \(x\) bounded, \(y\) periodic,
\(\nabla_\parallel=(x/L_s)\,\partial_y-\hat\beta\{A,\cdot\}\) on real
fields. It keeps the flutter nonlinearity, is the geometry of the
layer-response problem and admits an imposed small-\(k_y\) boundary
perturbation of \(A\). Step 2b is a three-dimensional local slab with
shear-periodic boundaries. Both reuse the equations and ledger above and need
a non-periodic radial discretisation with its own conservation proof. The
homogeneous step and the sheared slab use cold ions until the gyrofluid ions
are added. The layer-response model on this geometry, with gyrofluid
ions and electrons, is specified in [layer-gyrofluid.md](layer-gyrofluid.md).

## Stage DA: time integration

`milca_drift_alfven` advances the coefficients of \(\zeta\), \(n\) and
\(\psi\), with per mode \(\phi=-\zeta/k^2\) and
\(J=\psi/(\hat\beta/k^2+\hat\mu)\). One step is the Strang composition of the
exact per-mode propagator \(\exp[(L-\nu)\,\Delta t/2]\), the bracket terms by
third-order SSP Runge--Kutta, and the propagator again, with the mirror
symmetry of all three fields restored after every step. The \(3\times3\)
matrix \(L\) and its ledger terms are leaves of `gen/gen_drift_fluid.f90`, and
its exponential is computed once per run with `fortnum_matrix_exponential`.
The resistive relaxation of \(J\) at rate \(Ck^2/(\hat\beta+\hat\mu k^2)\) is
stiff near the Hasegawa--Wakatani limit, where the exponential has no
stability limit. `da_rhs`, `da_rhs_jvp` and `da_rhs_vjp` give the right-hand
side with tangent and adjoint, and `da_ledger` the ledger with the magnetic
energy \(\hat\beta\langle|\nabla A|^2\rangle/2\).

References: seeded eigenmodes of all three roots in electromagnetic, inertial
and nearly resistive regimes, conservation of \(E\) and \(W\) for
\(\kappa=C=D=0\) with third-order convergence of the drift, balance closure in
a driven electromagnetic state with second-order convergence, and a
run with \(\hat\beta=\hat\mu=\epsilon\) from the slow manifold whose distance
to the Hasegawa--Wakatani run falls as \(\epsilon\). Without the term
\(-\hat\beta\kappa\,\partial_yA\) the propagator fails the root check.

## Output contract

`milca_turbulence_statistics` turns equally spaced samples of
\(\hat\phi(k_x,k_y)\), \(\hat n(k_x,k_y)\) of a stationary homogeneous run
into `turbulence_spectrum_t`, and `milca_turbulence_output` writes it into the
result file.
Every provider writes the same variables.

| Variable | Dimensions | Meaning |
|---|---|---|
| `kx`, `ky`, `omega` | axes | symmetric about zero, time dependence \(e^{-i\omega t}\) |
| `S_phi_phi` | (kx, ky, omega) | power spectral density, its sum times \(\Delta k_x\Delta k_y\Delta\omega\) is the variance of \(\phi\) |
| `S_n_phi_re`, `S_n_phi_im` | (kx, ky, omega) | cross spectral density \(\langle\hat n\hat\phi^*\rangle\), \(\Gamma_n=-\kappa\sum k_y\,\mathrm{Im}\,S_{n\phi}\,\Delta k_x\Delta k_y\Delta\omega\) |
| `lag_t`, `lag_x`, `lag_y`, `C_phi_t`, `C_phi_x`, `C_phi_y` | lags | cuts of the correlation function of \(\phi\) through the origin |
| `tau_c_euler` | scalar | first \(1/e\) crossing of the single-point autocorrelation |
| `tau_c_mode` | scalar | first \(1/e\) crossing of \(\sum_k\lvert\langle\hat\phi_k(t+s)\hat\phi_k^*(t)\rangle\rvert\), the decay of mode amplitudes without their phase rotation |
| `ell_x`, `ell_y` | scalars | first \(1/e\) crossings of the correlation cuts |
| `kubo` | scalar | `tau_c_euler` times the rms radial \(E\times B\) velocity over `ell_x` |
| `Gamma_n`, `D_n`, `D_alpha`, `D_E`, `D_W`, `E`, `W`, `zonal_fraction` | scalars | time averages of the ledger, \(D_n=\Gamma_n/\kappa^2\) |
| `unit_length`, `unit_time`, `unit_potential` | scalars | size of the normalised units in cm, s and statvolt (Gaussian cgs) |

Each scalar `X` has a companion `X_error`, one statistical standard error, and
a negative value means not available. Arrays are in normalised units. Spectra
are Welch estimates from Hann-windowed, half-overlapping segments normalised by
the window power. Correlation functions are transforms of the spectrum divided
by the window autocorrelation, with lag range a quarter segment. Errors of
correlation scales come from batches of contiguous segments, errors of time
averages from the integrated autocorrelation time. `tau_c_mode` sums absolute
values of estimates and is biased upward for few segments. Global attributes
name the model, the provider (`nonlinear` or a quasilinear rule), the frame,
the parallel structure and the derivative status.

The statistics reference is a synthetic Ornstein--Uhlenbeck mode with known
Lorentzian spectrum, correlation times, lengths and Kubo number. The saturated
HW flux at \(\alpha=\kappa=1\) is compared with
[benchmarks/drift-turbulence](../benchmarks/drift-turbulence/README.md).
Published saturated fluxes differ between codes by tens of percent, so the
acceptance band is stated per source.

## Derivatives and certification

The right-hand sides and linear roots carry JVP and VJP. A time average over a
chaotic state has no usable derivative and reports a statistical standard
error with status "derivative unavailable". Linear roots carry their residual.
Time averages carry a statistical interval from the autocorrelation time,
never a deterministic enclosure.

## Performance requirement

One saturated \(256^2\) HW run to \(10^3\) time units completes within
minutes on one node.

## Model limits

- HW: no parallel structure beyond one constant \(k_\parallel\), no magnetic
  shear, Alfvén dynamics or flutter, no ion temperature or finite Larmor
  radius, no temperature gradients, curvature or trapped particles.
- DA (homogeneous step): no trapped-electron modes, toroidal drift resonances,
  curvature drive, electron-temperature-gradient turbulence, microtearing or
  shaping, no magnetic shear or flutter, one parallel wave number, cold ions.
- L and K: no saturation amplitude (one declared constant per rule), zonal flows or
  radially non-local effects.
