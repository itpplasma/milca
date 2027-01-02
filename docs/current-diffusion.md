# Current diffusion between equilibria

How does the current of a plasma on nested flux surfaces relax while the pressure and the plasma edge stay?

## Equation

$\psi$ and $\chi$ are the toroidal and poloidal flux over $2\pi$, $\iota = \chi'$ with $' = d/d\psi$, and $\theta$, $\zeta$ angles in
which $B = \nabla\psi\times\nabla\theta + \nabla\zeta\times\nabla\chi$. $\langle\cdot\rangle$ is the average over a flux surface, $V$ the
enclosed volume, $\eta$ the resistivity along $B$ and $J_d$ the current driven without a loop voltage, such as the bootstrap current.
With $A = \psi\nabla\theta - \chi\nabla\zeta$ and the flux $\psi$ frozen in the surfaces,

$$\langle E\cdot B\rangle = \frac{4\pi^2}{V'}\,\frac{\partial\chi}{\partial t},\qquad
\langle E\cdot B\rangle = \eta\,\langle(J - J_d)\cdot B\rangle. \tag{C1}$$

$I$ and $G$ are the averages of the covariant components $B_\theta$ and $B_\zeta$ over both angles. Ampere's law gives

$$\mu_0\langle J\cdot B\rangle = \frac{4\pi^2}{V'}\,(G I' - I G'). \tag{C2}$$

(C2) in (C1), differentiated in $\psi$:

$$\frac{\partial\iota}{\partial t} = \frac{\partial}{\partial\psi}\Big[\frac{\eta}{\mu_0}(G I' - I G')
- \eta\,\langle J_d\cdot B\rangle\frac{V'}{4\pi^2}\Big]. \tag{C3}$$

$I$ is linear in $\iota$. With the metric $g$, the Jacobian $\sqrt g$ of $(\rho, \theta, \zeta)$, $\rho = \sqrt s$, $s$ the normalised
toroidal flux, and the stream function $\lambda$ of VMEC,

$$I = \frac{d\psi}{d\rho}(S_{11}\,\iota + S_{12}),\qquad
S_{11} = \overline{g_{\theta\theta}/\sqrt g},\qquad
S_{12} = \overline{[(1 + \lambda_\theta)g_{\theta\zeta} - \lambda_\zeta g_{\theta\theta}]/\sqrt g}, \tag{C4}$$

where the bar averages over both angles. At the edge either $I$ is held, which is the enclosed current $2\pi I/\mu_0$, or the bracket of (C3)
equals the loop voltage over $2\pi$. A held current may change linearly in time. Without a transformer the flux that the plasma itself
produces outside its edge is the only source of voltage there,

$$V(t, \mathrm{edge}) = V_0 - L_\mathrm{ext}\,\frac{dI_p}{dt},\qquad
L_\mathrm{ext} \approx \mu_0R\,\Big(\ln\frac{8R}{a} - 2\Big) \tag{C5}$$

for a ring of major radius $R$ and minor radius $a$. $dI_p/dt$ is taken from the same step, so that the method stays linear and implicit.

The shape of the surfaces and $G$ stay those of the start. A new equilibrium with the resulting $\iota$ updates them.

## Solver

`milca_current_diffusion` uses finite volumes, equal in $s$ or for [profiles in time](profile-evolution.md#with-the-current) in $\rho$, and an L-stable method of order 2. (C3) is linear in $\iota$, so one factorisation serves all
steps. `current_diffusion` ([input](../doc/user/mhd/current-diffusion.md)) reads a VMEC file and writes $\iota$ for `nested_equilibrium`.

| Test `current_diffusion_cylinder`, 100 cells | Reference | Relative error |
|---|---|---|
| decay without loop voltage | $5.783\,\eta/(\mu_0a^2)$ | 5e-6 |
| relaxation at a held current | $14.682\,\eta/(\mu_0a^2)$ | 2e-5 |
| $\iota$ of a driven current density $j_0$ without loop voltage | $\mu_0j_0R_0/(2B)$ | 2e-13 |
| $\iota$ and loop voltage while the current rises linearly, 40 cells | $\iota = \iota_0 + c\,(t + \mu_0a^2s/(8\eta))$ | 7e-13 |
| decay against an inductance $L_\mathrm{ext} = \ell\mu_0R_0$, $\ell$ = 1.7 | $k^2\eta/(\mu_0a^2)$ with $J_0(k) = \ell kJ_1(k)$ | 7e-6, 2e-6 with 200 cells |
| change of the energy of the poloidal field | $V I_p$ at the edge $-\int V\,dI$ | 1.3e-5, 4e-6 with 200 cells |

Test `current_diffusion_bootstrap`: in a circular tokamak (R_0/a = 10) without loop voltage 13.47 kA remain. `nested_equilibrium` obtains a
bootstrap current of 13.45 kA by a radial integral over the same surfaces. Driven from zero against an inductance outside, the current of the
same tokamak approaches its end at the rate of the cylinder in the table within 0.13 %.

## Comparison with TORAX

[TORAX](https://github.com/google-deepmind/torax), an open transport code for tokamaks, solves the same equation for the poloidal flux on a grid in $\rho$. Both agree within 8e-5
([script, inputs, table](../benchmarks/current-diffusion/README.md), test `current_diffusion_torax`).

Tokamak with $R_0$ = 3 m, $a$ = 1 m, elongation 1.6, 2.5 T, 2.2 MA at the start, resistivity 4.8e-9 to 3.5e-8 Ohm m, 10 s.

| Case | Current after 10 s, MILCA, TORAX [MA] | $\iota$ at $s=0.05$, 0.5, 0.95, MILCA | Largest difference, current and $\iota$ |
|---|---|---|---|
| held current | 2.2053, 2.2052 | 0.6741, 0.4362, 0.2645 | 6e-5, 7.5e-5 |
| held loop voltage of 0.3 V | 3.6889, 3.6890 | 0.7085, 0.6210, 0.4371 | 6e-5, 2.1e-5 |

- Same: shape, toroidal flux, start current, resistivity as a polynomial in $s$ (within 8e-5 of TORAX), no driven current.
- Independent: surface averages (script from the Fourier coefficients), equation, grid, time steps.
- The difference is the grid of MILCA: the current of the edge is extrapolated from its last two cells, which already at the start gives 6e-5. With 200 instead of
  the 100 cells of the program the largest difference is 1.8e-5, in second order.
- TORAX changes by 1.1e-4 from 100 to 200 cells with half the time step. Most of it is the resistivity, which TORAX takes from its profiles on the grid: MILCA with the
  same polynomial changes by the same amount.
- Not compared: bootstrap current, changing shape or toroidal flux.

## Relaxation in W7-X

Open: with the temperatures that are published the current relaxes faster than measured. L. van Ham et al., [Nucl. Fusion 65 (2025)
036001](https://doi.org/10.1088/1741-4326/adaed3), fit $I_\infty(1 - e^{-t/\tau})$ to the current of two discharges with constant electron
cyclotron heating and to THRIFT, which solves (C3) with (C5) ([script, table](../benchmarks/current-diffusion/README.md#relaxation-in-w7-x)).

| Discharge | $T_e$ on the axis, near half radius [keV] | $\tau$ measured [s] | THRIFT [s] | MILCA [s] |
|---|---|---|---|---|
| 20180828.30 | 5.8, 1.3 | 12.76 ± 0.36 | 13.22 | 7.3 to 9.1, 11.4 if the second point lies at 0.7 $a$ |
| 20180906.13 | 1.2, 0.65 | 12.16 ± 0.07 | 11.09 | 2.9 to 3.9, 5.4 if the second point lies at 0.7 $a$ |

- Same: equation, boundary condition, hydrogen with $Z_\mathrm{eff}$ = 1, 14 eV at the edge. The range of MILCA is that of the shape of $T_e$ through the two points, of
  $Z_\mathrm{eff}$ up to 1.5, of the driven current and of 10 % in $L_\mathrm{ext}$.
- Different: THRIFT uses fits to Thomson scattering that are not published, MILCA two channels of electron cyclotron emission read from figures 4 and 5. The first
  discharge had a lower transform than the standard configuration used here.
- $\tau$ grows about as $T_e^{3/2}$, so the second discharge would need electrons twice as hot. Its figure shows $T_i > T_e$ although only the electrons are heated, which
  makes its $T_e$ doubtful.
- THRIFT meets the time but not the size of the current: fitted final currents 5.5 and 1.9 kA, measured 16.3 and 10.6 kA.
- A decision needs the profiles of $T_e$ and $n_e$ as numbers.

## Derivatives

`current_diffusion_gradient` differentiates a function of the final $\iota$ by the adjoint of the discrete steps and of (C4): in $\iota$ of the
start, in $\eta$ and $\langle J_d\cdot B\rangle$ at the faces, in the loop voltage, in $L_\mathrm{ext}$ and in the equilibrium at the points of the surface averages. From
these points `vmec_flux_pullback` gives the derivatives in the Fourier coefficients and profiles of a VMEC state.
$\langle J_d\cdot B\rangle$ is an independent input, its own dependence on the equilibrium is not included.

Test `current_diffusion_gradient` compares each input with central differences on a sheared, non-axisymmetric chart. With the step halved the
difference falls by 4, down to 2e-6, and to 1e-10 for the inputs that enter linearly.
