# Range of the reconnected flux at resonant surfaces

A perturbation resonant at a surface \(\iota=n/m\) is shielded by a current in a thin layer or opens an island. Which of
the two happens depends on rotation, resistivity, viscosity and kinetic effects in the layer. The range of all outcomes
follows from the ideal plasma outside the layers alone. `milca_resonance_range` computes it from \(S\) and \(c\), and
`error_field_range` from an equilibrium of any shape and its external fields.

## Equations

\(\psi_j\) is the resonant flux at surface \(j=1\dots N\). The ideal region outside the layers gives the jump of the
derivative, and the layers have to carry it:

$$
[\![r\psi']\!]_j=-\sum_k S_{jk}\psi_k+c_j=\sum_k D_{jk}\psi_k, \tag{1}
$$

with the drive \(c\) of the external field, the outer matrix \(S\) and the layer matrix \(D\)
([Fitzpatrick 1993](https://doi.org/10.1088/0029-5515/33/7/I08)). In a cylinder with one resonance \(S=-r_s\Delta'\) and
\(D=r_s\Delta\). Hence

$$
\psi=(D+S)^{-1}c. \tag{2}
$$

Fully shielded means \(D\to\infty\), \(\psi=0\). Fully open means \(D=0\), \(\psi=S^{-1}c\).

**Assumptions.** \(S\) is Hermitian and positive definite, which holds for a tearing-stable plasma. \(e^{-i\alpha}D\) has a
non-negative Hermitian part for a known angle \(|\alpha|<\pi/2\).

**Range.** With \(T=S\cos\alpha\) and \(M=e^{i\alpha}(D+S)^{-1}\) the second assumption gives \(M^{-1}+M^{-\dagger}\ge 2T\). Multiplication by
\(M\) and \(M^\dagger\) gives \(M+M^\dagger\ge 2MTM^\dagger\), and \(K=T^{1/2}MT^{1/2}\) satisfies

$$
K+K^\dagger\ge 2KK^\dagger\quad\Leftrightarrow\quad\|K-\tfrac12\|\le\tfrac12 .
$$

For every linear quantity \(g^\dagger\psi\), such as one flux or the signal of a sensor, Cauchy's inequality gives

$$
\Big|g^\dagger\psi-\frac{e^{-i\alpha}}{2\cos\alpha}\,g^\dagger S^{-1}c\Big|\le
\frac{1}{2\cos\alpha}\sqrt{g^\dagger S^{-1}g\;\,c^\dagger S^{-1}c}. \tag{3}
$$

The disc (3) is the smallest one if the layers may be coupled, as for overlapping islands. For one resonance and \(\alpha=0\) it has the
segment from shielded to open as diameter.

**Torque.** The layers exert a torque proportional to \(\mathrm{Im}\,\psi^\dagger D\psi=-\mathrm{Im}\,c^\dagger\psi\). Equation (3) with \(g=c\) bounds it, for
\(\alpha=0\) by \(\tfrac12c^\dagger S^{-1}c\).

**Angle.** Layers without inertia have a phase of \(D\) up to 90 degrees, \(\alpha=0\). With inertia and resistivity
\(\Delta\propto(i\omega)^{5/4}\) has the phase 112.5 degrees, \(\alpha=\pi/8\) in the sense of the rotation. The largest flux then exceeds the open one by
at most \(1/\sin 112.5°=1.08\).

## Equilibria of any shape

**Shell.** The field may reconnect in a thin shell of width \(w\) around the resonance, between two ideal surfaces. In it the
energy at conserved helicity counts instead of the ideal one,

$$
2W=\frac1{\mu_0}\int|\nabla\times\mathbf A|^2-\lambda\,\mathbf A\cdot\nabla\times\mathbf A\;dV
-\frac w2\sum_\pm\oint 2\,(\boldsymbol\xi\cdot\nabla p)(\boldsymbol\xi\cdot\boldsymbol\kappa)\,\frac{dS}{|\nabla\rho|},\qquad
\lambda=\frac{\langle\mathbf B\cdot\nabla\times\mathbf B\rangle}{\langle B^2\rangle}, \tag{4}
$$

\(\mathbf A\) the potential of the perturbed field, \(\boldsymbol\xi\) the displacement, \(\boldsymbol\kappa\) the curvature of the field lines,
\(\rho\) the radius and \(p\) the pressure, which is flat in the shell with half of its drive on each face. The faces are ideal,

$$
\mathbf A_t=(\boldsymbol\xi\times\mathbf B)_t. \tag{5}
$$

**Flux.** With the straight field-line angle \(\vartheta\) and the harmonic \((m,n)\) resonant at \(\rho_j\)

$$
\psi_j=\Big\langle\sqrt g\,(\nabla\times\mathbf A)^\rho\,e^{-i(m\vartheta+n\zeta)}\Big\rangle_{\rho=\rho_j}. \tag{6}
$$

A displacement gives \(\psi_j=0\), so (4) with \(\psi=0\) is the shielded state. With the ideal energy elsewhere and external
fields \(f\) on the edge

$$
\min_{\boldsymbol\xi,\mathbf A}2W=\psi^\dagger S\psi-2\,\mathrm{Re}\,\psi^\dagger c+\text{const},\qquad
S^{-1}=\frac{\partial\psi}{\partial\,\text{force on }\psi}\Big|_{f=0},\qquad c=S\,\psi_\text{open}. \tag{7}
$$

One factorisation gives \(S\) and \(c\) for all fields. The signal of sensor \(s\) under the field \(a\) has \(g=c_s\) by reciprocity and
equation (3) gives its range around the shielded value. The ranges of mode families add up.

**Angles.** `error_field_range` needs Boozer angles. There one harmonic of the unknown is a displacement constant along the
resonant field line. In other angles a finite table cuts it, and its bending energy grows as the shell shrinks.

**Pressure.** Without a pressure gradient the difference between open and shielded state has a limit for small \(w\). With one it
vanishes as \(w^{2s}\), \(s\) the exponent of Mercier and Suydam. The width then belongs to the result: it is that of the region
in which the pressure is flat.

## Saturated island

An island of width \(W\) in \(\rho\) stops growing where its drives cancel. `saturated_islands` finds this width for an equilibrium of any shape from

$$
F(W)=K I_j(0.41W)-\frac{4\sigma}{0.41W}-0.62A^2W+\frac{C\delta}{W(1+C\delta/4)}=0,\qquad C=6.340. \tag{8}
$$

**Current outside of the island.** \(\mathbf B_1=\nabla\times(\boldsymbol\xi\times\mathbf B)\) is the ideal response for unit flux \(\psi_j\) with the other resonances shielded, and
\(B_\vartheta,B_\rho\) are the harmonics \(e^{i(m\vartheta+n\zeta)}\) of its covariant components in straight field-line angles. The resonant current in the strip
\(|\rho-\rho_j|<w/2\) and its factor to the jump \(\Delta'\) of \(\partial_\rho\ln\psi\) are

$$
I_j(w)=\frac1{im}\Big(\big[B_\vartheta\big]_{\rho_j-w/2}^{\rho_j+w/2}-im\!\int\! B_\rho\,d\rho\Big),\qquad
K=\frac{m^2}{\Phi'^2}\Big\langle\frac{\sqrt gB^2}{|\nabla\rho|^2}\Big\rangle,\qquad S_{jj}=-\frac{(2\pi)^2}{\mu_0N}I_j(0), \tag{9}
$$

\(\Phi\) the toroidal flux over \(2\pi\), \(\langle\cdot\rangle\) the mean over the angles, \(N\) the number of field periods, \(S\) the energy per period.

**Currents lost inside.** A current with \(h=\mu_0\langle\mathbf j\cdot\mathbf B\rangle/\langle B^2\rangle\) contributes \(\Delta\iota'=\mp hK/m^2\) to the shear. The island flattens it, which changes
the shear by

$$
A=\frac{K}{m^2\iota'}\frac{dh}{d\rho},\qquad
\delta=\Big(\delta_b+\frac{D_R}{\alpha-H}\Big)\Big[1+\Big(\frac{1.58W_c}{W}\Big)^4\Big]^{-1/2},\qquad \delta_b=-\frac{K h_b}{m^2\iota'},\qquad
W_c^2=\frac{8}{m|\iota'\Phi'|}\sqrt{\frac{\chi_\perp\langle\sqrt g|\nabla\rho|^2\rangle}{\chi_\parallel\langle1/(\sqrt gB^2)\rangle}} \tag{10}
$$

- \(A\): gradient of the parallel current, per length. \(h_b\): bootstrap current. Both signs hold for \(\sqrt g>0\).
- \(D_R=E+F+H^2\): curvature and pressure gradient ([Glasser, Greene and Johnson 1975](https://doi.org/10.1063/1.861224)). It enters the current of the island like the bootstrap current
  ([Hegna 2016](https://www.osti.gov/servlets/purl/1471501), eq. 87).
- \(\alpha=1-\sigma\), \(\sigma=\tfrac12-\sqrt{-D_I}\), \(D_I=E+F+H-\tfrac14\): \(\psi\propto|\rho-\rho_j|^\sigma\) in the pressure gradient. The second term of (8) removes the part of the curvature that
  the ideal response already holds.
- \(W_c\): width below which heat conduction across the surfaces restores the pressure gradient ([Fitzpatrick 1995](https://doi.org/10.1063/1.871434)).

A bootstrap current drives islands for \(h_b\iota'<0\), as in tokamaks, and damps them for \(h_b\iota'>0\), as in many stellarators
([Hegna and Callen 1994](https://doi.org/10.1063/1.870505)).

**Kinetic ions and electrons.** With the diffusivity \(D\) across the surfaces in m²/s the [drift kinetics of the island](island-kinetics.md) gives the share \(R(W)\) of the bootstrap current that is lost, and

$$
\delta=\delta_bR(W)+\frac{D_R}{\alpha-H}\Big[1+\Big(\frac{1.58W_c}{W}\Big)^4\Big]^{-1/2}. \tag{11}
$$

- \(R\) contains the orbits, collisions, diffusion and the polarisation current, for tokamaks and quasi-symmetric stellarators.
- The width holds for an island at rest where the electric drift vanishes. The range takes at each width the lowest and the highest \(R\) of islands at rest, moving with the electrons and with the ions, with the
  numerical error of \(R\), which contains the residual of the potential.
- The [published threshold](https://doi.org/10.1088/1361-6587/abea2e) of 2.85 banana widths by orbits alone is not reproduced ([comparison](island-kinetics.md#published-threshold)).

**Constants.** 0.41 and 0.62 make (8) equal to the theory of small islands ([Arcis, Escande and Ottaviani 2006](https://arxiv.org/abs/physics/0603204)) to first order in \(W\).
\(C\) is the [narrow-island coefficient](reduced-mhd-nn2.md#bootstrap-current). The 1/4 and 1.58 follow from stationary islands of the reduced equations in a cylinder. The range takes 0.78 and 0.30
instead of 0.62.

**Classical islands** ([`cylinder.py`](../benchmarks/island-width/cylinder.py)). Width over the radius for \(q=q_0(1+(r/0.81)^2)\), mode 2/1, wall at the edge. SpeCyl is resistive MHD and SPEC takes the relaxed volume
at marginal stability, both from Fig. 4 of [Loizu and Bonfiglio 2023](https://arxiv.org/abs/2305.16785):

| \(q_0\) | SpeCyl | small-island theory | (8) | range of (8) | SPEC |
|---|---|---|---|---|---|
| 1.05 | 0.064 | 0.063 | 0.062 | 0.058 to 0.070 | 0.075 |
| 1.1 | 0.105 | 0.104 | 0.102 | 0.095 to 0.119 | 0.129 |
| 1.3 | 0.156 | 0.158 | 0.156 | 0.144 to 0.189 | 0.204 |
| 1.4 | 0.153 | 0.155 | 0.154 | 0.142 to 0.189 | 0.201 |
| 1.5 | 0.144 | 0.145 | 0.145 | 0.133 to 0.180 | 0.186 |
| 1.6 | 0.129 | 0.130 | 0.131 | 0.120 to 0.164 | 0.168 |
| 1.7 | 0.112 | 0.112 | 0.113 | 0.103 to 0.142 | 0.140 |
| 1.9 | 0.062 | 0.062 | 0.064 | 0.058 to 0.081 | 0.073 |

- 311 cylinders with four forms of the current profile, modes 2/1, 3/2, 3/1 and 4/3 and walls at 1 and 1.2 radii: (8) over the theory is 1.00 to 1.07 (90 %) for uniform resistivity and 0.86 to 1.05 for a
  uniform electric field. The range contains 95 % and 89 % of them.
- MILCA's own full MHD of a cylinder with q = 1.5 (1 + (r/0.7)^4)^(1/2) ([case](stability-benchmarks.md#tearing-mode-of-a-cylinder-in-full-mhd)):
  0.281 from its saturated energy, 0.292 by the theory and 0.301 by (8).

**Islands with bootstrap current** ([`bootstrap.py`](../benchmarks/island-width/bootstrap.py)). 66 stationary islands of width 0.03 to 0.17 radii, modes 2/1, 3/1, 3/2, 4/3 and 5/2, from an independent solver of the reduced equations with bootstrap
current and anisotropic heat conduction. (8) over simulation, 90 % of the cases:

| Islands | Number | Width | Bootstrap current needed at the simulated width |
|---|---|---|---|
| driven, \(W_c<W/2\) | 42 | 0.95 to 1.00 | 1.00 to 1.09 |
| damped by the bootstrap current | 11 | | 1.01 to 1.08 |
| driven, \(W_c=0.5\) to \(2.5\,W\) | 13 | | 0.91 to 1.15 |

- Near the threshold the balance is almost flat in \(W\), so an error of 10 % in the current can change the width by a factor of two. The smallest island that grows, `seed`, is 16 % below the
  simulation at \(W_c=1.2W\) and 35 % above it at \(2.5W\).

**Islands in a torus.** Mode (2, 1) of [a circular tokamak in full MHD](stability-benchmarks.md#tearing-mode-of-a-torus-in-full-mhd) with
\(q=1.5\,(1+(r/0.7)^4)^{1/2}\) in the cylinder, driven by the current gradient. Width in \(\rho\), in the simulation from field lines
([`torus.py`](../benchmarks/island-width/torus.py)):

| \(R_0/a\) | simulation | (8) | range of (8) |
|---|---|---|---|
| 10 | 0.273 | 0.286 | 0.265 to 0.341 |
| 3 | 0.223 | 0.229 | 0.211 to 0.275 |

The same mode at \(R_0/a=10\) with \(\iota=0.625-0.217\rho^2\) at the start, pressure \(p_0(1-\rho^2)\), \(\chi_\perp/\chi_\parallel=10^{-8}\) and
\(W_c=0.11\), from `toroidal_evolution` after 0.2 s, 12 rings of elements. (8) takes the axisymmetric part of the simulated state, whose \(\iota\) is fitted by polynomials of degree 4 to 6:

| \(p_0\), Pa | bootstrap current | simulation | (8) | range of (8) |
|---|---|---|---|---|
| 2.5 | no | 0.238 | 0.193 to 0.223 | 0.174 to 0.278 |
| 250 | no | 0.215 | 0.148 to 0.172 | 0.131 to 0.224 |
| 250 | yes | 0.288 | 0.263 to 0.296 | 0.238 to 0.363 |

- The bootstrap current widens the island by 0.073 in the simulation and by 0.12 in (8). Without it the pressure narrows the island by 0.022 and 0.05, so (8) overstates the effect of the pressure.
- With bootstrap current 10 rings give 0.273, and a start with half the island gives 0.286.

**Limits of (8).** Constants from cylinders at low pressure, tori only with circular section. The rotation of the island is an input. The pressure acts too
strongly in the torus above. An island that reaches the next resonance, the axis or the edge is `overlapping`, one whose strip is narrower than the shell is `narrow`.
A plasma that is ideally unstable with all resonances shielded has no response (9) and no widths. The status is then `ISLAND_IDEAL_UNSTABLE`, and every resonance carries \(D_I\), positive where interchange modes are unstable.

## Limits

- A tearing-unstable plasma and islands driven by their own bootstrap current have no bound of this kind, only the width (8). `error_field_range` refuses \(S\) that is not positive definite.
- The layer has to be thin against the distance to the next resonance and to the scale of the current profile.
- An island wider than the linear layer changes \(S\) through the current profile.
- With surfaces that rotate in opposite directions and inertial layers no common \(\alpha\) exists. The same holds for a mode
  family of a stellarator with resonant harmonics of both signs, which leaves \(\alpha=0\).
- The error of the force balance acts as an interchange term, whose part in \(S\) grows as \(1/w\). \(S\) has to be
  independent of \(w\) at low pressure. Example below with the resonance (4, -1).
- The table of harmonics has to reach about 6 beyond the m of a resonance.

## Checks

`resonance_range`: three coupled surfaces and 20000 random layers solved with `milca_kinetic_layer_match`. None leaves the disc, and
a layer built for this purpose reaches its edge to 1e-12.

[`benchmarks/error-field/range.py`](../benchmarks/error-field/range.py): steady response of a rotating visco-resistive cylinder that shares no code with MILCA, m = 3, n = 1,
\(r_s\Delta'=-4.27\). \(\psi\) over its open value, \(v_A\) Alfvén speed, \(a\) radius:

| resistivity, viscosity [a v_A] | rotation [v_A/a] | \(\psi/\psi_\mathrm{open}\) | phase of \(\Delta\) | distance from the centre over radius, \(\alpha=0\) | \(\alpha=\pi/8\) |
|---|---|---|---|---|---|
| 1e-5, 1e-5 | 0 | 0.824 | 0° | 0.648 | 0.711 |
| 1e-6, 1e-6 | 0 | 0.881 | 0° | 0.761 | 0.801 |
| 1e-7, 1e-7 | 0 | 0.927 | 0° | 0.853 | 0.876 |
| 1e-7, 1e-7 | 1e-5 | 0.447 − 0.468i | 87° | 0.941 | 0.491 |
| 1e-7, 1e-7 | 3e-5 | 0.081 − 0.275i | 90° | 1.003 | 0.785 |
| 1e-7, 1e-10 | 1e-5 | 0.900 − 0.478i | 106° | 1.247 | 0.893 |
| 1e-7, 1e-10 | 3e-5 | 0.094 − 0.538i | 111° | 1.348 | 0.968 |
| 1e-7, 1e-10 | 1e-4 | −0.035 − 0.117i | 113° | 1.095 | 1.002 |

- Without rotation the flux tends to the open value as the layer shrinks.
- With inertia the phase tends to 112.5 degrees and the flux to the edge of the disc with \(\alpha=\pi/8\).
- At faster rotation the shielded flux lies outside by up to 2 % of the radius, because the layer splits and is no longer thin.

`relaxed_layer_*`: cylinder with a force on its edge. Error of the open minus the shielded edge stiffness, and the difference
between the shielded and the frozen-in state, both over the exact open minus shielded value:

| case | exact solution | w = 0.08 a | 0.04 a | 0.02 a | 0.01 a |
|---|---|---|---|---|---|
| force-free | Bessel functions | -2e-6, -6e-6 | -4e-6, -4e-6 | -8e-6, -4e-6 | |
| current gradient | Newcomb's equation | -0.103, 8e-3 | -0.057, 2e-3 | -0.030, 5e-4 | -0.015, 1e-4 |
| current and pressure gradient, 2s = 0.986 | Newcomb's equation | 0.156, -0.08 | 0.078, -0.02 | 0.036, -6e-3 | 0.016, -2e-3 |

- The open state has an error of first order in the width, the shielded one of second order.
- The same force-free cylinder in a helically twisted angle with 25 coupled harmonics: 7e-5 and 7e-4 for the shielded and
  the open state.
- The third case is tearing unstable, which the inertia of the matrix detects.

`error_field_range`: free-boundary stellarator with three field periods, 0.3 MA, no pressure, transform 1/4 at 0.24 and
1/7 at 0.88 of the radius.

- Signals of two sensors for a displaced window coil: the virtual casing of the open minus that of the shielded edge agrees
  with (3) to 1.2 % and 0.2 %.
- Plasma with resistivity 1e-9 \(\mu_0v_AL\) and inertia under a field that rotates with \(\omega\) in \(v_A/L\), L = 1 m,
  four resonances. Response minus shielded over open
  minus shielded value, and distance from the centre over the radius of (3):

  | rotation \(\omega\) | response | \(\alpha=0\) | \(\alpha=\pi/8\) |
  |---|---|---|---|
  | 5e-6 | 1.01 - 0.22i | 1.11 | 0.94 |
  | 2e-5 | 0.60 - 0.66i | 1.34 | 0.86 |
  | 1e-4 | 0.06 - 0.16i | 0.94 | 0.82 |

- Diagonal of \(S\) against the width and the radial cells of the equilibrium, \(m\le5\):

  | resonance | cells | w = 0.04 | 0.013 | 0.0044 |
  |---|---|---|---|---|
  | (4, -1) | 6 | 2.65 | 5.70 | 41 |
  | (4, -1) | 12 | 2.45 | 2.05 | unstable |
  | (5, -1) | 6 | 2.24 | 2.32 | 7.25 |
  | (5, -1) | 12 | 2.23 | 2.11 | |

`island_width`: force-free cylinder with \(B_\theta=r/(1+r^2)\), \(B_z^2=9+1/(1+r^2)^2\), length \(2\pi\cdot2.2\), wall at r = 1, mode (2, -1).
Reference: its linear equations integrated from the axis and the wall to the strip.

| | shell 0.04 | 0.02 | twisted angle, 63 harmonics, 0.02 |
|---|---|---|---|
| error of \(w_0\) = 0.1729 | 6e-3 | 5e-3 | 5e-3 |
| \(S\) over -26.29 | 0.924 | 0.957 | 0.957 |

- The unknowns along the field that Boozer angles allow change \(w_0\) and \(S\) by less than 2e-6.
- \(S\) extrapolated to a shell of width zero is 0.9 % off.
- Cells that grow half as fast beside the shell reduce the error of \(w_0\) to 7e-4.
