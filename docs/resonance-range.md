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
2W=\min_{\boldsymbol\xi,\mathbf A}=\psi^\dagger S\psi-2\,\mathrm{Re}\,\psi^\dagger c+\text{const},\qquad
S^{-1}=\frac{\partial\psi}{\partial\,\text{force on }\psi}\Big|_{f=0},\qquad c=S\,\psi_\text{open}. \tag{7}
$$

One factorisation gives \(S\) and \(c\) for all fields. The signal of sensor \(s\) under the field \(a\) has \(g=c_s\) by reciprocity and
equation (3) gives its range around the shielded value. The ranges of mode families add up.

**Angles.** `error_field_range` needs Boozer angles. There one harmonic of the unknown is a displacement constant along the
resonant field line. In other angles a finite table cuts it, and its bending energy grows as the shell shrinks.

**Pressure.** Without a pressure gradient the difference between open and shielded state has a limit for small \(w\). With one it
vanishes as \(w^{2s}\), \(s\) the exponent of Mercier and Suydam. The width then belongs to the result: it is that of the region
in which the pressure is flat.

## Limits

- A tearing-unstable plasma and islands driven by their own bootstrap current have no bound. The routine refuses \(S\) that is not positive definite.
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
