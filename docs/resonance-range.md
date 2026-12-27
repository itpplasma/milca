# Range of the reconnected flux at resonant surfaces

A perturbation resonant at a surface \(\iota=n/m\) is shielded by a current in a thin layer or opens an island. Which of
the two happens depends on rotation, resistivity, viscosity and kinetic effects in the layer. The range of all outcomes
follows from the ideal plasma outside the layers alone. `milca_resonance_range` computes it.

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

## Limits

- A tearing-unstable plasma and islands driven by their own bootstrap current have no bound. The routine refuses \(S\) that is not positive definite.
- The layer has to be thin against the distance to the next resonance and to the scale of the current profile.
- An island wider than the linear layer changes \(S\) through the current profile.
- With surfaces that rotate in opposite directions and inertial layers no common \(\alpha\) exists.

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
