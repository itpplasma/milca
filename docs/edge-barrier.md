# Height of the edge barrier

Question: the pressure at the top of the edge barrier (pedestal) of a tokamak for its shape, field, current and density.

Result: the first unstable ideal mode with finite toroidal number along the width law sets the height, as in the model EPED1 (Snyder
et al. 2009). ITER gives 87 kPa against 92 kPa of EPED, the 2.5 MA discharges of JET 13.8 kPa against 10 to 18 kPa measured.

Program: [`height.py`](../examples/edge-barrier/height.py) ([input](../doc/user/mhd/edge-barrier.md)) with `nested_equilibrium`,
`barrier_current` and `mhd_stability`.

## Symbols

| Symbol | Meaning |
|---|---|
| \(\Phi,\chi,\iota\) | toroidal flux, poloidal flux over \(2\pi\), \(\iota=2\pi\,d\chi/d\Phi=1/q\) |
| \(s,x\) | \(\Phi\) and \(\chi\) over their edge values |
| \(p_t,n_t\) | total pressure and electron density at the top of the barrier, \(x=1-\Delta\) |
| \(\Delta\) | width of the barrier in \(x\) |
| \(\bar B_p,\beta_p\) | \(\mu_0I/L\) for the plasma current \(I\) and the length \(L\) of the edge in the poloidal plane, \(2\mu_0p_t/\bar B_p^2\) |
| \(n,\gamma\) | toroidal number and growth rate of a mode |
| \(\omega_n\) | half the largest ion diamagnetic frequency in the barrier for \(n\) |
| \(p_i,n_e,e\) | ion pressure, electron density, elementary charge |
| \(\beta_N\) | average beta in per cent times \(aB/I\) in m T/MA, \(a\) minor radius |

## Model

$$
\Delta=0.076\,\beta_p^{1/2}, \tag{1}
$$

$$
\max_{5\le n\le30}\frac{\gamma_n}{\omega_n/2}=1,\qquad \omega_n=\frac{n}{2}\max_x\left|\frac{1}{e n_e}\frac{dp_i}{d\chi}\right|. \tag{2}
$$

(1) is a fit to DIII-D, kinetic ballooning modes give \(0.084\pm0.010\) (Snyder et al. 2011). (2) is the threshold of EPED1:
\(\gamma>\omega/2\) with half of the largest diamagnetic frequency (Snyder et al. 2009, 2010). \(\gamma_n\) is the fastest ideal mode of
the plasma with a free boundary in vacuum ([stability](stability-flux-coordinates.md)). \(p_t\) is the lowest root of (1) and (2).

Density and temperature, equal for ions and electrons, with \(y=2(x-1+\Delta/2)/\Delta\):

$$
f=f_s+\frac{f_t-f_s}{2\tanh1}\,(\tanh1-\tanh y),\qquad n_s=n_t/4,\quad T_s=75\ \mathrm{eV}. \tag{3}
$$

A core pressure \(\propto n\,[1-(x/(1-\Delta))^{1.2}]^{1.4}\) fills up the given \(\beta_N\). The enclosed current follows from

$$
\frac{dI}{ds}+\frac{\mu_0}{\langle B^2\rangle}\frac{dp}{ds}\,I=\frac{d\Phi}{ds}\frac{\langle j\cdot B\rangle_{bs}}{\langle B^2\rangle}+C(1-s)^\nu, \tag{4}
$$

with the bootstrap current of the Redl formula ([bootstrap current](bootstrap-current.md)) at the effective charge, \(C\) from
\(q=1.05\) on the axis and \(\nu\) from the total current. Equilibrium and (4) are iterated until \(\iota\) changes by less than
0.005.

Dropped, one line each:

- X-point: the edge is smooth, with \(q\) finite there
- rotation, diamagnetic flow and resistivity in the modes: only the threshold (2) keeps the diamagnetic frequency
- bootstrap current inside \(x=1-1.5\Delta\)
- change of (1) with collisionality, shape and isotope

## Numerics

| Quantity | Setting | Change of the ratio in (2) for ITER at 92 kPa |
|---|---|---|
| radial elements | 48, 60 % in the barrier | 0.0 % with 64 |
| poloidal harmonics of the map | 16 | 0.0 % with 20 |
| elements of the angle | 4 | 0.1 % with 3 |
| radial cells of the modes | 48 | 2.4 % with 96 |
| harmonics of the modes, points in the vacuum | | below 0.1 % |
| iterations of the current | 3 | 2.4 % with 5 |

- The force error next to the edge decides. With 6 to 8 elements in the angle it reaches 0.1 to 0.5 of the largest pressure gradient,
  modes that do not exist appear, and the height of ITER falls to 35 kPa. The scan leaves out points above 0.1.
- The strongly shaped plasmas of MAST need 24 harmonics and 3 elements in the angle: error 0.001 instead of 2. The program uses these
  values for all cases.

## ITER

6.2 m, 2 m, 15 MA, elongation 1.85, triangularity 0.485, \(n_t=7\cdot10^{19}\) m\(^{-3}\), \(\beta_N=1.8\), effective charge 2:

| Field [T] | 5.15 | 5.3 | 5.45 | EPED, 5.3 |
|---|---|---|---|---|
| \(p_t\) [kPa] | 91 | 87 | 99 | 92 |
| \(q\) at the edge | 3.99 | 4.16 | 4.27 | |

Ratio (2) at 92 kPa with one input changed:

| Input | unchanged | \(\beta_N\) 1.2 | \(\beta_N\) 2.5 | bootstrap current x 0.8 | \(c=0.084\) | \(n_s=0.4\,n_t\) | charge 1 |
|---|---|---|---|---|---|---|---|
| ratio | 1.39 | 1.76 | 0 | 1.41 | 0 | 1.32 | 1.28 |

The unstable \(n\) between 5 and 12 changes with \(q\) at the edge, so the limit moves by 14 % between neighbouring fields.

## Comparison with measurements

[Data, sources and assumptions](../benchmarks/edge-barrier/README.md).

JET, 2.5 MA, 2.4 T, \(n_t=7\cdot10^{19}\) m\(^{-3}\), measured 10 to 18 kPa:

| \(p_t\) [kPa] | 8.4 | 11.2 | 14.0 | 18.2 |
|---|---|---|---|---|
| largest ratio (2) | 0 | 0.67 | 1.02 | above 2.26 |

Heights of all cases of the table, band from the nine variations of the inputs and of \(c\) in the width law:

| Case | Reference [kPa] | Limit [kPa] | Band [kPa] | Limit / reference |
|---|---|---|---|---|
| ITER (reference is the EPED prediction) | 92 | 89 | 67 to 117 | 0.97 |
| JET | 14 | 13.5 | 12 to 16.5 | 0.97 |
| Alcator C-Mod | 35 | 57 | 53 to 73 | 1.63 |
| DIII-D 122804 | 2.8 | 2.2 | 2.1 to 2.3 | 0.79 |
| DIII-D 122811 | 2.5 | 3.8 | 3.5 to 4.0 | 1.53 |
| MAST 29795, 30422 | 1.6, 1.8 | below 0.35 of the measurement | | |
| MAST 24763, 30358 | 2.2, 2.8 | none in the scan | | |

- Conventional aspect ratio: the four measurements give an rms of 0.35 in \(\ln p_t\), a factor of 1.4. The band of the inputs contains
  one of the four measurements, so the inputs do not explain the scatter.
- MAST: the model has no predictive value. Two plasmas are unstable at \(n=5\) from the lowest pressure on, two are stable throughout.

## Validity

- Tokamaks of conventional aspect ratio with a smooth nested edge and modes limited by ideal stability (type I bursts), within a
  factor of 1.4 (rms). Not for spherical tokamaks.
- \(n\le30\), at low aspect ratio \(n\lesssim20\). Larger \(n\) lower the limit: published calculations for MAST find the first
  unstable modes at \(n=35\) to 50 (Knolker et al. 2021).
- Density, \(\beta_N\) and effective charge are inputs.

## Open

- Spherical tokamaks: the measured safety factor at the edge and \(n>30\).
- Edge with an X-point.

## References

- P. B. Snyder et al., Phys. Plasmas 16, 056118 (2009), doi:10.1063/1.3122146
- P. B. Snyder et al., 23rd IAEA Fusion Energy Conference, THS/1-1 (2010)
- P. B. Snyder et al., Nucl. Fusion 51, 103016 (2011), doi:10.1088/0029-5515/51/10/103016
- M. Knolker et al., Nucl. Fusion 61 (2021), doi:10.1088/1741-4326/abe804
- L. Frassinetti et al., Nucl. Fusion 61, 016001 (2021), doi:10.1088/1741-4326/abb79e
