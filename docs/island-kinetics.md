# Drift kinetics of magnetic islands

Ions whose orbits are as wide as an island carry gradient and current across it. This decides how much bootstrap current a narrow island loses and which
islands grow. `island_response` ([`dk_island.f90`](../src/continuum/dk_island.f90)) solves the drift-kinetic equation of ions and electrons around an island with collisions,
diffusion and the potential of quasineutrality. `island_drive` ([`island_drive.f90`](../src/mhd/island_drive.f90)) gives the lost current on the surface of
an equilibrium to the [balance of the island](resonance-range.md#saturated-island).

## Equations

**Field.** Boozer angles \(\theta,\varphi\), \(B=B(\psi,\eta)\) with \(\eta=\theta-N\varphi\), \(2\pi\psi\) the toroidal flux, \(\iota\) the rotational transform, \(G,I\) the
covariant components of \(\mathbf B\). \(N=0\) is a tokamak, \(N\ne0\) a quasi-symmetric stellarator. The island has the angle
\(\xi=m\theta-n\varphi\), the resonance \(\iota_s=n/m\), and the half-width \(w\) in a radius \(\rho\). With \(x=(\rho-\rho_s)/w\) and \(L=\iota'w/(\iota_s-N)\) its surfaces are

$$
\Omega=2x^2-\cos\xi. \tag{1}
$$

**Coordinates.** The canonical momentum of the symmetry, in half-widths, replaces \(x\) for a particle with speed \(Vv_t\), \(v_t=\sqrt{2T/M}\),
\(\lambda=2\mu B_0/(MV^2v_t^2)\), \(b=B/B_0\), \(y=\sqrt{1-\lambda b}\), and direction \(\sigma=\pm1\) along the field:

$$
p=x-s,\qquad s=\sigma\hat\rho\,\frac{Vy}b, \tag{2}
$$

$$
\hat\rho=\frac{Mv_t}{ZeB_0}\,\frac{G+NI}{(\iota_s-N)\,\psi'w}. \tag{3}
$$

\(\hat\rho\) is the poloidal gyroradius over the half-width, negative for electrons.

**Slow motion.** \((\xi,p)\) are canonically conjugate up to a constant, so the action \(\oint P_\eta d\eta\) of the motion along \(\eta\) is the Hamiltonian of the slow motion. With
\(\langle f\rangle=\oint f\,d\eta/2\pi\) over one orbit, per orbit

$$
\dot\xi=mL\,\partial_pS,\qquad \dot p=-mL\,\partial_\xi S, \tag{4}
$$

$$
S=\sigma\Big\langle\tfrac{(p+s)^2}2-\tfrac{\cos\xi}4\Big\rangle+\frac{\hat\rho}{2L}\Big\langle\frac{\hat\Phi(p+s,\xi)+V^2(2/b-\lambda)\,\partial_xb\,(p+s)}{bVy}\Big\rangle,\qquad \hat\Phi=\frac{Ze\Phi}T. \tag{5}
$$

- First term: streaming along the perturbed field. Its surfaces are islands shifted by \(s\), the drift islands. For trapped particles the sum over \(\sigma\) removes \(\cos\xi\).
- Second term: electric drift, which contains the rotation of the island, and magnetic drift.

**Kinetic equation.** \(f=F(1-\hat\Phi)+Fg\), \(F\) the Maxwellian. With \(\nu\) the deflection rate per transit \(\tau=|G+\iota I|/(B_0|\iota-N|v_t)\), the diffusivity \(D\) across the surfaces and any
\(\alpha(p,\xi,\lambda,\sigma)\)

$$
\int\!\alpha\,mL\{S,g\}+\Big\langle\frac{2\nu\lambda y}{b^2V}\,(\partial_\lambda-s'\partial_p)\alpha\,(\partial_\lambda-s'\partial_p)g\Big\rangle
+\Big\langle\frac{D\tau}{w^2}\frac{\partial_p\alpha\,\partial_pg}{bVy}\Big\rangle
=\int\!\alpha\Big\langle\frac{2\nu_s\sigma u_s}b\Big\rangle, \tag{6}
$$

$$
s'=\partial_\lambda s=-\frac{\sigma\hat\rho V}{2y}. \tag{7}
$$

- Pitch-angle scattering acts at a fixed position, which gives the derivatives in \(p\) and with them the neoclassical transport.
- \(u_s\) is the flow, weighted with \(\nu_sV\), of the particles scattered at. Ions scatter at ions, electrons at electrons and ions. A rigid rotation \(g=p\) has the flow \(-\hat\rho/2b\) and no friction, which FortSym
  proves for the generated terms:

$$
\partial_\lambda\Big\langle\frac{\lambda\hat\rho\sigma}{b^2}\Big\rangle=\Big\langle\frac{\hat\rho\sigma}{b^2}\Big\rangle. \tag{8}
$$

**Potential.** With the changes \(\delta n_{i,e}\) of the densities by \(g\) at fixed \(x\), averaged along the field, over their values far away,

$$
\frac{e\Phi}{T_e}\Big(1+\frac{ZT_e}{T_i}\Big)=\delta n_i-\delta n_e. \tag{9}
$$

**Far from the island.** \(g\to A(V)\,p+h(\lambda,\sigma)\) with

$$
A=\frac{n'}n+\frac{Ze\Phi'}T+\Big(V^2-\frac32\Big)\frac{T'}T. \tag{10}
$$

\(\Phi'\) is the electric field in the frame of the island. It sets the rotation: 0 for an island at rest where the electric drift vanishes, \(e\Phi'/T_e=p_e'/p_e\) for one that moves with the electrons, \(-(T_i/T_e)\,p_i'/p_i\) with the ions.

**Lost current.** The current per flux of the island is that of the passing particles,

$$
I=\int\!dx\oint\!\frac{d\xi}{2\pi}\cos\xi\Big\langle\frac{j_\parallel}b\Big\rangle, \tag{11}
$$

$$
R=\frac{I}{c\,j_0},\qquad c=-0.39626, \tag{12}
$$

\(j_0\) the current far away. \(c\) belongs to a wide island with \(j=0\) inside and the current \(j_0/(\oint\sqrt{2(\Omega+\cos\xi)}\,d\xi/2\pi\,\cdot\oint d\xi/2\pi\sqrt{2(\Omega+\cos\xi)})\)
outside, and \(16|c|=6.340\) is \(C\) of the balance. \(R\) multiplies the bootstrap current there. It contains the polarisation current,
the part of \(I\) that is not proportional to the gradients.

## Dropped terms

| Term | Reason |
|---|---|
| time to pass along \(\eta\) against that to pass the island | \(m\lvert L\rvert\ll1\). 0.1 to 0.4 in the tokamak below. `island_drive` stops at 0.5 and continues with \(1-R\propto1/w\) |
| collisions within one orbit | \(\nu_*\ll1\), banana regime |
| variation of \(\Phi\) along \(\eta\) | order \(\epsilon\) of \(\Phi\) |
| energy scattering, friction between speeds beyond momentum | changes the ion flow coefficient 1.17 by order \(\epsilon^{1/2}\) |
| change of \(G\) across the island in the magnetic drift | order \(\beta\) |
| gyroradius against \(w\) | \(\rho_i/w=\epsilon\hat\rho/q\) |
| growth of the island, sound waves | the width changes on the resistive time |
| force balance of the island around \(\varphi\) | it determines the rotation, which stays an input here |

## Solution

- Unknowns: 4 harmonics in \(\xi\), linear elements in \(p\) up to 400 half-widths, cubic elements in \(\lambda\) packed at the trapped-passing boundary, 4 speeds (Gauss-Laguerre).
- \(g(-p,-\sigma)=-g(p,\sigma)\) halves the grid. The integrals of (5) and (6) over \(p\) are exact, so momentum is conserved to rounding.
- One block-tridiagonal matrix per speed. GMRES finds the flow \(u_s\), Anderson's iteration the potential.
- 1 to 5 s for one island and rotation on 4 cores. `island_drive` takes one to a few minutes for 7 widths and 3 rotations.
- The cells in \(p\) must shrink with the harmonics: at \(\nu_*=10^{-3}\) 15 cells per
  harmonic on each side give \(R\) within 0.01 of 180 cells and 12 harmonics, 45 cells with 12 harmonics give half of it and the potential does not converge.
- The kink at the separatrix makes the error of first order in 1/harmonics. `island_share` extrapolates from half as many and returns the difference.

Reused: deflection rates of [`dk_collop`](../src/continuum/dk_collop.f90), Krylov solver, quadrature and roots of fortnum, `bootstrap_chart_surfaces`. No orbit is
integrated in time. The bounce averages are quadratures on both sides of the minimum of \(B\) with a map that resolves barely trapped orbits. `orbit_wells` integrates wells of any field but
loses accuracy there and returns no points at which \(g\) could be shifted.

## Checks

`dk_island_*`, `island_drive` and `island_width`:

| Limit | Reference | Deviation |
|---|---|---|
| no island, density gradient | rigid rotation \(-\hat\rho/2b\) | 2e-6 |
| no island, electrons on ions at rest | trapped fraction \(3D_{31}\) of `dk_mono` | 3e-5 |
| no island, ion temperature gradient | flow coefficient 1.173 of the banana regime | 5e-5 |
| \(\hat\rho=0.02\), weak diffusion | \(R=1\), deviation from -0.14 to -0.03 for \(\hat\rho=0.1\) to 0.01 | -0.045 |
| \(\hat\rho=3\) and 5, light electrons | loss of the part of the current that electrons drive | -0.08 |
| change of \(\xi\) per orbit in a field with shear and a changing \(\lvert B\rvert\) | exact guiding-centre orbits of `boozer_orbit` | 1e-7 |
| \(x\to-x\) | same \(R\) | 1e-6 |
| stellarator with \(\iota-N=\iota_\mathrm{tokamak}\) | same input | rounding |

## Results

**Orbits alone do not stop an island.** In islands narrower than the ion orbits the ions keep their gradient and flow, the electrons still lose theirs. About
55 to 60 % of the bootstrap current is lost for equal temperatures and gradients at \(\epsilon=0.1\), an island at rest.

**Rotation and diffusion set the threshold.** \(R\) for \(\epsilon=0.17\), \(\nu_*=0.05\), \(D=1\) m²/s under the DIII-D conditions below:

| full width over banana width | 16 | 9.7 | 6.9 | 5.4 | 4.0 | 3.0 | 2.2 | 1.6 | 1.1 |
|---|---|---|---|---|---|---|---|---|---|
| at rest | 0.51 | 0.54 | 0.52 | 0.49 | 0.44 | 0.40 | 0.36 | 0.32 | 0.22 |
| with the ions | 0.79 | 0.91 | 0.95 | 0.98 | 1.00 | 0.99 | 0.93 | 0.78 | 0.42 |
| with the electrons | 0.46 | 0.24 | -0.08 | -0.32 | -0.26 | -0.13 | 0.03 | 0.14 | 0.20 |

A negative \(R\) damps the island. One that moves with the electrons does not grow below about 7 banana widths.

The profiles decide which motion damps. In the [tokamak](../examples/stability/island_widths.nml) with flat density, \(D=1\) m²/s, at \(\rho=0.84\):

| full width over banana width | 1.4 | 2.4 | 4.1 |
|---|---|---|---|
| at rest | 0.30 | 0.50 | 0.67 |
| with the electrons | 0.43 | 0.50 | 0.13 |
| with the ions | -0.60 | 0.61 | 1.36 |
| error | 0.10 | 0.13 | 0.04 |

The island saturates at \(W=0.24\), 0.19 to 0.33 over the three motions and their errors, and grows from \(W=0.03\).

**Quasi-axisymmetric stellarator.** The [configuration with bootstrap current](../examples/nested-equilibrium/precise-qa-bootstrap.nml), \(n=4\), \(D=1\) m²/s,
[\(a=0.013\)](#fields-without-symmetry) at \(\rho=0.63\), 2 to 8 s per value. \(D_I\) is the index of interchange modes, unstable for \(D_I>0\):

| \(n/m\), \(\rho\) | \(D_I\) | full width over banana width | at rest | with the electrons | with the ions | error |
|---|---|---|---|---|---|---|
| 4/12, 0.34 | 0.12 | 2.2 | 0.51 | -0.30 | 1.57 | 0.04 |
| 4/11, 0.40 | 0.34 | 2.0 | 0.37 | -0.43 | 1.33 | 0.02 |
| | | 3.5 | 0.57 | -0.15 | 1.79 | 0.05 |
| 4/10, 0.49 | 0.62 | 1.8 | 0.22 | -0.50 | 1.51 | 0.03 |
| | | 3.2 | 0.48 | -0.50 | 1.46 | 0.02 |
| | | 5.5 | 0.63 | 0.02 | 1.75 | 0.07 |
| 4/9, 0.63 | 1.13 | 1.6 | 0.35 | -0.44 | 2.34 | 0.00 |
| | | 2.8 | 0.38 | -0.62 | 2.09 | 0.03 |
| | | 4.8 | 0.61 | -0.67 | 1.63 | 0.02 |
| | | 8.8 | 0.66 | 0.04 | 1.48 | 0.13 |
| | | 16 | 0.74 | 0.54 | 1.91 | 0.06 |

The islands of this equilibrium have no saturated width. It is ideally unstable even with all resonances shielded: 17 unstable directions, 14 on a coarser mesh, and \(D_I>0\) for \(0.32<\rho<0.95\).

**Polarisation current.** Part of \(R\) that is not proportional to the gradients, \(\hat\rho=0.5\), \(\epsilon=0.1\), density gradient only, \(D\tau/w^2=3\cdot10^{-3}m|L|\), no magnetic drift, \(\omega=e\Phi'n/(T_en')\): 1 moves
with the electrons, -1 with the ions.

| \(\omega\) | -3 | -2 | -1 | -0.5 | 0 | 1 | 2 |
|---|---|---|---|---|---|---|---|
| \(\nu_*=0.05\) | -0.13 | -0.02 | 0.03 | 0.03 | 0.00 | -0.08 | -0.20 |
| \(\nu_*=0.005\) | -0.28 | -0.08 | 0.02 | 0.03 | -0.02 | -0.18 | -0.50 |

- It drives the island for \(-1.6<\omega<0\) and damps it outside. The form \(-\omega(\omega+1)\) of [Imada and Wilson 2012](https://arxiv.org/abs/1203.0966) has the same sign except for \(-1.6<\omega<-1\).
- It grows towards low collisionality, theirs towards high. Their coefficient excludes the layer at the separatrix, which \(I\) contains.
- The proportional part changes more: from 1.1 at \(\omega=-1\) to 0.8 at rest and 0.5 at \(\omega=1\).

**Measured marginal widths.** The width at which \(R/W\) is largest is the last one of an island whose drive is slowly reduced. In banana widths, against DIII-D and NSTX
([La Haye et al. 2012](https://doi.org/10.1063/1.4729658), read from Fig. 11 of [Dudkovskaia et al. 2023](https://doi.org/10.1088/1741-4326/acfe8c)), with nominal machine parameters that the paper does not give:

| | DIII-D, \(q_{95}=7\) | DIII-D, \(q_{95}=4\) | NSTX |
|---|---|---|---|
| \(\epsilon\) | 0.17 | 0.23 | 0.36 |
| measured | 1.7 to 1.9, range 1.5 to 2.4 | 3.0, range 1.9 to 4.2 | 2.4 to 3.2 |
| at rest, 1, 2, 5 m²/s | < 1.1, 1.6, 2.1 | < 0.9, 1.4, 1.9 | < 0.7 |
| with the ions, 1, 2, 5 m²/s | 1.6, 2.1, 3.1 | 1.3, 1.7, 2.5 | < 0.7 |

- DIII-D, \(q_{95}=7\): inside the measured range at rest with 2 and 5 m²/s and with the ions at 1 and 2 m²/s. \(q_{95}=4\): only at 5 m²/s.
- Diffusivity and rotation were not measured, so this shows which values the data need and is no validation.
- NSTX: too narrow by a factor of 3 or more. \(\nu_*\), profiles and shape of these plasmas are not contained.
- The diffusivity of the narrow island is the largest unknown. A flux of the turbulence solver across an island would replace the input.

## Independent calculation

[`orbits.f90`](../benchmarks/island-width/orbits.f90) follows markers of ions and electrons on resolved guiding-centre orbits around the same island in the potential of the solver. They scatter in pitch at a fixed place,
and the flows that collisions restore come from the markers. Nothing is averaged over an orbit and there is no grid in \(p\), \(\xi\) or \(\lambda\). \(\epsilon=0.1\), \(\nu_*=0.05\), \(\hat\rho=1\),
\(m|L|=0.04\), \(D\tau/w^2=0.03\,m|L|\), electrons 4 times as fast as ions in both codes, \(|x|<2.5\), three runs of 40000 markers, standard error of their mean
([`orbits.py`](../benchmarks/island-width/orbits.py)):

| | orbits | `island_response` |
|---|---|---|
| \(R\) | 0.35 ± 0.04 | 0.33 |
| part of the ions | 0.046 ± 0.006 | 0.044 |
| part of the electrons | 0.30 ± 0.04 | 0.29 |

| \(x\) | density of ions, orbits | solver | of electrons, orbits | solver | current of ions, orbits | solver | of electrons, orbits | solver |
|---|---|---|---|---|---|---|---|---|
| 0.1 | 0.053 ± 0.006 | 0.051 | 0.09 ± 0.01 | 0.07 | 0.668 ± 0.004 | 0.662 | -0.06 ± 0.03 | 0.02 |
| 0.5 | 0.236 ± 0.009 | 0.235 | 0.37 ± 0.01 | 0.35 | 0.666 ± 0.002 | 0.658 | 0.01 ± 0.01 | 0.07 |
| 0.9 | 0.334 ± 0.010 | 0.335 | 0.50 ± 0.01 | 0.49 | 0.669 ± 0.005 | 0.652 | 0.12 ± 0.01 | 0.17 |
| 1.7 | 0.346 ± 0.016 | 0.365 | 0.49 ± 0.01 | 0.49 | 0.678 ± 0.012 | 0.670 | 0.16 ± 0.01 | 0.25 |

Mean over \(\xi\): density above that of the unperturbed gradient over \(n'w\), current over that of both species far away.

- \(R\) agrees within its statistical error, densities and ion current within 0.03 near the island.
- The electrons of the orbits carry 0.08 less current at every \(x\). The solver drops the collisions within one orbit, which
  lower the bootstrap current by a part of order \(\nu_*^{1/2}=0.2\). At \(\nu_*=10^{-3}\) this part is 0.03.

**The same at \(\nu_*=10^{-3}\)**, runs of 20000 markers, \(R\) with the standard error of the mean:

| \(D\tau/w^2\) over \(m|L|\) | \(w\) over poloidal gyroradius | runs | \(R\), orbits | `island_response` |
|---|---|---|---|---|
| 0.01 | 1 | 6 | 0.23 ± 0.10 | 0.22 |
| 0.01 | 0.57 | 3 | 0.21 ± 0.09 | 0.26 |
| 0.01 | 3 | 3 | -0.01 ± 0.09 | 0.15 |
| 0.003 | 0.57 | 3 | 0.43 ± 0.03 | 0.38 |
| 0.003 | 1 | 3 | 0.33 ± 0.09 | 0.35 |
| 0.003 | 3 | 3 | -0.12 ± 0.27 | 0.29 |

- The first row follows the markers for \(4560/(m|L|)\) before the average, the short runs with the same parameters for a third of it, the others for a like share of \(w^2/D\). Three such short runs gave
  0.46 ± 0.05 in the first row and an ion flow of 0.55 instead of 0.65 at \(x=0.9\), solver 0.65. The scatter between seeds does not contain this error of the start.
- The electron current of the first row is 0.09 ± 0.06, 0.12 ± 0.04 and 0.17 ± 0.04 at \(x=0.5,0.9,1.7\), solver 0.07, 0.16 and 0.23. The orbits do not
  contradict the solver at one gyroradius, but their error of 45 % does not test it closely.

## Published threshold

[Dudkovskaia et al. 2021](https://doi.org/10.1088/1361-6587/abea2e) find a drive that falls to zero at \(w=0.46\) poloidal gyroradii, at \(\epsilon=0.1\), \(\nu_*=10^{-3}\), at rest and without diffusion.
\(R\) of their Fig. 8 (reading error 0.05) and here for two diffusivities, error 0.03 and 0.1 ([`kinetics.py`](../benchmarks/island-width/kinetics.py)):

| \(w\) over poloidal gyroradius | 0.80 | 0.75 | 0.70 | 0.68 | 0.66 | 0.57 |
|---|---|---|---|---|---|---|
| published | 0.74 | 0.69 | 0.63 | 0.61 | 0.55 | 0.37 |
| \(D\tau/w^2=10^{-2}\,m|L|\) | 0.53 | 0.49 | 0.48 | 0.47 | 0.39 | 0.48 |
| \(3\cdot10^{-3}\,m|L|\) | 0.59 | 0.54 | 0.51 | 0.48 | 0.46 | 0.42 |

Assumptions of the paper switched on one at a time, \(\rho_\theta=10^{-3}\) minor radii, \(D\tau/w^2=3\cdot10^{-3}\,m|L|\), 8 harmonics and 120 cells on each side:

| \(w\) over poloidal gyroradius | 0.46 | 0.57 | 0.8 | 1 | 2.5 | 10 |
|---|---|---|---|---|---|---|
| this solver | 0.56 | 0.57 | 0.60 | 0.61 | 0.60 | 0.51 |
| no potential | 0.57 | 0.59 | 0.62 | 0.63 | 0.62 | 0.54 |
| electrons without electric drift | 0.56 | 0.57 | 0.60 | 0.62 | 0.63 | 0.56 |
| \(\nu\propto V^{-3}\) | 0.57 | 0.57 | 0.61 | 0.63 | 0.63 | 0.53 |
| drive from the current averaged on the surfaces (1) | 0.58 | 0.58 | 0.60 | 0.62 | 0.61 | 0.52 |
| current only for \(\lvert x\rvert<3\) | 0.55 | 0.56 | 0.59 | 0.61 | 0.60 | 0.51 |
| \(\partial\ln B/\partial\rho=1\) for the mean \(\lvert B\rvert\) | -0.48 | -0.51 | -0.61 | -0.72 | -1.40 | -1.82 |
| the same, drive from the averaged current | 0.25 | 0.28 | 0.36 | 0.47 | 1.14 | 1.88 |
| the same, \(D\tau/w^2=3\cdot10^{-4}\,m|L|\) | 0.09 | 0.07 | 0.09 | 0.14 | 0.59 | 1.22 |
| part of the ions in the last row | -0.12 | -0.12 | -0.09 | -0.01 | 0.65 | 1.42 |

- No single assumption produces the zero. Potential, electron model, collision law, definition of the drive and the place where the far gradient is matched change \(R\) by at most 0.05 each.
- Three together come close: the mean \(|B|\) changes across the island, the drive uses the averaged current, and diffusion vanishes. The part of the ions is then zero at one gyroradius and \(R\) falls from
  1.2 for wide islands to 0.1 for narrow ones. The electrons keep it positive.
- The paper states \(\partial\ln B/\partial\rho=0\) for Fig. 8, while the shifts of the drift islands in its Figs. 1 and 2 correspond to about 1.
- (11) contains the current that varies on a surface of the island, the averaged current does not. With a changing mean \(|B|\) the two have opposite signs.

## Fields without symmetry

`island_surface` returns the part \(a\) of \(|B|\) without the symmetry over the modulation of the symmetric part. The solver ignores it, and results are unchecked for \(a>0.1\). Expected error of \(R\): the fraction of
additional trapped particles, \(\sqrt a\) of the symmetric one. A general field needs wells that differ from field line to field line, whose particles drift across the
surfaces, and \(|B|\) that depends on \(\xi\). Both need the action of every well as Hamiltonian in (4) instead of (5).

## Open

- Rotation of the island from the balance of forces.
- Polarisation current outside of the separatrix layer alone, for the published limits of its size.
- \(D\to0\) at low collisionality, where layers thinner than the grid form at the separatrix.
- Longer runs of the markers at \(\nu_*=10^{-3}\) for widths of 0.57 and 3 gyroradii.

## Sources

- Equations of the same kind in a tokamak: Dudkovskaia et al. 2021 and 2023, [Imada et al. 2019](https://doi.org/10.1088/1741-4326/ab00ba).
- Ion current inside narrow islands: [Poli et al. 2002](https://doi.org/10.1103/PhysRevLett.88.075001).
- Polarisation current: Imada and Wilson 2012.
