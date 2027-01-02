# Ions heated by ion cyclotron waves

Waves at the gyrofrequency of a few ions, or at one of its harmonics, drive them to energies far above the temperature of the plasma. What is their velocity distribution, and to whom do they
give the power? `tail_solve` (`src/mhd/ic_tail.f90`) finds the steady balance between heating and collisions, averaged over the orbits on a flux surface.

## Equation

$f$ depends on the speed $v$ and on $x=|v_\parallel|/v$ where the field of the surface is lowest, $B_0$. It is even in $v_\parallel$: waves of both directions in equal parts. With $b=B/B_0$
the ion has $|v_\parallel|/v=\xi=\sqrt{1-(1-x^2)b}$ elsewhere. For every test function $g$

$$4\pi\int_0^\infty\!\!dv\int_0^1\!\!dx\;v^2w_1\Big(C_ef_v+C_ff\Big)g_v+C_s(1-x^2)w_2f_xg_x+v^2D\,(Lf)(Lg)=0,\qquad \int f\,d^3v=n. \tag{1}$$

**Orbits.** $\langle\cdot\rangle$ is the average over the volume of the surface, over the part that the ion reaches:

$$w_1=x\Big\langle\frac b\xi\Big\rangle,\qquad w_2=\frac1x\langle\xi\rangle,\qquad w_3=x\langle b\xi\rangle. \tag{2}$$

$4\pi v^2w_1$ is the volume in velocity space, $w_3$ gives the pressure along the field. The field is linear between the points of the surface, where (2) has closed integrals.

**Collisions** with Maxwellians $\beta$ of the thermal speed $v_\beta=\sqrt{2T_\beta/m_\beta}$, $y=v/v_\beta$, $G=[\mathrm{erf}\,y-y\,\mathrm{erf}'y]/2y^2$ and
$\Gamma_\beta=n_\beta Z^2Z_\beta^2e^4\ln\Lambda_\beta/4\pi\varepsilon_0^2m^2$ [1]:

$$C_e=\sum_\beta\frac{\Gamma_\beta G}v,\qquad C_f=\sum_\beta\frac{2m}{m_\beta}\frac{v}{v_\beta^2}\frac{\Gamma_\beta G}v,\qquad C_s=\sum_\beta\frac{\Gamma_\beta}{2v}(\mathrm{erf}\,y-G). \tag{3}$$

Collisions of the heated ions with each other are left out.

**Wave.** A kick of energy $\Delta\mathcal E$ at the harmonic $n$ changes the magnetic moment by $nZe\,\Delta\mathcal E/m\omega$. With $b_r=m\omega/nZeB_0$ [2]

$$L=\partial_v-\frac{1/b_r-(1-x^2)}{vx}\partial_x,\qquad
D=\frac\pi4\Big(\frac{Ze}m\Big)^2x\Big\langle\frac b\xi\,(1-\xi^2)\,\big|E_+J_{n-1}+E_-J_{n+1}\big|^2\,\delta(\omega-n\Omega-k_\parallel v_\parallel)\Big\rangle, \tag{4}$$

$E_\pm=(E_1\pm iE_2)/\sqrt2$, with $k_\perp v_\perp/\Omega$ as argument of the Bessel functions and half of the sum over both signs of $v_\parallel$. The electric field along $\mathbf B$ is left out. An ion that turns on the resonance stays there for a finite time.
The rate of change of the phase $\dot\phi=\omega-n\Omega-k_\parallel v_\parallel$ enters (4) as $1/|\ddot\phi|$ and is limited by the integral of Airy,

$$|\ddot\phi|\ge\frac{|\dddot\phi|^{2/3}}{2^{5/3}\pi\,\mathrm{Ai}(0)^2}. \tag{5}$$

Both passages next to the turning point count with this limit, which on the point itself is twice the coherent value $4\pi^2(2/|\dddot\phi|)^{2/3}\mathrm{Ai}(0)^2$. Without any limit the
integral over the pitch would be that of the exact $\mathrm{Ai}^2$. The limit lowers it, the less the higher it is. With half of it the split of a given power changes by 0.3 % in the cases of
`converged`, and the squared amplitude that this power needs by 7 %, which is an estimate of the error of (4) and (5).

**Powers.** $g=mv^2/2$ in (1) gives the absorbed power and that to every species. The balance holds to rounding. Instead of the amplitudes the absorbed power can be given, which sets their
common factor.

**Discrete form.** Polynomials of degree 4 on elements in $v$ and $x$, with an edge at the pitch between trapped and passing ions, and a direct banded solution.
`largest` of the result is $f$ at the end of the mesh over $f(0)$. Ions at the second harmonic reach higher energies than at the first: a mesh that ends where $f/f(0)$ = 3e-4 loses 3 % of their energy.

## Together with the wave

`ion_cyclotron` solves (1) for every species marked with `tail` in every shell of the plasma, with the surface, the plasma and the field of the wave in the middle of the shell. The power
is what the species absorbs there, so that no power is lost between the two equations. $E_+$ and $E_-$ come from the full wave along the surface, $k_\perp$ from the gradient of $E_+$, and
$k_\parallel$ is that of the toroidal mode. The pressures of the solution give the two temperatures of the species in the next wave, until the largest temperature changes by less than
0.1 %.

The field that (1) needs for the given power is printed over the field of the wave, squared. It would be 1 in every shell if both equations absorbed at the same place. With the power going to
zero in the tokamak of the [comparison with AORSA](ion-cyclotron-waves.md#comparison-with-another-code) it is 0.8, 1.5 and 2.2 in the three inner shells, where 88 % of the power of the
hydrogen is absorbed (48 × 48 waves, $\nu$ = 0.005), and up to 5 outside, where only the width by $\nu$ reaches the resonance. Causes are the poloidal part of $k_\parallel$, which (4) leaves out, and $\nu$. The ratio tells where the shape of the tail, but not its power, is uncertain.

`tail_profiles` gives the [profiles for the transport](fast-ions.md#profiles-for-the-transport): power to electrons and ions, and the pressures above those at the temperature of the
input. The heated ions stay in the density of the plasma.

1 MW at the gyrofrequency of 5 % hydrogen in the tokamak of `examples/ion-cyclotron/tail.nml`:

| Waves, shells | Share of H without tail | with tail | H to electrons, MW | to ions, MW | Energy of the tail, MJ |
|---|---|---|---|---|---|
| 32 × 32, 10 | 0.568 | 0.628 | 0.383 | 0.245 | 0.0281 |
| 48 × 48, 10 | 0.567 | 0.627 | 0.383 | 0.244 | 0.0281 |
| 64 × 64, 10 | 0.568 | 0.627 | 0.383 | 0.244 | 0.0281 |
| 48 × 48, 20 | 0.567 | 0.628 | 0.395 | 0.233 | 0.0292 |

## Limits

With fast scattering $f$ is isotropic. Heating at the gyrofrequency with small Larmor radius and the power density $P$ gives [3]

$$-\frac{d\ln f}{dv}=\frac{\sum_\beta\Gamma_\beta G\,2m/(m_\beta v_\beta^2)}{\sum_\beta\Gamma_\beta G/v+P/3mn}. \tag{6}$$

Slow ions with the electrons as their only partner lose energy with the time

$$t_s=\frac{3(2\pi)^{3/2}\varepsilon_0^2\,m\,T_e^{3/2}}{\sqrt{m_e}Z^2e^4n_e\ln\Lambda}:\qquad W=\tfrac32nT_e+\tfrac12Pt_s, \tag{7}$$

for every distribution. In a uniform field the kicks act across it, and $p_\parallel=nT_e$, $p_\perp=nT_e+\tfrac12Pt_s$.

## Checks

| Test `ic_tail_*` | Independent solution | Difference |
|---|---|---|
| `isotropic` | (6) with the drag of the slower particles by quadrature, 5 to 400 keV | 5e-5 |
| `absorption` | $\tfrac12\omega\varepsilon_0\mathrm{Im}\,\mathbf E^*\cdot\chi\mathbf E$ of a Maxwellian, averaged over the surface, harmonics 1, 2, 3 | 1e-4, 2e-4, 5e-4 |
| `steady` | (7) at 3.4 and 25 times the thermal energy | 0.2, 2.5 % |
| `steady` | the same with the terms of second order in $v/v_e$, (8) | 1e-5, 6e-4 |
| `anisotropic` | both pressures in a uniform field | 0.1, 0.2 % |
| `moment` | (9) in a field that varies by 50 % along the line, resonance at 2.9 and 3.3 T | 0.08, 0.03 % |
| `weights` | (2) by a smooth quadrature, passing and trapped | 6e-5 |
| `converged` | mesh with twice the steps that ends at 1.5 times the energy: energy and power to electrons, harmonics 1, 2 | 0.1 % |
| `slopes` | derivatives against differences of two solutions, for given power and for given amplitudes | 5e-8 |
| `slopes` | derivatives of (7) in $P$, $T_e$, $\ln\Lambda$ and $n_e$ | 0.3 to 0.6 % |
| `ion_cyclotron_tail_weak` | 1 W: the shares of the wave stay those of the Maxwellian | 3e-5 |
| `ion_cyclotron_tail_profiles` | profiles for the transport against the absorbed power and the ledger | 1e-8 |
| the same | power to the electrons in the four inner shells against $2W/\tau_s$ with the slowing-down time of Spitzer, for any distribution slower than the electrons | 3 % |

(7) leaves out terms of the order $v^2/v_e^2$. Friction and diffusion on the electrons fall as $1-\tfrac35v^2/v_e^2$, which adds to the energy

$$\Delta W=\frac n{v_e^2}\Big(\frac35\,\frac m2\langle v^4\rangle-\frac32T_e\langle v^2\rangle\Big). \tag{8}$$

With the moments of the distribution found this is 0.22 and 2.54 %, the whole difference to (7). In `anisotropic` and `moment` the tolerance is three times the order of these terms.

A kick at the resonant field $B_r=m\omega/nZe$ adds $\Delta\mathcal E/B_r$ to the magnetic moment $E_\perp/B$, and slow electrons heat the motion across the field to $T_e$ at every place. With
$\langle\cdot\rangle$ as the average over the volume of the surface,

$$\Big\langle\int\frac{E_\perp}Bf\,d^3v\Big\rangle-T_e\Big\langle\frac nB\Big\rangle=\frac{Pt_s}{2B_r}. \tag{9}$$

It checks the direction of the kicks and the scattering of passing and trapped ions, which (7) does not feel.

`absorption` compares two derivations of the same resonance: (4) and the [susceptibility of the wave equation](ion-cyclotron-waves.md#response-of-the-plasma). They share the Maxwellian and the linear theory.

## Derivatives

The solution of (1) is a smooth function of densities, temperatures and amplitudes while the mesh stays. With the matrix $A=C+FH$ of collisions and heating, $F$ the factor on the squared amplitudes,

$$A\,\delta f=-(\delta C+\delta F\,H)f,\qquad \int\delta f\,d^3v=\delta n,\qquad \delta(F\,g\cdot f)=\delta P, \tag{10}$$

with the absorbed power $F\,g\cdot f$. $A$ is already factored, so that all derivatives together cost less than the solution. `tail_solve` returns them in `slopes`: energy, both pressures, $F$ and the power to every background,
each in $n$, in $P$ (or in $F$ with given amplitudes) and in density, temperature and Coulomb logarithm of every background. The mesh is that of the solution. In `slopes` of the tests with 5 % hydrogen and
0.5 MW/m³ the energy grows as $P^{1.47}$, and the power to the electrons as $P^{1.55}$.

## Open points

- Orbits without width: the losses of ions on wide orbits and their shift across the surfaces are left out.
- One wave number along the field for each wave, the same on the whole surface.
- Collisions of the heated ions with each other, which make a dense minority more Maxwellian.
- No comparison with another Fokker-Planck code or with a measured distribution.

## Sources

1. P. Helander, D. J. Sigmar, Collisional Transport in Magnetized Plasmas, Cambridge 2002, chapter 3
2. C. F. Kennel, F. Engelmann, Phys. Fluids 9 (1966) 2377. The direction of the kick is proved with FortSym in `gen/gen_ion_cyclotron.f90`
3. T. H. Stix, Nucl. Fusion 15 (1975) 737
