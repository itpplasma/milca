# Steady plasma

Which temperatures, density, current and nested equilibrium belong together in a tokamak or stellarator with given
heating?

Use: [nested equilibrium](../doc/user/nested-equilibrium.md#steady-plasma). Code: `src/import/steady_plasma.f90`,
`src/import/state_stability.f90`, `app/nested_equilibrium.f90`.

## Model

$s$: normalised toroidal flux, $\rho=\sqrt s$, $\iota$: rotational transform, $I(s)$: enclosed toroidal current, $\langle\cdot\rangle$:
flux-surface average, $2\pi\psi$: toroidal flux, $2\pi I_\theta/\mu_0=I$, $G$: average of the toroidal covariant component of $B$.

| Unknown | Equation |
|---|---|
| surfaces, $\iota$ | $J\times B=\nabla p$ with $p$ and $I$ given ([map](spline-fourier-map.md)) |
| $T_e,T_i,n_e$ | [steady transport](profile-transport.md) (P1) on these surfaces |
| $p$ | $n_eT_e+\sum_jn_jT_i$ and the [fast ions](#fast-ions) |
| $I$ | $dI/ds+\mu_0p'I/\langle B^2\rangle=2\pi\psi'\langle j\cdot B\rangle/\langle B^2\rangle$, (4) with $p_\parallel\ne p_\perp$ |

The parallel current is the sum of the [bootstrap current](bootstrap-current.md), a prescribed driven current, that of [beams](#beams) and the ohmic one,

$$
\langle j\cdot B\rangle_\Omega=\sigma\,\frac{V_L}{2\pi}\langle B\cdot\nabla\varphi\rangle
=\sigma\,\frac{V_L}{2\pi}\,\frac{\langle B^2\rangle}{G+\iota I_\theta}. \tag{1}
$$

In steady state $\partial_tB=0$, so the loop voltage $V_L$ is the same on every surface. The total current sets it. $\sigma$ is
the conductivity of Spitzer times the factor (17), (18) of Redl et al. for trapped electrons
([reference](bootstrap-current.md#references)). Between two surfaces the electric field heats the electrons with

$$
\delta P_\Omega=V_L\,\delta I. \tag{2}
$$

The bootstrap and driven currents dissipate nothing, so $\eta j^2$ with the total $j$ would be too large, by 60 % in the example.

**Sawteeth.** Below $q=1$ they flatten the current of a tokamak repeatedly. Their average is taken as
$I\le I(\iota=\iota_{\max})$ with $\iota_{\max}=$ `sawtooth_iota`. Outside this region $I$ is unchanged, because reconnection conserves
the current within the surface where $q=1$. The limit leaves out the mixing of heat and the region beyond that surface.

**Effective charge.** $Z_{\rm eff}$ of the bootstrap current and the conductivity is that of the transport: impurity, helium ash, mixture of isotopes
and the mean of tungsten over the radius. Its variation with the radius is left out.

Dropped: rotation, current driven by $\nabla\psi$ in islands, diffusion of the current in time
([current diffusion](current-diffusion.md)).

## Fast ions

**Alpha particles** join with `fast_alphas` (default). They slow down on the surface of their birth, $P_e$ their power into the
electrons and $\tau_s$ their [slowing-down time](neutral-beams.md#slowing-down):

$$
p_\alpha=\tfrac13P_e\tau_s . \tag{3}
$$

The other charged products of a [fuel mixture](fuel-mixture.md) add their pressures with their own $P_e$ and $\tau_s$.

**Other fast ions** enter with the surface averages $p_\parallel(\rho)$, $p_\perp(\rho)$ in `fast_rho`, `fast_parallel`,
`fast_perpendicular`, for example from [`neutral_beam`](neutral-beams.md). Their $p_\perp-p_\parallel$ is carried by the species $h(s,B)$ of the
[anisotropic equilibrium](spline-fourier-map.md#anisotropic-pressure) with the given $T_\perp/T_\parallel$ (`hot_anisotropy`) and $B_c$
(`hot_critical_field`), and the rest is isotropic. Both averages are met on every surface, to `fast_missed` for the fit of
$p_\perp-p_\parallel$ in $s$. $T_\perp/T_\parallel$ and $B_c$ only set how the pressure varies along a surface.

With $\tau=1-\mu_0(p_\parallel-p_\perp)/B^2$, the current $I$ and $G$ of $\tau B$, $h_s=\partial h/\partial s$ at fixed $B$ and the helicity $N$ of $|B|$,

$$
\frac{dI}{ds}+\frac{\mu_0\langle p'+h_s\rangle}{\langle\tau B^2\rangle}I
=\frac{2\pi\psi'\langle\tau^2j\cdot B\rangle}{\langle\tau B^2\rangle}, \tag{4}
$$

$$
\langle\tau^2j\cdot B\rangle=\langle j\cdot B\rangle r
-\frac{G+NI}{(\iota-N)\psi'}\Big[\langle p'+h_s\rangle-r\Big\langle\frac{p'+h_s}{\tau^2}\Big\rangle\Big],\qquad
r=\frac{\langle\tau B^2\rangle}{\langle B^2/\tau\rangle}. \tag{5}
$$

(4) follows from $(\nabla\times\tau B)\times B=\mu_0(p'+h_s)\nabla s$ averaged over a surface, (5) from
$\nabla\cdot\nabla\times\tau B=0$. (5) is exact in a tokamak and with quasi-symmetry. Bootstrap coefficients, ohmic heating $V_L\,\delta I$ and
transport ignore $\tau-1$. The output holds the smallest $\tau$ (`firehose_margin`) and $1+\mu_0(\partial p_\perp/\partial B)/B$
(`mirror_margin`). Below zero the species has no equilibrium of this kind.

### Beams

`fast_ion_files` lists tables of [`neutral_beam` or `alpha_orbits`](fast-ions.md#profiles-for-the-transport) on equal shells. Their sum gives

| Part | Enters |
|---|---|
| $p_e$, $p_i+p_{th}$ | heating of electrons and ions, each shell uniform in $\rho^2$, so that the power inside of the edge of the transport is exact |
| particles | source of the density where it is calculated |
| $p_\parallel$, $p_\perp$ | pressure as above |
| current with the electrons that the ions drag | $\langle j\cdot B\rangle$ next to the bootstrap current. The loop voltage completes the rest |

- A table of alpha particles needs `fast_alphas = F` and `model%alpha_confined = 0`, or they count twice.
- Reactions of the ions with the plasma, in the table, add to the fusion power and its charged products to the heating. Those of `neutral_beam` need `ion_mass` of one isotope. The same beam
  gives the same heat and reactions in [`profile_transport`](neutral-beams.md#analytical-limits) where the births are the same.
- The ions of the table take the place of thermal ones, so that the charges still add up to $n_e$. Their density is linear between the centres of the shells. More of them
  than the impurities leave room for stop the program. The output `ion_density` holds the thermal ions that remain.
  The drift-kinetic solver instead of the fit for the bootstrap current keeps one neutral species of thermal ions.
- The tokamak below loses 2.7 % of its thermal ions on average, but up to 73 % at $\rho=0.02$ with 80 shells and 47 % with 20. The fast ions stay on the surface of their birth,
  which peaks their density where the beam crosses the axis. Real orbits, about
  $(\rho_L/R_0)^{2/3}R_0=11$ cm wide there, spread them. The quantities of the table below change by less than 1 % between 20 and 80 shells.
- Alpha particles of `fast_alphas` have a pressure but displace no ions. In the [ITER example](#example) their 56 MJ at a mean of 1.3 MeV hold 0.6 % of the charge of the electrons. A table of
  `alpha_orbits` displaces them.
- The table belongs to the equilibrium and profiles that made it. Both programs in turn
  ([script](../benchmarks/steady-plasma/beam_loop.py)) settle in four passes to 1e-4, each ten times closer than the one before.

[Tokamak](../examples/steady-plasma/beam.nml) with $R_0=1.7$ m, 2 T, 1 MA, 1 MW to the electrons and 2 MW of deuterium at 75 keV, 80 shells:

| Quantity | without the beam | with it |
|---|---|---|
| $T_e(0)$, $T_i(0)$ | 3.62, 1.82 keV | 3.85, 3.33 keV |
| thermal energy, fast ions | 223, 0 kJ | 260, 58 kJ |
| bootstrap, driven current | 112, 0 kA | 121, 89 kA |
| loop voltage | 0.396 V | 0.324 V |
| magnetic axis | 1.7666 m | 1.7819 m |

The driven current is 0.98 % above that of `neutral_beam`, which leaves out the current across the field that closes $\langle j\cdot B\rangle$. Its factor
$\exp[\mu_0(p-p_{\rm edge})/\langle B^2\rangle]$ gives 0.89 %. With 20 shells the excess is 1.3 %, and no quantity of the table changes by more than 1 %.

The quasi-axisymmetric stellarator of [the next section](#when-an-isotropic-pressure-is-enough) with 10 MW of deuterium at 500 keV more (`stellarator` in the script): 411 kJ of fast ions, 0.14 % less in the plasma
than in the table, and a driven current of 6.3 kA next to 420 kA of bootstrap current, 0.26 % above `neutral_beam` with 0.22 % expected.

### When an isotropic pressure is enough

The force balance along a surface contains $h_s$ and $1/B^2$. To first order in the variation of $B$,

$$
\delta\,\frac{p'+h_s}{B^2}=-\frac{2\,\delta B}{B^3}\Big(p'+\frac{p_\parallel'+p_\perp'}2\Big), \tag{6}
$$

so the isotropic pressure $(p_\parallel+p_\perp)/2$ drives the same currents, not the mean $(p_\parallel+2p_\perp)/3$. It acts for
`hot_anisotropy = 1`.

Displacement of the magnetic axis by beam ions with $p_\parallel+p_\perp=200$ kPa $(1-\rho^2)^2$ in the ITER example and 100 kPa in the quasi-axisymmetric stellarator
of [`precise-qa-bootstrap.nml`](../examples/nested-equilibrium/precise-qa-bootstrap.nml) at 5.9 T with 50 MW
([script](../benchmarks/steady-plasma/fast_ions.py)). $B_c$ over the root mean square field is 0.7 and 1:

| $T_\perp/T_\parallel$ | ITER, $p_\parallel\ne p_\perp$ [mm] | $(p_\parallel+p_\perp)/2$ | $(p_\parallel+2p_\perp)/3$ | stellarator [mm] | $(p_\parallel+p_\perp)/2$ | $(p_\parallel+2p_\perp)/3$ |
|---|---|---|---|---|---|---|
| 0.25 | 14.6, 14.6 | 13.4 | 10.8 | 55.7, 55.7 | 55.1 | 43.9 |
| 0.5 | 14.3, 14.3 | 13.4 | 11.9 | 55.5, 55.4 | 55.1 | 48.8 |
| 2 | 12.1, 12.6 | 13.4 | 14.9 | 54.5, 53.1 | 55.1 | 61.4 |
| 4 | 10.7, 10.9 | 13.4 | 16.1 | 54.1, 49.6 | 55.1 | 66.4 |
| 8 | 9.7, 8.9 | 13.4 | 16.9 | 53.5, 42.6 | 55.1 | 69.8 |

- $(p_\parallel+p_\perp)/2$ is enough for the equilibrium to 11 % of what the fast ions do for $T_\perp/T_\parallel$ between 0.25 and 2. Alpha
  particles lie there, beams where $p_\perp/p_\parallel$ of their slowed-down ions does. In ITER the remaining error of $\iota$ at the edge is below 4e-4.
- Beams across the field and ions heated at a resonance, $T_\perp/T_\parallel\ge4$, need the anisotropic equilibrium. The error is 23 to 51 % in the tokamak. In the
  stellarator it depends on $B_c$, 2 to 30 %.
- The mean pressure is wrong by 12 to 90 %.

## Stability of the state

Each file of `stability_files` is an input of [`mhd_stability`](../doc/user/mhd/stability.md) for one family of modes: ideal with a
fixed or free edge, with an ideal or resistive wall, resistive, vertical ($n=0$) or ballooning. `state_stability` runs it on the solved map and returns
its largest growth rate $\gamma$ and $\partial\gamma$ in $p(s)$, $I(s)$ or $\iota(s)$, the edge, the toroidal flux, the density,
the resistivity and the conductance of the wall. One eigenvector, the [gradient in the flux coordinates](stability-flux-coordinates.md#derivatives-of-the-growth-rate) and one
[adjoint solve of the equilibrium](spline-fourier-map.md#derivatives-in-the-data) give all of them.

**Marginal point.** `stability_margin` multiplies the pressure, both species together, or $I$ with a factor $f$ until

$$
\gamma^2(f)=\delta\,(v_A/R_0)^2\ \text{(ideal modes)},\qquad \gamma^2(f)=0\ \text{(ballooning modes)} \tag{7}
$$

by Newton steps with $\partial\gamma^2/\partial\ln f$, and by bisection where the mode is stable and has no eigenvalue. $\delta$ is the input `delta`.
For a quantity $x$

$$
\frac{\partial\ln f}{\partial x}=-\frac{\partial G/\partial x}{\partial G/\partial\ln f},\qquad G=\gamma^2-\delta\frac{v_A^2}{R_0^2}
\ \text{or}\ \gamma^2. \tag{8}
$$

$v_A^2$ takes its change with the flux and the density, not that of $B_0$ and $R_0$ at the axis with pressure and current.

- Near the limit $-\gamma^2$ lies next to the stable spectrum at zero, where the search for the eigenvector stalls. The number of eigenvalues below a
  bound then brackets $\gamma^2$ to 1e-3, and an inverse iteration from the bracket gives the mode (`ideal_families_slow_modes`, where the eigenvalue falls by a factor of 2e8).
- With a resistive wall or passive coils the limit is that without them: their currents are proportional to $\gamma$ and vanish at $\gamma=0$. Above it the plasma is unstable on the
  time of the wall, up to the limit with an ideal wall. Feedback coils are refused.
- With a free edge between coils the currents of the coils stay as they are, while $p$ or $I$ changes. The plasma moves, so this limit differs from that of a fixed edge. $f$ may belong to
  one end of an unstable range between two currents.
- The derivatives hold profiles and current as given. The answer of transport and bootstrap current to them is left out.
- Cells packed at a rational surface (`pack_iota`) move with it. The derivative is that at fixed cells and differs by the error of the mesh, 2e-4 in the
  test case.
- The pressure at a free edge counts as zero. In the ITER example it is 0.2 % of that on the axis.
- A resistive search finds the mode nearest to its start value, which need not be the fastest. Without convergence it is repeated from 0.03 to 30 times `growth`
  and then stops. Without a mode between 0.03 and 2 times `growth` it is repeated from ten times `growth`, and the state counts as stable if
  that search finds none either. Rates below 0.03 `growth` are not seen.
- Ballooning modes, and the charts `boozer` and `hamada`, need an isotropic pressure.

| Test, circular tokamak with $R_0/a=3$ | Reference | Deviation |
|---|---|---|
| `state_stability_kink`, external (2,1) mode, derivatives in $p$, $I$, flux, density | differences of fourth order between solved states | below 2e-5, the error of the vacuum on 48 x 12 points |
| `state_stability_hot`, the same with half of the pressure at $T_\perp=2T_\parallel$ | the same | below 2e-5 |
| `state_stability_wall`, the same inside a resistive wall | the same | below 6e-5 |
| `state_stability_tearing`, (2,1) mode, also in the resistivity | the same | below 3e-5, for the small ones in $p$ and the density 3e-4, the rounding of the search |
| `state_stability_ballooning` | the same | below 3e-6 |
| `state_stability_vertical`, $n=0$, elongation 1.6, uniform current, $R_0/a=20$ and 40 | straight ellipse, $\gamma=\iota\,(1-a/b)^{1/2}\,v_A/R_0$ | 6e-4 extrapolated in $(a/R_0)^2$, $\partial\ln\gamma/\partial\ln(I,\Phi,\rho)=(1,0,-1/2)$ to 1e-5 |
| `spline_fourier_current_sensitivity_kink`, free boundary with coils, all data at once | the same | 4e-5 |
| `state_stability_margin`, ballooning limit in $p$ and $I$, kink limit in $p$ | states at $f\pm1$ %, (8) against the factors of other states | stable on one side, unstable on the other, 1e-4, 2e-4 and 4e-3 |
| the same | scaling of ideal MHD, $\partial\ln p_c/\partial\ln I+\partial\ln p_c/\partial\ln\psi=2$ | below 1e-3 |
| `state_stability_passive`, wall of 1e3 and 1e4 S | growth with the wall at $f\pm3$ % | stable below, $\gamma$ over the conductance above to 0.4 % |
| `spline_fourier_current_sensitivity_margin`, kink limit in $I$ between coils | states at $f\pm1$ %, limits at $p\pm1.5$ % | stable below, unstable above, 1.4 % in $\partial\ln f/\partial\ln p$ with 3.7 % from the accuracy of the limits |

**Pressure limit.** Tokamak with $R_0=1$ m, $a=0.33$ m, elongation 1.6, 360 kA and $p=p_0(1-s)^2$, $n=1$, no wall. DCON, whose solution is
[independent](stability-benchmarks.md#vacuum-matrix-and-beta-limit-against-dcon-and-gpecjl), finds the limit at $p_0=30.02$ kPa
([script](../benchmarks/state-stability/pressure_limit.py)):

| $\sqrt\delta$ | $p_0$ [kPa] | difference to DCON |
|---|---|---|
| 3.2e-3 | 30.25 | 0.77 % |
| 1e-3 | 30.15 | 0.44 % |
| 0, linear in $\gamma$ | 30.11 | 0.29 % |

The last step of the search changes $p_0$ by 2e-4, 96 instead of 144 cells by 4e-4. $\partial\ln p_0/\partial\ln I=3.36$ at the limit.

**Current.** The same tokamak at 200 to 440 kA against the energies of free modes $n=1$ of GPEC.jl ([script](../benchmarks/state-stability/gpec_limit.py)), which reads the surfaces of
the states at 0.9 to 1.1 times the limit. $\beta_N=\beta aB/I$ with the volume average of the pressure. $p_0$ with $\delta=10^{-5}$, and $\delta\to0$ linear in $\gamma$:

| $I$ [kA] | $q$ at the edge | $p_0$ [kPa], $\delta=10^{-5}$ | $\delta\to0$ | GPEC.jl | difference | $\beta_N$ [%] |
|---|---|---|---|---|---|---|
| 200 | 6.66 | 13.60 | 13.52 | 13.45 | 0.5 % | 2.07 |
| 260 | 5.05 | 20.62 | 20.51 | 20.48 | 0.2 % | 2.39 |
| 320 | 4.06 | 28.05 | 27.89 | 27.85 | 0.2 % | 2.62 |
| 360 | 3.55 | 30.26 | 30.11 | 29.99 | 0.4 % | 2.50 |
| 400 | 3.22 | 40.86 | 40.66 | 40.60 | 0.1 % | 3.02 |
| 440 | 2.77 | 19.36 | 18.95 | 18.39 | 3 % | 1.30 |

- The limit does not grow with $I$ alone. $\beta_N$ lies between 2.1 and 3.0 above $q=3$ at the edge and falls to 1.3 below.
- At 440 kA $\partial\ln p_0/\partial\ln I=-18$, so the difference of 3 % is 0.2 % in the current.
- With $q$ just below 5 at the edge, at 0.9 times the limit of 260 kA, GPEC.jl finds a weakly unstable mode of the edge, and stability again at 0.97. The table holds the last change to unstable.
- At 200 kA $\iota=0.5$ lies outside of the plasma and no cells are packed. With 192 or 384 cells packed at $\iota=0.2$, 1/4 and 1/3, 0.9 $p_0$ stays stable with $\delta=10^{-6}$, and $\gamma^2$ at 1.1 $p_0$ changes by less than 1e-3.
  Cells packed at $\iota=1/3$ alone leave a mode (3, -1) with $\gamma^2=$ 1.9e-7, 8.1e-7 and 3.3e-6 $v_A^2/R_0^2$ for 192, 384 and 768 cells. It is the [round-off of the continuum at zero](stability-flux-coordinates.md#family-spectrum): four times
  larger for half the cell width, and the same within 15 % at 0.5 $p_0$, with a fixed edge, twice the radial elements of the state or 401 to 3201 surfaces.
- Energies of GPEC.jl with 12 or 16 harmonics beyond the resonant ones, an accuracy of 1e-3 or 1e-4 and the edge at a flux of 0.9999 or 0.999 move its limit by 2e-4, at 440 kA by 1 %.

**The limit with fast ions.** 40 % of the pressure belong to fast ions with $T_\perp/T_\parallel$ at $B_c=1$ T, the field on the axis. $P$ is the volume average of
$(p_\parallel+p_\perp)/2$ at the limit, 10.84 kPa with the thermal plasma alone. Columns 3 and 4: change of $P$ if the surface averages
of the isotropic pressure replace the fast ions:

| $T_\perp/T_\parallel$ | $P$ [kPa] | $(p_\parallel+p_\perp)/2$ | $(p_\parallel+2p_\perp)/3$ |
|---|---|---|---|
| 0.25 | 11.86 | -8.8 % | -0.9 % |
| 0.5 | 11.66 | -7.1 % | -2.6 % |
| 2 | 10.98 | -1.5 % | -4.5 % |
| 4 | 10.67 | +1.0 % | -4.5 % |

- Fast ions along the field raise the limit by up to 9 %, those across it lower it by 2 %. The isotropic pressure that gives the right
  equilibrium misses the first part and errs to the safe side there.
- An isotropic pressure is thus enough for the limit to 9 %. The next digit needs $p_\parallel\ne p_\perp$ in the modes as well.
- The fast ions follow the field here. Their kinetic response is left out.

**ITER example.** Growth rates of [the state below](#example), $n=1$, with 10, 20 and 40 radial elements of the equilibrium:

| Input | Mode | 10 | 20 | 40 |
|---|---|---|---|---|
| [`iter-kink`](../examples/steady-plasma/iter-kink.nml), ideal, no wall | $(1,-1)$ on the plateau of $q=1$ | 7.30e4 1/s | 6.77e4 1/s | 6.51e4 1/s |
| the same with a resistive wall at 1.3 $a$, 7e7 S | $(1,-1)$ | 6.17e4 1/s | 5.94e4 1/s | 5.80e4 1/s |
| [`iter-tearing`](../examples/steady-plasma/iter-tearing.nml), $\eta=10^{-7}$ | | 44.3 1/s | 30.3 1/s | 30.3 1/s |
| [`iter-ballooning`](../examples/steady-plasma/iter-ballooning.nml) | | 1.89e5 1/s | 1.50e5 1/s | 1.40e5 1/s |

The mixing of sawteeth leaves $q\approx1$ inside and a step of the gradients at its edge, which the equilibrium resolves slowly. These
rates are no result for ITER: the internal kink grows on the time of the sawtooth and the model of sawteeth already accounts for it.

## Rational surfaces and islands

`rational_surfaces` finds every surface with $m\iota(s)+n=0$, $s$ the normalised toroidal flux, also several of the same $m$ and $n$.
$\iota$ at a fixed $s$ is a functional of the state, so one adjoint solve of the equilibrium per surface gives

$$
\frac{\partial s_r}{\partial x}=-\frac{1}{\iota'(s_r)}\frac{\partial\iota(s_r)}{\partial x} \tag{9}
$$

in all data at once. It diverges where two surfaces merge at an extremum of $\iota$.

`rational_islands` adds the [saturated width](resonance-range.md#saturated-island) $W$ of the island on each surface with the bootstrap current of the plasma.
$dW/dx$ comes from widths at $x(1\pm h)$, $x(1\pm2h)$, $h=10^{-3}$, where the state follows from its exact derivative, not from another solve. The
bootstrap current over the field is held.

`follow_surfaces` gives a surface the same number in each state of a sequence. Neighbours with the same $m$ and $n$ have shear of opposite sign and cannot
pass each other, so those of each sign keep their order. Others enter or leave through the axis, the edge or an extremum of $\iota$.

- Widths need nested surfaces without ideal instability, an isotropic pressure and a fixed $\iota\ne0$. Their error is that of the balance
  (8) there, 3 to 5 % in tori without and up to 31 % with pressure.
- The edge stays fixed along the sequence of the input. A free boundary or the transport enter through the three routines.
- The rotation of the plasma at the surfaces is not calculated, since the transport has no momentum balance.

| Test | Reference | Deviation |
|---|---|---|
| `state_stability_surfaces`, circular tokamak, (1,1) and (3,2) | differences of fourth order between solved states | 4e-10 |
| the same with $R_0/a=100$ | straight cylinder, $\iota=\mu_0IR_0/(2\pi a^2sB)$ | 6e-5 in $s$, 1.3e-4 in the derivatives, of order $(a/R_0)^2$ |
| `state_stability_islands`, (2,1) | widths of solved states | 3e-4 in current and flux, 8e-4 in pressure. Scaling $p\propto B^2$, $I\propto B$ leaves $W$ to 1e-6 |
| `state_stability_sequence`, $\iota=f(a+bs-cs^2)$ | roots of the quadratic | rounding, each surface with its number |

**VMEC++** minimises the same energy with finite differences in $s$ and its own Fourier representation
([script](../benchmarks/state-stability/rational_surfaces.py)). 51, 101 and 201 surfaces are extrapolated, and its derivatives are differences of states at
$\pm2$ %:

| Case | $(m,n)$ | $s$ | error band | VMEC++ | its error | $\partial s/\partial\ln I$ | VMEC++ | $\partial s/\partial\ln p$ | VMEC++ |
|---|---|---|---|---|---|---|---|---|---|
| circular tokamak, $R_0/a=3$, 1 MA, 8 kPa | $(1,-1)$ | 0.33941 | 5e-8 | 5e-9 less | 5e-7 | 1.4810 | 1.4814 | 0.00072 | 0.00072 |
| | $(3,-2)$ | 0.81896 | 1e-7 | 2e-7 less | 3e-7 | 1.0384 | 1.0387 | -0.01050 | -0.01049 |

DESC, which minimises the force error on Zernike polynomials ([script](../benchmarks/state-stability/desc_surfaces.py)), finds 0.339410 and 0.818959 in this
tokamak with 12 radial and 12 poloidal orders.

Two stellarators with current, $s$ at a number of radial elements and of poloidal and toroidal harmonics. VMEC++ with 14 harmonics for the quasi-axisymmetric one and 16 for W7-X,
51, 101 (W7-X 201) and up to 401 surfaces, extrapolated. Its error is the change with the harmonics (10 to 18 in W7-X):

| Case | $(m,n)$ | 10, 8 | 16, 10 | 24, 12 | VMEC++ | its error | difference |
|---|---|---|---|---|---|---|---|
| quasi-axisymmetric, 2.7 MA, 200 kPa | $(5,-3)$ | 0.39096 | 0.39078 | 0.39066 | 0.39053 | 1e-5 | 1e-4 |
| | $(2,-1)$ | 0.73208 | 0.73172 | 0.73144 | 0.73183 | 1e-5 | -4e-4 |
| | $(7,-3)$ | 0.97460 | 0.97485 | 0.97476 | 0.97485 | 1e-5 | -9e-5 |
| W7-X, 50 kA, no pressure | $(5,-5)$ | 0.81695 (12, 8) | 0.81743 | 0.81851 | 0.81656 | 1e-4 | 2e-3 |

- $\partial s/\partial\ln I$ agrees within 1 %.
- DESC with 8 and 10 radial, poloidal and toroidal orders: 0.3900 and 0.3904, 0.7331 and 0.7325, 0.9748 and 0.9740 in the quasi-axisymmetric one (force error 8e-5), 0.811 and 0.819 in W7-X (5e-4).
- Both codes differ by about 1e-4 in $\iota$, with changing sign along $s$. W7-X has little shear, $d\iota/ds=0.05$ at this surface, so that 1e-4 in $\iota$ moves it by 2e-3.
- In W7-X harmonics beyond 12 bring the surface back towards VMEC++: $s=0.8179$ with 16 elements and 16 harmonics.
- `rational_s_band` of one surface can be small by chance, because it is the difference of two resolutions times a factor. In W7-X it is 2.6e-3 with 16 elements and 10 harmonics, and 4e-5 with 24
  and 12, where the true error is 2e-3.

**ITER with less current** ([input](../examples/steady-plasma/iter-sequence.nml)), pressure and bootstrap current over field as at 15 MA, $\chi_\perp/\chi_\parallel=10^{-9}$. Position
$\rho=\sqrt s$ and full width $W$:

| $I$ [MA] | (1,1) | (3,2) | (2,1) | (5,2) | (3,1) |
|---|---|---|---|---|---|
| 15 | plateau of $q=1$, 0.29 to 0.50 | 0.675 | 0.793 | 0.886 | 0.997 |
| 14.25 | none | 0.652 | 0.770 | 0.862 | 0.948 |
| 13.5 | none | 0.628, 0.23 | 0.746, 0.30 | 0.837, 0.05 | 0.914, 0.10 |
| 12.75 | none | 0.603, 0.22 | 0.720, 0.29 | 0.811, 0.05 | 0.886, 0.13 |
| 12 | none | 0.576, 0.22 | 0.692, 0.32 | 0.783, 0.07 | 0.857, 0.11 |

No widths above 14 MA, where the plasma is ideally unstable. On the plateau of $q=1$ the position of (1,1) has no finite derivative: $\partial\rho/\partial\ln I>100$.

**W7-X with current.** Standard configuration without pressure, fixed edge, current density falling linearly in $s$
([input](../examples/nested-equilibrium/w7x-current.nml)):

| $I$ [kA] | 5/7 | 5/6 | 5/5 |
|---|---|---|---|
| -60 | 0.311 | 0.827 | |
| -40 | gone at the axis | 0.726 | |
| -20 | | 0.542 | |
| 0 to 30 | | gone at the axis | |
| 40 | | | enters at the edge, 0.998 |
| 50 | | | 0.910 |
| 55 | | | 0.821 |
| 60 | | | 0.612, and a second one from the axis at 0.232 |
| 62 | | | both gone, merged at the minimum of $\iota$ |

- Position in $\rho$ with 8 elements and $m,|n/5|\le6$. At 50 kA 12 elements and $m,|n/5|\le8$ give 0.904.
- The [modes](../examples/nested-equilibrium/w7x-kink.nml) $n=1$, 4 and 6 with a free edge and no wall stay below $3\times10^{-3}\,v_A/R_0$ at 0, 40 to 80, 120 and 200 kA,
  also where $\iota=1$ crosses the edge.
- Widths of the 5/5 islands are not available. The small shear, $\iota$ between 0.99 and 1.01 at 55 kA, makes $D_I=-1/4$ of a plasma without pressure very
  sensitive to the error of the force balance: 0.87 with 8 and 0.002 with 12 elements at 50 kA. A positive $D_I$ counts as ideally unstable.

## Iteration

Transport and current on the last surfaces give $p$ and $I$ of the next equilibrium, which starts from the last map. It ends when
$I$ and $p$ change by less than `current_tolerance` of their maxima.

| Case | Equilibria | Time, 8 threads |
|---|---|---|
| ITER, 15 MA, below | 8 | 5 s |
| the same without the limit of sawteeth, $q(0)=0.29$ | 28 | 9 s |
| quasi-axisymmetric stellarator, 50 MW, $\beta=0.6$ % | 3 | 48 s |

## Tests

| Test | Reference | Deviation |
|---|---|---|
| `bootstrap_current_conductivity` | independent implementation in TORAX | below 1e-13 |
| `steady_plasma_voltage`, uniform $T$ | [conductivity on concentric circles](../benchmarks/steady-plasma/ohmic.py), $R/a=10$, 20, 40 | 1.07 %, 0.33 %, 0.08 %, falls as $(a/R)^2$ |
| the same at high collisionality, $R/a=100$ | voltage of Spitzer in a cylinder with (18) | 3e-6 |
| `fast_pressure_alphas`, 5 to 30 keV | integral of the slowing-down distribution with the time and critical speed of the formulary | 3e-4, the rounding of its constant |
| the same, D and He-3 at 60 keV | sum of these integrals over the charged products | below 1e-3 |
| `fast_pressure_split` | averages of both pressures on surfaces of a solved stellarator | 1e-4 |
| `fast_pressure_current`, $\tau-1$ up to 4 % | (4) against $\nabla\times B$ of solved equilibria, terms in $\tau$ change $\langle j\cdot B\rangle$ by 8 % | tokamak 1e-3 with 10 and 4e-4 with 20 elements, stellarator without quasi-symmetry 3e-3 with 10 |
| `fast_pressure_shift`, $T_\perp/T_\parallel=0.5$, 2, $R_0/a=5$, 10, 20 | axis with the pressure $(p_\parallel+p_\perp)/2$ | 0.6, 0.2, 0.07 % and 3.3, 1.4, 0.6 %. With $(p_\parallel+2p_\perp)/3$ 10 to 14 % |
| `steady_plasma_beam` | power, current and energy of the fast ions of `neutral_beam` | 1e-5, 1.6 %, 1.5 % (equilibrium of the table without the beam) |
| `steady_plasma_balance` | heating $=P_{\rm ext}+\tfrac{3.52}{17.59}P_{\rm fus}+V_LI$ | below 2 % of $V_LI$ |

## Example

[ITER](../examples/steady-plasma/iter.nml) at 15 MA and 50 MW without X-point, with assumed 4.5 keV at $\rho=0.94$ and without helium ash and
line radiation:

| Quantity | Value | without the pressure of the alpha particles |
|---|---|---|
| bootstrap current | 4.08 MA | 4.15 MA |
| loop voltage | 43.1 mV | 42.7 mV |
| $T_e(0)$, $T_i(0)$ | 31.3, 30.2 keV | 31.6, 30.7 keV |
| fusion power | 1.00 GW | 1.02 GW |
| energy confinement time | 1.79 s | 1.79 s |
| energy of thermal plasma, alpha particles | 451, 56 MJ | 455 MJ |
| displacement of the magnetic axis | 0.456 m | 0.418 m |

The numerical error is below 1e-3. The errors of the transport coefficients and of the assumed edge temperature dominate and are those of
[`profile_transport`](profile-transport.md) on the same equilibrium.
