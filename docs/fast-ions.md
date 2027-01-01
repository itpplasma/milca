# Fast ions

What do fast ions of beams, waves and fusion reactions give to the thermal plasma, and where does the rest of their power go?

## Profiles for the transport

The type `fast_ion_profiles_t` (`src/mhd/fast_ions.f90`) is the only form in which fast ions reach the transport. Shells lie between edges of \(\rho\), the root of the
normalised toroidal flux, and hold averages over their volume \(\Delta V\), so that \(dV/d\rho=\Delta V/\Delta\rho\). SI units.

| Entry | Definition |
|---|---|
| `electrons`, `ions` | \(p_e,\,p_i\): energy that electrons and ions receive by collisions, W/m³ |
| `thermal` | \(p_{th}\): energy of the fast ions when they join the thermal plasma, W/m³ |
| `particles`, `density` | ions that join the thermal plasma, 1/(m³ s), and density of the fast ions \(n_f\), 1/m³ |
| `parallel`, `perpendicular` | \(p_\parallel=\langle\int mv_\parallel^2f\,d^3v\rangle\), \(p_\perp=\langle\int\tfrac12mv_\perp^2f\,d^3v\rangle\), Pa |
| `unshielded`, `current` | \(\langle\mathbf j\cdot\mathbf B\rangle/\langle B^2\rangle^{1/2}\) of the fast ions alone and with the electrons that they drag, positive along \(\mathbf B\), A/m² |
| `reactions` | reactions with thermal ions per channel, 1/(m³ s): D(t,n), D(d,n), D(d,p), ³He(d,p), in the table `D_T_n`, `D_D_n`, `D_D_p`, `He3_D_p` |
| `power`, `source` | power and particles per second of the source |
| `lost`, `escaped` | power and particles per second of each loss |
| `stored`, `growth` | \(dW_f/dt\), \(dN_f/dt\) of the fast ions, 0 in a steady state |

| Loss | Meaning |
|---|---|
| `shine` | atoms of the beam that cross the plasma |
| `beside` | atoms of the beam that pass beside the plasma |
| `prompt` | ions that leave before they have completed their first orbit |
| `orbit` | ions that leave later, by collisions, ripple or chaotic orbits |
| `exchange` | ions that leave as atoms after charge exchange |

Every provider closes both balances to rounding, \(k\) over the losses:

\[ P=\sum_{\text{shells}}(p_e+p_i+p_{th})\,\Delta V+\sum_kP_k+\frac{dW_f}{dt},\qquad
S=\sum_{\text{shells}}s\,\Delta V+\sum_kS_k+\frac{dN_f}{dt}. \tag{1} \]

`energy_defect` and `particle_defect` return the difference of both sides. `fast_ion_add` adds sources on the same shells and `fast_ion_write` writes a table.
The energy of the ions that react stays in the plasma, and their number is not subtracted: the error is the share `reactions` / `source`.

| Provider | Model | Zero |
|---|---|---|
| `beam_profiles` of [`neutral_beam`](neutral-beams.md), key `profiles_file` | steady slowing down on the surface of birth | `prompt`, `orbit`, `exchange`, `reactions`, `stored`, `growth` |

The slowing down without diffusion in energy gives all energy to the plasma. `beam_profiles` moves \(\tfrac32T\) per ion from the thermal ions to
\(p_{th}\), which gives the split of the exact operator ([comparison](neutral-beams.md#comparison-with-the-exact-collision-operator)).
