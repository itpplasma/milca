---
title: Linear stability
---

`mhd_stability` tells whether an equilibrium with nested flux surfaces is unstable and how
fast its modes grow. It reads the [equilibrium](#equilibrium) of a stellarator or tokamak and one
input file:

```sh
./build/mhd_stability INPUT
```

| `problem` | Answer | Example input |
|---|---|---|
| `'ideal'` | fastest global mode without resistivity | [`ideal.nml`](https://github.com/itpplasma/milca/blob/main/examples/stability/ideal.nml) |
| `'resistive'` | growth rates of tearing and other resistive modes | [`tearing.nml`](https://github.com/itpplasma/milca/blob/main/examples/stability/tearing.nml) |
| `'ballooning'` | stability of each surface against very short waves across the field | [`ballooning.nml`](https://github.com/itpplasma/milca/blob/main/examples/stability/ballooning.nml) |

The first two run with a fixed plasma edge, a free edge in vacuum or a free edge with an ideal
or resistive wall.

## Equilibrium

`equilibrium` names the output file of one of these codes:

| Code | File | Example |
|---|---|---|
| VMEC2000, [VMEC++](https://github.com/proximafusion/vmecpp) | `wout_*.nc` | `vmecpp input.precise_qa` |
| [`nested_equilibrium`](../nested-equilibrium.html) of MILCA | the file named by `wout_file` | `nested_equilibrium --config precise_qa.nml` |
| [GVEC](https://gitlab.mpcdf.mpg.de/gvec-group/gvec) | `*_State_*.dat` | `gvec precise_qa.ini` |
| TERPSICHORE | `fort.18` | [below](#terpsichore-files) |

An equilibrium with [`hot_pressure`](../nested-equilibrium.html), an anisotropic pressure, needs the charts `pest` or `vmec` and excludes
`problem = 'ballooning'`. With `free` it needs `hot_pressure` = 0 at the edge.

The three inputs in
[`examples/stability`](https://github.com/itpplasma/milca/tree/main/examples/stability) describe the
same plasma, the precise quasi-axisymmetric stellarator with 1 % beta, major radius 1 m and 1 T.
The global growth rates agree within 0.4 %, the ballooning rates within 2 %. The tearing examples
use a rotating ellipse without pressure:

```sh
cd examples/stability
vmecpp input.precise_qa               # or xvmec2000 precise_qa
vmecpp input.rotating_ellipse_cold
```

Each example then runs in one to two minutes on 8 cores, set with `OMP_NUM_THREADS=8`.

The program first prints how well the equilibrium balances the forces:

```text
force balance error relative to the pressure gradient  2.4E-02
```

Above 5e-2 it warns, and the growth rates can be wrong. There are two causes:

- **Too coarse.** Raise the number of surfaces (`radial_elements` in `nested_equilibrium`) and harmonics.
- **Too fine for an unstable plasma.** `nested_equilibrium` and GVEC minimise the energy. With more
  harmonics, or more iterations in GVEC, they leave the smooth equilibrium along the instability and end in a
  rippled one. The error then grows with the resolution. In `nested_equilibrium` set `smooth_start = m, n`
  to harmonics whose minimum is still smooth. The refinement to `map_mpol`, `map_ntor` then stays smooth.
  For the precise quasi-axisymmetric plasma with 1 % beta and `smooth_start = 6, 5` the error is 1e-3 at
  `map_mpol = 10`. The minimum has 4e-2 at 8 and 1.7 at 12. In GVEC stop earlier.

## Ideal modes

```fortran
&stability
  equilibrium = 'wout_precise_qa.nc'
  mass_density = 3.34e-7            ! kg/m^3 on the axis, 1e20 deuterons per m^3
  problem = 'ideal'
  rows = -3,2,10, -5,8,16, -7,12,21 ! n, lowest m, highest m
  cells = 32                        ! radial cells
/
```

```sh
../../build/mhd_stability ideal.nml
```

```text
growth rate 1.2454E+05 1/s, dominant (m, n)  12  -5
```

The mode is a sum of harmonics \(e^{i(m\theta+n\zeta)}\) with n counted around the whole
torus. `(m, n), share` lists the main ones. If no mode grows, the program prints

```text
stable: no eigenvalue below -delta
```

This holds for the harmonics in `rows`. A stable device needs the same answer for every
family of n, see [choice of harmonics](#choice-of-harmonics).

## Free plasma edge and wall

```fortran
  free = T       ! the edge moves, vacuum outside
  wall = 1.3     ! optional: wall, the edge shape enlarged by this factor
  wall_conductance = 7e4  ! optional: conductivity times thickness in S, here 5 cm of steel
```

Added to `ideal.nml` or `tearing.nml`
([`free_edge.nml`](https://github.com/itpplasma/milca/blob/main/examples/stability/free_edge.nml),
[`tearing_free_edge.nml`](https://github.com/itpplasma/milca/blob/main/examples/stability/tearing_free_edge.nml),
[`tearing_resistive_wall.nml`](https://github.com/itpplasma/milca/blob/main/examples/stability/tearing_resistive_wall.nml)).
A wall of another shape comes from a file, `wall_file = 'wall.txt'` in place of `wall`, with one
harmonic per line in metres:

```text
# m n RBC ZBS [RBS ZBC], angle m theta - n N_P phi as in a VMEC input
0 0 10.0 0.0
1 0  1.4 1.4
```

Without a wall is the worst case, a wall on the plasma (`free = F`, the default) the best.
If both agree, a real wall does not change the verdict.

A wall without `wall_conductance` is ideal. A wall with finite conductance slows a mode
that the ideal wall would stabilize to a growth on its own time scale
\(\mu_0\sigma dr_w/2\), \(\sigma d\) the conductance and \(r_w\) the wall radius. It does
not make an unstable plasma stable. The wall is thin and uniform. For
`problem = 'resistive'` set `growth` between the rates without a wall and with the ideal wall.

Openings such as ports and gaps between wall sections, for example two per field period, in degrees:

```fortran
wall = 1.2, wall_openings(:, 1) = 0, 0, 40, 10, wall_openings(:, 2) = 180, 18, 30, 8
```

Each has the poloidal and toroidal angle of its centre and its poloidal and toroidal width. A width of 360 cuts the wall into
separate parts. Openings repeat in every field period and follow the cells of `nvt` x `nvz`, so raise both
numbers until the rate settles.

Closed coils in which the mode induces currents, with or without a wall, come from a MAKEGRID file:

```fortran
coil_file = 'coils.device', coil_radius = 0.02, coil_resistance = 1e-4
```

`coil_radius` is the radius of the conductor in m, `coil_resistance` its resistance per length in Ohm/m, 0 for an
ideal conductor. The file holds the coils of the whole torus. Their equilibrium currents do not enter.
Wall and coils are both ideal or both resistive.

Feedback coils get a voltage from flux loops, with an ideal plasma:

```fortran
sensor_file = 'loops.device', feedback_gain = 1e2, 3e2, 1e3, feedback_phase = 0, 60, 120
```

Loop k of this MAKEGRID file drives coil k of `coil_file` with the voltage -gain exp(i phase) times its flux. Loops and coils that repeat
from period to period count as one, in the order of the first of them. Coils beyond the number of loops stay shorted. The program prints the
growth rate and frequency of the most unstable or slowest decaying mode without voltage and for each gain in 1/s and phase in degrees. A negative rate is stable.
Feedback acts on modes that ideal conductors would stabilize, and the program stops for others. The cells of the wall must resolve its
distance to loops and coils. Raise `nvt` and `nvz` until the rates at the largest gain settle, because a coarse wall shows growth that
is not there while the rate without voltage is already converged.

The grid `nvt` x `nvz` must resolve the shape of the edge and of the wall. The output line
`asymmetry of the vacuum matrix` measures its error. Raise both numbers until it is below
1e-3, and below 1e-4 for the family n0 = 0 of a stellarator, whose energies nearly cancel
([example](https://github.com/itpplasma/milca/blob/main/docs/stability-benchmarks.md#vertical-mode-of-a-stellarator)).

The family n0 = 0 with `free = T` contains the vertical instability of an elongated tokamak. A resistive wall slows it
to the time scale of the wall if it is stable with an ideal one.

## Tearing and other resistive modes

```fortran
&stability
  equilibrium = 'wout_rotating_ellipse_cold.nc'
  mass_density = 3.34e-7
  problem = 'resistive'
  resistivity = 1e-5                ! Ohm m
  growth = 1.2e3                    ! 1/s, the search starts here
  rows = -1,-2,6, -3,0,10
  cells = 32
  pack = 40, pack_w = 0.02, pack_iota = 0.5, axis = 1
/
```

```text
growth rate 1.1220E+03 1/s, dominant (m, n)  -2   1
```

- `growth` is a guess. The program returns the `nmodes` modes nearest to it. Start above the
  expected rate and halve it as long as the program reports `no mode between 0.03 and 2 times growth`.
  A faster or much slower mode is not seen from there.
  If it reports `not converged`, change `growth`. A rate that follows `growth` is no mode.
- A resistive mode has a thin layer at the surface where \(m\iota+n=0\), \(\iota\) the rotational
  transform. `pack_iota` is \(\iota\) there, for up to four surfaces, `pack` the enhancement of the cell density and
  `pack_w` its width in the normalised toroidal flux. The layer shrinks as
  \(\eta^{2/5}\), so raise `pack` and lower `pack_w` with the resistivity \(\eta\) until the
  rate no longer changes.
- `viscosity` in m²/s adds a kinematic viscosity. `conductivity = 1, -0.9` gives the
  conductivity over its axis value as polynomial in the normalised toroidal flux.

Flow, ion drift and parallel viscosity enter resistive modes:

```fortran
rotation = 200, -200              ! rad/s, angular velocity along the toroidal angle, polynomial
frequency = 100                   ! 1/s, imaginary part of the start value
ion_pressure = 0.5, ion_mass = 2  ! share of the ions in the pressure, mass over charge in u
parallel_viscosity = 10           ! m^2/s
```

- A mode in a rotating plasma has the frequency \(-n\Omega\), \(\Omega\) the angular velocity where it sits.
  Set `frequency` close to it, otherwise the search does not converge.
- The rotation is that of a tokamak or a quasi-axisymmetric field. It must be slower than the
  sound speed, because the centrifugal force is left out.

With a free edge, the same mode grows at 1.82e3 1/s without a wall, at 1.77e3 1/s inside a wall of
1e3 S at 1.3 times the edge and at 1.68e3 1/s inside an ideal wall there.

## Ballooning limit

```fortran
&stability
  equilibrium = 'wout_precise_qa.nc'
  mass_density = 3.34e-7
  problem = 'ballooning'
  surfaces = 0.1, 0.3, 0.5, 0.7, 0.9   ! normalised toroidal flux
/
```

```text
s 0.1000: unstable, growth rate 8.0791E+04 1/s
s 0.3000: unstable, growth rate 1.4566E+05 1/s
s 0.5000: unstable, growth rate 1.8417E+05 1/s
```

It is the limit of infinite n and usually stricter than the global modes. In the line
above each verdict, `gamma^2` and `balance` are the same number from two formulas. If they
differ by more than a few percent, refine the equilibrium.

## TERPSICHORE files

`milca_terpsichore` runs a TERPSICHORE case in place of `tpr_ap.x`. It takes the deck on
standard input and the equilibrium in `fort.18`, and writes the eigenvalue to `fort.16`:

```sh
milca_terpsichore < DECK
```

```text
EIGENVALUE FROM WP / WK =   -1.20792165E-04
```

It also converts the files in both directions:

```sh
milca_terpsichore to-milca DECK fort.18 INPUT       # input file for mhd_stability
milca_terpsichore from-milca INPUT DECK fort.18     # files for tpr_ap.x
```

- `from-milca` needs a VMEC `wout` file and `rows` in `INPUT`.
- The eigenvalue is \(\omega^2\mu_0\rho\) in T²/m², which needs no mass density. For growth rates
  in 1/s, set `mass_density` in the input file written by `to-milca`.
- MILCA uses the harmonics, the free edge and wall, the Boozer table and the shift AL0 < 0 of the
  deck, and the physical kinetic energy (MODELK = 2). The angle grid NJ, NK is not used.
  Only walls with NOWALL = -1 are read.
- In the families n = 0 and \(N_P/2\) MILCA finds the modes of both parities, TERPSICHORE those
  of PARFAC = 0 or 0.5.
- `equilibrium` in an input file may be a `fort.18` file as well.

## COBRAVMEC files

`milca_cobravmec` runs a COBRAVMEC case in place of `xcobravmec`. It reads `in_cobra.EXT` and
`wout_EXT.nc` and writes the growth rates to `cobra_grate.EXT`:

```sh
milca_cobravmec in_cobra.EXT          # or in_cobra.EXT F without screen output
milca_cobravmec to-milca in_cobra.EXT INPUT
milca_cobravmec from-milca INPUT in_cobra.EXT
```

`from-milca` also writes `wout_EXT.nc`. It adds the entries that `xcobravmec` needs and
files of VMEC++ lack. Lines given in tokamak labels (`l_tokamak_input = T`) and other than the most
unstable mode (`kth` > 1) are not available.

## M3D-C1 and JOREK files

M3D-C1 and JOREK follow a resistive mode in time from a VMEC equilibrium. MILCA reads their
input and writes it from its own:

```sh
milca_m3dc1 to-milca C1input INPUT
milca_m3dc1 from-milca INPUT C1input

milca_jorek to-milca IN1 WOUT INPUT
milca_jorek from-milca INPUT DIRECTORY
```

- `to-milca` converts resistivity, viscosity and mass density to SI units. `growth` in `INPUT` is only
  a guess. The comment next to it gives the factor between 1/s and the unit of the other code.
- `from-milca` needs `problem = 'resistive'`, a fixed edge, uniform density and conductivity, and `rows`.
- For M3D-C1 add the mesh of the unit circle (`circle.txt`, `part*.smb`) and the `wout` file.
- For JOREK the directory gets the inputs of all steps and `run.sh`, which compiles the models 180 and
  183 with the harmonics in `rows`, computes the equilibrium with GVEC and runs JOREK. Put the
  `wout` file into the directory and start it with

```sh
JOREK=/path/to/JOREK GVEC=/path/to/gvec/bin ./run.sh
```

## Choice of harmonics

- Modes with n and n plus multiples of the number of field periods \(N_P\) are coupled and form a
  family. One run treats one family. There are \(\lfloor N_P/2\rfloor+1\) of them, with
  n = 0, 1, ... up to \(N_P/2\).
- For every n take the m around \(-n/\iota\) for all \(\iota\) in the plasma, and a few more on
  both sides.
- Add neighbouring n of the family and more m until the result no longer changes. Pressure-driven
  modes often grow faster at larger n.
- Without `rows` the program builds the table from the family `n0` and the \(\iota\) profile, with
  `ksides` neighbouring n on both sides and `mpad` extra m.
  The table also holds the m of the lowest n shifted by `mstep` per neighbouring n, which couple to it
  in torsatrons.

## Accuracy

With

```fortran
  accuracy = 0.01
```

the program refines the harmonics, the radial cells, the rigid core and the angles one after the
other. It keeps what changes the growth rate and repeats this until the sum of all changes is below
1 %, at most eight times. Then it looks for a faster mode at the next four toroidal mode numbers of the family
and, if there is one, goes on with these (`faster mode from n =`):

```text
family n =  2: growth rate  5.5759E+04 +-  2.1743E+03 1/s
```

`accuracy not reached` means that the rate still changes, or that the next refinement needs more
matrix entries than the solver can index (`too many entries`). For pressure-driven modes that is
common, because they grow faster at ever larger n. The [ballooning limit](#ballooning-limit) then
gives their upper end.

`family: solver error of Lambda` is the distance within which the discrete problem has an
eigenvalue, up to rounding. It does not contain the discretization error, which `accuracy` measures.

With

```fortran
  bound = 1e-3
```

a single run of `problem = 'ideal'` also prints a rate that no mode of these harmonics exceeds, whatever its radial shape:

```text
growth rate 1.4339E+05 1/s, dominant (m, n)   7  -3
upper bound for any radial shape of these harmonics: Gamma  8.9552E-02, growth rate in 1/s  1.4346E+05
```

The true rate for the table of harmonics lies between the two lines. `bound` is the relative distance in \(\Lambda\) that is tried first, and the program goes up to
larger distances where it fails. The bound costs about ten times the search ([method](https://github.com/itpplasma/milca/blob/main/docs/stability-flux-coordinates.md#bounds-for-coupled-harmonics)).

A single run without an unstable mode is no proof of stability, since the table of harmonics may be too
small. For a verdict on a device use

```fortran
  n0 = -1          ! all families, without rows, accuracy = 0.01 by default
```

It prints one line per family. The device is stable if every family is stable. This takes many runs, so
start with `cells = 24`.

The error of the equilibrium enters by itself for a file `X.nc` of [`nested_equilibrium`](../nested-equilibrium.html), which writes the
equilibrium at another resolution to `X_band.nc`:

```text
equilibrium at another resolution: growth rate 1.3238E+05 1/s, error band 1.3603E+02 1/s
```

If the program says `equilibrium too coarse for an error band`, raise the resolution of the equilibrium.

For other codes it enters with a second file of the same equilibrium at a finer
resolution, for example 199 and 399 surfaces of VMEC or the radial elements of MILCA doubled:

```fortran
  equilibrium = 'wout_199.nc', equilibrium_fine = 'wout_399.nc'
```

The program then prints the rate of the finer one and adds the change to the uncertainty:

```text
finer equilibrium: growth rate 1.3245E+05 1/s, change 1.3718E+03 1/s
```

If the change does not shrink from one refinement to the next, the equilibrium itself does not
converge. Two causes are known: a plasma that is ideally unstable to a mode with the periodicity
of the machine, and a rational surface \(\iota=nN_P/m\) inside the plasma, \(N_P\) the number of field periods, where
nested surfaces need a current sheet.

## All settings

| Setting | Default | Meaning |
|---|---|---|
| `equilibrium` | | file of the [equilibrium](#equilibrium) |
| `equilibrium_fine` | | the same equilibrium with a finer resolution, for the [uncertainty](#accuracy) |
| `mass_density` | | on the axis, kg/m³ |
| `density` | 1 | mass density over its axis value, polynomial coefficients in the normalised toroidal flux |
| `problem` | `'ideal'` | `'ideal'`, `'resistive'` or `'ballooning'` |
| `gam` | 5/3 | adiabatic index, 0 for the most unstable limit |
| `rows` | | n, lowest m, highest m, up to 24 triples |
| `n0` | 2 | family if `rows` is absent, -1 for all families |
| `ksides`, `mpad` | 2, 3 | neighbouring n and extra m of the table if `rows` is absent |
| `mstep` | 2 | shift in m per neighbouring n, see above |
| `accuracy` | 0 | relative accuracy of the growth rate under refinement, 0 for a single run |
| `bound` | 0 | ideal: distance of the [upper bound](#accuracy) of the rate that is tried first, 0 for none, only with `accuracy` = 0 |
| `cells`, `core` | 48, 1e-6 | radial cells, normalised flux of the rigid core |
| `pack`, `pack_w`, `pack_iota`, `axis` | 0 | cells concentrated at \(\iota\) = `pack_iota` and, with `axis`, near the axis |
| `free`, `wall` | F, 0 | free edge, size of the wall relative to the edge |
| `wall_conductance` | 0 | conductivity times thickness of the wall in S, 0 for an ideal wall |
| `wall_openings` | none | up to 20 openings: poloidal and toroidal angle of the centre, poloidal and toroidal width in degrees |
| `coil_file` | none | MAKEGRID file of closed coils that carry induced currents |
| `coil_radius`, `coil_resistance` | 0, 0 | radius of the conductor in m, resistance per length in Ohm/m, 0 for an ideal conductor |
| `sensor_file` | none | MAKEGRID file of the flux loops that drive the first coils of `coil_file` |
| `feedback_gain`, `feedback_phase` | none, 0 | up to 40 gains, voltage over flux, in 1/s, and up to 36 phases in degrees |
| `nvt`, `nvz` | 48, 24 | points on the free edge and cells of a wall with openings, `nvz` per field period. `rows` with a single \(n\) of a tokamak without wall or coils takes a period of \(2\pi/3n\), so `nvz = 8` serves |
| `delta` | 1e-4 | ideal: \((\gamma_g R_0/v_A)^2\) below which a mode counts as stable |
| `target`, `nmodes` | 0, 1 | ideal: the `nmodes` modes with \(\Lambda\) nearest to `target` < 0 instead of the fastest |
| `resistivity`, `viscosity`, `parallel_viscosity` | 0 | Ωm, m²/s, m²/s |
| `rotation`, `frequency` | 0 | resistive: angular velocity along the toroidal angle in rad/s, polynomial coefficients, and frequency to search next to in 1/s |
| `ion_pressure`, `ion_mass` | 0, 2.0141 | resistive: share of the ions in the pressure for their drift, 0 for none, and mass over charge in u |
| `conductivity` | 1 | conductivity over its axis value, polynomial coefficients |
| `growth`, `nmodes` | | resistive: rate in 1/s to search next to, number of modes |
| `surfaces` | | ballooning: normalised toroidal flux of each surface |
| `nalpha`, `nzeta0`, `turns`, `points` | 16, 8, 10, 1000 | ballooning: field lines, wave-vector angles, toroidal turns and elements of a line |
| `wells` | 0 | ballooning: length of a line in helical wells to each side, replaces `turns` |
| `chart` | `'boozer'` | angles of the harmonics: `'boozer'`, `'hamada'`, `'pest'` (straight field lines at the toroidal angle of the equilibrium) or `'vmec'`. The Boozer angles need the fewest harmonics |
| `aligned` | T | unknowns that follow the field, which needs fewer harmonics in Boozer angles |
| `bm`, `bk`, `bnt`, `bnz` | 24, 8, 96, 64 | Boozer or Hamada angles: harmonics and points |
| `ntheta`, `nzeta` | 64, 24 | integration points, raised by the program if the harmonics need more |
| `r0` | axis | reference radius \(R_0\) in m |

Lines starting with `family:` are dimensionless, with the Alfvén speed
\(v_A=B_0/\sqrt{\mu_0\rho}\) on the axis: `Lambda` = \(\omega^2R_0^2/v_A^2\), negative when
unstable, and `Gamma` = \(\gamma_gR_0/v_A\), \(\gamma_g\) the growth rate.

## Model

Ideal modes solve \(Kx=\omega^2Mx\) with the energy

$$
\delta W=\frac12\int\Big[\frac{|Q|^2}{\mu_0}-\xi_\perp^*\cdot(J\times Q)
+\gamma p\,|\nabla\cdot\xi|^2+(\xi_\perp\cdot\nabla p)\,\nabla\cdot\xi_\perp^*\Big]dV
+\delta W_\mathrm{vacuum}, \tag{1}
$$

\(\xi\) the displacement, \(Q=\nabla\times(\xi\times B)\) the perturbed field and \(\gamma\) the adiabatic
index. Resistive modes add Ohm's law with \(\eta J\)
([derivation](https://github.com/itpplasma/milca/blob/main/docs/stability-flux-coordinates.md)).

Walls with ports, plasma rotation and islands are [not available](gaps.html).
[Comparisons with other codes](https://github.com/itpplasma/milca/blob/main/docs/stability-benchmarks.md)
and [how to run them](https://github.com/itpplasma/milca/tree/main/benchmarks/stellarator-stability)
are kept with the benchmarks.

## Fortran modules

The cylinder and the axisymmetric torus with a given flux function have no program. Their solvers are the modules
[`milca_ideal_cylinder`](https://github.com/itpplasma/milca/blob/main/src/mhd/ideal_cylinder.f90) and
[`milca_ideal_flux_tokamak`](https://github.com/itpplasma/milca/tree/main/src/mhd).
A tokamak with a `wout` file runs with `mhd_stability`.
