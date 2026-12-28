# Vacuum methods of the free boundary

Comparison of the methods that give the vacuum field on the plasma boundary S
of a free-boundary equilibrium: point sources and Nyström in MILCA, BIEST, and
NESTOR in VMEC++ and VMEC2000, with the flux-surface closure for reference. Two
tests have exact answers: the exterior Neumann problem alone (test E) and the
full free-boundary solve (test F). Only public or synthetic inputs enter.

## Problem

Notation: V the plasma volume, n the outward unit normal of S, B_c the coil
field, B_p the field of the plasma currents, I the net toroidal plasma
current, mu0 the vacuum permeability, G(x) = 1/(4 pi |x|). B_p solves

    (1)  curl B_p = 0,  div B_p = 0          outside V
    (2)  n . B_p = -n . B_c                  on S
    (3)  |B_p| = O(|x|^-2)                   for |x| -> infinity
    (4)  oint_P B_p . dl = mu0 I             P a closed curve outside V around the plasma tube

A free-boundary code needs the tangential part B_t of B_c + B_p on S. MILCA
and NESTOR write B_p = I b_A + grad u, with b_A the field of a unit current on
a closed filament A inside V and u single-valued. Here A is the curve of the
midpoints of the theta = 0 and theta = pi points of S (theta the poloidal
angle) in each plane of constant toroidal angle phi. BIEST
writes B_p = -grad S[sigma] + curl S[J], with S[f](x) = int_S G(x - y) f(y)
dA(y), sigma a surface charge and J a divergence-free surface current with net
toroidal current I.

## Methods

| method | code | unknowns and equation | singular integral | B_p off S | shape derivative |
|---|---|---|---|---|---|
| point sources (method of fundamental solutions) | MILCA, `vacuum_method = 'sources'` | strengths q_j of u = sum_j q_j G(x - y_j), least squares on (2) at collocation points | none | yes | yes |
| Nyström | [FortFEM](https://github.com/lazy-fortran/fortfem) `toroidal_nystrom` in MILCA, `vacuum_method = 'nystrom'` | u at the nodes of a uniform (theta, phi) grid, (1/2 - D) u = -S_h g, dense LU | polar patch about each node | not in FortFEM | yes |
| BIEST | [BIEST](https://github.com/dmalhotra/BIEST) 387eb4d6 with [SCTL](https://github.com/dmalhotra/SCTL) 2a01f724 (Apache-2.0), `ExtVacuumField` | sigma at the nodes of a uniform grid, GMRES | high-order singular quadrature | yes | no |
| NESTOR | [VMEC++](https://github.com/proximafusion/vmecpp) 114bf38c (MIT) | Fourier coefficients of u, Galerkin | analytic subtraction of the singular part | no | no |
| NESTOR + fade | VMEC++ 68078b8f of [itpplasma/vmecpp](https://github.com/itpplasma/vmecpp) (114bf38c plus a change of the regularised integrals near points where the grid does not resolve the curvature of S) | as NESTOR | as NESTOR | no | no |

Point sources: y_j lie on the surface S_alpha whose Fourier coefficients with
m > 0 are those of S times alpha, on `nst` lines theta = const, with
strengths along each line a trigonometric polynomial of degree `nh` in nfp
phi, so there are nst (2 nh + 1) unknowns. Nyström: D and S_h are the
discrete double- and single-layer operators, g = -n . (B_c + I b_A). Shape
derivative: the derivative of the boundary force int |B_t|^2/2 (dX/dc . n) dA
with respect to the Fourier coefficients c of S, which a Newton step of the
boundary needs.

Not in test E:

- Virtual casing (`../free-boundary-exact/virtual_casing.py`) gives B_p
  outside V from the total field on S, which only an interior equilibrium
  provides, so it does not solve (1) to (4).
- The flux-surface closure (MILCA, `free_closure = 'flux_surface'`) imposes
  n . B_c = 0 on S instead of pressure balance and holds only at zero pressure
  and current. It enters test F as its own row.
- VMEC2000's NESTOR, for want of a standalone driver. It enters test F.

## Test E: exterior Neumann problem

The coil field is minus the field B_f of current filaments inside S,

    (5)  B_c = -B_f,   B_f the Biot-Savart field of straight segments (exact),

with I the net toroidal current of the filaments. Then B_p = B_f solves (1)
to (4), and B_c + B_p = 0 on and outside S. The filaments do not follow any
method's discretisation: the loops sit at random positions and tilts, and the
helix is a circle in each plane, not a curve on one S_alpha. A filament
crosses the surfaces S_alpha of a range of alpha, and the point-source
ladder runs over alpha. All fields have the field-period and stellarator symmetry of a VMEC
field: the image (x, -y, -z) of a filament carries the opposite current.

Surfaces (`gen.py`), R = sum rc cos(m theta - n nfp phi), Z = sum zs
sin(m theta - n nfp phi), with the modes m <= 8, |n| <= 6 of the source kept,
R0 = rc(0, 0) and a = sqrt(sum over the m = 1 modes of (rc^2 + zs^2)/2):

| surface | source | nfp | R0 [m] | a [m] |
|---|---|---|---|---|
| `tor` | rc(0,0) = 1, rc(1,0) = zs(1,0) = 0.3 (circular, axisymmetric) | 5 | 1.000 | 0.300 |
| `ell` | rc(0,0) = 1, rc(1,0) = zs(1,0) = 0.3, rc(1,1) = -zs(1,1) = 0.05 | 5 | 1.000 | 0.304 |
| `qa` | precise QA, `input.LandremanPaul2021_QA` ([manifest](../configurations/manifest.json)) | 2 | 1.000 | 0.219 |
| `hsx` | HSX, s = 1 of `wout_QHS_mn1824_ns101.nc` (Zenodo 20834749, CC-BY-4.0) | 4 | 1.212 | 0.158 |

Filament sets, with d_f the smallest distance of a filament from S and B_ref
the largest |B_f| on S (128 theta x 64 phi points per period):

| set | filaments | I [kA] | d_f/a (ell, qa, hsx) | B_ref [T] (ell, qa, hsx) |
|---|---|---|---|---|
| `loops-far` | 3 rings of radius 0.1 a per half period, +-100 kA each | 0 | 0.25, 0.25, 0.25 | 0.036, 0.097, 0.144 |
| `loops-near` | the same rings moved towards S | 0 | 0.08, 0.08, 0.08 | 0.297, 0.437, 1.11 |
| `ring-D` (`tor` only) | one coaxial circle in the midplane at R = R0 + (1 - D) a, the only singularity of the continuation of B_p into V | 100 | D = 1, 0.5, 0.25, 0.12, 0.06 | 0.106, 0.100, 0.228, 0.512, 1.06 |
| `helix` | R = R_A + 0.4 r_A cos(nfp phi), Z = Z_A + 0.4 r_A sin(nfp phi), (R_A, Z_A) the point of A and r_A the distance from it to the nearest point of S in the plane | 100 | 0.49, 0.21, 0.15 | 0.149, 0.372, 0.840 |

Error measures:

    (6)  e    = max |B_t| / B_ref                  over the method's nodes on S
    (7)  e_h  = max |B_p - B_f| / B_ref            at X + h n, X on S, h = 0.05 a and 0.25 a (256 points each)

The nodes in (6) are the method's own (point sources, which can be evaluated
anywhere: 128 x 32 points per period), so a coarse method is sampled at fewer
points. Wall time is setup plus solve without the evaluation of B_f, and
memory the peak resident set size of the process. Each method runs its own
ladder (`ladder.sh`), and each run is stopped after 900 s:

| method | ladder |
|---|---|
| point sources | alpha 0.3 to 0.8, nst 16 to 96, nh 4 to 48 |
| Nyström | 24 to 160 theta nodes, phi nodes per period in the ratio R0/(nfp a), four polar rules (r0, nradial, nangle, q) = FortFEM's default (r0 from the grid, 16, 40, 10), (6, 12, 24, 8), (8, 16, 32, 10), (12, 24, 48, 12), at most 40000 nodes |
| BIEST | 16 to 128 theta nodes, phi nodes as Nyström, quadrature and GMRES tolerance 1e-4 to 1e-12 |
| NESTOR and NESTOR + fade | mpol 10 to 40, ntor within a factor 2 of mpol R0/(nfp a), grid (2 mpol + 6) x (2 ntor + 4) or twice that |

All ladders of a surface run at the same time on one exclusive node, each on
8 OpenMP threads pinned to 8 cores of its own L3 caches.
They share the memory bandwidth. A run is on the front of its method if no
faster run of the same method has a smaller e.

### Coil-field data

With `EXTERIOR_MGRID=FILE` the driver takes the coil field of an mgrid file
(all groups at unit current) instead of the filaments, and the printed error
is the largest tangential grad u on S. There is no exact solution off the
coil field's own flux surfaces, so the methods are compared with each other
on the same surface. On the manufactured rotating ellipse (`R0` 1, `A` 0.2,
`E` 0.09, nfp 5) widened by 1 %, Nyström gives 9.51 mT on 64^2 and 96^2
grids. Point sources with nst 96, nh 40 give 6.0 (alpha 0.6, nst 48), 8.8,
9.44 and 9.47 mT at alpha 0.6, 0.85, 0.93 and 0.95: the continuation of u
into an elliptic section is singular between the foci, at 2 sqrt(A E) =
0.268 m against the semi-major axis 0.29 m, and the source surface must
enclose them (alpha > 0.93). On the QA and HSX test-F surfaces widened by
1 % with their coil grids (mT, Nyström on 96^2 and 128^2, point sources with
nst 64, nh 24):

| case | Nyström | alpha 0.6 | 0.8 | 0.9 | 0.95 |
|---|---|---|---|---|---|
| QA | 0.80 | 4.29 | 0.69 | 0.74 | 0.75 |
| HSX | 3.04 | 1.64 | 2.12 | 2.54 | 2.68 |

The default alpha 0.6 misses the field by a factor 0.5 to 5 on every case.

## Test F: full free boundary

Every code solves the same case from the same VMEC input (start boundary,
profiles, toroidal flux, external field). `fb_distance.py` prints the largest and
the rms in-plane distance of its boundary from the exact one on 32 planes per
period.

| case | exact boundary | beta | I |
|---|---|---|---|
| `qa` | flux surface of the precise-QA coils with toroidal flux 0.02508 Wb, traced (`free-boundary-reference`) | 0 | 0 |
| `hsx` | flux surface of the HSX coils through R = 1.50 m on phi = 0, traced | 0 | 0 |
| `cth` | flux surface of the public CTH-like coil grid, traced (`traced-vacuum-surface`) | 0 | 0 |
| `solovev` | Solov'ev equilibrium held by the exact external field (`free-boundary-exact`) | 1.7 % | prescribed iota |
| `hsx-beta` | fixed-boundary equilibrium held by its virtual-casing field (`free-boundary-exact`) | 1.0 % | 0 |

The decks of `qa`, `hsx` and `hsx-beta` start on the exact boundary, so they
test whether a code stays there and not whether it finds the boundary. The
cases `qa-far`, `hsx-far` and `hsx-beta-far` start on its modes m <= 2,
|n| <= 2, at most 20, 8 and 9 mm away, and `cth` starts from its public deck,
about twice as wide as the exact boundary.

| code | boundary condition | vacuum field | threads |
|---|---|---|---|
| VMEC2000 ([hiddenSymmetries/VMEC2000](https://github.com/hiddenSymmetries/VMEC2000) 728af8b, MIT) | pressure balance | NESTOR | 1 (no OpenMP) |
| VMEC++ 0.9.3 (PyPI) | pressure balance | NESTOR | 8 |
| MILCA, pressure balance | pressure balance | Nyström or point sources | 8 |
| MILCA, closure | n . B_c = 0 on S (`qa`, `hsx`, `cth` only) | none | 8 |

The closure holds only without pressure and current. In `hsx-beta` MILCA
evaluates the sources of the external field and VMEC++ reads their mgrid,
which linear interpolation gives to 5e-5 on the boundary. MILCA on that mgrid,
stopped after 40 minutes, gave no result (4 minutes from the sources, 8 modes).

Largest distance from the exact boundary in mm. In parentheses the number of
poloidal modes (`map_mpol` of MILCA, `MPOL` of VMEC++), with toroidal modes up to
6 (`qa`), 8 (`hsx`, `hsx-beta`) and 10 (`cth`) per period. MILCA has 8 radial
elements of degree 5, VMEC++ 101 surfaces. "Failed" is a run that stopped without
a boundary. VMEC2000 was not rerun, and its values, on HSX with up to 401
surfaces, are in
[free-boundary-reference](../free-boundary-reference/README.md).

| case | closure | Newton, Nyström | Newton, point sources | trust region, Nyström | VMEC++ |
|---|---|---|---|---|---|
| `qa` | 0.15 (8), 0.14 (10) | 0.56 (8), 0.61 (12), 0.51 (14) | failed (6 to 14) | 0.51 (8), 0.66 (12) | 1.70 (8) |
| `hsx` | 0.35 to 0.41 (6 to 14) | 0.97 (8), 1.19 (10, 12), 1.31 (14) | 1.49 (8), 1.92 (10), failed (12) | 0.86 (8), 1.25 (12) | 7.28 (8) |
| `hsx-beta` | - | 0.052 (8), 0.098 (10), 0.082 (12), 0.053 (14) | 0.37 (8), 0.56 (10), failed (12) | 4.6 (8), 3.3 (12), 3.1 (14) | 6.88 (6), failed (8, 12) |
| `solovev` | - | 14.8 (8), 1.08 (10), 0.89 (12), 0.40 (14) | 13.0 (8), 2.6 (10), 3.0 (12), 0.91 (14) | 8.6 (8), 0.14 (12) | not rerun |
| `cth` | 0.021 (8), 0.0048 (12) | 5.6 (8), 2.1 (10), failed (6, 12) | failed (6 to 12) | 0.026 (8), 0.0064 (12) | 0.039 (8), 0.018 (12) |
| `qa-far` | 7.8 (8), 4.3 (12) | 3.9 (8), 1.9 (12) | not run | 5.1 (8) | failed (8) |
| `hsx-far` | 0.38 (8), 0.36 (12) | 4.7 (8), 3.7 (12), 2.8 (16) | not run | 0.90 (8) | failed (8) |
| `hsx-beta-far` | - | 4.7 (8), 3.5 (12) | not run | not run | failed (6, 8) |

- Every MILCA run with a distance in the table reports convergence, also those
  that end millimetres away.
- The errors of Newton on all three stellarator cases, and those of the closure
  and the trust region on `qa`, depend on the start. The values from the exact
  boundary are therefore lower than a user gets. The distance from a far start falls with m,
  as expected if the map modes truncate the boundary in the poloidal angle taken
  from the start. This cause is not proven.
- The trust region starts from the vacuum flux surface that the closure finds
  from the deck, and on `solovev`, which has none, from the deck. On `hsx-beta`
  that surface is 6.7 mm from the exact boundary.
- With Newton and at least 10 modes Nyström is closer than the point sources
  wherever both ran, or converges where they fail. On `cth` at 12 modes both fail.
- VMEC++ fails with a negative Jacobian on `hsx-beta` at m = 8 and 12, also
  with the time step 0.2 instead of 0.7.
- Wall times are 12 to 160 s for the closure, 27 to 940 s for Newton with
  Nyström on `qa`, `hsx` and `hsx-beta`, and 11 to 20 s for VMEC++.

## Files

| file | purpose |
|---|---|
| `gen.py` | surfaces, filaments, targets and `meta.json` of test E |
| `exterior.f90` | point sources and Nyström (CMake target `benchmark_exterior`) |
| `biest_bench.cpp`, `nestor_bench.cc`, `exterior_common.hpp` | BIEST and NESTOR drivers |
| `build.sbatch`, `ladder.sbatch`, `node.sh`, `ladder.sh`, `cases.txt` | builds and ladders of test E, one node per surface |
| `plot_exterior.py` | fronts (`exterior.png`) and table of the best e within time budgets |
| `fb_prep.sbatch`, `fb_run.sbatch`, `fb_runs.txt`, `fb_distance.py` | test F: inputs, MILCA build, one run per line of `fb_runs.txt` |

## Commands

Slurm jobs, run from a directory holding these files and the memory guard
`mem_guard.sh` of the cluster setup. Python with numpy, scipy, netCDF4 and
matplotlib, and simsopt and vmecpp for test F.

```sh
python gen.py input.LandremanPaul2021_QA wout_QHS_mn1824_ns101.nc data
B=$(sbatch --parsable --export=ALL,MILCA_SHA=<commit> build.sbatch)
sbatch --array=0-2 --dependency=afterok:$B ladder.sbatch
python plot_exterior.py data/meta.json exterior ladders/*-*.txt

P=$(sbatch --parsable --export=ALL,MILCA_SHA=<commit>,PY=<python> fb_prep.sbatch)
sbatch --array=0-129%24 --dependency=afterok:$P --export=ALL,PY=<python>,XVMEC=<xvmec> fb_run.sbatch
cat runs/*/done.txt
```
