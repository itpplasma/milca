# Vacuum methods of the free boundary

Comparison of the methods that give the vacuum field on the plasma boundary S
of a free-boundary equilibrium: point sources and Nyström in MILCA, BIEST, and
NESTOR in VMEC++ and VMEC2000, with the flux-surface closure for reference. Two
tests have exact answers: the exterior Neumann problem alone (test E) and the
full free-boundary solve (test F). Only public or synthetic inputs enter. In
test E with the far current loops, BIEST gives the smallest error within 1 s on
all three surfaces, and within 100 s it reaches 1.5e-4 and 5.0e-6 on `qa` and
`hsx` against 2.6e-3 and 4.0e-5 for the next method (Nyström). Point sources
are best within 100 s on `ell` with the far loops and the helix and on `hsx`
with the helix. Test F is open.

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

- Virtual casing (branch `bench/manufactured-free-boundary`) gives B_p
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
| `ell` | rc(0,0) = 1, rc(1,0) = zs(1,0) = 0.3, rc(1,1) = -zs(1,1) = 0.05 | 5 | 1.000 | 0.304 |
| `qa` | precise QA, `input.LandremanPaul2021_QA` ([manifest](../configurations/manifest.json)) | 2 | 1.000 | 0.219 |
| `hsx` | HSX, s = 1 of `wout_QHS_mn1824_ns101.nc` (Zenodo 20834749, CC-BY-4.0) | 4 | 1.212 | 0.158 |

Filament sets, with d_f the smallest distance of a filament from S and B_ref
the largest |B_f| on S (128 theta x 64 phi points per period):

| set | filaments | I [kA] | d_f/a (ell, qa, hsx) | B_ref [T] (ell, qa, hsx) |
|---|---|---|---|---|
| `loops-far` | 3 rings of radius 0.1 a per half period, +-100 kA each | 0 | 0.25, 0.25, 0.25 | 0.036, 0.097, 0.144 |
| `loops-near` | the same rings moved towards S | 0 | 0.08, 0.08, 0.08 | 0.297, 0.437, 1.11 |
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

## Test F: full free boundary

Every code solves the same case from the same VMEC input (start boundary,
profiles, toroidal flux, coil field on the same mgrid), and the result is the
largest and the rms in-plane distance of its boundary from the exact one on
32 planes per period (`fb_distance.py`).

| case | exact boundary | beta | I |
|---|---|---|---|
| `qa` | flux surface of the precise-QA coils with toroidal flux 0.02508 Wb, traced (`free-boundary-reference`) | 0 | 0 |
| `hsx` | flux surface of the HSX coils through R = 1.50 m on phi = 0, traced | 0 | 0 |
| `solovev` | Solov'ev equilibrium held by the exact external field (`free-boundary-exact`) | 1.7 % | prescribed iota |

| code | boundary condition | vacuum field | threads |
|---|---|---|---|
| VMEC2000 ([hiddenSymmetries/VMEC2000](https://github.com/hiddenSymmetries/VMEC2000) 728af8b, MIT) | pressure balance | NESTOR | 1 (no OpenMP) |
| VMEC++ 0.9.3 (PyPI) | pressure balance | NESTOR | 8 |
| MILCA, pressure balance | pressure balance | Nyström or point sources | 8 |
| MILCA, closure | n . B_c = 0 on S (`qa`, `hsx` only) | none | 8 |

Rows with different boundary conditions are not compared with each other.

## Test E results

Figure `exterior.png` (written by `plot_exterior.py`, not tracked): e of (6)
against setup + solve time. Columns: surface, rows: filament set,
d_f the distance of the filaments from S. Lines with markers join the runs on
the front of each method, dots in the method's colour are its other runs, and
the 141 runs with e > 10 lie above the panels and are not shown. Each row has
its own error range. NESTOR + fade (dashed) covers NESTOR where both agree.

The 2736 completed runs (failed runs not counted) ran on one node per surface
(two AMD EPYC 9455, 48 cores each). The longest took 198 s (BIEST, `hsx`,
128 x 245 nodes), so no run reached the 900 s limit.

Best e within a wall-time budget, given as e on `ell`, `qa`, `hsx`. The full
table with memory, condition numbers and e_h is
[exterior-budget.md](exterior-budget.md), the front points are in
[exterior-fronts.txt](exterior-fronts.txt).

| set | method | <= 0.1 s | <= 1 s | <= 10 s | <= 100 s |
|---|---|---|---|---|---|
| `loops-far` | point sources | 5.4e-02, 2.9e-01, 3.5e-01 | 2.6e-03, 2.3e-01, 1.1e-01 | 7.5e-05, 7.3e-02, 1.2e-02 | 6.7e-07, 2.1e-02, 9.2e-03 |
| `loops-far` | Nyström | 1.7e-02, 1.2e-01, 1.1e-01 | 3.7e-03, 5.3e-02, 2.2e-02 | 1.9e-05, 1.2e-02, 4.7e-03 | 2.5e-06, 2.6e-03, 4.0e-05 |
| `loops-far` | BIEST | 2.2e-03, 1.2e-01, 9.8e-02 | 1.3e-05, 1.3e-02, 3.0e-03 | 1.0e-06, 1.5e-04, 5.9e-05 | 1.0e-06, 1.5e-04, 5.0e-06 |
| `loops-far` | NESTOR | 1.3e-02, 1.3e-01, 2.9e-01 | 1.8e-04, 8.3e-02, 6.2e-02 | 1.1e-04, 2.5e-02, 1.4e-02 | 1.1e-04, 7.5e-03, 6.2e-03 |
| `loops-far` | NESTOR + fade | 1.3e-02, 1.3e-01, 1.0e-01 | 1.8e-04, 8.3e-02, 3.1e-02 | 1.1e-04, 2.5e-02, 1.3e-02 | 1.1e-04, 4.5e-03, 7.4e-03 |
| `loops-near` | point sources | 3.7e-01, 3.0e-01, 3.3e-01 | 1.0e-01, 2.1e-01, 1.6e-01 | 2.7e-02, 1.9e-01, 8.6e-02 | 1.1e-02, 1.9e-01, 8.6e-02 |
| `loops-near` | Nyström | 2.2e-01, 4.4e-01, 3.7e-01 | 7.5e-02, 4.0e-01, 3.2e-01 | 9.4e-03, 2.3e-01, 2.0e-01 | 9.4e-03, 1.1e-01, 4.8e-02 |
| `loops-near` | BIEST | 2.1e-01, 2.9e-01, 4.3e-01 | 1.5e-02, 2.4e-01, 1.9e-01 | 1.5e-02, 2.6e-02, 4.1e-02 | 1.5e-02, 2.6e-02, 4.1e-02 |
| `loops-near` | NESTOR | 1.9e-01, 3.8e-01, 3.9e-01 | 1.2e-01, 3.8e-01, 3.1e-01 | 7.3e-02, 3.0e-01, 1.8e-01 | 7.1e-02, 1.8e-01, 1.2e-01 |
| `loops-near` | NESTOR + fade | 1.9e-01, 2.9e-01, 3.6e-01 | 1.2e-01, 2.9e-01, 3.1e-01 | 7.3e-02, 2.9e-01, 1.8e-01 | 7.1e-02, 1.8e-01, 1.2e-01 |
| `helix` | point sources | 5.5e-07, 8.3e-02, 1.0e-01 | 4.1e-11, 7.6e-02, 2.6e-02 | 1.6e-14, 1.1e-02, 9.4e-04 | 1.6e-14, 3.7e-03, 4.8e-04 |
| `helix` | Nyström | 3.1e-05, 1.9e-01, 2.6e-01 | 8.7e-07, 8.0e-02, 2.0e-01 | 4.0e-08, 3.2e-02, 1.2e-01 | 3.2e-08, 4.7e-03, 9.0e-03 |
| `helix` | BIEST | 1.4e-06, 3.5e-01, 2.7e-01 | 2.8e-12, 3.1e-02, 3.6e-02 | 2.6e-12, 4.8e-04, 5.4e-03 | 2.6e-12, 4.8e-04, 8.0e-04 |
| `helix` | NESTOR | 1.4e-05, 1.5e-01, 2.4e-01 | 5.5e-07, 5.9e-02, 1.4e-01 | 1.8e-07, 3.6e-02, 1.0e-01 | 3.6e-08, 1.3e-02, 5.9e-02 |
| `helix` | NESTOR + fade | 1.4e-05, 1.5e-01, 1.7e-01 | 5.5e-07, 5.9e-02, 1.4e-01 | 1.8e-07, 3.6e-02, 1.0e-01 | 3.6e-08, 8.9e-03, 6.0e-02 |

- `loops-far` within 1 s: BIEST 1.3e-5, 1.3e-2, 3.0e-3, 4 to 14 times below the
  next method.
- `loops-far` within 100 s: `ell` point sources 6.7e-7 (BIEST 1.0e-6, Nyström
  2.5e-6), `qa` BIEST 1.5e-4 (Nyström 2.6e-3), `hsx` BIEST 5.0e-6 (Nyström
  4.0e-5). NESTOR reaches 1.1e-4, 7.5e-3 and 6.2e-3.
- `helix`: point sources reach 1.6e-14 on `ell` within 10 s and 4.8e-4 on `hsx`
  within 100 s (BIEST 2.6e-12 and 8.0e-4). On `qa` BIEST reaches 4.8e-4 (point
  sources 3.7e-3).
- `loops-near` (d_f = 0.08 a): no run gets below 9.4e-3 (Nyström, `ell`). BIEST
  is best within 100 s on `qa` and `hsx` with 2.6e-2 and 4.1e-2.
- The `ell`, `loops-far` fronts of BIEST and NESTOR end at the top of their
  ladders, where e still falls with resolution: BIEST stays at 1.0e-6 for
  tolerances 1e-6 to 1e-12 at 128 x 84 nodes, against 3.3e-5 at 96 x 63, and
  NESTOR falls from 5.1e-3 (mpol 24) to 8.3e-4 (mpol 32) and 1.1e-4 (mpol 40).
- NESTOR + fade: e within 1 % of NESTOR in all 156 runs on `ell`. On `qa` and
  `hsx` NESTOR has e > 1 in 65 runs (up to 3.1e2), NESTOR + fade in none (at
  most 0.8). The best e within 100 s on `loops-far` changes from 7.5e-3 to
  4.5e-3 on `qa` and from 6.2e-3 to 7.4e-3 on `hsx`.
- Peak memory at the top of the ladders on `ell`, `qa`, `hsx`: Nyström 9.5, 45
  and 32 GB (160 x 105, 128 x 293 and 128 x 245 nodes, three dense n x n
  matrices), BIEST 13, 29 and 48 GB (128 theta nodes, tolerance 1e-12), NESTOR
  12, 22 and 22 GB (mpol 40), point sources at most 2.7 GB.
- Condition numbers: Nyström 5.1 to 17.7 in all 201 completed runs. Point
  sources 24 to 1.1e19, above 1/eps = 4.5e15 in 114 of 1332 runs, among them
  the `ell`, `helix` runs with e = 1.6e-14. Point sources have e > 1 in 259 of
  1332 runs (up to 1.3e8).
- e_0.05a of the best `loops-far` runs within 100 s on `ell`, `qa`, `hsx`: BIEST 1.0e-8, 1.5e-7,
  1.1e-7, point sources 1.8e-8, 3.1e-3, 1.8e-3.
- 27 Nyström runs failed (exit code 1). FortFEM's `toroidal_nystrom_build`
  rejects them as input: it needs 2 r0 + q <= min(nt, nfp np), with r0 the
  radius of the polar patch in grid units, q the Lagrange order, nt the theta
  nodes and np the phi nodes per period. These are the rules (r0, q) = (8, 10)
  at nt = 24 and (12, 12) at nt = 24 and 32, for each of the three filament
  sets on each surface. The same rules run on the finer grids. The memory guard
  stopped no job (node peaks 34, 93 and 87 GB on `ell`, `qa`, `hsx`).

## Test E at fixed resolution

e on `loops-far` (nodes or unknowns of the first three methods in brackets):

| surface | point sources, alpha 0.6, nst 64, nh 24 (3136) | Nyström, 64 x 48 (3072) | BIEST, 48 x 32, tolerance 1e-8 (1536) | NESTOR, mpol 8, ntor 4 on `ell`, mpol 10, ntor 8 otherwise |
|---|---|---|---|---|
| `ell` | 1.6e-4 | 4.1e-3 | 1.4e-2 | 3.0e-1 |
| `qa` | 1.1 | 1.8e-1 | 4.2e-1 | 3.2e-1 |
| `hsx` | 2.1e-1 | 2.5e-1 | 4.3e-1 | 2.6 |

e_0.05a of the same runs: point sources 1.1e-5 (`ell`), BIEST 2.3e-3,
1.3e-1, 9.7e-2. On `qa` and `hsx` these resolutions are too coarse for every
method.

Condition numbers, 1-norm estimates. For point sources that of the triangular
factor R of the collocation matrix (whose singular values are the matrix's):

| | `ell` | `qa` | `hsx` |
|---|---|---|---|
| Nyström, 1/2 - D, 32 x 24 and 64 x 48 | 5.1 | 18 | 14 to 15 |
| point sources, alpha 0.5, nst 32, nh 12 | 4.7e6 | 2.3e5 | 1.8e5 |
| point sources, alpha 0.6, nst 64, nh 24 | 4.4e10 | 1.5e8 | 1.8e8 |

Point sources on `qa`, `helix`, alpha 0.5, nst 24: as nh rises from 8 to 48,
the relative residual of (2) at the collocation points falls from 5.1e-2 to
2.3e-2 while e rises from 0.088 to 7.7 and the condition number from 1.7e4
to 5.0e5. The fit then trades tangential error for normal error.

## Strengths and limits

| method | strength | limit |
|---|---|---|
| point sources | e 1.6e-4 on `ell`, `loops-far` with 3136 unknowns against 4.1e-3 for Nyström with 3072 nodes, B_p off S, shape derivative | condition number up to 1.1e19 in the ladders, e not monotone in nh (`qa`, `helix`) |
| Nyström | condition number 5 to 18 on every grid tried, shape derivative | dense: three n x n matrices for n nodes (45 GB at 37504 nodes), B_p off S not provided |
| BIEST | smallest e within 1 s on every surface for `loops-far`, B_p off S | no shape derivative, peak memory up to 48 GB at 128 x 245 nodes |
| NESTOR | peak memory 20 MB at mpol 10, ntor 6 | B_t only on S, no shape derivative, e > 1 in 65 runs on `qa` and `hsx` without the fade change of NESTOR + fade |

## Open

- Wall times are measured with five ladders sharing a node's memory
  bandwidth. Times of single runs on an idle node are not measured.
- Test F results.
- VMEC++ with BIEST inside the free-boundary iteration (a VMEC++ fork whose
  BIEST build needs MKL): not run.
- Cost of the shape derivative of point sources and Nyström relative to one
  evaluation of B_t.
- The manufactured finite-beta case of `bench/manufactured-free-boundary` is
  validated only for a configuration that is not public, so it stays out of
  this directory.

## Files

| file | purpose |
|---|---|
| `gen.py` | surfaces, filaments, targets and `meta.json` of test E |
| `exterior.f90` | point sources and Nyström (CMake target `benchmark_exterior`) |
| `biest_bench.cpp`, `nestor_bench.cc`, `exterior_common.hpp` | BIEST and NESTOR drivers |
| `build.sbatch`, `ladder.sbatch`, `node.sh`, `ladder.sh`, `cases.txt` | builds and ladders of test E, one node per surface |
| `plot_exterior.py` | fronts (`exterior.png`) and table of the best e within time budgets |
| `exterior-fronts.txt`, `exterior-budget.md` | output of `plot_exterior.py` for the runs above (the figure is regenerated, not tracked) |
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
sbatch --array=0-69%24 --dependency=afterok:$P --export=ALL,PY=<python>,XVMEC=<xvmec> fb_run.sbatch
cat runs/*/done.txt
```
