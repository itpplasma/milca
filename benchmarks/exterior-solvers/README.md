# Vacuum methods of the free boundary

Comparison of the methods that give the vacuum field on the plasma boundary S
of a free-boundary equilibrium: point sources and Nyström in MILCA, BIEST, and
NESTOR in VMEC++ and VMEC2000, with virtual casing and the flux-surface
closure for reference. Two tests have exact answers: the exterior Neumann
problem alone (test E) and the full free-boundary solve (test F). Only public
or synthetic inputs enter. Errors against wall time from the resolution
ladders are open (see Open). The numbers below come from single runs at fixed
resolution.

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
midpoints of the theta = 0 and theta = pi points of S in each plane phi. BIEST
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
| NESTOR with the fade fix | VMEC++ 68078b8f of [itpplasma/vmecpp](https://github.com/itpplasma/vmecpp) (114bf38c plus a change of the regularised integrals near points where the grid does not resolve the curvature of S) | as NESTOR | as NESTOR | no | no |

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
R0 = rc(0, 0) and a = sqrt(sum_{m=1} (rc^2 + zs^2)/2):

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
| `helix` | R = R_A + 0.4 r_A cos(nfp phi), Z = Z_A + 0.4 r_A sin(nfp phi), (R_A, Z_A) the point of A and r_A the distance from it to the nearest point of S in the plane | 100 | 0.49, 0.21, 0.16 | 0.149, 0.372, 0.840 |

Error measures:

    (6)  e    = max |B_t| / B_ref                  over the method's nodes on S
    (7)  e_h  = max |B_p - B_f| / B_ref            at X + h n, X on S, h = 0.05 a and 0.25 a (256 points each)

The nodes in (6) are the method's own (point sources, which can be evaluated
anywhere: 128 x 32 points per period), so a coarse method is sampled at fewer
points. Wall time is setup plus solve without the evaluation of B_f, and
memory the peak resident set size of the process. Each method runs its own
ladder (`ladder.sh`):

| method | ladder |
|---|---|
| point sources | alpha 0.3 to 0.8, nst 16 to 96, nh 4 to 48 |
| Nyström | 24 to 160 theta nodes, phi nodes per period in the ratio R0/(nfp a), four polar rules, at most 40000 nodes |
| BIEST | 16 to 128 theta nodes, phi nodes as Nyström, quadrature and GMRES tolerance 1e-4 to 1e-12 |
| NESTOR | mpol 10 to 40, ntor within a factor 2 of mpol R0/(nfp a), grid (2 mpol + 6) x (2 ntor + 4) or twice that |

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

## Results at fixed resolution

e on `loops-far` (nodes or unknowns in brackets):

| surface | point sources, alpha 0.6, nst 64, nh 24 (3136) | Nyström, 64 x 48 (3072) | BIEST, 48 x 32, tolerance 1e-8 (1536) | NESTOR, mpol 8, ntor 4 on `ell`, mpol 10, ntor 8 otherwise |
|---|---|---|---|---|
| `ell` | 1.6e-4 | 4.1e-3 | 1.4e-2 | 3.0e-1 |
| `qa` | 1.1 | 1.8e-1 | 4.2e-1 | 3.2e-1 |
| `hsx` | 2.1e-1 | 2.5e-1 | 4.3e-1 | 2.6 |

e_0.05a of the same runs: point sources 1.1e-5 (`ell`), BIEST 2.3e-3,
1.3e-1, 9.7e-2. On `qa` and `hsx` no method converges at these resolutions.
The ladders reach about 2 to 3 times as many nodes per direction.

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
| point sources | e 1.6e-4 on `ell`, `loops-far` with 3136 unknowns against 4.1e-3 for Nyström with 3072 nodes, B_p off S, shape derivative | condition number up to 4.4e10, e not monotone in nh (`qa`, `helix`) |
| Nyström | condition number 5 to 18 on every grid tried, shape derivative | dense: three n x n matrices for n nodes, B_p off S not provided |
| BIEST | B_p off S | no shape derivative, peak memory 0.27 to 1.4 GB at 48 x 32 nodes |
| NESTOR | peak memory 16 to 27 MB at mpol 8 to 10 | B_t only on S, no shape derivative |

## Open

- Error-against-time fronts and best e within 0.1, 1, 10 and 100 s for every
  method, surface and set (`plot_exterior.py`).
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
