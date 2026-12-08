# Fixed-boundary accuracy against time

Time to a given geometric accuracy of every nested fixed-boundary mode of
`nested_equilibrium` and of VMEC++, DESC and GVEC, each on its own resolution
ladder, on the same decks, node type and thread count (8).

## Cases

| Case | Deck | Reference |
|---|---|---|
| `landreman_sheared` | sheared Landreman family, eps 0.6, saxis 2.4, lam 1.6, delta 0.2 (`landreman-sheared.nml`) | exact surfaces |
| `issan_sheared` | the same with the symmetry-breaking tau = 0.4 (`issan-sheared.nml`), no stellarator symmetry | exact surfaces |
| `w7x_std` | simsopt `input.W7-X_standard_configuration` | finest MILCA run |
| `precise_qa`, `precise_qh` | simsopt `input.LandremanPaul2021_QA`, `input.LandremanPaul2021_QH_reactorScale_lowres` | finest MILCA run |
| `li383` | simsopt `input.li383_low_res` | finest MILCA run |
| `aries_cs_n3are` | simsopt `input.n3are_R7.75B5.7_lowres` | finest MILCA run |
| `heliotron`, `ncsx` | DESC examples `HELIOTRON_output.h5`, `NCSX_output.h5` | finest MILCA run |

simsopt at 631cbe7361927a4800691645b5cc86a9abeab95c and DESC at
f2e006d1cc8e6ccb6055d552b967c49e1ed69129, both MIT licence. The public
inputs pass through [devices/prep_vmec.py](../devices/prep_vmec.py):
GAMMA = 0, boundary cut to m <= 6, |n| <= 6, and a current profile replaced
by the iota of a VMEC++ run of the deck as given. Every deck therefore
prescribes iota, and iota is an input, not an accuracy measure.

`fixed_pareto_exact ORACLE.nml DECK REFDIR` writes the exact decks: the
Fourier boundary (m <= 10, |n| <= 6) and degree-12 fits of iota(s) and p(s)
of the closed-form equilibrium, and the exact axis and surfaces psi(s) in
REFDIR. Its summary gives the floor that the deck itself sets: the largest
distance of the deck boundary from the exact one and the relative profile
fit error. Both sheared equilibria are Mercier-unstable
([nested README](../nested/README.md#limits-of-the-exact-references)), so an
energy minimiser need not reach them, while a stationary solver may.

## Codes and ladders

| Code | Levels |
|---|---|
| MILCA inverse map, `sf-L1` ... `sf-L6` | (elements, degree, m, n) = (8, 3, 6, 6), (12, 3, 8, 7), (16, 4, 10, 8), (24, 4, 12, 10), (32, 5, 14, 12), (48, 5, 16, 14) |
| MILCA direct map, `direct-L1` ... `direct-L4` | the same, `direction = 'direct'` |
| MILCA stationary solve, `sfs-L1` ... `sfs-L4` | the same, `stationary = .true.` |
| MILCA triangle map, `tri-24`, `tri-fine` | 24 boundary nodes, degree 3, map_ntor 6; 32 nodes, degree 4, map_ntor 8 |
| VMEC++, `vmecpp-V1` ... `vmecpp-V4` | (ns, mpol, ntor) = (51, 6, 5), (101, 8, 6), (201, 12, 8), (401, 14, 10), ftol 1e-14 |
| DESC, `desc-D1` ... `desc-D4` | (L, M, N) = (6, 6, 6), (8, 8, 7), (12, 12, 8), (16, 16, 10), automatic continuation from the boundary |
| GVEC, `gvec-L1` ... `gvec-L4` | the MILCA levels L1 ... L4 (same representation), minimize_tol 1e-10 |

The spline-Fourier modes take stellarator-symmetric decks only, so
`issan_sheared` runs on the triangle map, VMEC++, DESC and GVEC. DESC and
GVEC take the boundary orientation, flux sign and axis guess from a VMEC++
wout of the deck and then start from their own initial guess
([checks](../flux-map-standard/checks/)). Without a converged VMEC++ run, a
300-iteration VMEC++ run at ns 16 supplies these conventions
(`conventions_wout.py`).

## Measures

- Error: the largest distance (m) of the magnetic axis and of the s = 0.25,
  0.5 and 1 surfaces from the reference, over 64 planes of one period
  ([label-qa curve distance](../label-qa/compare.py)). The s = 1 distance is
  the boundary representation of the code.
- Solve time: the time a code reports for its solve (VMEC++, DESC including
  JIT compilation, GVEC), else the process wall time (MILCA). Runs that end in
  less than 60 s are repeated three times and the minimum is kept
  (`timed.py`). Peak memory is the largest resident set of the process tree.
- Status: converged, not converged (solver limit reached) or failed. Only
  converged runs enter the time-to-target table.

The non-exact reference `sf-L6` counts as converged when the distances of
`sf-L3` ... `sf-L5` from it fall geometrically and the ladders of at least one
independent code approach it to within its last step. `compare.py` prints
both. `--reference CODE` selects another run.

## Commands

On a Slurm cluster whose `~/opt/milca-env.sh` sets the compilers and `MILCA_CMAKE_ARGS`:

```bash
B=RUNROOT; mkdir -p $B/logs; cp mem_guard.sh $B/
export B COMMIT=SHA PYV=VMECPP_PYTHON PYD=DESC_PYTHON PYG=GVEC_PYTHON GUARD=$B/mem_guard.sh
sbatch -o $B/logs/prep-%j.out prepare.sbatch
B=$B bash plan.sh                     # after prepare: tasks-{vmecpp,milca,third}.txt
sbatch --array=0-N%32 -o $B/logs/v-%A_%a.out --export=ALL,SET=vmecpp run.sbatch
sbatch --array=0-N%40 -o $B/logs/m-%A_%a.out --export=ALL,SET=milca run.sbatch
sbatch --array=0-N%24 --dependency=afterany:VJOB -o $B/logs/t-%A_%a.out --export=ALL,SET=third run.sbatch
$PYD compare.py $B $B/compare > $B/compare/table.txt
```
