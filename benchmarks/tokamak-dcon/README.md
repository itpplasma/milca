# Fixed-boundary tokamak n = 1 spectra against DCON

MILCA's flux-coordinate oracle and DCON (Fortran
[GPEC](https://github.com/PrincetonUniversity/GPEC), MIT, `install/LICENSE`)
on the same G-EQDSK files, with the wall on the surface psin = PSIN. Results
and their interpretation:
[stability.md](../../docs/stability.md#tokamak-comparison-with-dcon).

| File | Purpose |
|---|---|
| `solovev_geqdsk.py` | Solov'ev equilibrium (kappa, a, q(0), Q) as a G-EQDSK file, boundary on psin = 0.8 |
| `bateman_geqdsk.py` | F^2 -> F^2 + C of a G-EQDSK file: the same flux map with q(0) moved to a given value |
| `run_dcon.sh` | DCON run with equil.in, dcon.in and vac.in written from key=value items |
| `compare.sh` | DCON zero crossings and MILCA unstable count on one file, same harmonic window |
| `milca_ladder.sh` | MILCA radial cells, packing, window and gamma ladder on one file |
| `marginal_q0.sh` | bisection of the marginal q(0) of the Solov'ev family in either code |

## Normalisation

MILCA: uniform mass density, eigenvalues omega^2 in units of
omega_A^2 = B0^2/(mu0 R0^2) with B0 = |F|/R and R0 = R on the magnetic axis;
the count is the number of eigenvalues below -1e-4 omega_A^2 (Sylvester
inertia). DCON gives no fixed-boundary eigenvalue: its count is the number of
zero crossings of its criterion function between psilow and psihigh. Both are
compared as counts and as marginal values of q(0), which do not depend on
either normalisation. MILCA's gamma = 0 is the comparison model, since DCON's
energy has no compression term.

## Commands

With `dcon` the GPEC binary and `milca` the CTest executable
`test_toroidal_benchmarks`:

```bash
python3 solovev_geqdsk.py 1.5 0.24343225333311499 0.98 0.4444444444444444 s.geqdsk
./compare.sh "$dcon" "$milca" s.geqdsk run 0.8 -- cells=48
./milca_ladder.sh "$milca" s.geqdsk 0.8 -12 17
./marginal_q0.sh milca "$milca" 0.24343225333311499 0.85 0.88 mq cells=96
./marginal_q0.sh dcon "$dcon" 0.24343225333311499 0.85 0.88 mq SINGFAC=1e-5
"$build/test_ideal_free_boundary" fixed_kink_q0 0.98 0.30
```

The last line is the same equilibrium on MILCA's map lane (P3 rings, no
Fourier window), with q(0) and the radius of q = 1 in rho = sqrt(psin/0.8)
as arguments. The DIII-D-like case is the TokaMaker equilibrium shipped
with GPEC (`docs/examples/DIIID_ideal_example/TkMkr_D3Dlike_Hmode.geqdsk`),
with q(0) moved by `bateman_geqdsk.py` and the wall on psin = 0.95.

CTest `toroidal_benchmark_eqdsk_solovev` reads the q(0) = 8/9 file and
checks the oracle eigenvalue of `test_ideal_flux_tokamak`.
