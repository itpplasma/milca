# Nested modes on public device decks

Every nested mode of `nested_equilibrium` against VMEC++ on 21 public
fixed-boundary decks, with the runner of [spline-fourier](../spline-fourier/README.md)
(codes `sf-L1` ... `sf-REF`, `cemv-L2`, `cemv-L4`, `tri-24`, `tri-fine`,
`vmecpp-101`, `vmecpp-201`).

Decks:

- simsopt test files (github.com/itpplasma/simsopt at
  631cbe7361927a4800691645b5cc86a9abeab95c, MIT licence);
- VMEC++ test data (github.com/proximafusion/vmecpp at
  8ae32bc4387a9af5cfac22de05d5ca175847b127, MIT licence);
- the DESC examples (github.com/PlasmaControl/DESC at
  f2e006d1cc8e6ccb6055d552b967c49e1ed69129, MIT licence), converted by
  `prep_desc.py` with DESC's `VMECIO.write_vmec_input`.

`prep_vmec.py` sets GAMMA = 0, cuts the boundary to m <= 6, |n| <= 6 and
replaces a current profile (NCURR = 1) by the iota of a VMEC++ run of the
deck as given (ns 51), a degree-7 power series in s. All codes run that deck.
`axis_keys.py` writes the magnetic axis of a VMEC++ wout as the start axis
(`milca.keys`) for decks whose start map folds about the centroid axis.

```bash
A=$HOME/runs/devices; mkdir -p $A/raw/vmec $A/raw/desc   # public inputs and DESC *_output.h5
python prep_desc.py $A/raw/desc/HSX_output.h5 $A/raw/descin/desc_hsx      # DESC env
python prep_vmec.py $A/raw/descin/desc_hsx/input.desc_hsx.desc $A/decks/desc_hsx
B=$A bash ../spline-fourier/plan.sh sf-L1 sf-L2 sf-L3 sf-L4 sf-REF cemv-L2 cemv-L4 \
    tri-24 tri-fine vmecpp-101 vmecpp-201
python dev_compare.py $A [$A2 ...] > table.json    # later run roots replace a code's run
python dev_plot.py table.json devices.png CASE=LABEL ...
```

Result (aCluster, 8 cores per run, 30 November 2026): maximum distance in mm of
the s = 0.5 surface from `sf-REF` over 64 planes of one period. "fails": the
start map folds (`n3are`, also from the VMEC++ axis) or the solved map folds
(triangle mode); "n.c.": VMEC++ does not reach ftol 1e-13 in 60000 iterations.

| deck | GVEC mode L1 | L4 | CEMV L4 | triangle fine | VMEC++ ns 201 |
|---|---:|---:|---:|---:|---:|
| Solov'ev (VMEC++ `solovev_analytical`) | 0.0067 | 2.6e-07 | 1.6e-05 | 3e-05 | n.c. |
| circular tokamak (simsopt) | 0.17 | 0.00043 | 0.0012 | 0.043 | 0.0072 |
| circular tokamak, A = 100 (simsopt) | 0.056 | 0.0058 | 0.072 | 0.015 | 1.2 |
| D-shaped tokamak (DESC `DSHAPE`) | 0.1 | 5.8e-05 | 0.0021 | 0.0084 | 0.0065 |
| rotating ellipse (simsopt) | 0.18 | 0.008 | 0.066 | 0.08 | 0.13 |
| near-axis QA, A = 80 (simsopt) | 0.0004 | 1.6e-05 | 0.0002 | 9e-05 | 0.025 |
| QA, nfp 2 (simsopt) | 1.1 | 0.014 | 0.029 | 0.05 | 1.1 |
| QH, nfp 4 (simsopt) | 0.19 | 0.0064 | 0.027 | 0.025 | 0.053 |
| QH, beta 5 % (simsopt) | 16 | 8.1 | 8.9 | 7.1 | 10 |
| CFQS (simsopt) | 0.25 | 0.018 | 0.035 | 0.041 | 0.1 |
| Nuehrenberg-Zille QHS (simsopt) | 3.4 | 0.15 | 0.51 | 1.2 | 2.2 |
| HSX (DESC) | 4.1 | 0.35 | 0.76 | 0.2 | 2.6 |
| WISTELL-A (DESC) | 6.9 | 0.26 | 0.3 | 0.27 | 5.7 |
| NCSX (DESC) | 38 | 6.2 | 17 | fails | 32 |
| ARIES-CS (DESC) | 1.8e+02 | 36 | 88 | 48 | 1.4e+02 |
| ARIES-CS-like `n3are` (simsopt) | fails | fails | fails |  |  |
| ESTELL (DESC) | 1.1 | 0.029 | 0.063 | 1.2 | 0.082 |
| ATF (DESC) | 0.97 | 0.017 | 0.023 | 22 | 0.046 |
| heliotron, beta 10 % (DESC) | 1.3e+02 | 24 | 79 | fails | n.c. |
| CMA (VMEC++) | 5.7 | 0.37 | 1.6 | 1.1 | n.c. |
| purely toroidal field (simsopt) | 0.023 | 0.0011 | 78 | 33 | n.c. |

- The GVEC-mode ladder converges (L4 within 0.4 mm of REF) on 16 decks. On
  the 13 of them where VMEC++ reaches ftol 1e-13 at ns 201, VMEC++ is 2.7 to
  1600 times further from REF than GVEC mode L4 (median 16).
- Not converged at REF: QH at beta 5 %, NCSX, ARIES-CS and the heliotron at
  beta 10 % (L4 6 to 36 mm from REF); these are no accuracy gates.
- ATF: the triangle mode `tri-fine` ends 22 mm from REF at an energy
  6.7e-7 below it, a different state; open.
- The purely toroidal field has iota = 0 everywhere, so every nested map of
  the boundary is an equilibrium; the distances there compare gauges, not
  accuracy.
- DESC's own solutions (`raw/desc-ref`) use the uncut boundary and, for the
  current-driven examples, DESC's current; they are not compared.
