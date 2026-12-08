# Nested modes on public device decks

Every nested mode of `nested_equilibrium` against VMEC++ on 21 public
fixed-boundary decks, with the runner of [spline-fourier](../spline-fourier/README.md)
(codes `sf-L1` ... `sf-REF`, `direct-L2`, `direct-L4`, `tri-24`, `tri-fine`,
`vmecpp-101`, `vmecpp-201`).

## Decks

- simsopt test files (github.com/itpplasma/simsopt at
  631cbe7361927a4800691645b5cc86a9abeab95c, MIT licence)
- VMEC++ test data (github.com/proximafusion/vmecpp at
  8ae32bc4387a9af5cfac22de05d5ca175847b127, MIT licence)
- the DESC examples (github.com/PlasmaControl/DESC at
  f2e006d1cc8e6ccb6055d552b967c49e1ed69129, MIT licence), converted by
  `prep_desc.py` with DESC's `VMECIO.write_vmec_input`.

The 21 decks are Solov'ev (VMEC++ `solovev_analytical`), circular tokamak
(simsopt, also at A = 100), D-shaped tokamak (DESC `DSHAPE`), rotating
ellipse, near-axis QA at A = 80, QA nfp 2, QH nfp 4, QH at beta 5 %, CFQS,
Nuehrenberg-Zille QHS (all simsopt), HSX, WISTELL-A, NCSX, ARIES-CS (DESC),
ARIES-CS-like `n3are` (simsopt), ESTELL, ATF, heliotron at beta 10 % (DESC),
CMA (VMEC++) and the purely toroidal field (simsopt).

`prep_vmec.py` sets GAMMA = 0, cuts the boundary to m <= 6, |n| <= 6 and
replaces a current profile (NCURR = 1) by the iota of a VMEC++ run of the
deck as given (ns 51), a degree-7 power series in s. All codes run that deck.
`axis_keys.py` writes the magnetic axis of a VMEC++ wout as the start axis
(`milca.keys`) for decks whose start map folds about the centroid axis.
DESC's own solutions use the uncut boundary and, for current-driven examples,
DESC's current, so they are not compared.

## Comparison quantity

The maximum distance of the s = 0.5 surface from `sf-REF` over 64 planes of
one field period. A code fails when its start map folds or its solved map
folds. VMEC++ counts as not converged when it does not reach ftol 1e-13 in
60000 iterations. With iota = 0 everywhere, as for the purely toroidal field,
every nested map of the boundary is an equilibrium, so the distance compares
gauges, not accuracy.

## Reproduction

`A` is the run root holding the public inputs and the DESC `*_output.h5`
files.

```bash
mkdir -p $A/raw/vmec $A/raw/desc
python prep_desc.py $A/raw/desc/HSX_output.h5 $A/raw/descin/desc_hsx      # DESC env
python prep_vmec.py $A/raw/descin/desc_hsx/input.desc_hsx.desc $A/decks/desc_hsx
B=$A bash ../spline-fourier/plan.sh sf-L1 sf-L2 sf-L3 sf-L4 sf-REF direct-L2 direct-L4 \
    tri-24 tri-fine vmecpp-101 vmecpp-201
python dev_compare.py $A [$A2 ...] > table.json    # later run roots replace a code's run
python dev_plot.py table.json devices.png CASE=LABEL ...
```
