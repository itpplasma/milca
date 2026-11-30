# Label lane on the Landreman–Paul QA stellarator

Reference data for the ideal label lane
([equilibrium roadmap](../../docs/equilibrium-roadmap.md)) on the
fixed-boundary vacuum (p = 0) Landreman–Paul QA deck
`benchmarks/nested/input.landreman-paul-qa` (NFP 2, source in
[nested](../nested/README.md)).

## Case

The deck prescribes zero net toroidal current (NCURR = 1, CURTOR = 0). The
label lane prescribes the flux profiles. The benchmark problem is therefore the
same boundary with the rotational transform of the current-free VMEC++ state,
fitted by a power series of degree 6 in s (normalised toroidal flux) and
prescribed in `input.landreman-paul-qa-iota` (NCURR = 0, AI = fit). In label
form

    chi = s,  F(chi) = -PHIEDGE chi/(2 pi),  G'(chi) = -iota(chi) PHIEDGE/(2 pi),  p = 0,

with signs in MILCA's E4 convention. VMEC has signgs = -1 for this deck.
iota falls from 0.42304 on the axis to 0.41577 at the edge, and the degree-6
fit deviates by at most 4.4e-5. The fit moves the surfaces by less than
1e-4 m (minor radius about 0.17 m), so the prescribed-iota problem is the QA
equilibrium to that level.

## Reference files

`make_reference.py` runs VMEC++ (Python package) and VMEC2000 on both decks
(ns 16, 51, 101, FTOL 1e-14, MPOL 16, NTOR 12 as in the deck), writes the
prescribed-iota deck and, from the prescribed-iota VMEC++ state, the reference
to `benchmarks/label-qa/reference/` under `MILCA_DATA_DIR` (or `--out`). wout
files go to the sibling `work/`.

| file | content |
|---|---|
| `iota_coefficients.txt` | c_0..c_6 of iota(s) = sum c_k s^k, PHIEDGE and NFP in the header |
| `iota.txt` | s, iota of VMEC++ (full grid, ns 101) |
| `axis.txt` | phi, R, Z of the magnetic axis on 64 planes phi = 2 pi k/(64 NFP), one period |
| `surface_s0.25.txt`, `_s0.50`, `_s1.00` | phi, VMEC theta, R, Z, \|B\| on the same planes, 128 equally spaced theta |
| `summary.json` | versions, residuals, energy, cross-code differences |

Fourier coefficients between full-grid surfaces are linear in s. \|B\| (half
grid) is linear between half-grid surfaces and extrapolated linearly to s = 1.
The energy is

    W = int |B|^2/2 dV = (2 pi)^2 wb,

over the torus with B in tesla and without mu0. The reference values are
W = 0.281794 T^2 m^3 (W/mu0 = 2.2424e5 J) and volume 0.564712 m^3. VMEC
converges at first order in 1/ns. Extrapolated from ns 101 and 151, the
reference error is about 1.3e-4 m at the axis and 2e-5 m at s = 0.25 and 0.5,
the level below which a MILCA difference is not resolved.

## Comparison quantities

`compare.py DIR` reads a MILCA result in the same layout (`axis.txt`,
`surface_s*.txt` with any theta on the 64 planes, optional `iota.txt` and
`summary.json` with `energy_T2m3`) and prints

- axis max \|dR\|, \|dZ\|,
- the distance of each point to the reference curve of its plane
  (trigonometric interpolant, Newton iteration for the closest point, max and
  rms),
- the relative \|B\| difference at the closest point,
- the iota and energy differences.

## Commands

```sh
python make_reference.py --xvmec XVMEC
python compare.py MILCA_OUTPUT_DIR
```

## Provenance

VMEC++ 0.9.3 (Python package, github.com/proximafusion/vmecpp, MIT) and
VMEC2000 (github.com/itpplasma/VMEC2000, fork of hiddenSymmetries/VMEC2000,
MIT, commit fff954b025e4d0934a011c3a4c376d4d619807fa). Only their outputs are
used, and no code of either enters MILCA.
