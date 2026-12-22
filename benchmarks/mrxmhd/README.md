# Multi-region relaxed MHD against SPECTRE and Biot-Savart

`milca_mrxmhd` and [SPECTRE](https://gitlab.com/spectre-eq/spectre) (MIT,
revision f4745f7) read the same TOML input and solve for the interfaces of
regions with $\nabla\times B=\mu B$
([model and gates](../../docs/equilibrium-mrxmhd.md)).

| File | Purpose |
|---|---|
| `compare_spectre.py` | distance in mm between the interfaces of MILCA and SPECTRE |
| `field_vs_biot_savart.py` | relative error of MILCA's field against the coil field |

```sh
milca_mrxmhd INPUT.toml MPOL NTOR ELEMENTS DEGREE NPERIOD
python3 benchmarks/mrxmhd/compare_spectre.py INPUT.toml.mrx SPECTRE_OUTPUT.toml
```

## Inputs

The verification cases with public inputs are tests:

```sh
ctest --test-dir build -R '^mrx_'
```

They cover exact Beltrami fields, two regions, and the vacuum field of the
[precise QA coils](../nn1_qa/README.md).

Open:

- The inputs of the W7-X and LHD comparisons in
  [docs/equilibrium-mrxmhd.md](../../docs/equilibrium-mrxmhd.md) and the coil
  module that `field_vs_biot_savart.py` imports are not published. The coils
  themselves are public (`fetch.py w7x lhd`).
- On SPECTRE's test input
  [`tests/wrapper/qa_3vol_light.toml`](https://gitlab.com/spectre-eq/spectre/-/blob/f4745f7/tests/wrapper/qa_3vol_light.toml)
  MILCA's Newton iteration stops unconverged after 20 steps, with a pressure
  imbalance of 2e-2 relative to the magnetic pressure, and the program exits
  with status 0 ([#843](https://github.com/itpplasma/milca/issues/843)). Whether SPECTRE
  converges on it has not been checked.
