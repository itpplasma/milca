# Beam-target fusion against a figure of Jassby and PROCESS

Result: [docs/beam-fusion.md](../../docs/beam-fusion.md#comparison-with-open-codes-and-a-published-calculation).

```sh
ninja -C BUILD benchmark_beam_fusion
BUILD/benchmark_beam_fusion > milca.csv
python -I compare.py milca.csv jassby-fig1.csv > deviations.csv   # with PROCESS installed
```

`deviations.csv`: 100 (MILCA/other - 1) for a beam energy per column.

| Row | Definition |
|---|---|
| Q of Jassby | fusion energy of D-T, 17.6 MeV per reaction there and 17.59 here, over the energy of a deuteron at birth. Tritium of 3e19 m⁻³ without thermal motion |
| PROCESS same slowing down and cross section | mean of σv over the slowing ions for the critical energy of MILCA. The cross section function of PROCESS is replaced by the fit of Bosch and Hale, written again in `compare.py` |
| PROCESS same slowing down | mean of σv over the slowing ions for the critical energy of MILCA, cross section of PROCESS |
| PROCESS own slowing down | D-T reactions per beam ion in 1e20 m⁻³ of D and T in equal parts, target at rest in both codes, each with its own times and critical energies, same electron Coulomb logarithm |
| PROCESS own, warm | the same with ions of T_i = T_e in MILCA. PROCESS has no thermal motion of the target |

`jassby-fig1.csv`: Fig. 1 of D. L. Jassby, MATT-1115, read from the scan of OSTI 4218945 at 200 dots per inch as centres of the lines between the marks of both axes. Error 0.02 in Q and 1 keV.
Places where curves touch are left out.

| Code | Version | Licence |
|---|---|---|
| PROCESS | `9536f7ae69312a578a9f348b19c0ac8d0b276a21` | MIT |
