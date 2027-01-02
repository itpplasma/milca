# Beam-target fusion against a figure of Jassby and PROCESS

Result: [docs/beam-fusion.md](../../docs/beam-fusion.md#comparison-with-open-codes-and-a-published-calculation).

```sh
ninja -C BUILD benchmark_beam_fusion
BUILD/benchmark_beam_fusion > milca.csv
python -I compare.py milca.csv jassby-fig1.csv > deviations.csv   # with PROCESS installed
python folding.py milca.csv > folding.csv                         # with DRESS installed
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

`folding.csv`: mean of σv over the slowing ions in warm fuel. Both codes use the fit of Bosch and Hale and the critical energy of MILCA, the average over both velocities is that of each code.

## TFTR 66887

```sh
BUILD/benchmark_beam_discharge tftr-66887.csv > tftr-66887-rates.csv
python slowing.py tftr-66887.csv tftr-66887-slowing.csv
```

`tftr-66887.csv`: R. V. Budny, Nucl. Fusion 34, 1247 (1994), Figs 3(b), 3(c), 9(a) and 11(a), read as centres of the lines on both sides of the axis, which agree within 2 %. Densities in 10¹⁹ m⁻³,
temperatures in keV, x = r/a. `DD` is the discharge, `DT` the prediction with 13 MW of D and 11.4 MW of T. Fast ions of D-T are shared out to D and T by steady births. Errors 2 % of the largest value.
The neutrons of TRANSP come from Figs 2(a) and 4 at 3.75 s, the energies of the fast ions (1.61 and 1.73 MJ) from Table I.

`tftr-66887-slowing.csv`: times to slow down in s of Fig. 7(a), read from the figure to 0.005, those of the alpha particles to 0.01.

| Code | Version | Licence |
|---|---|---|
| PROCESS | `9536f7ae69312a578a9f348b19c0ac8d0b276a21` | MIT |
| DRESS | pydress 1.0 of PyPI | MIT |
