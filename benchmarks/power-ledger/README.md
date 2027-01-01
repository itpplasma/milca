# 0-D power balance against cfspopcon

Results: [docs/power-ledger.md](../../docs/power-ledger.md#against-cfspopcon).

Settings of both codes. Density, temperature and composition are read from the ledger of MILCA, the rest stands in `iter-flat.nml` and at the top of the script:

| Setting | MILCA | cfspopcon | |
|---|---|---|---|
| \(I\), \(B\), \(R\), \(a\), \(\kappa\), volume | 15 MA, 5.3 T, 6.2 m, 2 m, 1.7, 815 m³ | as MILCA | same |
| profiles of \(n\), \(T_e\), \(T_i/T_e\) | flat, 1.02·10²⁰ m⁻³, 9.33 keV, 0.9 | as MILCA | same |
| helium, impurity of charge 7 | 2.1 %, 1.45 % of the electrons | as MILCA | same |
| ohmic power | 1 MW | as MILCA | same |
| confinement law | IPB98(y,2), mass 2.5 | as MILCA | same |
| radiation in the loss power of the law | bremsstrahlung, synchrotron and 1/3 of the lines subtracted | nothing subtracted | unlike, converted by the factor |
| reactivity of D-T | Bosch and Hale | Bosch and Hale | same |
| energy per reaction, of it alpha | 17.59, 3.52 MeV | 17.6, 3.52 MeV | unlike, 6·10⁻⁴ of the fusion power |
| bremsstrahlung | Svensson 1982 | Stott 2005, (13) | unlike, does not enter the heating of the law in cfspopcon |
| alpha particles that stay | all | all | same |

```sh
ninja -C BUILD operating_map
BUILD/operating_map iter-flat.nml ../../knowledge > WORK/ledger.txt                # 1 s
python3 -m venv WORK/venv && WORK/venv/bin/pip install cfspopcon==9.0.2 xarray==2026.4.0
WORK/venv/bin/python cfspopcon_point.py WORK/ledger.txt                            # 5 s
```

[cfspopcon](https://github.com/cfs-energy/cfspopcon) 9.0.2, commit `344a6cc9cc5d0813667e7fa45070f79f618983a6`, MIT licence, runs from its package outside of this repository.
The lock file of that version has xarray 2026.4.0. The newest xarray stops with an error in `apply_ufunc`.
