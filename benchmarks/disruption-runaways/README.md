# Current quench and runaway electrons

Results and their discussion: [docs/disruption-runaways.md](../../docs/disruption-runaways.md).

| File | Content |
|---|---|
| `dream_cases.py`, `dream.csv` | six current quenches in [DREAM](https://github.com/chalmersplasmatheory/DREAM) (MIT), commit 536ad443, 40 cells, 20000 steps, about 5 minutes each. `neon_deuterium` did not converge after 100 iterations |
| `milca_cases.py` | the same cases with `current_quench`, 2 s each |
| `validate.py` | `current_quench` against `experiments.csv` and `thresholds.csv` |
| `experiments.csv` | quench time and runaway current of six discharges in ASDEX Upgrade and JET |
| `thresholds.csv` | field and density at the onset of runaway electrons in TEXTOR, FTU and DIII-D |

The values of both tables are printed in these publications:

| Source | Download | SHA-256 |
|---|---|---|
| Insulander Bjoerk et al. 2021 | arxiv.org/pdf/2101.02575 | 8a65c845a873de719564965980553abededa2ee67181890a8f5ca986880846e2 |
| Papp et al. 2013 | arxiv.org/pdf/1308.2616 | e9371e62f8e7f9f66c01ee9c92ade91627aa4d1cf7ca45951206433d9128b858 |
| Granetz et al. 2014 | osti.gov/pages/servlets/purl/1376053 | 30e5c818a6b08f3a443307a0bb17c3067dd2d05c30e54baae16b3b846ec0162d |
| Granetz, lecture 2023 | iter.org/sites/default/files/education/5_1_RSG_presentation.pdf | 4b87974566c4058490b8f476d28a73d298023ffc673908776952addf042d7181 |

```sh
python dream_cases.py DREAM_HOME /tmp/dream > dream.csv
python milca_cases.py ../../build/current_quench /tmp/milca
python validate.py ../../build/current_quench /tmp/validate
```
