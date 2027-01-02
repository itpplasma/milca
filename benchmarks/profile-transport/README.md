# Profile transport against TORAX and measurements

Results and references: [docs/profile-transport.md](../../docs/profile-transport.md). Downloaded data stay outside the repository.

| Script | Reference | Terms |
|---|---|---|
| `torax_case.py` | TORAX v2.0.0, https://github.com/google-deepmind/torax, commit fcd40a629d77de5472f166f025d68e49f8c8c483 | Apache 2.0 |
| `profile_database.py`, `ufile.py` | ITPA profile database, public releases of 1998 and 2008, copy of the Internet Archive | free with citation |
| `jet_stiffness.py` | 58 points from the vector graphics of Fig. 1 of arXiv:1303.2217, reading error 0.01 in R/L_Ti, table 2 there prints experimental errors of 0.2 to 0.9 | numbers cited |
| `wendelstein.py` | central values in the text and profiles read from Figs. 3 and 7 of doi:10.1088/1741-4326/ac1653 | CC BY 3.0 |
| `iter_gene.py` | profiles, sources and results of ITER with GENE-Tango, vector graphics of arXiv:2511.03336 | numbers cited |
| `stellarator_itg.py` | 100705 nonlinear gyrokinetic runs, doi:10.5281/zenodo.14867777 | CC BY 4.0 |

The head of each script gives its command. `torax_evolution.py`, with the same version of TORAX, compares
[the evolution in time](../../docs/profile-evolution.md#comparison-with-torax). Its decks for `profile_evolution` and its table are in `evolution/`.
`torax_current.py` adds [the current](../../docs/profile-evolution.md#current-against-torax), with a deck and the table in `current/`.
Its equilibrium is `../current-diffusion/equilibrium.nml`.

| Discharge | $T_e$ model/measured at rho 0.2, 0.4, 0.6 | $T_i$ |
|---|---|---|
| AUG 6136, H-mode | 0.76, 0.75, 0.86 | not measured |
| DIII-D 82188, H-mode | 1.03, 0.93, 0.90 | 1.07, 0.98, 0.95 |
| DIII-D 118446, hybrid | 1.10, 1.06, 1.00 | 0.69, 0.76, 0.89 |
| JET 40542, hot ions | 0.71, 0.57, 0.56 | 0.37, 0.34, 0.60 |
| JT-60U 21810, L-mode | 1.04, 1.05, 1.07 | 1.34, 1.22, 1.09 |
| TFTR 74897, H-mode | 0.93, 0.97, 0.98 | 0.99, 1.71, 1.40 |
| TFTR 102257, supershot | 1.05, 1.04, 1.07 | 1.54, 1.95, 1.42 |

Zero-dimensional quantities of the discharges give the field and, for AUG and JT-60U, the effective charge. The density,
sources, change of the stored energy and q are those of the database.
