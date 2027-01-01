# Fusion cross sections against measurements and a newer evaluation

Result: [docs/nuclear-reactions.md](../../docs/nuclear-reactions.md#accuracy-of-the-reactivities).

```sh
ninja -C BUILD test_fusion_rates
BUILD/test_fusion_rates .      # all tables of the result
```

| File | Content |
|---|---|
| `measured.csv` | 512 measured S factors, 389 of them above the limit of screening, with statistical error, error of the scale and of the energy scale of each experiment |
| `rates.csv` | reactivities of the newer evaluation, median and 68 % factor |

| Values | Source |
|---|---|
| D-T, all | tables of de Souza et al., Phys. Rev. C 99, 014619 (2019), arXiv:1901.04857 |
| D-He3, all | tables of de Souza et al., Astrophys. J. 872, 75 (2019), arXiv:1809.06966 |
| D-D reactivities | Gómez Iñesta et al., Astrophys. J. 849, 134 (2017), arXiv:1710.01647, to 2 GK |
| D-D of Leonard 2006, Greife 1995 | tables of Coc et al., Phys. Rev. D 92, 123526 (2015), arXiv:1511.03843 |
| D-D of Brown 1990, Krauss 1987 | EXFOR C0109, A0409, IAEA, CC BY 4.0, `IAEA-NDS/exfor_master` 7a5813c2773b2716c3955ebb764595a3246f2a12 |

- Reactivities in cm³ mol⁻¹ s⁻¹ over GK are divided by the Avogadro constant and given over $kT$.
- Brown 1987 measured relative cross sections and scaled them to Jarmie 1984. It has the same error of the scale and does not enter the mean.
- Krauss 1987 gives less than 1 % statistical error for points without one. They have 1 % here.
- The energy scale of Kobzev 1966 is uncertain by 2 % as stated. For Zhichang 1977 the stated widths of 3 to 5 keV count as 2 %, which is our choice.
