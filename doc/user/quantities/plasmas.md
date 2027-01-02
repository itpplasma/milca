---
title: Usual ranges of small, starting and large plasmas
---

<!-- Written by plasma_tables from knowledge/, do not edit. -->

A chain takes the range of its kind of plasma for a quantity without input and warns outside of it, `plasma = 'small'` in the group `case`. The default is `large`.

| Kind | Plasmas |
|---|---|
| small | density below about \(10^{19}\) m\(^{-3}\) or heating below 0.5 MW |
| startup | from breakdown to the first closed flux surfaces |
| large | present large devices and planned reactors |

## Ranges

Outer limits of the values below, for the large plasmas [the usual ranges](core.md). No entry: fewer than two devices, a chain needs an input.

| Quantity | Unit | small tokamak | small stellarator | startup tokamak | large tokamak | large stellarator |
|---|---|---|---|---|---|---|
| major radius | m | \(0.4\) to \(0.92\) | \(0.72\) to \(1.5\) | \(0.4\) to \(3\) | \(0.7\) to \(9\) | \(1.2\) to \(22\) |
| minor radius | m | \(0.085\) to \(0.15\) | \(0.11\) to \(0.22\) | \(0.085\) to \(0.9\) | \(0.2\) to \(3\) | \(0.1\) to \(2.1\) |
| plasma volume | m^3 | - | - | - | \(1\) to \(2500\) | \(1\) to \(2000\) |
| magnetic field on axis | T | \(0.35\) to \(0.5\) | \(0.0438\) to \(1.2\) | \(0.5\) to \(2.7\) | \(0.5\) to \(12\) | \(0.5\) to \(9\) |
| plasma current | MA | \(4.00\cdot10^{-3}\) to \(0.025\) | - | \(1.05\cdot10^{-3}\) to \(0.14\) | \(0.1\) to \(20\) | \(0\) to \(0.15\) |
| rotational transform over 2 pi | 1 | - | - | - | \(0.1\) to \(1\) | \(0.3\) to \(1.6\) |
| electron density | m^-3 | \(2.00\cdot10^{18}\) to \(3.00\cdot10^{19}\) | \(1.00\cdot10^{17}\) to \(1.00\cdot10^{20}\) | \(1.00\cdot10^{17}\) to \(1.20\cdot10^{18}\) | \(1.00\cdot10^{19}\) to \(5.00\cdot10^{20}\) | \(1.00\cdot10^{19}\) to \(1.20\cdot10^{21}\) |
| electron temperature | keV | \(0.08\) to \(0.15\) | \(2.00\cdot10^{-3}\) to \(1.5\) | \(1.00\cdot10^{-3}\) to \(0.42\) | \(0.5\) to \(30\) | \(0.5\) to \(20\) |
| ion temperature | keV | - | - | - | \(0.5\) to \(40\) | \(0.5\) to \(20\) |
| stored energy | MJ | - | - | - | \(0.01\) to \(1500\) | \(0.01\) to \(1000\) |
| volume average of the plasma beta | 1 | - | - | - | \(5.00\cdot10^{-3}\) to \(0.4\) | \(5.00\cdot10^{-3}\) to \(0.051\) |
| power that heats the plasma | MW | - | \(5.00\cdot10^{-4}\) to \(0.6\) | \(8.00\cdot10^{-3}\) to \(0.2\) | \(0.5\) to \(500\) | \(0.5\) to \(600\) |
| fusion power | MW | - | - | - | \(0\) to \(3000\) | \(0\) to \(3000\) |
| energy confinement time | s | - | - | - | \(0.01\) to \(5\) | \(0.01\) to \(3\) |

## Published values

| Kind | Device | Values | Source | Read | Remark |
|---|---|---|---|---|---|
| small | HSX | \(R = 1.2\) m, \(a = 0.126\) m, \(V = 0.381\) m^3, \(B = 0.5\) to \(1\) T, \(n = 4.00\cdot10^{18}\) m^-3, \(T_e = 1\) to \(1.5\) keV, \(T_i = 0.05\) keV, \(P = 0.018\) MW, \(W = 1.10\cdot10^{-5}\) to \(6.00\cdot10^{-5}\) MJ, \(\tau_E = 2.00\cdot10^{-3}\) to \(6.00\cdot10^{-3}\) s, \(I_p = 4.50\cdot10^{-4}\) to \(5.00\cdot10^{-4}\) MA | [Geiger 2026](https://doi.org/10.1088/1361-6587/aec325) | F | absorbed power, line average of the density, temperatures on the axis, current without drive |
| small | WEGA | \(R = 0.72\) m, \(a = 0.11\) m, \(n = 1.00\cdot10^{17}\) to \(1.00\cdot10^{18}\) m^-3, \(T_e = 5.00\cdot10^{-3}\) to \(0.015\) keV, \(P = 6.00\cdot10^{-3}\) to \(0.026\) MW | [Otte 2008](https://doi.org/10.1063/1.2909160) | F | 2.45 GHz, launched power |
| small | WEGA | \(B = 0.055\) to \(0.5\) T, \(n = 1.00\cdot10^{18}\) to \(1.40\cdot10^{19}\) m^-3, \(P = 0.01\) to \(0.026\) MW | [Laqua 2009](https://doi.org/10.1063/1.3273787) | F | Bernstein waves at 2.45 and 28 GHz, launched power |
| small | CNT | \(a = 0.13\) m, \(B = 0.0438\) to \(0.0875\) T, \(T_e = 2.00\cdot10^{-3}\) to \(7.00\cdot10^{-3}\) keV, \(P = 5.00\cdot10^{-4}\) to \(8.00\cdot10^{-3}\) MW | [Hammond 2018](https://doi.org/10.1088/1361-6587/aa9a7c) | F | launched power, argon |
| small | TJ-II | \(R = 1.5\) m, \(a = 0.22\) m, \(B = 0.95\) T, \(n = 5.00\cdot10^{18}\) to \(8.00\cdot10^{18}\) m^-3, \(P = 0.4\) to \(0.6\) MW | [Hidalgo 2022](https://doi.org/10.1088/1741-4326/ac2ca1) | F | installed power of the electron cyclotron waves, at the highest density with beams in addition |
| small | Heliotron J | \(R = 1.2\) m, \(a = 0.15\) m, \(B = 1.2\) T, \(n = 1.00\cdot10^{18}\) to \(1.00\cdot10^{20}\) m^-3, \(P = 0.15\) to \(0.4\) MW | [Ohshima 2022](https://doi.org/10.1038/s41598-022-18239-z) | F | waves 250 kW and beams 150 kW |
| small | Heliotron J | \(T_e = 0.5\) to \(1\) keV, \(P = 0.1\) to \(0.3\) MW | [Varela 2023](https://doi.org/10.48550/arXiv.2304.08773) | F | rise of the temperature with the power of the waves |
| small | GOLEM | \(R = 0.4\) m, \(a = 0.085\) m, \(B = 0.5\) T, \(I_p = 6.00\cdot10^{-3}\) to \(8.00\cdot10^{-3}\) MA, \(n = 2.00\cdot10^{18}\) to \(3.00\cdot10^{19}\) m^-3, \(T_e = 0.08\) to \(0.1\) keV | [Siusko 2021](https://doi.org/10.15407/ujpe66.3.231) | F | upper limits of field, current and temperature, one discharge |
| small | ISTTOK | \(R = 0.46\) m, \(a = 0.085\) m, \(B = 0.5\) T, \(I_p = 4.00\cdot10^{-3}\) to \(6.00\cdot10^{-3}\) MA, \(n = 6.50\cdot10^{18}\) m^-3, \(T_e = 0.1\) to \(0.15\) keV | [Gonçalves 2018](https://doi.org/10.48550/arXiv.1804.07123) | F |  |
| small | ISTTOK | \(I_p = 7.00\cdot10^{-3}\) MA, \(n = 5.00\cdot10^{18}\) m^-3, \(T_e = 0.12\) keV | [Madeira 2024](https://doi.org/10.48550/arXiv.2403.00901) | F |  |
| small | HBT-EP | \(R = 0.92\) m, \(a = 0.15\) m, \(B = 0.35\) T, \(I_p = 0.025\) MA, \(n = 1.00\cdot10^{19}\) m^-3, \(T_e = 0.1\) keV | [Ivers 1996](https://doi.org/10.1063/1.871988) | F | upper limit of the current |
| startup | MAST | \(n = 3.00\cdot10^{17}\) to \(1.20\cdot10^{18}\) m^-3, \(T_e = 0.06\) to \(0.42\) keV, \(P = 0.04\) to \(0.1\) MW, \(I_p = 0.054\) to \(0.073\) MA | [Shevchenko 2015](https://doi.org/10.1051/epjconf/20158702007) | F | Bernstein waves without transformer, launched power |
| startup | EXL-50 | \(R = 0.44\) to \(0.59\) m, \(a = 0.26\) to \(0.41\) m, \(n = 2.60\cdot10^{17}\) to \(8.00\cdot10^{17}\) m^-3, \(P = 0.02\) to \(0.115\) MW, \(I_p = 0.04\) to \(0.14\) MA | [Shi 2022](https://doi.org/10.1088/1741-4326/ac71b6) | F | three discharges, power of the source, line average of the density |
| startup | CDX-U, LATE and QUEST | \(P = 8.00\cdot10^{-3}\) to \(0.2\) MW, \(I_p = 1.05\cdot10^{-3}\) to \(0.09\) MA | [Shi 2022](https://doi.org/10.1088/1741-4326/ac71b6) | F | quoted there from other publications |
| startup | JET | \(R = 3\) m, \(a = 0.5\) to \(0.9\) m, \(B = 2.3\) to \(2.7\) T, \(T_e = 1.00\cdot10^{-3}\) to \(5.00\cdot10^{-3}\) keV | [Kim 2013](https://doi.org/10.1088/0029-5515/53/8/083024) | F | input of a calculation, temperature before burn-through |
| startup | GOLEM | \(R = 0.4\) m, \(a = 0.085\) m, \(B = 0.5\) T, \(n = 1.00\cdot10^{17}\) to \(1.00\cdot10^{18}\) m^-3 | [Siusko 2021](https://doi.org/10.15407/ujpe66.3.231) | F | breakdown, upper limit of the field |
| large | W7-X | \(R = 5.5\) m, \(a = 0.5\) m, \(V = 30\) m^3, \(B = 2.5\) T, \(P = 0.6\) to \(4.3\) MW, \(T_e = 1\) to \(10\) keV, \(T_i = 1\) to \(2\) keV, \(W = 0.06\) to \(0.4\) MJ, \(\tau_E = 0.1\) to \(0.15\) s | [Klinger 2016](https://doi.org/10.1088/0741-3335/59/1/014018) | F | first campaign |
| large | LHD | \(n = 1.60\cdot10^{19}\) to \(1.20\cdot10^{21}\) m^-3, \(T_i = 5.6\) keV, \(\beta = 0.05\) to \(0.051\) | [Yamada 2010](https://www.jspf.or.jp/JPFRS/PDF/Vol9/jpfrs2010_09-001.pdf) | F | records of different discharges, central density |
| large | LHD | \(R = 3.9\) m, \(a = 0.6\) m, \(V = 30\) m^3, \(P = 7\) MW, \(T_e = 2.2\) keV, \(W = 0.88\) MJ | [Medina-Roque 2025](https://doi.org/10.48550/arXiv.2506.21141) | F |  |
| large | HELIAS 5-B | \(R = 22\) m, \(a = 1.8\) m, \(V = 1410\) m^3, \(B = 5.5\) T, \(\iota = 0.9\), \(n = 1.91\cdot10^{20}\) m^-3, \(T_e = 7.45\) keV, \(\beta = 0.0436\), \(P_{fus} = 2850\) MW | [Muldrew 2021](https://doi.org/10.1016/j.fusengdes.2021.112708) | F | design, volume averages |
| large | HSR4/18 and HSR5/22 | \(R = 18\) to \(22\) m, \(a = 1.8\) to \(2.1\) m, \(V = 1407\) to \(1421\) m^3, \(B = 5\) T, \(\iota = 0.83\) to \(1\), \(P_{fus} = 3000\) MW | [Beidler 2001](https://doi.org/10.1088/0029-5515/41/12/303) | F | design, read in the paper of the same name of the IAEA conference |
