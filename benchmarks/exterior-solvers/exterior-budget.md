Smallest e = max |B_t| / B_ref within each wall-time budget. In brackets: 1-norm condition estimate (Nyström: 1/2 - D, point sources: R factor of the collocation matrix), peak resident memory, and off = e_h at h = 0.05 a / 0.25 a.

| surface | set | method | <= 0.1 s | <= 1 s | <= 10 s | <= 100 s |
|---|---|---|---|---|---|---|
| ell | loops-far | point sources (MILCA) | 5.4e-02 (cond 5e+04, 19 MB, off 2.5e-02/1.0e-03) | 2.6e-03 (cond 8e+06, 163 MB, off 6.5e-04/3.3e-06) | 7.5e-05 (cond 4e+18, 722 MB, off 6.4e-05/2.9e-05) | 6.7e-07 (cond 5e+14, 2709 MB, off 1.8e-08/6.7e-12) |
| ell | loops-far | Nyström (MILCA/FortFEM) | 1.7e-02 (cond 5e+00, 122 MB) | 3.7e-03 (cond 5e+00, 372 MB) | 1.9e-05 (cond 5e+00, 4120 MB) | 2.5e-06 (cond 5e+00, 9535 MB) |
| ell | loops-far | BIEST | 2.2e-03 (123 MB, off 2.6e-04/4.6e-06) | 1.3e-05 (217 MB, off 1.1e-05/4.6e-06) | 1.0e-06 (1432 MB, off 1.0e-08/1.2e-12) | 1.0e-06 (1432 MB, off 1.0e-08/1.2e-12) |
| ell | loops-far | NESTOR (VMEC++) | 1.3e-02 (146 MB) | 1.8e-04 (1304 MB) | 1.1e-04 (5601 MB) | 1.1e-04 (12260 MB) |
| ell | loops-far | NESTOR + fade (VMEC++ branch) | 1.3e-02 (146 MB) | 1.8e-04 (1304 MB) | 1.1e-04 (5599 MB) | 1.1e-04 (12258 MB) |
| qa | loops-far | point sources (MILCA) | 2.9e-01 (cond 2e+03, 20 MB, off 1.4e-01/2.2e-02) | 2.3e-01 (cond 3e+05, 49 MB, off 1.3e-01/1.4e-02) | 7.3e-02 (cond 4e+06, 570 MB, off 2.1e-02/6.7e-04) | 2.1e-02 (cond 6e+09, 2708 MB, off 3.1e-03/7.2e-05) |
| qa | loops-far | Nyström (MILCA/FortFEM) | 1.2e-01 (cond 2e+01, 203 MB) | 5.3e-02 (cond 2e+01, 1139 MB) | 1.2e-02 (cond 2e+01, 3171 MB) | 2.6e-03 (cond 2e+01, 14751 MB) |
| qa | loops-far | BIEST | 1.2e-01 (219 MB, off 2.9e-02/1.3e-03) | 1.3e-02 (625 MB, off 2.2e-04/3.1e-06) | 1.5e-04 (3958 MB, off 1.5e-07/6.7e-08) | 1.5e-04 (3958 MB, off 1.5e-07/6.7e-08) |
| qa | loops-far | NESTOR (VMEC++) | 1.3e-01 (212 MB) | 8.3e-02 (1102 MB) | 2.5e-02 (4837 MB) | 7.5e-03 (21501 MB) |
| qa | loops-far | NESTOR + fade (VMEC++ branch) | 1.3e-01 (212 MB) | 8.3e-02 (1102 MB) | 2.5e-02 (4837 MB) | 4.5e-03 (21501 MB) |
| hsx | loops-far | point sources (MILCA) | 3.5e-01 (cond 2e+02, 21 MB, off 6.8e-02/1.5e-02) | 1.1e-01 (cond 3e+03, 95 MB, off 2.0e-02/1.4e-03) | 1.2e-02 (cond 9e+05, 713 MB, off 2.3e-03/9.6e-05) | 9.2e-03 (cond 2e+07, 2708 MB, off 1.8e-03/3.3e-05) |
| hsx | loops-far | Nyström (MILCA/FortFEM) | 1.1e-01 (cond 1e+01, 180 MB) | 2.2e-02 (cond 1e+01, 841 MB) | 4.7e-03 (cond 1e+01, 2325 MB) | 4.0e-05 (cond 1e+01, 31726 MB) |
| hsx | loops-far | BIEST | 9.8e-02 (250 MB, off 1.9e-02/8.2e-04) | 3.0e-03 (473 MB, off 3.6e-04/4.7e-06) | 5.9e-05 (1162 MB, off 1.4e-05/4.7e-06) | 5.0e-06 (8277 MB, off 1.1e-07/4.7e-12) |
| hsx | loops-far | NESTOR (VMEC++) | 2.9e-01 (94 MB) | 6.2e-02 (1103 MB) | 1.4e-02 (3511 MB) | 6.2e-03 (8473 MB) |
| hsx | loops-far | NESTOR + fade (VMEC++ branch) | 1.0e-01 (211 MB) | 3.1e-02 (973 MB) | 1.3e-02 (4836 MB) | 7.4e-03 (8473 MB) |
| ell | loops-near | point sources (MILCA) | 3.7e-01 (cond 5e+04, 19 MB, off 6.2e-02/2.4e-03) | 1.0e-01 (cond 8e+06, 163 MB, off 7.0e-03/3.3e-05) | 2.7e-02 (cond 2e+10, 723 MB, off 7.1e-04/5.9e-07) | 1.1e-02 (cond 3e+11, 1239 MB, off 7.3e-05/1.7e-07) |
| ell | loops-near | Nyström (MILCA/FortFEM) | 2.2e-01 (cond 5e+00, 99 MB) | 7.5e-02 (cond 5e+00, 1273 MB) | 9.4e-03 (cond 5e+00, 3694 MB) | 9.4e-03 (cond 5e+00, 3694 MB) |
| ell | loops-near | BIEST | 2.1e-01 (270 MB, off 5.4e-03/1.7e-03) | 1.5e-02 (464 MB, off 2.4e-05/7.3e-06) | 1.5e-02 (1095 MB, off 1.5e-05/5.3e-06) | 1.5e-02 (1095 MB, off 1.5e-05/5.3e-06) |
| ell | loops-near | NESTOR (VMEC++) | 1.9e-01 (146 MB) | 1.2e-01 (1317 MB) | 7.3e-02 (5613 MB) | 7.1e-02 (12259 MB) |
| ell | loops-near | NESTOR + fade (VMEC++ branch) | 1.9e-01 (146 MB) | 1.2e-01 (1305 MB) | 7.3e-02 (5599 MB) | 7.1e-02 (12258 MB) |
| qa | loops-near | point sources (MILCA) | 3.0e-01 (cond 2e+02, 10 MB, off 5.3e-02/1.6e-02) | 2.1e-01 (cond 8e+03, 97 MB, off 5.4e-02/5.3e-03) | 1.9e-01 (cond 1e+04, 205 MB, off 5.8e-02/5.4e-03) | 1.9e-01 (cond 1e+04, 205 MB, off 5.8e-02/5.4e-03) |
| qa | loops-near | Nyström (MILCA/FortFEM) | 4.4e-01 (cond 2e+01, 204 MB) | 4.0e-01 (cond 2e+01, 1139 MB) | 2.3e-01 (cond 2e+01, 2801 MB) | 1.1e-01 (cond 2e+01, 14751 MB) |
| qa | loops-near | BIEST | 2.9e-01 (72 MB, off 1.1e-01/3.2e-02) | 2.4e-01 (719 MB, off 4.5e-03/2.2e-04) | 2.6e-02 (2299 MB, off 1.3e-04/4.9e-06) | 2.6e-02 (4812 MB, off 1.3e-04/3.9e-06) |
| qa | loops-near | NESTOR (VMEC++) | 3.8e-01 (150 MB) | 3.8e-01 (975 MB) | 3.0e-01 (4837 MB) | 1.8e-01 (14253 MB) |
| qa | loops-near | NESTOR + fade (VMEC++ branch) | 2.9e-01 (65 MB) | 2.9e-01 (65 MB) | 2.9e-01 (65 MB) | 1.8e-01 (14239 MB) |
| hsx | loops-near | point sources (MILCA) | 3.3e-01 (cond 2e+03, 20 MB, off 8.1e-02/1.4e-02) | 1.6e-01 (cond 2e+04, 95 MB, off 3.4e-02/5.4e-03) | 8.6e-02 (cond 3e+07, 714 MB, off 1.8e-02/1.9e-04) | 8.6e-02 (cond 3e+07, 714 MB, off 1.8e-02/1.9e-04) |
| hsx | loops-near | Nyström (MILCA/FortFEM) | 3.7e-01 (cond 1e+01, 170 MB) | 3.2e-01 (cond 1e+01, 840 MB) | 2.0e-01 (cond 1e+01, 2325 MB) | 4.8e-02 (cond 1e+01, 31725 MB) |
| hsx | loops-near | BIEST | 4.3e-01 (163 MB, off 1.0e-01/3.3e-02) | 1.9e-01 (811 MB, off 9.6e-03/1.4e-03) | 4.1e-02 (1795 MB, off 1.0e-03/1.2e-05) | 4.1e-02 (4922 MB, off 1.0e-03/1.1e-05) |
| hsx | loops-near | NESTOR (VMEC++) | 3.9e-01 (164 MB) | 3.1e-01 (1103 MB) | 1.8e-01 (3467 MB) | 1.2e-01 (21500 MB) |
| hsx | loops-near | NESTOR + fade (VMEC++ branch) | 3.6e-01 (212 MB) | 3.1e-01 (1103 MB) | 1.8e-01 (3467 MB) | 1.2e-01 (21500 MB) |
| ell | helix | point sources (MILCA) | 5.5e-07 (cond 2e+08, 22 MB, off 1.5e-07/4.1e-09) | 4.1e-11 (cond 2e+14, 97 MB, off 7.3e-12/2.7e-13) | 1.6e-14 (cond 3e+18, 720 MB, off 1.2e-13/1.7e-14) | 1.6e-14 (cond 2e+18, 2712 MB, off 1.2e-13/1.7e-14) |
| ell | helix | Nyström (MILCA/FortFEM) | 3.1e-05 (cond 5e+00, 115 MB) | 8.7e-07 (cond 5e+00, 1309 MB) | 4.0e-08 (cond 5e+00, 4118 MB) | 3.2e-08 (cond 5e+00, 9535 MB) |
| ell | helix | BIEST | 1.4e-06 (271 MB, off 2.8e-07/5.4e-10) | 2.8e-12 (1114 MB, off 3.9e-13/2.0e-13) | 2.6e-12 (1383 MB, off 3.4e-13/1.7e-13) | 2.6e-12 (1383 MB, off 3.4e-13/1.7e-13) |
| ell | helix | NESTOR (VMEC++) | 1.4e-05 (269 MB) | 5.5e-07 (1284 MB) | 1.8e-07 (3714 MB) | 3.6e-08 (12259 MB) |
| ell | helix | NESTOR + fade (VMEC++ branch) | 1.4e-05 (271 MB) | 5.5e-07 (1284 MB) | 1.8e-07 (3724 MB) | 3.6e-08 (12260 MB) |
| qa | helix | point sources (MILCA) | 8.3e-02 (cond 2e+04, 23 MB, off 3.8e-02/8.4e-03) | 7.6e-02 (cond 5e+04, 49 MB, off 2.8e-02/6.5e-03) | 1.1e-02 (cond 3e+08, 571 MB, off 2.6e-03/6.7e-04) | 3.7e-03 (cond 2e+12, 2712 MB, off 3.2e-04/6.6e-05) |
| qa | helix | Nyström (MILCA/FortFEM) | 1.9e-01 (cond 2e+01, 203 MB) | 8.0e-02 (cond 2e+01, 984 MB) | 3.2e-02 (cond 2e+01, 2897 MB) | 4.7e-03 (cond 2e+01, 14751 MB) |
| qa | helix | BIEST | 3.5e-01 (130 MB, off 2.2e-01/6.0e-02) | 3.1e-02 (597 MB, off 1.2e-02/5.9e-04) | 4.8e-04 (2177 MB, off 9.3e-05/5.2e-05) | 4.8e-04 (2177 MB, off 9.3e-05/5.2e-05) |
| qa | helix | NESTOR (VMEC++) | 1.5e-01 (196 MB) | 5.9e-02 (1609 MB) | 3.6e-02 (4851 MB) | 1.3e-02 (14240 MB) |
| qa | helix | NESTOR + fade (VMEC++ branch) | 1.5e-01 (195 MB) | 5.9e-02 (1608 MB) | 3.6e-02 (2215 MB) | 8.9e-03 (21500 MB) |
| hsx | helix | point sources (MILCA) | 1.0e-01 (cond 2e+04, 23 MB, off 3.1e-02/1.0e-03) | 2.6e-02 (cond 9e+08, 99 MB, off 3.0e-03/8.7e-05) | 9.4e-04 (cond 9e+11, 338 MB, off 3.0e-04/3.5e-06) | 4.8e-04 (cond 4e+12, 2708 MB, off 5.1e-06/1.5e-08) |
| hsx | helix | Nyström (MILCA/FortFEM) | 2.6e-01 (cond 1e+01, 150 MB) | 2.0e-01 (cond 1e+01, 841 MB) | 1.2e-01 (cond 1e+01, 2324 MB) | 9.0e-03 (cond 1e+01, 31726 MB) |
| hsx | helix | BIEST | 2.7e-01 (215 MB, off 1.6e-01/2.0e-02) | 3.6e-02 (526 MB, off 5.3e-03/1.9e-05) | 5.4e-03 (2016 MB, off 2.9e-04/1.5e-07) | 8.0e-04 (1329 MB, off 1.7e-05/5.6e-06) |
| hsx | helix | NESTOR (VMEC++) | 2.4e-01 (196 MB) | 1.4e-01 (1610 MB) | 1.0e-01 (4837 MB) | 5.9e-02 (14240 MB) |
| hsx | helix | NESTOR + fade (VMEC++ branch) | 1.7e-01 (126 MB) | 1.4e-01 (1284 MB) | 1.0e-01 (2216 MB) | 6.0e-02 (14240 MB) |
