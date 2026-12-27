# Heights of edge barriers

Results and their discussion: [docs/edge-barrier.md](../../docs/edge-barrier.md).

| File | Content |
|---|---|
| `cases.csv` | eight measured heights and the EPED prediction for ITER, input of `examples/edge-barrier/height.py` |
| `fetch.sh` | downloads the publications |

The values are printed in these publications, with half a unit of the last digit as reading error:

| Cases | Source | Place | SHA-256 |
|---|---|---|---|
| MAST, DIII-D | Knolker et al. 2021, doi:10.1088/1741-4326/abe804, accepted manuscript, OSTI 1779299 | Table 1 | f7194a4f77f30e72950fc004c12ee5374e1835a64f5f15950c4a658c3826f555 |
| C-Mod | Schneider et al. 2012, doi:10.1088/0741-3335/54/10/105009 | section 6, a typical discharge | eeafcc22de6d60ba5dd303f80fe913a8e18656433c460ad93783b4fcc5d79c76 |
| JET | Frassinetti et al. 2021, doi:10.1088/1741-4326/abb79e, CC BY | section 5.1.1, range of the 2.5 MA discharges, electron pressure doubled | a7763f9e8691434ba81649226db8ba045ad2251600fbab2b188e83350b2ad92e |
| ITER | Snyder et al. 2011, doi:10.1088/0029-5515/51/10/103016 | prediction 92 kPa at width 0.04 | |

Assumptions:

- MAST and DIII-D: the paper gives no minor radius. It follows from the printed poloidal beta of the barrier, its pressure and the
  current, and the program fits the major radius to the printed safety factor. Both sizes are then a check: 0.61 and 1.70 m for
  DIII-D discharge 122804, 0.53 and 0.83 m for MAST discharge 29795
- density from the pressure and electron temperature with equal ion temperature, 7e19 m^-3 for JET
- C-Mod: triangularity 0.4
- C-Mod and JET: normalised beta 1.8 and effective charge 2, the values of EPED for ITER

```sh
python ../../examples/edge-barrier/height.py cases cases.csv > runs.txt   # 72 scans, one per line, about an hour each on 12 cores
python ../../examples/edge-barrier/height.py band cases.csv *.log
```
