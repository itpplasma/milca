# Vertical instability

Results and their discussion: [docs/vertical-stability.md](../../docs/vertical-stability.md).

| File | Content |
|---|---|
| `tcv.csv` | measured growth rates of 19 discharges in TCV, read from figure 5 of the report below |
| `tcv_specs.py` | specifications for [tools/figure_data](../../tools/figure_data/README.md), which gave these values |
| `tcv_compare.py` | `vertical_stability` against `tcv.csv`, 1 minute. Further arguments change inputs, for example `internal_inductance=0.8` |
| `freegsnke_compare.py` | forces, margin and growth rate against [FreeGSNKE](https://github.com/FusionComputingLab/freegsnke) 4.0.0 (LGPL-3.0), 1 minute |

| Source | Download | SHA-256 |
|---|---|---|
| Hofmann et al., LRP 562/96 (1996) | osti.gov/servlets/purl/455136 | 1ee8fa011f872c38ebd8a689a89b256a6bc2f673bd3a64829235cd32036d8812 |

```sh
curl -Lo /tmp/tcv.pdf https://www.osti.gov/servlets/purl/455136
python tcv_specs.py /tmp/tcv.pdf /tmp/tcv
cd ../../tools && python -m figure_data digitize /tmp/tcv/elongation.json -o /tmp/tcv/elongation && cd -
python tcv_compare.py ../../build/vertical_stability /tmp/vertical
uv run --no-project --python 3.12 --with freegsnke==4.0.0 freegsnke_compare.py \
    ../../build/vertical_stability /tmp/freegsnke
```
