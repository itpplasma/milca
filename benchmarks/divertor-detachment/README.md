# Divertor detachment

Results and their discussion: [docs/divertor-detachment.md](../../docs/divertor-detachment.md).
The scripts run `build/divertor_detachment`, or the program in `DIVERTOR_DETACHMENT`.

| File | Content |
|---|---|
| `compare_extended_lengyel.py` | 66 states against `extended-lengyel`, three species |
| `compare_measurements.py` | ASDEX Upgrade, JET and W7-X, needs only Python |
| `henderson_2021_figure8.csv` | 23 measured concentrations, written by `extract_figure8.py` |
| `henderson_2021_figure9.json`, `.csv`, `_provenance.json` | target temperature against concentration, by [figure_data](../../tools/figure_data/README.md) |
| `fetch.sh` | downloads the paper (CC BY-NC-ND 4.0), SHA-256 90368942ad46442c43ab817577c47635ab545c36038ed2bab1d0924496c38753 |

```sh
uv venv --python 3.12 /tmp/lengyel && . /tmp/lengyel/bin/activate
uv pip install "extended-lengyel @ git+https://github.com/cfs-energy/extended-lengyel@86af1257008f05cc0354f4ebfb5f572073d7a64f" xarray==2026.9.0 pdfplumber
python compare_extended_lengyel.py
sh fetch.sh /tmp/henderson.pdf
python extract_figure8.py /tmp/henderson.pdf > henderson_2021_figure8.csv
python compare_measurements.py
```
