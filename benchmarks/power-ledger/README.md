# 0-D power balance against cfspopcon

Results: [docs/power-ledger.md](../../docs/power-ledger.md#against-cfspopcon).

```sh
ninja -C BUILD operating_map
BUILD/operating_map iter-flat.nml ../../knowledge > WORK/ledger.txt                # 1 s
python3 -m venv WORK/venv && WORK/venv/bin/pip install cfspopcon==9.0.2 xarray==2026.4.0
WORK/venv/bin/python cfspopcon_point.py WORK/ledger.txt                            # 5 s
```

[cfspopcon](https://github.com/cfs-energy/cfspopcon) 9.0.2, commit `344a6cc9cc5d0813667e7fa45070f79f618983a6`, MIT licence, runs from its package outside of this repository.
The lock file of that version has xarray 2026.4.0. The newest xarray stops with an error in `apply_ufunc`.
