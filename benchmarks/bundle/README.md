# Exchange of plasma bundles

Results and their discussion: [docs/plasma-bundle.md](../../docs/plasma-bundle.md#verification).

| File | Content |
|---|---|
| `exchange.py` | the import and export of `milca_bundle` against imas-python 2.3.1 (LGPL-3.0), OMAS 0.95.2 (MIT) and public files of CHEASE and JETTO, 1 minute |

The files come from the repository of [TORAX](https://github.com/google-deepmind/torax) (Apache-2.0) at the commit in the script: the ITER hybrid scenario of Citrin et al. 2010 by CHEASE,
and STEP SPP-001 by JETTO (OpenSTEP, CC BY 4.0).

```sh
python3 -m venv env && env/bin/pip install imas-python==2.3.1 omas==0.95.2 netCDF4
env/bin/python -I exchange.py ../../build work
```
