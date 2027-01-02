# Exchange of plasma bundles

Results and their discussion: [docs/plasma-bundle.md](../../docs/plasma-bundle.md#verification).

| File | Content |
|---|---|
| `exchange.py` | the import and export of `milca_bundle` against imas-python 2.3.1 (LGPL-3.0), OMAS 0.95.2 (MIT) and public files of CHEASE, JETTO and VMEC, 1 minute |
| `torax_results.py` | TORAX 2.0.0 (Apache-2.0) on the input of a run, as results for `milca_bundle compare`, 20 s |
| `contour_volume.py` | volume inside of a contour of \(\psi\) without the charts of either code |
| `jetto_results.py` | results of JETTO in an IMAS file in the same form |
| `several_ions.py` | the surfaces of a run with several kinds of ions in SFINCS, with its own Boozer transform of the equilibrium |

The files come from the repository of [TORAX](https://github.com/google-deepmind/torax) (Apache-2.0) at the commit in the script: the ITER hybrid scenario of Citrin et al. 2010 by CHEASE,
and STEP SPP-001 by JETTO (OpenSTEP, CC BY 4.0).

```sh
python3 -m venv env && env/bin/pip install imas-python==2.3.1 omas==0.95.2 netCDF4
env/bin/python -I exchange.py ../../build work

milca_bundle run ../../examples/bundle/tokamak example
milca_bundle import work/STEP_SPP_001_ECHD_ftop.nc step --cocos 11 && milca_bundle run step step-run
python3 -m venv torax && torax/bin/pip install torax==2.0.0 netCDF4
torax/bin/python -I torax_results.py example example-torax && milca_bundle compare example example-torax
torax/bin/python -I torax_results.py step-run step-torax && milca_bundle compare step-run step-torax
torax/bin/python -I jetto_results.py work/STEP_SPP_001_ECHD_ftop.nc step-run step-jetto && milca_bundle compare step-run step-jetto
python3 several_ions.py write step-run/neoclassical_1_80.nml step-run/sfincs 61 180 9   # then run sfincs there
python3 several_ions.py read step-run/sfincs
```
