# Engineering of the device

Results and their discussion: [docs/magnets.md](../../docs/magnets.md), [docs/coil-stress.md](../../docs/coil-stress.md),
[docs/power-plant.md](../../docs/power-plant.md), [docs/shield.md](../../docs/shield.md).

| File | Content |
|---|---|
| `magnets.py` | `device_engineering` against the functions of [PROCESS](https://github.com/ukaea/PROCESS) and against published values, 6 min |
| `magnets.csv` | its result |
| `structure.py` | forces, energies and stresses against the stress solver of PROCESS and published values, 10 s |
| `structure.csv` | its result |
| `plant.py` | power, pulse, volumes and cost against two runs of PROCESS, [cfspopcon](https://github.com/cfs-energy/cfspopcon) (MIT, 9.0.2) and published designs, 5 s |
| `plant.csv` | its result |
| `shield.py` | cylinders, torus and first flights with [OpenMC](https://openmc.org) 0.16.0 (MIT), 45 min per pair of blanket and shield on 64 cores |
| `shield.csv`, `shield_first.csv`, `shield_torus.csv` | its results, per neutron at the wall: tritons, heat in MeV with its statistical error |
| `shield_fit.py` | writes `src/engineering/shield_table.f90` from them |
| `neutrons.py` | `&neutrons` against the torus, PROCESS and published designs |
| `neutrons.csv` | its result |

PROCESS (MIT) is version 3.4.3 and later, commit 9536f7ae69312a578a9f348b19c0ac8d0b276a21. The coils of W7-X are
`src/vmecpp/cpp/vmecpp_large_cpp_tests/test_data/coils.w7x` of [VMEC++](https://github.com/proximafusion/vmecpp) (MIT), commit 8ae32bc4387a9af5cfac22de05d5ca175847b127.

| Source | SHA-256 |
|---|---|
| Landreman et al., arXiv:2310.12087 | cabe925e8713df5a0a39e3817d366e7b1beb64da35e23be9ae31c1a761e98a3e |
| Martovetsky et al., OSTI 1427600 | 434a533c34cd852a8acd7e15ff45cb4f0cc83ea4b9958f16f8ad7d396b0f1f3b |
| Senatore et al. 2016 | 7ad34fc68efe87d0199399e15cdd063a8089db12940f663559f045df28f84895 |
| Wanner 1999, info.fusion.ciemat.es | ed56cc901a8d7aafed6723996f4627577ac08da2cf0997c51d7f513a8bc0c439 |
| Rummel et al., pure.mpg.de item 2145960 | a98136e845ddbf1e320cd4731543eff7264a8d8be4f36a73f688e8b5e950f0cf |
| Evans and Bryant 2008 | a5fbf57bc2b3c16e971ecd4d2001a992f0186b5b84e292d1afbd5b8939a53f01 |
| Böhnlein et al., arXiv:2606.26536 | 16c74a3fbee94012b17f5e3e557b6fd4504d6171ce31b98d3e45d8cb22dc18ae |
| Tran et al., conferences.iaea.org | 573f153728221fc0bc87f5b41d52f2dab898bca87991c7668fff79bec33f3931 |
| Gribov et al., pub.iaea.org | 0cb06a5a5cfa02d5386eb765d4ef1c0387f7f73bafbb6f8829183b4adb527f57 |
| ITER Plant Description Document 2.1, fusion.qst.go.jp | ec2ca2a23b12dce22c13811b5209740316cffd2d3ce5136d805fc62429f504e1 |

```sh
git clone https://github.com/ukaea/PROCESS && python3 -m venv venv && venv/bin/pip install ./PROCESS
venv/bin/python magnets.py ../../build/device_engineering coils.w7x > magnets.csv
venv/bin/python structure.py ../../build/device_engineering coils.w7x > structure.csv
# The two input files are in PROCESS/tests/regression/input_files
venv/bin/process -i large_tokamak_nof.IN.DAT && venv/bin/process -i helias_5b.IN.DAT
python3 -m venv cfs && cfs/bin/pip install cfspopcon==9.0.2 'xarray<2025.7'
cfs/bin/python plant.py ../../build/device_engineering large_tokamak_nof.MFILE.DAT helias_5b.MFILE.DAT > plant.csv
PYTHONPATH=PROCESS venv/bin/python neutrons.py ../../build/device_engineering shield_torus.csv > neutrons.csv
# OpenMC from conda-forge, cross sections from https://github.com/openmc-data-storage/FENDL-3.1d
python shield.py cross_sections.xml lead_lithium-steel_water.csv lead_lithium steel_water 25000 20
python shield.py cross_sections.xml shield_torus.csv torus 20000 20
python shield.py cross_sections.xml first-ceramic.csv first ceramic 4000 10
venv/bin/python shield_fit.py shield.csv shield_first.csv > ../../src/engineering/shield_table.f90
```
