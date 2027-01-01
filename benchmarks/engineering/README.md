# Engineering of the device

Results and their discussion: [docs/magnets.md](../../docs/magnets.md), [docs/coil-stress.md](../../docs/coil-stress.md).

| File | Content |
|---|---|
| `magnets.py` | `device_engineering` against the functions of [PROCESS](https://github.com/ukaea/PROCESS) and against published values, 6 min |
| `magnets.csv` | its result |
| `structure.py` | forces, energies and stresses against the stress solver of PROCESS and published values, 10 s |
| `structure.csv` | its result |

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
| ITER Plant Description Document 2.1, fusion.qst.go.jp | ec2ca2a23b12dce22c13811b5209740316cffd2d3ce5136d805fc62429f504e1 |

```sh
git clone https://github.com/ukaea/PROCESS && python3 -m venv venv && venv/bin/pip install ./PROCESS
venv/bin/python magnets.py ../../build/device_engineering coils.w7x > magnets.csv
venv/bin/python structure.py ../../build/device_engineering coils.w7x > structure.csv
```
