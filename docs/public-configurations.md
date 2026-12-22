# Public equilibria and coil sets

`benchmarks/configurations/fetch.py` downloads the files below into
`benchmarks/configurations/data/` (or `$MILCA_CONFIGURATIONS`) and checks each
against the size and checksum in `manifest.json`. The data directory is
ignored by git. The files keep their upstream licences and are not
redistributed with MILCA.

```sh
benchmarks/configurations/fetch.py --list          # cases, sizes, licences
benchmarks/configurations/fetch.py hsx w7x         # named cases
benchmarks/configurations/fetch.py                 # everything below 1 GB
```

## Configurations

A free-boundary run needs the boundary (or a start) together with coils or an
`mgrid`. "Case" is the argument of `fetch.py`.

| Configuration | Boundary or equilibrium | Coils or vacuum field | Case |
|---|---|---|---|
| precise QA (nfp 2) | VMEC input [S], DESC equilibrium [D] | simsopt tutorial stage-two coils [S], DESC helical coils [D] | `precise-qa` |
| precise QH (nfp 4) | reactor-scale VMEC input [S], DESC equilibrium [D] | none | `precise-qh` |
| QH configurations of Wiedman et al. | boundaries | coils [Z3] | `qh-coils` |
| W7-X (nfp 5) | VMEC input [S], DESC equilibrium [D], vacuum free-boundary and fixed-boundary VMEC++ inputs [P] | MAKEGRID coils [P2], `mgrid` with 7 coil groups [V] | `w7x` |
| NCSX c09r00 (nfp 3) | VMEC input [S], free-boundary VMEC input [V], DESC equilibrium [D] | MAKEGRID coils [T], simsopt coils [S], `mgrid` low [S] and full [V] resolution | `ncsx` |
| HSX (nfp 4) | VMEC equilibrium [Z1], DESC equilibrium [D] | MAKEGRID coils `hsx.coils` [Z1, F] | `hsx` |
| CTH-like (nfp 5) | free-boundary VMEC input [V, P2] | MAKEGRID coils [P2], `mgrid` [V] | `cth-like` |
| DIII-D | free-boundary VMEC input [T] | `mgrid` of the E and F coils [T], RMP coils [F] | `diii-d` |
| LHD (nfp 10) | boundary [F] | helical and poloidal-field coils [F] | `lhd` |
| rotating ellipse | | coils [F] | `rotating-ellipse` |
| Solov'ev tokamak | free-boundary VMEC output [D] | `mgrid` [D] | `solovev` |
| STELLOPT coil test (nfp 4, R ≈ 12 m) | free-boundary VMEC input [T] | MAKEGRID coils [T] | `stellopt-coil-opt` |
| ITPA energetic-particle tokamak | VMEC input [A] | none | `itpa-tae` |
| STELLGAP test tokamak | booz_xform file and Alfvén continuum [A] | none | `ctok` |
| finite-beta QA of Knyazev et al. | booz_xform file [Z7], STELLGAP and AE3D results [A] | none | `knyazev-qa` |
| QUASR samples | surfaces and coils of three QUASR devices [S] | in the same files | `quasr` |
| QUASR database | QA and QH surfaces | coils of every device [Z6], 12.7 GB, fetched only by name | `quasr` |
| CSX | configurations | coils [Z4] | `csx` |
| Augmented-Lagrangian coil sets | boundaries | coils [Z2] | `auglag-coils` |
| Single-stage stellarators | configurations | coils [Z5] | `single-stage` |
| ATF, ESTELL, WISTELL-A, ARIES-CS, model heliotron (nfp 19) | DESC fixed-boundary equilibria [D] | none | `atf`, `estell`, `wistell-a`, `aries-cs`, `heliotron` |

The FOCUS coil sets are GPL-3.0 data: they are downloaded for use and not
redistributed. The `heliotron` case is the 19-period model heliotron of the
VMEC literature, not LHD.

The precise-QA tutorial coils come from the stage-two example
`examples/2_Intermediate/stage_two_optimization.py` of simsopt (4 coils per
half period, Fourier order 5). Their vacuum flux surface that encloses the
toroidal flux of the published boundary lies within 0.8 mm of that boundary
(field-line tracing, 2500 transits). This traced surface, not the published
boundary, is the free-boundary reference.

The HSX coil set closes flux surfaces up to a toroidal flux of about
0.040 Wb (field-line tracing with the coils fitted at Fourier order 40, all 48
coils at the file's current). The bundled VMEC equilibrium encloses 0.0495 Wb,
beyond the last closed surface of this coil field, so a free-boundary
benchmark prescribes a smaller flux. At 0.0249 Wb the vacuum iota is
1.042 on axis and 1.064 at the edge.

## Sources

| Key | Source | Version | Licence |
|---|---|---|---|
| S | simsopt, https://github.com/hiddenSymmetries/simsopt | 05258a65d5673ae66475fa7eef951bca0e6d123b | MIT |
| D | DESC, https://github.com/PlasmaControl/DESC | 7502abe5f90ab04e2555b687222ace6369b8a6cf | MIT |
| T | STELLOPT, https://github.com/PrincetonUniversity/STELLOPT | 7db5c70deacf8fd9a153f7266e062a898faa3f29 | MIT |
| F | FOCUS, https://github.com/PrincetonUniversity/FOCUS (Zhu et al., Nucl. Fusion 58, 016008 (2018)) | e4bb49b0632c650e326616912e274feb7781a60d | GPL-3.0 |
| P2 | VMEC++ test data, `src/vmecpp/cpp/vmecpp_large_cpp_tests/test_data/` | 61e74e1131ef92f8f55fb62a830ad20a1ef95672 | MIT |
| P | VMEC++, https://github.com/proximafusion/vmecpp | 61e74e11 | MIT |
| V | vmecpp-validation, https://github.com/proximafusion/vmecpp-validation | a6faac5e8ae233aafad813c15295815eaf581fb7 | MIT |
| A | ALFVEX, https://github.com/uwplasma/ALFVEX | cb7f1dabe7 | MIT |
| Z1 | Geiger et al., "The HSX stellarator: History, Design, Construction and Operation -- data and supporting codes" | doi:10.5281/zenodo.20834749 | CC-BY-4.0 |
| Z2 | Gil, Li, Stratton et al., "Coilsets and Scripts from Augmented Lagrangian Methods for Stellarator Coils" | doi:10.5281/zenodo.18497939 | CC-BY-4.0 |
| Z3 | Wiedman, Buller, Landreman et al., data for "Coil Optimization for Quasi-helically Symmetric Stellarator Configurations" | doi:10.5281/zenodo.10211349 | CC-BY-4.0 |
| Z4 | data for "Integrating Novel Stellarator Single-Stage Optimization Algorithms to Design the Columbia Stellarator Experiment" | doi:10.5281/zenodo.13864609 | CC-BY-4.0 |
| Z5 | "Data for: Single-shot Single-stage Stellarators" | doi:10.5281/zenodo.24418301 | CC-BY-4.0 |
| Z6 | Giuliani, "QUASR: the QUAsisymmetric Stellarator Repository" | doi:10.5281/zenodo.13717741 | MIT |
| Z7 | data for Knyazev et al., arXiv:2603.03118 | doi:10.5281/zenodo.21299908 | CC-BY-4.0 |
