# Alfvén continua, gap modes and fast-ion drive

MILCA against [ALFVEX](https://github.com/uwplasma/ALFVEX) (MIT, formerly FAX)
and [STELLGAP](https://github.com/ORNL-Fusion/Stellgap) (MIT) on the same
equilibria, and against published numbers of CAS3D. Equations and further
checks: [docs/alfven.md](../../docs/alfven.md).

## Cases

| Case | Equilibrium | Source of the input | Fetch case |
|---|---|---|---|
| `ctok.toml` | circular test tokamak of STELLGAP | Boozer file and STELLGAP result in ALFVEX (MIT) | `ctok` |
| `qa.toml` | precise QA stellarator, vacuum | VMEC input in simsopt (MIT) | `precise-qa` |
| `w7x.toml` | W7-X, average beta 4 % | VMEC input in VMEC++ (MIT) | `w7x` |
| `knyazev.toml` | finite-beta QA of Knyazev et al. (2026) | [doi:10.5281/zenodo.21299908](https://doi.org/10.5281/zenodo.21299908) (CC-BY-4.0, 1.1 GB) | `knyazev-qa` |
| `itpa_global.py`, `itpa_drive.py` | tokamak of Könies et al., Nucl. Fusion 58, 126027 (2018) | VMEC input in ALFVEX (MIT) | `itpa-tae` |

A `.toml` file holds the density, the angular grid and the Fourier harmonics
that all codes use.

## Tools

- MILCA: `cmake --build --preset cpu --target alfven_continuum alfven_global ideal_alfven_vmec tae_drive`.
- `pip install alfvex vmecpp booz_xform netCDF4 matplotlib`.
- [libneo](https://github.com/itpplasma/libneo) (MIT) converts booz_xform
  output to the `.bc` files MILCA reads. `LIBNEO_PYTHON` is its `python/`
  directory, `LIBNEO_INTERPRETER` a Python that imports it.
- STELLGAP: `xmetric`, `xstgap` and `xpost`, built from revision
  9be3aa959bb36bd8c47e8598b6ed283e57a45336 with LIBSTELL of STELLOPT
  c761def7d7ba6038840a77da6d4c18a503686778, in the directory `STELLGAP_TOOLS`.
  Without STELLGAP the comparison runs against ALFVEX alone.

## Commands

From the repository root, with `MILCA_BUILD` the build directory:

```sh
A=benchmarks/alfven; F=benchmarks/configurations; D=$F/data; W=/tmp/milca-alfven
$F/fetch.py ctok precise-qa w7x itpa-tae

# continuum: CTOK
$LIBNEO_INTERPRETER -c "import sys; sys.path.insert(0, '$LIBNEO_PYTHON'); \
from libneo.booz_xform_to_bc import main; main(sys.argv[1:])" \
    $D/ctok/boozmn_ctok.nc $D/ctok/ctok.bc
python $A/continuum_compare.py $A/ctok.toml $D/ctok

# continuum: precise QA, W7-X
python $A/make_boozer.py $D/precise-qa/input.LandremanPaul2021_QA $W/qa 32 24
python $A/make_boozer.py $D/w7x/input.w7x $W/w7x 48 32
python $A/run_stellgap.py $A/qa.toml $W/qa
python $A/continuum_compare.py $A/qa.toml $W/qa
python $A/run_stellgap.py $A/w7x.toml $W/w7x
python $A/continuum_compare.py $A/w7x.toml $W/w7x

# gap modes: W7-X, ITPA tokamak
python $A/w7x_global.py $W/w7x
python $A/make_boozer.py $D/itpa-tae/input.ITPA_Konies2018 $W/itpa 16 0 16 51 101 201
python $A/itpa_global.py $W/itpa

# full ideal MHD and fast-ion drive at 400 keV
python $A/itpa_drive.py $W/itpa 400
```

`knyazev.toml` needs `boozmn_betaQA.nc` from the folder
`Knyazev_JPP2026/simulations_fig4_fig5/QA/all_inputs` of the archive, its
conversion to `betaQA.bc` as for CTOK, and `knyazev_qa.npz` in the same
directory.

`run_stellgap.py` writes the STELLGAP inputs `fourier.dat` and `plasma.dat`.
`itpa_drive.py` writes the inputs of `ideal_alfven_vmec` and `tae_drive`. The
comparison scripts write a figure and `summary.json`.

## Results

Continuum, relative difference of the sorted branches on each flux surface:

| Case | MILCA against ALFVEX, maximum | MILCA against STELLGAP, mean |
|---|---|---|
| CTOK | 9.3e-6 | 0.50 % |
| precise QA | 4.5e-5 | 0.23 % |
| W7-X | 2.2e-4 | 0.18 % |
| Knyazev QA | 1.6e-4 | 0.83 % |

ALFVEX differs from STELLGAP by the same amounts. The cause is the angle grid
of STELLGAP's `xmetric`, which repeats the endpoint.

Gap modes:

| Case | MILCA | Reference |
|---|---|---|
| ITPA, reduced model | 65.6852 kHz | ALFVEX 65.6835 kHz |
| ITPA, full ideal MHD | 63.863 kHz, 4.013e5 rad/s | CAS3D 4.01e5 rad/s, published |
| W7-X | 90.238, 100.731, 231.098 kHz | ALFVEX 90.238, 100.731, 231.096 kHz |

The W7-X modes peak near the edge. MILCA's values are extrapolated to s = 1,
those of ALFVEX to zero radial spacing.

ITPA growth rate at a fast-ion temperature of 400 keV:

| Model | Growth rate [1/s] |
|---|---|
| zero orbit width, reduced mode | 8.65e4 |
| zero orbit width, full-MHD mode | 9.41e4 |
| finite orbit width, full-MHD mode | 3.54e4 |
| finite orbit width and Larmor radius, full-MHD mode | 2.10e4 |

The comparison with the published codes over temperature is in
[docs/alfven.md](../../docs/alfven.md#fast-ion-drive-of-a-shear-alfven-mode-stage-a2-at-omega_a).
