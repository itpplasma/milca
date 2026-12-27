# Neutron load of the first wall

Results and their discussion: [docs/neutron-load.md](../../docs/neutron-load.md).

| File | Content |
|---|---|
| `equilibria.py` | ARIES-CS, HELIAS-5-like and DEMO-like equilibria from inputs in this repository, 1 minute |
| `published.py` | `neutron_load` against the published loads of the three reactor designs, 1 minute |
| `monte_carlo.py` | the same walls and sources in [OpenMC](https://github.com/openmc-dev/openmc) (MIT) 0.16.0 with DAGMC 3.2.4 from conda-forge, 1e7 neutrons, 4 minutes |
| `monte_carlo_tokamak.csv`, `monte_carlo_stellarator.csv` | its result: area of a patch, load of `neutron_load` and of OpenMC, statistical error |
| `lion2022_load.*`, `lion2022_wall.*` | figure 3 of Lion et al. 2022 (CC BY 4.0), specification, points and provenance of [tools/figure_data](../../tools/figure_data/README.md). Reading error 0.003 MW/m^2 and 0.01 m |

| Source | Download | SHA-256 |
|---|---|---|
| Lion, Warmer and Wang 2022, doi 10.1088/1741-4326/ac6a67 | iopscience.iop.org | 03f773e184f35485d07b5baa02b75d881bd0ae2e7a52636adaf04b4f0bbb3752 |
| El-Guebaly et al. 2007, UWFDM-1322 | fti.neep.wisc.edu/fti.neep.wisc.edu/pdf/fdm1322.pdf | 83435eff313943f26bc96021440c11b8ac0eb397ba1f6684b63c3050a5b82015 |

```sh
python3 equilibria.py ../../build
python3 published.py ../../build
conda create -n omc -c conda-forge 'openmc=0.16.0=dagmc*' h5py scipy
pip install --no-deps --target cad cad_to_dagmc==0.16.1
for n in Li6 Li7 Pb206 Pb207 Pb208 Fe56; do
  curl -L --create-dirs -o data/$n.h5 https://github.com/openmc-data-storage/FENDL-3.1d/raw/main/h5_files/neutron/$n.h5
done
conda run -n omc python monte_carlo.py ../../build data cad
```
