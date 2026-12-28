# Impurity transport

Results and their discussion: [docs/impurity-transport.md](../../docs/impurity-transport.md).

| File | Content |
|---|---|
| `tungsten_fit.py` | fits of Mavrin (2018) for tungsten in the form of `src/edge/cooling_rate.f90`, against the table of Pütterich et al. (2010) |
| `extract_langenberg.py` | curves of Langenberg et al., Phys. Plasmas 27, 052510 (2020), Figs. 1 and 4, from the vector graphics of the author version |
| `langenberg_2020.csv` | its output, 0.5 % of an axis uncertain |
| `compare_langenberg.py` | diffusivity and speed of Si¹²⁺ and W⁴⁴⁺ in W7-X against SFINCS and DKES of that paper, 3 min per radius on 6 cores |
| `extract_casson.py` | parameters and boron gradients of 29 discharge phases of ASDEX Upgrade from the figures of Casson et al., Nucl. Fusion 53, 063026 (2013), source of [arXiv:1211.7312](https://arxiv.org/abs/1211.7312) |
| `casson_2013.csv` | its output. Gradients over the major radius, at half radius |
| `measured_impurities.f90` | target `benchmark_measured_impurities`: `peaking` compares the boron gradient without flux with these data, `confinement` gives the decay time of Si, Fe and W in W7-X |

```sh
python compare_langenberg.py wout_w7x_standardConfig.nc
benchmark_measured_impurities peaking casson_2013.csv 0.1      # collision rate of the electrons in c_s/a
benchmark_measured_impurities confinement langenberg_2020.csv wout.nc 5   # heat through each surface in MW
```

The equilibrium is part of [SFINCS](https://github.com/landreman/sfincs) (`equilibria/`, BSD 2-Clause). Live runs of SFINCS
with tungsten: [neoclassical-surfaces](../neoclassical-surfaces/README.md).

Assumed in `peaking`: concentric ellipses of elongation 1.3, R/a = 3.3, effective charge 1.4. A last argument 0 leaves out the drive by the
rotation. A collision rate of 0.14 belongs to 7e19 m^-3 and 1.5 keV.

`confinement` needs the file at the field of the experiment: `scaled_wout('wout_w7x_standardConfig.nc', 'wout.nc', 2.5)` of `../scaled_wout.py`.
