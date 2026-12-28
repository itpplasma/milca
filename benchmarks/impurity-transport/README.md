# Impurity transport

Results and their discussion: [docs/impurity-transport.md](../../docs/impurity-transport.md).

| File | Content |
|---|---|
| `tungsten_fit.py` | fits of Mavrin (2018) for tungsten in the form of `src/edge/cooling_rate.f90`, against the table of Pütterich et al. (2010) |
| `extract_langenberg.py` | curves of Langenberg et al., Phys. Plasmas 27, 052510 (2020), Figs. 1 and 4, from the vector graphics of the author version |
| `langenberg_2020.csv` | its output, 0.5 % of an axis uncertain |
| `compare_langenberg.py` | diffusivity and speed of Si¹²⁺ and W⁴⁴⁺ in W7-X against SFINCS and DKES of that paper, 3 min per radius on 6 cores |

```sh
python compare_langenberg.py wout_w7x_standardConfig.nc
```

The equilibrium is part of [SFINCS](https://github.com/landreman/sfincs) (`equilibria/`, BSD 2-Clause). Live runs of SFINCS
with tungsten: [neoclassical-surfaces](../neoclassical-surfaces/README.md).
