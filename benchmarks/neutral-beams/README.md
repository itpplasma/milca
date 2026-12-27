# Neutral beams against BEAMS3D and measurements

Results and references: [docs/neutral-beams.md](../../docs/neutral-beams.md).

```sh
ninja -C BUILD neutral_beam nested_equilibrium
python -I compare.py BUILD WORK   # 10 s, downloads 3 files of STELLOPT into WORK
python -I suzuki.py               # reference values of test_neutral_beam
```

| Comparison | Source |
|---|---|
| shine-through and births of BEAMS3D | `BENCHMARKS/BEAMS3D_TEST` of STELLOPT, commit `2acfe9e914216960a315466b7458997e15c1b81b`, MIT licence |
| shine-through on JT-60U | `published/jt-60u`, digitised from figure 2 of Naito et al. (1998) |
| shine-through on W7-X | `published/w7x-*`, digitised profiles of Spanier (2021), table 4.6. Equilibrium `BENCHMARKS/DIAGNO_TEST/wout_w7x.nc` of STELLOPT, another discharge. Positions of the sources: `w7x_beam_params.m` of matlabVMEC, commit `055c5aa2471638267a2a2191d6c37f534c8242be` |
| driven current on JT-60U | numbers printed by Naito et al. (1998) and Oikawa et al. (2001) |

Assumed for JT-60U: elliptic surfaces of 0.9 m minor radius and elongation 1.33, profile shapes, central temperature of 3 keV of the
shine-through and path of the beam. The script varies them for the driven current. BEAMS3D itself was not run.
