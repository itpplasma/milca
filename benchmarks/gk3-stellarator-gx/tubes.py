"""Flux tubes of Landreman et al. 2025 (doi:10.5281/zenodo.14867777, CC BY 4.0) as input of gk_tube_turb.

usage: uv run --no-project --with numpy,h5py python -I tubes.py DATA.h5 TUBES_PER_CLASS FOLDER

Tubes drawn at random from each of the five classes of equilibria, with the gradients of their run with varied
gradients, among those with a heat flux above 1. TUBE.csv holds the fields of gk_nl_line, TUBE.nml the settings of
the paper, tubes.csv the heat flux <Q.grad x> of GX with its standard deviation in time.
"""
import pathlib
import sys

import h5py
import numpy as np

SETTINGS = """&gk2
 line='{n}.csv', line_length={length:.10g}, out='{n}', x0=10, y0=10, nx=64, ny=64, nv=8, nmu=4, nu=0.01,
 par_fourier=.true., nu_v=1, p_v=4, nu_v_kpar=.true., d_perp=0.05, p_perp=2, t_max=800, t_avg=150, seed=1, device='gpu'
/
"""
source, each, folder = sys.argv[1], int(sys.argv[2]), pathlib.Path(sys.argv[3])
rng = np.random.default_rng(1)
folder.mkdir(parents=True, exist_ok=True)
with h5py.File(source) as f, open(folder / "tubes.csv", "w") as table:
    kind, run, z = f["equilibrium_class"][:], f["varied_gradient_simulations"], f["z"][:]
    q, std, mean_grad = run["Q_avgs"][:], run["Q_stds"][:], f["FSA_grad_xs"][:]
    length = (z[1] - z[0]) * len(z)
    table.write("tube,class,tprim,fprim,Q_gx,std_gx,mean_grad_x\n")
    for c in range(5):
        for n in np.sort(rng.choice(np.flatnonzero((kind == c) & (q > 1)), each, False)):
            b, gradb, curvature, drift, gyy, gxy, gxx = f["raw_feature_tensor"][n].astype(float).T
            line = np.stack([b, gxx, gyy, gxy, curvature / 2, gradb / 2, drift / 2, drift / 2], 1)
            t, d = run["a_over_LT"][n], run["a_over_Ln"][n]
            with open(folder / f"{n}.csv", "w") as out:
                out.write(f"# Flux tube {n} of Landreman et al. 2025, doi:10.5281/zenodo.14867777, CC BY 4.0\n")
                out.write(f"{t:.6g},{d:.6g},{q[n]:.5g}\n")
                np.savetxt(out, line, "%.6g", ",")
            (folder / f"{n}.nml").write_text(SETTINGS.format(n=n, length=length))
            table.write(f"{n},{c},{t:.5g},{d:.5g},{q[n]:.5g},{std[n]:.5g},{mean_grad[n]:.5g}\n")
