"""Cases for line_modes.f90 from the nonlinear GX runs of Landreman et al. 2025 with Boltzmann electrons.

    curl -L -o DATA.h5 "https://zenodo.org/records/14867777/files/20250102-01_GX_stellarator_dataset.h5"
    uv run --no-project --with numpy,h5py python -I line_cases.py DATA.h5 CASES TABLE [TUBES_PER_CLASS]

doi:10.5281/zenodo.14867777, CC BY 4.0. TUBES_PER_CLASS flux tubes of each of the five classes of equilibria,
each with its two runs. TABLE: case, class, number of the equilibrium, tube, gradients, heat flux
<Q.grad x> and zonal <phi^2> of GX, both with the thermal speed sqrt(T/m), then scalar features.
"""

import sys

import h5py
import numpy as np


def main():
    source, cases, table = sys.argv[1:4]
    each = int(sys.argv[4]) if len(sys.argv) > 4 else 800
    rng = np.random.default_rng(20270101)
    with h5py.File(source) as f:
        group = f["equilibrium_class"][:]
        number = np.unique(f["equilibrium_files"][:], return_inverse=True)[1]
        tubes = np.sort(np.concatenate([rng.choice(np.flatnonzero(group == k), each, False) for k in range(5)]))
        raw = f["raw_feature_tensor"][:][tubes].astype(float)
        scalar = f["scalar_feature_matrix"][:][tubes]
        runs = [[f[f"{kind}_gradient_simulations/{name}"][:][tubes] for name in
                 ("a_over_LT", "a_over_Ln", "Q_avgs", "zonal_phi2_amplitudes")] for kind in ("fixed", "varied")]
    b, gradb, curvature, drift_x, gyy, gxy, gxx = np.moveaxis(raw, 2, 0)
    # Fields of field_line: the drifts of GX contain a factor 2, and on these lines d B/dl = 0 drops the
    # difference between both drifts in x
    line = np.stack([b, gxx, gyy, gxy, curvature / 2, gradb / 2, drift_x / 2, drift_x / 2], axis=2)
    points = b.shape[1]
    with open(cases, "wb") as out, open(table, "w") as rows:
        rows.write("case,class,equilibrium,tube,tprim,fprim,heat,zonal,nfp,iota,shear,dpds,aspect,rho\n")
        np.array([2 * each * 5, points, 2], np.int32).tofile(out)
        case = 0
        for i, tube in enumerate(tubes):
            for run in runs:
                case += 1
                t, n, q, z = (x[i] for x in run)
                head = np.array([1, 75.4 / points])
                species = np.array([[1, 1, 1, 1, n, t, 0, 0], [-1, 1, 1, 1 / 1836, n, t, 0, 1]], float)
                np.concatenate([head, line[i].ravel(), species.ravel()]).tofile(out)
                rows.write(f"{case},{group[tube]},{number[tube]},{tube},{t:.5g},{n:.5g},{q:.5g},{z:.5g},"
                           + ",".join(f"{x:.5g}" for x in scalar[i][:6]) + "\n")


if __name__ == "__main__":
    main()
