"""Fit of the ion law of field lines (milca_itg_lines) to nonlinear gyrokinetic runs.

    curl -L -o DATA.h5 "https://zenodo.org/records/14867777/files/20250102-01_GX_stellarator_dataset.h5"
    uv run --no-project --with numpy,scipy,h5py python -I stellarator_itg.py DATA.h5

Data: Landreman et al., https://doi.org/10.5281/zenodo.14867777, CC BY 4.0, md5 of the file
e27a15c231c23f30dbd2f14c804dfe2e: 100705 flux tubes, two runs of the code GX each, Boltzmann electrons,
T_i = T_e, described in J. Plasma Phys. 91, E120 (2025), doi:10.1017/S0022377825100536. Q_stds of
the file equals Q_avgs, so the scatter in time is not available.

Half of the equilibria enter the fit, the other half tests it:
    Q/Q_gB = exp(c0) f_q^c1 g_T (g_T - c2 f_s^(-c3) - c4 g_n)_+
"""

import sys

import h5py
import numpy as np
from scipy.optimize import least_squares

FLOOR = 0.1  # runs below this Q/Q_gB count as stable [paper]


def law(c, gt, gn, fq, fs):
    excess = gt - c[2] * fs ** (-c[3]) - c[4] * gn
    return np.exp(c[0]) * fq ** c[1] * gt * (excess + np.hypot(excess, 0.05)) / 2


def fit(rows):
    gt, gn, fq, fs, q = rows
    return least_squares(lambda c: np.log(law(c, gt, gn, fq, fs) + FLOOR) - np.log(q + FLOOR),
                         [0, 0.8, 0.15, 2, 1], loss="soft_l1").x


def score(name, c, rows):
    *x, q = rows
    model = law(c, *x)
    y = np.log(q + FLOOR)
    ratio = np.log(model[q > 1] / q[q > 1])
    print(f"{name:26} {len(q):6d} runs, R2 {1 - np.mean((np.log(model + FLOOR) - y)**2) / y.var():.3f}, "
          f"Q > 1: rms ln {ratio.std():.2f}, bias {ratio.mean():+.2f}, within 2 {np.mean(abs(ratio) < np.log(2)):.2f}, "
          f"within 3 {np.mean(abs(ratio) < np.log(3)):.2f}, stability {np.mean((model > FLOOR) == (q > FLOOR)):.2f}")


def main():
    with h5py.File(sys.argv[1]) as f:
        # Seven functions along the line: B, grad B and curvature drift in y, ..., |grad x|^2 the last
        raw = f["raw_feature_tensor"][:].astype(float)
        runs = [f["varied_gradient_simulations/" + k][:] for k in ("a_over_LT", "a_over_Ln", "Q_avgs")]
        group = f["equilibrium_class"][:]
        equilibrium = np.unique(f["equilibrium_files"][:], return_inverse=True)[1]
    field, drift, curvature, grad = raw[..., 0], raw[..., 1], raw[..., 2], raw[..., 6]
    fq = np.mean(((curvature > 0) + 0.2) * grad**1.5 / field, axis=1)
    fs = np.mean(((drift > 0) + 0.4) * np.sqrt(grad / field), axis=1)
    rows = np.array([runs[0], runs[1], fq, fs, np.maximum(runs[2], 0)])
    fitted, thin = equilibrium % 2 == 0, np.arange(len(fq)) % 4 == 0
    c = fit(rows[:, fitted & thin])
    print("strength %.3f, slope_q %.3f, threshold %.3f, slope_s %.3f, density %.2f" % (np.exp(c[0]), *c[1:]))
    score("other equilibria", c, rows[:, ~fitted])
    for k in np.unique(group):
        score(f"class {k}, fitted without it", fit(rows[:, (group != k) & thin]), rows[:, group == k])


if __name__ == "__main__":
    main()
