"""Cooling factor and mean charge of tungsten in the form of src/edge/cooling_rate.f90.

The fits of A. A. Mavrin, Radiat. Eff. Defects Solids 173, 388 (2018),
doi:10.1080/10420150.2018.1462361, are quartic in log10(T/keV) in three ranges, with coefficients as
listed in TORAX (Copyright DeepMind Technologies Limited, Apache-2.0,
github.com/google-deepmind/torax, commit fcd40a62, coronal_cooling_rate.py and
coronal_charge_states.py). Each range is split in two, where a cubic of log10(T/eV) for log10 y with
the same end values suffices.

Prints the Fortran constants, the largest error of the split and the deviation from the independent
table of T. Puetterich et al., Nucl. Fusion 50, 025012 (2010), Table 2.
"""

import numpy as np

RATE = np.array(
    [
        [-1.0103e-01, 5.1849e01, -3.6759e-01],
        [-1.0311e00, -6.3303e01, 2.6627e00],
        [-9.5126e-01, 2.2824e01, -6.2740e00],
        [3.8304e-01, -2.9208e00, 5.2499e00],
        [-3.0374e01, -3.0238e01, -3.2153e01],
    ]
)
CHARGE = np.array(
    [
        [1.6823e01, 3.4582e01, 2.1027e01, 1.6518e01, 2.6703e01],
        [-2.5887e02, -1.0577e01, 2.5532e02, -7.9611e01, 3.6902e01],
        [1.5119e01, -8.4207e01, 1.5985e02, -1.0011e02, 6.3795e01],
    ]
).T
KNOTS = np.log10([0.1, 1.5, 4.0, 100.0])
# T [eV], cooling factor [W m^3], mean charge
TABLE = np.array(
    [
        [100, 1.67e-31, 13.47],
        [150, 1.57e-31, 15.70],
        [200, 1.65e-31, 17.71],
        [300, 1.99e-31, 20.18],
        [500, 2.91e-31, 22.81],
        [800, 3.79e-31, 25.33],
        [1000, 4.21e-31, 26.67],
        [1500, 4.59e-31, 30.47],
        [2000, 4.38e-31, 33.93],
        [3000, 2.28e-31, 42.84],
        [4000, 1.88e-31, 45.30],
        [5000, 1.87e-31, 46.72],
        [7000, 1.67e-31, 50.00],
        [10000, 1.33e-31, 54.58],
        [15000, 9.47e-32, 59.42],
        [20000, 7.30e-32, 62.02],
        [30000, 5.47e-32, 64.99],
        [40000, 4.95e-32, 66.83],
    ]
)


def cubic(f, a, b):
    """Coefficients in log10(T/eV), exact at the ends, and the largest relative error."""
    x = (a + b) / 2 + (b - a) / 2 * np.cos(np.linspace(0, np.pi, 401))
    y, bow = f(x), (x - a) * (x - b)
    line = np.interp(x, [a, b], [y[-1], y[0]])
    c = np.linalg.lstsq(np.c_[bow, bow * x], y - line, rcond=None)[0]
    p = np.polyfit(x + 3, line + bow * (c[0] + c[1] * x), 3)
    return p[::-1], np.abs(10 ** (np.polyval(p, x + 3) - y) - 1).max()


def split(f):
    edges, fits, worst = [KNOTS[0]], [], 0
    for k in range(3):
        a, b = KNOTS[k], KNOTS[k + 1]
        options = []
        for m in a + (b - a) * np.linspace(0.2, 0.8, 61):
            left, right = cubic(lambda x: f(k, x), a, m), cubic(lambda x: f(k, x), m, b)
            options.append((max(left[1], right[1]), m, left[0], right[0]))
        error, m, left, right = min(options, key=lambda o: o[0])
        edges += [m, b]
        fits += [left, right]
        worst = max(worst, error)
    return np.array(edges) + 3, fits, worst


for name, f, column in (
    ("cooling factor", lambda k, x: np.polyval(RATE[:, k], x), 1),
    ("mean charge", lambda k, x: np.log10(np.polyval(CHARGE[:, k], x)), 2),
):
    edges, fits, worst = split(f)
    value = [
        10
        ** np.polyval(
            fits[min(max(np.searchsorted(edges, np.log10(t), "right") - 1, 0), 5)][::-1],
            np.log10(t),
        )
        for t in TABLE[:, 0]
    ]
    ratio = np.array(value) / TABLE[:, column]
    print(
        f"! W, {name}: split within {worst:.1e}, "
        f"over Puetterich {ratio.min():.3f} to {ratio.max():.3f}"
    )
    print("edges ", ", ".join(f"{10**e:.6g}_dp" for e in edges))
    for p in fits:
        full = np.zeros(10)
        full[[0, 1, 3, 6]] = p
        print(", ".join(f"{c:.10g}_dp" if c else "0.0_dp" for c in full))
