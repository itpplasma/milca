"""Distance of a point from the means of the devices by SciPy and statsmodels.

Usage: distance.py TABLE DEVICE INPUT=VALUE... T^2 from the eigenvalue of two groups, devices and point. Distance in one
input, alone and at given others, as the studentised residual of the point in a regression of this input.
"""
import csv
import sys

import numpy as np
import scipy.stats
import statsmodels.api as sm

path, device, *pairs = sys.argv[1:]
names, point = zip(*(p.split("=") for p in pairs))
point = np.log(np.array(point, float))
with open(path, newline="") as file:
    rows = list(csv.DictReader(file))
groups = np.array([r[device] for r in rows])
values = np.log(np.abs([[float(r[n]) for n in names] for r in rows]))
means = np.array([values[groups == g].mean(0) for g in dict.fromkeys(groups)])
n, p = means.shape
inner = (means - means.mean(0)).T @ (means - means.mean(0))
step = (point - means.mean(0))[:, None]
root = np.linalg.eigvals(np.linalg.solve(inner, step @ step.T) * n / (n + 1)).real.max()
print(f"distance^2 {root * (n - 1):.1f}, probability {scipy.stats.f.sf(root * (n - p) / p, p, n - p):.1e}")
everything = np.vstack([means, point])
for k, name in enumerate(names):
    studentised = lambda x: sm.OLS(everything[:, k], x).fit().get_influence().resid_studentized_external[-1]
    print(f"{name}: alone {studentised(np.ones(n + 1)):.3f}, at given others {studentised(sm.add_constant(np.delete(everything, k, 1))):.3f}")
