"""The posterior of the tokamak set in NumPyro with the standard deviations as the only sampled parameters.

Usage: numpyro_marginal.py groups.csv OUTPUT.csv [student]. Needs numpyro (Apache 2.0).
Level, exponents and deviations of class, device and configuration are integrated out with the covariance of all
rows, V = D + U K U' + Z P Z': D has s_row^2 on the diagonal plus s_shot^2 between all rows of one discharge,
K and P are the prior variances of the deviations and of the coefficients. Written from equation (4) of
docs/scaling-laws.md, gradients by JAX. student: all rows of a discharge have the variance over one weight, a parameter with
the density Gamma(nu/2, nu/2), and the degrees of freedom nu are a parameter too. Shares data, priors and equation with MILCA, no code.
"""
import csv
import sys

import jax
import jax.numpy as jnp
import numpy as np
import numpyro
import numpyro.distributions as dist
from numpyro.diagnostics import summary
from numpyro.infer import MCMC, NUTS

numpyro.enable_x64()
numpyro.set_host_device_count(4)
INPUTS = ["IP", "BT", "NEL", "PLTH", "RGEO", "DELTA1", "KAPPAA", "EPS", "MEFF"]
ITER = np.log([15, 5.3, 10.3, 87, 6.2, 1.48, 1.7, 0.32, 2.5])
table, target = sys.argv[1:3]
student = sys.argv[3:] == ["student"]
with open(table, newline="") as file:
    rows = list(csv.DictReader(file))
x = np.log(np.abs(np.array([[float(r[c]) for c in INPUTS] for r in rows])))
y = np.log(np.array([float(r["TAUTH"]) for r in rows]))
iter_x = ITER - x.mean(0)
x = x - x.mean(0)
n = len(y)


def index(name):
    return np.unique([r[name] for r in rows], return_inverse=True)[1]


kind, device, wall, shot = (index(c) for c in ("CLASS", "DEVICE", "TOK", "DISCHARGE"))
# Constraint 4 b_R - 8 b_n - b_I - 3 b_P - 5 b_B = 5, equation (3) of 10.1088/1741-4326/abdb91
change = np.array([-1, -5, -8, -3, 4, 0, 0, 0, 0]) / 4
fixed = change * 1.25 / (change @ change)
basis = np.linalg.svd(change[None])[2][1:].T
columns = [np.ones((n, 1)), x @ basis, np.eye(2)[kind], np.eye(16)[device], np.eye(18)[wall]]
for i in range(9):
    inside = x[:, i] - np.array([x[device == g, i].mean() for g in range(16)])[device]
    columns.append(np.eye(16)[device] * inside[:, None])
rest = np.column_stack([*columns, y - x @ fixed])
# Mean of each discharge times the root of its number of rows, and the sums of squares about the means
count = np.bincount(shot).astype(float)
total = np.zeros((len(count), rest.shape[1]))
np.add.at(total, shot, rest)
total /= np.sqrt(count)[:, None]
square = rest.T @ rest
within = jnp.asarray(square - total.T @ total)
# Discharges with equal numbers of rows have equal variances
sizes, member = np.unique(count, return_inverse=True)
between = jnp.asarray(np.array([total[member == k].T @ total[member == k] for k in range(len(sizes))]))
many = jnp.asarray(np.bincount(member))
number = jnp.asarray([1, 8, 2, 16, 18] + [16] * 9)
names = ["s_class", "s_device", "s_wall"] + ["s_" + c for c in INPUTS] + ["s_row", "s_shot"]


sums, each = jnp.asarray(total), jnp.asarray(count)
rest = jnp.asarray(rest)


def parts(s, weight=None):
    """ln of the density of the data, and the normal distribution of the coefficients in units of their prior"""
    width = jnp.repeat(jnp.concatenate([jnp.array([5.0, 1.5]), s[:12]]), number, total_repeat_length=189)
    row, both = s[12] ** 2, s[12] ** 2 + sizes * s[13] ** 2
    extra = 0.0
    if weight is None:
        gram = within / row + jnp.tensordot(1 / both, between, 1)
    else:
        gram = rest.T @ (rest * (weight / row)[shot][:, None]) \
            + sums.T @ (sums * (weight / (row + each * s[13] ** 2) - weight / row)[:, None])
        extra = (each * jnp.log(weight)).sum()
    a = jnp.eye(len(width)) + width[:, None] * gram[:-1, :-1] * width
    low = jnp.linalg.cholesky(a)
    half = jax.scipy.linalg.solve_triangular(low, width * gram[:-1, -1], lower=True)
    value = -0.5 * (n * jnp.log(2 * jnp.pi) - extra + (n - len(count)) * jnp.log(row) + (many * jnp.log(both)).sum()
                    + 2 * jnp.log(jnp.diag(low)).sum() + gram[-1, -1] - half @ half)
    return value, half, low, width


def model():
    half_t = dist.TruncatedDistribution(dist.StudentT(3.0, 0.0, 0.5), low=0.0)
    s = numpyro.sample("s", half_t.expand([14]).to_event(1))
    weight = None
    if student:
        nu = numpyro.deterministic("nu", 1 + jnp.exp(numpyro.sample("t", dist.Normal(2, 1))))
        weight = numpyro.sample("weight", dist.Gamma(nu / 2, nu / 2).expand([len(count)]).to_event(1))
    numpyro.factor("data", parts(s, weight)[0])


def coefficients(s, weight, key):
    _, half, low, width = parts(s, weight)
    v = width * jax.scipy.linalg.solve_triangular(low, half + jax.random.normal(key, half.shape), lower=True, trans=1)
    b = fixed + basis @ v[1:9]
    # ITER as a new device with a new wall in the class of the first row, the conventional tokamaks
    deviation = jnp.sqrt(s[1] ** 2 + s[2] ** 2) * jax.random.normal(jax.random.fold_in(key, 1))
    new = v[0] + iter_x @ b + v[9 + kind[0]] + deviation
    return jnp.concatenate([v[:1], b, new[None]])


sampler = MCMC(NUTS(model, target_accept_prob=0.95), num_warmup=800, num_samples=3000 if student else 1500, num_chains=4,
               progress_bar=False)
sampler.run(jax.random.PRNGKey(1))
draws = sampler.get_samples()
s = draws["s"]
b = jax.lax.map(lambda a: coefficients(*a), (s, draws.get("weight"), jax.random.split(jax.random.PRNGKey(2), len(s))))
value = np.column_stack([s, b] + ([draws["nu"]] if student else []))
stats = summary({"v": value.reshape(4, -1, value.shape[1])})["v"]
divergent = int(sampler.get_extra_fields()["diverging"].sum())
with open(target, "w", newline="") as out:
    table = csv.writer(out)
    table.writerow(["parameter", "q025", "q16", "q50", "q84", "q975", "ess", "rhat", "divergent"])
    for i, name in enumerate([*names, "level", *INPUTS, "ln tau, ITER, conventional class"] + ["nu"] * student):
        q = np.quantile(value[:, i], [0.025, 0.1587, 0.5, 0.8413, 0.975])
        table.writerow([name, *(f"{v:.5f}" for v in q), f"{stats['n_eff'][i]:.0f}", f"{stats['r_hat'][i]:.4f}", divergent])
