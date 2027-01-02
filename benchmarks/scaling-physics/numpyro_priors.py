"""The tokamak set with priors on the dimensionless exponents in NumPyro, without their linear form.

Usage: numpyro_priors.py groups.csv CASE OUTPUT.csv. CASE: a key of PRIORS. Needs numpyro (Apache 2.0).
Sampled: 14 standard deviations, the level and the eight exponents left by the constraint, nine in the case soft. The prior of the exponents
is that of docs/scaling-laws.md times the normal density of the exponents of rho, beta and nu, which are solved from
the energy balance. Deviations of the groups are integrated out. Shares data, priors and equation with MILCA, no code.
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
INPUTS = ["IP", "BT", "NEL", "PLTH", "RGEO", "DELTA1", "KAPPAA", "EPS", "MEFF"]
ITER = np.log([15, 5.3, 10.3, 87, 6.2, 1.48, 1.7, 0.32, 2.5])
# Mean and error of the priors. Those of the scans are printed by scaling_law, which a quadrature in the test confirms
# Keys: rho, beta, nu, q, and 4 for the size at fixed values of them. None: from the scans
PRIORS = {"gyro-bohm": {0: (-3.0, 0.3)}, "scans-gyro-bohm": {0: (-3.0, 0.3), 1: None, 2: None},
          "bohm": {0: (-2.0, 0.3)}, "soft": {4: (0.0, 0.2)}, "scans": {1: None, 2: None},
          "scans-wide": {1: None, 2: None}, "scans-wide-gyro-bohm": {0: (-3.0, 0.3), 1: None, 2: None}}
SCANS = {1: ([0.03, -0.01, 0.1, -1.2, -0.6, -0.9], [0.11, 0.11, 0.4, 0.6, 0.15, 0.15]),
         2: ([-0.455, -0.35, -0.6, -0.35, -0.75, -0.82, -1.0], [0.105, 0.04, 0.1, 0.15, 0.15, 0.1, 0.2])}
table, case, target = sys.argv[1:]


def scan_mean(value, error):
    value, error = np.array(value), np.array(error)
    s = np.linspace(0, 20, 400001)
    v = error**2 + s[:, None] ** 2
    precision = (1 / v).sum(1)
    mean = (value / v).sum(1) / precision
    w = np.exp(-0.5 * (np.log(v).sum(1) + np.log(precision) + ((value - mean[:, None]) ** 2 / v).sum(1)))
    w = w / (1 + (s / 0.5) ** 2 / 3) ** 2
    w /= w.sum()
    centre = (w * mean).sum()
    variance = (w * (1 / precision + (mean - centre) ** 2)).sum()
    # wide: a single device differs from the mean by the scatter as well
    return centre, np.sqrt(variance + ("wide" in case) * (w * s**2).sum())


prior = {k: v or scan_mean(*SCANS[k]) for k, v in PRIORS[case].items()}
print("! priors", prior)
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
change = np.array([-1, -5, -8, -3, 4, 0, 0, 0, 0]) / 4
fixed = change * 1.25 / (change @ change)
basis = np.linalg.svd(change[None])[2][1:].T
if case == "soft":  # no exact constraint
    fixed, basis = np.zeros(9), np.eye(9)
free = 1 + basis.shape[1]  # level and exponents
columns = [np.ones((n, 1)), x @ basis, np.eye(2)[kind], np.eye(16)[device], np.eye(18)[wall]]
for i in range(9):
    inside = x[:, i] - np.array([x[device == g, i].mean() for g in range(16)])[device]
    columns.append(np.eye(16)[device] * inside[:, None])
rest = np.column_stack([*columns, y - x @ fixed])
count = np.bincount(shot).astype(float)
total = np.zeros((len(count), rest.shape[1]))
np.add.at(total, shot, rest)
total /= np.sqrt(count)[:, None]
within = jnp.asarray(rest.T @ rest - total.T @ total)
sizes, member = np.unique(count, return_inverse=True)
between = jnp.asarray(np.array([total[member == k].T @ total[member == k] for k in range(len(sizes))]))
many = jnp.asarray(np.bincount(member))
number = jnp.asarray([2, 16, 18] + [16] * 9)
# ln of rho, beta, nu and q as powers of the inputs and of tau: T = tau P/(n R^3 eps^2 kappa)
e = np.eye(9)
current, field, density, power, size, _, kappa, eps, mass = e
warmth = power - density - 3 * size - 2 * eps - kappa
safety = 2 * eps + size + field + kappa - current
powers = np.array([(mass + warmth) / 2 - eps - size - field, density + warmth - 2 * field,
                   density + size + safety - 2 * warmth - 1.5 * eps, safety])
own = np.array([0.5, 1.0, -2.0, 0.0])
unit = np.column_stack([size, e[5], e[6], e[7], e[8]])


def dimensionless(b):
    k = jnp.concatenate([(powers + own[:, None] * b).T, unit], 1)
    return jnp.linalg.solve(k, b + field)


def parts(s, w):
    width = jnp.repeat(s[:12], number, total_repeat_length=180)
    row, both = s[12] ** 2, s[12] ** 2 + sizes * s[13] ** 2
    gram = within / row + jnp.tensordot(1 / both, between, 1)
    c = jnp.concatenate([-w, jnp.ones(1)])
    place, groups = jnp.append(jnp.arange(free), free + 180), slice(free, free + 180)
    right = gram[groups][:, place] @ c
    a = jnp.eye(180) + width[:, None] * gram[groups, groups] * width
    low = jnp.linalg.cholesky(a)
    half = jax.scipy.linalg.solve_triangular(low, width * right, lower=True)
    value = -0.5 * (n * jnp.log(2 * jnp.pi) + (n - len(count)) * jnp.log(row) + (many * jnp.log(both)).sum()
                    + 2 * jnp.log(jnp.diag(low)).sum() + c @ gram[place][:, place] @ c - half @ half)
    return value, half, low, width


# Centre and scale of a first normal approximation, so that the sampler starts near the posterior
s0 = jnp.array([0.3, 0.1, 0.15, 0.46, 0.6, 0.29, 0.16, 3.0, 0.8, 0.9, 0.6, 0.3, 0.08, 0.105])
slope = jax.grad(lambda w: parts(s0, w)[0] - 0.5 * ((w / jnp.array([5.0] + [1.5] * (free - 1))) ** 2).sum())
hessian = -jax.jacfwd(slope)(jnp.zeros(free))
middle = jnp.linalg.solve(hessian, slope(jnp.zeros(free)))
spread = jnp.linalg.cholesky(jnp.linalg.inv(hessian))


def model():
    half_t = dist.TruncatedDistribution(dist.StudentT(3.0, 0.0, 0.5), low=0.0)
    s = numpyro.sample("s", half_t.expand([14]).to_event(1))
    v = numpyro.sample("v", dist.ImproperUniform(dist.constraints.real_vector, (), (free,)))
    w = numpyro.deterministic("w", middle + spread @ v)
    numpyro.factor("prior", -0.5 * (w[0] / 5) ** 2 - 0.5 * ((w[1:] / 1.5) ** 2).sum())
    u = dimensionless(fixed + basis @ w[1:])
    for k, (mean, width) in prior.items():
        numpyro.factor(f"u{k}", -0.5 * ((u[k] - mean) / width) ** 2)
    numpyro.factor("data", parts(s, w)[0])


def results(s, w, key):
    _, half, low, width = parts(s, w)
    v = width * jax.scipy.linalg.solve_triangular(low, half + jax.random.normal(key, half.shape), lower=True, trans=1)
    b = fixed + basis @ w[1:]
    deviation = jnp.sqrt(s[1] ** 2 + s[2] ** 2) * jax.random.normal(jax.random.fold_in(key, 1))
    return jnp.concatenate([b, dimensionless(b)[:4], (w[0] + iter_x @ b + v[kind[0]] + deviation)[None]])


sampler = MCMC(NUTS(model, target_accept_prob=0.99), num_warmup=1000, num_samples=1500, num_chains=4,
               chain_method="sequential", progress_bar=False)
sampler.run(jax.random.PRNGKey(1))
draws = sampler.get_samples()
b = jax.lax.map(lambda a: results(*a), (draws["s"], draws["w"], jax.random.split(jax.random.PRNGKey(2), len(draws["s"]))))
value = np.column_stack([draws["s"], b])
stats = summary({"v": value.reshape(4, -1, value.shape[1])})["v"]
divergent = int(sampler.get_extra_fields()["diverging"].sum())
names = ["s_class", "s_device", "s_wall"] + ["s_" + c for c in INPUTS] + ["s_row", "s_shot"]
with open(target, "w", newline="") as out:
    table = csv.writer(out)
    table.writerow(["parameter", "q025", "q16", "q50", "q84", "q975", "ess", "rhat", "divergent"])
    for i, name in enumerate([*names, *INPUTS, "rho", "beta", "nu", "q", "ln tau, ITER, conventional class"]):
        q = np.quantile(value[:, i], [0.025, 0.1587, 0.5, 0.8413, 0.975])
        table.writerow([name, *(f"{v:.5f}" for v in q), f"{stats['n_eff'][i]:.0f}", f"{stats['r_hat'][i]:.4f}", divergent])
