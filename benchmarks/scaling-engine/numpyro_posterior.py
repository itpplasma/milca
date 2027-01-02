"""The model of protocol.md in NumPyro with the deviations of the groups sampled explicitly.

Usage: numpyro_posterior.py groups.csv {normal|student|student-t} OUTPUT.csv
Needs numpyro (Apache 2.0). MILCA integrates the discharges out, here they and the weights of Student
errors are parameters, so the two share the data and the priors, not the likelihood. student-t: the rows of a
discharge follow their multivariate Student distribution, which has neither its deviation nor its weight as parameter.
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
table, errors, target = sys.argv[1:]
with open(table, newline="") as file:
    rows = list(csv.DictReader(file))
x = np.log(np.abs(np.array([[float(r[c]) for c in INPUTS] for r in rows])))
y = np.log(np.array([float(r["TAUTH"]) for r in rows]))
x = x - x.mean(0)


def index(name):
    return np.unique([r[name] for r in rows], return_inverse=True)[1]


kind, device, wall, shot = (index(c) for c in ("CLASS", "DEVICE", "TOK", "DISCHARGE"))
centre = np.array([x[device == g].mean(0) for g in range(device.max() + 1)])
inside = x - centre[device]
# 4 b_R - 8 b_n - b_I - 3 b_P - 5 b_B = 5, equation (3) of 10.1088/1741-4326/abdb91
change = np.array([-1, -5, -8, -3, 4, 0, 0, 0, 0]) / 4
goal = 5 / 4
length = np.linalg.norm(change)
basis = np.linalg.svd(change[None])[2][1:].T
fixed = change * goal / length**2


count = np.bincount(shot)


def student_t(r, h, t2, nu):
    """ln density of the residuals r, a discharge with m rows having the scale matrix h 1 + t2 11'."""
    total = jnp.zeros(len(count)).at[shot].add(r)
    square = jnp.zeros(len(count)).at[shot].add(r**2)
    q = (square - t2 / (h + t2 * count) * total**2) / h
    gamma = jax.scipy.special.gammaln
    return jnp.sum(gamma((nu + count) / 2) - gamma(nu / 2) - count / 2 * jnp.log(nu * jnp.pi)
                   - ((count - 1) * jnp.log(h) + jnp.log(h + t2 * count)) / 2 - (nu + count) / 2 * jnp.log1p(q / nu))


# Against the same distribution as a mean of normal ones over the weight, discharges of up to three rows
if errors == "student-t":
    from scipy import integrate, stats as known
    for r in ([0.3], [0.3, -0.1], [0.3, -0.1, 0.4]):
        m, keep_count, keep_shot = len(r), count, shot
        cover = 0.04 * np.eye(m) + 0.09
        value = integrate.quad(lambda w: known.gamma.pdf(w, 2.5, scale=1 / 2.5)
                               * known.multivariate_normal.pdf(r, np.zeros(m), cover / w), 0, np.inf, epsabs=1e-13)[0]
        count, shot = np.array([m]), np.zeros(m, int)
        assert abs(float(student_t(jnp.array(r), 0.04, 0.09, 5.0)) - np.log(value)) < 1e-8
        count, shot = keep_count, keep_shot


def model():
    half = lambda: dist.TruncatedDistribution(dist.StudentT(3.0, 0.0, 0.5), low=0.0)
    level = numpyro.sample("level", dist.Normal(0, 5))
    w = numpyro.sample("w", dist.Normal(0, 1.5).expand([8]).to_event(1))
    b = numpyro.deterministic("b", jnp.asarray(fixed) + jnp.asarray(basis) @ w)
    scale = {}
    for name in ("s_class", "s_device", "s_wall", "s_shot", "s_row"):
        scale[name] = numpyro.sample(name, half())
    s_slope = numpyro.sample("s_slope", half().expand([9]).to_event(1))
    unit = lambda name, shape: numpyro.sample(name, dist.Normal(0, 1).expand(shape).to_event(len(shape)))
    mean = level + x @ b + scale["s_class"] * unit("e_class", [2])[kind]
    mean += scale["s_device"] * unit("e_device", [16])[device] + scale["s_wall"] * unit("e_wall", [18])[wall]
    # Sampled directly, not in units of s_slope: the data fix them, and the units gave 273 divergent steps
    slope = numpyro.sample("e_slope", dist.Normal(0, s_slope).expand([16, 9]).to_event(2))
    mean += jnp.sum(inside * slope[device], 1)
    factor = 1.0
    if errors != "normal":
        t = numpyro.sample("t", dist.Normal(2, 1))
        nu = numpyro.deterministic("nu", 1 + jnp.exp(t))
    if errors == "student-t":
        numpyro.factor("y", student_t(y - mean, scale["s_row"]**2, scale["s_shot"]**2, nu))
        return
    if errors == "student":
        weight = numpyro.sample("weight", dist.Gamma(nu / 2, nu / 2).expand([shot.max() + 1]).to_event(1))
        factor = 1 / jnp.sqrt(weight[shot])
    shift = scale["s_shot"] * unit("e_shot", [shot.max() + 1])[shot]
    numpyro.sample("y", dist.Normal(mean + factor * shift, factor * scale["s_row"]), obs=y)


sampler = MCMC(NUTS(model, target_accept_prob=0.99 if errors == "student-t" else 0.95, max_tree_depth=11), num_warmup=2000, num_samples=4000,
               num_chains=4, progress_bar=False)
sampler.run(jax.random.PRNGKey(1))
draws = sampler.get_samples(group_by_chain=True)
keep = {k: v for k, v in draws.items() if not k.startswith("e_") and k not in ("w", "weight", "t")}
stats = summary(keep)
divergent = int(sampler.get_extra_fields()["diverging"].sum())
names = {"b": INPUTS, "s_slope": ["s_" + c for c in INPUTS]}
with open(target, "w", newline="") as out:
    table = csv.writer(out)
    table.writerow(["parameter", "q025", "q16", "q50", "q84", "q975", "ess", "rhat", "divergent"])
    for key, value in keep.items():
        value = np.asarray(value).reshape(16000, -1)
        for i in range(value.shape[1]):
            q = np.quantile(value[:, i], [0.025, 0.1587, 0.5, 0.8413, 0.975])
            ess, rhat = (np.atleast_1d(stats[key][c]).ravel()[i] for c in ("n_eff", "r_hat"))
            table.writerow([names[key][i] if key in names else key, *(f"{v:.5f}" for v in q), f"{ess:.0f}",
                            f"{rhat:.4f}", divergent])
