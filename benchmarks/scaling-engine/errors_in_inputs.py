"""Known law with errors in an input that also enter the output: data, and the posterior by NumPyro.

Usage: errors_in_inputs.py data OUTPUT.csv      writes the table for cases/errors-synthetic.nml
       errors_in_inputs.py fit TABLE.csv        the same model with every true input as a parameter
tau = W/P: P with the error 0.3, W with 0.1. MILCA integrates the true inputs out with their covariance in
each device estimated first, here this covariance is a parameter as well.
"""
import csv
import sys

import numpy as np

mode, path = sys.argv[1:]
if mode == "data":
    random = np.random.default_rng(3)
    with open(path, "w", newline="") as out:
        table = csv.writer(out)
        table.writerow(["DEVICE", "TAU", "POWER", "SIZE"])
        for device in range(8):
            level, slope = 0.15 * random.normal(), 0.1 * random.normal()
            centre = random.normal(size=2)
            power = centre[0] + 0.5 * random.normal(size=60)
            size = centre[1] + 0.3 * (power - centre[0]) + 0.3 * random.normal(size=60)
            tau = (1 - 0.6 * power + 1.5 * size + level + slope * (power - centre[0])
                   + 0.08 * random.normal(size=60))
            noise = 0.3 * random.normal(size=60)
            for row in zip(tau - noise + 0.1 * random.normal(size=60), power + noise, size):
                table.writerow([f"D{device}", *(f"{np.exp(v):.8f}" for v in row)])
    sys.exit()

import jax
import jax.numpy as jnp
import numpyro
import numpyro.distributions as dist
from numpyro.infer import MCMC, NUTS

numpyro.enable_x64()
numpyro.set_host_device_count(4)
with open(path, newline="") as file:
    rows = list(csv.DictReader(file))
device = np.array([int(r["DEVICE"][1:]) for r in rows])
y, power, size = (np.log([float(r[c]) for r in rows]) for c in ("TAU", "POWER", "SIZE"))
centre = np.array([(power.mean(), size.mean())])
power, size = power - power.mean(), size - size.mean()
groups = device.max() + 1


def model():
    half = dist.TruncatedDistribution(dist.StudentT(3.0, 0.0, 0.5), low=0.0)
    level = numpyro.sample("level", dist.Normal(0, 5))
    b = numpyro.sample("b", dist.Normal(0, 1.5).expand([2]).to_event(1))
    s = numpyro.sample("s", half.expand([3]).to_event(1))
    row = numpyro.sample("s_row", half)
    u = numpyro.sample("u", dist.Normal(0, 1).expand([groups, 3]).to_event(2)) * s
    # True power given the exact size: normal in each device
    mean = numpyro.sample("mean", dist.Normal(0, 10).expand([groups]).to_event(1))
    trend = numpyro.sample("trend", dist.Normal(0, 10).expand([groups]).to_event(1))
    width = numpyro.sample("width", dist.HalfNormal(5).expand([groups]).to_event(1))
    inside = size - jnp.array([size[device == g].mean() for g in range(groups)])[device]
    unit = numpyro.sample("unit", dist.Normal(0, 1).expand([len(y)]).to_event(1))
    true = mean[device] + trend[device] * inside + width[device] * unit
    numpyro.sample("power", dist.Normal(true, 0.3), obs=power)
    law = level + b[0] * true + b[1] * size + u[device, 0] + u[device, 1] * (true - mean[device]) + u[device, 2] * inside
    # ln tau carries minus the error of ln P, which is known once the true power is
    numpyro.sample("y", dist.Normal(law - (power - true), jnp.sqrt(row**2 + 0.1**2)), obs=y)


sampler = MCMC(NUTS(model, target_accept_prob=0.95), num_warmup=1500, num_samples=2000, num_chains=4, progress_bar=False)
sampler.run(jax.random.PRNGKey(2))
draws = sampler.get_samples()
print("divergent", int(sampler.get_extra_fields()["diverging"].sum()))
for name, v in (("exponent of POWER", draws["b"][:, 0]), ("exponent of SIZE", draws["b"][:, 1]),
                ("scatter between, device", draws["s"][:, 0]), ("scatter of rows", draws["s_row"])):
    print("|", name, "|", " | ".join(f"{q:.3f}" for q in np.quantile(v, [0.025, 0.1587, 0.5, 0.8413, 0.975])), "|")
