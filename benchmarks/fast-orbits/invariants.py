"""Guiding centres at birth against the gyrating particles, for the ions that only one code loses without collisions (README.md).

Usage: invariants.py table WORK > invariants.csv, after the runs of wall-gyration-free of ascot5.py

Particles (Boris) and guiding centres (Runge-Kutta) are followed for 1e-4 s in splines of the G-EQDSK file without a part of
MILCA or ASCOT5. A centre hits the wall when its ring does. It starts with the place, the parallel velocity and the moment
m v_perp^2/(2 B) of first order, as in MILCA, then at the place with the exact canonical momentum, then also with the mean of the
moment over four gyrations of the particle.
"""
import re

import numpy as np
from scipy.interpolate import RectBivariateSpline

import ascot5
from ascot5 import MASS, QE, work

CASE, TIME, STEP, TURN = "wall-gyration-free", 1e-4, 1e-7, 60  # steps of a centre [s], per gyration of a particle
Q, UNIT, SHIFT = QE / MASS, np.eye(3), 1e-4
r, z, psi, F, _, PSI_AXIS, PSI_EDGE = ascot5.geqdsk(work / "tokamak.geqdsk")
FLUX = RectBivariateSpline(r, z, psi, kx=5, ky=5)
WALL = np.stack([[float(a) for a in re.search(rf"wall_{c} = (.*)", (work / "wall.nml").read_text())[1].strip(" ,").split(",")] for c in "rz"], 1)


def length(a):
    return np.sqrt((a * a).sum(1))


def field(x):
    radius = np.hypot(x[:, 0], x[:, 1])
    c, s = x[:, 0] / radius, x[:, 1] / radius
    br, bp, bz = -FLUX.ev(radius, x[:, 2], dy=1) / radius, F / radius, FLUX.ev(radius, x[:, 2], dx=1) / radius
    return np.stack([c * br - s * bp, s * br + c * bp, bz], 1)


DT = 2 * np.pi / (Q * length(field(np.array([[r[0], 0.0, 0.0]])))[0]) / TURN


def along(x):
    b = field(x)
    return b / length(b)[:, None]


def derivatives(x):
    """Curl of the unit vector along the field and gradient of its strength."""
    d = [(along(x + SHIFT * e) - along(x - SHIFT * e)) / (2 * SHIFT) for e in UNIT]
    curl = np.stack([d[1][:, 2] - d[2][:, 1], d[2][:, 0] - d[0][:, 2], d[0][:, 1] - d[1][:, 0]], 1)
    return curl, np.stack([(length(field(x + SHIFT * e)) - length(field(x - SHIFT * e))) / (2 * SHIFT) for e in UNIT], 1)


def clearance(x):
    """Distance to the convex polygon of the wall, positive inside."""
    radius, height = np.hypot(x[:, 0], x[:, 1]), x[:, 2]
    return np.min([((b - a)[0] * (height - a[1]) - (b - a)[1] * (radius - a[0])) / np.hypot(*(b - a)) for a, b in zip(WALL[:-1], WALL[1:])], 0)


def centre(x, v):
    b = field(x)
    place = x + np.cross(v, b) / Q / (b * b).sum(1)[:, None]
    b = field(place)
    u = (v * b).sum(1) / length(b)
    return place, u, (length(v)**2 - u**2) / 2 / length(b)


def rate(x, u, moment):
    b = field(x)
    unit = b / length(b)[:, None]
    curl, slope = derivatives(x)
    star = b + u[:, None] / Q * curl
    part = (unit * star).sum(1)
    return (u[:, None] * star + moment[:, None] / Q * np.cross(unit, slope)) / part[:, None], -moment * (star * slope).sum(1) / part


def ring(x, moment):
    """Clearance of the ring of gyration."""
    b = field(x)
    unit = b / length(b)[:, None]
    one = np.cross(unit, UNIT[2])
    one /= length(one)[:, None]
    two, size = np.cross(unit, one), np.sqrt(2 * moment / length(b))[:, None] / Q
    return np.min([clearance(x + size * (np.cos(a) * one + np.sin(a) * two)) for a in np.arange(32) * np.pi / 16], 0)


def follow_centre(x, u, moment):
    least = ring(x, moment)
    for _ in range(round(TIME / STEP)):
        x1, u1 = rate(x, u, moment)
        x2, u2 = rate(x + STEP / 2 * x1, u + STEP / 2 * u1, moment)
        x3, u3 = rate(x + STEP / 2 * x2, u + STEP / 2 * u2, moment)
        x4, u4 = rate(x + STEP * x3, u + STEP * u3, moment)
        x, u = x + STEP / 6 * (x1 + 2 * x2 + 2 * x3 + x4), u + STEP / 6 * (u1 + 2 * u2 + 2 * u3 + u4)
        least = np.minimum(least, ring(x, moment))
    return least


def follow_particle(x, v, steps, moments=False):
    """Least clearance, or the moment after every step."""
    x = x + v * DT / 2
    least, found = clearance(x), []
    for _ in range(steps):
        b = field(x)
        t = np.tan(Q * length(b) * DT / 2)[:, None] * b / length(b)[:, None]
        new = v + np.cross(v + np.cross(v, t), 2 * t / (1 + (t * t).sum(1))[:, None])
        if moments:
            middle = (v + new) / 2
            found.append(centre(x, middle * (length(v) / length(middle))[:, None])[2])
        v, x = new, x + new * DT
        least = np.minimum(least, clearance(x))
    return np.array(found) if moments else least


def moved(x, sign, moment, energy, momentum):
    """Centre on the surface that has the canonical momentum, by Newton steps along the gradient of the flux."""
    for _ in range(30):
        b = field(x)
        u = sign * np.sqrt(np.maximum(2 * (energy - moment * length(b)), 0))
        radius = np.hypot(x[:, 0], x[:, 1])
        left = momentum - FLUX.ev(radius, x[:, 2]) - u / Q * (x[:, 0] * b[:, 1] - x[:, 1] * b[:, 0]) / length(b)
        steep = FLUX.ev(radius, x[:, 2], dx=1)
        g = np.stack([steep * x[:, 0] / radius, steep * x[:, 1] / radius, FLUX.ev(radius, x[:, 2], dy=1)], 1)
        x = x + (left / (g * g).sum(1))[:, None] * g
    return x, u, moment


births = ascot5.read_births(CASE)
own = np.genfromtxt(work / f"{CASE}-ends.csv", delimiter=",", names=True)
kind = ascot5.ends(work / f"{CASE}.h5", len(births))[0]
only, other = (kind == 3) & (own["kind"] == 1), (kind != 3) & (own["kind"] == 3)
near = ~only & ~other & (own["time_s"] > 1e-5) & (abs(own["pitch"] - np.median(own["pitch"][only])) < 0.05)
near[np.cumsum(near) % 40 > 0] = False  # every 40th of those with a pitch like theirs
print("ions,start,number,particles_on_the_wall,centres_on_the_wall,other_fate,moment_over_mean,momentum_error_of_flux")
for name, chosen in (("lost in ASCOT5 only", only), ("lost in MILCA only", other), ("the same fate in both", near)):
    x, v = births[chosen, :3], births[chosen, 3:6]
    place, u, moment = centre(x, v)
    momentum = FLUX.ev(np.hypot(x[:, 0], x[:, 1]), x[:, 2]) + (x[:, 0] * v[:, 1] - x[:, 1] * v[:, 0]) / Q
    b = field(place)
    error = FLUX.ev(np.hypot(place[:, 0], place[:, 1]), place[:, 2]) + u / Q * (place[:, 0] * b[:, 1] - place[:, 1] * b[:, 0]) / length(b) - momentum
    turns = np.rint(4 * 2 * np.pi / (Q * length(b) * DT)).astype(int)
    mean = np.array([a[:n].mean() for a, n in zip(follow_particle(x, v, turns.max(), True).T, turns)])
    hit = follow_particle(x, v, round(TIME / DT)) < 0
    energy = length(v)**2 / 2
    for start, values in (("first order", (place, u, moment)), ("exact momentum", moved(place, np.sign(u), moment, energy, momentum)),
                          ("exact momentum and mean moment", moved(place, np.sign(u), mean, energy, momentum))):
        found = follow_centre(*values) < 0
        print(name, start, chosen.sum(), hit.sum(), found.sum(), (found != hit).sum(), f"{(moment / mean).mean():.5f}", f"{(error / abs(PSI_EDGE - PSI_AXIS)).mean():.2e}", sep=",", flush=True)
