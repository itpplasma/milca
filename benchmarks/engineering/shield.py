"""Breeding, heating and fast neutrons behind a blanket and a shield, with OpenMC.

Infinite cylinder: uniform D-T source of radius 2 m, first wall at 2.2 m, blanket, shield with
vacuum vessel, winding pack. Every result is per 14.08 MeV neutron that reaches the first wall
without a collision, so that the wall load of any plasma multiplies it.

python shield.py CROSS_SECTIONS OUTPUT.csv BLANKET SHIELD [particles per batch [batches [cm cm]]]
python shield.py CROSS_SECTIONS OUTPUT.csv torus [particles per batch [batches]]
python shield.py CROSS_SECTIONS OUTPUT.csv first BLANKET [particles per batch [batches]]

"first" ends every neutron that comes back through the first wall: breeding without the other side of the chamber.

The torus (R = 9 m, a = 2.9 m, elongation 1.65) has a blanket of 0.5 and 0.8 m and a divertor without breeding at
the bottom. Nothing is fitted to it: it tests the product of coverage and breeding of the cylinder.
"""
import csv
import itertools
import math
import os
import sys
import tempfile

import numpy as np
import openmc

RW, ENERGY = 220.0, 14.08  # cm, MeV
BLANKET = [20, 35, 50, 70, 90, 120]  # cm
SHIELD = [15, 30, 45, 60, 80]  # cm
PACK = 60.0  # cm of winding pack behind the shield
FAST = 0.1e6  # eV
# Estimated e-folding lengths [cm] for the weight windows
LENGTH = {'lead_lithium': 22, 'ceramic': 15, 'flibe': 13, 'steel_water': 9, 'carbide_water': 7, 'titanium_hydride': 8, 'pack': 12}

# Density [g/cm^3] and atoms, lithium enrichment in atom per cent of Li6
STEEL = (7.8, {'Fe': 0.89, 'Cr': 0.095, 'W': 0.0033, 'Mn': 0.005, 'V': 0.0025, 'C': 0.005})
AUSTENITIC = (7.9, {'Fe': 0.655, 'Cr': 0.185, 'Ni': 0.115, 'Mo': 0.015, 'Mn': 0.018, 'Si': 0.01, 'C': 0.001})
WATER = (0.9, {'H': 2, 'O': 1})
HELIUM = (0.006, {'He4': 1})
MIX = {
    # Homogenised blankets, shares of volume
    'lead_lithium': [('PbLi', 0.80), (STEEL, 0.12), (HELIUM, 0.08)],
    'ceramic': [('ceramic', 0.13), ('beryllide', 0.48), (STEEL, 0.13), (HELIUM, 0.26)],
    'flibe': [('flibe', 0.97), (STEEL, 0.03)],
    # Shield with vacuum vessel
    'steel_water': [(AUSTENITIC, 0.60), (WATER, 0.40)],
    'carbide_water': [((15.6, {'W': 1, 'C': 1}), 0.75), (AUSTENITIC, 0.10), (WATER, 0.15)],
    'titanium_hydride': [((3.75, {'Ti': 1, 'H': 2}), 0.90), (AUSTENITIC, 0.10)],
    # Winding pack with steel, copper, Nb3Sn, epoxy and glass, helium
    'pack': [(AUSTENITIC, 0.50), ((8.96, {'Cu': 1}), 0.20), ((8.9, {'Nb': 3, 'Sn': 1}), 0.06),
             ((1.8, {'H': 1.2, 'C': 1.0, 'O': 0.6, 'Si': 0.25}), 0.14), ((0.14, {'He4': 1}), 0.10)],
    'wall': [(STEEL, 0.7), (HELIUM, 0.3)],
}


def single(what):
    if what == 'PbLi':
        d, atoms, rich = 9.7, {'Pb': 0.843, 'Li': 0.157}, 90
    elif what == 'ceramic':  # Li4SiO4 pebbles, packing 0.64
        d, atoms, rich = 2.4*0.64, {'Li': 4, 'Si': 1, 'O': 4}, 60
    elif what == 'beryllide':  # Be12Ti
        d, atoms, rich = 2.26*0.9, {'Be': 12, 'Ti': 1}, None
    elif what == 'flibe':
        d, atoms, rich = 1.94, {'Li': 2, 'Be': 1, 'F': 4}, 90
    else:
        (d, atoms), rich = what, None
    m = openmc.Material()
    for name, share in atoms.items():
        if name == 'Li':
            m.add_element(name, share, enrichment=rich, enrichment_target='Li6', enrichment_type='ao')
        elif name == 'He4':
            m.add_nuclide(name, share)
        elif name == 'C':
            m.add_nuclide('C12', share)
        elif name == 'O':
            m.add_nuclide('O16', share)
        elif name == 'H':
            m.add_nuclide('H1', share)
        elif name == 'W':
            for n, a in (('W182', .2662), ('W183', .1431), ('W184', .3064), ('W186', .2843)):
                m.add_nuclide(n, share*a)
        elif name == 'V':
            m.add_nuclide('V51', share)
        else:
            m.add_element(name, share)
    m.set_density('g/cm3', d)
    return m


def mixture(name):
    parts = MIX[name]
    return openmc.Material.mix_materials([single(p[0]) for p in parts], [p[1] for p in parts], 'vo', name=name)


def cylinder(blanket, shield, tb, ts, particles, batches, xs):
    """Results of one cylinder with their standard deviations."""
    layers = [('wall', 2.5), (blanket, tb), (shield, ts), ('pack', 1.0), ('pack', 4.0), ('pack', PACK - 5)]
    bottom, top = openmc.ZPlane(-50, boundary_type='reflective'), openmc.ZPlane(50, boundary_type='reflective')
    used = {n: mixture(n) for n in {la[0] for la in layers}}
    inner = openmc.ZCylinder(r=RW)
    cells, r = [openmc.Cell(region=-inner & +bottom & -top)], RW
    radii = [0.0, RW]
    for i, (name, t) in enumerate(layers):
        r += t
        outer = openmc.ZCylinder(r=r, boundary_type='vacuum' if i == len(layers) - 1 else 'transmission')
        cells.append(openmc.Cell(fill=used[name], region=+inner & -outer & +bottom & -top))
        inner = outer
        n = max(1, round(t/4))
        radii += [r - t + t*(k + 1)/n for k in range(n)]
    s = openmc.Settings(run_mode='fixed source', particles=particles, batches=batches, photon_transport=True)
    s.cutoff = {'energy_photon': 1e4}
    s.source = openmc.IndependentSource(
        space=openmc.stats.CylindricalIndependent(openmc.stats.PowerLaw(0, 200, 1), openmc.stats.Uniform(0, 6.283185307),
                                                  openmc.stats.Uniform(-50, 50)),
        angle=openmc.stats.Isotropic(), energy=openmc.stats.Discrete([ENERGY*1e6], [1.0]))
    mesh = openmc.CylindricalMesh(r_grid=radii, z_grid=[-50, 50], phi_grid=[0, 6.283185307179586])
    tallies = []

    def tally(name, cell, score, *more):
        t = openmc.Tally(name=name)
        t.filters = [openmc.CellFilter(cell), *more]
        t.scores = [score]
        tallies.append(t)
    tally('tritium', cells[2], 'H3-production')
    for name, cell in (('wall', cells[1]), ('blanket', cells[2]), ('shield', cells[3])):
        tally('heat_' + name, cell, 'heating')
    tally('heat_front', cells[4:6], 'heating')
    tally('heat_pack', cells[4:], 'heating')
    tally('fast', cells[4], 'flux', openmc.ParticleFilter(['neutron']), openmc.EnergyFilter([FAST, 20e6]))
    model = openmc.Model(openmc.Geometry(cells), openmc.Materials(used.values()), s, openmc.Tallies(tallies))
    model.materials.cross_sections = xs
    here = os.getcwd()
    with tempfile.TemporaryDirectory(dir=here) as work:
        # Weight windows that fall as the expected flux, so that equally many particles are followed
        # at every depth. They change the statistical error, not the expectation.
        depth, last = [0.0], 0.0
        for r0, r1 in zip(radii[1:-1], radii[2:]):
            mid = 0.5*(r0 + r1) - RW - 2.5
            last = max(mid, 0)/LENGTH[blanket] if mid < tb else tb/LENGTH[blanket] + min(mid - tb, ts)/LENGTH[shield] \
                + max(mid - tb - ts, 0)/LENGTH['pack']
            depth.append(last)
        s.weight_windows = [openmc.WeightWindows(mesh, [[[share*math.exp(-d)]] for d in depth], upper_bound_ratio=5.0,
                                                 survival_ratio=3.0, max_split=10, particle_type=p)
                            for p, share in (('neutron', 0.3), ('photon', 0.1))]
        s.weight_window_checkpoints = {'collision': True, 'surface': True}
        s.max_history_splits = 1000
        out = model.run(cwd=work, output=False)
        with openmc.StatePoint(out) as sp:
            res = {t.name: (sp.get_tally(name=t.name).mean.sum(), (sp.get_tally(name=t.name).std_dev**2).sum()**0.5)
                   for t in tallies}
    # Heating in MeV per neutron, fast flux from track length [cm] to neutrons per cm^2 and per cm^2 of the wall
    area = 2*3.141592653589793*RW*100
    front = RW + 2.5 + tb + ts
    scale = {'fast': area/(3.141592653589793*((front + 1)**2 - front**2)*100)}
    row = {'blanket': blanket, 'shield': shield, 'blanket_cm': tb, 'shield_cm': ts}
    for name, (m, e) in res.items():
        f = scale.get(name, 1.0 if name == 'tritium' else 1e-6)
        row[name], row[name + '_error'] = m*f, e*f
    return row



def first(blanket, tb, particles, batches, xs, ts=30):
    """Breeding of the cylinder by neutrons that do not return to the chamber."""
    rng = np.random.default_rng(1)
    n = 200000
    r, mu, phi = 200*np.sqrt(rng.random(n)), rng.uniform(-1, 1, n), rng.uniform(0, 2*math.pi, n)
    # Straight flight from the plasma to the wall
    u, v = np.cos(phi), np.sin(phi)
    t = -r*u + np.sqrt((r*u)**2 + (RW + 1e-4)**2 - r**2)
    sine = np.sqrt(1 - mu**2)
    births = [openmc.SourceParticle(r=(r[i] + t[i]*u[i], t[i]*v[i], 0.0), u=(sine[i]*u[i], sine[i]*v[i], mu[i]), E=ENERGY*1e6)
              for i in range(n)]
    layers = [('wall', 2.5), (blanket, tb), ('steel_water', ts)]
    used = {name: mixture(name) for name, _ in layers}
    bottom, top = openmc.ZPlane(-50, boundary_type='reflective'), openmc.ZPlane(50, boundary_type='reflective')
    inner, r0, cells = openmc.ZCylinder(r=RW, boundary_type='vacuum'), RW, []
    for i, (name, thick) in enumerate(layers):
        r0 += thick
        outer = openmc.ZCylinder(r=r0, boundary_type='vacuum' if i == 2 else 'transmission')
        cells.append(openmc.Cell(fill=used[name], region=+inner & -outer & +bottom & -top))
        inner = outer
    tritium = openmc.Tally(name='tritium')
    tritium.filters, tritium.scores = [openmc.CellFilter(cells[1])], ['H3-production']
    with tempfile.TemporaryDirectory(dir=os.getcwd()) as work:
        openmc.write_source_file(births, os.path.join(work, 'births.h5'))
        s = openmc.Settings(run_mode='fixed source', particles=particles, batches=batches)
        s.source = openmc.FileSource(os.path.join(work, 'births.h5'))
        model = openmc.Model(openmc.Geometry(cells), openmc.Materials(used.values()), s, openmc.Tallies([tritium]))
        model.materials.cross_sections = xs
        with openmc.StatePoint(model.run(cwd=work, output=False)) as sp:
            t = sp.get_tally(name='tritium')
            return {'blanket': blanket, 'blanket_cm': tb, 'tritium': t.mean.sum(), 'tritium_error': t.std_dev.sum()}


def torus(blanket, tb, gap, particles, batches, xs):
    """Breeding of an elliptic torus whose blanket is missing below the height z = -gap*b."""
    major, a, b = 900.0, 290.0, 290.0*1.65
    wall, shield = a + 15, 'steel_water'

    def surface(grow, **kw):
        return openmc.ZTorus(a=major, b=b + 15 + grow, c=wall + grow, **kw)
    plasma = openmc.ZTorus(a=major, b=b, c=a)
    s0, s1, s2, s3 = surface(0), surface(2.5), surface(2.5 + tb), surface(32.5 + tb, boundary_type='vacuum')
    cut = openmc.ZPlane(-gap*b)
    fill = {n: mixture(n) for n in ('wall', blanket, shield)}
    core = openmc.Cell(region=-plasma)
    breeder = openmc.Cell(fill=fill[blanket], region=+s1 & -s2 & +cut)
    front = openmc.Cell(fill=fill['wall'], region=+s0 & -s1)
    cells = [core, openmc.Cell(region=+plasma & -s0), front, breeder,
             openmc.Cell(fill=fill[shield], region=+s1 & -s2 & -cut), openmc.Cell(fill=fill[shield], region=+s2 & -s3)]
    s = openmc.Settings(run_mode='fixed source', particles=particles, batches=batches)
    s.source = openmc.IndependentSource(
        space=openmc.stats.CylindricalIndependent(openmc.stats.PowerLaw(major - a, major + a, 1),
                                                  openmc.stats.Uniform(0, 2*math.pi), openmc.stats.Uniform(-b, b)),
        angle=openmc.stats.Isotropic(), energy=openmc.stats.Discrete([ENERGY*1e6], [1.0]), constraints={'domains': [core]})
    tritium = openmc.Tally(name='tritium')
    tritium.filters, tritium.scores = [openmc.CellFilter(breeder)], ['H3-production']
    model = openmc.Model(openmc.Geometry(cells), openmc.Materials(fill.values()), s, openmc.Tallies([tritium]))
    model.materials.cross_sections = xs
    with tempfile.TemporaryDirectory(dir=os.getcwd()) as work:
        with openmc.StatePoint(model.run(cwd=work, output=False)) as sp:
            t = sp.get_tally(name='tritium')
            return {'blanket': blanket, 'blanket_cm': tb, 'gap': gap, 'tritium': t.mean.sum(), 'tritium_error': t.std_dev.sum()}


def torus_coverage(gap, n=2000000):
    """Share of the neutrons of torus() that first meet the wall above the cut, by straight flights."""
    rng = np.random.default_rng(1)
    major, a, b = 900.0, 290.0, 290.0*1.65
    x = np.empty((0, 3))
    while len(x) < n:
        r, z = np.sqrt(rng.uniform((major - a)**2, (major + a)**2, n)), rng.uniform(-b, b, n)
        keep = ((r - major)/a)**2 + (z/b)**2 < 1
        x = np.vstack([x, np.column_stack([r, 0*r, z])[keep]])
    x = x[:n]
    mu, phi = rng.uniform(-1, 1, n), rng.uniform(0, 2*np.pi, n)
    d = np.column_stack([np.sqrt(1 - mu**2)*np.cos(phi), np.sqrt(1 - mu**2)*np.sin(phi), mu])

    def outside(t):
        p = x + t[:, None]*d
        return ((np.hypot(p[:, 0], p[:, 1]) - major)/(a + 15))**2 + (p[:, 2]/(b + 15))**2 > 1
    t, step, live = np.zeros(n), 4.0, np.ones(n, bool)
    while live.any():
        t[live] += step
        live &= ~outside(t)
    low, high = t - step, t.copy()
    for _ in range(20):
        mid = 0.5*(low + high)
        out = outside(mid)
        high, low = np.where(out, mid, high), np.where(out, low, mid)
    return float(np.mean(x[:, 2] + high*d[:, 2] > -gap*b))


if __name__ == '__main__':
    xs, out, *names = os.path.abspath(sys.argv[1]), sys.argv[2], *[a for a in sys.argv[3:] if not a[0].isdigit()]
    numbers = [float(a) for a in sys.argv[3:] if a[0].isdigit()]
    particles, batches = int(numbers[0]) if numbers else 25000, int(numbers[1]) if len(numbers) > 1 else 20
    if names == ['torus']:
        rows = ({**torus(blanket, tb, gap, particles, batches, xs), 'coverage': torus_coverage(gap)}
                for blanket in ('lead_lithium', 'ceramic', 'flibe') for tb in (50, 80) for gap in (0.7, 2.0))
    elif names[0] == 'first':
        rows = (first(names[1], tb, particles, batches, xs) for tb in BLANKET)
    else:
        points = [tuple(numbers[2:4])] if len(numbers) > 3 else itertools.product(BLANKET, SHIELD)
        rows = (cylinder(*names, tb, ts, particles, batches, xs) for tb, ts in points)
    with open(out, 'w', newline='') as f:
        writer = None
        for row in rows:
            row = {k: v if isinstance(v, str) else f'{v:.5g}' for k, v in row.items()}
            if writer is None:
                writer = csv.DictWriter(f, row, lineterminator='\n')
                writer.writeheader()
            writer.writerow(row)
            f.flush()
