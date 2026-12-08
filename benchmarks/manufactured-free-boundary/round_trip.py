#!/usr/bin/env python3
"""Step 6: free-boundary round trip with the manufactured mgrid.

round_trip.py CASE SOURCE FIXED_WOUT OUT_DIR [LEVEL ...]
  CASE, SOURCE as for fixed_ladder.py; FIXED_WOUT the fixed-boundary output
  that defined Gamma; OUT_DIR holds mgrid.nc and boundary.npz and receives
  free/<start>-L<i>/.  LEVEL mpol:ntor:ns1,ns2,... (default ladder below).
Starts: 'true' (the input boundary Gamma) and 'pert' (minor radius scaled
by 1.05 and R00 shifted by +PERT_SHIFT m, default 5 mm).  For each run the
distance of the final boundary from Gamma is measured on 32 planes per
period x 256 theta, point to curve (Newton on Gamma's Fourier curve) in both
directions; printed are max and rms in mm.
"""
import json
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import netCDF4
import numpy as np

import cases
import fixed_ladder
import mfb

DEFAULT = ['6:4:16,31', '8:6:16,51', '10:8:16,51,101', '12:10:16,51,101,201']


def perturb(d, shift):
    d = json.loads(json.dumps(d))
    for e in d['rbc'] + d['zbs']:
        if e['m'] == 1 and e['n'] == 0:
            e['value'] *= 1.05
    for e in d['rbc']:
        if e['m'] == 0 and e['n'] == 0:
            e['value'] += shift
    return d


def distances(bm_true, path, nplanes=32, nt=256):
    g = mfb.read_wout(path)
    bm = mfb.boundary_modes(g)
    dmax, d2, n = 0.0, 0.0, 0
    t = 2*np.pi*np.arange(nt)/nt
    for phi in 2*np.pi/bm['nfp']*np.arange(nplanes)/nplanes:
        for a, b in ((bm, bm_true), (bm_true, bm)):
            x = mfb.surface(a, t, np.full(nt, phi))[0]
            d = mfb.point_curve_distance(b, phi, np.hypot(x[:, 0], x[:, 1]), x[:, 2])
            dmax, d2, n = max(dmax, d.max()), d2 + np.sum(d*d), n + nt
    return g, dmax*1e3, np.sqrt(d2/n)*1e3


def main():
    case, source, fixed, out = sys.argv[1:5]
    levels = sys.argv[5:] or DEFAULT
    shift = float(os.environ.get('PERT_SHIFT', '5e-3'))
    mgrid = os.path.abspath(os.path.join(out, 'mgrid.nc'))
    with netCDF4.Dataset(mgrid) as d:
        kp = int(d['kp'][...])
    gf = mfb.read_wout(fixed)
    bm_true = mfb.boundary_modes(gf)
    d0 = cases.base(case, source)
    d0.update(lfreeb=True, mgrid_file=mgrid, extcur=[1.0],
              raxis_c=list(gf['raxis_cc']), zaxis_s=list(gf['zaxis_cs']))
    starts = {'true': d0, 'pert': perturb(d0, shift)}
    jobs = []
    for name, d in starts.items():
        for i, lv in enumerate(levels):
            mp, nt, ns = lv.split(':')
            dd = cases.level(d, int(mp), int(nt), [int(v) for v in ns.split(',')], nzeta=kp)
            dd['return_outputs_even_if_not_converged'] = True
            dd['raxis_c'], dd['zaxis_s'] = dd['raxis_c'][:int(nt) + 1], dd['zaxis_s'][:int(nt) + 1]
            jobs.append((name, lv, dd, os.path.join(out, 'free', f'{name}-L{i}')))

    def run(job):
        t0 = time.time()
        try:
            p = fixed_ladder.run(job[2], job[3])
        except Exception as e:      # report and continue with the ladder
            return job, None, repr(e), time.time() - t0
        return job, p, None, time.time() - t0
    with ThreadPoolExecutor(int(os.environ.get('MFB_JOBS', '2'))) as ex:
        results = list(ex.map(run, jobs))
    _, d00, _ = distances(bm_true, fixed)
    print(f'fixed-boundary output against Gamma (distance check of the tool): max {d00:.1e} mm')
    print('start level                      fsqr     fsqz     fsql   ier  max[mm]   rms[mm]  wall[s]')
    for (name, lv, _, _), p, err, wall in results:
        if p is None:
            print(f'{name:5s} {lv:26s} failed: {err}')
            continue
        g, dmax, drms = distances(bm_true, p)
        print(f'{name:5s} {lv:26s} {g["fsqr"]:.1e}  {g["fsqz"]:.1e}  {g["fsql"]:.1e} '
              f'{int(g["ier_flag"]):3d}  {dmax:8.4f}  {drms:8.4f}  {wall:7.0f}', flush=True)


if __name__ == '__main__':
    main()
