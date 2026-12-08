#!/usr/bin/env python3
"""Step 1: fixed-boundary resolution ladder.

fixed_ladder.py CASE SOURCE OUT [LEVEL ...]
  CASE qa|cth, SOURCE the public namelist (qa) or the VMEC++ JSON (cth).
  LEVEL mpol:ntor:ns1,ns2,...  (default ladder below); coarse stages are
  converged to 1e-11, the last to fsq < 1e-13.
Runs VMEC++ fixed boundary at each level in OUT/L<i>/, then prints for each
pair of consecutive levels the largest change of the Cartesian boundary
field B on a 96 x 96-per-period (theta, phi) grid, relative to max |B|, and
the deviation of the output boundary from the input boundary.
"""
import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

import cases
import mfb

VMECPP = os.environ.get('VMECPP', os.path.expanduser(
    '~/wt/vmecpp/fade-20261207/build/vmec_standalone'))
DEFAULT = ['8:6:16,51,101', '10:8:16,51,101,201', '12:10:16,51,101,201,401']


def run(d, w, threads=8):
    os.makedirs(w, exist_ok=True)
    out = os.path.join(w, 'in.out.h5')
    if os.path.exists(out):
        return out
    json.dump(d, open(os.path.join(w, 'in.json'), 'w'), indent=1)
    env = dict(os.environ, OMP_NUM_THREADS=str(threads))
    with open(os.path.join(w, 'run.log'), 'w') as log:
        subprocess.run([VMECPP, 'in.json', str(threads)], cwd=w, env=env,
                       stdout=log, stderr=subprocess.STDOUT, check=True)
    return out


def boundary_b(path, nt=96, npp=96):
    g = mfb.read_wout(path)
    bm = mfb.boundary_modes(g)
    t = 2*np.pi*(np.arange(nt) + 0.5)/nt
    p = 2*np.pi/bm['nfp']*(np.arange(npp) + 0.5)/npp
    T, P = np.meshgrid(t, p, indexing='ij')
    return g, bm, mfb.boundary_field(bm, T, P)


def main():
    case, source, out = sys.argv[1:4]
    levels = sys.argv[4:] or DEFAULT
    d0 = cases.base(case, source)
    jobs = []
    for i, lv in enumerate(levels):
        mp, nt, ns = lv.split(':')
        jobs.append((cases.level(d0, int(mp), int(nt), [int(v) for v in ns.split(',')]),
                     os.path.join(out, f'L{i}')))
    with ThreadPoolExecutor(int(os.environ.get('MFB_JOBS', '2'))) as ex:
        paths = list(ex.map(lambda j: run(*j), jobs))
    prev = None
    rbc = {(e['m'], e['n']*d0['nfp']): e['value'] for e in d0['rbc']}
    zbs = {(e['m'], e['n']*d0['nfp']): e['value'] for e in d0['zbs']}
    for lv, p in zip(levels, paths):
        g, bm, B = boundary_b(p)
        dev = max(abs(rc - rbc.get((m, n), 0.0)) + abs(zs - zbs.get((m, n), 0.0))
                  for m, n, rc, zs in zip(bm['xm'], bm['xn'], bm['rc'], bm['zs']))
        line = (f'{lv:28s} fsq {g["fsqr"]:.1e} {g["fsqz"]:.1e} {g["fsql"]:.1e} '
                f'ier {int(g["ier_flag"])} boundary-dev {dev:.1e} '
                f'max|B| {np.abs(B).max():.6f} T')
        if prev is not None:
            dB = np.linalg.norm(B - prev, axis=-1)
            nB = np.linalg.norm(B, axis=-1)
            line += f' change max {dB.max()/nB.max():.2e} pointwise {(dB/nB).max():.2e}'
        print(line, flush=True)
        prev = B


if __name__ == '__main__':
    main()
