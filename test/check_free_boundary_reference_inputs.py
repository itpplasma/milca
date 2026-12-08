#!/usr/bin/env python3
"""The VMEC input of benchmarks/free-boundary-reference/reference.py holds its surface.

The surface carries the leading modes of the traced precise-QA flux surface,
among them the m = 0 sine modes that move the sections up and down by 0.14 m.
R = sum RBC(n,m) cos(m theta - n nfp phi), Z = sum ZBS(n,m) sin(m theta - n nfp phi)
of the written input must equal R, Z of the surface.
Usage: check_free_boundary_reference_inputs.py REFERENCE_PY WORKDIR
"""
import os
import re
import subprocess
import sys

import numpy as np

nfp = 2
# (m, n nfp, rc, zs) of the traced precise-QA surface, |coefficient| > 2 mm
modes = np.array([
    (0, 0, 1.0100, 0.0), (0, 2, 0.1601, -0.1368), (0, 4, 0.0138, -0.0129),
    (1, -4, 0.0059, 0.0057), (1, -2, 0.0355, 0.0333), (1, 0, 0.1712, 0.2140),
    (1, 2, -0.1026, 0.0780), (1, 4, -0.0203, 0.0190), (1, 6, -0.0028, 0.0027),
    (2, 0, -0.0062, -0.0039), (2, 2, 0.0257, -0.0168), (2, 4, 0.0117, -0.0110),
    (2, 6, 0.0026, -0.0026), (3, 2, -0.0038, 0.0016), (3, 4, -0.0039, 0.0038)])
xm, xn, rc, zs = modes.T
reference, work = sys.argv[1:3]
os.makedirs(work, exist_ok=True)
surface = os.path.join(work, 'surface.npz')
np.savez(surface, xm=xm, xn=xn, rc=rc, zs=zs, iota=0.4157)
subprocess.run([sys.executable, reference, 'inputs', surface, str(nfp), '0.02507', '8', '6',
                os.path.join(work, 'm8')], check=True)
text = open(os.path.join(work, 'm8', 'input.case')).read()
pattern = r'{}\((-?\d+),(\d+)\) = (\S+)'
rbc = [(int(n), int(m), float(v)) for n, m, v in re.findall(pattern.format('RBC'), text)]
zbs = [(int(n), int(m), float(v)) for n, m, v in re.findall(pattern.format('ZBS'), text)]

theta, phi = np.meshgrid(np.linspace(0, 2*np.pi, 64), np.linspace(0, 2*np.pi/nfp, 32))
angle = np.multiply.outer(theta, xm) - np.multiply.outer(phi, xn)
r, z = np.cos(angle) @ rc, np.sin(angle) @ zs
r_in = sum(v*np.cos(m*theta - n*nfp*phi) for n, m, v in rbc)
z_in = sum(v*np.sin(m*theta - n*nfp*phi) for n, m, v in zbs)
error = max(np.abs(r_in - r).max(), np.abs(z_in - z).max())
print(f'largest difference of the written boundary from the surface: {error:.2e} m')
if error > 1e-12:
    sys.exit('FAIL the VMEC input does not hold the surface')
print('PASS')
