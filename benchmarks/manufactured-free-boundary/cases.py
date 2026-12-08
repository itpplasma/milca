"""VMEC++ inputs of the two benchmark configurations.

qa:  boundary of the precise quasi-axisymmetric stellarator of Landreman and
     Paul, PRL 128, 035001 (2022), read from the public VMEC input
     input.LandremanPaul2021_QA_lowres (reduced boundary resolution, m, |n|
     <= 5); profiles chosen here: p = 1e4 Pa (1 - s)^2, zero net current.
cth: a VMEC++ JSON input (boundary, profiles, phiedge, current) given by path.
"""
import json
import os
import re

TEMPLATE = dict(lasym=False, ntheta=0, nzeta=0, delt=0.7, tcon0=1.0,
                aphi=[1.0], nstep=200, gamma=0.0, spres_ped=1.0, bloat=1.0,
                lforbal=False, nvacskip=6)


def read_namelist_qa(path):
    txt = open(path).read()
    num = r'([-+0-9.eEdD]+)'
    nfp = int(re.search(r'NFP\s*=\s*' + num, txt).group(1))
    phiedge = float(re.search(r'PHIEDGE\s*=\s*' + num, txt).group(1))
    rbc, zbs = [], []
    for key, out in (('RBC', rbc), ('ZBS', zbs)):
        for n, m, v in re.findall(key + r'\(\s*(-?\d+)\s*,\s*(-?\d+)\s*\)\s*=\s*' + num, txt):
            v = float(v.replace('D', 'E').replace('d', 'e'))
            if v != 0.0:
                out.append(dict(n=int(n), m=int(m), value=v))
    return nfp, phiedge, rbc, zbs


def qa(path):
    nfp, phiedge, rbc, zbs = read_namelist_qa(path)
    d = dict(TEMPLATE, nfp=nfp, phiedge=phiedge, pmass_type='two_power',
             am=[1.0, 1.0, 2.0],
             pres_scale=float(os.environ.get('MFB_QA_PRES', '1.0e4')), ncurr=1,
             pcurr_type='two_power', ac=[1.0, 5.0, 10.0], curtor=0.0,
             raxis_c=[1.0], zaxis_s=[0.0], rbc=rbc, zbs=zbs)
    return d


def from_json(path):
    d = json.load(open(path))
    return d


def base(case, source):
    d = qa(source) if case == 'qa' else from_json(source)
    d.update(lfreeb=False, mgrid_file='NONE', extcur=[])
    return d


def level(d, mpol, ntor, ns, ftol=1e-13, niter=100000, nzeta=0):
    """Multigrid run: coarse stages to 1e-11, the finest to ftol."""
    d = dict(d, mpol=mpol, ntor=ntor, ns_array=list(ns),
             ftol_array=[1e-11]*(len(ns) - 1) + [ftol], niter_array=[niter]*len(ns),
             nzeta=nzeta, return_outputs_even_if_not_converged=False)
    return d
