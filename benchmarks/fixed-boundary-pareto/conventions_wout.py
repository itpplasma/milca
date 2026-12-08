"""VMEC++ wout of a deck for conventions only (boundary orientation, flux and
iota signs, axis guess of DESC and GVEC) when no VMEC++ ladder run of the
deck converged: a short run at the deck's MPOL, NTOR whose interior is not
used.

Usage: python conventions_wout.py DECK WOUT"""
import sys

import numpy as np
import vmecpp

vin = vmecpp.VmecInput.from_file(sys.argv[1])
vin.ns_array = np.array([16])
vin.ftol_array = np.array([1e-30])
vin.niter_array = np.array([300])
vin.return_outputs_even_if_not_converged = True
vmecpp.run(vin, max_threads=8, verbose=False).wout.save(sys.argv[2])
