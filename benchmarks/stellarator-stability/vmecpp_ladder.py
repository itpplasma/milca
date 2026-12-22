"""Radial grid ladder shared by the scripts that run the vmecpp Python package."""
import numpy as np
import vmecpp


def run(inp, ns):
    """wout of the VmecInput inp on ns surfaces, reached over coarser grids."""
    ladder = [k for k in (25, 51, 99, 199) if k < ns] + [ns]
    inp.ns_array = np.array(ladder)
    inp.ftol_array = np.array([1e-12] * (len(ladder) - 1) + [1e-14])
    inp.niter_array = np.array([20000] * (len(ladder) - 1) + [60000])
    return vmecpp.run(inp, verbose=False).wout
