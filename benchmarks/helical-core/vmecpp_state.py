"""The same plasma with VMEC++ (https://github.com/proximafusion/vmecpp, MIT).

python vmecpp_state.py SURFACES M N    N = 0 gives the axisymmetric state
"""
import sys

import numpy as np
import vmecpp

surfaces, m, n = map(int, sys.argv[1:4])
deck = vmecpp.VmecInput(mpol=m, ntor=n)
deck.nfp = 1
deck.nzeta = 2*n + 6 if n else 0
deck.ns_array, deck.ftol_array, deck.niter_array = np.array([surfaces]), np.array([1e-13]), np.array([40000])
deck.phiedge, deck.ncurr, deck.gamma, deck.delt = 0.43, 0, 0, 0.7
deck.pmass_type = deck.piota_type = "power_series"
deck.am, deck.ai = np.array([8000.0, -8000.0]), np.array([0.9, 0.2, 0, 0, 0, 0, -0.8])
deck.rbc, deck.zbs = np.zeros((m, 2*n + 1)), np.zeros((m, 2*n + 1))
deck.rbc[0:3, n] = 0.8, 0.2, 0.06
deck.zbs[1, n] = 0.48
deck.raxis_c, deck.zaxis_s = np.zeros(n + 1), np.zeros(n + 1)
deck.raxis_c[0] = 0.85
if n:
    deck.raxis_c[1], deck.zaxis_s[1] = -0.08, 0.10  # start of Cooper et al.
state = vmecpp.run(deck).wout
print("R", np.asarray(state.raxis_cc)[:2], "Z", np.asarray(state.zaxis_cs)[:2], "W", state.wb - state.wp)
