"""milca.keys with the start axis raxis_cc, zaxis_cs of a VMEC wout.
Usage: python axis_keys.py WOUT DECKDIR"""
import sys, netCDF4, numpy as np
with netCDF4.Dataset(sys.argv[1]) as f:
    rc = np.array(f["raxis_cc"][:]); zs = np.array(f["zaxis_cs"][:])
keys = ", ".join([f"raxis_cc({n}) = {v:.15e}" for n, v in enumerate(rc)] + [f"zaxis_cs({n}) = {v:.15e}" for n, v in enumerate(zs)])
open(sys.argv[2] + "/milca.keys", "w").write(keys + ",")
print(keys)
