"""VMEC input and DESC reference wout from a public DESC example.
Usage: python prep_desc.py H5 OUTDIR"""
import sys, pathlib
from desc.io import load
from desc.vmec import VMECIO
h5, out = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
eq = load(str(h5))
if hasattr(eq, "__len__"):
    eq = eq[-1]
out.mkdir(parents=True, exist_ok=True)
VMECIO.write_vmec_input(eq, str(out / f"input.{out.name}.desc"))
ref = out.parent.parent / "desc-ref" / out.name
ref.mkdir(parents=True, exist_ok=True)
VMECIO.save(eq, str(ref / "wout.nc"), surfs=129, verbose=0)
print(out.name, "L M N", eq.L, eq.M, eq.N, "sym", eq.sym, "iota" if eq.iota is not None else "current")
