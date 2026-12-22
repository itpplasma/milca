"""VMEC deck -> wout (VMEC++) -> boozmn (booz_xform, all half surfaces) -> .bc (libneo).

Usage: make_boozer.py INPUT WORK_DIR MBOZ NBOZ [NS ...]
NS ... replaces the radial grid ladder of the deck.
LIBNEO_PYTHON points at libneo's python/ directory with booz_xform_to_bc,
LIBNEO_INTERPRETER at a Python that imports libneo with its compiled extension.
"""
import os
import subprocess
import sys
from multiprocessing import get_context
from pathlib import Path


def equilibrium(deck, wout, ladder):
    import numpy as np
    import vmecpp

    indata = vmecpp.VmecInput.from_file(deck)
    if ladder:
        indata.ns_array = np.array(ladder)
        indata.ftol_array = np.array([1e-10] * (len(ladder) - 1) + [1e-14])
        indata.niter_array = np.full(len(ladder), 20000)
    vmecpp.run(indata).wout.save(wout)


def main():
    deck, out = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
    mboz, nboz, *ladder = (int(a) for a in sys.argv[3:])
    out.mkdir(parents=True, exist_ok=True)
    name = deck.name.removeprefix("input.")
    wout, boozmn, bc = out / f"wout_{name}.nc", out / f"boozmn_{name}.nc", out / f"{name}.bc"
    if not wout.exists():
        # The macOS wheels of vmecpp and booz_xform carry two OpenMP runtimes,
        # which abort in one process.
        child = get_context("spawn").Process(target=equilibrium, args=(deck, wout, ladder))
        child.start()
        child.join()
        if child.exitcode != 0 or not wout.exists():
            sys.exit(f"vmecpp failed on {deck}")
    import booz_xform

    b = booz_xform.Booz_xform()
    b.read_wout(str(wout), True)  # flux=True: without it phi_b and phip_b stay zero
    b.mboz, b.nboz = mboz, nboz
    b.compute_surfs = list(range(b.ns_in))  # every half surface, the edge included
    b.run()
    b.write_boozmn(str(boozmn))
    subprocess.run([os.environ["LIBNEO_INTERPRETER"], "-c",
                    "import sys, libneo; libneo.__path__.insert(0, sys.argv[1]);"
                    "from libneo.booz_xform_to_bc import main; main(sys.argv[2:])",
                    os.path.join(os.environ["LIBNEO_PYTHON"], "libneo"), str(boozmn), str(bc)], check=True)
    print(wout, boozmn, bc)


if __name__ == "__main__":
    main()
