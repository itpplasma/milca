"""Compare MILCA's Boozer chart with GVEC's on a VMEC wout state.

usage: python3 gvec_compare.py WOUT BOOZER_TXT

BOOZER_TXT as in boozer_compare.py (32 x 32 points of one period per
surface). GVEC (MIT, gitlab.mpcdf.mpg.de/gvec-group/gvec) converts the wout
state with gvec.scripts.convert_wout and evaluates its own Boozer transform
on the same (theta_B, zeta_B) grid. The converted GVEC state runs its
toroidal angle against phi, so GVEC is evaluated at (theta_B, -zeta_B).
Printed per surface: dB = max | |B|_MILCA - |B|_GVEC | / mean |B|, dphi =
max |phi_MILCA - phi_GVEC| [rad] and the spread of the Jacobian ratio over
its mean, GVEC's Boozer Jacobian being its logical one over
det d(theta_B, zeta_B)/d(theta, zeta). Exit status 1 when dB > 2e-3,
dphi > 2e-3 or the Jacobian spread > 5e-3.
"""
import sys
import tempfile
from pathlib import Path

import gvec
import numpy as np
from gvec.scripts.convert_wout import convert_vmec_wout


def main():
    wout, table = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
    data = np.loadtxt(table)
    surfaces = np.unique(np.round(data[:, 0], 12))
    with tempfile.TemporaryDirectory() as run:
        convert_vmec_wout(wout, Path(run))
        (statefile,) = Path(run).glob("*State*.dat")
        state = gvec.load_state(Path(run) / "parameter.ini", statefile)
        print("%6s %10s %10s %10s" % ("s", "dB", "dphi", "jac"))
        worst = 0.0
        for s in surfaces:
            rows = data[np.isclose(data[:, 0], s)]
            tb, zb = np.unique(rows[:, 1]), np.unique(rows[:, 2])
            ev = gvec.EvaluationsBoozer(rho=[np.sqrt(s)], theta_B=tb, zeta_B=-zb,
                                        state=state, radial_derivative=False)
            state.compute(ev, "mod_B", "Jac")
            # Table rows run theta_B fastest.
            bmod = ev.mod_B.isel(rad=0).transpose("tor", "pol").values.ravel()
            pos = ev.pos.isel(rad=0).transpose("tor", "pol", "xyz").values
            phi = np.arctan2(pos[..., 1], pos[..., 0]).ravel()
            def get(name):
                return ev[name].isel(rad=0).broadcast_like(ev.mod_B.isel(rad=0)) \
                    .transpose("tor", "pol").values.ravel()
            iota = float(ev.iota.isel(rad=0))
            det = (1 + get("dLA_dt") + iota * get("dNU_B_dt")) * (1 + get("dNU_B_dz")) \
                - (get("dLA_dz") + iota * get("dNU_B_dz")) * get("dNU_B_dt")
            jac = get("Jac") / det
            ratio = jac / rows[:, 4]
            db = np.max(np.abs(rows[:, 3] - bmod)) / np.mean(np.abs(bmod))
            dphi = np.max(np.abs(np.angle(np.exp(1j * (rows[:, 6] - phi)))))
            spread = (ratio.max() - ratio.min()) / abs(ratio.mean())
            print("%6.3f %10.2e %10.2e %10.2e" % (s, db, dphi, spread))
            worst = max(worst, db / 2e-3, dphi / 2e-3, spread / 5e-3)
        state.unbind()
    sys.exit(0 if worst <= 1 else 1)


if __name__ == "__main__":
    main()
