"""Shear-Alfven continuum of one Boozer equilibrium: MILCA, ALFVEX and STELLGAP.

Usage: MILCA_BUILD=<build> continuum_compare.py CASE.toml WORK_DIR
The case names the boozmn file, MILCA's .bc conversion of it, the harmonic
family, the mass density and a STELLGAP reference, used if present (.npz with s and
khz, rows labelled one cell outward as written by STELLGAP).
The files named in the case lie in WORK_DIR. Writes WORK_DIR/out_<case>/
{milca.txt, alfvex.npz, continuum.png, summary.json}.
"""
import json
import os
import subprocess
import sys
import tomllib
from pathlib import Path

import numpy as np

os.environ.setdefault("MPLBACKEND", "Agg")
import matplotlib.pyplot as plt  # noqa: E402

case_path = Path(sys.argv[1]).resolve()
case = tomllib.loads(case_path.read_text())
root = Path(sys.argv[2]).resolve()
out = root / f"out_{case_path.stem}"
out.mkdir(exist_ok=True)
milca_bin = Path(os.environ["MILCA_BUILD"]) / "alfven_continuum"

harmonics = np.array(case["harmonics"], dtype=int)
rho = float(case["density"])
parity = int(case.get("parity", 0))
boozmn = (root / case["boozmn"]).resolve()
bc = (root / case["bc"]).resolve()

# ALFVEX on the boozmn half-grid surfaces; MILCA on the same s.
import alfvex  # noqa: E402
import jax  # noqa: E402

geo = alfvex.read_boozmn(boozmn)
s = np.asarray(geo.s)
keep = (s > case.get("s_min", 0.0)) & (s < case.get("s_max", 1.0))
geo = geo.surfaces(np.flatnonzero(keep))
s = s[keep]
f_alfvex = np.asarray(jax.jit(lambda g: alfvex.continuum(g, harmonics, rho, case["ntheta"], case["nphi"],
                                                                   parity=parity or None))(geo)) / 1e3

inp = out / "milca.in"
with open(inp, "w") as fh:
    fh.write(f"{bc}\n{rho!r} {case['ntheta']} {case['nphi']} {parity}\n{len(harmonics)}\n")
    fh.writelines(f"{m} {n}\n" for m, n in harmonics)
    fh.write(f"{len(s)}\n" + "\n".join(repr(float(x)) for x in s) + "\n")
with open(out / "milca.txt", "w") as fh:
    subprocess.run([str(milca_bin), str(inp)], stdout=fh, check=True)
raw = np.loadtxt(out / "milca.txt")
f_milca = raw[:, 1].reshape(len(s), len(harmonics))
dom_m = raw[:, 2].reshape(len(s), len(harmonics)).astype(int)
np.savez(out / "alfvex.npz", s=s, khz=f_alfvex)


def rel(a, b):
    return np.linalg.norm(a - b, axis=1) / np.linalg.norm(b, axis=1)


summary = {"surfaces": int(len(s)), "harmonics": int(len(harmonics))}
err_ax = rel(f_milca, f_alfvex)
summary["milca_vs_alfvex"] = {"max": float(err_ax.max()), "mean": float(err_ax.mean())}

ref = None
if (root / case["stellgap"]).exists():
    ref = np.load(root / case["stellgap"])
    s_ref = ref["s" if "s" in ref else "sg_s"] - case.get("stellgap_shift", 0.0)
    khz_ref = ref["khz" if "khz" in ref else "sg_khz"]
    inside = (s > s_ref[0]) & (s < s_ref[-1])
    expected = np.stack([np.interp(s[inside], s_ref, col) for col in khz_ref.T], axis=1)
    err_sg = rel(f_milca[inside], expected)
    err_ax_sg = rel(f_alfvex[inside], expected)
    summary["milca_vs_stellgap"] = {"max": float(err_sg.max()), "mean": float(err_sg.mean())}
    summary["alfvex_vs_stellgap"] = {"max": float(err_ax_sg.max()), "mean": float(err_ax_sg.mean())}
(out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, indent=2))

fig, (ax, ex) = plt.subplots(2, 1, figsize=(7.5, 8), sharex=True, height_ratios=[3, 1.4])
r = np.sqrt(s)
if ref is not None:
    for col in khz_ref.T:
        ax.plot(np.sqrt(np.clip(s_ref, 0, None)), col, color="0.75", lw=3.0, zorder=1)
    ax.plot([], [], color="0.75", lw=3.0, label="STELLGAP")
mvals = np.unique(dom_m)
cmap = plt.get_cmap("viridis", len(mvals))
for i, mv in enumerate(mvals):
    sel = dom_m == mv
    ax.scatter(np.broadcast_to(r[:, None], f_milca.shape)[sel], f_milca[sel], s=4, color=cmap(i),
               zorder=3, label=f"MILCA, m = {mv}" if len(mvals) <= 14 else None)
for j in range(f_alfvex.shape[1]):
    ax.plot(r, f_alfvex[:, j], "k:", lw=0.8, zorder=4, label="ALFVEX" if j == 0 else None)
ax.set_ylim(0, case.get("f_max_khz", float(np.percentile(f_milca, 60))))
ax.set_ylabel("frequency f = ω/2π (kHz)")
ax.set_title(case["title"])
ax.legend(fontsize=7, ncol=3, loc="upper left")
ex.semilogy(r, err_ax, label="MILCA vs ALFVEX")
if ref is not None:
    ex.semilogy(r[inside], err_sg, label="MILCA vs STELLGAP")
    ex.semilogy(r[inside], err_ax_sg, "--", label="ALFVEX vs STELLGAP")
ex.set_xlabel("r/a = √s")
ex.set_ylabel("relative L2 difference\nof the branches")
ex.legend(fontsize=8)
ex.grid(alpha=0.3)
fig.tight_layout()
fig.savefig(out / "continuum.png", dpi=150)
