"""ITPA-EP TAE (Koenies et al. 2018) in the reduced AE3D weak form: MILCA's alfven_global
against ALFVEX on the same VMEC++/booz_xform equilibrium, with MILCA's continuum,
the radial convergence of the TAE frequency and the m = 10, 11 harmonics of the mode.
Usage: MILCA_BUILD=<build> itpa_global.py WORK_DIR   (WORK_DIR from make_boozer.py)
"""
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

os.environ.setdefault("MPLBACKEND", "Agg")
import matplotlib.pyplot as plt  # noqa: E402
import alfvex  # noqa: E402

here = Path(sys.argv[1]).resolve()
build = Path(os.environ["MILCA_BUILD"])
out = here / "out_itpa"
out.mkdir(exist_ok=True)
bc, boozmn = here / "ITPA_Konies2018.bc", here / "boozmn_ITPA_Konies2018.nc"
rho, n_tor, mset = 2e19 * 1.00727647 * 1.66053906660e-27, 6, list(range(5, 17))
s_in, s_out = 0.0025, 0.9975
twopi = 2 * np.pi


def milca_global(nel, order, target_khz, nev, profiles=None):
    inp = out / f"in_{nel}_{order}"
    inp.write_text(f"{bc}\n{rho!r} 64 1\n{nel} {order} {s_in} {s_out}\n{len(mset)}\n"
                   + "".join(f"{m} {n_tor}\n" for m in mset) + f"{target_khz} {nev}\n")
    args = [str(build / "alfven_global"), str(inp)] + ([str(profiles)] if profiles else [])
    res = subprocess.run(args, check=True, capture_output=True, text=True).stdout.split("\n")
    return np.array([[float(x) for x in line.split()] for line in res if line.strip()])


# Continuum (MILCA) on 200 surfaces.
s = np.linspace(0.005, 0.995, 200)
inp = out / "continuum.in"
inp.write_text(f"{bc}\n{rho!r} 64 1 0\n{len(mset)}\n" + "".join(f"{m} {n_tor}\n" for m in mset)
               + f"{len(s)}\n" + "\n".join(repr(float(x)) for x in s) + "\n")
cont = np.array([[float(x) for x in line.split()] for line in subprocess.run(
    [str(build / "alfven_continuum"), str(inp)], check=True, capture_output=True, text=True).stdout.splitlines()])
f_cont = cont[:, 1].reshape(len(s), len(mset))

# TAE convergence in the radial elements.
ladder = {1: [25, 50, 100, 200, 400], 2: [12, 25, 50, 100, 200], 3: [12, 25, 50, 100]}
conv = {p: [float(milca_global(nel, p, 65.7, 1)[0, 0]) for nel in nels] for p, nels in ladder.items()}
best = milca_global(200, 3, 65.7, 1, out / "tae_profile.txt")
f_milca = float(best[0, 0])
prof = np.loadtxt(out / "tae_profile.txt")

geo = alfvex.read_boozmn(boozmn)
h = np.array([[m, n_tor] for m in mset], float)
e = alfvex.eigenmodes(geo, h, rho, target_hz=65.7e3, count=1, parity="single", ntheta=64, nzeta=4)
f_alfvex = float(np.asarray(e.frequencies_hz)[0]) / 1e3
x = np.abs(np.asarray(e.structures))[0]  # (surfaces, harmonics)
s_ax = np.asarray(geo.s)

summary = {"milca_tae_khz": f_milca, "alfvex_tae_khz": f_alfvex,
           "relative_difference": abs(f_milca - f_alfvex) / f_alfvex,
           "milca_omega_rad_s": twopi * 1e3 * f_milca,
           "published_mhd_band_rad_s": [3.9e5, 4.4e5],
           "convergence_khz": {str(p): dict(zip(map(str, ladder[p]), v)) for p, v in conv.items()}}
(out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, indent=2))

fig, ax = plt.subplots(1, 3, figsize=(15, 4.8))
r = np.sqrt(s)
for j in range(f_cont.shape[1]):
    ax[0].plot(r, f_cont[:, j], "k.", ms=1.5)
amp = prof[:, 2:]
peak = amp.max(axis=1)
on = peak > 0.1 * peak.max()
ax[0].hlines(f_milca, np.sqrt(prof[on, 1]).min(), np.sqrt(prof[on, 1]).max(), color="C3", lw=3,
             label=f"MILCA TAE {f_milca:.3f} kHz")
ax[0].axhline(f_alfvex, color="C0", ls=":", label=f"ALFVEX TAE {f_alfvex:.3f} kHz")
ax[0].axhspan(3.9e5 / twopi / 1e3, 4.4e5 / twopi / 1e3, color="0.9", zorder=0,
              label="published MHD codes (Könies 2018)")
ax[0].set_ylim(0, 150)
ax[0].set_xlabel("r/a = √s")
ax[0].set_ylabel("f (kHz)")
ax[0].set_title("ITPA TAE, n = 6: continuum and gap mode")
ax[0].legend(fontsize=8, loc="upper right")
for p, nels in ladder.items():
    ax[1].loglog(np.array(nels, float), np.abs(np.array(conv[p]) - f_milca) / f_milca + 1e-16, "o-", label=f"MILCA order {p}")
ax[1].axhline(abs(f_alfvex - f_milca) / f_milca, color="C0", ls=":", label="ALFVEX (200 linear elements)")
ax[1].set_xlabel("radial elements")
ax[1].xaxis.set_major_formatter(plt.ScalarFormatter())
ax[1].xaxis.set_minor_formatter(plt.NullFormatter())
ax[1].set_ylabel("|f - f(200 cubic)| / f")
ax[1].set_title("TAE frequency convergence")
ax[1].legend(fontsize=8)
ax[1].grid(alpha=0.3, which="both")
scale_m = amp.max()
xa = x / x.max()
for m in (10, 11):
    j = mset.index(m)
    ax[2].plot(np.sqrt(prof[:, 1]), amp[:, j] / scale_m, lw=2, label=f"MILCA m = {m}")
    ax[2].plot(np.sqrt(s_ax), xa[:, j] * amp[:, mset.index(10)].max() / scale_m / xa[:, mset.index(10)].max(),
               "k:", label="ALFVEX" if m == 10 else None)
ax[2].set_xlabel("r/a = √s")
ax[2].set_ylabel("|φ_m| (normalized)")
ax[2].set_title("TAE harmonics")
ax[2].legend(fontsize=8)
fig.tight_layout()
fig.savefig(out / "itpa_tae.png", dpi=150)
