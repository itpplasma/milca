"""W7-X (VMEC++ example deck, beta 4 %), n = 1 family: three gap modes of MILCA's alfven_global against ALFVEX.

MILCA puts phi = 0 at the last surface of the file (s = 0.9948), ALFVEX at s = 1. MILCA's frequencies are extrapolated to
s_out = 1 (quadratic in s_out over four values), ALFVEX's to zero radial spacing (Richardson, all and every second surface).
Usage: MILCA_BUILD=<build> w7x_global.py WORK_DIR   (writes WORK_DIR/out_w7x_global/)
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
import alfvex  # noqa: E402

here = Path(sys.argv[1]).resolve()
out = here / "out_w7x_global"
out.mkdir(exist_ok=True)
build = Path(os.environ["MILCA_BUILD"])
c = tomllib.loads(Path(__file__).with_name("w7x.toml").read_text())
h, rho = c["harmonics"], c["density"]
targets = [90.2, 100.7, 231.0]
s_outs = [0.9948, 0.985, 0.975, 0.965]


def milca(args, text):
    inp = out / "milca.in"
    inp.write_text(text)
    return np.loadtxt(subprocess.run([str(build / args[0]), str(inp), *args[1:]], check=True,
                                     capture_output=True, text=True).stdout.splitlines(), ndmin=2)


head = f"{here / c['bc']}\n{rho!r} {c['ntheta']} {c['nphi']}"
harm = f"{len(h)}\n" + "".join(f"{m} {n}\n" for m, n in h)
f_m = np.array([[milca(["alfven_global"], f"{head}\n120 3 0.0052 {so}\n{harm}{t} 1\n")[0, 0] for so in s_outs] for t in targets])
f_m1 = np.array([np.polyval(np.polyfit(s_outs, row, 2), 1.0) for row in f_m])
for t in targets:
    milca(["alfven_global", str(out / f"profile_{t}.txt")], f"{head}\n120 3 0.0052 0.9948\n{harm}{t} 1\n")
prof = [np.loadtxt(out / f"profile_{t}.txt") for t in targets]
s = np.linspace(0.01, 0.99, 99)
cont = milca(["alfven_continuum"], f"{head} 0\n{harm}{len(s)}\n" + "".join(f"{x!r}\n" for x in s.tolist()))

geo = alfvex.read_boozmn(here / c["boozmn"])
ns = len(np.asarray(geo.s))
ha = np.array(h, float)
f_a = {}
for stride in (1, 2):
    g = geo if stride == 1 else geo.surfaces(np.arange(1, ns, 2))
    f_a[stride] = np.array([float(np.asarray(alfvex.eigenmodes(g, ha, rho, target_hz=f * 1e3, count=1, parity="single",
                                                               ntheta=c["ntheta"], nzeta=c["nphi"]).frequencies_hz)[0]) / 1e3
                            for f in f_m1])
f_a0 = f_a[1] + (f_a[1] - f_a[2]) / 3
summary = {"milca_s_out_1_khz": f_m1.tolist(), "alfvex_extrapolated_khz": f_a0.tolist(), "alfvex_98_surfaces_khz": f_a[1].tolist(),
           "relative_difference": (np.abs(f_m1 - f_a0) / f_a0).tolist(), "milca_khz_by_s_out": dict(zip(map(str, s_outs), f_m.T.tolist()))}
(out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, indent=2))

fig, ax = plt.subplots(1, 3, figsize=(15, 4.8))
ax[0].plot(np.sqrt(cont[:, 0]), cont[:, 1], "k.", ms=1.5)
for t, p, f1, fa in zip(targets, prof, f_m1, f_a0):
    amp = p[:, 2:].max(axis=1)
    on = amp > 0.1 * amp.max()
    ax[0].hlines(f1, np.sqrt(p[on, 1]).min(), np.sqrt(p[on, 1]).max(), color="C3", lw=3)
    ax[0].plot(np.sqrt(p[on, 1]).mean(), fa, "o", mfc="none", mec="C0", ms=9)
ax[0].plot([], [], color="C3", lw=3, label="MILCA gap modes (extent, s_out → 1)")
ax[0].plot([], [], "o", mfc="none", mec="C0", label="ALFVEX (spacing → 0)")
ax[0].set_ylim(0, 400)
ax[0].set_xlabel("r/a = √s")
ax[0].set_ylabel("f (kHz)")
ax[0].set_title("W7-X, n = 1 family: continuum and gap modes")
ax[0].legend(fontsize=8, loc="upper left")
for j, t in enumerate(targets):
    ax[1].plot(1 - np.array(s_outs), f_m[j] / f_a0[j] - 1, "o-", label=f"MILCA {f_m1[j]:.2f} kHz mode")
ax[1].axhline(0, color="C0", ls=":", label="ALFVEX (φ = 0 at s = 1)")
ax[1].set_xlim(left=0)
ax[1].set_xlabel("1 - s_out (MILCA's outer boundary)")
ax[1].set_ylabel("f_MILCA / f_ALFVEX - 1")
ax[1].set_title("Edge position accounts for the difference")
ax[1].legend(fontsize=8)
ax[1].grid(alpha=0.3)
p = prof[1]
amp = p[:, 2:]
for j in np.argsort(amp.max(axis=0))[::-1][:3]:
    ax[2].plot(np.sqrt(p[:, 1]), amp[:, j] / amp.max(), lw=2, label=f"m = {h[j][0]}, n = {h[j][1]}")
ax[2].set_xlabel("r/a = √s")
ax[2].set_ylabel("|φ_mn| (normalised)")
ax[2].set_title(f"MILCA mode at {f_m1[1]:.2f} kHz, leading harmonics")
ax[2].legend(fontsize=8)
fig.tight_layout()
fig.savefig(out / "w7x_gap_modes.png", dpi=150)
