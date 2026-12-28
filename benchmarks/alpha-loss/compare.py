"""Loss of alpha particles by the orbits of MILCA and by SIMPLE (README.md).

Usage: compare.py BUILD SIMPLE_X WOUT WORK
"""
import subprocess
import sys
from pathlib import Path

import numpy as np
from netCDF4 import Dataset
from scipy.interpolate import CloughTocher2DInterpolator, CubicSpline, NearestNDInterpolator

SCALE_B, SCALE_L, TIME, MARKERS = 10.9, 5.3, 1e-3, 1000
NR, NPHI, NZ = 96, 48, 112
build, simple, wout, work = (Path(a).resolve() for a in sys.argv[1:5])
work.mkdir(parents=True, exist_ok=True)

if not (work / "results.nc").exists():
    (work / "simple.in").write_text(f"""&config
trace_time = {TIME}
sbeg = 0.5
ntestpart = {MARKERS}
netcdffile = '{wout}'
integ_coords = 2
integmode = 1
vmec_B_scale = {SCALE_B}
vmec_RZ_scale = {SCALE_L}
ntimstep = 1000
output_results_netcdf = .true.
/
""")
    subprocess.run([simple, "simple.in"], cwd=work, check=True, stdout=subprocess.DEVNULL)

d = Dataset(wout)
nfp, ns = int(d["nfp"][()]), int(d["ns"][()])
xm, xn, xmq, xnq = (np.asarray(d[k][:]) for k in ("xm", "xn", "xm_nyq", "xn_nyq"))
full = np.sqrt(np.linspace(0, 1, ns))
half = np.sqrt((np.arange(1, ns) - 0.5) / (ns - 1))
rmnc, zmns = (CubicSpline(full, d[k][:] * SCALE_L) for k in ("rmnc", "zmns"))
bu, bv, bmod = (CubicSpline(half, d[k][1:] * SCALE_B / (SCALE_L if k != "bmnc" else 1))
                for k in ("bsupumnc", "bsupvmnc", "bmnc"))


def plane(rho, u, phi):
    """R, Z, (B_R, B_phi, B_Z) on rho x u at the toroidal angle phi."""
    a, q = np.outer(xm, u) - (xn * phi)[:, None], np.outer(xmq, u) - (xnq * phi)[:, None]
    c, s = np.cos(a), np.sin(a)
    rm, zm = rmnc(rho), zmns(rho)
    r, z = rm @ c, zm @ s
    sup_u, sup_v = bu(rho) @ np.cos(q), bv(rho) @ np.cos(q)
    b_r = sup_u * (-(rm * xm) @ s) + sup_v * ((rm * xn) @ s)
    b_z = sup_u * ((zm * xm) @ c) + sup_v * (-(zm * xn) @ c)
    return r, z, np.stack([b_r, r * sup_v, b_z])


u = 2 * np.pi * np.arange(160) / 160
rho = np.linspace(0.012, 1.15, 110)
planes = [plane(rho, u, 2 * np.pi / nfp * j / NPHI) for j in range(NPHI)]
inside = rho <= 1.1
box = [min(p[0][inside].min() for p in planes), max(p[0][inside].max() for p in planes),
       min(p[1][inside].min() for p in planes), max(p[1][inside].max() for p in planes)]
gr, gz = np.linspace(*box[:2], NR), np.linspace(*box[2:], NZ)
node = np.array(np.meshgrid(gr, gz, indexing="ij")).reshape(2, -1).T
bc = np.empty((NZ, NPHI, NR, 3))
for j, (r, z, b) in enumerate(planes):
    point, value = np.c_[r.ravel(), z.ravel()], b.reshape(3, -1).T
    f = CloughTocher2DInterpolator(point, value)(node)
    hole = np.isnan(f[:, 0])
    f[hole] = NearestNDInterpolator(point, value)(node[hole])
    bc[:, j] = f.reshape(NR, NZ, 3).transpose(1, 0, 2)
with open(work / "field.bin", "wb") as out:
    np.array([nfp, NR, NPHI, NZ], "i4").tofile(out)
    np.array(box).tofile(out)
    bc.tofile(out)

nu, nv = 128, 384
phi = 2 * np.pi * np.arange(nv) / nv
edge = np.empty((nv, nu, 3))
for k, p in enumerate(phi):
    r, z, _ = plane(np.array([1.0]), 2 * np.pi * np.arange(nu) / nu, p)
    edge[k] = np.c_[r[0] * np.cos(p), r[0] * np.sin(p), z[0]]
a, b, c, e = edge, np.roll(edge, -1, 0), np.roll(edge, (-1, -1), (0, 1)), np.roll(edge, -1, 1)
wall = np.concatenate([np.stack([a, b, c], 2).reshape(-1, 3, 3), np.stack([a, c, e], 2).reshape(-1, 3, 3)])
with open(work / "wall.bin", "wb") as out:
    np.array([len(wall)], "i4").tofile(out)
    wall.tofile(out)

s = Dataset(work / "results.nc")
s.set_auto_mask(False)
x0, x1 = s["xstart_cart"][:] / 100, s["xend_cart"][:] / 100
pitch, exit_time = s["zstart"][:, 4], s["times_lost"][:]
with open(work / "start.bin", "wb") as out:
    np.array([MARKERS], "i4").tofile(out)
    np.c_[x0, pitch].astype("f8").tofile(out)

print("time_s,step_m,gyration,lost_milca,lost_simple,lost_in_both,median_time_difference_us,median_distance_m")
for time, step, gyro in ((5e-5, 0.1, "F"), (5e-5, 0.05, "F"), (5e-5, 0.05, "T"), (1e-3, 0.1, "F"),
                         (1e-3, 0.05, "F"), (1e-3, 0.05, "T")):
    subprocess.run([f"{build}/benchmark_alpha_loss", "field.bin", "wall.bin", "start.bin", "end.bin",
                    str(time), str(step), gyro], cwd=work, check=True, stdout=sys.stderr)
    raw = np.fromfile(work / "end.bin")
    t, x = raw[:MARKERS], raw[MARKERS:4 * MARKERS].reshape(-1, 3)
    # field of the grid against the equilibrium at the births
    direct = np.array([(bmod(np.sqrt(q[0])) * np.cos(xmq * q[1] - xnq * q[2])).sum() for q in s["zstart"][:]])
    off = raw[4 * MARKERS:] / direct - 1
    print(f"field at the births: rms {off.std():.1e} max {abs(off).max():.1e}", file=sys.stderr)
    mine = t < time
    ref = (exit_time > 0) & (exit_time < 0.9999 * time)  # -1: passing, not traced
    both = mine & ref
    print(f"{time},{step},{gyro},{mine.mean():.4f},{ref.mean():.4f},{both.mean():.4f},"
          f"{1e6 * np.median(abs(t - exit_time)[both]):.2f},{np.median(np.linalg.norm(x - x1, axis=1)[both]):.2f}",
          flush=True)
