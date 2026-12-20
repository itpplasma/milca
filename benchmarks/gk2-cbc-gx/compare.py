"""MILCA gk_tube_turb (phi_out = .true.) against GX on the same small case:
relative L2 difference of phi over all modes and theta, Q_i, W_g, W_phi
and <|phi|^2> per k_y at the common output times.
usage: python3 compare.py MILCA_PREFIX GX_PREFIX OUT.png [T1 T2 ...]
MILCA_PREFIX.{q.dat,phi.bin}, GX_PREFIX.{out.nc,big.nc}"""
import sys

import numpy as np
import netCDF4
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def milca(prefix):
    raw = open(prefix + ".phi.bin", "rb").read()
    nz, nkx, nky = np.frombuffer(raw[:12], dtype=np.int32)
    rec = np.dtype([("t", "<f8"), ("phi", "<c16", (nky, nkx, nz))])
    r = np.frombuffer(raw[12:], dtype=rec)
    head = [l for l in open(prefix + ".q.dat") if l.startswith("# nkx")][0].split()
    x0 = float(head[head.index("x0") + 1])
    q = np.array([l.split() for l in open(prefix + ".q.dat") if l[:1] == " " and l.split()[0][0].isdigit()],
                 dtype=float)
    ikx = np.array([i if i <= (nkx - 1) // 2 else i - nkx for i in range(nkx)])
    return r["t"], r["phi"], ikx / x0, q


def gx(prefix):
    d = netCDF4.Dataset(prefix + ".out.nc")
    b = netCDF4.Dataset(prefix + ".big.nc")
    p = b["Diagnostics/Phi"][:]
    t = d["Grids/time"][:]
    return (np.asarray(b["Grids/time"][:]), p[..., 0] + 1j * p[..., 1], np.asarray(d["Grids/kx"][:]),
            t, np.asarray(d["Diagnostics/HeatFlux_st"][:, 0]), np.asarray(d["Diagnostics/Wg_st"][:, 0]),
            np.asarray(d["Diagnostics/Wphi_st"][:, 0]), np.asarray(d["Diagnostics/Phi2_kyt"][:]))


tm, pm, kxm, qm = milca(sys.argv[1])
tg, pg, kxg, tq, qg, wg, wp, p2g = gx(sys.argv[2])
order = [int(np.argmin(abs(kxg - k))) for k in kxm]
assert np.allclose(kxg[order], kxm, atol=1e-5), "k_x grids differ"
pg = pg[:, :, order, :]
times = [float(x) for x in sys.argv[4:]] or list(tg[:: max(1, len(tg) // 12)])
rows, err_t = [], []
for t, p in zip(tg, pg):
    i = int(np.argmin(abs(tm - t)))
    if abs(tm[i] - t) > 1e-3:
        continue
    err_t.append((t, np.linalg.norm(pm[i] - p) / np.linalg.norm(p)))
err_t = np.array(err_t)
print("| t | rel. L2 diff of phi | Q_i MILCA | Q_i GX | W_phi MILCA | W_phi GX | W_g MILCA | W_g GX |")
print("|---|---|---|---|---|---|---|---|")
for t in times:
    e = err_t[np.argmin(abs(err_t[:, 0] - t)), 1]
    i = int(np.argmin(abs(qm[:, 0] - t))); j = int(np.argmin(abs(tq - t)))
    print(f"| {t:.1f} | {e:.2e} | {qm[i, 2]:.4e} | {qg[j]:.4e} | {qm[i, 4]:.4e} | {wp[j]:.4e} | {qm[i, 3]:.4e} | {wg[j]:.4e} |")
fig, ax = plt.subplots(1, 3, figsize=(14, 4))
ax[0].semilogy(qm[:, 0], np.abs(qm[:, 2]), label="MILCA"); ax[0].semilogy(tq, np.abs(qg), "--", label="GX")
ax[0].set_ylabel("|Q_i| [gyro-Bohm]")
ax[1].semilogy(err_t[:, 0], err_t[:, 1]); ax[1].set_ylabel("|phi_MILCA - phi_GX| / |phi_GX|")
m2 = np.loadtxt(sys.argv[1] + ".phi2.dat")
for j in range(1, p2g.shape[1]):
    l, = ax[2].semilogy(m2[:, 0], m2[:, 1 + j], label=f"k_y index {j}")
    ax[2].semilogy(tq, p2g[:, j], "--", color=l.get_color())
ax[2].set_ylabel("<|phi|^2> per k_y (solid MILCA, dashed GX)")
for a in ax:
    a.set_xlabel("t [a/v_t]")
ax[0].legend(); ax[2].legend(fontsize=7)
fig.tight_layout(); fig.savefig(sys.argv[3], dpi=110)
