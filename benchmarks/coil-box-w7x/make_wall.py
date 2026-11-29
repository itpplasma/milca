"""Wall for the W7-X coil box: the boundary of the public W7-X standard
configuration (VMEC input) offset by d along its normal, Fourier-fitted as
rows "n m rc zs" of cos/sin(m theta - n P phi)."""
import re, sys, numpy as np
src, d, out = sys.argv[1], float(sys.argv[2]), sys.argv[3]
P = 5
txt = open(src).read()
rbc = {(int(a), int(b)): float(v) for a, b, v in re.findall(r"RBC\(\s*(-?\d+)\s*,\s*(-?\d+)\s*\)\s*=\s*([-+0-9.eE]+)", txt, re.I)}
zbs = {(int(a), int(b)): float(v) for a, b, v in re.findall(r"ZBS\(\s*(-?\d+)\s*,\s*(-?\d+)\s*\)\s*=\s*([-+0-9.eE]+)", txt, re.I)}
nt, nz = 256, 128
th = 2*np.pi*np.arange(nt)/nt; ph = 2*np.pi*np.arange(nz)/(nz*P)
T, F = np.meshgrid(th, ph, indexing="ij")
def surf(dt=0, dp=0):
    R = np.zeros_like(T); Z = np.zeros_like(T)
    for (n, m), c in rbc.items():
        a = m*T - n*P*F
        if dt == dp == 0: R += c*np.cos(a)
        else: R += -c*np.sin(a)*(m if dt else -n*P)
    for (n, m), c in zbs.items():
        a = m*T - n*P*F
        if dt == dp == 0: Z += c*np.sin(a)
        else: Z += c*np.cos(a)*(m if dt else -n*P)
    return R, Z
R, Z = surf(); Rt, Zt = surf(dt=1); Rp, Zp = surf(dp=1)
x = np.stack([R*np.cos(F), R*np.sin(F), Z]); 
et = np.stack([Rt*np.cos(F), Rt*np.sin(F), Zt])
ep = np.stack([Rp*np.cos(F) - R*np.sin(F), Rp*np.sin(F) + R*np.cos(F), Zp])
nrm = np.cross(ep, et, axis=0); nrm /= np.linalg.norm(nrm, axis=0)
# outward: compare with direction away from the section centroid
c = np.stack([np.mean(R, 0), np.mean(Z, 0)])
if np.mean((nrm[0]*np.cos(F)+nrm[1]*np.sin(F))*(R-c[0]) + nrm[2]*(Z-c[1])) < 0: nrm = -nrm
y = x + d*nrm
Ry = np.hypot(y[0], y[1]); Zy = y[2]; Fy = np.arctan2(y[1], y[0])
# resample on the original phi planes: the offset moves points off-plane; correct by
# interpolating along theta per plane with the actual phi (one Newton-free pass)
Rq = np.zeros_like(R); Zq = np.zeros_like(R)
for j in range(nz):
    # for each theta row, points near plane j: interpolate (R, Z) over phi at fixed theta
    for i in range(nt):
        fi = np.unwrap(Fy[i]); 
        Rq[i, j] = np.interp(ph[j], fi, Ry[i], period=2*np.pi/P)
        Zq[i, j] = np.interp(ph[j], fi, Zy[i], period=2*np.pi/P)
M, N = 12, 10
rows = []
for m in range(0, M + 1):
    for n in range(-N, N + 1):
        if m == 0 and n < 0: continue
        a = m*T - n*P*F
        w = 2.0 if (m, n) != (0, 0) else 1.0
        rc = w*np.mean(Rq*np.cos(a)); zs = w*np.mean(Zq*np.sin(a))
        if abs(rc) > 1e-6 or abs(zs) > 1e-6: rows.append((n, m, rc, zs))
with open(out, "w") as f:
    for n, m, r, z in rows: f.write(f"{n:4d} {m:4d} {r: .12e} {z: .12e}\n")
# fit residual
Rf = sum(r*np.cos(m*T - n*P*F) for n, m, r, z in rows); Zf = sum(z*np.sin(m*T - n*P*F) for n, m, r, z in rows)
print("rows", len(rows), "fit max err (m)", np.max(np.hypot(Rf-Rq, Zf-Zq)))
