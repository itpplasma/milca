"""Linear CBC: MILCA gk_tube_eik against GX's reference output of
benchmarks/linear/ITG_cyclone/itg_miller_adiabatic_electrons (GX commit
3865a537). usage: python3 compare.py OUT.png MILCA_ky*.txt"""
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

# omega, gamma at t_max = 150 from itg_miller_adiabatic_electrons_correct.out.nc
GX = {0.05: (0.02882015, 0.01229117), 0.10: (0.05888056, 0.03286151), 0.15: (0.09183334, 0.05839105),
      0.20: (0.12953722, 0.08484183), 0.25: (0.17118554, 0.10798191), 0.30: (0.21547061, 0.12587532),
      0.35: (0.26100457, 0.13764744), 0.40: (0.30669615, 0.1431207), 0.45: (0.35138178, 0.14250882),
      0.50: (0.39398104, 0.13642418), 0.55: (0.43364125, 0.12594153), 0.60: (0.46978295, 0.11266178),
      0.65: (0.50295156, 0.09848826), 0.70: (0.534387, 0.08446269), 0.75: (0.56542253, 0.07071543)}
rows = []
for f in sys.argv[2:]:
    w = open(f).read().split()
    ky = round(float(w[1]), 2)
    om, ga = float(w[-2]), float(w[-1])
    rows.append((ky, om, ga))
rows.sort()
print("| ky | omega MILCA | omega GX | rel | gamma MILCA | gamma GX | rel |")
print("|---|---|---|---|---|---|---|")
for ky, om, ga in rows:
    go, gg = GX[ky]
    print(f"| {ky:.2f} | {om:.5f} | {go:.5f} | {om/go-1:+.1e} | {ga:.5f} | {gg:.5f} | {ga/gg-1:+.1e} |")
k = np.array([r[0] for r in rows])
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
ax[0].plot(k, [r[2] for r in rows], "o-", label="MILCA")
ax[0].plot(k, [GX[x][1] for x in k], "s--", label="GX reference")
ax[1].plot(k, [r[1] for r in rows], "o-", label="MILCA")
ax[1].plot(k, [GX[x][0] for x in k], "s--", label="GX reference")
ax[0].set_ylabel("gamma [v_t/a]"); ax[1].set_ylabel("omega [v_t/a]")
for a in ax:
    a.set_xlabel("k_y rho"); a.legend()
fig.suptitle("Linear Cyclone base case, Boltzmann electrons")
fig.tight_layout(); fig.savefig(sys.argv[1], dpi=120)
