"""Islands that the bootstrap current drives or damps: stationary states of the reduced equations with bootstrap
current and anisotropic heat conduction against the rule of docs/resonance-range.md.

    uv run --no-project --python 3.12 --with numpy,scipy python bootstrap.py [CASES]          rule over simulation
    uv run --no-project --python 3.12 --with numpy,scipy python bootstrap.py conduction       heat conduction
    uv run --no-project --python 3.12 --with numpy,scipy python bootstrap.py solve M N Q0 RQ W HARMONICS ELEMENTS RATIO

`solve` finds the bootstrap coefficient at which an island of width W is stationary without an external field, in the
equations of ../reduced-mhd/helical_island.py with q = Q0 (1 + (r/RQ)^2), a wall at r = 1 and the critical width
RATIO*W of heat conduction. It prints the width of the separatrix and the drive D W/r_s, where the lost bootstrap
current changes the shear by D/6.340. Each case takes 2 to 10 minutes on one core. SIMULATED has its results.
Shares no code with MILCA.
"""
import sys
from pathlib import Path

import numpy as np
import scipy.sparse.linalg as sl

from cylinder import LOSS, Resonance, last_root

sys.path.append(str(Path(__file__).resolve().parent.parent/"reduced-mhd"))
LOST = 6.340  # coefficient of a narrow island, docs/reduced-mhd-nn2.md (B4)
FILLING = 1.58  # heat conduction fills an island narrower than this times the critical width
R0 = 10.0
# m, n, q0, rq, critical width over w, width of the separatrix, drive (r_s times the change of the slope)
SIMULATED = """
2 1 1.12 0.56 0.35 0.0510 -1.136
2 1 1.12 0.56 0.35 0.0826 -0.480
2 1 1.14 0.67 0.35 0.0509 -1.327
2 1 1.14 0.67 0.35 0.0822 -0.737
2 1 1.21 0.77 0.35 0.0512 -1.737
2 1 1.21 0.77 0.35 0.1256 -0.338
2 1 1.3 0.81 0.35 0.0513 -2.272
2 1 1.3 0.81 0.45 0.0829 -1.650
2 1 1.33 0.79 0.35 0.0515 -2.404
2 1 1.45 0.7 0.35 0.0856 -1.566
2 1 1.45 0.81 0.35 0.0521 -2.920
3 1 1.23 0.6 0.35 0.0490 4.937
3 1 1.73 0.56 0.35 0.1188 6.952
3 1 1.74 0.89 0.35 0.0788 4.553
3 1 1.77 0.74 0.35 0.0496 3.384
3 1 1.78 0.78 0.35 0.0791 4.166
3 1 1.8 0.79 0.35 0.1187 5.410
3 1 1.83 0.82 0.35 0.0497 3.243
3 1 1.85 0.59 0.35 0.1674 14.198
3 1 1.94 0.91 0.35 0.0497 2.993
3 1 2.01 0.65 0.35 0.0499 3.219
3 1 2.05 0.9 0.2 0.1016 4.838
3 1 2.05 0.9 0.3 0.1007 4.229
3 1 2.05 0.9 0.45 0.0997 4.608
3 1 2.05 0.9 0.5 0.0497 3.200
3 1 2.05 0.9 0.6 0.0498 3.843
3 1 2.05 0.9 0.6 0.0993 5.899
3 1 2.05 0.9 0.8 0.0299 4.542
3 1 2.05 0.9 0.8 0.0498 5.790
3 1 2.05 0.9 0.8 0.0989 8.935
3 1 2.05 0.9 1.2 0.0300 8.520
3 1 2.05 0.9 1.2 0.0498 11.178
3 1 2.05 0.9 1.2 0.0985 18.040
3 1 2.05 0.9 1.7 0.0498 19.782
3 1 2.05 0.9 2.0 0.0301 18.734
3 1 2.05 0.9 2.0 0.0984 47.603
3 1 2.05 0.9 2.5 0.0498 38.315
3 1 2.08 0.89 0.35 0.1210 5.308
3 1 2.31 0.79 0.35 0.0816 4.425
3 2 0.81 0.58 0.35 0.1578 8.985
3 2 0.83 0.78 0.35 0.0787 4.480
3 2 0.9 0.72 0.35 0.0496 3.337
3 2 1.04 0.9 0.35 0.1209 5.258
3 2 1.1 0.75 0.35 0.0502 2.852
3 2 1.1 0.81 0.35 0.0807 4.034
3 2 1.19 0.81 0.35 0.0507 2.706
3 2 1.27 0.92 0.35 0.0835 4.814
4 3 0.83 0.84 0.35 0.0772 8.152
4 3 0.84 0.62 0.35 0.0767 9.582
4 3 0.84 0.74 0.35 0.0771 8.604
4 3 0.85 0.63 0.35 0.0486 7.392
4 3 0.85 0.81 0.35 0.0774 8.277
4 3 0.95 0.93 0.35 0.1164 11.203
4 3 1.01 0.79 0.35 0.1197 17.758
4 3 1.03 1.09 0.35 0.0783 7.924
5 2 0.9 0.57 0.35 0.0747 13.013
5 2 1.3 0.62 0.35 0.0476 10.844
5 2 1.32 0.8 0.35 0.0755 12.319
5 2 1.33 0.66 0.35 0.0748 12.863
5 2 1.39 0.87 0.35 0.0481 10.594
5 2 1.56 0.93 0.35 0.0758 11.983
5 2 1.57 0.73 0.35 0.0479 10.650
5 2 1.7 0.73 0.35 0.1105 22.762
5 2 1.84 0.63 0.35 0.0476 12.472
5 2 1.92 0.58 0.35 0.0474 14.026
5 2 1.92 0.58 0.35 0.0761 27.647
"""


def packed(elements, center, width):
    x = np.linspace(-1, 1, 4001)
    r = (x + 1)/2
    density = 1 + 3*np.exp(-((r - center)/(2*width))**2) + 6*np.exp(-((r - center)/(0.7*width))**2)
    total = np.concatenate([[0], np.cumsum((density[1:] + density[:-1])/2)])
    return np.interp(np.linspace(0, total[-1], elements + 1), total, r)


def lost(change):
    """Drive times the width of an island in which the relative change of the shear is lost."""
    return LOST*change/(1 + LOST*change/4)


def predicted(m, n, q0, rq, ratio, width, drive):
    """Saturated width, its range, the seed and the drive at the simulated width by the rule for the plasma of a
    simulated state."""
    r = Resonance(q0, rq, 1, m, n, 1.0)
    w = r.widths()
    heat = lambda x: 1/np.sqrt(1 + (FILLING*ratio*width/x)**4)
    strip = np.array([[r.rule(x, loss) for x in w] for loss in LOSS])
    balance = strip + lost(drive*width/r.rs/LOST*heat(w))/w
    need = -r.rs*r.rule(width)
    return *(last_root(w, value) for value in balance), last_root(w, -balance[0]), \
        need/(1 - need*width/r.rs/4)/heat(width)


def cases():
    return [[float(x) for x in line.split()] for line in SIMULATED.split("\n") if line and line[0] != "#"]


def solve(m, n, q0, rq, w, harmonics, elements, ratio):
    from helical_island import Island

    r = Resonance(q0, rq, 1, m, n, 1.0)
    rs, shear = r.rs, r.shear
    curve = shear*n/m/R0
    state = Island(m, n, R0, q0, rq, 1e-3/R0, harmonics, packed(elements, rs, max(w, 0.03)))
    psi = w*w/16*curve
    state.follow(psi*rs**-m, (8*rs*R0/(shear*n))**2/(ratio*w)**4, 10)
    free, e = state.free, np.searchsorted(state.edges, rs) - 1
    nodes = state.r[state.dof[e]]
    row = np.zeros(state.x.size)  # harmonic 1 of the flux at the resonance
    for d, a in zip(state.dof[e], nodes):
        row[state.nn + d] = np.prod([(rs - b)/(a - b) for b in nodes if b != a])
    size = np.maximum(np.abs(state.start).reshape(4, -1).max(1), 1e-9)[:, None]
    unit = curve/(abs(2*state.p1*rs)*rs)
    base = row @ state.x.ravel()
    target, wall = np.sign(base)*psi, state.x[0, 1, -1]
    best, c, done, step, old = state.x.copy(), 0.0, 0.0, 0.2, None

    def solution(x, c, done, old):
        """Newton's method for the state and the coefficient c at a share `done` of the way to no external field."""
        goal = base + (target - base)*done
        x = x.copy()
        x[0, 1, -1] = wall*(1 - done)
        x = x.ravel()
        for _ in range(25):
            state.c = c
            residual, jacobian = state.assemble(x)
            state.c = c + unit
            slope = state.assemble(x)[0] - residual
            factor = sl.splu(jacobian[free][:, free].tocsc())
            answer = np.zeros_like(x)
            answer[free] = -factor.solve(slope[free])

            def correction(x, c):
                state.c = c
                a = np.zeros_like(x)
                a[free] = -factor.solve(state.assemble(x)[0][free])
                share = (goal - row @ x - row @ a)/(row @ answer)
                return a + share*answer, share

            def norm(change, share):
                return np.hypot(np.linalg.norm(change.reshape(4, -1)/size), abs(share)*20)

            change, share = correction(x, c)
            before = norm(change, share)
            for f in 0.5**np.arange(9):
                y, d = x + f*change, c + f*share*unit
                after = norm(*correction(y, d))
                if after < (1 - f/2)*before or after < 1e-8:
                    break
            else:
                return None
            x, c = y, d
            if after < 1e-7:
                return x.reshape(state.x.shape).copy(), c
        return None

    while done < 1:
        at, guess, start = min(1, done + step), best, c
        if old is not None:
            share = (at - done)/(done - old[0])
            guess, start = best + share*(best - old[1]), c + share*(c - old[2])
        result = solution(guess, start, at, old)
        if result is None:
            step /= 2
            if step < 0.005:
                raise RuntimeError(f"no stationary state beyond {done}")
            continue
        old, done, step = (done, best, c), at, 1.3*step
        best, c = result
    state.x = best
    width = separatrix(state, m, n, rs)
    return width, LOST*c*rs*abs(2*state.p1*rs)*rs/(curve*width)


def separatrix(state, m, n, rs):
    r, k = np.linspace(0.02, 0.999, 8000), np.arange(state.nh)
    phases = [np.interp(r, state.r, np.cos(k*z) @ state.x[0] - n/m/R0*state.r**2/2) for z in (0, np.pi)]
    mean = lambda x: np.interp(x, r, phases[0] + phases[1])
    sign = np.sign(mean(rs + 0.12) + mean(rs - 0.12) - 2*mean(rs))
    near = np.abs(r - rs) < 0.45*rs
    turning = [f[np.argmin(np.where(near, np.abs(np.gradient(f, r)), np.inf))] for f in phases]
    crossed = int(sign*(turning[0] - turning[1]) < 0)  # phase of the X point
    inside = sign*(phases[1 - crossed] - turning[crossed]) < 0
    a = b = np.argmin(np.where(near, sign*phases[1 - crossed], np.inf))
    while inside[a - 1]:
        a -= 1
    while inside[b + 1]:
        b += 1
    return r[b] - r[a]


if __name__ == "__main__":
    task = sys.argv[1] if len(sys.argv) > 1 else ""
    if task == "solve":
        values = [kind(x) for kind, x in zip((int, int, float, float, float, int, int, float), sys.argv[2:])]
        width, drive = solve(*values)
        print(*values[:4], values[7], f"{width:.4f} {drive:.3f}")
    elif task == "conduction":
        print("critical width over w, w, share of the drive left by heat conduction, formula")
        for m, n, q0, rq, ratio, width, drive in sorted(cases(), key=lambda c: c[4]):
            if (m, q0) != (3, 2.05):
                continue
            r = Resonance(q0, rq, 1, m, n, 1.0)
            need, x = -r.rs*r.theory(width), width/r.rs
            print(f"{ratio:5.2f} {width:7.4f} {need/(1 - need*x/4)/drive:6.3f} {(1 + (FILLING*ratio)**4)**-0.5:6.3f}")
    else:
        print(" m n   q0   rq  critical  simulated  rule    range           seed    drive  rule")
        widths, drives = [], []
        for case in cases()[:int(task) if task else None]:
            m, n, q0, rq, ratio, width, drive = case
            value, low, high, seed, need = predicted(int(m), int(n), *case[2:])
            if ratio < 0.5 and drive > 0:
                widths.append(value/width)
            drives.append((need/drive, ratio < 0.5, drive > 0))
            print(f"{m:2.0f}{n:2.0f} {q0:5.2f} {rq:4.2f} {ratio:6.2f} {width:10.4f} {value:8.4f} {low:8.4f} {high:7.4f} "
                  f"{seed:7.4f} {drive:8.3f} {need:7.3f}")
        spread = lambda x: f"{len(x)} cases, min, 5 %, median, 95 %, max {np.percentile(x, [0, 5, 50, 95, 100]).round(3)}"
        drives = np.array(drives)
        narrow, driven = drives[:, 1] > 0, drives[:, 2] > 0
        print("width by the rule over simulation, driven, critical width below half of the island:", spread(widths))
        for name, chosen in (("driven", narrow & driven), ("damped", ~driven),
                             ("critical width above half of the island", ~narrow)):
            print(f"drive by the rule over simulation, {name}:", spread(drives[chosen, 0]))
