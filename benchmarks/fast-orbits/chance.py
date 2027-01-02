"""Ions whose fate the collisions decide, many times in both codes: a small difference of the losses in minutes (README.md).

Usage: chance.py births BUILD WORK [MARKERS]    tokamak, wall, births along the current and orbits.nml for 1 ms in WORK
       chance.py prepare WORK PIECES COPIES     after runs of alpha_orbits with other control%seed, ends of them in WORK/all-*.csv
       chance.py table WORK [NAME]...           after the runs of piece-*.h5 and of again.nml with other seeds, ends in WORK/NAME-*.csv

Most births are lost always or never and only cost time. prepare writes births-again.csv with COPIES of those that some runs
lose and others keep, and pieces for ASCOT5 with the same copies and every fourth of the other births once. Each piece needs
its own random numbers. table gives the sum over these births in percent of all births with the error of the chance.
"""
import glob
import sys

import h5py
import numpy as np

import ascot5
from ascot5 import work

TIMES, EVERY = (1e-5, 1e-4, 3e-4, 1e-3), 4


def lost_before(path):
    """One row per time."""
    end = np.genfromtxt(path, delimiter=",", names=True)
    return np.array([(end["kind"] == 3) & (end["time_s"] <= t) for t in TIMES])


def births(build, markers):
    ascot5.run(build / "test_fast_outside", "tokamak.geqdsk")
    (work / "wall.nml").write_text((ascot5.examples / "wall.nml").read_text())
    ascot5.milca("chance", -19.2, True, True, build, markers)
    deck = (work / "chance-orbits.nml").read_text().split("  wall_file")[0]
    for name, source, target in (("orbits", "chance-births", "all-1"), ("again", "births-again", "again-1")):
        (work / f"{name}.nml").write_text(deck.replace("chance-births", source) + f"  wall_file = 'wall.nml', markers_file = '{target}.csv'\n"
                                          "  times = 1e-5, 1e-4, 1e-3, control%t_max = 1e-3, control%seed = 1\n/\n")


def prepare(pieces, copies):
    lines = (work / "chance-births.csv").read_text().splitlines(True)
    share = np.mean([lost_before(p)[-1] for p in glob.glob(str(work / "all-*.csv"))], 0)
    chance = np.flatnonzero((share > 0) & (share < 1))
    sure = np.concatenate([np.flatnonzero(share == k)[::EVERY] for k in (0, 1)])
    (work / "births-again.csv").write_text("".join(lines[:4] + [lines[4 + i] for i in np.tile(chance, copies)]))
    order = np.random.default_rng(1).permutation(np.concatenate([np.tile(chance, copies), sure]))
    np.savez(work / "chance.npz", order=order, chance=chance, sure=sure, share=share, pieces=pieces)
    born = ascot5.read_births("chance")
    for i in range(pieces):
        ascot5.prepare(f"piece-{i}", born[order[i::pieces]], True, True, True)
        with h5py.File(work / f"piece-{i}.h5", "r+") as file:
            options = file["options"]
            options[list(options)[0]]["ENDCOND_MAX_MILEAGE"][...] = TIMES[-1]
    print(len(chance), "births by chance,", len(sure), "others", file=sys.stderr)


def table(names):
    plan = np.load(work / "chance.npz")
    chance, sure, weight = plan["chance"], plan["sure"], ascot5.read_births("chance")[:, 6]
    weight = 100 * weight / weight.sum()
    runs, lost = np.zeros(len(weight)), np.zeros((len(TIMES), len(weight)))
    for i in range(int(plan["pieces"])):
        with h5py.File(work / f"piece-{i}.h5") as file:
            end = file["results"][list(file["results"])[-1]]["endstate"]
            ids, kind, time = (end[k][:].ravel() for k in ("ids", "endcond", "mileage"))
        who = plan["order"][i::int(plan["pieces"])][ids.astype(int) - 1]
        np.add.at(runs, who, 1)
        for k, t in enumerate(TIMES):
            np.add.at(lost[k], who, (kind.astype(int) & 40 > 0) & (time <= t))
    other = EVERY * weight[sure] * (lost[-1][sure] - plan["share"][sure])
    print(f"other births, lost in ASCOT5 less lost in MILCA: {other.sum():.4f} +- {np.sqrt(other @ other):.4f}", file=sys.stderr)
    w, rows = weight[chance], [("ascot5", lost[:, chance] / runs[chance], runs[chance])]
    for name in names:
        found = [lost_before(p).reshape(len(TIMES), -1, len(chance)) for p in glob.glob(str(work / f"{name}-*.csv"))]
        rows.append((name, np.concatenate(found, 1).mean(1), sum(f.shape[1] for f in found)))
    print("run,copies,before_s,lost_percent,error,less_ascot5,error")
    for name, p, n in rows:
        for k, t in enumerate(TIMES):
            error, first = ((w**2 * q[k] * (1 - q[k]) / m).sum() for q, m in ((p, n), rows[0][1:]))
            print(name, int(np.mean(n)), t, f"{w @ p[k]:.4f}", f"{error**0.5:.4f}",
                  *(("", "") if name == "ascot5" else (f"{w @ (p[k] - rows[0][1][k]):.4f}", f"{(error + first)**0.5:.4f}")), sep=",")


if __name__ == "__main__":
    if sys.argv[1] == "births":
        from pathlib import Path
        work = ascot5.work = Path(sys.argv[3]).resolve()
        work.mkdir(exist_ok=True)
        births(Path(sys.argv[2]).resolve(), int(sys.argv[4]) if len(sys.argv) > 4 else 32000)
    elif sys.argv[1] == "prepare":
        work = ascot5.work = ascot5.Path(sys.argv[2]).resolve()
        prepare(int(sys.argv[3]), int(sys.argv[4]))
    else:
        table(sys.argv[3:])
