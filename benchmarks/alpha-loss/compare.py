"""Loss of alpha particles by the orbits of MILCA and by SIMPLE (README.md).

Usage: compare.py BUILD SIMPLE_X WOUT WORK
"""
import subprocess
import sys
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from vmec_grid import Vmec

SCALE_B, SCALE_L, TIME, MARKERS = 10.9, 5.3, 1e-3, 1000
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

equilibrium = Vmec(wout, SCALE_B, SCALE_L)
equilibrium.write_field(work / "field.bin", (96, 48, 112))
equilibrium.write_wall(work / "wall.bin")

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
    direct = np.array([equilibrium.strength(*q[:3]) for q in s["zstart"][:]])
    off = raw[4 * MARKERS:] / direct - 1
    print(f"field at the births: rms {off.std():.1e} max {abs(off).max():.1e}", file=sys.stderr)
    mine = t < time
    ref = (exit_time > 0) & (exit_time < 0.9999 * time)  # -1: passing, not traced
    both = mine & ref
    print(f"{time},{step},{gyro},{mine.mean():.4f},{ref.mean():.4f},{both.mean():.4f},"
          f"{1e6 * np.median(abs(t - exit_time)[both]):.2f},{np.median(np.linalg.norm(x - x1, axis=1)[both]):.2f}",
          flush=True)
