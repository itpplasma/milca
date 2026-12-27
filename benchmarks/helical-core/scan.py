"""Inputs of the scan in q_min and the table of its results.

python scan.py write DIR ELEMENTS M N    one directory per profile, helical and axisymmetric
python scan.py read DIR                  after nested_equilibrium --config in.nml in each of them
"""
import pathlib
import sys

DECK = """&nested_input
  nfp = 1, mpol = 2, ntor = {ntor}, phiedge = 0.43
  rbc(0,0) = 0.8, rbc(0,1) = 0.2, rbc(0,2) = 0.06, zbs(0,1) = 0.48
  iota = 0.9, {slope}, 0, 0, 0, 0, {edge:.3f}
  pressure = 8000, -8000
  radial_elements = {elements}, map_mpol = {m}, map_ntor = {n}, tolerance = 1e-9
  lambda_form = 'spline', max_iterations = 900, error_band = F
  {axis}
  wout_file = 'wout.nc'
/
"""
AXIS = "raxis_cc(0) = 0.83, raxis_cc(1) = -0.07, zaxis_cs(1) = 0.157"
SLOPES = (0.10, 0.14, 0.16, 0.18, 0.20, 0.22, 0.24, 0.26, 0.28, 0.30, 0.32)


def q_min(slope):
    s = (slope / (6 * (0.6 + slope)))**0.2
    return 1 / (0.9 + 5 * slope * s / 6)


def write(root, elements, m, n):
    for slope in SLOPES:
        for name, ntor, modes, axis in (("helical", 1, n, AXIS), ("axisymmetric", 0, 0, "")):
            path = pathlib.Path(root, f"{name}-{slope:.2f}")
            path.mkdir(parents=True, exist_ok=True)
            (path / "in.nml").write_text(DECK.format(
                ntor=ntor, slope=slope, edge=-0.6 - slope, elements=elements, m=m, n=modes, axis=axis))


def state(path):
    from netCDF4 import Dataset
    with Dataset(path / "wout.nc") as f:
        m, n = f["xm"][:], f["xn"][:]
        first = (m == 0) & (abs(n) == 1)
        r, z = f["rmnc"][0][first], f["zmns"][0][first]
    with Dataset(path / "output/nested_equilibrium.nc") as f:
        energy = float(f["energy"][...])
    return (abs(r[0]), abs(z[0]), energy) if len(r) else (0, 0, energy)


def read(root):
    print("q_min   |R01| [m]  |Z01| [m]  relative energy")
    for slope in SLOPES:
        r, z, w = state(pathlib.Path(root, f"helical-{slope:.2f}"))
        axisymmetric = state(pathlib.Path(root, f"axisymmetric-{slope:.2f}"))[2]
        print(f"{q_min(slope):.4f}  {r:.4f}     {z:.4f}     {w / axisymmetric - 1:.2e}")


if __name__ == "__main__":
    if sys.argv[1] == "write":
        write(sys.argv[2], *map(int, sys.argv[3:6]))
    else:
        read(sys.argv[2])
