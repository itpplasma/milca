"""Equilibria of the benchmark from VMEC inputs of this repository, solved with nested_equilibrium.

Usage: python3 equilibria.py BUILD, writes wout_aries.nc, wout_w7x.nc, wout_helias.nc and
wout_demo.nc here.
"""
import pathlib
import re
import subprocess
import sys

root = pathlib.Path(__file__).resolve().parents[2]
ARIES = "test/data/spline-fourier-start/input.n3are_R7.75B5.7_lowres"
SOLVER = {
    "w7x": ("test/data/gvec-match/public/w7x/input.w7x",
            "nfp=5, mpol=6, ntor=6, phiedge=2.15, iota(0)=0.86, iota(1)=0.1,\n"
            " raxis_cc=5.56, 0.37, zaxis_cs=0.0, -0.3,\n"),
}
# Edge of the DEMO plasma through the four points of lion2022_wall.csv, no pressure
DEMO = ("nfp=1, mpol=2, ntor=0, phiedge=214, iota(0)=0.9, iota(1)=-0.6,\n"
        " rbc(0,0)=8.592, rbc(0,1)=2.923, zbs(0,1)=4.657, rbc(0,2)=0.487,\n")


def boundary(path, mpol, ntor, inner=1.0):
    # inner < 1: a surface inside, harmonic m of a vacuum shape falls as inner^m
    text = path.read_text().upper()
    found = re.findall(r"(RBC|ZBS)\(\s*(-?\d+)\s*,\s*(\d+)\s*\)\s*=\s*([-+.\dED]+)", text)
    return "".join(f" {name.lower()}({n},{m})={float(value.replace('D', 'E')) * inner**int(m)},\n"
                   for name, n, m, value in found
                   if int(m) <= mpol and abs(int(n)) <= ntor)


def solve(name, body, build):
    config = pathlib.Path(f"{name}.nml")
    modes = 0 if name == "demo" else 6
    config.write_text(f"&nested_input\n {body} radial_elements=8, degree=3, map_mpol=8,"
                      f" map_ntor={modes}, tolerance=1e-8,\n max_iterations=400,"
                      f" wout_file='wout_{name}.nc'\n/\n")
    run(name, config, build)


def aries(build):
    # pressure and net current of the input. Orbits need the radial force balance, for which
    # the resolution of the other cases is too low
    # MPOL = 6 of the input leaves out its boundary harmonics m = 6, 12 mm
    deck, config = pathlib.Path("input.aries"), pathlib.Path("aries.nml")
    deck.write_text((root / ARIES).read_text().replace("MPOL =    6", "MPOL =    7"))
    subprocess.run([build / "milca_import", "--format", "vmec", deck, config], check=True,
                   capture_output=True)
    group, notes = config.read_text().split("\n/\n", 1)
    config.write_text(group + "\n  radial_elements=24, degree=5, map_mpol=12, map_ntor=10, tolerance=1e-10,"
                      " wout_file='wout_aries.nc'\n/\n" + notes)
    run("aries", config, build)


def run(name, config, build):
    out = subprocess.run([build / "nested_equilibrium", "--config", config],
                         capture_output=True, text=True)
    print(name, out.returncode, (out.stdout + out.stderr).strip().splitlines()[-1])


def main():
    build = pathlib.Path(sys.argv[1]).resolve()
    aries(build)
    for name, (deck, head) in SOLVER.items():
        solve(name, head + boundary(root / deck, 6, 6), build)
    # HELIAS-5 with a/R = 1.8/22.2 has the shape of a surface inside of the W7-X edge
    deck, head = SOLVER["w7x"]
    solve("helias", head.replace("2.15", "1.55") + boundary(root / deck, 6, 6, 0.85), build)
    solve("demo", DEMO, build)


if __name__ == "__main__":
    main()
