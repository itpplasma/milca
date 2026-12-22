"""STELLGAP continuum (cos basis, flat density) of a boozmn file.

Usage: STELLGAP_TOOLS=<dir> run_stellgap.py CASE.toml WORK_DIR
STELLGAP_TOOLS holds xmetric, xstgap and xpost (README.md). Writes
WORK_DIR/stellgap_<case>/stellgap_continuum.npz with s as STELLGAP labels it and the
sorted branches in kHz.
"""
import os
import shutil
import subprocess
import sys
import tomllib
from collections import defaultdict
from pathlib import Path

import numpy as np

tools = Path(os.environ["STELLGAP_TOOLS"])
case_path = Path(sys.argv[1]).resolve()
case = tomllib.loads(case_path.read_text())
root = Path(sys.argv[2]).resolve()
work = root / f"stellgap_{case_path.stem}"
shutil.rmtree(work, ignore_errors=True)
work.mkdir()
ext = "case"
shutil.copy(root / case["boozmn"], work / f"boozmn_{ext}.nc")

harmonics = np.array(case["harmonics"], dtype=int)
by_n = defaultdict(list)
for m, n in harmonics:
    by_n[n].append(m)
for n, ms in by_n.items():
    if sorted(ms) != list(range(min(ms), max(ms) + 1)):
        raise ValueError(f"STELLGAP needs a contiguous m range for n = {n}")
ith, izt = case["stellgap_grid"]
(work / "fourier.dat").write_text(f"{case['nfp']} {ith} {izt} {case['mode_family']}\n{len(by_n)}\n"
                                  + "".join(f" {n} {min(ms)} {max(ms)}\n" for n, ms in by_n.items()))
proton = 1.67e-27
(work / "plasma.dat").write_text(
    "&plasma_input\n"
    f" ion_to_proton_mass = {case['density'] / proton / 1e19!r}, ion_density_0 = 1.0e+19,\n"
    " ion_profile = 2, jdqz_data = T, egnout_form = \"asci\",\n"
    " nion = 1.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0,\n"
    " aion = 0.0, bion = 1.0, cion = 1.0,\n/\n")


def run(*argv):
    with open(work / "run.log", "a") as log:
        subprocess.run([str(a) for a in argv], cwd=work, check=True, stdout=log, stderr=subprocess.STDOUT)


run(tools / "xmetric", ext, "-itheta", ith, "-izeta", izt)
metric = (work / "tae_data_boozer").read_bytes()
(work / "tae_data_boozer").write_bytes(b"F\n" + metric)
# xmetric writes the full surfaces 2 .. ns - 1, averaging neighbouring half surfaces.
from netCDF4 import Dataset  # noqa: E402
with Dataset(work / f"boozmn_{ext}.nc") as ds:
    surfaces = int(ds["ns_b"][...]) - 2
run(tools / "xstgap", surfaces, case.get("stellgap_fine", 300))
run(tools / "xpost")
post = np.loadtxt(work / "alfven_post", skiprows=1)
nb = len(harmonics)
s = post[::nb, 0]
khz = np.sort(post[:, 1].reshape(-1, nb), axis=1)
np.savez_compressed(work / "stellgap_continuum.npz", s=s, khz=khz)
print(work / "stellgap_continuum.npz", khz.shape)
