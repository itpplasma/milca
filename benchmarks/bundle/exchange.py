"""The exchange of plasma bundles against the open readers of other projects.

python -I exchange.py BUILD WORK, with BUILD the directory of milca_bundle. Needs imas-python, omas and
numpy. The public files of TORAX are downloaded into WORK.
"""
import math
import pathlib
import re
import subprocess
import sys
import urllib.request
import warnings

import numpy as np

warnings.filterwarnings("ignore")
import imas  # noqa: E402
from omas.omas_physics import cocos_transform  # noqa: E402

COMMIT = "3c313a235a0b1370a638658c7ee5fb0a3ca88332"
SOURCE = f"https://raw.githubusercontent.com/google-deepmind/torax/{COMMIT}/torax/data/third_party/"
FILES = ["geo/iterhybrid_cocos02.eqdsk", "geo/iterhybrid_cocos11.eqdsk", "geo/iterhybrid_cocos17.eqdsk",
         "geo/STEP_SPP_001_ECHD_ftop.eqdsk", "imas/STEP_SPP_001_ECHD_ftop.nc",
         "imas/ITERhybrid_COCOS17_IDS_ddv4.nc"]
CONVENTIONS = [*range(1, 9), *range(11, 19)]
build, work = (pathlib.Path(a).resolve() for a in sys.argv[1:3])
EXAMPLE = pathlib.Path(__file__).resolve().parents[2] / "examples/bundle/tokamak"
failed = False


def report(name, value, limit):
    global failed
    ok = value <= limit
    failed |= not ok
    print(f"| {name} | {value:.1e} | {limit:.1e} | {'yes' if ok else 'NO'} |")


def milca(*arguments):
    done = subprocess.run([build / "milca_bundle", *map(str, arguments)], capture_output=True, text=True)
    return done.returncode, done.stdout + done.stderr


def must(*arguments):
    code, text = milca(*arguments)
    if code:
        sys.exit(text)


def eqdsk(path):
    """Header line, 20 numbers, profiles f p ff' p', psi, q and the rest as written"""
    lines = path.read_text().splitlines()
    nr, nz = map(int, lines[0].split()[-2:])
    need = 20 + 5*nr + nr*nz
    values, k = [], 1
    while len(values) < need:
        # A new array starts on a new line, and a line may be short at the end of one
        values += [float(lines[k][i:i + 16]) for i in range(0, len(lines[k].rstrip()), 16)]
        k += 1
    v = np.array(values)
    split = np.split(v, np.cumsum([20, nr, nr, nr, nr, nr*nz]))
    return lines[0], dict(zip(["head", "f", "p", "ff", "pp", "psi", "q"], split)), lines[k:]


def write(path, parts):
    header, arrays, rest = parts
    with open(path, "w") as file:
        print(header, file=file)
        for name in ["head", "f", "p", "ff", "pp", "psi", "q"]:
            v = arrays[name]
            for i in range(0, len(v), 5):
                print("".join(f"{x:16.9E}" for x in v[i:i + 5]), file=file)
        print("\n".join(rest), file=file)


def transformed(parts, source, target):
    """By the factors of OMAS"""
    header, a, rest = parts
    c = cocos_transform(source, target)
    b = {k: v.copy() for k, v in a.items()}
    for k in (7, 8, 11, 17):
        b["head"][k] *= c["PSI"]
    b["head"][9] *= c["BT"]
    b["head"][10] *= c["IP"]
    for name, key in [("f", "F"), ("ff", "F_FPRIME"), ("pp", "PPRIME"), ("psi", "PSI"), ("q", "Q")]:
        b[name] *= c[key]
    return header, b, rest


def slices(path):
    with imas.DBEntry(str(path), "r") as entry:
        return entry.get("equilibrium", autoconvert=False).time_slice[0]


def content(path):
    s = slices(path)
    return {"psi": np.array(s.profiles_2d[0].psi), "q": np.array(s.profiles_1d.q), "f": np.array(s.profiles_1d.f),
            "pp": np.array(s.profiles_1d.dpressure_dpsi), "ff": np.array(s.profiles_1d.f_df_dpsi),
            "psi1": np.array(s.profiles_1d.psi), "ip": np.array([float(s.global_quantities.ip)])}


def distance(a, b):
    return max(np.max(np.abs(a[k] - b[k]))/np.max(np.abs(b[k])) for k in a)


def group(text, name):
    """Variables of a namelist group"""
    body = re.search(rf"^&{name}\n(.*?)^/", text, re.S | re.M).group(1)
    return {k: v.split() for k, v in re.findall(r"^  (\w+) =(.*?)(?=^  \w+ =|\Z)", body, re.S | re.M)}


def numbers(values):
    return np.array([float(v) for v in values])


def cartesian(position, components):
    """Vector with the components R, phi, Z at a position R, phi, Z"""
    phi = position[1]
    r, t, z = components
    return np.array([r*math.cos(phi) - t*math.sin(phi), r*math.sin(phi) + t*math.cos(phi), z])


work.mkdir(parents=True, exist_ok=True)
for name in FILES:
    target = work/pathlib.Path(name).name
    if not target.exists():
        urllib.request.urlretrieve(SOURCE + name, target)

print("| Check | Largest relative difference | Limit | Passed |\n|---|---|---|---|")
# The export as imas-python sees it
out = work/"example.nc"
must("export", EXAMPLE, out)
text = (EXAMPLE/"bundle.nml").read_text()
with imas.DBEntry(str(out), "r") as entry:
    for name in ["equilibrium", "core_profiles", "core_sources", "nbi", "ec_launchers", "ic_antennas", "wall"]:
        entry.get(name, autoconvert=False).validate()
    profiles = entry.get("core_profiles").profiles_1d[0]
    beam = entry.get("nbi").unit[0]
    launcher = entry.get("ec_launchers").beam[0]
given = group(text, "profiles")
report("imas-python reads the electron density", np.max(np.abs(
    np.array(profiles.electrons.density)/numbers(given["density"]) - 1)), 1e-15)
report("imas-python reads the electron temperature", np.max(np.abs(
    np.array(profiles.electrons.temperature)/numbers(given["temperature"]) - 1)), 1e-15)
report("charge of the exported ions by imas-python", np.max(np.abs(sum(
    float(ion.element[0].z_n)*np.array(ion.density_thermal) for ion in profiles.ion)
    / (0.44 + 0.44 + 0.08 + 0.04)/np.array(profiles.electrons.density) - 1)), 1e-14)
# Direction of the wave by the definitions of the dictionary: steering_angle_pol = atan2(-k_Z, -k_R),
# steering_angle_tor = asin(k_phi/k)
g = group(text, "launcher")
a, p = float(g["toroidal_angle"][0]), float(g["poloidal_angle"][0])
position = numbers(g["position"])
# Of the bundle: 0, 0 points to the axis of the torus, then to larger phi, then up
ours = cartesian(position, [-math.cos(p)*math.cos(a), math.cos(p)*math.sin(a), math.sin(p)])
tor, pol = float(launcher.steering_angle_tor[0]), float(launcher.steering_angle_pol[0])
theirs = cartesian([float(launcher.launching_position.r[0]), float(launcher.launching_position.phi[0])],
                   [-math.cos(tor)*math.cos(pol), math.sin(tor), -math.cos(tor)*math.sin(pol)])
report("direction of the launcher", np.linalg.norm(ours - theirs), 1e-15)
# Distance of the beam from the axis of the torus from two points of its line
g = group(text, "beam")
a, p = float(g["toroidal_angle"][0]), float(g["poloidal_angle"][0])
position = numbers(g["position"])
d = cartesian(position, [-math.cos(p)*math.cos(a), math.cos(p)*math.sin(a), math.sin(p)])
x = np.array([position[0]*math.cos(position[1]), position[0]*math.sin(position[1])])
closest = abs(x[0]*d[1] - x[1]*d[0])/math.hypot(d[0], d[1])
beamlets = beam.beamlets_group[0]
report("tangency radius of the beam", abs(float(beamlets.tangency_radius)/closest - 1), 1e-15)
report("sense of the beam", abs(int(beamlets.direction) - math.copysign(1, x[0]*d[1] - x[1]*d[0])), 0)

# The same plasma in the 16 conventions by OMAS, exported by us to COCOS 17
original = eqdsk(EXAMPLE/"equilibrium.eqdsk")
reference, worst = None, 0
for cocos in CONVENTIONS:
    path, target = work/f"c{cocos}.eqdsk", work/f"c{cocos}"
    write(path, transformed(original, 1, cocos))
    must("import", path, target, "--cocos", cocos)
    must("export", target, work/f"c{cocos}.nc")
    here = content(work/f"c{cocos}.nc")
    if reference is None:
        reference = transformed(original, 1, 17)[1]
        reference = {k: reference[k] for k in ("psi", "q", "f", "pp", "ff")}
    here["psi"] = here["psi"].T.ravel()
    # imas-python keeps (R, Z), the file has R running first
    worst = max(worst, distance({k: here[k] for k in reference}, reference))
report("16 conventions by OMAS against ours", worst, 1e-9)

# Files of other codes
runs = {}
for cocos in ("02", "11", "17"):
    must("import", work/f"iterhybrid_cocos{cocos}.eqdsk", work/f"i{cocos}", "--cocos", int(cocos))
    must("export", work/f"i{cocos}", work/f"i{cocos}.nc")
    runs[cocos] = content(work/f"i{cocos}.nc")
# The authors turned current and field of the COCOS 11 file, which leaves q alone
turned = {k: v if k == "q" else -v for k, v in runs["11"].items()}
report("ITER hybrid, CHEASE in COCOS 11, turned, and 2", distance(turned, runs["02"]), 1e-8)
report("ITER hybrid, CHEASE in COCOS 17 and 2", distance(runs["17"], runs["02"]), 1e-8)
must("import", work/"ITERhybrid_COCOS17_IDS_ddv4.nc", work/"ids")
must("export", work/"ids", work/"ids.nc")
a, b = slices(work/"ids.nc"), slices(work/"ITERhybrid_COCOS17_IDS_ddv4.nc")
report("ITER hybrid, flux of the IMAS file of CHEASE", np.max(np.abs(np.array(a.profiles_2d[0].psi)
       - np.array(b.profiles_2d[0].psi)))/np.max(np.abs(np.array(b.profiles_2d[0].psi))), 1e-8)

# Files that contradict their convention
code, text = milca("check", work/"STEP_SPP_001_ECHD_ftop.nc")
report("STEP of JETTO refused as COCOS 17", float(not (code and "cocos = 11" in text)), 0)
must("import", work/"STEP_SPP_001_ECHD_ftop.nc", work/"step", "--cocos", 11)
must("export", work/"step", work/"step.nc")
a, b = content(work/"step.nc"), slices(work/"STEP_SPP_001_ECHD_ftop.nc")
report("STEP of JETTO, flux of the IMAS file turned", np.max(np.abs(a["psi"] + np.array(b.profiles_2d[0].psi)))
       / np.max(np.abs(a["psi"])), 1e-8)
report("STEP of JETTO, current", abs(a["ip"][0]/float(b.global_quantities.ip) - 1), 1e-8)
sys.exit(failed)
