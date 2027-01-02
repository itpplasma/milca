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

import netCDF4
import numpy as np

warnings.filterwarnings("ignore")
import imas  # noqa: E402
from omas.omas_physics import cocos_transform  # noqa: E402

COMMIT = "3c313a235a0b1370a638658c7ee5fb0a3ca88332"
SOURCE = f"https://raw.githubusercontent.com/google-deepmind/torax/{COMMIT}/torax/data/third_party/"
FILES = ["geo/iterhybrid_cocos02.eqdsk", "geo/iterhybrid_cocos11.eqdsk", "geo/iterhybrid_cocos17.eqdsk",
         "geo/STEP_SPP_001_ECHD_ftop.eqdsk", "imas/STEP_SPP_001_ECHD_ftop.nc",
         "imas/ITERhybrid_COCOS17_IDS_ddv4.nc"]
# Quasi-axisymmetric stellarator of Landreman and Paul 2022 at the size of a reactor, test file of SIMSOPT (MIT)
SIMSOPT = "https://raw.githubusercontent.com/hiddenSymmetries/simsopt/d6bea2bd62b76f46e0a3bbcdecf1944a35d5b92b/"
WOUT = "wout_LandremanPaul2021_QA_reactorScale_lowres_reference.nc"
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
if not (work/WOUT).exists():
    urllib.request.urlretrieve(SIMSOPT + "tests/test_files/" + WOUT, work/WOUT)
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
    for name in ["equilibrium", "core_profiles", "core_sources", "nbi", "ec_launchers", "ic_antennas", "wall",
                 "coils_non_axisymmetric"]:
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

# Coils and a mesh, and a stellarator on a grid, with the points of the files read here
def coil_file(path):
    """Corners of every closed line in the format of MAKEGRID, the last one equals the first"""
    lines, corners = [], []
    for line in path.read_text().splitlines()[3:]:
        words = line.split()
        if len(words) < 4:
            break
        corners.append([float(w) for w in words[:3]])
        if len(words) > 4:
            lines.append(np.array(corners))
            corners = []
    return lines


def octahedron(path, centre, size):
    """Binary STL file with 8 triangles"""
    ends = [np.array(centre) + size*s*np.eye(3)[k] for k in range(3) for s in (1, -1)]
    facets = [[ends[i], ends[2 + j], ends[4 + k]] for i in range(2) for j in range(2) for k in range(2)]
    with open(path, "wb") as file:
        file.write(b" "*80 + np.array([len(facets)], "<u4").tobytes())
        for f in facets:
            file.write(np.zeros(3, "<f4").tobytes() + np.array(f, "<f4").tobytes() + bytes(2))
    return np.array(facets, "<f4").astype(float)


with imas.DBEntry(str(out), "r") as entry:
    coils = entry.get("coils_non_axisymmetric").coil
    worst = 0
    for coil, corners in zip(coils, coil_file(EXAMPLE/"coils.tokamak"), strict=True):
        e = coil.conductor[0].elements
        for name, given in (("start_points", corners[:-1]), ("end_points", corners[1:])):
            r, phi, z = (np.array(getattr(getattr(e, name), x)) for x in ("r", "phi", "z"))
            worst = max(worst, np.max(np.abs(np.stack([r*np.cos(phi), r*np.sin(phi), z], 1) - given)))
report("coils by imas-python, m", worst, 1e-14)
mesh = work/"mesh"
mesh.mkdir(exist_ok=True)
facets = octahedron(mesh/"block.stl", [0, 0, 0], 20)
(mesh/WOUT).write_bytes((work/WOUT).read_bytes())
(mesh/"bundle.nml").write_text(f"""&bundle version = 1 device = 'stellarator' title = 'quasi-axisymmetric' /
&equilibrium file = '{WOUT}' /
&wall name = 'block' file = 'block.stl' /
""")
must("export", mesh, work/"mesh.nc")
with imas.DBEntry(str(work/"mesh.nc"), "r") as entry:
    for name in ("equilibrium", "wall"):
        entry.get(name, autoconvert=False).validate()
    space = entry.get("wall").description_ggd[0].grid_ggd[0].space[0].objects_per_dimension
    points = np.array([list(o.geometry) for o in space[0].object], float)
    nodes = np.array([list(o.nodes) for o in space[2].object], int)
    report("mesh by imas-python, m", np.max(np.abs(points[nodes - 1] - facets)), 0)
    equilibrium = entry.get("equilibrium")
    grid = equilibrium.grids_ggd[0].grid[0].space[0].objects_per_dimension
    points = np.array([list(o.geometry) for o in grid[0].object], float)
    cells = np.array([list(o.nodes) for o in grid[3].object], int) - 1
    ggd = equilibrium.time_slice[0].ggd[0]
    field = np.stack([np.array(getattr(ggd, f"b_field_{x}")[0].values) for x in ("r", "phi", "z")], 1)
with netCDF4.Dataset(work/WOUT) as file:
    v = {k: np.array(file[k]) for k in ("xm", "xn", "rmnc", "zmns", "xm_nyq", "xn_nyq", "bmnc", "volume_p", "ns")}
points, field = (x.reshape(-1, 48, 24, 3) for x in (points, field))
theta = 2*np.pi*np.arange(48)/48
s_half = (np.arange(1, v["ns"]) - 0.5)/(v["ns"] - 1)
largest = {"R": 0, "B": 0}
for k in range(0, len(points), 7):
    angle = np.outer(theta, v["xm"]) - 2*np.pi*k/len(points)*v["xn"]
    r = np.cos(angle) @ v["rmnc"][-1]
    largest["R"] = max(largest["R"], np.max(np.abs(r - points[k, :, -1, 0])))
    angle = np.outer(theta, v["xm_nyq"]) - 2*np.pi*k/len(points)*v["xn_nyq"]
    for i in (8, 16, 22):
        b = np.cos(angle) @ np.array([np.interp((i/24)**2, s_half, c) for c in v["bmnc"][1:].T])
        largest["B"] = max(largest["B"], np.max(np.abs(np.linalg.norm(field[k, :, i - 1], axis=1)/b - 1)))
report("edge of the stellarator against its Fourier series, m", largest["R"], 1e-9)
report("field strength against that of VMEC on the half mesh", largest["B"], 1e-3)
# Cells as sums of six tetrahedra. The outer chords leave out (2 pi/48)^2/6 of the cross section
corner = np.concatenate([points.reshape(-1, 3)])[cells]
xyz = np.stack([corner[..., 0]*np.cos(corner[..., 1]), corner[..., 0]*np.sin(corner[..., 1]), corner[..., 2]], -1)
volume = sum(np.abs(np.einsum("ij,ij->i", xyz[:, b] - xyz[:, a], np.cross(xyz[:, c] - xyz[:, a], xyz[:, d] - xyz[:, a]))).sum()/6
             for a, b, c, d in ((0, 1, 2, 6), (0, 2, 3, 6), (0, 3, 7, 6), (0, 7, 4, 6), (0, 4, 5, 6), (0, 5, 1, 6)))
report("volume of the cells against VMEC", abs(volume/v["volume_p"]/(1 - 1/24**2) - 1), 0.01)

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
