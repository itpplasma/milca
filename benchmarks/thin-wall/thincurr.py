"""Decay times and response to a coil from ThinCurr (Open FUSION Toolkit 26.12).

usage: python3 thincurr.py MESH OUTPUT
MESH from meshes.py. The surface resistance is 2e-5 Ohm. OUTPUT gets the first 100 decay times in seconds and
the flux through a loop per ampere in a coil at 1 kHz, without the direct flux, with real and imaginary part.
Coil and loop are circles with the radius 0.4 m at z = 1.6 m and 1.8 m round the point (3 m, 0, 0) for the
tori and round the origin with z = 0.3 m and 0.5 m for the plate, z = 1 m and 1.2 m for the cylinder.
"""
import os
import sys
import tempfile

import numpy as np
from OpenFUSIONToolkit import OFT_env
from OpenFUSIONToolkit.ThinCurr import ThinCurr
from OpenFUSIONToolkit.ThinCurr._homology_cli import compute_homology
from OpenFUSIONToolkit.ThinCurr.meshing import write_ThinCurr_mesh
from OpenFUSIONToolkit.ThinCurr.sensor import flux_loop, save_sensors


def circle(center, points=80):
    angle = 2 * np.pi * np.arange(points + 1) / points
    return np.array(center) + 0.4 * np.stack([np.cos(angle), np.sin(angle), 0 * angle], 1)


def main():
    name, output = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
    with open(name) as f:
        nv, nt = (int(k) for k in f.readline().split())
        x = np.array([[float(k) for k in f.readline().split()] for _ in range(nv)])
        t = np.array([[int(k) for k in f.readline().split()] for _ in range(nt)]) - 1
    if x[:, 0].max() > 3:
        place = [(3, 0, 1.6), (3, 0, 1.8)]
    elif np.ptp(x[:, 2]) == 0:
        place = [(0, 0, 0.3), (0, 0, 0.5)]
    else:
        place = [(0, 0, 1.0), (0, 0, 1.2)]
    os.chdir(tempfile.mkdtemp())
    write_ThinCurr_mesh("bare.h5", x, t, np.ones(len(t), dtype=np.int32))
    compute_homology("bare.h5", "wall.h5")
    with open("coils.xml", "w") as f:
        f.write('<oft><thincurr><eta>2.0E-5</eta><icoils><coil_set name="DRIVE"><coil npts="81">\n')
        for p in circle(place[0]):
            f.write("%.16E, %.16E, %.16E\n" % tuple(p))
        f.write("</coil></coil_set></icoils></thincurr></oft>\n")
    save_sensors([flux_loop(circle(place[1]), "LOOP")], "loops.loc")
    model = ThinCurr(OFT_env(nthreads=int(os.environ.get("OMP_NUM_THREADS", "4"))))
    model.setup_model(mesh_file="wall.h5", xml_filename="coils.xml")
    model.compute_Lmat()
    model.compute_Rmat()
    time, _ = model.get_eigs(min(200, model.nelems - 2), True)
    coil = model.compute_Mcoil()
    loop, _, _ = model.compute_Msensor("loops.loc")
    drive = np.zeros((2, model.nelems))
    drive[0] = coil[0]
    current = model.compute_freq_response(fdriver=drive, freq=1e3, direct=True)
    flux = loop.T @ current.T if loop.shape[0] == model.nelems else loop @ current.T
    with open(output, "w") as f:
        f.write("%d unknowns, %d holes\n" % (model.nelems, model.nholes))
        f.write("%.10e %.10e\n" % tuple(np.ravel(flux)))
        np.savetxt(f, np.sort(time)[::-1][:100], "%.10e")


if __name__ == "__main__":
    main()
