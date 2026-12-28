"""Copy of a VMEC file with another field strength on the axis. The surfaces stay the same."""

import shutil

import netCDF4

LINEAR = (
    "bmnc",
    "bsubumnc",
    "bsubvmnc",
    "bsubsmns",
    "bsupumnc",
    "bsupvmnc",
    "phi",
    "phipf",
    "phips",
    "chi",
    "chipf",
    "buco",
    "bvco",
    "b0",
    "volavgB",
    "rbtor",
    "rbtor0",
    "ctor",
    "jcuru",
    "jcurv",
)


def scaled_wout(source, target, field):
    """Writes target with |B| = field [T] on the axis. Returns the minor radius [m]"""
    shutil.copy(source, target)
    with netCDF4.Dataset(target, "a") as f:
        scale = field / abs(float(f["b0"][...]))
        for name in LINEAR:
            if name in f.variables:
                f[name][...] = f[name][...] * scale
        return float(f["Aminor_p"][...])
