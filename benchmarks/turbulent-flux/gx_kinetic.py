"""Nonlinear GX runs with kinetic and Boltzmann electrons on five stellarators without part in the choice of (I9) and on W7-X.

usage: gx_kinetic.py decks DIRECTORY NAME=WOUT ...
       gx_kinetic.py collect DIRECTORY > gx_kinetic.csv        needs netCDF4 and numpy

One directory per run, flux tube through the outboard side at r/a = 0.7, one poloidal turn. T_e = T_i, deuterium,
no collisions. GX needs magnetic fluctuations with kinetic electrons, so that beta = 1e-4. The fast waves of this beta
are unstable in ARIES-CS with the usual step (cfl = 0.9), linear as well, and stable with cfl = 0.4 or beta = 1e-3.
"""
import math
import pathlib
import shutil
import sys

# a/L_Ti, a/L_Te, a/L_n, kinetic electrons: those of stella.csv at which the devices differ most
DRIVES = [(3, 0, 0, True), (3, 0, 1.5, True), (3, 3, 1, True), (0, 3, 1, True), (3, 0, 0, False), (3, 0, 1.5, False)]


def deck(wout, drive, **change):
    ti, te, n, kinetic = drive
    count = 2 if kinetic else 1
    p = dict(ntheta=64, nx=80, ny=80, nhermite=16, nlaguerre=8, y0=21.0, t_max=300.0, dt=0.1, cfl=0.4) | change

    def row(*v):
        return "[" + ", ".join(str(float(a)) for a in v[:count]) + "]"

    return f"""debug = false
[Dimensions]
 ntheta = {p['ntheta']}
 nperiod = 1
 ny = {p['ny']}
 nx = {p['nx']}
 nhermite = {p['nhermite']}
 nlaguerre = {p['nlaguerre']}
 nspecies = {count}
[Domain]
 y0 = {p['y0']}
 boundary = "fix aspect"
[Physics]
 beta = {1e-4 if kinetic else 0.0}
 fbpar = 0.0
 nonlinear_mode = true
 ei_colls = false
[Time]
 dt = {p['dt']}
 t_max = {p['t_max']}
 cfl = {p['cfl']}
 scheme = "rk3"
[Initialization]
 init_field = "density"
 init_amp = 1.0e-3
 gaussian_init = true
[Geometry]
 geo_option = "vmec_c"
 vmec_file = "{wout}"
 alpha = 0.0
 npol_min = 1.0
 desired_normalized_toroidal_flux = 0.49
[species]
 z = {row(1, -1)}
 mass = {row(1, 2.724e-4)}
 dens = {row(1, 1)}
 temp = {row(1, 1)}
 tprim = {row(ti, te)}
 fprim = {row(n, n)}
 vnewk = {row(0, 0)}
 type = {'["ion", "electron"]' if kinetic else '["ion"]'}
[Boltzmann]
 add_Boltzmann_species = {'false' if kinetic else 'true'}
 Boltzmann_type = "electrons"
 tau_fac = 1.0
[Dissipation]
 closure_model = "none"
 hypercollisions = true
 hyper = true
 D_hyper = 0.05
[Restart]
 restart = false
 save_for_restart = true
[Diagnostics]
 nwrite = 100
 free_energy = true
 fluxes = true
 fields = false
 moments = false
"""


def collect(root):
    """Time averages over the second half of each run in the units and columns of stella.csv, thermal speed
    sqrt(2 T/m) in place of the sqrt(T/m) of GX. The error is that of the mean of ten parts of this half."""
    import netCDF4
    import numpy as np

    kind = {"kinetic": "kinetic", "boltzmann": "adiabatic"}  # words of stella.csv
    print("device,flux,electrons,tprim_i,tprim_e,fprim,value,error,end_time")
    for path in sorted(pathlib.Path(root).glob("*/gx.out.nc")):
        name, ti, te, n, electrons = path.parent.name.rsplit("_", 4)
        with netCDF4.Dataset(path) as data:
            time = data.groups["Grids"]["time"][:].filled()
            heat = data.groups["Diagnostics"]["HeatFlux_st"][:].filled()
        late = np.array_split(heat[time > time[-1] / 2], 10)
        means = np.array([part.mean(0) for part in late]) / (2 * math.sqrt(2))
        for i, flux in enumerate(("Qi", "Qe")[:heat.shape[1]]):
            print(f"{name},{flux},{kind[electrons]},{ti},{te},{n},{means[:, i].mean():.4g},"
                  f"{means[:, i].std(ddof=1) / math.sqrt(10):.2g},{time[-1]:.0f}")


def decks(root, items):
    for item in items:
        name, wout = item.split("=")
        for drive in DRIVES:
            d = root / "{}_{}_{}_{}_{}".format(name, *drive[:3], "kinetic" if drive[3] else "boltzmann")
            d.mkdir(parents=True, exist_ok=True)
            shutil.copy(wout, d / f"wout_{name}.nc")
            (d / "gx.in").write_text(deck(f"wout_{name}.nc", drive))


if __name__ == "__main__":
    if sys.argv[1] == "collect":
        collect(sys.argv[2])
    else:
        decks(pathlib.Path(sys.argv[2]), sys.argv[3:])
