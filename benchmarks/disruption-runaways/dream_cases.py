"""Current quench cases in DREAM (MIT, github.com/chalmersplasmatheory/DREAM, commit 536ad443).

Usage: dream_cases.py DREAM_HOME WORK [CASE ...] > dream.csv, with DREAM built in DREAM_HOME/build
Cylinder of 6.2 m and 2 m, wall at 2.15 m, 5.3 T, 15 MA with j ~ 1 - r^0.41, 1e20 m^-3 of deuterium
that stays ionised, neon or argon with rates of ionisation and recombination, fluid rates.
"""
import os
import sys
from pathlib import Path

import numpy as np

home, work = sys.argv[1:3]
os.environ["DREAMPATH"] = home
sys.path.insert(0, home + "/py")
import DREAM  # noqa: E402
from DREAM import DREAMSettings  # noqa: E402
import DREAM.Settings.CollisionHandler as Collisions  # noqa: E402
import DREAM.Settings.Equations.ColdElectronTemperature as Temperature  # noqa: E402
import DREAM.Settings.Equations.ElectricField as Field  # noqa: E402
import DREAM.Settings.Equations.IonSpecies as Ions  # noqa: E402
import DREAM.Settings.Equations.RunawayElectrons as Runaways  # noqa: E402
import DREAM.Settings.Solver as Solver  # noqa: E402

R0, A, WALL, B0, CURRENT = 6.2, 2.0, 2.15, 5.3, 15e6
START = 2e-5  # [s]
CHARGE = {"Ne": 10, "Ar": 18}


def run(name, impurity, n_impurity, n_hydrogen, hold, seed, nuclear, tmax, cells, steps, dreicer):
    ds = DREAMSettings()
    ds.collisions.collfreq_type = Collisions.COLLFREQ_TYPE_PARTIALLY_SCREENED
    ds.collisions.lnlambda = Collisions.LNLAMBDA_ENERGY_DEPENDENT
    grid = ds.radialgrid
    grid.setB0(B0)
    grid.setMinorRadius(A)
    grid.setMajorRadius(R0)
    grid.setWallRadius(WALL)
    grid.setNr(cells)
    r = np.linspace(0, A, 200)
    ds.eqsys.n_i.addIon(name="D", Z=1, iontype=Ions.IONS_PRESCRIBED_FULLY_IONIZED,
                        n=n_hydrogen, T=5.0, tritium=False)
    if nuclear:
        ds.eqsys.n_i.addIon(name="T", Z=1, iontype=Ions.IONS_PRESCRIBED_FULLY_IONIZED,
                            n=n_hydrogen / 2, T=5.0, tritium=True)
        ds.eqsys.n_i.getIon("D").n = ds.eqsys.n_i.getIon("D").n / 2
    ds.eqsys.n_i.addIon(name=impurity, Z=CHARGE[impurity], iontype=Ions.IONS_DYNAMIC,
                        n=n_impurity, T=5.0, init_equil=True)
    if hold:
        ds.eqsys.T_cold.setPrescribedData(5.0)
    else:
        ds.eqsys.T_cold.setType(Temperature.TYPE_SELFCONSISTENT)
        ds.eqsys.T_cold.setInitialProfile(5.0)
    ds.eqsys.j_ohm.setInitialProfile(1 - (r / A) ** 0.41, radius=r, Ip0=CURRENT)
    ds.eqsys.E_field.setType(Field.TYPE_SELFCONSISTENT)
    ds.eqsys.E_field.setBoundaryCondition(Field.BC_TYPE_PRESCRIBED, V_loop_wall_R0=0.0, R0=R0)
    re = ds.eqsys.n_re
    re.setAvalanche(Runaways.AVALANCHE_MODE_FLUID_HESSLOW)
    re.setEceff(Runaways.COLLQTY_ECEFF_MODE_SIMPLE)
    re.setDreicer(dreicer)
    re.setInitialProfile(density=seed)
    if nuclear:
        re.setTritium(True)
        re.setCompton(Runaways.COMPTON_RATE_ITER_DMS)
    ds.hottailgrid.setEnabled(False)
    ds.runawaygrid.setEnabled(False)
    ds.solver.setType(Solver.NONLINEAR)
    ds.solver.setMaxIterations(100)
    ds.solver.tolerance.set(reltol=1e-6)
    ds.other.include("fluid")
    if not hold:
        # The balance of heating and radiation needs time steps below that of the ionisation
        ds.timestep.setTmax(START)
        ds.timestep.setNt(4000)
        ds.timestep.setNumberOfSaveSteps(10)
        ds.output.setFilename(f"{work}/{name}_start.h5")
        DREAM.runiface(ds, f"{work}/{name}_start.h5", quiet=True)
        ds = DREAMSettings(ds)
        ds.fromOutput(f"{work}/{name}_start.h5")
        tmax -= START
    ds.timestep.setTmax(tmax)
    ds.timestep.setNt(steps)
    ds.timestep.setNumberOfSaveSteps(1000)
    ds.output.setFilename(f"{work}/{name}.h5")
    ds.save(f"{work}/{name}_settings.h5")
    return DREAM.runiface(ds, f"{work}/{name}.h5", quiet=True)


def quench_time(t, ohmic):
    crossing = []
    for level in (0.8 * ohmic[0], 0.2 * ohmic[0]):
        k = np.argmax(ohmic < level)
        crossing.append(np.interp(-level, -ohmic[k - 1:k + 1], t[k - 1:k + 1]))
    return (crossing[1] - crossing[0]) / 0.6


Path(work).mkdir(exist_ok=True)
cases = [
    # name, impurity, n_impurity, n_hydrogen, fixed 5 eV, seed [m^-3], tritium and Compton, duration
    ("neon_5eV", "Ne", 1e20, 1e20, True, 1e3, False, 0.1),
    ("argon_5eV", "Ar", 1e20, 1e20, True, 1e3, False, 0.1),
    ("neon_5eV_dreicer", "Ne", 1e20, 1e20, True, 0.0, False, 0.1),
    ("neon", "Ne", 1e20, 1e20, False, 1e3, False, 0.1),
    ("argon", "Ar", 1e20, 1e20, False, 1e3, False, 0.1),
    ("neon_nuclear", "Ne", 1e20, 1e20, False, 0.0, True, 0.1),
    ("neon_deuterium", "Ne", 8e18, 8e20, False, 0.0, True, 0.15),
]
wanted = sys.argv[3:]
cells, steps = 40, 20000
print("case,quench_time_s,runaway_A,late_axis_field_V_m,axis_temperature_eV,mean_charge")
for name, impurity, nz, nh, hold, seed, nuclear, tmax in cases:
    if wanted and name not in wanted:
        continue
    dreicer = (Runaways.DREICER_RATE_CONNOR_HASTIE if name.endswith("dreicer")
               else Runaways.DREICER_RATE_DISABLED)
    do = run(name, impurity, nz, nh, hold, seed, nuclear, tmax, cells, steps, dreicer)
    # The first record has no ohmic current yet
    ohmic, runaway = do.eqsys.j_ohm.current()[1:], do.eqsys.j_re.current()[1:]
    t = do.grid.t[1:]
    middle = np.searchsorted(t, 1e-3)
    ne = do.eqsys.n_cold[middle, 0]
    print(f"{name},{quench_time(t, ohmic):.5e},{runaway.max():.5e},"
          f"{do.eqsys.E_field[-1, 0]:.4f},{do.eqsys.T_cold[middle, 0]:.4f},{(ne - nh) / nz:.4f}", flush=True)
