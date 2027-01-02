"""Cases of the comparison with AORSA: one table of settings, written as the input of each code,
and for MILCA once more with the tensor at the wave number of the field (field.nml), as in AORSA.

Usage: cases.py CASE MODES DIRECTORY [PROCESSES_X PROCESSES_Y]
"""
import sys
from pathlib import Path

import numpy as np

# Tokamak of medium size, circular-elliptic Solov'ev surfaces, wall and edge at rho = 1, antenna
# inside of it. Profiles: edge + (axis - edge)*(1 - rho^2)
PLASMA = dict(major=1.67, minor=0.5, elongation=1.3, field=2.5, q=2.08, rho_antenna=0.95,
              width=0.03, height=0.5)
H, D, HE3 = ("H", 1, 1.0), ("D", 1, 2.0), ("He3", 2, 3.0)
# Frequency [MHz], toroidal mode number, electron density [m^-3] and temperature [eV] on the axis
# and at the edge, majority, and the shares n_s/n_e and temperatures of the other ions
CASES = {
    "minority": dict(f=38.0, n=12, ne=(5e19, 1e19), te=(3000.0, 300.0), major_ion=D,
                     others=[(H, 0.05, (3000.0, 300.0))]),
    "second": dict(f=76.0, n=12, ne=(5e19, 1e19), te=(6000.0, 300.0), major_ion=D,
                   others=[(H, 0.10, (6000.0, 300.0))]),
    "he3": dict(f=25.4, n=8, ne=(5e19, 1e19), te=(3000.0, 300.0), major_ion=D,
                others=[(HE3, 0.03, (3000.0, 300.0))]),
    "three-ion": dict(f=25.4, n=8, ne=(5e19, 1e19), te=(3000.0, 300.0), major_ion=H,
                      others=[(D, 0.28, (3000.0, 300.0)), (HE3, 0.005, (3000.0, 300.0))]),
}
# Antenna away from the wall: next to it the result of AORSA depends on the place of the metal between its points.
# Collisions of all species, without which the power of the electrons in AORSA does not converge
INNER = dict(rho_antenna=0.75, width=0.08)
CASES["three-ion-inner"] = dict(CASES["three-ion"], plasma=dict(PLASMA, **INNER), collisions=0.05, electrons=0.05)
# Half the size at the density and toroidal mode that keep the fast wave the same in units of the size
SMALL = dict(major=0.835, minor=0.25, height=0.25)
CASES["three-ion-small"] = dict(CASES["three-ion-inner"], ne=(2e20, 4e19), plasma=dict(PLASMA, **INNER, **SMALL))
# Mass number of AORSA times its proton mass, over the atomic mass unit
PROTON = 1.67e-27/1.66053906892e-27
HARMONICS = 4
# Rate of the ions over omega. Without it the resonance of a wave across the field has no width and
# no mesh resolves it
COLLISIONS = 0.02


def species(case):
    rest = 1 - sum(ion[1]*share for ion, share, _ in case["others"])
    return [(case["major_ion"], rest/case["major_ion"][1], case["te"])] + case["others"]


def profile(ends, rho):
    return ends[1] + (ends[0] - ends[1])*(1 - rho**2)


def milca(case, modes, extra=""):
    p, ions = case.get("plasma", PLASMA), species(case)
    rho = [i/200 for i in range(201)]
    lines = [f" major={p['major']}, minor={p['minor']}, elongation={p['elongation']}",
             f" field={-p['field']}, safety={-p['q']}, wall=1, decay=0.02",
             " name='e'," + ",".join(f"'{i[0][0]}'" for i in ions),
             " charge=-1," + ",".join(str(i[0][1]) for i in ions),
             " mass=0," + ",".join(repr(i[0][2]*PROTON) for i in ions),
             f" collisions={case.get('electrons', 0)},"
             + ",".join(str(case.get("collisions", COLLISIONS)) for _ in ions),
             " harmonics=2," + ",".join(str(HARMONICS) for _ in ions)]
    for s, (share, t) in enumerate([(1, case["te"])] + [(i[1], i[2]) for i in ions], 1):
        lines.append(f" density(1:201,{s})=" + ",".join(
            f"{share*profile(case['ne'], x):.12e}" for x in rho))
        lines.append(f" temperature(1:201,{s})=" + ",".join(f"{profile(t, x):.9e}" for x in rho))
    lines += [f" frequency={case['f']}e6, toroidal={-case['n']}, power=1",
              f" antenna_rho={p['rho_antenna']}, antenna_width={p['width']}",
              f" antenna_height={p['height']}, modes={modes},{modes}, shells=20", extra]
    return "&waves\n" + "\n".join(lines) + "\n/\n"


def box(p):
    """Smallest and largest R and largest Z of the edge."""
    s = (p["major"] + p["minor"])**2 - p["major"]**2
    t = np.linspace(0, np.pi, 20001)
    r = np.sqrt(p["major"]**2 + s*np.cos(t))
    return r[-1], r[0], (p["elongation"]*s*np.sin(t)/(2*r)).max()


def eqdsk(p, n=257):
    """The Solov'ev equilibrium of the cases as a G-EQDSK file, in which AORSA reads its field. Its
    own Solov'ev branch (igeom = 2) uses the grid and the size before they are set."""
    r0, k, b0 = (p[x] for x in ("major", "elongation", "field"))
    q0 = p["q"]/k
    inner, outer, top = box(p)
    left, width, height = inner - 0.1, outer - inner + 0.2, 2*top + 0.2
    r, z = np.linspace(left, left + width, n), np.linspace(-height/2, height/2, n)
    flux = b0/(2*q0)*((r[None, :]*z[:, None]/(r0*k))**2 + ((r**2 - r0**2)**2)[None, :]/(4*r0**2))
    edge = b0/(2*q0)*((r0 + p["minor"])**2 - r0**2)**2/(4*r0**2)
    # q = F/(2 pi) int dtheta J/R^2 with R^2 = R0^2 + s cos t, 2 R Z/k = s sin t
    t = 2*np.pi*(np.arange(2000) + 0.5)/2000
    s = np.sqrt(np.linspace(0, 1, n))[:, None]*((r0 + p["minor"])**2 - r0**2)
    safety = (k*q0*r0**3/(r0**2 + s*np.cos(t))**1.5).mean(1)
    # Grad-Shafranov: R^2 dp/dpsi + F dF/dpsi = -Delta* psi/mu0 with constant F
    slope = -b0/(2*q0)*(2/(r0*k)**2 + 2/r0**2)/(4e-7*np.pi)
    pressure = slope*edge*(np.linspace(0, 1, n) - 1)
    current = 0.0
    numbers = [width, height, r0, left, 0, r0, 0, 0, edge, b0, current, 0, 0, r0, 0, 0, 0, edge, 0, 0]
    lines = ["".join(f"{x:16.9e}" for x in block[i:i + 5])
             for block in (numbers, [b0*r0]*n, pressure, [0]*n, [slope]*n, flux.ravel(), safety)
             for i in range(0, len(block), 5)]
    return f"{'solovev':48s}{0:4d}{n:4d}{n:4d}\n" + "\n".join(lines) + "\n"


def aorsa(case, modes, nprow, npcol):
    p, ions = case.get("plasma", PLASMA), species(case)
    inner, outer, top = box(p)
    margin = case.get("margin", 0.01)
    v = dict(
        # eqtype: collisions inside of rho = 1 only if it is not 'tokamak'. nzfun = 0: Z function without
        # the change of the gyrofrequency along the orbit, which MILCA does not have
        eqtype="'other'", igeom=5, eqdsk="'eqdsk'", n_prof_flux=0, iprofile=3, nboundary=1, psilim=1.0, psimol=1.0,
        rwleft=inner - margin, rwright=outer + margin, ytop=top + margin, ybottom=-top - margin,
        nmodesx=modes, nmodesy=modes, nprow=nprow, npcol=npcol,
        nphi_number=1, nphi_array=case["n"], freqcy=case["f"]*1e6, prfin=1e6,
        i_antenna=0, curved_ant=".true.", rant=0.0, yant=0.0, antlen=p["height"],
        psiant=p["rho_antenna"]**2, dpsiant0=2*p["rho_antenna"]*p["width"],
        lmax=HARMONICS, lmaxe=2, isigma=1, nzfun=0, upshift=1, damping=0.0, delta0=0.0,
        xnuomi=case.get("collisions", COLLISIONS), xnuome=float(case.get("electrons", 0)),
        nwdot=0, nnode_local=0, nnode_overlap=0, iql=0, use_new_wdot=".false.",
        # The absent slow species gives 0 times overflow in its Bessel functions at the default energy
        nzeta_wdote=51, nzeta_wdoti=51, eslowev=1000.0,
        xn0=case["ne"][0], xnlim=case["ne"][1], alphan=1.0, betan=2.0,
        te0=case["te"][0], telim=case["te"][1], alphate=1.0, betate=2.0,
        ti0=case["te"][0], tilim=case["te"][1], alphati=1.0, betati=2.0,
        amu1=ions[0][0][2], z1=float(ions[0][0][1]))
    for k in range(2, 7):
        ion, share, t = ions[k - 1] if k <= len(ions) else (("-", 1, 2.0), 0.0, case["te"])
        v.update({f"amu{k}": ion[2], f"z{k}": float(ion[1]), f"xn{k}": share*case["ne"][0],
                  f"xn{k}lim": share*case["ne"][1], f"alphan{k}": 1.0, f"betan{k}": 2.0,
                  f"ti0{k}": t[0], f"ti{k}lim": t[1], f"alphati{k}": 1.0, f"betati{k}": 2.0})
    return " &aorsa2din\n" + "".join(f" {k} = {x},\n" for k, x in v.items()) + " /\n &state\n /\n"


if __name__ == "__main__":
    name, modes, directory = sys.argv[1], int(sys.argv[2]), Path(sys.argv[3])
    rows, columns = (int(x) for x in sys.argv[4:6]) if len(sys.argv) > 5 else (2, 2)
    directory.mkdir(parents=True, exist_ok=True)
    (directory/"milca.nml").write_text(milca(CASES[name], modes))
    (directory/"field.nml").write_text(milca(CASES[name], modes, " centred=.false."))
    (directory/"eqdsk").write_text(eqdsk(CASES[name].get("plasma", PLASMA)))
    (directory/"aorsa2d.in").write_text(aorsa(CASES[name], modes, rows, columns))
