"""Inputs of fast_ion_cases, CGYRO and GS2 for the same local plasmas with fast ions (README.md).

usage: cases.py SET milca FILE | cases.py SET (cgyro | gs2 | gx | tube) DIRECTORY [KEY=VALUE ...]

Lengths over the minor radius a, temperatures over T_e, densities over n_e, masses over that of deuterium,
speeds over c_s = (T_e/m_D)^(1/2), k_y over the gyroradius at c_s in the field B_unit.
"""
import copy
import math
import pathlib
import sys

ELECTRON = 1 / 3670.48


def species(charge, density, temperature, mass, length_n, length_t, **more):
    return dict(charge=charge, density=density, temperature=temperature, mass=mass, fprim=length_n, tprim=length_t,
                **more)


def neutral(fast, r_lti, r_lte, r_lne, major, ti=1.0):
    """Main ions that leave the plasma neutral, electrons, and fast ions with gradients over R."""
    fast = [dict(s, fprim=s["fprim"] / major, tprim=s["tprim"] / major) for s in fast]
    main = 1 - sum(s["charge"] * s["density"] for s in fast)
    slope = (r_lne / major - sum(s["charge"] * s["density"] * s["fprim"] for s in fast)) / main
    return [species(1, main, ti, 1, slope, r_lti / major),
            species(-1, 1, 1, ELECTRON, r_lne / major, r_lte / major)] + fast


# JET 73224 at rho = 0.33, table 1 of doi:10.1088/1741-4326/aaaf26. The table gives R = 3.1 m, neither a nor the shape
# of the surface. major = 3.1 takes a = 1 m
JET = dict(r=0.33, major=3.1, q=1.7, shear=0.5)
DEUTERIUM = species(1, 0.06, 9.8, 1, 14.8, 3.2)
HELIUM = species(2, 0.07, 6.9, 1.5, 1.6, 23.1)
TEMPERATURES = [4, 6.5, 9, 11.5, 14, 19, 24, 29, 34, 39]
# The paper gives neither the shape nor the length a. An elongated surface has B_unit = kappa B, so that beta drops by
# kappa^2. R/a is 3.1 for the half width of the plasma and 2.65 for the radius of its toroidal flux.
# nu* = 0.038 is nu = nu* (r/R)^1.5 v_te/(q R) = 0.015 c_s/a
BETA = 0.0033
VARIANTS = {"": {}, "kappa": dict(kappa=1.3), "aspect": dict(major=2.65), "collisions": dict(nu=0.015)}


def magnetic(change):
    return dict(change, beta=BETA / change.get("kappa", 1) ** 2)


def jet(name, fast, ky, nu=0.0, **surface):
    surface = JET | surface
    ions = neutral(fast, 9.3, 6.8, 1.3, surface["major"])
    ions[1]["nu"] = nu
    return dict(name=name, ky=ky, species=ions, **surface)


def sets():
    """Name of a set and its cases."""
    out = {k: [] for k in ("helium", "deuterium", "gradient", "spectrum", "magnetic", "transport", "steps", "parts", "strength", "transport-strength", "beta", "helium-long", "deuterium-long", "born", "boltzmann", "fields", "fields-long", "fields-steps", "nodes")}
    for key, fast in (("helium", HELIUM), ("deuterium", DEUTERIUM)):
        for variant, change in VARIANTS.items():
            def add(name, ions, **more):
                out[key].append(jet(f"{name} {variant}".strip(), ions, [0.5], **change, **more))
            add("none", [])
            add("dilution", [dict(fast, temperature=1e5)])
            for t in TEMPERATURES:
                add(f"T{t}", [dict(fast, temperature=t)])
                # Figure 4b
                if key == "helium":
                    out[key].append(jet(f"T{t} magnetic {variant}".strip(), [dict(fast, temperature=t)], [0.5],
                                        **magnetic(change)))
        # A longer line, as long as that of CGYRO within a quarter
        out[key + "-long"] = [dict(c, turns=9, points=288) for c in out[key]
                              if c["name"] == "none" or c["name"] in [f"T{t}" for t in TEMPERATURES]]
    for t in (5.5, 6, 12, 26):
        for slope in (13.03, 29.28, 53.89, 78.27, 127.26):
            out["gradient"].append(jet(f"T{t} {slope}", [dict(HELIUM, temperature=t, tprim=slope)], [0.5],
                                       centre="0.9,0.41", axes="1.5,0.4"))
    spectrum = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8]
    for name, fast in (("none", []), ("helium", [HELIUM]), ("deuterium", [DEUTERIUM]), ("both", [DEUTERIUM, HELIUM])):
        out["spectrum"].append(jet(name, fast, spectrum))
        out["magnetic"].append(jet(name, fast, spectrum, beta=BETA))
        # The equations of CGYRO with three fields, and the curvature drift in place of the fluctuation of |B|
        if name in ("none", "helium"):
            for kind, turns, change in (("", 9, dict(compression="T")), (" short", 5, dict(compression="T")),
                                        (" curvature", 9, {})):
                out["strength"].append(jet(name + kind, fast, spectrum, beta=BETA, turns=turns, points=32 * turns, **change))
    # Parts of the stabilisation: the ions left, their response, magnetic fluctuations, pressure gradient in the line
    fast = [DEUTERIUM, HELIUM]
    for name, ions, change in (("without", [], {}), ("dilution", [dict(s, temperature=1e5) for s in fast], {}),
                               ("response", fast, {}), ("fluctuations", fast, dict(beta=BETA, pressure=0)),
                               ("pressure", fast, dict(beta=BETA)), ("without magnetic", [], dict(beta=BETA))):
        out["parts"].append(jet(name, ions, [0.3, 0.4, 0.5], **change))
    # Nonlinear fluxes at 2 to 24 T_e, figure 5 of the same paper: R/L_Tf = 33 there also for q = 1
    hot = dict(HELIUM, tprim=33.0)
    for name, change in (("electrostatic", {}), ("magnetic", dict(beta=BETA)),
                         ("magnetic q=1", dict(beta=BETA, q=1.0)),
                         ("magnetic kappa", magnetic(VARIANTS["kappa"]))):
        for t in (5, 6.9, 9, 12, 15, 18, 21, 24):
            out["transport"].append(jet(f"{name} T{t}", [dict(hot if "q=1" in name else HELIUM, temperature=t)], [0.2],
                                        transport="T", turns=3, points=75, **change))
        out["transport"].append(jet(f"{name} none", [], [0.2], transport="T", turns=3, points=75, **change))
        if name == "magnetic":
            for ions in ([], [dict(HELIUM, temperature=6.9)], [dict(HELIUM, temperature=9)]):
                label = f"T{ions[0]['temperature']}" if ions else "none"
                out["transport-strength"].append(jet(f"{name} {label}", ions, [0.2], transport="T", turns=3, points=75,
                                                     compression="T", **change))
    # Fluxes against beta
    for beta in (0.0005, 0.001, 0.002, 0.0033, 0.0045):
        for label, ions in (("none", []), ("T6.9", [HELIUM]), ("T12", [dict(HELIUM, temperature=12)])):
            out["beta"].append(jet(f"beta{beta} {label}", ions, [0.2], transport="T", turns=3, points=75, beta=beta))
    # Steps of the line solver, each refined alone
    chosen = [c for c in out["helium"] if c["name"] in ("none", "T9", "T24", "T9 magnetic")]
    for step, change in {"base": {}, "energies": dict(energies=48), "pitch": dict(trapped=32, passing=16),
                         "points": dict(points=320), "turns": dict(turns=9, points=288)}.items():
        out["steps"] += [dict(c, name=f"{c['name']} {step}", **change) for c in chosen]
    # Energies of the fast ions in equal steps of ln E or as Gauss points
    for t in (5, 12, 20, 35):
        for rule in ("T", "F"):
            for n in (12, 24, 48):
                out["nodes"].append(jet(f"T{t} {'ln E' if rule == 'T' else 'Gauss'} {n}",
                                        [dict(HELIUM, temperature=t, fast=rule)], [0.5], energies=n))
    # With and without magnetic fluctuations on a line without pressure, where curvature and grad-B drift are equal and
    # codes without the fluctuation of |B| solve the same equations
    for name, fast in (("none", []), *((f"T{t}", [dict(HELIUM, temperature=t)]) for t in (4, 9, 11.5, 39))):
        out["fields"].append(jet(name, fast, [0.5], energies=48))
        out["fields"].append(jet(f"{name}-magnetic", fast, [0.5], beta=BETA, pressure=0, energies=48))
        out["fields-long"].append(jet(f"{name}-magnetic long", fast, [0.5], beta=BETA, pressure=0, turns=9, points=288))
    for step, change in {"base": {}, "energies": dict(energies=48), "points": dict(points=320),
                         "pitch": dict(trapped=32, passing=16), "turns13": dict(turns=13, points=416)}.items():
        out["fields-steps"].append(jet(f"T11.5-magnetic {step}", [dict(HELIUM, temperature=11.5)], [0.5], beta=BETA,
                                       pressure=0, **change))
    # Alpha particles in the Cyclone case, slowing down: table and figure 1 of doi:10.1088/1742-6596/775/1/012003
    for n in (0.0, 0.05, 0.1, 0.15, 0.2):
        for kind in ("slowing", "maxwellian"):
            ions = neutral([species(2, n, 1, 2, 3.0, 6.0)] if n else [], 6.0, 6.0, 3.0, 3.0)
            for s in ions[2:]:
                slowing_down(s, 350.0, ions)
                if kind == "maxwellian":
                    equivalent(s)
            for jump in (1, 0) if n and kind == "slowing" else (1,):
                out["born"].append(dict(r=0.5, major=3.0, q=1.4, shear=0.8, name=f"{kind}{'' if jump else '-smooth'}-{n}",
                                        ky=[0.3], jump=jump, species=ions))
    # The same with Boltzmann electrons, section 2.4 and figure 1 of doi:10.1017/S002237781400124X
    for n in (0.0, 0.01, 0.02, 0.05, 0.1, 0.15, 0.2):
        for kind in ("slowing", "maxwellian", "dilution"):
            ions = neutral([species(2, n, 1e6, 2, 2.2, 0.0)] if n else [], 6.9, 6.9, 2.2, 2.5)
            ions[1]["boltzmann"] = "T"
            for s in ions[2:] if kind != "dilution" else []:
                slowing_down(s, 350.0, ions)
                if kind == "maxwellian":
                    equivalent(s)
            # k_y over the gyroradius at (2 T/m)^(1/2), on the s-alpha line of the paper and on a circle
            for line, model in (("", "T"), (" circle", "F")):
                out["boltzmann"].append(dict(model=model, r=0.45, major=2.5, q=1.39, shear=0.8, name=f"{kind}-{n}{line}",
                                             ky=[0.3 / math.sqrt(2)], species=ions))
    return out


def slowing_down(s, birth, ions):
    """Distribution of ions born at an energy, with m v_c^2/2 from v_c^3 = 3 pi^(1/2)/4 v_te^3 sum m_e n_j Z_j^2/(m_j n_e)
    over all ions and equal Coulomb logarithms. tprim becomes the gradient of that energy."""
    weight = [(i["density"] * i["charge"] ** 2 / i["mass"], i["fprim"]) for i in ions if i["charge"] > 0]
    total = sum(w for w, _ in weight)
    electrons = next(i for i in ions if i["charge"] < 0)
    s["birth"] = birth
    s["critical"] = s["mass"] * (3 * math.sqrt(math.pi) / 4 * ELECTRON * total) ** (2 / 3) / ELECTRON
    s["tprim"] = electrons["tprim"] + 2 / 3 * (sum(w * g for w, g in weight) / total - electrons["fprim"])


def moments(s):
    """Two thirds of the mean energy of a slowing-down distribution."""
    y = (s["critical"] / s["birth"]) ** 1.5
    n = 20000
    x = [(i + 0.5) / n for i in range(n)]
    f = [v * v / (v**3 + y) for v in x]
    return 2 / 3 * s["birth"] * sum(a * v * v for a, v in zip(f, x)) / sum(f)


def equivalent(s):
    """Maxwellian of the same density and pressure; the gradient of its temperature follows that of E_c."""
    step = 1e-3
    up = dict(s, critical=s["critical"] * (1 + step))
    down = dict(s, critical=s["critical"] * (1 - step))
    t = moments(s)
    s["tprim"] *= (moments(up) - moments(down)) / (2 * step * t)
    s["temperature"] = t
    del s["birth"], s["critical"]


def milca(cases, path):
    with open(path, "w") as f:
        for c in cases:
            c = copy.deepcopy(c)
            ions = c.pop("species")
            name = c.pop("name")
            ky = ",".join(f"{k}" for k in c.pop("ky"))
            f.write(f"&surface name='{name}' ky={ky} species={len(ions)} "
                    + " ".join(f"{k}={v}" for k, v in c.items()) + " /\n")
            for i, s in enumerate(ions):
                s.setdefault("fast", "T" if i > 1 else "F")
                f.write("&ion " + " ".join(f"{k}={v}" for k, v in s.items()) + " /\n")


def cgyro(cases, root, **change):
    for c in cases:
        for ky in c["ky"]:
            d = pathlib.Path(root) / f"{c['name']}_{ky}"
            d.mkdir(parents=True, exist_ok=True)
            magnetic = c.get("beta", 0) > 0
            keys = dict(N_ENERGY=8, N_XI=24, N_THETA=32, N_RADIAL=8, N_FIELD=3 if magnetic else 1, E_MAX=8,
                        BETAE_UNIT=c.get("beta", 0), DELTA_T=0.005, MAX_TIME=150, PRINT_STEP=100, KY=ky,
                        NU_EE=0.0, COLLISION_MODEL=1, FREQ_TOL=0.0003, QUASINEUTRAL_FLAG=0, UP_THETA=1.0,
                        RMIN=c["r"], RMAJ=c["major"], Q=c["q"], S=c["shear"], KAPPA=c.get("kappa", 1),
                        S_KAPPA=c.get("s_kappa", 0), SHIFT=c.get("shift", 0), N_SPECIES=len(c["species"]), DELTA_T_METHOD=1)
            keys.update(change)
            for i, s in enumerate(c["species"], 1):
                keys.update({f"Z_{i}": s["charge"], f"DENS_{i}": s["density"], f"TEMP_{i}": s["temperature"],
                             f"MASS_{i}": s["mass"], f"DLNNDR_{i}": s["fprim"], f"DLNTDR_{i}": s["tprim"]})
            (d / "input.cgyro").write_text("".join(f"{k}={v}\n" for k, v in keys.items()))


def gs2(cases, root, **change):
    """k_y, frequencies and v_A in units of (2 T_e/m_D)^(1/2), k_y independent of the reference field. beta is that of
    the vacuum field at the centre, which is B_unit (1 - r^2/R^2)^(1/2) on a circle. The line has no pressure."""
    for c in cases:
        for ky in c["ky"]:
            if c.get("jump", 1) == 0:
                continue
            beta = c.get("beta", 0) / (1 - (c["r"] / c["major"]) ** 2)
            if beta > 0 and (c.get("pressure", 1) != 0 or c.get("kappa", 1) != 1):
                raise ValueError("magnetic fluctuations in GS2 only on a circle without pressure")
            d = pathlib.Path(root) / f"{c['name']}_{ky}"
            d.mkdir(parents=True, exist_ok=True)
            n = dict(ntheta=32, nperiod=3, negrid=16, ngauss=8, delt=0.05, nstep=4000)
            n.update(change)
            text = f"""&theta_grid_parameters
 ntheta={n['ntheta']} nperiod={n['nperiod']} rhoc={c['r']} rmaj={c['major']}
 r_geo={c['major']} qinp={c['q']} shat={c['shear']} shift={c.get('shift', 0)} akappa={c.get('kappa', 1)} akappri=0 tri=0 tripri=0 /
&theta_grid_knobs
 equilibrium_option="eik" /
&theta_grid_eik_knobs
 itor=1 iflux=0 irho=2 local_eq=.true. bishop=4 s_hat_input={c['shear']} beta_prime_input=0
 delrho=1.e-3 isym=0 writelots=.false. /
&le_grids_knobs
 ngauss={n['ngauss']} negrid={n['negrid']} /
&kt_grids_knobs
 grid_option="single" /
&kt_grids_single_parameters
 aky={ky * math.sqrt(2)} theta0=0 /
&knobs
 beta={beta} fphi=1 fapar={1 if beta > 0 else 0} fbpar=0 delt={n['delt']} nstep={n['nstep']} /
&init_g_knobs
 ginit_option="noise" phiinit=1.e-3 chop_side=.false. /
&collisions_knobs
 collision_model="none" /
&dist_fn_knobs
 adiabatic_option="iphi00=2" gridfac=1 /
&fields_knobs
 field_option="implicit" /
&gs2_diagnostics_knobs
 print_line=.false. write_line=.true. nwrite=20 navg=20 omegatol=1.e-5 omegatinst=500 write_omega=.true. /
&species_knobs
 nspec={len(c['species'])} /
"""
            for i, s in enumerate(c["species"], 1):
                fast = "birth" in s
                kind = "electron" if s["charge"] < 0 else "ion"
                text += (f"&species_parameters_{i}\n z={s['charge']} mass={s['mass']} dens={s['density']} "
                         f"temp={s['birth'] if fast else s['temperature']} fprim={s['fprim']} tprim={s['tprim']} "
                         f"uprim=0 vnewk=0 type='{kind}'" + (" f0type='sdanalytic'" if fast else "") + " /\n"
                         f"&dist_fn_species_knobs_{i}\n fexpr=0.45 bakdif=0.05 /\n")
            (d / "gs2.in").write_text(text)


def gx(cases, root, **change):
    """One flux tube per case, with all wave numbers up to ny/(3 y0), lengths of the box in rho_s. GX takes the field
    at the centre of the surface as the reference, which is B_unit to second order in r/R for a circle. Without
    magnetic fluctuations electrons of finite mass force a smaller step, so that beta = 1e-4 stands for none."""
    n = dict(ntheta=24, nx=160, ny=96, nhermite=16, nlaguerre=8, y0=20.0, jtwist=4, nperiod=1, t_max=400.0, dt=0.05,
             nonlinear="true", boundary="linked")
    n.update(change)
    for c in cases:
        d = pathlib.Path(root) / c["name"].replace(" ", "_")
        d.mkdir(parents=True, exist_ok=True)
        beta = c.get("beta", 1e-4)
        ions = c["species"]
        slope = c.get("beta", 0) * c.get("pressure", 1) * sum(s["density"] * s["temperature"] * (s["fprim"] + s["tprim"])
                                                                 for s in ions)
        rows = dict(z="charge", mass="mass", dens="density", temp="temperature", tprim="tprim", fprim="fprim")
        text = f"""debug = false
[Dimensions]
 ntheta = {n['ntheta']}
 nperiod = {n['nperiod']}
 ny = {n['ny']}
 nx = {n['nx']}
 nhermite = {n['nhermite']}
 nlaguerre = {n['nlaguerre']}
 nspecies = {len(ions)}
[Domain]
 y0 = {n['y0']}
 jtwist = {n['jtwist']}
 boundary = "{n['boundary']}"
[Physics]
 beta = {beta}
 fbpar = 0.0
 nonlinear_mode = {n['nonlinear']}
 ei_colls = false
[Time]
 dt = {n['dt']}
 t_max = {n['t_max']}
 cfl = 0.9
 scheme = "rk3"
[Initialization]
 init_field = "density"
 init_amp = 1.0e-2
 ikpar_init = 0
[Geometry]
 geo_option = "miller"
 rhoc = {c['r']}
 Rmaj = {c['major']}
 R_geo = {c['major']}
 qinp = {c['q']}
 shat = {c['shear']}
 shift = {c.get('shift', 0.0)}
 akappa = {c.get('kappa', 1.0)}
 akappri = 0.0
 tri = 0.0
 tripri = 0.0
 betaprim = {-slope}
[species]
""" + "".join(f" {k} = [{', '.join(str(float(s[v])) for s in ions)}]\n" for k, v in rows.items()) + f""" vnewk = [{', '.join('0.0' for s in ions)}]
 type = [{', '.join('"electron"' if s['charge'] < 0 else '"ion"' for s in ions)}]
[Dissipation]
 closure_model = "none"
 hypercollisions = true
 hyper = {n['nonlinear']}
 D_hyper = 0.05
[Restart]
 restart = false
 save_for_restart = {n['nonlinear']}
[Diagnostics]
 nwrite = 100
 free_energy = true
 fluxes = true
 omega = true
 fields = false
 moments = false
"""
        (d / "gx.in").write_text(text)


def tube(cases, root, **change):
    """gk_tube_plasma with the grids, box and dissipation of gx() on the line CASE.eik.out of its Miller module."""
    n = dict(nx=120, ny=80, nv=16, nmu=8, p_v=8, y0=20.0, jtwist=4, d_perp=0.05, nu_v=1, damp_ends=0.1, init_amp=1e-2,
             t_max=300, t_avg=150, seed=1)
    n.update(change)
    for c in cases:
        name = c["name"].replace(" ", "_")
        ions = c["species"]
        text = f"&plasma\n eik='{name}.eik.out', out='{name}', beta={c.get('beta', 1e-4)}, species={len(ions)},\n "
        text += ",\n ".join(f"{k}=" + ",".join(str(float(s[k])) for s in ions)
                            for k in ("charge", "mass", "density", "temperature", "fprim", "tprim"))
        text += ",\n " + ", ".join(f"{k}={v}" for k, v in n.items()) + "\n/\n"
        pathlib.Path(root).mkdir(parents=True, exist_ok=True)
        (pathlib.Path(root) / f"{name}.nml").write_text(text)


if __name__ == "__main__":
    chosen = sets()[sys.argv[1]]
    extra = dict(a.split("=") for a in sys.argv[4:])
    {"milca": milca, "cgyro": cgyro, "gs2": gs2, "gx": gx, "tube": tube}[sys.argv[2]](chosen, sys.argv[3], **extra)
