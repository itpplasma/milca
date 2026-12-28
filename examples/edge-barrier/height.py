"""Height of the edge barrier of a tokamak: crossing of the width law with the limit of finite-n modes
(docs/edge-barrier.md).
height.py NAME key=value ... [vary=KEY:FACTOR]   scan of the pressure for one plasma, one input varied
height.py cases FILE                             arguments of all runs for a table of plasmas
height.py band FILE LOG...                       heights with errors from the logs of these runs"""
import csv
import os
import pathlib
import re
import subprocess
import sys

import numpy as np

MU0, E, MP = 4e-7 * np.pi, 1.602176634e-19, 1.67262e-27
BUILD = pathlib.Path(os.environ.get("MILCA_BUILD", pathlib.Path(__file__).resolve().parents[2] / "build"))
# SI units, eV. p: scale of the scan. q95 = 0 keeps R and does not fit it. c: coefficient of the width law,
# betan: global normalised beta in per cent, boot: factor on the bootstrap current, ns: n_edge/n_top.
INPUT = dict(R=6.2, a=2.0, kappa=1.85, delta=0.485, B=5.3, I=15e6, n=7e19, p=92e3, q95=0.0, betan=1.8, zeff=2.0,
             c=0.076, boot=1.0, ns=0.25, Ts=75.0, q0=1.05, elements=48, angle=3, m=24, cells=48, pmin=0.35, pmax=4.0)
MODES = (5, 6, 8, 10, 12, 15, 20, 25, 30)
S = np.linspace(0, 1, 2001)


def integral(f):
    return np.r_[0, np.cumsum((f[1:] + f[:-1]) / 2 * np.diff(S))]


def run(program, *arguments):
    done = subprocess.run([str(BUILD / program), *arguments], capture_output=True, text=True)
    return done.returncode, done.stdout + done.stderr


def packed(elements, width):
    """Element edges in rho, 60 % of the elements in the barrier [1 - width, 1] of s."""
    r = np.linspace(0, 1, 40001)
    g = (1 + np.tanh((r - 1 + width) / (0.35 * width))) / 2
    d = 1 + 1.5 * g / np.trapezoid(g, r)
    c = np.r_[0, np.cumsum((d[1:] + d[:-1]) / 2)]
    return np.interp(np.linspace(0, 1, elements + 1), c / c[-1], r)


def shape(c, height):
    t = 2 * np.pi * np.arange(720) / 720
    r, z = c["R"] + c["a"] * np.cos(t + np.arcsin(c["delta"]) * np.sin(t)), c["kappa"] * c["a"] * np.sin(t)
    rbc = [np.mean(r * np.cos(m * t)) * (2 if m else 1) for m in range(13)]
    zbs = [2 * np.mean(z * np.sin(m * t)) for m in range(13)]
    flux = abs(c["B"] * c["R"] * np.sum(np.log((r + np.roll(r, -1)) / 2) * (np.roll(z, -1) - z)))
    length = np.sum(np.hypot(r - np.roll(r, 1), z - np.roll(z, 1)))
    return rbc, zbs, flux, c["c"] * np.sqrt(2 * MU0 * height) * length / (MU0 * c["I"])


def plasma(c, height, iota, flux, width):
    """Profiles of EPED1 in the toroidal flux s at the given rotational transform."""
    psi = integral(iota)
    x, xs, tanh = psi / psi[-1], iota / psi[-1], np.tanh

    def edge(top, end):
        y, a = 2 * (x - 1 + width / 2) / width, (top - end) / (2 * tanh(1))
        return end + a * (tanh(1) - tanh(y)), -a * (1 - tanh(y)**2) * 2 / width * xs
    n, dn = edge(c["n"], c["ns"] * c["n"])
    t, dt = edge(height / (2 * E * c["n"]), c["Ts"])
    p, dp = 2 * E * n * t, 2 * E * (dn * t + n * dt)
    core = n * (1 - np.clip(x / (1 - width), 0, 1)**1.2)**1.4
    mean = c["betan"] / 100 * c["I"] / 1e6 / (c["a"] * c["B"]) * c["B"]**2 / 2 / MU0
    core *= max(0, mean - np.trapezoid(p, S)) / np.trapezoid(core, S)
    star = np.max(abs(dp / 2 / xs / n)) / (E * flux / (2 * np.pi) * psi[-1])
    return dict(n=n, dn=dn, t=t, dt=dt, p=p + core - p[-1], dp=dp + np.gradient(core, S), star=star, x=x,
                inner=np.interp(1 - 1.5 * width, x, S), middle=np.interp(1 - width / 2, x, S),
                s_width=1 - np.interp(1 - width, x, S))


def averages(name, f, zeff):
    """iota, d psi/ds, <B^2> and <j.B> of the bootstrap current of a wout file."""
    s = np.r_[np.linspace(1e-3, f["inner"] - 0.05, 200), np.linspace(f["inner"] - 0.05, 1, 200)[1:]]
    pathlib.Path(name + ".prof").write_text(f"{len(s)}\n" + "".join(
        "%.12e %.12e %.12e %.12e %.12e\n" % (y, *(np.interp(y, S, f[k]) for k in ("n", "t", "dn", "dt"))) for y in s))
    code, text = run("barrier_current", f"wout_{name}.nc", name + ".prof", str(zeff))
    if code:
        raise RuntimeError(text)
    b = np.array([line.split() for line in text.splitlines()], float)
    return [np.interp(S, b[:, 0], b[:, k]) for k in range(1, 5)]


def equilibrium(name, c, height, iota):
    """Equilibrium with barrier and its bootstrap current, iterated in iota and, with q95, in R."""
    source = decay = 0 * S
    for step in range(8):
        rbc, zbs, flux, width = shape(c, height)
        f = plasma(c, height, iota, flux, width)
        if step:
            source = abs(2 * np.pi * current * dpsi / b2) * c["boot"] * np.clip((S - f["inner"] + 0.05) / 0.05, 0, 1)
            decay = MU0 * f["dp"] / b2
        # dI/ds + decay I = source + ohmic current ~ (1 - s)^nu, nu from the total current
        kappa0 = 1 + 0.7 * (c["kappa"] - 1)
        axis = (1 + kappa0**2) / kappa0 * flux / (MU0 * c["R"] * c["q0"])
        grow = np.exp(integral(decay))
        lo, hi = 0.02, 20.0
        for _ in range(60):
            nu = (lo + hi) / 2
            enclosed = integral(grow * (source + axis * (1 - S)**nu)) / grow
            lo, hi = (nu, hi) if enclosed[-1] > c["I"] else (lo, nu)
        slope = source + axis * (1 - S)**nu - decay * enclosed
        w = f["s_width"]
        knots = np.unique(np.r_[np.linspace(0, 1 - 3 * w, 30), np.linspace(1 - 3 * w, 1, 70)])

        def row(key, y, at=knots):
            return f" {key} = " + ", ".join("%.10g" % v for v in (np.interp(at, S, y) if y is not None else at))
        pathlib.Path(name + ".nml").write_text("\n".join([
            f"&nested_input\n nfp = 1, mpol = 12, ntor = 0, phiedge = {flux:.10g}",
            *(f" rbc(0,{m}) = {rbc[m]:.10f}, zbs(0,{m}) = {zbs[m]:.10f}" for m in range(13)),
            f" iota(0) = {1 / c['q0']:.4f}, iota(1) = -0.6, pressure_type = 'hermite', current_type = 'hermite'",
            f" prescribe_current = T, n_knots = {len(knots)}", row("profile_knots", None),
            row("pressure_values", f["p"]), row("pressure_slopes", f["dp"]),
            row("current_values", enclosed), row("current_slopes", slope),
            f" map_mpol = {c['m']}, radial_elements = {c['elements']}, degree = 5, tolerance = 1e-6",
            f" angle_elements = {c['angle']}, max_iterations = 400, error_band = F, wout_file = 'wout_{name}.nc'",
            row("radial_breaks", None, packed(c["elements"], w)), "/\n"]))
        pathlib.Path(f"wout_{name}.nc").unlink(missing_ok=True)
        _, text = run("nested_equilibrium", "--config", name + ".nml")
        if not pathlib.Path(f"wout_{name}.nc").exists():
            raise RuntimeError(text[-200:])
        new, dpsi, b2, current = averages(name, f, c["zeff"])
        new = abs(new)
        change, iota = abs(new - iota).max(), new
        q95 = 1 / np.interp(0.95, integral(iota) / integral(iota)[-1], iota)
        off = 0.0
        if c["q95"]:                         # q95 ~ R^-g at fixed a, B and I
            e2, off = (c["a"] / c["R"])**2, q95 / c["q95"] - 1
            c["R"] = max(c["R"] * (1 + off)**(1 / (1 + 4 * e2 / (1 - e2))), 1.15 * c["a"])
        print(f"  iteration {step}: iota {iota[0]:.3f} {iota[-1]:.4f}, change {change:.1e}, q95 {q95:.3f}, R {c['R']:.3f}",
              flush=True)
        if step > 1 and change < 5e-3 and abs(off) < 0.01:
            break
    f.update(iota=iota, width=width, q95=q95, error=force_error(name))
    return f


def force_error(name):
    """Largest radial force error at s >= 0.96 over the largest pressure gradient."""
    _, text = run("barrier_current", f"wout_{name}.nc")
    v = np.array([line.split() for line in text.splitlines()], float)
    return abs(v[v[:, 0] > 0.955, 2]).max() / abs(v[:, 1]).max()


def ratio(name, c, f, n):
    """Growth rate over omega*/2, omega* = half the largest ion diamagnetic frequency n*star. Limit: 1."""
    q = 1 / f["iota"][-1]
    high = int(1.35 * n * q + 40)
    # lowest poloidal number: core surfaces matter up to n of about 20
    low = 1 if n < 10 else int(0.75 * n * (1 / np.interp(1 - 4 * f["s_width"], S, f["iota"]) if n >= 20 else 1))
    text = f"""&stability
 equilibrium = 'wout_{name}.nc', mass_density = {np.interp(f['middle'], S, f['n']) * 2.5 * MP:.6g}
 problem = 'ideal', chart = 'pest', rows = -{n},{low},{high}, free = T, cells = {c['cells']}
 pack = 20, pack_iota = {np.interp(f['middle'], S, f['iota']):.8g},0,0,0, pack_w = {f['s_width']:.6g}
 nvt = {max(256, 24 * (high // 8))}, nvz = 8, ntheta = {max(256, 3 * high)}, nzeta = 4
/
"""
    pathlib.Path(name + ".modes.nml").write_text(text)
    _, out = run("mhd_stability", name + ".modes.nml")
    rate = re.search(r"^growth rate\s+(\S+)", out, re.M)
    if not rate and "stable: no" not in out:
        raise RuntimeError(out[-200:])
    return float(rate[1]) / (n * f["star"] / 4) if rate else 0.0


def scan(name, c):
    """First pressure from below at which a mode exceeds the threshold, bracketed to 7 %."""
    iota = 1 / np.interp(S, [0, 1], [c["q0"], 1.4 * (c["q95"] or 3.0)])
    stable, unstable, height = None, None, c["pmin"] * c["p"]
    while height < c["pmax"] * c["p"]:
        try:
            f = equilibrium(name, c, height, iota)
            iota = f["iota"]
            if f["error"] > 0.1:
                raise RuntimeError(f"edge force error {f['error']:.2f}")
            worst = (0.0, 0)
            for n in (n for n in MODES if n / iota[-1] < 260):        # memory grows with the harmonics
                worst = max(worst, (ratio(name, c, f, n), n))
                if worst[0] > 1:
                    break
            print(f"POINT {name} p {height:.5g} width {f['width']:.4f} q_edge {1 / iota[-1]:.3f} q95 {f['q95']:.3f} "
                  f"R {c['R']:.3f} error {f['error']:.3f} ratio {worst[0]:.3f} n {worst[1]}", flush=True)
            if worst[0] > 1:
                unstable = height
            else:
                stable = height
        except RuntimeError as problem:
            print(f"VOID {name} p {height:.5g}: {' '.join(str(problem).split())}", flush=True)
            if unstable:
                break
        if not unstable:
            height *= 1.3
        elif stable and unstable / stable > 1.08:
            height = np.sqrt(stable * unstable)
        else:
            break
    print(f"HEIGHT {name} measured {c['p']:.5g} stable {stable or 0:.5g} unstable {unstable or 0:.5g}", flush=True)


# Sources of the band. phase: safety factor at the edge, as q95 where it is given, else as the field.
VARIED = ("", "phase:0.97", "phase:1.03", "boot:0.8", "boot:1.2", "betan:0.8", "betan:1.2", "c:1.237")


def table(path):
    rows = [line for line in open(path) if not line.startswith("#")]
    return {row["name"]: row for row in csv.DictReader(rows)}


def cases(path):
    """One run per line, base runs first, the k-th variation of a plasma has the name PLASMA_k."""
    for k, change in enumerate(VARIED):
        for name, row in table(path).items():
            words = [f"{key}={row[key]}" for key in row if key in INPUT and row[key]]
            changed = change.replace("phase", "q95" if row["q95"] else "B")
            print(f"{name}_{k}", *words, *(["vary=" + changed] if change else []))


def band(path, logs):
    """Height, its band and the ratio to the measured height. Deviations add in quadrature."""
    found = {}
    for log in logs:
        for word in (line.split() for line in open(log) if line.startswith("HEIGHT")):
            name, k = word[1].rsplit("_", 1)
            low, high = float(word[5]), float(word[7])
            found[name, int(k)] = np.sqrt(low * high) if low and high else np.inf if low else np.nan
    print("name,measured_kPa,height_kPa,low_kPa,high_kPa,ratio," + ",".join(v.replace(":", "_") for v in VARIED[1:]))
    ratios = []
    for name, row in table(path).items():
        p = [found.get((name, k), np.nan) for k in range(len(VARIED))]
        change = np.array(p[1:]) / p[0] - 1
        change = np.append(change, [0.04, -0.04])         # bracket of the scan
        size = [np.sqrt(np.sum(np.where(side * change > 0, change, 0)**2)) for side in (-1, 1)]
        ratios.append(p[0] / float(row["p"]))
        print(f"{name},{float(row['p']) / 1e3:g},{p[0] / 1e3:.3g},{p[0] * (1 - size[0]) / 1e3:.3g},"
              f"{p[0] * (1 + size[1]) / 1e3:.3g},{ratios[-1]:.2f}," + ",".join(f"{x:+.2f}" for x in change[:-2]))
    print(f"# ratio to the table: median {np.nanmedian(ratios):.2f}, range {np.nanmin(ratios):.2f} to {np.nanmax(ratios):.2f}")


def main():
    if sys.argv[1] in ("cases", "band"):
        return cases(sys.argv[2]) if sys.argv[1] == "cases" else band(sys.argv[2], sys.argv[3:])
    name, c = sys.argv[1], dict(INPUT)
    for word in sys.argv[2:]:
        key, value = word.split("=")
        if key == "vary":
            key, factor = value.split(":")
            c[key] *= float(factor)
        else:
            c[key] = type(c[key])(float(value))
    scan(name, c)


if __name__ == "__main__":
    main()
