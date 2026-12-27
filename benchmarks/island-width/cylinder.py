"""Saturated islands of a large-aspect-ratio cylinder without pressure: strip without helical current
against the theory of small islands and published simulations (docs/resonance-range.md).

    uv run --no-project --python 3.12 --with numpy,scipy python cylinder.py

q = q0 (1 + (r/r0)^(2 nu))^(1/nu), conducting wall at r = b, lengths in the plasma radius.
Theory: Arcis, Escande and Ottaviani, Phys. Plasmas 13, 052305 (2006), exact to first order in the width.
Simulations: SpeCyl, resistive MHD, and SPEC, relaxed volumes, from the vector graphics of Fig. 4 of
Loizu and Bonfiglio, arXiv:2305.16785 (2023). Shares no code with MILCA.
"""
from multiprocessing import Pool

import numpy as np
from scipy.integrate import solve_ivp

# q0: width by SpeCyl, by SPEC with the relaxed volume at marginal stability
PUBLISHED = {1.05: (0.0635, 0.0746), 1.1: (0.1047, 0.1290), 1.3: (0.1558, 0.2040),
             1.4: (0.1532, 0.2010), 1.5: (0.1436, 0.1860), 1.6: (0.1294, 0.1680),
             1.7: (0.1120, 0.1400), 1.9: (0.0619, 0.0731)}
LARGEST = max(simulated for simulated, _ in PUBLISHED.values())  # width up to which the simulations support the theory


def first_root(x, y):
    k = np.flatnonzero(y[:-1]*y[1:] < 0)
    return x[k[0]] - y[k[0]]*(x[k[0] + 1] - x[k[0]])/(y[k[0] + 1] - y[k[0]]) if len(k) else np.nan


def widths(case):
    """Resonance, Delta', width of the island by theory (uniform resistivity, uniform electric field)
    and width of the strip over which the jump of r psi' vanishes. None without an unstable resonance."""
    q0, r0, nu, m, n, b = case
    qs = m/n
    if not q0 < qs < q0*(1 + (b/r0)**(2*nu))**(1/nu):
        return None
    q = lambda r: q0*(1 + (r/r0)**(2*nu))**(1/nu)
    j = lambda r: 2/q0/(1 + (r/r0)**(2*nu))**(1 + 1/nu)
    dj = lambda r: -4*(nu + 1)/q0*r**(2*nu - 1)/r0**(2*nu)/(1 + (r/r0)**(2*nu))**(2 + 1/nu)
    rs = r0*((qs/q0)**nu - 1)**(1/(2*nu))
    if not 0.15 < rs < 0.93*b:
        return None
    h = 1e-4
    shear = (q(rs + h) - q(rs - h))/(2*h)*rs/qs
    alpha = dj(rs)/j(rs)*(1 - 2/shear)
    beta = (dj(rs + h) - dj(rs - h))/(2*h)/j(rs)*(1 - 2/shear)
    ode = lambda r, y: [y[1], -y[1]/r + (m*m/r**2 + dj(r)*q(r)/(r*(1 - q(r)/qs)))*y[0]]
    options = dict(rtol=1e-10, atol=1e-18, dense_output=True, method="LSODA")
    inner = solve_ivp(ode, [1e-2, rs - 1e-6], [1e-2**m, m*1e-2**(m - 1)], **options).sol
    outer = solve_ivp(ode, [b, rs + 1e-6], [0, -1], **options).sol

    def slope(side, sign):
        # psi = psi_s (1 + alpha x log|x| + slope x)
        x, log = sign*1e-5, np.log(1e-5)
        value = side(rs + x)
        ratio = value[1]/value[0]
        return (ratio*(1 + alpha*x*log) - alpha*(1 + log))/(1 - ratio*x)

    below, above = slope(inner, -1), slope(outer, 1)
    delta, total = above - below, above + below
    if delta <= 0 or inner(rs - 1e-6)[0] <= 0:
        return None
    w = np.linspace(1e-3, 0.6, 1200)
    residual = 1.22*delta + w*(alpha**2/2*np.log(w) + alpha*total/4 - 2.21*alpha**2
                               + 0.4*alpha/rs + beta/2)
    field = 0.17*alpha**2*shear/(2 - shear)*w
    half = np.linspace(5e-4, min(rs - 0.02, b - rs)*0.99, 600)
    jump = ((rs + half)*outer(rs + half)[1]/outer(rs + 1e-6)[0]
            - (rs - half)*inner(rs - half)[1]/inner(rs - 1e-6)[0])
    return rs, delta, first_root(w, residual), first_root(w, residual + field), \
        2*first_root(half, jump)


if __name__ == "__main__":
    print("q0    r_s    Delta'  theory  SpeCyl  SPEC    strip   strip/theory   (r0 = 0.81, nu = 1, mode 2/1)")
    for q0, (simulated, relaxed) in PUBLISHED.items():
        rs, delta, _, theory, strip = widths((q0, 0.81, 1, 2, 1, 1.0))
        print(f"{q0:4.2f}  {rs:5.3f}  {delta:6.2f}  {theory:6.3f}  {simulated:6.3f}  {relaxed:6.3f}  {strip:6.3f}  "
              f"{strip/theory:6.2f}")
    cases = [(share*m/n, r0, nu, m, n, b) for nu in (1, 2, 3, 4)
             for m, n in ((2, 1), (3, 2), (3, 1), (4, 3)) for r0 in (0.4, 0.55, 0.7, 0.85)
             for share in (0.5, 0.6, 0.7, 0.8, 0.9) for b in (1.0, 1.2)]
    with Pool() as pool:
        result = np.array([w for w in pool.map(widths, cases, 8) if w], float)
    result = result[np.isfinite(result[:, 2])]
    for name, chosen in (("theory within the simulated widths", result[:, 2] <= LARGEST),
                         ("all widths below 0.4", result[:, 2] < 0.4)):
        ratio = result[chosen, 4]/result[chosen, 2]
        found = np.isfinite(ratio)
        print(f"{name}: {len(ratio)} cases, {np.count_nonzero(~found)} without a strip, "
              "strip/theory min, 5 %, median, 95 %, max",
              np.percentile(ratio[found], [0, 5, 50, 95, 100]).round(3))
