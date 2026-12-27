"""Saturated islands of a large-aspect-ratio cylinder without pressure: the current in the strip around the
resonance against the theory of small islands and published simulations (docs/resonance-range.md).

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


SHARE = 0.41  # width of the strip over that of the island
LOSS = 0.62, 0.78, 0.30  # loss of drive by the current gradient, value and range


def last_root(x, y):
    """Largest x where y falls through zero."""
    k = np.flatnonzero((y[:-1] > 0) & (y[1:] <= 0))
    return x[k[-1]] - y[k[-1]]*(x[k[-1] + 1] - x[k[-1]])/(y[k[-1] + 1] - y[k[-1]]) if len(k) else np.nan


class Resonance:
    """Resonance q = m/n of q = q0 (1 + (r/r0)^(2 nu))^(1/nu) with a wall at r = b: radius rs, tearing index
    delta, relative change alpha of the shear per length by the current gradient."""

    def __init__(self, q0, r0, nu, m, n, b):
        qs = m/n
        self.m, self.b = m, b
        self.rs = rs = r0*((qs/q0)**nu - 1)**(1/(2*nu)) if q0 < qs else np.nan
        if not 0.15 < rs < 0.93*b:
            raise ValueError("no resonance between the axis and the wall")
        q = lambda r: q0*(1 + (r/r0)**(2*nu))**(1/nu)
        j = lambda r: 2/q0/(1 + (r/r0)**(2*nu))**(1 + 1/nu)
        dj = lambda r: -4*(nu + 1)/q0*r**(2*nu - 1)/r0**(2*nu)/(1 + (r/r0)**(2*nu))**(2 + 1/nu)
        h = 1e-4
        self.shear = shear = (q(rs + h) - q(rs - h))/(2*h)*rs/qs
        self.alpha = alpha = dj(rs)/j(rs)*(1 - 2/shear)
        self.beta = (dj(rs + h) - dj(rs - h))/(2*h)/j(rs)*(1 - 2/shear)
        ode = lambda r, y: [y[1], -y[1]/r + (m*m/r**2 + dj(r)*q(r)/(r*(1 - q(r)/qs)))*y[0]]
        options = dict(rtol=1e-10, atol=1e-18, dense_output=True, method="LSODA")
        self.inner = solve_ivp(ode, [1e-2, rs - 1e-6], [1e-2**m, m*1e-2**(m - 1)], **options).sol
        self.outer = solve_ivp(ode, [b, rs + 1e-6], [0, -1], **options).sol

        def slope(side, sign):
            # psi = psi_s (1 + alpha x log|x| + slope x)
            x, log = sign*1e-5, np.log(1e-5)
            value = side(rs + x)
            ratio = value[1]/value[0]
            return (ratio*(1 + alpha*x*log) - alpha*(1 + log))/(1 - ratio*x)

        below, above = slope(self.inner, -1), slope(self.outer, 1)
        self.delta, self.total = above - below, above + below

    def theory(self, w, field=0):
        """Drive of a small island of width w, uniform resistivity (field = 0) or electric field (1)."""
        a = self.alpha
        return self.delta + w/1.22*(a**2/2*np.log(w) + a*self.total/4 - 2.21*a**2 + 0.4*a/self.rs + self.beta/2
                                    + 0.17*field*a**2*self.shear/(2 - self.shear))

    def current(self, w):
        """Jump of r psi'/(rs psi_s) over a strip of width w by its helical current alone."""
        rs, x = self.rs, w/2
        jump = ((rs + x)*self.outer(rs + x)[1]/self.outer(rs + 1e-6)[0]
                - (rs - x)*self.inner(rs - x)[1]/self.inner(rs - 1e-6)[0])
        return jump/rs - self.m**2/rs**2*w

    def rule(self, w, loss=LOSS[0]):
        """Drive of an island of width w from the current in the strip."""
        return self.current(SHARE*w) - loss*self.alpha**2*w

    def widths(self):
        return np.linspace(2e-3, min(0.6, 1.9*min(self.rs - 0.01, self.b - self.rs)), 1000)


def compared(case):
    """Widths by the theory for uniform resistivity and electric field and by the rule with its range."""
    try:
        r = Resonance(*case)
    except ValueError:
        return None
    w = r.widths()
    if r.delta <= 0 or r.inner(r.rs - 1e-6)[0] <= 0:
        return None
    return [last_root(w, r.theory(w, field)) for field in (0, 1)] + [last_root(w, r.rule(w, loss)) for loss in LOSS]


if __name__ == "__main__":
    print("q0    theory  SpeCyl  SPEC    rule    range           rule/SpeCyl   (r0 = 0.81, nu = 1, mode 2/1)")
    for q0, (simulated, relaxed) in PUBLISHED.items():
        _, theory, rule, low, high = compared((q0, 0.81, 1, 2, 1, 1.0))
        print(f"{q0:4.2f}  {theory:6.3f}  {simulated:6.3f}  {relaxed:6.3f}  {rule:6.3f}  {low:6.3f} {high:6.3f}  "
              f"{rule/simulated:6.2f}")
    cases = [(share*m/n, r0, nu, m, n, b) for nu in (1, 2, 3, 4)
             for m, n in ((2, 1), (3, 2), (3, 1), (4, 3)) for r0 in (0.4, 0.55, 0.7, 0.85)
             for share in (0.5, 0.6, 0.7, 0.8, 0.9) for b in (1.0, 1.2)]
    with Pool() as pool:
        result = np.array([w for w in pool.map(compared, cases, 8) if w], float)
    result = result[np.isfinite(result[:, 0])]
    for name, chosen in (("theory within the simulated widths", result[:, 0] <= LARGEST),
                         ("all widths below 0.4", result[:, 0] < 0.4)):
        for k, resistivity in enumerate(("uniform resistivity", "uniform electric field")):
            ratio = result[chosen, 2]/result[chosen, k]
            inside = (result[chosen, 3] <= result[chosen, k]) & (result[chosen, k] <= result[chosen, 4])
            print(f"{name}, {resistivity}: {len(ratio)} cases, {np.count_nonzero(~np.isfinite(ratio))} without a "
                  "width, rule/theory min, 5 %, median, 95 %, max",
                  np.nanpercentile(ratio, [0, 5, 50, 95, 100]).round(3), f"in the range {inside.mean():.0%}")
