# Ballooning modes next to a magnetic island

Tokamak $R_0/a = 10$ with circular wall, $q = q_0 + q_c r^2$ and a 2/1 island
from an external vacuum field, NN2 with $\chi_\parallel/\chi_\perp = 10^8$ and
pressure source $s_0\chi_\perp$. On field lines through the outboard midplane at
the O and the X phase of the island, `field_line_ballooning` gives the largest
$\gamma^2$ of the [local ballooning equation](../../docs/stability-flux-coordinates.md#local-ballooning-limit)
in units with $B_0 = a = \mu_0\rho = 1$.

```sh
island_ballooning -2 0 1e8 0.02 0 1 12 1.2 1.8       # nested, 1 min
island_ballooning -1 1 1e8 0.02 4e-3                 # island, low shear
island_ballooning -2 1 1e8 0.02 4e-3 1 12 0.5 2.5    # island, high shear
python3 hegna_callen.py 1.5 1.0 0.5                  # theory
```

**Nested state** ($s_0 = 0.02$, $q = 1.2 + 1.8 r^2$) against the s-alpha equation,
$s = r q'/q$, $\alpha = -2R_0q^2p'$:

| $r$ | $s$ | $\alpha$ | MILCA $\gamma^2(qR_0)^2$ | s-alpha |
|---|---|---|---|---|
| 0.770 | 1.24 | 0.69 | -0.0009 | -0.0033 |
| 0.815 | 1.44 | 0.89 | 0.0101 | 0.0144 |
| 0.860 | 1.65 | 1.17 | 0.0802 | 0.1312 |

The threshold in $\alpha$ is the same. The growth rate above it is lower at
finite $R_0/a$ and pressure.

**Surfaces outside the separatrix**, pressure $p/p_X = 0.64$ to $0.88$ of that at the X-line:

| $q_0$, $q_c$, $s_0$ | O phase | X phase |
|---|---|---|
| 1.2, 1.8, 0.02 | unstable, $\gamma^2$ up to $1.5\times10^{-4}$ | stable |
| 0.5, 2.5, 0.02 | stable | marginal, $2\times10^{-6}$ |
| 0.5, 2.5, 0.05 | unstable from $p/p_X = 0.73$ outwards, up to $3.1\times10^{-4}$ | stable |
| 0.5, 2.5, 0.08 | unstable from $0.70$ outwards, up to $2.6\times10^{-4}$ | marginal, at most $1.6\times10^{-5}$ |

The force error of the states changes $\gamma^2$ by up to $1.5\times10^{-5}$, so the
sign at the X phase is open. Three rings per 0.1 instead of two change the second row by
$3\times10^{-8}$ at the X phase.

Equation (26) of Hegna and Callen has the same order at low shear: for
$s = 0.2$ and $\alpha = 0.56$ on the surface $k^2 = 0.41$ it gives
$\gamma^2(qR_0)^2 = 0.056$ at the O and $0.013$ at the X phase, MILCA $0.059$ and
$-0.001$. For $s$ of 1.5 to 2.3 with $\alpha$ near 1 it makes the X phase the unstable one.
No state here reaches that range next to the island, because the pressure
gradient at the X-line stays small.
