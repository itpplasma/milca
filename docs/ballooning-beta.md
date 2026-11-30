# Local ideal-ballooning beta estimate

A local, large-aspect-ratio, shifted-circular, high-toroidal-mode-number
`s-alpha` ideal-MHD stability model. It is neither an empirical Troyon
coefficient nor a global kink calculation, and it does not replace the 3D and
cylindrical energy-principle solvers.

## Model

In the shifted-circle local ballooning limit the ideal-MHD energy principle
reduces at marginality to

```math
\frac{d}{d\theta}\left[A(\theta)\frac{dF}{d\theta}\right]
+V(\theta)F=0,
\quad A=1+\Lambda^2,\quad
\Lambda=s\theta-\alpha\sin\theta,
\quad V=\alpha(\cos\theta+\Lambda\sin\theta),
```

with local shear `s=(r/q)(dq/dr)` and pressure drive
`alpha=-2 mu0 R q^2 (dp/dr)/B_T^2`. The variational energy is
`delta W ~ integral [A(F')^2-V F^2] dtheta`.

With `G=A F'` the even marginal solution satisfies

```text
F' = G/A,   G' = -V F,   F(0)=1,   G(0)=0,
```

integrated by fourth-order Runge–Kutta. A zero of `F` for `theta>0` indicates
instability (Newcomb). A scan from `alpha=0` locates the first crossing, the
first-stability boundary `alpha_crit(s)`, and does not follow second-stability
branches.

For the parabolic pressure `p(r)=p0(1-r^2/a^2)`, the circular area average is
`beta_avg=mu0*p0/B_T^2=beta_axis/2`. Eliminating `p0` gives

```math
\boxed{\langle\beta_T\rangle_{\rm crit}
= \frac{a^2\alpha_{\rm crit}(s)}{4Rrq^2}.}
```

`ballooning_beta_limit(s,q,r,a,R,...)` returns this averaged toroidal beta of
the parabolic profile, not a universal beta limit. The model covers high-n
ideal ballooning only, not kink, resistive or edge-localized modes,
equilibrium feasibility or the Troyon `beta_N`.

## Numerical estimate and return codes

The integrator is allocation-free, has no I/O and has a `bind(C)` scalar entry
point. The convenience call compares 1024 and 2048 steps over `16π` and the
angle horizons `16π` and `32π`. The returned difference is a numerical
estimate, not an error enclosure or a model uncertainty.

`BALLOON_OK=0`: a first crossing was located on the finite domain and both
sensitivity checks agree to 2 %. `INVALID=1`, `NOT_BRACKETED=2` and
`UNRESOLVED=3` are not physical limits. A search without a zero is no proof of
stability.

## Reference limits

- At `alpha=0` the exact even solution is `F=1`, with no zero.
- For `s=1` the first-stability boundary lies near `alpha=0.6`.
- Doubling `q` at fixed `s` and profile reduces the beta estimate by a factor
  of four.

## Sources

- J. W. Connor, R. J. Hastie, J. B. Taylor, *Physical Review Letters* **40**,
  396 (1978), high-n ideal ballooning.
- J. P. Freidberg, *Ideal MHD* (Cambridge University Press, 2014), high-n
  ballooning energy principle.
- [Classic Problems in MHD, lecture 40](https://magnetohydrodynamics.physics.wisc.edu/lecture40.html),
  shifted-circle reduction and `s-alpha` definitions.
- [GPEC.jl ballooning documentation](https://openfusiontoolkit.github.io/GPEC/dev/ballooning/),
  general ideal-ballooning variational equation.
- [VAFT formula reference](https://vest-tokamak.github.io/vaft/reference/formula/stability/),
  marginal `s-alpha` ODE and zero-crossing convention.
