# Joint posterior of tokamaks and stellarators

`joint_posterior` infers the uncertain physics of confinement from the stored energies and temperatures of many
tokamaks and stellarators at once and predicts new devices with it. All plasmas obey the same power balance. What is not
known about transport, edge and devices is inside the equations, so that a prediction outside of the data follows from
balances and not from a fitted law.

## Model

Each plasma is a steady solution of the [profile equations](profile-transport.md) for \(T_e\) and \(T_i\) with its own
geometry, density, heating, radiation and collisional transport. The turbulent fluxes \(Q_s\) get a factor,

$$
Q_s=e^{\,l_s}\,S\,Q_s^{\text{closed law}},\qquad
S=\frac{(\rho_*/\rho_0)^{\alpha}\,(\beta/\beta_0)^{\alpha_\beta}\,(\nu_*/\nu_0)^{\alpha_\nu}}{1+(\rho_*/\rho_c)^3}, \tag{1}
$$

with \(\rho_*,\beta,\nu_*\) of the calculated plasma at half the radius and the reference \(\rho_0,\beta_0,\nu_0\) at the mean
of all plasmas. \(\alpha=0\) are eddies of the size of the gyroradius. The denominator is the fall of the flux in small devices
in global simulations, \(1/\rho_c=120\). The pressure at the top of the edge barrier of a tokamak is

$$
p_\text{top}=e^{\,b}\,p_0\left(\frac{q}{3}\right)^{-g}\left(\frac{n}{0.5\,n_G}\right)^{d}\beta_p^{\,\gamma},\qquad
\frac{\beta_{N}}{\%}=8.12\,w^{3/4},\quad w=0.076\sqrt{\beta_{p}^{\text{top}}}\ \text{for}\ p_0, \tag{2}
$$

with the cylindrical \(q\), the Greenwald density \(n_G\) and the poloidal beta \(\beta_p\) of the whole plasma. Both factors depend on
the plasma that they produce. \(g=d=\gamma=0\) is the formula of EPED type alone.

| Level | Deviation |
|---|---|
| class \(c\): conventional tokamak, spherical tokamak, stellarator | \(l\to l+\omega\,\xi_c\), \(\xi_c\sim N(0,1)\). \(\omega=0\): all share one strength of turbulence. Spherical tokamaks have their own \(b\), stellarators a temperature at the edge instead of (2) |
| device | turbulence and barrier with one spread each, shares of the heat, impurities, profile of the heating, peaking, calibration of energy, \(T_e\) and \(T_i\) |
| plasma | the same without calibration, errors of heating power and density, an error common to all numbers from the same profiles |

## Posterior distribution

The logarithms of energy, averaged, central and local temperatures are compared with the measured ones. All deviations of
devices and plasmas act nearly linearly and are integrated out exactly as normal variables
([FortInfer](https://github.com/lazy-fortran/fortinfer), `fortinfer_grouped`). The other unknowns are listed in `unknown_name` of
`milca_joint_model` with their priors.

1. Polynomials of degree 3 in nine changes of the transport stand for the profile equations, one set per plasma
   (`fortinfer_surface`). The feedback through (1) and (2) is solved on them for each sample.
2. Nested sampling finds the region of the posterior on them. New polynomials cover this region until their error at its draws
   is small.
3. Adaptive importance sampling (`fortinfer_importance`) gives the posterior and the evidence from the exact equations of every plasma.
   The polynomials then give only the effect of the deviations, not the expected numbers. The Pareto shape \(\hat k<0.7\) of the weights is needed.

## Rules of the data

- The confinement time is no measurement of its own. Energy and heating power enter with separate errors.
- Fitted laws are no data, because they rest on the same discharges.
- Energy and temperatures of a plasma share an error.

## Use

```bash
joint_posterior input.nml
```

`&run` names the table of tokamaks, the samples and priors: `left_out` are devices whose data do not count, `prior_name`,
`prior_scale` and `prior_centre` change a prior, `synthetic` replaces the data by those of a world drawn from the priors,
`samples` are solved per round, at most `rounds` times or until `effective` independent draws are there, `use_energy`, `use_temperature` and `use_centre` select the measurements. `&plasma` adds a plasma of a
[profile case](profile-transport.md), `&target` a device to predict. The program writes the samples, measured and predicted
numbers of every plasma, the predictive density of every device left out, and the predictions. In those a new device has its own
deviations, and the effect of alpha heating on turbulence, for which there is no measurement, has the width `alpha_effect`.

## Tests

`test_plasma_response`: plasmas with equal dimensionless numbers, both feedbacks against plasmas in which the factors are given, a
cold plasma with the energy of its barrier. `test_joint_model`: expected numbers and effects of deviations against the exact
solution, mean and variance of simulated measurements, the density of a device against the normal distribution, a device that does not count.

Not in the model: rotation and its shear, the ratio of the temperatures in the thresholds, the density profile as a result, bursts of the edge. They
are part of the deviations of plasmas and devices.

## Sources

- Global simulations of the size effect: B. F. McMillan et al., Phys. Rev. Lett. 105, 155001 (2010).
- Edge barrier: P. B. Snyder et al., Nucl. Fusion 51, 103016 (2011), and the [heights of MILCA](edge-barrier.md).
- Transfer and model error inside the equations: T. A. Oliver et al., Comput. Methods Appl. Mech. Eng. 283, 1310 (2015).
- Nested sampling: G. Ashton et al., Nat. Rev. Methods Primers 2, 39 (2022).
