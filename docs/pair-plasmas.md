# Electron-positron plasmas

## Physical setting

Electron-positron plasmas have two species of equal mass and opposite charge.
The APEX collaboration prepares magnetically confined pair plasmas at low
temperature, first in a levitated dipole and then in a stellarator (Stoneking
et al. 2020), after injecting positrons from the NEPOMUC source into a dipole
trap without loss (Stenson et al. 2018). Mass symmetry gives these plasmas
gyrokinetic stability properties that electron-ion plasmas lack, broken by
curvature drifts in closed field-line geometry (Helander 2014, Helander and
Connor 2016, Kennedy et al. 2020). Relativistic pair plasmas near compact
objects belong to the [QED branch](qed-radiation.md).

## Required capabilities

- **Species.** Positrons with charge +e and electron mass. No model assumes an
  ion-electron mass ratio, and drift-kinetic and gyrokinetic models keep
  finite-Larmor-radius effects for both species alike.
- **Collisions.** Coulomb collisions of equal masses through the
  [collision hierarchy](collisions.md), and at relativistic energies the Bhabha
  and Møller kernels of Q1 in [QED and radiation](qed-radiation.md).
- **Losses.** Direct annihilation for Jüttner distributions and, dominant at
  the electronvolt temperatures of the experiments, positronium formation by
  radiative capture and by charge exchange with neutrals. Radiative
  positronium formation is hydrogen-like with reduced mass m/2 and is checked
  against scaled hydrogen rates. Ground-state capture is
  `milca_hydrogenic_recombination`, and excited states and charge exchange
  follow.
- **Geometry.** Dipole and stellarator vacuum fields from the equilibrium
  lanes.
- **Stability.** Linear drift-kinetic and gyrokinetic stability in slab,
  dipole and stellarator geometry, checked against the analytic results above
  once the gyrokinetic branch exists.
- **Diagnostics.** The annihilation gamma-ray signal from the annihilation and
  positronium rates.

## Reference limits

- Charge conjugation: a symmetric pair plasma is invariant under species
  exchange, and every pair-plasma result is checked against this symmetry.
- Equal-mass limit: electron-ion models with ion mass set to the electron mass
  and reversed charge reproduce the pair results.
- Low energy: Bhabha scattering reduces to Coulomb scattering with exchange,
  and Dirac annihilation gives σv → π r_e² c (`qed_tree_level`, `qed_thermal`).

## Order

After P1g: positronium formation rates and the positron species in the
kinetic models, then linear stability in dipole geometry against Helander
(2014) and Kennedy et al. (2020).

## Sources

- P. Helander, Phys. Rev. Lett. 113, 135003 (2014).
- P. Helander and J. W. Connor, J. Plasma Phys. 82 (2016),
  doi:10.1017/S0022377816000490.
- E. V. Stenson et al., Phys. Rev. Lett. 121, 235005 (2018).
- D. Kennedy et al., J. Plasma Phys. 86 (2020), doi:10.1017/S0022377820000276.
- M. R. Stoneking et al., J. Plasma Phys. 86 (2020),
  doi:10.1017/S0022377820001385.
