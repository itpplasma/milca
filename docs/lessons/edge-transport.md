# Lessons: edge transport

Scope: density, flow, temperatures and potential of the plasma edge with walls, drifts and atoms, solved by
`milca_flow_3d`. Equations are in [transport-3d.md](../transport-3d.md).

Reference: published state of TCV-X21 from [SOLPS-ITER](https://arxiv.org/abs/2609.27435) with kinetic atoms and carbon,
and the measurements of [TCV-X21](https://arxiv.org/abs/2109.01618). Notation: legs are the pieces of a field line between
a node and the next plane or a wall, the private region lies below the X-point between the two divertor legs.

## Missing terms

- **Stress of the ions up to the wall.** The stress along the field stopped at the last node. In front of a wall the
  ions speed up most, so these nodes felt only the stress of their other side, with the wrong sign of the sum.
  The flow into the plates became too fast next to them and the private region held twice the density.
  A flux that ends at a boundary needs its last stretch in every equation it enters. The check is a flow
  \(u\propto s\) up to the plates, whose constant stress may push no node.
- **E x B through the wall.** With E x B that stops in the cell at the wall the plasma piles up there. It has to enter
  the sheath, and the speed of sound at the wall includes it.
- **Magnetic drift at the wall.** The cell at the wall needs its faces on the wall in the magnetic drift as well.
  Without them ions move along the plate.
- **Drifts through surfaces in the vacuum.** A surface that ends the plasma beside the wall has to let the drifts pass.
  Closed, it collected the ions below the X-point and the density rose towards the surface of the private region, where that of the
  reference falls. A condition "flux 0" there concerns the diffusion alone. The published fluxes show it, \(2\cdot10^{16}\) ions/s by
  diffusion and \(2\cdot10^{19}\) by drifts.
  On a grid in \(R,Z\) the surface has steps, and the flow along it leaves and enters through them. It has to carry one state
  in both directions, that at the surface. Any other choice makes the steps a source of ions as large as the whole loss.
  The slope towards the surface belongs to the neighbours of the cell alone. Fitted through the cell itself it made the state at the surface
  grow faster than the density of the cell. Where the flow enters, a cell with more ions then drew in still more. On 5.5 mm cells in forward field the
  density at the top of the outermost surface grew to ten times that of its neighbours within 0.1 ms, and Newton failed. A mean with the neighbours is no cure:
  a flow out of a cell then goes on when the cell is empty.
- **Atoms beside the plasma.** The particles of the atoms see the plasma as a spline. Where a surface in the vacuum ended
  it, the density fell by ten orders and the label of the surfaces jumped. The spline oscillated over several cells, and a
  quarter of all atoms counted as absorbed by the core while they flew through the private region and the divertor. All fields now go on
  smoothly and the cells beyond the surface are empty. The balance of particles closed with this error. Only atoms on the published plasma,
  counted by the place where they end, showed it.
- **Wall of the reference.** The wall of the equilibrium file has a baffle that the input of EIRENE does not have. It halved the
  molecules beside the plasma at the low-field side. The published output of EIRENE contains its wall.

## Path to the solution

- **Another grid as start.** A solution of 9 mm cells carried to 5.5 mm by local means let Newton fail with hot spots at the
  X-point. Three causes acted together, each with a cure of its own. Means of first order leave jumps in \(\phi\) that drive currents, a quadratic fit does not.
  The potential of a closed surface had no memory from step to step, which the inertia of the ions gives it. A solution
  with simpler atoms in between lay farther from both plasmas than they from each other.
- **Largest change as a probe.** The node with the largest change of a failing step and its neighbours name the cause sooner than any norm.

## Method of comparison

- **Operators on the state of the reference.** With the published plasma on the nodes of MILCA every term of every
  balance can be compared by itself. Pressure, inertia, drifts, diffusion and atoms agreed, the stress did not, first at the plates and then, for the settings below, above the X-point. Profiles
  of two converged solutions could not show this, since all fields had moved.
- **One field held at the reference.** With density, temperatures or potential held the error stayed. With the flow held it
  vanished, which pointed to the momentum balance.
- **Same quantity on both sides.** The heat of the ions at the sheath counts \(\frac32T_i\) or \(\frac52T_i\) per ion, a
  Mach number may be positive towards one plate or along the field, and sources may or may not contain the
  recombination. Each of these looked like an error of a code at first.
- **Weights in the output of the reference.** The published fluxes of momentum and of the corrected particles of SOLPS-ITER
  contain \(2\pi R\), since its momentum equation is that of the angular momentum. Read without it they look five times
  too large at \(R=0.8\) m, and the stress wrong by \(R/0.8\) m. A factor that is nearly constant over a region is no
  constant until it has been compared at small and large \(R\).
- **Settings from the output, not from their names.** The input of SOLPS-ITER limits the stress to the share 0.5 of \(p_i\). It does so before the
  factor \(\frac43\), so the share is 0.67. Its stress leaves out the strain of the drifts across the field. Both follow from the coefficients and limit factors
  that the published state contains, and the sum of all terms in each region shows that none is missing.
- **A small term with a steep slope.** \(B_p^2/B^2\) is 3 % at the edge of TCV-X21 and was left out of \(|B|\) in the drifts. The magnetic drift goes with the slope of \(1/B^2\), and there it is 20 % at the outer midplane. The published drift velocities,
  compared face by face with \(T\nabla(1/B^2)\), showed it. The test of the drifts had a field with \(B_p\ll B\) and an exact solution for \(B=B_\varphi\), so it could not.
- **Coefficients are not fluxes.** The conductivities in the output of SOLPS-ITER hold the whole area of a face, and the flux has the part that faces the field. Where the cells are slanted by 75 degrees the two differ by a factor of four, which looked like an error of the code.
  Rebuild the published flux from the published coefficients before judging them.
- **The mass of an impurity moves with the impurity.** Carbon has half of the mass of the deuterium in the inner leg of TCV-X21 and flows at another speed, 14 km/s rms apart. With its mass in the inertia of the fuel the density deviated by 6 % from the published one,
  with its own momentum by 4 %. The speed of sound at the plates does contain the mass of all ions.
  Two forms of the force failed in the small case with carbon. Held without a slope in the speed of the fuel it let the rounds diverge, and with the kinetic energy of carbon at its own speed, next to heat that moves with the fuel, it cooled the ions of a node without end.
- **Accuracy in the wrong coordinates.** Weights exact for fields linear in \(R,Z\) gave the corners of long bent cells a potential that varied along a surface where that of the cells did not. E x B then drove plasma across the surfaces and emptied the cells at the top of the inner leg.
  The test on straight cells could not show it. A potential constant on bent surfaces does.
- **Look at the densities before the rates.** The electrons lost 200 W too little in the outer leg of TCV-X21. With the published densities of carbon our rates gave the published loss within 0.2 %, so the densities of \(C^+\) to \(C^{3+}\) were too low.
  The search found friction of a slow single ion instead of a Maxwellian and a missing part of the pressure. Correcting both brought \(T_e\) at the plate closer to the published one but the loss by 9 W only, so they are not its cause, which is open. A test whose reference repeats the formula could not show it. An impurity that is the fuel itself does.
- **Finer cells do not cure a missing term.** On cells of 5.5 mm the excess in the private region grew.

## Newton that repeats itself

- **Equations without a solution.** A residual that falls by the same factor in every step, jumps back from the same value and starts again is no matter of the step length. Here the limit of the thermal force also acted on the heat that the current brings, which
  the reference does not do. The heat of a piece of a field line then had a minimum with a corner at equal temperatures, and the plasma asked for less.
- **How it was found.** Printed per step: the nodes with the largest difference between the residual and its linear prediction. All belonged to one leg and one equation.
- **Smoothing hides the cause.** A rounded corner also let Newton converge. The form of the term in the manual and in the published fluxes showed that the corner was an error.
- **The balance of one cell, term by term.** A cell above the X-point emptied by three orders within some steps. It lay at a surface that E x B crosses, which was the suspect. Printed per term, the faces brought ions in, and the field lines took ten times as
  many out. The flux of a leg held an empty end back only against a flow up to the speed of sound at the other one, and the flow there was faster.
- **Cells that feed themselves.** What flows in with the density of the cell itself belongs to its own coefficient, with the sign of growth. If outflow with the mean of two cells does not cover it, only a nonlinear term bounds the density, and Newton jumps between its solutions.
  Halved steps only hid this. One row of the matrix, printed at the cell with the largest change, showed it.
- **Three causes behind one picture.** On thin cells at the plates Newton fell back to steps of microseconds again and again, always near the plates. Each cause showed only when the one before was gone.
  The current was out of balance and heated the electrons, whatever the time step. Ions faster than sound left less momentum at the plate than they had, which has no steady state. And where the mean flow and the pressure drive plasma opposite ways, the density was taken from the wrong end and the momentum jumped.
- **No short step helps against a surplus that has no inertia.** If the change of a quantity does not fall with the time step, the equation that drives it lacks a time derivative and has to be solved first.
- **Scan the state through the switch.** An upstream choice may switch only where the flux that it multiplies is zero. A test that halves the step of a scan shows a jump, and a check of derivatives at single states does not.
- **A cure belongs to every place of the term.** Between cells the slope of the limited stress had been that of a held viscosity for long, on the last stretch to the plate it was still the tangent. The flow of the last cell then jumped between both limits.
