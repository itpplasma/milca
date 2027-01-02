# Guiding centres on the CPU and on the GPU

One pusher follows fast ions in Boozer angles, on the CPU with OpenMP and on one NVIDIA card. Both use the same generated equations, field, steps, collisions and random numbers, and give the same sums over the ions.
`alpha_orbits` takes `device = 'cpu'` (default), `'gpu'` (rates in single precision) or `'gpu-double'`, [model and input](wall-loads.md#confined-region). Alpha particles and [beam ions](fast-ions.md) run there with all options.

| Place | Content |
|---|---|
| `gen/gen_boozer_orbit.f90` | equations, tangent and adjoint for Fortran and CUDA |
| `src/mhd/boozer_mc.f90` | field, births, orbits with collisions, CPU |
| `src/mhd/boozer_mc_collide.f90` | collisions, CPU. Friction and diffusion from `gen/gen_edge_impurity.f90`, also for CUDA |
| `src/mhd/boozer_mc_midpoint.f90` | [symplectic steps](#symplectic-steps) without collisions, with their derivatives, CPU |
| `src/mhd/boozer_mc_path.f90` | orbits with fixed steps and their derivatives, CPU, tables of the field for the card |
| `src/mhd/boozer_mc_score.f90` | derivatives of losses |
| `src/mhd/boozer_mc_gpu.cu`, `.f90` | all of this on the card except flights of atoms and ways outside of the plasma. CUDA is switched on with `-DMILCA_ENABLE_CUDA=ON` |

## Equations

With \(r=\sqrt s\), \(u=mv_\parallel/(ZeB)\), \(w=\mu/(Ze)\) and the Lagrangian (11) of [wall loads](wall-loads.md#confined-region), the state is
\(\mathbf y=(r\cos\theta,\,r\sin\theta,\,\zeta,\,u)\), regular at the axis, and

$$
\dot{\mathbf y}=\mathbf f(\mathbf y;w,k),\qquad k=\frac m{Ze},\qquad H=\frac{u^2B^2}{2k}+wB=\text{const}. \tag{1}
$$

The same bracket, for any Hamiltonian in the place of \(H\), moves the markers in Alfvén waves (`boozer_motion`, [Alfvén eigenmodes](alfven.md)). FortSym proves \(\dot H=0\).
Markers of the edge move in space or in a torus without Boozer angles and keep their own equations.

## Symplectic steps

`control%integrator = 'midpoint'` takes the implicit midpoint rule for orbits without collisions, sums, atoms and ways outside, on the CPU and on the card. With \(\chi=\int\iota\,ds\) and \(K=B_\psi\) the coordinates

$$
\mathbf z=(\rho\cos\alpha,\ \rho\sin\alpha,\ \zeta,\ P),\qquad \rho^2=s+\frac{uI}{\psi_s},\quad \alpha=\theta-uK,\quad P=\frac{uG}{\psi_s}-\chi \tag{5}
$$

turn the Lagrangian into \(\psi_s(\rho^2\dot\alpha+P\dot\zeta)-H\) up to \(uK\,d(uI)/dt\), a term of second order in the gyroradius that is zero without \(K\). The symplectic form is constant, so that

$$
\mathbf z_1=\mathbf z_0+h\,\dot{\mathbf z}(\mathbf y_m),\qquad \mathbf z(\mathbf y_m)-\tfrac h2\dot{\mathbf z}(\mathbf y_m)=\mathbf z_0 \tag{6}
$$

is a symplectic map without \(K\), regular at the axis. The rates contain \(K\) in full. The error of \(H\) is of second order in \(h\) and does not grow with the time. FortSym generates \(\mathbf z\), \(\dot{\mathbf z}\) and their derivatives.

- Newton's method for \(\mathbf y_m\) starts from the cubic through the last four and stops after a correction below \(10^{-3}\), whose square is the error left. This takes the field at one to two places per step, with its second derivatives.
- An orbit whose equation does not converge starts again with half the step.
- `control%step_length` is the step along the field in m. With 0 it is chosen from 256 births, spread over all, and 1000 steps such that the relative error of the energy is `control%energy_error`, \(10^{-3}\) (rms), and at most \(2\pi G/(32B)\), which gives 0.3 % in the frequency of a motion once around the torus.
- `midpoint_path_jvp` and `midpoint_path_vjp` are the derivative of the map (6) by birth, \(w\) and \(k\), and its transpose, with one linear system of four equations per step, on the CPU.
- The card takes the same steps and iterations. With `'gpu'` field and Newton's step are in single precision, \(\mathbf z\) and \(\mathbf y_m\) in double.

The adaptive steps stay the default. They hold the error of a single orbit, and only they have collisions.

## Collisions, sums and flights

- **Collisions** follow a step with a chance and for a time that give every place its time ([confined region](wall-loads.md#confined-region)). With the friction \(A\) and the diffusion \(D_\parallel,D_\perp\) of the Maxwellian electrons and ions at the speed \(v\), and normal numbers \(n_i\),

$$
\mathbf v\to(v+Ah+\sqrt{D_\parallel h}\,n_1)\,\mathbf e+\sqrt{D_\perp h}\,(n_2\mathbf e_2+n_3\mathbf e_3). \tag{3}
$$

  For \(D_\perp h<0.1\,v^2\) the kick across \(\mathbf v\) turns it instead and keeps its length. The moments of both agree to first order in \(h\).
- **Random numbers** are those of FortNum, a function of seed, particle and count. The card computes the same function, so that an ion gets the same numbers on both, in any order of the work.
- **Sums** (number, pressures, current, heating, losses, reactions by radius, age and batch) are added in double on the card.
- **Charge exchange** and the crossing of the edge are found on the card. The flight of the atom and the way of the ion around the plasma to the wall or back run on the threads of the CPU with the routines of a CPU run. The ion then returns to the card. Meanwhile the card waits, so that many flights make it slower.

Collisions, place, time and sums are double with `'gpu'` too.

## Derivatives of an orbit

`boozer_mc_path_jvp` and `boozer_mc_gpu_jvp` integrate the variational equation with the stages and weights of the orbit itself,

$$
\dot{\delta\mathbf y}=\frac{\partial\mathbf f}{\partial\mathbf y}\delta\mathbf y+\frac{\partial\mathbf f}{\partial w}\delta w+\frac{\partial\mathbf f}{\partial k}\delta k, \tag{2}
$$

and are the derivative of the discrete orbit with fixed steps. The VJP is its transpose, from the last step to the first, and stores 32 bytes per orbit and step.

- Inputs are the birth, \(w\) and \(k\). Derivatives with respect to the field are missing.
- \(\delta\mathbf y\) of a chaotic orbit grows exponentially. The number of lost particles is a sum of steps, whose derivative this is not.

## Derivatives of losses

With the density \(p(x_0)\) of the births and the indicator \(1_L\) of the lost ones, \(P=\int p\,1_L\,dx_0\). \(1_L\) does not depend on the profile of the births \(b(r)\), linear between its points \(b_k\), so that ([likelihood ratio](#sources))

$$
\frac{\partial P}{\partial\ln b_k}=\mathrm{cov}\Big(1_L,\frac{b_kh_k(r)}{b(r)}\Big), \tag{4}
$$

with the hat function \(h_k\) of the point \(k\). `boozer_mc_loss_births` returns (4) for the number and the energy lost, each with its standard error, from the run that gives \(P\), on the CPU or on the card. Births must be drawn from the profile, not read from a file. `slopes_file` of
`alpha_orbits` writes the table. A change of density and temperature enters by \(\delta P=\sum_k\partial P/\partial\ln b_k\,\delta\ln b_k\), when it acts on the births only. The adjoint is the same row of numbers.

A parameter of the orbits (field, energy, collisions) moves the border of the lost births and needs another estimator, which is missing.

## Work on the card

- \(B\) and \(B_r/r\) are one quintic spline. On the CPU both components are evaluated together, which with the search of the cell is a little more than half of the time of the orbits (sampled with `perf`). The card evaluates the same spline from polynomials in each cell.
- Every thread follows one particle and takes the next one when its own has ended, up to 262144 at once.
- When only 64 particles per thread of the CPU are left, the card stops and the CPU takes them to their end with the same random numbers (`tail` of `boozer_mc_gpu_t`, 0 switches it off). The last ions are the slowest, and for a few particles a card is no faster than a core.
- Place and time are double. Field and rates are single with `'gpu'`: an increment of a step is added with a relative error of \(6\times10^{-8}\), and the place does not lose digits.
- Two measures keep the energy: coefficients of the splines times 120 are whole numbers, exact in single precision, and the error of a step is summed from differences of the rates.

## Errors

| Error | Statement |
|---|---|
| step | error per step below `control%tolerance` in the norm of the controller. The change of \(H\) is given for every particle. Neither bounds the error of the place |
| single precision | measured against double, below |
| share of losses | standard error from the number of births, `alpha_orbits` |
| field | deviation of the chart from Boozer angles, printed by `alpha_orbits`. The error of the spline is not estimated |

Precise QA of Landreman and Paul (2022) at the size of a reactor, 2048 alpha particles born at \(s=0.5\), 3 ms, field on \(32\times64\times32\) points, RTX 5060 Ti:

| Tolerance | \(H\), rms, single | double | Lost, single | double | Time (s), single | double |
|---|---|---|---|---|---|---|
| \(10^{-7}\) | 1.3e-5 | 1.5e-5 | 137 | 137 | 1.1 | 5.6 |
| \(10^{-8}\) | 7.7e-7 | 1.5e-6 | 139 | 140 | 1.7 | 9.0 |
| \(10^{-9}\) | 6.3e-8 | 6.1e-8 | 138 | 138 | 4.3 | 14.0 |

On a finer grid double precision gains more than single. The same births, 1 ms, all runs lose the same 128 of 2048, RTX PRO 6000:

| Grid | Tolerance | \(H\), rms, single | double | Steps, single | double |
|---|---|---|---|---|---|
| \(32\times64\times32\) | \(10^{-8}\) | 3.5e-7 | 5.2e-7 | 1.24e7 | 1.23e7 |
| | \(10^{-9}\) | 4.6e-8 | 2.5e-8 | 2.78e7 | 1.96e7 |
| | \(10^{-10}\) | 3.6e-8 | 4.0e-9 | 2.24e8 | 3.11e7 |
| \(64\times128\times128\) | \(10^{-8}\) | 1.1e-6 | 2.7e-8 | 1.24e7 | 1.23e7 |
| | \(10^{-9}\) | 5.8e-8 | 7.8e-9 | 2.80e7 | 1.96e7 |
| | \(10^{-10}\) | 3.7e-8 | 3.4e-9 | 2.25e8 | 3.11e7 |

- Below a tolerance of \(10^{-8}\) rounding disturbs the choice of the steps. At \(10^{-10}\) single precision takes 7 times as many and is slower than double, and its energy error stays near 4e-8.
- At \(10^{-8}\) on the fine grid the energy error of single precision is 40 times that of double. Within 1 ms this changes no loss.
- Over 1 s it does not show: in W7-X the energy error is 3.5e-4 in single on the card and 4.3e-4 in double on the CPU, in a quasi-helical field 8.6e-4 in both.

Use `'gpu'` with a tolerance of \(10^{-8}\) or \(10^{-9}\) for losses, and `'gpu-double'` where a single orbit counts.

## Time and losses

[One script](../benchmarks/alpha-loss/gpu.py) runs the same 2048 births in MILCA and [SIMPLE](https://github.com/itpplasma/SIMPLE) 2.2.0, 10 ms without collisions, in files of VMEC at the size of a reactor
([all runs](../benchmarks/alpha-loss/gpu.csv)). For many particles the births are repeated. The card is an RTX PRO 6000 Blackwell Max-Q (single precision), the node has two AMD EPYC 9455 with 96 cores (double).
Times are those of the orbits, per particle. The rest of a run of MILCA, equilibrium, field and files, takes 9 to 14 s for 2048 and 21 to 29 s for 65536 particles with the card and 8 threads, and 2 to 6 s on the node.

| Equilibrium | Code | Energy error, card / node | Card, 65536 particles (ms) | Node, 16384 particles (ms) | Lost of 2048, card / node |
|---|---|---|---|---|---|
| LP-QA | MILCA, \(10^{-8}\) | 6.0e-6 / 1.1e-7 | 0.41 | 2.5 | 151 / 158 |
| | MILCA, \(10^{-6}\) | 2.1e-4 / 2.1e-4 | 0.16 | 1.0 | 151 / 154 |
| | SIMPLE, midpoint | not given | 0.042 | 0.095 | 153 / 155 |
| N3ARE | MILCA, \(10^{-8}\) | 2.8e-6 / 1.7e-6 | 1.1 | 6.8 | 433 / 431 |
| | MILCA, \(10^{-6}\) | 1.4e-3 / 1.4e-3 | 0.43 | 2.8 | 435 / 443 |
| | SIMPLE, midpoint | not given | 0.16 | 0.17 | 439 / 435 |
| W7-X | MILCA, \(10^{-8}\) | 3.6e-6 / 4.3e-6 | 1.7 | 10.4 | 529 / 527 |
| | MILCA, \(10^{-6}\) | 1.6e-3 / 1.6e-3 | 0.67 | 4.3 | 524 / 525 |
| | SIMPLE, midpoint | not given | 0.16 | 0.18 | 542 / 542 |

- With many particles one card is 6 times as fast as one node of 96 cores. For 2048 particles both take about the same time, and with the rest of the run the node is faster.

The midpoint rule for the same 2048 births over 10 ms on 32 threads of one EPYC 9455 that had other jobs too. Adaptive steps at \(10^{-6}\) and both midpoint rules ran in turn in one job, twice. Time of the orbits in s, and births lost only in this run / only in MILCA at \(10^{-8}\):

| Equilibrium | MILCA, \(10^{-8}\) | MILCA, \(10^{-6}\) | MILCA, midpoint | SIMPLE, midpoint | Energy error of MILCA, \(10^{-6}\) / midpoint |
|---|---|---|---|---|---|
| LP-QA | 6.9 | 2.1, 5 / 13 | 1.0, 6 / 12 | 0.6, 6 / 11 | 2.2e-4 / 6.0e-5 |
| N3ARE | 15.2 | 6.0, 58 / 59 | 2.2, 59 / 58 | 0.8, 67 / 69 | 1.6e-3 / 1.2e-3 |
| W7-X | 26.4 | 9.4, 29 / 41 | 2.9, 31 / 32 | 0.9, 38 / 39 | 1.8e-3 / 1.0e-3 |

- The midpoint rule is 2 to 3 times as fast as the adaptive steps at \(10^{-6}\), with the same or a smaller error of the energy. Ions lost within 0.1 ms leave at the same time within 4e-4 (median).
- Ten times longer, over 0.1 s in LP-QA, the error of the energy of the adaptive steps at \(10^{-6}\) is ten times larger, 2.2e-3, that of the midpoint rule is 8.3e-5. It takes 10 s, the adaptive steps at \(10^{-6}\) 21 s and at \(10^{-8}\) 53 s with 1.1e-6.
- SIMPLE needs 1.7 to 3.1 times less time still. It computes in single precision, MILCA on the CPU in double.

The same on one card, 65536 particles, time of the orbits in s and error of the energy (rms):

| Equilibrium | MILCA, \(10^{-6}\) | MILCA, midpoint | SIMPLE, midpoint | Lost of 2048 |
|---|---|---|---|---|
| LP-QA | 8.7, 2.1e-4 | 3.5, 6.1e-5 | 2.7, 2.6e-5 | 151 / 150 / 153 |
| N3ARE | 23.8, 1.4e-3 | 7.2, 2.1e-3 | 9.9, 3.6e-4 | 435 / 438 / 439 |
| W7-X | 38.0, 1.6e-3 | 10.3, 1.0e-3 | 10.0, 7.7e-4 | 524 / 526 / 542 |

- The midpoint rule is 2.5 to 3.7 times as fast as the adaptive steps, and takes 0.7 to 1.3 times the time of SIMPLE, which chooses shorter steps in N3ARE and W7-X. The set-up of a run, 20 to 30 s, is then longer than the orbits.
- On the card SIMPLE is 3 to 11 times faster than the adaptive steps of MILCA. It prints no energy error. Taken from its orbits, with 2048 births on the CPU, it is 2.6e-5 in LP-QA, 3.4e-3 in N3ARE and 3.6e-3 in W7-X.
- The times of the node in this table are those of the adaptive steps before the joint evaluation of the splines, which takes 41 to 46 % of the time at \(10^{-6}\).
- Against MILCA on the node at \(10^{-8}\), the numbers lost differ by at most 1.8 standard errors, from the births that only one of both runs loses. Those are 0.5 to 1 % of the births in LP-QA, 3 to 4 % in W7-X and 5 to 7 % in N3ARE. Another tolerance alone changes as many.

## Checks

Tests `boozer_mc_path_*`, in a stellarator with 31 of 96 particles lost:

| Check | Result |
|---|---|
| polynomials of the cells against the splines of the CPU | 2e-15 |
| error of the place at half the step | order 4.8 (5) |
| JVP against differences of fourth order in the step | 3e-8 |
| \(\delta H\) from the JVP constant along the orbit | 9e-7, error of the steps |
| VJP against JVP | 7e-13 |
| card in double against the CPU, 200 steps: place, JVP, VJP | 1e-13, 1e-12, 8e-13 |
| card in single | 6e-6, 9e-5, 1e-4 |
| midpoint rule against the steps of fifth order: error of the place at half the step | order 2.00 |
| its JVP against differences, VJP against JVP | 2e-8, 1e-14 |
| form \(2\,dX\wedge dY+dP\wedge d\zeta\) after 100 steps against that at the start | 1.4e-7 with \(K\), 2e-17 without |
| its energy error over 20 and 200 lengths of the field | 1.1e-4 and 1.0e-4 |
| its losses against the adaptive steps at \(10^{-9}\) | another fate for 1 of 96 with 25 lost, early losses within 0.3 steps |
| all particles to their end, card in double | same fate for all 96, median difference of \(r\) 6e-11 |
| card in single | another fate for 1 of 96, as from twice the tolerance. Median difference of \(r\) 3e-4 to 5e-4 on two cards, 5e-4 from twice the tolerance |
| births with their own energies and weights, 15 % lost, losses on the card against the CPU | 1e-8 in both precisions |
| moments of the kick (3) over the normal numbers, up to the third | 1e-10. The turned kick differs from it in second order of \(h\) |
| midpoint rule on the card against the CPU, to the end | another fate for 1 of 96. Median difference of \(r\) 3e-11 in double, 2e-6 in single, error of the energy the same |
| card in double with collisions, sums and reactions against the CPU, 2000 alpha particles over some hundred steps | \(s\) 8e-8, energy 5e-9 of that at birth, sums 4e-8 |
| the same to the end, 1920 alpha particles slowed down or lost | another end for 1 in double and 180 in single, 142 from twice the tolerance. Heat and losses within 1.6 standard errors |
| card in double with 6500 flights of atoms and 2900 ways outside of 3000 ions | the same end for all, \(s\) 4e-7 |
| these checks of the card with 12 or 125 particles per thread handed to the CPU | the same limits |
| energy of the births against heat, losses and ions left, on the card | 2e-14 |
| derivative (4) for births outside of \(r=0.75\), lost at once, 200000 births | within 2.5 standard errors of the quadrature over the volume of the chart, within 0.2 % with 12.8 million |
| (4) against other runs: LP-QA, 400000 births each, 1 ms, \(b(0.75)\) from 0.2 to 0.3 of the centre | loss rises by 0.0114 ± 0.0001 from (4) at 0.25, by 0.0117 ± 0.0005 in the runs at 0.2 and 0.3 |
| standard error of (4) against the spread of 40 batches | ratio 1.03 to 1.12, expected \(1\pm0.11\) |

After some hundred transits two orbits with different rounding differ by more than the tolerance, and only numbers of losses can be compared.

## Limits

- Derivatives with collisions are missing, except (4). So are those of the sums.
- One card, one node. Flights of atoms and ways outside run on the CPU.

## Sources

- R. G. Littlejohn, J. Plasma Phys. 29, 111 (1983): Lagrangian of the guiding centre.
- R. B. White and M. S. Chance, Phys. Fluids 27, 2455 (1984): orbits in Boozer angles.
- J. R. Dormand and P. J. Prince, J. Comput. Appl. Math. 6, 19 (1980): steps.
- M. Landreman and E. Paul, Phys. Rev. Lett. 128, 035001 (2022): equilibrium of the table.
- P. W. Glynn, Commun. ACM 33, 75 (1990): derivative of an average by the likelihood ratio.
