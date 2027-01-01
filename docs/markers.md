# Guiding centres on the CPU and on the GPU

One pusher follows fast ions in Boozer angles, on the CPU with OpenMP and on one NVIDIA card. Both use the same generated equations, the same field and the same steps.
`alpha_orbits` takes `device = 'cpu'` (default), `'gpu'` (rates in single precision) or `'gpu-double'`, [model and input](wall-loads.md#confined-region).

| Place | Content |
|---|---|
| `gen/gen_boozer_orbit.f90` | equations, tangent and adjoint for Fortran and CUDA |
| `src/mhd/boozer_mc.f90` | field, births, orbits with collisions, CPU |
| `src/mhd/boozer_mc_path.f90` | orbits with fixed steps and their derivatives, CPU, tables of the field for the card |
| `src/mhd/boozer_mc_gpu.cu`, `.f90` | both on the card. CUDA is switched on with `-DMILCA_ENABLE_CUDA=ON` |

## Equations

With \(r=\sqrt s\), \(u=mv_\parallel/(ZeB)\), \(w=\mu/(Ze)\) and the Lagrangian (11) of [wall loads](wall-loads.md#confined-region), the state is
\(\mathbf y=(r\cos\theta,\,r\sin\theta,\,\zeta,\,u)\), regular at the axis, and

$$
\dot{\mathbf y}=\mathbf f(\mathbf y;w,k),\qquad k=\frac m{Ze},\qquad H=\frac{u^2B^2}{2k}+wB=\text{const}. \tag{1}
$$

The same bracket, for any Hamiltonian in the place of \(H\), moves the markers in Alfvén waves (`boozer_motion`, [Alfvén eigenmodes](alfven.md)). FortSym proves \(\dot H=0\).
Markers of the edge move in space or in a torus without Boozer angles and keep their own equations.

## Derivatives of an orbit

`boozer_mc_path_jvp` and `boozer_mc_gpu_jvp` integrate the variational equation with the stages and weights of the orbit itself,

$$
\dot{\delta\mathbf y}=\frac{\partial\mathbf f}{\partial\mathbf y}\delta\mathbf y+\frac{\partial\mathbf f}{\partial w}\delta w+\frac{\partial\mathbf f}{\partial k}\delta k, \tag{2}
$$

and are the derivative of the discrete orbit with fixed steps. The VJP is its transpose, from the last step to the first, and stores 32 bytes per orbit and step.

- Inputs are the birth, \(w\) and \(k\). Derivatives with respect to the field are missing.
- \(\delta\mathbf y\) of a chaotic orbit grows exponentially. The number of lost particles is a sum of steps, whose derivative this is not.

## Work on the card

- \(B\) and \(B_r/r\) are one quintic spline. Its evaluation takes 90 % of the time of the orbits on the CPU, the equations 3 %. The card evaluates the same spline from polynomials in each cell.
- Every thread follows one particle and takes the next one when its own has ended, up to 262144 at once.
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

The steps, not the precision, set the error down to \(10^{-9}\). There, rounding costs 1.5 times as many steps. 2048 particles leave a card idle: 32 times as many, for 0.3 ms, take 6.4 times as long.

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
| all particles to their end, card in double | same fate for all 96, median difference of \(r\) 6e-11 |
| card in single | another fate for 1 of 96, as from twice the tolerance. Median difference of \(r\) 3e-4, 5e-4 from twice the tolerance |

After some hundred transits two orbits with different rounding differ by more than the tolerance, and only numbers of losses can be compared.

## Limits

No collisions, tallies, charge exchange or wall on the card. `alpha_orbits` refuses them there.

## Sources

- R. G. Littlejohn, J. Plasma Phys. 29, 111 (1983): Lagrangian of the guiding centre.
- R. B. White and M. S. Chance, Phys. Fluids 27, 2455 (1984): orbits in Boozer angles.
- J. R. Dormand and P. J. Prince, J. Comput. Appl. Math. 6, 19 (1980): steps.
- M. Landreman and E. Paul, Phys. Rev. Lett. 128, 035001 (2022): equilibrium of the table.
