# Forces and stresses of the coils

The coils push each other apart along their plane and, in a tokamak, towards the axis of the torus. The inner leg of a tokamak coil and the support of stellarator coils then set how much
steel fits beside the superconductor. The model gives forces, stored energy, the stress of the inner leg with exact derivatives, and the radial build that must hold them.

`device_engineering` ([input](../doc/user/device-engineering.md)) is the program with the namelists `&radial_build` and `&coil_stress`, `milca_coil_stress` the module. Pointwise mathematics is
generated from `gen/gen_magnets.f90`, which also proves the balance of forces in a layer. Field and superconductor are in [magnets](magnets.md).

## Coil of a tokamak without bending

A coil under constant tension has the radius of curvature $kr$ with $k = \tfrac12\ln(r_o/r_i)$, because its field falls as $1/r$ [1]. Between the radii $r_i$, $r_o$ of the centres of the legs, with
$r_0 = \sqrt{r_ir_o}$, the modified Bessel functions $I_0(k)$, $I_1(k)$ and $X = \pi(R_0B_0)^2/\mu_0$:

| Quantity | Formula |
|---|---|
| half height of the straight leg | $\pi r_0kI_1$ |
| length of a coil | $2\pi r_0k(I_0 + I_1)$ |
| vertical force on the upper half of all coils | $X\ln(r_o/r_i)$ |
| stored energy | $2\pi r_0k\,[k(I_0 + I_1) - I_1]\,X$ |
| hoop force of the vault per length, integral of the hoop stress over all layers | $F_h=\int f\,r\,dr$ with the force density $f$ of the winding pack, next section |
| centring force per length of a leg | $2\pi F_h/n$ |

## Inner legs as a cylinder of layers

Wedged legs form a long cylinder: nose of the cases, winding pack between the sides of the cases, front. Each layer is transversely isotropic with the stiffness $E_t$ in the plane and $E_z$ along the
leg and carries the force density $c_0 + c_1r + c_m/r$ along the radius. With $q = \nu^2E_t/E_z$, $E' = E_t/(1-q)$, $\nu' = (\nu+q)/(1-q)$, $K = E'/(1-\nu'^2)$ the displacement is

$$u = ar + \frac br - \frac1K\left(\frac{c_0r^2}3 + \frac{c_1r^3}8 + \frac{c_mr\ln r}2\right). \tag{1}$$

- $2n+1$ linear equations give $a$, $b$ of each layer and the common axial strain: no pressure at both surfaces, equal displacement and radial stress at interfaces, given axial force.
- Current of density $j$ in the smeared field of all coils: $c_1 = -\mu_0j^2/2$, $c_m = \mu_0j^2r_1^2/2$. Long solenoid with the field $B$ in its bore: $c_0 + c_1r = B^2(r_2-r)/\mu_0(r_2-r_1)^2$.
- Beside the pack the sides of the cases fill the share $s$ of the circumference: $1/E_t = s/E_s + (1-s)/E_p$, $E_z = sE_s + (1-s)E_{pz}$.
- Derivatives come from the differentiated equations with the same matrix.

The printed stress is the largest difference of the principal stresses at the inner face of the nose (Tresca), where it is largest in this model. Bending at the edges of the case comes on top.

## Coils of any shape

Their energy follows from the inductances of closed lines. The own term replaces the section by a length, as the field does [2]. For the structure the virial theorem holds,

$$\int(\sigma_1+\sigma_2+\sigma_3)\,dV = W_B, \tag{2}$$

so a structure pulled in one direction with the stress $\sigma$ everywhere has the mass $\rho W_B/\sigma$. Tension in two directions would need half of it, compression and bending need more: real coils
are 12 and 50 times heavier (below). A stress of a stellarator coil needs finite elements and is not predicted here.

## Errors

| Quantity | Stated error | Reason |
|---|---|---|
| vertical force, toroidal force | 2 to 3 % | size of the winding pack |
| energy, centring force, height of tokamak coils | 5 % | shape of real coils |
| energy of coils of any shape | calculated, 0.2 % for W7-X | see below. A current that is not uniform in the pack is not included |
| Tresca stress of the nose without bending (membrane) | 15 % | stiffness of the winding pack, next section |
| largest local stress of the nose | 1.4 times the printed stress in ITER | bending at the edges of the case is not in the model |
| out-of-plane forces, insulation, fatigue | not included | |

The energy of coils of any shape has three errors: the change with twice as many points of the lines, the section of each coil over its radius of curvature, and the sections of two coils over their
distance. The second is $0.017\,(d/R_\kappa)^2$ of the own energy, $d$ the larger side: rings of 25 sections with sides of 0.05 to 0.3 of the radius against 40² circles in each give -0.016 (0.05 across and 0.3 along the axis) to 0.006. The third follows
from the second derivatives of $1/r$.

## Checks

| Check | Result |
|---|---|
| rotating tube with free ends, two layers, against the textbook [3] | 1e-9 |
| three unlike layers against the integration of the two equations from the inner face | 1e-6, error of the integration |
| loads against $B^2/2\mu_0$ | 1e-7, midpoint rule |
| hoop force of the vault against the forces between 18 and 72 separate legs | 1.4 %, 0.1 %, smearing of the coils |
| D shape: height, length, energy against the integrated curve, force against the tension | 1e-8 |
| inductance of a ring with sides 0.04 and 0.06 m and the radius 1 m against Grover [4] | 1.8e-4, his constant holds within 0.2 % |
| energy of two rings with sides 0.2 and 0.3 m against 20² circles in each, 20 and 0.5 m apart | -0.03 and -0.7 %, stated 0.2 and 0.8 % |
| the same 20 m apart, 0.1 m across and 0.3 m along the axis | -0.11 %, stated 0.15 % |
| all derivatives against differences | 1e-6 |
| [PROCESS](https://github.com/ukaea/PROCESS) `extended_plane_strain` with the same layers, 16 stresses of two coils | equal within 0.05 MPa, the last printed digit |

## Published designs

Table [`structure.csv`](../benchmarks/engineering/structure.csv), script `structure.py`.

| Quantity | MILCA | Published | Deviation | Cause |
|---|---|---|---|---|
| ITER, vertical force on half a coil | 205.9 MN | 205 MN [5] | 0.4 % | |
| ITER, centring force of a coil | 450 MN | 403 MN [5] | 12 % | **open**, see below, and shape of the coil |
| ITER, toroidal force in the vault | 153.9 MN/m | 142 MN/m [5] | 8.4 % | **open**, see below |
| ITER, stored energy | 40.7 GJ | 41 GJ [5] | -0.7 % | |
| ITER, Tresca stress of the nose without bending | 488 MPa | 520 MPa [5] | -6 % | edges of the nose, stiffness of the pack |
| W7-X at 3 T on the axis, stored energy | 0.567 GJ | 0.6 GJ [6] | -5 % | published value has one digit |
| ITER, mass in pure tension at 667 MPa | 482 t | 5616 t [5] | factor 12 | bending, compression, winding pack |
| W7-X at 3 T, the same | 6.7 t | 335 t [7] | factor 50 | the same, and a structure built for stiffness. Coils without their support |

- ITER's sizes come from the drawings of [5]: the section of the inner leg is to scale, with conductors of 43.4 mm and wedge faces at 20 degrees. This gives 2.17, 2.38, 2.99 and 3.09 m within 0.5 %.
  The outer leg at 10.6 m is read from the elevation within 0.1 m, which changes the vertical force by 0.7 %.
- The published toroidal force is that of a current sheet at the outer face of the winding pack, $\mu_0(NI)^2/8\pi^2r_p=143.6$ MN/m. A uniform current between 2.38 and 2.99 m gives 153.9 MN/m, and the forces between 18 separate legs
  151.8 MN/m. [5] does not say how its value was calculated, and its pack is narrower at the inner face, which moves the current outward.
- The stiffness of its winding pack is not published. 71 GPa across the conductor makes the pack take the published share of 60/142, and the stress follows. With 60 to 100 GPa it is 503 to 455 MPa.
- [5] gives 665 MPa for the largest local stress of the nose, 1.3 times its membrane stress.

## Sources

1. J. File, R. G. Mills, G. V. Sheffield, *Large superconducting magnet designs for fusion reactors*, IEEE Trans. Nucl. Sci. 18 (1971) 277.
2. M. Landreman, S. Hurwitz, T. M. Antonsen, arXiv:2310.12087.
3. S. P. Timoshenko, J. N. Goodier, *Theory of Elasticity*, rotating disks and tubes.
4. F. W. Grover, *Inductance Calculations*, geometric mean distance of a rectangle.
5. ITER Plant Description Document, chapter 2.1, G A0 FDR 1 01-07-13 (2001), tables 2.1.1-1, 2.1.1-2, 2.1.2-2, figures 2.1.1-1, 2.1.4-1.
6. M. Wanner, *Design goals and status of the Wendelstein 7-X project*, 12th International Stellarator Workshop, Madison (1999), table 1.
7. T. Rummel et al., *The superconducting magnet system of the stellarator Wendelstein 7-X*, pure.mpg.de item 2145960: 50 coils of 5.5 t and 20 of 3 t.
