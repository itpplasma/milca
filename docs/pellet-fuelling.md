# Penetration of fuel pellets and their source of density

A frozen pellet of hydrogen isotopes flies on a straight line into a tokamak or stellarator with nested flux surfaces. How
deep it gets, where its atoms stay, and how large the errors are follow from `src/mhd/pellet.f90` and the program
`pellet_fuelling` ([input](../doc/user/mhd/pellet.md)). The equilibrium is any chart $x(\rho,\theta,\zeta)$ of
`milca_flux_chart`.

## Model

The heat of the electrons evaporates a neutral cloud that shields the pellet. The mass lost per second is [1, 2]

$$
G=G_0\left(\frac{T}{2\,\mathrm{keV}}\right)^{5/3}\left(\frac{r}{2\,\mathrm{mm}}\right)^{4/3}
\left(\frac{n}{10^{20}\,\mathrm{m^{-3}}}\right)^{1/3}\left(\frac{M}{M_D}\right)^{2/3}
\left(\frac{2\,\mathrm T}{B}\right)^{x},\qquad G_0=39\ \mathrm{g/s},\tag{1}
$$

with electron density $n$ and temperature $T$ at the pellet, radius $r$ of the sphere of equal volume, mean atomic mass $M$
($M_D$: deuterium), and field $B$. The default is $x=0$, the law compared with experiments below. Fits to ablation
calculations with a magnetic field give $x$ = 0.35, 0.6 or 0.843 [3], and the program prints the depth for 0.35 as well.

Along the path $s$ with constant speed $v$, the pellet of $N=\frac{4\pi}{3}\nu r^3$ atoms, $\nu$ the atoms per volume of the
solid, loses $G/M$ atoms per second. Write $G/M=C\,g\,r^{4/3}$ with $g=n^{1/3}T^{5/3}(2\,\mathrm T/B)^x$, so that $C$
contains the constants of (1). Then

$$
v\frac{dN}{ds}=-C\,g(s)\,r^{4/3}\quad\Rightarrow\quad
r^{5/3}=r_0^{5/3}-\frac{5C}{12\pi\nu v}\int_0^s g\,ds' ,\tag{2}
$$

$$
N(s)=N_0\left(1-\frac{I(s)}{Q}\right)^{9/5},\qquad I(s)=\int_0^s g\,ds',\tag{3}
$$

$$
Q=\frac{12\pi}{5}\,\frac{\nu v\,r_0^{5/3}}{C} .\tag{4}
$$

The pellet ends at the depth $\lambda$ with $I(\lambda)=Q$. A pellet with $I<Q$ at the far edge leaves the plasma with $N$ from
(3). FortSym proves (3) and the integral behind (5).

Terms left out: the plasma stays as it was before the pellet, so that a pellet beyond the axis meets surfaces it has already
cooled and the model ends it too early. Fast ions, ablation outside the last closed surface and the acceleration of the
pellet by uneven ablation are absent.

## Limits

* Constant plasma: $\lambda=Q/g$, equal to $\frac95 vM N_0/G(r_0)$.
* $n$ and $T$ linear in the depth, zero at the edge and $n_0$, $T_0$ at the depth $a$, $x=0$:

$$
\frac{\lambda}{a}=\left[\frac{36\pi}{5}\,\frac{\nu v\,r_0^{5/3}}{C\,n_0^{1/3}T_0^{5/3}\,a}\right]^{1/3}
\propto T_0^{-5/9}\,n_0^{-1/9}\,N_0^{5/27}\,v^{1/3}a^{-1/3} .\tag{5}
$$

* Vanishing size at finite edge values: $\lambda\propto r_0^{5/3}$.
* Slab: the depth does not depend on the direction of the path along the gradient.

In the units keV, 10^20 m^-3, 10^20 atoms and m/s, (5) has the factor 0.082 $(a/\mathrm m)^{-1/3}$ for deuterium. The law of
neutral gas shielding in [4, table 1] and [6] has the same exponents and 0.079, without dependence on $a$. No coefficient was
adjusted.

## Derivatives

The density and temperature factors and $r_0$, $v$, $C$, $M$ enter through $I$ and $Q$. With $p$ one of them and
$I\propto p^{e_p}$, the condition $I(\lambda)=Q$ gives

$$
\frac{\partial\lambda}{\partial\ln p}=\frac{\partial Q/\partial\ln p-e_p\,Q}{g(\lambda)} .\tag{6}
$$

## Source and cooling

The atoms lost in one step are spread evenly over the labels between its ends. The sum over the shells, the atoms lost beyond the
edge and the solid that leaves equal $N_0$ to rounding. In a shell where the pellet adds the density $\delta$, electrons and ions
share their thermal energy and pay $E=15.9$ eV per atom to split and ionise the molecule:

$$
T_1=\frac{nT-\delta E/3}{n+\delta}.\tag{7}
$$

## Drift

The ionised cloud has a higher pressure than the plasma and drifts to lower field. The size follows the regression of
calculations with the code HPI2 for tokamaks, with the coefficients of the open code PAM [5]:

$$
\Delta=0.116\ \mathrm m\left(\tfrac{v}{100}\right)^{0.120}r_\mathrm{mm}^{0.368}n_{19}^{0.041}T_0^{0.015}
\left(\big||\alpha|-1.665\big|+0.217\right)^{0.439}(1-\rho_m)^{-0.038}a^{0.493}R_0^{0.193}B_0^{-0.346}\kappa^{-0.204},\tag{8}
$$

with central density $n_{19}$ in 10^19 m^-3 and temperature $T_0$ in keV, the angle $\alpha$ of the entry around the axis, the
smallest label $\rho_m$ on the path, half width $a$, major radius $R_0$, field $B_0$ on the axis and elongation $\kappa$.

(8) is a tokamak law. The geometry of the actual field enters through the curvature along the field line of the cloud. The
drift adds up over the time in which the cloud of length $2L$ expands at constant speed, and at each time the mean curvature over
its length drives it. With $g_c=-R_0\,\hat n\cdot(b\cdot\nabla)b$, $b$ the direction of $B$, $\hat n$ the outward normal, $l$ the length
from the pellet and $\Lambda=\pi R_0/|\iota|$ half a turn around the axis, the cloud moves by $\Delta D$ along $\hat n$,

$$
D=\frac{1}{D_1}\int_0^{\Lambda}\!dL\,\frac1L\int_0^{L}\frac{g_c(l)+g_c(-l)}2\,dl
=\frac1{D_1}\int_0^{\Lambda}\frac{g_c(l)+g_c(-l)}2\,\ln\frac{\Lambda}{l}\,dl,\qquad
D_1=\frac{\Lambda}{\pi}\int_0^\pi\frac{\sin u}{u}\,du .\tag{9}
$$

In a circular tokamak of large aspect ratio $g_c=\cos(\theta+\iota l/R_0)$ and $D=\cos\theta$: outward on the outside, inward on
the inside. Shear along $\Lambda$ is left out.

An axisymmetric chart is evaluated in one plane, which saves a factor 16 in the volumes and 32 in the first guesses. A test
compares both paths.

## Measurements

Program and scripts: [benchmarks/pellet-fuelling](../benchmarks/pellet-fuelling). Depth, model over measurement:

| Device | Pellets | Measured $\lambda/a$ | Median | 16 to 84 % |
|---|---|---|---|---|
| W7-X, from the outside [4] | 502 | 0.22 to 0.79 | 0.86 | 0.70 to 1.06 |
| W7-X, from the inside [4] | 243 | 0.12 to 0.67 | 1.25 | 0.97 to 1.61 |
| LHD, fast ions below 5 % of the energy [6] | 86 | 0.40 to 0.90 | 1.23 | 1.19 to 1.29 |
| LHD, fast ions above 5 % [6] | 43 | 0.33 to 0.61 | 1.55 | 1.41 to 1.70 |

The markers were read from vector graphics, with a reading error below 0.005. The comparison uses (5), as [4, 6] do, with
$a$ = 0.5 and 0.6 m. Two of three pellets of the first three groups, with equal weight per group, lie within a factor 1.3. This
is the model error that the program prints. Contradictions: fast ions shorten the depth. In ASDEX Upgrade pellets from the
inside went 0.165 and 0.212 m deep where the database law gives 0.09 and 0.12 m [7].

Drift, from the measured rise of the density in five discharges distributed with PAM [5]. The last columns give the factor
on $\Delta D$ that matches the mean label of the source, and the part of the atoms found in the plasma against the model:

| Pellet | $\lambda$ [m] | $\Delta D$ [m] | Mean label, no drift / one / measured | Factor | Atoms found, measured / one |
|---|---|---|---|---|---|
| DIII-D 98796, outside | 0.30 | 0.13 | 0.60 / 0.81 / 0.78 | 0.9 | 0.36 / 0.71 |
| DIII-D 98796, inside | 0.18 | 0.14 | 0.88 / 0.71 / 0.58 | 1.8 | 0.94 / 1.00 |
| DIII-D 99470, inside | 0.32 | 0.10 | 0.76 / 0.63 / 0.67 | 0.7 | 0.46 / 1.00 |
| JET, L-mode, outside | 0.44 | 0.16 | 0.64 / 0.82 / 0.61 | 0 | 0.48 / 0.87 |
| JET, H-mode, outside | 0.19 | 0.13 | 0.86 / 0.95 / 0.80 | 0 | 0.16 / 0.19 |

The factors span 0 to 1.8, so that the program carries 0, 1/2, 1 and 2 times $\Delta D$. The two JET cases show no drift in the mean label
but lose as many atoms as a drift would. Transport between the pellet and the measurement also changes both columns.

W7-X keeps 77 ± 14 and 71 ± 12 % of the atoms from the outside and 88 ± 11 and 87 ± 8 % from the inside (135 pellets [8]).
With typical profiles of 2 keV the model gives depths of 0.13 and 0.10 m, in the range of the 0.09 to 0.13 m of one discharge [8].
It keeps 54 % from the outside with half of $\Delta D$ = 0.16 m and nothing with all of it. HPI2 itself gives displacements of 5 to
7.5 cm in W7-X [4]. (8) with (9) is therefore too large there by a factor of 2 to 3, and for stellarators
the range from 0 to 1/2 describes the data.

## Reactors

Deuterium-tritium pellet, $r_0$ = 2.8 mm, 500 m/s, depth and end for $x$ = 0, 0.35 and 0.843:

| Plasma | $\lambda$ [m] | Label at the end | $\Delta D$ [m] | Atoms kept with 0, 1/2, 1 $\Delta D$ |
|---|---|---|---|---|
| ITER size, inside | 0.15, 0.19, 0.27 | 0.92, 0.91, 0.87 | 0.38 | 1, 1, 1 |
| ITER size, outside | 0.11, 0.13, 0.16 | 0.90, 0.89, 0.87 | 0.22 | 1, 0.03, 0 |
| tokamak, 9 m major radius, inside | 0.18, 0.22, 0.30 | 0.94, 0.93, 0.90 | 0.47 | 1, 1, 1 |
| Infinity Two, outside | 0.15, 0.18, 0.23 | 0.77, 0.72, 0.64 | 0.32 | 1, 0, 0 |

The ablated atoms stay in the outer 14 % of the radius of the tokamaks. From the inside the drift carries the maximum of the source to
$\rho\approx$ 0.8. From the outside most atoms are lost with half of the drift.

For Infinity Two, [3] prints ends between $\rho$ = 0.43 and 0.7 and maxima of the source between 0.58 and 0.8, with
$x=0.843$ and no drift. The model gives 0.54 to 0.73 and 0.62 to 0.78 for the same pellets. $x=0.35$ moves the end outward by 0.06 to 0.10, in [3] by up to
0.1. The shape is that of W7-X, enlarged, since that of the plant is not published, and the profiles are rebuilt from five printed
numbers. The agreement is no test of (1), which [3] uses too.

## Open

* The exponent $x$ changes the depth in a reactor by a factor 1.4 to 1.8. The data above are at 2 to 3 T and do not fix it.
* Drift in stellarators, see above. The model of the cloud with its currents along the field [2] states an uncertainty of about a factor 2.
* The plasma cooled by the pellet itself, and by earlier pellets of a train.
* The papers of Parks and Turnbull (1978), of the pellet database (1997) and of the drift regression (2012) are not freely available. Their laws are
  used as printed in [1, 4, 5].

## References

1. Hu et al., [arXiv:2009.02856](https://doi.org/10.48550/arXiv.2009.02856), eqs. (13), (17)
2. Vallhagen et al., [arXiv:2301.12911](https://doi.org/10.48550/arXiv.2301.12911)
3. Guttenfelder et al., J. Plasma Phys. 91 (2025) E83, [10.1017/S0022377825000339](https://doi.org/10.1017/S0022377825000339)
4. Damm et al., Nucl. Fusion 66 (2026) 026031, [10.1088/1741-4326/ae2a4f](https://doi.org/10.1088/1741-4326/ae2a4f)
5. [PAM](https://github.com/gafusion/PAM), Apache-2.0, `OMFITlib_pelletDriftModel.py` and `pam_validation`
6. Hoshino et al., Plasma Fusion Res. 1 (2006) 033, [10.1585/pfr.1.033](https://doi.org/10.1585/pfr.1.033)
7. Lorenz et al., Plasma performance improvement by advanced high field side pellet injection in ASDEX Upgrade, IAEA Fusion
   Energy Conference, post-deadline paper 5
8. Baldzuhn et al., Plasma Phys. Control. Fusion 61 (2019) 095012, [10.1088/1361-6587/ab3567](https://doi.org/10.1088/1361-6587/ab3567)
