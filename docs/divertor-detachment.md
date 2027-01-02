# Divertor detachment on one field line

Question: which target temperature and heat flux follow from the plasma at the separatrix,
and which concentration of a seeded impurity cools the target to a few eV? A target at 3 to
5 eV counts as partially detached. Module `milca_divertor_detachment`, program
`divertor_detachment` ([user page](../doc/user/divertor-detachment.md)).

## Model

A field line of length \(L\) leads from the target, \(x=0\), to the upstream end at the midplane.
Its last part \(L_d\) lies in the divertor. Temperatures \(T\) are in eV, \(e\) is the
elementary charge. Electrons and ions have the same temperature.

| Symbol | Meaning | Unit |
|---|---|---|
| \(q\), \(q_u\), \(q_t\) | parallel heat flux, upstream, at the target | W/m² |
| \(n\), \(n_u\), \(n_t\) | electron density | 1/m³ |
| \(T_u\), \(T_d\), \(T_t\) | temperature upstream, at the divertor entrance, at the target | eV |
| \(p=n_uT_u\) | pressure of one species | eV/m³ |
| \(c\), \(c_f\) | concentration of the seeded and of a constant impurity over \(n\) | 1 |
| \(L_z(T)\) | cooling rate of one impurity ion per electron | W m³ |
| \(\kappa=\kappa_0/\kappa_z\) | heat conductivity over \(T^{5/2}\), \(\kappa_0=31030/\ln\Lambda\), Coulomb logarithm \(\ln\Lambda=13\), \(\kappa_z=0.672+0.076Z^{1/2}+0.252Z\) | W/(m eV\(^{7/2}\)) |
| \(Z=1+\sum_k c_k Z_k(Z_k-1)\) | effective charge with the mean ion charge \(Z_k\) at 30 eV | 1 |
| \(s=\chi_\perp/w^2\) | heat loss to neighbouring lines, diffusivity over width squared | 1/s |
| \(h=(\chi_e+\chi_i)/\Theta^2\) | cross-field conduction seen along the line, \(\Theta\) pitch of the line in the island, 0 in tokamaks | m²/s |
| \(b\) | area of the flux tube in the divertor over that upstream | 1 |
| \(\gamma=8\), \(m_i\) | heat transmission of the sheath, ion mass | 1, kg |

Above a thin layer in front of the target,

$$
q=\left(\kappa T^{5/2}+e\,h\,n\right)\frac{dT}{dx},\qquad
\frac{dq}{dx}=n^2\,(cL_z+c_fL_f)+e\,s\,nT,\qquad nT=p. \tag{1}
$$

The term with \(h\) is the heat that crosses the island towards the target (Feng et al. 2006,
Eq. (1)). With \(r=ehp/\kappa\) the bracket is \(\kappa T^{5/2}(1+rT^{-7/2})\).

The heat flux jumps from \(q\) to \(bq\) at the divertor entrance on the way upstream. At the
sheath and across the layer,

$$
q_t=\gamma e n_tT_t\sqrt{\frac{2eT_t}{m_i}},\qquad
4n_tT_t=2g_p\,p,\qquad q_l=\frac{q_t}{g_q},\qquad
T_l=\frac{2T_t\,(1-g_n)}{g_p}, \tag{2}
$$

$$ g_k(T_t)=A_k\left(1-e^{-T_t/w_k}\right)^{s_k}. \tag{3} $$

The layer ends at temperature \(T_l\) with heat flux \(q_l\). Neutral atoms in it take heat and
momentum. The nine constants in (3) are fits of Body et al. (2025), Table 1, to a
one-dimensional model with neutrals. They were made for nitrogen and reproduce that model
within 20 %. \(L_z\) and \(Z_k\) for C, N, O, Ne and Ar are the fits of Mavrin (2017) for ions that
stay for a time \(\tau\), \(n_e\tau=5\cdot10^{16}\) s/m³ by default. They jump by up to 33 % between
their temperature ranges, so 15 % serves as their error.

The balance holds on one open field line of a tokamak or an island divertor. Flux surfaces and
their symmetries do not enter, so the equilibrium interface for nested surfaces does not apply.
The geometry enters through \(L\), \(L_d\), \(b\) and \(\Theta\).

## Solution

1. Dividing the two equations of (1) removes \(x\). With \(y=q^2\),
   \(dy/dT=(1+rT^{-7/2})\left[2\kappa p^2\sqrt T\,(cL_z+c_fL_f)+2\kappa e s p\,T^{5/2}\right]\).
2. Integration gives
   $$ y(T)=y_l+2\kappa p^2\!\int_{T_l}^{T}\!\!(1+rT'^{-7/2})\sqrt{T'}\,(cL_z+c_fL_f)\,dT'
      +\tfrac47\kappa e s p\left(T^{7/2}-T_l^{7/2}+\tfrac72r\ln\tfrac{T}{T_l}\right). \tag{4} $$
3. The length follows from the first equation of (1),
   $$ x(T)=\int_{T_l}^{T}\frac{\kappa T'^{5/2}(1+rT'^{-7/2})}{\sqrt{y(T')}}\,dT'. \tag{5} $$
4. Three conditions, \(x(T_d)=L_d\), \(x(T_u)=L\) and \(y(T_u)=q_u^2\), determine \(T_u\), \(T_d\) and
   either \(c\) for a given \(T_t\) or \(T_t\) for a given \(c\).
5. Differentiating these conditions gives the exact derivatives of all results in the thirteen inputs.

Dropped terms in (1) and (2):

- Heat carried by the flow. The layer fits contain it below \(T_l\).
- Different ion temperature. Ion conduction is about 1/30 of the electron one.
- Momentum loss above the layer, by neutrals or by friction between opposite flows.
- Kinetic limits of the heat flux at long free path.
- Variation of \(c\) and \(Z\) along the line.

## Limits

| Limit | Result | Test, relative |
|---|---|---|
| no loss, no layer | two-point model of [the edge background](edge-background.md) | \(10^{-8}\) |
| conduction, \(T_t\ll T_u\) | \(T_u^{7/2}=\frac{7q_uL}{2\kappa}\), \(T_t=\frac{m_i}{2e}\left(\frac{2q_u}{\gamma e n_uT_u}\right)^2\) | \(2\cdot10^{-3}\) |
| sheath, \(T_t\approx T_u\) | \(T_t^3=\frac{m_i}{2e}\left(\frac{2q_u}{\gamma e n_u}\right)^2\) | \(10^{-3}\) |
| \(L_z=l_0T^m\) | \(q_u^2-q_t^2=2\kappa p^2cl_0\frac{T_u^{m+3/2}-T_t^{m+3/2}}{m+3/2}\) | \(10^{-10}\) |
| \(L_z=l_0T^2\) | \(L=(q_u-q_t)/(p^2cl_0)\) | \(10^{-10}\) |
| loss across the field only | \(q_u-q_t=esp L\) | \(10^{-9}\) |
| conduction along and across, no loss | \(\frac{2\kappa}{7}(T_u^{7/2}-T_t^{7/2})+ehp\ln\frac{T_u}{T_t}=q_uL\) | \(10^{-9}\) |
| wider tube only | \(T_u^{7/2}-T_t^{7/2}=\frac{7q_u}{2\kappa}\left(L-L_d+\frac{L_d}{b}\right)\) | \(10^{-9}\) |

The shares of radiation, cross-field loss, layer and target add up to 1 within \(10^{-9}\).
The derivatives agree with differences within \(10^{-6}\).

## Jump to the cold state

\(c(T_t)\) need not fall with \(T_t\). In ASDEX Upgrade at 5.5 MW and
\(n_u=3.3\cdot10^{19}\) m\(^{-3}\) the model gives 8.1 % nitrogen at 4 eV and a maximum of 8.8 % at
23 eV. Raising \(c\) above the maximum moves the target from 23 eV to below 4 eV at once. The
program prints this maximum.

## Comparison with an open code

`extended-lengyel` (Body et al., MIT licence, commit 86af1257), 66 states with N, Ne and Ar,
\(q_u=2\) and \(6\cdot10^8\) W/m², \(n_u=2.5\) and \(5\cdot10^{19}\) m\(^{-3}\), \(b=1\) and 3, \(T_t=3\) to 10 eV:

| Part of that code | Difference |
|---|---|
| its differential equations, integrated along the line | \(5\cdot10^{-7}\) in \(q_u\), \(n_u\), \(T_u\) |
| its fast solver | 1 to 18 % lower \(c\), median 8 % |
| the same formula with \(T_u\), \(T_d\) and \(Z\) of our solution | 0.1 to 0.6 % lower \(c\) |

The fast solver takes \(T_u\) and \(T_d\) from conduction without radiation and \(Z\) at \(T_d\). Our values
of the three remove the difference. The rest comes from its table of 100 points for \(L_z\).
For ASDEX Upgrade 39520 with the inputs of that paper we obtain 3.79 % nitrogen, printed there
as 3.8 %.

## Measurements

Nothing in the model was fitted to these data by us. The layer fits are calculated. The heat flux
follows from the power with the width \(\lambda_q=0.63\,\mathrm{mm}\,(B_p/\mathrm T)^{-1.19}\) of attached plasmas
(Eich et al. 2013, \(B_p\) poloidal field at the outer midplane) and \(b=1+1.64S/\lambda_q\) with the
spreading \(S=2\) mm of Henderson et al. (2021).

| Measurement | Cases | Calculated over measured |
|---|---|---|
| N for partial detachment, ASDEX Upgrade, 1.7 to 12.4 %, \(n_u=2\) to \(4\cdot10^{19}\) m\(^{-3}\) | 13 points, 13 pulses | median 4.5, range 3.6 to 5.3 |
| the same, JET, 5.9 to 18.9 %, \(n_u=2.2\) to \(3.5\cdot10^{19}\) m\(^{-3}\) | 10 points, 9 pulses | median 1.3, range 1.1 to 1.6 |
| both | 23 points | median 3.7, range 1.1 to 5.3 |
| N with Ar, ASDEX Upgrade 39520, 2.0 ± 0.5 % | 1 | 3.3, with \(\lambda_q=2.4\) mm and \(b=3\) of Body et al. 1.9 |

- The separatrix density is 0.2 to 0.4 of the Greenwald density, the safety factor 3 to 5.
- In JET \(L=27\) m follows from \(\pi q_{95}R\) with the safety factor \(q_{95}=3\) and the major radius
  \(R=2.9\) m. ASDEX Upgrade has \(L=20\) m (Body et al.). \(c\) scales as \(L^{-0.9}\).
- The figure does not give the power in ASDEX Upgrade. At 1.5 and 5 MW instead of 2.7 MW the
  ratio is 3.2 and 5.8. The errors of the measured concentration are 20 to 40 % there.
- Supported: the density exponent in JET, calculated \(-2.4\), measured \(-2.43\pm0.27\), and the
  power exponent in ASDEX Upgrade within 1.3 standard errors, calculated 1.6, measured
  \(1.19\pm0.32\).
- Contradicted: the absolute value in ASDEX Upgrade and thus the change with device size. The
  simple Lengyel formula is off by 5.5 and 2.9 in both devices. Wider heat flux channels at
  high density are the published explanation. They depend on turbulence and are not in this model.
- Contradicted: the jump. ASDEX Upgrade 33029 to 33032 cool smoothly from 15 to 4 eV while the
  concentration doubles. The model needs at least as much at 15 eV as at 4 eV.

W7-X, discharge 20180814.024 with 35 % of the power radiated (Schmitz et al. 2021), one case and
thus weak evidence. Measured are 3.0 MW/m² across the target, \(n_u=4\) to \(6\cdot10^{19}\) m\(^{-3}\) and
the temperatures of the first row. The angle between line and target is 2° by design (Feng et al.
2022), so \(q_t=86\) MW/m². \(L=90\) m and \(\Theta=2.5\cdot10^{-3}\) follow from Table 1 of Feng et al.
(2008) for enlarged islands as in this discharge, \(\chi_e+\chi_i=3\) m²/s from Feng et al. (2021).

| | \(T_t\) in eV | \(T_u\) in eV |
|---|---|---|
| measured | 40 | 90 (Thomson scattering), 40 (helium beam) |
| calculated, \(\chi_e+\chi_i=0\) | 8.7 | 115 |
| calculated, (1) | 9.1 | 111 |
| \(\Theta=1.0\cdot10^{-3}\) | 11.7 | 94 |
| angle 1° and 3° | 22 and 5.9 | 131 and 104 |
| \(n_u=4\) and \(6\cdot10^{19}\) m\(^{-3}\) | 13 and 6.9 | 109 and 114 |
| \(L=140\) m | 7.4 | 130 |

- The target is 2 to 7 times too cold. Heat conduction across the island adds 0.4 eV and does not
  repair it. It exceeds the parallel conduction only below 32 eV.
- Any loss of heat lowers \(T_t\) at a given \(q_u\).
- At \(T_t=40\) eV, the measured \(q_t\) needs 0.48 of the upstream pressure at 90 eV
  and more than all of it at 40 eV. The first value means a loss of momentum, which Feng et al. (2006)
  derive from friction between opposite flows in the island and which (2) leaves out. No published
  coefficient for W7-X was found.
- With 0.5 % carbon or more no hot state with this \(q_t\) exists.

The program marks lines above 60 m and every case with \(\Theta\) as outside its validity and gives no
model range for them.

Grade: D to E in the scale of the [plasma tables](../knowledge/FORMAT.md), for tokamaks.

## Validity and errors

| Error | Size |
|---|---|
| Coulomb logarithm 13, that of Body et al. At 110 eV and \(3.3\cdot10^{19}\) m\(^{-3}\) the plasma has 13.5 | \(c\) 0.7 % and \(T_u\) 1.2 % too low in ASDEX Upgrade |
| numerical, panels halved | below \(10^{-11}\) in \(T_u\) and \(c\) |
| inputs | from the derivatives, \(\partial\ln c/\partial\ln q_u=1.6\), \(\partial\ln c/\partial\ln n_u=-2.5\) in ASDEX Upgrade |
| model, island | \(T_t\) 2 to 7 times too low in W7-X, outside the validity |
| model, tokamak | measured \(c\) between 1/5.3 and 1/1.1 of the calculated one |

The program prints all three. Use it for tokamaks, \(T_t=2\) to 50 eV, the range of the layer fits, and
0.1 to 10 MW/m² perpendicular to the target. One state costs 0.06 ms with its derivatives, a target
temperature from a concentration 2 ms.

As a power law, \(c\) at 4 eV follows \(q_u^{1.59}n_u^{-2.46}L^{-0.88}\) within 7 % above 2.5 % nitrogen for
\(q_u=250\) to 800 MW/m², \(n_u=2\) to \(4\cdot10^{19}\) m\(^{-3}\), \(L=15\) to 30 m. Below, it is up to 40 % too
high. The plasma tables use this law. The inverted scaling of Kallenbach is a difference of two
terms and has no such law.

## Open points

- Width of the heat flux in dense plasmas, the largest error in tokamaks.
- Momentum exchange between opposite flows in an island divertor, with a measured coefficient.
- Measured concentrations of neon and argon, and of the power of each point in ASDEX Upgrade.

## References

- T. Body, A. Kallenbach, T. Eich, Nucl. Fusion (2025), [10.1088/1741-4326/ade4d9](https://doi.org/10.1088/1741-4326/ade4d9), read as arXiv 2504.05486v2. Conductivity after Brown and Goldston (2021) as given there.
- S. S. Henderson et al., Nucl. Mater. Energy 28, 101000 (2021), [10.1016/j.nme.2021.101000](https://doi.org/10.1016/j.nme.2021.101000).
- O. Schmitz et al., Nucl. Fusion (2021), [10.1088/1741-4326/abb51e](https://doi.org/10.1088/1741-4326/abb51e), read as author manuscript.
- Y. Feng et al., Nucl. Fusion 46, 807 (2006), [10.1088/0029-5515/46/8/006](https://doi.org/10.1088/0029-5515/46/8/006).
- Y. Feng et al., 35th EPS Conference on Plasma Physics (2008), [item 2142648](https://pure.mpg.de/pubman/faces/ViewItemOverviewPage.jsp?itemId=item_2142648).
- Y. Feng et al., Plasma Phys. Control. Fusion 64, 125012 (2022), [10.1088/1361-6587/ac9ed9](https://doi.org/10.1088/1361-6587/ac9ed9).
- Y. Feng et al., Nucl. Fusion 61, 086012 (2021), [10.1088/1741-4326/ac0772](https://doi.org/10.1088/1741-4326/ac0772).
- Fits of A. A. Mavrin, J. Fusion Energy 36, 161 (2017), [10.1007/s10894-017-0136-z](https://doi.org/10.1007/s10894-017-0136-z), taken from the lists in TORAX (commit fcd40a62) and radas, which agree in all 600 coefficients. The paper itself was not read.
- Width of the heat flux: T. Eich et al., Nucl. Fusion 53, 093031 (2013), as restated in [10.1088/1741-4326/adaf42](https://doi.org/10.1088/1741-4326/adaf42).
- [Data, extraction and comparison scripts](../benchmarks/divertor-detachment/README.md).
