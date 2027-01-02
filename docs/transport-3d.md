# Fluid transport in three dimensions from the axis to the wall

Which temperatures, densities and wall loads follow from given heating, fuelling and cross-field
coefficients when the field has islands, stochastic regions and open lines? One solver covers the
tokamak with and without perturbation, the stellarator, limiters and all divertors. Roadmap item
[F9](prediction-roadmap.md#fusion-power-of-tokamaks-and-stellarators).

| Part | State |
|---|---|
| mesh, heat balance of electrons and ions, sheath, wall loads | done, `milca_field_aligned_mesh`, `milca_field_aligned_solver`, `milca_heat_3d` |
| radius, surface averages, reduction to one dimension, program for any field and wall | done, `milca_transport_profiles`, `edge_transport` |
| density, parallel flow of one ion species | done, `milca_flow_3d`, run for a tokamak in 2D and a flux tube in 3D |
| potential, E x B, magnetic drifts | done, `milca_flow_3d`, both run for a tokamak in 2D |
| charge states of an impurity, as a trace or as the carbon of the wall with its action on the plasma | done, `milca_charge_states_3d` |
| atoms from recycling, hydrogen and impurity radiation in the same matrix | done, `milca_atoms_3d`, checked in a slab and on a line |
| atoms together with drifts | done, TCV in both signs of the field |
| atoms in a stellarator | open |
| neoclassical ions inside \(\rho=1\) of an axisymmetric field, heat conduction of a stellarator | done, `milca_core_closure` |
| neoclassical particle flux of a stellarator | open |

## Four approaches with one mesh

| | Continuum | Monte Carlo |
|---|---|---|
| Fluid | F9, the main solver for profiles and wall loads | random walk with the same coefficients, check of F9 on simple cases |
| Kinetic | F11, drift kinetics on this mesh where the mean free path is long | F10, neutrals, impurities, alphas, thermal ions as check |

They share the field, the wall, the mesh, atomic rates, sources and cross-field coefficients. The mesh
holds no equation, so a velocity-space node uses the same links as a fluid field.

## Equations

\(\mathbf b=\mathbf B/B\), \(\nabla_\parallel=\mathbf b\cdot\nabla\), \(\nabla_\perp=\nabla-\mathbf b\nabla_\parallel\). Species \(s\) with
charge \(Z_s\), mass \(m_s\), density \(n_s\), parallel flow \(u_s\), temperatures \(T_e\), \(T_i\) in energy units, potential \(\phi\).

$$\nabla\cdot(n_su_s\mathbf b-D_s\nabla_\perp n_s)=S_s, \tag{1}$$
$$\nabla\cdot(m_sn_su_s^2\mathbf b-m_su_sD_s\nabla_\perp n_s-\eta_s\nabla_\perp u_s)=-\nabla_\parallel(n_sT_i)-Z_sen_s\nabla_\parallel\phi+R_s+M_s, \tag{2}$$
$$\nabla\cdot(\tfrac52n_au_aT_a\mathbf b+q_a\mathbf b-n_a\chi_a\nabla_\perp T_a-\tfrac52T_aD_a\nabla_\perp n_a)=u_a\nabla_\parallel p_a\pm P_{ei}+P_a,\quad a=e,i, \tag{3}$$
$$\nabla\cdot(j_\parallel\mathbf b-\sigma_\perp\nabla_\perp\phi)=0,\qquad
j_\parallel=\sigma_\parallel\Big(\frac{\nabla_\parallel p_e}{en_e}+\frac{0.71}e\nabla_\parallel T_e-\nabla_\parallel\phi\Big),\qquad n_e=\sum_sZ_sn_s. \tag{4}$$

| Symbol | Meaning | Source of the value |
|---|---|---|
| \(D,\chi,\eta,\sigma_\perp\) | cross-field coefficients, one value per node | given with an error, neoclassical part from the drift-kinetic solvers |
| \(S,M,P\) | particles, momentum, heat per volume | given arrays: heating, neutrals, impurities (F10) |
| \(R_s\) | friction and thermal force | classical |
| \(P_{ei}\) | collisional exchange | classical |

| Term | Worth |
|---|---|
| conduction \(q_a\) | the upstream temperature of an open line, flat temperature in islands |
| \(\tfrac52nuT\) | most of the heat in front of a target with recycling |
| \(m n u^2\) | half of the pressure at the target |
| \(\nabla\cdot(\mathbf v_E n)\) with \(\mathbf v_E\) from \(\phi\) | in and out asymmetry of the targets |
| time derivative, gyroviscosity, fluctuations | dropped: steady state, \(\rho/L\), contained in \(D,\chi\) |

The stress of the ions along the field adds to the left side of (2) and heats the ions,

$$B^{3/2}\nabla_\parallel\frac{\pi}{B^{3/2}},\qquad \pi=\frac{\pi_0}{\sqrt{1+(\pi_0/\alpha_\pi p_i)^2}},\qquad
\pi_0=-\frac{1.28\,p_i\tau_i}{1+1.28\,\tau_iv_i/L_c}\Big(\frac{\nabla_\parallel(\sqrt Bu)}{\sqrt B}+W\Big),\qquad P_i=-\pi\frac{\nabla_\parallel(\sqrt Bu)}{\sqrt B}, \tag{2a}$$

with the collision time \(\tau_i\) of the ions, \(v_i\) and \(L_c\) as in (5) for ions that stream freely, and \(\alpha_\pi=0.5\) (`stress_limit`, 0 leaves the stress out). Without \(L_c\) the stress of the thin outermost plasma stands at its limit with the sign of any small slope. With drifts the flow across the field stretches the ions as well,
\(W=\frac14\nabla\times\frac{\mathbf b}B\cdot(\nabla\phi+\nabla p_i/(en)+c\nabla T_i/e)\) with \(c=1.61\), and \(c=-k\) where \(k\) is the poloidal flow of (16). \(W\) vanishes with \(u\) in a rigid rotation. The
stress is half of \(p_i\) in front of the X-point of TCV and 0.01 of it in the cold leg.

The stress acts up to the wall. Between the last node and the wall it follows from the flow with which the ions arrive by (17a) and the density there, takes the momentum \(\pi\) from the node, which slows a flow that speeds up towards the wall, and brings the power
\(\pi u\) to the wall. Most of the acceleration of a divertor plasma lies on this stretch. Without its stress the nodes at the wall feel only that of their other side, which pushes them towards the wall.

The Coulomb logarithm of \(\kappa_0\), \(\tau_i\) and \(P_{ei}\) is that of the NRL formulary at the \(n_e\) and \(T_e\) of the node, 12 at the edge of TCV. `coulomb_log` > 0 replaces it.

Nine settings bring these closures to the form of published runs of edge codes. None is the default.

| Option | Instead | Form | Use |
|---|---|---|---|
| `limit_form = 'harmonic'` | `'smooth'`, \(1/\sqrt{1+x^2}\) | \(1/(1+\lvert x\rvert)\) for both heat fluxes and the stress at \(x\) times the limit | [Schneider et al. 2006](https://doi.org/10.1002/ctpp.200610001), Sec. 2.1.4, and [Rozhansky et al. 2009](https://doi.org/10.1088/0029-5515/49/2/025007), Eq. (43). Near the limit it lets 30 % less heat pass. Both forms join the collisional and the free flux by hand and neither is derived, so the choice is a convention and a comparison takes that of the reference |
| `thermal_force_limited` | 0.71 | 0.71 in (4) falls as the conduction of the electrons does, with the same \(x\). The heat \(0.71\,T_ej_\parallel/e\) that the current brings keeps 0.71 | SOLPS-ITER, see below |
| `low_collisionality` | factor 1 | (5a) | SOLPS-ITER on closed surfaces, see below |
| `stress_limit = 0.6667` | 0.5 | SOLPS-ITER limits \(\eta_0\nabla_\parallel u\) to the share 0.5 of \(p_i\) and multiplies by \(\frac43\) afterwards | SOLPS-ITER |
| `drift_stress = F` | \(W\) of (2a) | \(W=0\), the stress of the flow along the field alone. A rigid rotation then has a stress, which is wrong, but small in front of walls | SOLPS-ITER. Its manual of the equations (B2-SOLPS5.2, 31 August 2022, page 47) multiplies the strain of both drifts by zero, and the published state of TCV-X21 keeps the momentum without them, on closed surfaces as well |
| `coulomb_log_cold` | \(24-\ln(\sqrt n/T_e)\) above \(e^2\) eV | \(23-\ln(\sqrt n/T_e^{3/2})\) everywhere | SOLPS-ITER. The formulary limits it to cold electrons, and at 75 eV it is 9 % too large |
| `wall_density = 'cell'` | \(n_t\) from the momentum, (17a) | \(n_t=n\) of the cell in front of the plate, of which \(nc_s\) ions leave even if the flow there is faster. They keep the momentum and the energy of their own speed, see below | SOLPS-ITER. In the published states of TCV-X21 ([Zenodo](https://doi.org/10.5281/zenodo.23217588)) the ion flux to the plates is \(nc_s\) of the last cell. (17a) gives half of it for plasma at rest in the cell and the same at \(u=c_s\), and keeps the momentum between cell and plate |
| `wall_speed = 'mean'` | momentum leaves through the plate with the speed \(u_w\) there | with \((u_w+u)/2\) from the last cell, \(u\) its speed, for what comes along the field and with E x B. Needs `wall_density = 'cell'` | The published momentum flux of deuterium through the outer plate next to the separatrix of TCV-X21 (7.3 mN) lies nearer to this form (6.8) than to that with \(u_w\) (9.5). Inferred from the output alone, see below |
| `flow_density = 'upstream'` | mean flux of both ends in (12) | the density of the end that the mean flow leaves times the mean of \(u\). Momentum and heat belong to the end that the whole flux (12) leaves | SOLPS-ITER, the same states. Of first order in the step, where the mean is of second |
| `centrifugal_drift = F` | \(G_n,G_u,G_E\) [below](#potential-and-drifts) | \(G_n=nT_i\), \(G_u=2nuT_i\), \(G_E=n(\frac52T_i^2+3kT_i)\), which leaves \(\frac52nT_i^2\) as the heat | SOLPS-ITER, whose published magnetic drift is that of \(p_i\) alone. At \(u=0.5\sqrt{T_i/m_i}\) the centrifugal force adds 13 % to the drift of the ions |

**Thermal force with a limit.** The manual of SOLPS-ITER (B2-SOLPS5.2, 31 August 2022) limits the thermal force in Ohm's law and leaves the 0.71 in the electron heat flux without a limit. The seven published states of TCV-X21 ([Zenodo](https://doi.org/10.5281/zenodo.23217588)) show both.
The limit in Ohm's law is that of the conduction on every face. In the convective heat, the coefficient of the current is 0.71 where the limit is weak, and 0.74 to 1.5 where it takes more than half of the conduction and a limited one would be below 0.36.
With a limit on both, as MILCA had it, a piece of a field line with the current \(I\) carries \((Fx-G)/(1+\lvert x\rvert)\), where \(F\) is the heat of free streaming and \(G=0.71\,T_eI/e\). For \(G>F\) this is nowhere below \(-G\), its value at equal temperatures, and a plasma that asks for less has no steady state.
\(Fx/(1+\lvert x\rvert)-G\) rises with \(x\) everywhere. A limit in Ohm's law alone breaks the Onsager symmetry of the two effects, so the option serves comparisons and is no better model.

`low_collisionality = T, T` weakens the conduction (first) and the stress (second) of the ions along the field on the closed surfaces of an axisymmetric field, by
[Rozhansky et al. 2009](https://doi.org/10.1088/0029-5515/49/2/025007), Eqs. (36) to (41). Both are off by default. With the collisionality
\(\nu_*=L/(\epsilon^{3/2}v_i\tau_i)\), \(v_i=\sqrt{2T_i/m_i}\), the length \(2\pi L\) of the field line per poloidal turn, \(\epsilon\) from the poloidal length of the surface over that around the torus and \(x=\sqrt2\,\nu_*\),

$$\frac{\tilde\kappa_i}{\kappa_i}=\frac{1.6\,\epsilon^{3/2}}{K_2},\qquad
K_2=\frac{0.66+1.88\sqrt\epsilon-1.54\,\epsilon}{1+1.03\sqrt x+0.31\,x}+\frac{1.17\,\epsilon^3x}{1+0.74\,\epsilon^{3/2}x},\qquad
\frac{\tilde\eta_0}{\eta_0}=\frac1{(1+\epsilon^{-3/2}/\nu_*)(1+1/\nu_*)}, \tag{5a}$$

and the heat flux drives the stress with \(c=1.61\cdot\frac8{15}(k^T-1)\), where \(k^T=(-0.17+1.05\sqrt x+2.7x^2\epsilon^3)/(1+0.7\sqrt x+x^2\epsilon^3)\).

- **Origin.** The drift of the ions across a surface is balanced by conduction along it, so that the heat they carry outwards goes as \(1/\kappa_i\). \(\tilde\kappa_i\) is the conduction with which this flux is that of Chang and Hinton at
  every collisionality. It therefore acts on the radial transport of \(T_i\), not only on its variation on the surface. \(\tilde\eta_0\) and \(k^T\) put the poloidal flow at its neoclassical value, at which the stress averaged over the surface vanishes, and with it \(E_r\).
- **Validity.** Closed surfaces, circular and of small \(\epsilon\), one ion species, \(T_i\) nearly constant on the surface. At high \(\nu_*\) the factors are 1.01, 1 and \(\frac8{15}1.7=0.907\). The first and the last are not exactly 1 because Chang and Hinton and \(k^T\) fit
  other coefficients than those of Braginskii. Open lines keep factor 1.
- **Which is better.** With rare collisions, \(\nu_*\lesssim10\), the form with the factors: without them \(\tau_i\) in \(\kappa_i\) and \(\eta_0\) grows without bound, the radial heat of the ions falls below the neoclassical one and the stress is up to ten times too large. Better than both is `neoclassical`, which takes flow and heat
  from the drift-kinetic equation on the real surface and needs neither small \(\epsilon\) nor fits. The two options are the same transport and exclude each other.
- **Derivatives.** Newton takes the factors of its last step, as with the Coulomb logarithm, and the sensitivities include their change with \(n\) and \(T_i\).

In the published state of TCV-X21, \(\nu_*\) is 1.4 to 2.3 inside the separatrix. The factor on \(\kappa_i\) there is that of (5a) within 1 %. That on the stress is 0.77 to 0.81 of (5a), which (5a) gives with a \(\nu_*\) smaller by 0.82, the same on all surfaces. The cause is open.
The published state also weakens \(\kappa_e\), its thermal force and the conductivity there, by 0.85 to 0.98. \(1-\exp(-2L/\lambda_e)\) with \(\lambda_e=\tau_e\sqrt{T_e/m_e}\) repeats this within 1 %, but no publication of the formula was found, and MILCA has no such option.

`exchange_rho` > 0 leaves \(P_{ei}\) out inside this radius. Each species then carries its `power_w` across it, as across the inner boundary of an edge code, which makes the powers
comparable. In TCV-X21 with 62.5 kW to each species, \(P_{ei}\) takes 27 kW from the ions inside \(\rho=0.9\), where the grid of SOLPS-ITER begins with 62.5 kW in the ions.

Solved are (1) to (3) for one ion species without current, where \(-en\nabla_\parallel\phi=\nabla_\parallel p_e\) turns (2) into a force
\(-\nabla_\parallel(p_e+p_i)\). With a given density, \(u=0\) and \(D=0\). The heat flux along the field is

$$q_a=\frac{q_a^{SH}}{(1+\kappa_a/\kappa_a^{fs})\sqrt{1+(q/q_a^{lim})^2}},\qquad
q_a^{SH}=-\kappa_{0a}T_a^{5/2}\nabla_\parallel T_a, \tag{5}$$

with \(q\) the numerator over the first factor, \(\kappa^{fs}_a=n v_aL_c\) the conduction over the length \(L_c\) at long mean free path,
\(v_a=\sqrt{T_a/m_a}\) and \(q^{lim}_a=\alpha_anv_aT_a\). \(\kappa_{0e}\) is that of the [edge background](edge-background.md), Eq. (3), and
\(\kappa_{0i}/\kappa_{0e}=\frac{3.9}{3.2}\sqrt{2m_e/m_i}\). On a line of length \(L\) between two walls \(L_c=0.3L\), the result of
[drift kinetics](edge-line-kinetics.md) for the electrons, taken over for the ions. On closed lines \(L_c\) is the input `free_length_m`, 10 m by default,
where only \(\chi_\parallel\gg\chi_\perp\) matters. At the wall

$$q_a=\gamma_an_tc_sT_{a,t},\qquad c_s=\sqrt{\frac{T_{e,t}+T_{i,t}}{m_i}},\qquad 2n_t(T_e+T_i)_t=n(T_e+T_i), \tag{6}$$

where the right side is the last node before the wall. With a flow it is \(n(T_e+T_i)+m_inu^2\), \(n_tc_s\) is the particle flux and the
energy flux \(m_ic_s^2/2\) per ion is added. The side of the wall that no line reaches takes \(n\chi T/\lambda\) or nothing.

## Discretisation

Nodes lie on a grid \((R,Z)\) in planes \(\varphi_k\) inside the wall. From each node the field line is followed to the next plane on
either side or to the wall. Interpolation with \(6\times6\) nodes gives the state at the far end.

$$P_l=A_l\,\frac{K(T_i)-K(\hat T_l)}{s_l},\qquad K=\kappa_0\frac{T^{7/2}}{7/2},\qquad \ln\hat T_l=\sum_jw_{lj}\ln T_j,\qquad
A_l=\frac{d\Phi_i}{s_l^{-1}\int B\,ds}. \tag{7}$$

The power \(P_l\) leaves node \(i\) and arrives at the nodes \(j\) in the shares \(w_{lj}\). Energy is therefore conserved exactly and
conduction stays symmetric. Across the field

$$\int n\chi|\nabla_\perp T|^2dV,\qquad |\nabla_\perp T|^2=|\nabla_pT|^2+\frac{(\mathbf b_p\cdot\nabla_pT)^2}{b_\varphi^2}, \tag{8}$$

with \(\nabla_p\) in the plane. (8) drops \(\nabla_\parallel T\) in \(\nabla_\perp\), an error of \(\chi_\perp/\chi_\parallel\).

| Choice | Reason |
|---|---|
| lines followed to the next plane instead of a mesh along surfaces | no surfaces in islands, at X points and in stochastic regions |
| not the finite elements of [NN2](equilibrium-nonnested-nn2.md) | toroidal modes do not fit a wall that changes with \(\varphi\), the matrix couples all modes |
| flux returned with the weights that read the state | error of the interpolation enters squared, (9) |
| \(\ln T\) | temperatures stay positive, exponential decay is a straight line |
| conduction integrated in (7) | a step of 1 m to the target is exact |

Next to the wall the state jumps between a line that ends there and its neighbour that passes. Interpolation there uses \(2\times2\)
nodes. The hot side sets \(\kappa^{fs}\) and \(q^{lim}\) in (5), because with a mean temperature the flux would grow with that of the cold
side.

The surfaces of a stellarator turn, so every plane has its own box of nodes around them. A step close to a coil can throw a line into
the plasma, and one such line ruins (10). Nodes whose line does not return within 0.1 mm are left out.

A field that is symmetric in \(\varphi\) needs one plane, whose lines return to it. This is the 2D case, without approximation.

## Flow

Unknowns per node are \(\ln T_e,\ln T_i,\ln n,u\). Between the node \(a\) and the far end \(b\) of a leg with the areas \(A_a,A_b\)

$$\Gamma=\tfrac12(A_an_au_a+A_bn_bu_b)+\tfrac{A_a+A_b}4\,\frac{\lambda_a^4+\lambda_b^4}{\lambda_a^3+\lambda_b^3}\,(p_a-p_b),\qquad
\lambda=\frac{\sqrt{c^2+u^2}}{m_ic^2},\quad c^2=\frac{T_e+T_i}{m_i}, \tag{12}$$

carries \(m_iu\) and \(\frac52T\) of the upstream end. The second term couples neighbours, vanishes with the pressure gradient and is an error of
first order in the step. The mean of \(\lambda\) turns to the larger one, because \(\Gamma\) from an empty end must not be positive. This holds for a flow up to \(2.4c\) at the other one, whatever the state of the empty end. With \(\lambda\) of a mean
\(c\) or \(u\) an end that is hotter, flows more slowly or holds more [carbon](#carbon-of-the-wall) loses particles that it does not have. The work \(u\nabla_\parallel p\) uses the force of (2). The kinetic energy that upstream values, viscosity and new ions
at rest take out of the flow heats the ions, so that the wall receives the power given.

`flow_damping` \(=\alpha\) multiplies the second term of (12) by \(\alpha+(1-\alpha)\delta^4\) with \(\delta=(p_a-p_b)/(p_a+p_b)\). The default 1 is (12) as written. The term is needed in full between an empty end and a dense one,
where \(\delta\approx1\), and in part against densities that alternate from node to node, which the mean flow and the pressure force do not see. In a smooth plasma it only adds an error of first order:
7 % of the flow along the field of TCV-X21 on 24 to 60 cells per surface. With \(\alpha=\frac18\) the error of the isothermal flow between two plates falls from 2.9 to 1.2 % of \(c\) on 45 planes (`heat_3d_sonic`).

Diffusion \(\Gamma_{ij}\propto D(n_i-n_j)\) between neighbours in the plane carries \(\frac52\,(n_iT_i+n_jT_j)/(n_i+n_j)\). The plain mean of both temperatures, of the same
second order, draws \(\frac54T_jD(n_i-n_j)\) from a cold node \(i\) beside a hot and thin one. Conduction returns \(\chi n_jT_j\), less once \(n_i/n_j>1+\frac45\chi/D\), and
\(\ln T_i\) of the node then falls without end. With the weights the heat returns at every ratio of the densities if \(\chi\ge\frac52D\).

Particles are deposited with the weights of the interpolation. Near open lines only the positive weights of \(2\times2\) nodes keep \(n>0\). A leg
alone would diffuse what it carries across the field with up to

$$D_{leg}=\frac{|u|h^2}{8s}, \tag{13}$$

0.4 m²/s for \(u=10^4\) m/s, \(h=2\) cm and \(s=1.3\) m. The two legs of a node do so with opposite signs. What remains for a Gaussian profile of the width \(w\) is
at most \(0.096\,D_{leg}h^2/w^2\), from the second power of what the weights take from a wave. With \(D_{leg}=1.8\) m²/s density and heat spread with 0.0015 and 0.0024 m²/s at \(w=7h\) and
with 0.07 and 0.10 m²/s at \(w=h\). On the grid of TCV-X21 (\(h=9\) mm, \(s=0.65\) m, \(u=3\cdot10^4\) m/s) it is at most 0.05 m²/s. Only nodes one step in front of a wall have a single leg. Heat conduction keeps \(6\times6\) nodes. Newton starts with time steps of 10 µs that grow as the
change falls.

## Potential and drifts

With \(\phi\) as fifth unknown of a node, current flows and (4) becomes the net current of the cell. Along the field

$$j_\parallel=\sigma_\parallel\frac{\phi_a-\phi_b-T_e\ln(n_a/n_b)-1.71\,(T_{e,a}-T_{e,b})}{s},\qquad
\sigma_\parallel=\frac{1.96}{3.2}\,\frac{\kappa_e}{T_e}, \tag{14}$$

with \(T\) in V and \(\kappa_e\) reduced at long mean free path as in (5). At the wall Ohm's law carries the current of the sheath,

$$j=en_tc_s\big(1-e^{\Lambda-x}\big),\qquad q_e=\Big(\frac2{1-\delta}+x\Big)T_en_tc_se^{\Lambda-x},\qquad
\Lambda=\frac12\ln\frac{m_i}{2\pi m_e(1+T_i/T_e)}+\ln(1-\delta), \tag{15}$$

where \(xT_e\) is the potential in front of the wall and \(\delta\) (`secondary_electrons`, 0 by default) the electrons that leave the wall per arriving one. \(\Lambda=2.84\) for deuterium
with \(T_i=T_e\) and 2.38 with \(T_i=4T_e\). `sheath(1)` holds without a potential only. \(x\) in the exponent and in \(q_e\) is replaced by its positive part, because no more than the
random flux of electrons arrives. Across the field

$$j_\perp=-\frac{e^2nD_\sigma}{T_e}\Big(\nabla_\perp\phi+a\Big[\frac{T_i}e\nabla_\perp\ln n+\frac{1-k}e\nabla_\perp T_i\Big]\Big), \tag{16}$$

with \(a=1\) inside \(\rho=1\), where the field balances the ion pressure and the poloidal flow \(k\) of neoclassical theory, and \(a=0\) outside. Ions carry
\(j_\perp\): the flux \(j_\perp/e\) with their momentum \(m_iu\) and enthalpy \(\frac52T_i\) is part of (1) to (3). Inside the separatrix it closes the current of the magnetic
drifts, so that electrons and ions leave a closed surface at the same rate. That rate is the diffusion of Pfirsch and Schlüter, \(\Gamma=-2q^2\nabla p/(\sigma_\parallel B^2)\),
within 0.2 % (`closed_surface` of `test_heat_3d`). The current along the field brings \(-3.21\,T_ej\) of heat and its power \(-\mathbf j\cdot\nabla\phi\) goes to the electrons along and to the ions across the field.

E x B carries \(n\), \(m_inu\) and \(\frac52nT\) through the faces of the cells in the plane,

$$\mathbf v_E=\frac{\mathbf B\times\nabla\phi}{B^2},\qquad
\Big(\int\mathbf v_E\cdot d\mathbf S\Big)_{\varphi}=2\pi w\,(\phi_2-\phi_1),\qquad w=\frac{RB_\varphi}{B^2}, \tag{17}$$

with the potentials at the two ends of a face, so that a constant \(w\) makes the flow free of sources. In axisymmetry (17) is exact. \(B_p\) is small in \(w\) but not in its slope, which drives the magnetic drifts:
\(B_p^2/B^2\) changes over the minor radius and \(R\) over the major one. With \(w=R/B_\varphi\) the drift across the surfaces at the outer midplane of TCV is up to 20 % too large. In the planes of a stellarator \(w=R/B_\varphi\), the flow
through the plane of a potential that is constant along the field, and the rest of the flow out of the plane is dropped. The magnetic drifts have the
divergence of \(\mathbf b\times\nabla p/(eB)\) and are built as the adjoint of the work of E x B. The sum of all powers therefore stays that of
the walls. At the wall a cell lacks faces. The work and its adjoint include them, and the plasma that E x B brings passes them into the sheath by (17a). The flux \(\mathbf b\times\nabla p/(eB)\) differs from that of the guiding centres, \(p/e\) times the curl of \(\mathbf B/B^2\), by a curl, which would otherwise
carry plasma from one side of the largest pressure on a plate to the other, by \(R/2L_p\) times the drift where \(p\) changes over \(L_p\) along the wall.

Ions arrive at the wall with the speed of sound along the normal component \(b_n\) of the field, drifts included. The flow along the field then has the share \(s\) of it,

$$n_tc_sb_n=n_t\,(s\,c_sb_n+V_n),\qquad s=1-\frac{V_n}{c_sb_n},\qquad
n_tm_ic_s^2(1+s)=n\big(T_e+T_i+m_iu^2+(1-s)\,m_ic_su\big), \tag{17a}$$

with the speed \(V_n\) of E x B through the wall. The density \(n_t\) at the wall follows from the momentum along the field between the node and the wall, where the last term is what E x B carries. Without E x B it is
\(n(T_e+T_i+m_iu^2)/2m_ic_s^2\). The cell at the wall gives the part \(1-s\) of the ions to E x B, with \(\frac52T_e\) and \(\gamma_iT_i\) each and the momentum of the flow at the wall. The legs carry the part \(s\), the whole current and the
rest of the heat of the sheath. The electrons that the sheath returns for those of E x B have the temperature at the wall.

Plasma that is faster than sound at the node, \(Wc_sb_n=ub_n+V_n\) with \(W>1\), arrives with this speed, and \(1+s\) in (17a) becomes \(1+(s+W-1)W\). With \(c_s\) the wall would take \(n_tc_s=n(c_s^2+u^2)/2c_s\) ions but the momentum of \(n u\) ions only,
and the rest would speed up without limit. \(W\) goes over into 1 within a twentieth around it. Ions at \(W=1\) then arrive 2.5 % too fast, which costs the electrons of an isothermal flow between two plates 0.45 % of their temperature. A corner that is exact up to \(W=1\) has no slope there, and the Newton steps of TCV-X21 on 95 x 275 nodes cycle at the cells where the flow reaches the speed of sound.
Without a potential no current flows, so the plate takes as many electrons as ions at any \(W\).

Ions do not come back from the wall along the field, so \(s\) stays above zero. It stays below 2.5, since (17a) has no density \(n_t>0\) for all \(u\) where E x B leaves the wall with more than \(2c_sb_n\). Both limits are rounded over 0.1. The cross section of the legs that end next to each other is scaled to that of the field through the faces of the wall. It would otherwise be that
of whole rows of nodes, and the density between two plates would be wrong by the same ratio, 18 % with 1.4 rows per step. Where the field runs along a wall of steps both corrections are off.

The mean of two cells is replaced by the upstream value as they differ by a large factor, which keeps \(n>0\). The magnetic drifts
take \(\sum_jC_{aj}p_j\) from node \(a\). There the exchange \(\max(C_{aj},C_{ja},0)(p_a-p_j)\) is added in the same way. The exchange carries the weight \(s=\delta^4\) with \(\delta=(p_a-p_j)/(p_a+p_j)\), so that it acts between cells that differ by a large factor and leaves smooth profiles alone. The ions have one weight for
\(n\), \(u\) and energy, which compares density, heat and the energy of the relative motion \(\frac12m_i(u_a-u_j)^2\) with \(T_a+T_j\). No cell then gives more heat than it has.

E x B carries up to 60 times more than diffusion from cell to cell, and values could alternate between neighbours. A flux \(\frac1{128}|\Phi|(-\frac12q_{-1}+\frac32q_0-\frac32q_1+\frac12q_2)\) between the nodes 0 and 1 of a face
with the E x B flow \(\Phi\) damps this for particles, momentum and energy \(q\). It falls as \(h^3\) in a smooth plasma and fades out between cells that differ by a large factor. With the factor \(\frac14\), the full speed of an
upstream scheme, a plasma that turns at 10 km/s on closed surfaces with a density step of 0.1 m leaves them with a diffusivity of 2.7 m²/s at \(h=3.6\) cm. With \(\frac1{128}\) it is 0.11 m²/s
and falls tenfold from \(h=7.1\) to 3.6 cm (`heat_3d_rotation`). The drifts act
outside \(\rho=0.9\). Further inside the mean free path is too long for their heat fluxes in a fluid, and the coefficients contain their transport. Their
strength \(w\) rises from 0 to 1 between \(\rho=0.9\) and 0.95. It stands under the gradient, \(\nabla\cdot(\mathbf b\times\nabla(wG)/(eB))\), because in front of it
\(\nabla w\cdot(\mathbf b\times\nabla G)\) would exceed the divergence itself, and the exchange with it would carry density out of the plasma.

The drift grows with the energy of an ion, so the magnetic drifts carry the means of a moving Maxwellian, with \(k=m_iu^2/2\)

$$G_n=n(T_i+k),\qquad G_u=nu(2T_i+k),\qquad G_E=n\big(\tfrac52T_i^2+\tfrac92kT_i+k^2\big),$$

as \(\nabla\cdot(\mathbf b\times\nabla G/(eB))\) in (2), \(m_i\) times that in (3), and in the energy. A slow flow loses \(2m_iu\) per ion. E x B carries \(nk\) besides the enthalpy, and
\(-m_inu\,\mathbf v_E\cdot\boldsymbol\kappa\) with \(\boldsymbol\kappa=\nabla_\perp\ln B\) in (3) keeps \(m_iRu\) of an ion that moves in \(R\). The current \(m_inu^2\,\mathbf b\times\boldsymbol\kappa/B\) takes its power from the field. The heat of
the ions is the energy without that of the flow. The three means belong together: without \(G_u\) and \(G_E\) thin plasma in front of the wall gains flow at the cost of \(T_i\) until \(T_i=0\).

Newton starts with \(10^{-3}\) of \(\sigma_\parallel\) between the nodes, raises it once the plasma has settled and then raises the drifts. The full
conductivity on a first guess drives currents between plates whose heat runs away.

A plasma that already carries currents, such as the one to which the atoms are added, starts at the end of this path (`begun` of `flow_solve`). Without its conductivity
and drifts it would leave its state first.

`start_csv` takes the `_nodes.csv` of an earlier run with the same fields as first guess, on the same or another grid.
A quadratic fit to the nodes around carries the fields between grids. A mean of these nodes is of first order, and its errors in \(T_e\) and \(\phi\) drive currents that heat the plasma at the X-point.
With `atom_rounds` the particles start directly in this plasma, with steps from \(10^{-4}\) s. A solution with fluid atoms in between may lie far from both: in TCV-X21 with reversed field it empties the region at the X-point.

On the way to the solution the current in (4) contains the inertia of the ions, \(-\nabla\cdot\big(\tfrac{nm_i}{B^2}\,\partial_t\nabla_\perp\phi\big)\), which vanishes in the steady state. It acts once the drifts have set in. Without it nothing ties the potential of a closed surface to its value before the step, and jumps of 50 to 100 V heat electrons until Newton fails.

In steps of at most 10 ms the potential is solved first, for the plasma at hand, by Newton with a line search until it changes by less than \(10^{-2}T_e/e\). Nothing else brings the current (4) into balance, and a surplus heats the electrons of a thin cell at a plate however short the step is.
The steady state does not depend on this.

Far from the steady state the viscosity of (2a) is held in the slopes, between cells and at the plates alike. A stress at its limit hardly changes with \(u\), so its tangent sends Newton past the speed where the stress turns round, to the limit on the other side and back.

With `wall_density = 'cell'` the plates of SOLPS-ITER set \(u=c_s\) (boundary condition 13 of its manual), and its plasma is hardly ever faster. Where \(u>c_s\) in the last cell, momentum and energy leave with \(c_s+(u-c_s)^2/(u-0.9c_s)\), which is \(c_s\) at \(u=c_s\) and \(u\) less a tenth of \(c_s\) at most.
With \(c_s\) for both, the plasma keeps the rest of its momentum and speeds up further, and the heat of the ions pays for the lost energy until none is left: no steady state exists.

**Speed of the momentum through a plate.** Both speeds lead to the same flow on fine grids. In the isothermal flow of a uniform source between two plates, \(n(c_s^2+u^2)\) is constant and \(1-u/c_s\approx\sqrt{2h}\) at the distance \(h\) from the plate in units of the half length.
With \(u_w\) the pressure in the middle is exact on every grid, \(2\Gamma m_ic_s\) for the flux \(\Gamma\) to the plate, but the last cell is much too slow. With the mean speed it is \(\frac12(3+u/c_s)\,\Gamma m_ic_s\), too low by an error that falls only with \(\sqrt h\), and the last cell is closer to the exact speed.
The default keeps the momentum. The mean speed serves comparisons on the same grid.
TCV-X21 with atoms and conduction without the
kinetic reduction (`free_length_m` below zero) converges from there in 21 steps, from the start at rest it stalls.

\(D_\sigma\) (`d_current_m2_s`) sets how far the potential may differ between neighbouring surfaces. SOLPS-ITER assumes \(D_\sigma=2.5\cdot10^{-4}\,T_e/\text{eV}\) m²/s
([arXiv:2609.27435](https://arxiv.org/abs/2609.27435)), 0.01 m²/s at 40 eV but 0.002 m²/s at 8 eV. `d_current_per_ev` adds such a part \(\propto T_e\), with which the conductivity \(\propto n\). The default is 0.01 m²/s everywhere. With 1 m²/s the potential of the scrape-off layer flattens and the current carries more ions across it than diffusion.

The places of the entries of the matrix do not change between the steps of Newton. They are found once and the threads add up their share of the columns (`milca_csc_sum`).
Factors serve later steps, also those of the next round of particles, as preconditioner of the iteration until it needs many steps. Threads that move between cores make the
barriers slow, so runs with many threads set `OMP_PROC_BIND=true`.

## Cells along the magnetic surfaces

`aligned_build` fills the same mesh `fa_mesh_t` from quadrilateral cells in \(R,Z\) whose sides lie on magnetic surfaces or across them, in an axisymmetric field. All equations
of this page hold on it unchanged. Edge codes for tokamaks use such cells, so their grids can be read and their solutions compared cell by cell. Stellarators, islands and stochastic regions need the grid in \(R,Z\).

- **Along the field.** A leg joins the centres of two cells of one flux tube. Its cross section is the flux of \(\mathbf B\) through the common side over \(|B|\), half for each of the two legs, and its length
  that of the field line from one centre through the side to the other. There is no interpolation and so no conduction across the surfaces by it. At a plate the leg ends on the side of the cell.
- **Across the field.** Each quarter of a cell takes the gradient from the differences to its two neighbours, with the tensor of the grid in \(R,Z\). Sides need not be at right angles to the surfaces.
- **Drifts.** \(\mathbf E\times\mathbf B\) moves the volume \(2\pi\frac{R}{B_\phi}(\phi_2-\phi_1)\) per time through the side between the corners 1 and 2. The potential of a corner is the mean of all cells around it,
  eight at an X-point. One potential per corner keeps the flow of a uniform plasma free of divergence, and a potential constant on the surfaces moves no plasma across them. Weights exact for a field linear in \(R,Z\) lose this: the cells are long and bent, and the value of a cell belongs to its surface and not to its centre of gravity.

`cells_file` in `&numerics` of `edge_transport` reads the cells from a text file: comment lines that start with `#`, the numbers of corners and cells, \(R\ Z\) [m] of every corner, and for every cell the numbers of its four corners in order around it, counted from 1. The sides between its corners 1 and 2 and between 3 and 4 lie on surfaces. Cells that name the same two corners are neighbours, and a side across the surfaces without a neighbour is a plate.

- **Regions.** A flux tube that ends at a plate is open. Sides on surfaces without a neighbour have the conditions of the next section: those of closed cells are the inner surface, those of open cells the private one where the flux changes across them as across the inner one, otherwise the outer one.
- **Inner surface.** The innermost closed cells hold \(n\) = `inner_density_m3` and one temperature per species, in place of the strip behind the surface. To have these values right at a surface the file adds a thin ring of cells inside of it.
- **Radius.** \(\rho\) and the connection length come from the grid in \(R,Z\) of `grid_nodes`, which serves nothing else.
- **Drifts through the surfaces.** The state at the surface continues that of the cell with the slope between the two cells behind it (`aligned_rims`). Neighbours along a curved surface lie farther inside than the cells are wide and would spoil a fit.
- **Atoms.** The particles see the constant state of the cell that contains them (`bg3d_cells`) and add to the sums of this cell, without a mean across the separatrix. Outside of all cells they meet no plasma, and they end at the innermost cells. `cells_quads` finds the cell from a grid of candidates.

The option needs an axisymmetric field, `inner_density_m3`, `potential` and closed cells, and refuses `inner_at_m`, `outer_at_m`, `private_at_m` and what these refuse. Plates must lie at the wall: up to half of the last cell behind it or a tenth in front of it. For particles the cells reach on beyond the plates by this tenth (`aligned_corners`), because the flat triangles of the wall lie a little inside of a round plate and a particle that starts between both would make its first step in a vacuum.

Tests: `heat_3d_aligned` solves for a given temperature on straight and twisted cells, also with 1e8 times the conduction along the field, and `heat_3d_aligned_drift` compares the drifts with their exact divergences. Both converge with the square of the cell size. `heat_3d_cells_file` checks the place of points, volumes, the direction of the flow for both signs of \(B_\phi\), the regions around a single null and the loads on its floor, and `edge_transport_cells_app` the balances of plasma and atoms on such cells.

## Plasma between magnetic surfaces

Edge codes solve the plasma between a surface inside the separatrix and one in the vacuum. `inner_at_m`, `outer_at_m` and `private_at_m` \(=R,Z\) cut an axisymmetric
plasma at the surfaces through these places inside the separatrix, outside of it and in the private region. Each is off by default and works without the others. The flux that
selects the nodes is \(\psi=\int R(B_Z\,dR-B_R\,dZ)\) from the axis, \(\rho\) stays that of the whole plasma. Atoms that reach the inner surface are absorbed. They
cross the other two and fly on to the wall, and the cells of `edge_cells_t` beyond these are empty while the fields themselves go on smoothly, since a spline would oscillate at a jump.

| Surface | Conditions |
|---|---|
| inner | \(n\) = `inner_density_m3`, \(u=0\), no net current, one \(T_e\) and one \(T_i\), whose values follow from the power `power_w` that each species brings in. Atoms that arrive do not return |
| outer, area \(S\) | ions \(\alpha\,nc_sS\) with the momentum \(m_iu\) each, heat \(\beta\,nc_sT_\sigma S\) of each species, \(c_s^2=(T_e+T_i)/m_i\), (\(\alpha,\beta\)) = `side_leak`. The share `recycling` of the ions returns as atoms of \(T_i\) or, with `side_release = 'reflected'`, as from a wall. Carbon leaves with \(\alpha n_kc_sS\) and stays away |
| private | no flux by diffusion |

The drifts pass the outer and the private surface on top of these conditions, in either direction: E x B through the face with \(n\), \(T_\sigma\) and \(u\) continued linearly in \(\ln n\), \(\ln T_\sigma\) and \(u\) from the cell to the surface (`fa_onto`, with the slope between its neighbours alone), and the gradient and curvature of the field with
\(2G/(eBR)\) along \(Z\), \(G\) the means of the moving Maxwellian below, of particles, momentum, energy and current (`pass`). A surface closed to them would collect the ions, as if a wall stood there that returns none: in the private region of TCV-X21 the density would rise towards
the surface instead of falling. At the stairs the flow along the surface leaves one cell and enters the next. With one state at the surface for both nothing remains of it, while the states of the cells, at different distances, would leave 9 % of it behind per step where the density falls by \(e^{0.5}\) per cell. The density of each charge of carbon falls towards the surface like that of the fuel. Ions that are lost through a surface return as atoms, those beside the plasma by `side_release`. If the drifts bring in more than they take out through one of the surfaces, the plasma gains the difference `ions_entering_side_s` from outside. Carbon that leaves with them stays away.

The power through the inner surface counts conduction, \(\frac52T\) per particle that diffuses and \(\frac32T\) per particle that E x B carries. The published fluxes of SOLPS-ITER add up
this way. The energy that enters the plasma (`power_W_electrons_inner`, `power_W_ions_inner`) is larger by \(T\) per particle of E x B.

Behind the inner surface a strip of `order/2+1` cells carries the flux to it, without radiation, atoms or exchange of heat, so that the profiles go on smoothly through the surface. As many cells
behind the strip have one density and one temperature per species. Their energy balances add up to one equation per species, and their density is such that the mean of \(\ln n\) on the surface is that of
`inner_density_m3`. Constant values right at the surface would give the profiles a kink there, and the interpolation along the field would spread it over several cells: with cells of 9 mm the fall of \(T\)
over the 10 mm up to the separatrix of TCV-X21 came out at half its value. At the outer surface \(n_s\) and \(T_s\) of its conditions follow from those of the node at the distance \(\delta\),
\(D(n-n_s)/\delta=\alpha n_sc_s\) and \(\chi\frac{n+n_s}2(T-T_s)/\delta+\frac54(T+T_s)\alpha n_sc_s=\beta n_sc_sT_s\). The values of the node instead would take up to three times the heat at \(h=9\) mm. The faces towards the vacuum form stairs, of which only the projection on the surface counts.
Between inner surface and separatrix \(a=0\) in (16), as in the scrape-off layer. `drift_rho = 0` keeps the drifts at full strength up to the inner surface.

With `inner_at_m` the one-dimensional result is missing (NaN), and `neoclassical`, `ripple`, `density_separatrix_m3`, the trace of an impurity, `ion_markers` and `probe_csv` are refused. `carbon_wall` works.

To repeat a case of SOLPS-ITER:

| Quantity there | Here |
|---|---|
| `BCENE`, `BCENI` 16 with the power | `power_w` |
| `BCCON` 1 with the density, `BCMOM` 1 with 0 at the core | `inner_density_m3`, \(u=0\) |
| `BCCON` 10 and `BCENE`, `BCENI` 14 with negative numbers | `side_leak` = their magnitudes. These are shares of the flux at the speed of sound, not lengths |
| value 2 with 0 in the private region | `private_at_m`. Both set the flux by diffusion, which the output `fna_nodrift` shows, and the drifts pass |
| `GAMMAE` | `secondary_electrons`. \(q_e=\big(\frac2{1-\delta}-1+x\big)T_e\Gamma_e\) there equals (15), because the work of the pressure stands in the volume |
| `BCENI` 15 with 1.5 at a target | `sheath(2)` = 2.5 for the same reason |
| `RECYCT` of EIRENE, the share of all atoms and ions that returns | `recycling` for the ions, `pump` = 1 - `RECYCT` with `pump_of_all` for the atoms |
| `EWALL` \(=-T_w\) in eV | `wall_k` \(=T_w\) in K |
| `PARM_SIG` | `d_current_per_ev` |

## Transport by fluctuations along the whole line

A fluctuating potential that is constant along the field line moves a flux tube by the same step in the flux \(\psi\) everywhere on it. The diffusivity in \(\psi\) is then constant
and in an axisymmetric field

$$D(\mathbf x)=D_0\min\Big(\frac{|\nabla\psi|_0^2}{|\nabla\psi|^2},\,f\Big),\qquad|\nabla\psi|=RB_p, \tag{21}$$

with \(|\nabla\psi|_0\) at the outer midplane inside of the separatrix, \(f\) = `flute_limit` and the same factor on \(\chi_a\). Next to the X-point, where \(|\nabla\psi|\) vanishes, the fluctuations
are sheared and lose their connection, so \(f\) is an assumption. TCV-X21 gives nearly the same result for \(f=10\) and 30.

## Neoclassical transport

`neoclassical` adds the heat conduction of Chang and Hinton to \(\chi_i\) inside \(\rho=1\) and takes \(k\) of (16) from Redl et al. (2021), the formulas of the
[profile solver](profile-transport.md) and of the [bootstrap current](bootstrap-current.md). \(q\), \(G+\iota I\), \(\langle B^2\rangle\) and the trapped fraction of a
surface follow from one poloidal turn of its field line. \(n\), \(T_e\), \(T_i\) are those of the solution in one dimension, iterated with the coefficients.
Inside \(\rho=0.1\) and outside 0.98 the values there continue.

`ripple` \(=\epsilon_{eff}^{3/2}>0\) adds the heat conduction of trapped particles in a stellarator to \(\chi_e\) and \(\chi_i\) in the same way, with the closed
laws (P6) of the [profile solver](profile-transport.md), the harmonic \(b_{10}\) of \(|B|\) over the inverse aspect ratio (`ripple_harmonic`) and
\(E_r=c_ET_i/(ea)\) (`ripple_electric`). \(\epsilon_{eff}\), \(b_{10}\) and \(c_E\) are inputs, constant over the radius. The particle flux of the ripple is left out.

## Charge states of an impurity

A trace of mass \(m_z\) with the charges \(k=1\dots Z\) in the plasma of (1) to (4), with ionisation \(I_k\) from \(k\) to \(k+1\) and recombination \(\alpha_{k+1}\) back:

$$\nabla\cdot(n_kw_k\mathbf b-d_k\nabla_\parallel n_k\mathbf b-D\nabla_\perp n_k)=S_k+n_e\big(I_{k-1}n_{k-1}-(I_k+\alpha_k)n_k+\alpha_{k+1}n_{k+1}\big), \tag{18}$$
$$w_k=u+\frac{\tau_k}{m_z}\big(keE_\parallel+0.71k^2\nabla_\parallel T_e+(\beta_k-1)\nabla_\parallel T_i\big),\qquad d_k=\frac{\tau_kT_i}{m_z}. \tag{19}$$

\(\beta_k\) is that of the [edge impurities](edge-impurities.md). The pressure \(n_kT_i\) takes the 1 from it and gives \(d_k\). \(\tau_k=\tau_s(1+m_i/m_z)^{3/2}\) is the friction time of a Maxwellian at \(T_i\), \(\tau_s\) there that of a slow ion, with the
Coulomb logarithm of the node, as for the heat. The inertia of (2) is dropped, \(d_k\) is limited to the thermal speed times \(L_c\), and the
ions reach the wall with the speed of sound of the plasma. The flux of a leg is that of the exact solution between its ends, split into a flow \(w_k\) from the
upstream end with the positive weights and a conduction with the \(6\times6\) weights of the heat. The conduction can leave \(n_k<0\) where the density
falls over a cell, down to \(-10^{-3}\) of the maximum in the test and not in the tokamak below on 44 × 72 nodes. On closed
lines \(w_k=0\), because an error of the interpolated \(T_i\) enters with \(\beta_k\approx2.1k^2\) for carbon. All charges of a node are solved together. \(I\), \(\alpha\) and the
radiation come from ADF11 files.

`carbon_inertia` keeps the inertia of the charges of [carbon](#carbon-of-the-wall). Without it every new ion has the speed (19) at once. \(\mathrm C^+\) in front of a plate is ionised again before friction has brought it to the speed of the fuel, so it is slower, and it hands its speed on to \(\mathrm C^{2+}\). With the rate
\(\nu_k\) per ion at which ions flow into a node or are born there and their mean speed \(v_k\), 0 for ionised atoms,

$$w_k\to\frac{w_k+\nu_k\tau_kv_k}{1+\nu_k\tau_k},\qquad\tau_k\to\frac{\tau_k}{1+\nu_k\tau_k},$$

also in \(d_k\), which is the balance of friction and inertia with upstream speeds. \(\nu_k\) and \(v_k\) come from the net flows between the nodes and are iterated together with the densities. Viscosity and the curvature of the magnetic drift are left out.

`carbon_friction` adds the friction of the charges on each other, in the same way: \(\nu_k\) gains \(\sum_j1/\tau_{kj}\) and \(v_k\) the speeds of the other charges, weighted with it. \(\tau_{kj}\) is the friction time above with \(m_i=m_z\) and \(n_i=n_jj^2\), so that the force
\(m_zn_k/\tau_{kj}\propto n_kn_jk^2j^2\) is the same on both and the momentum of carbon does not change. This is the friction between the charges of an impurity in SOLPS-ITER (manual B2-SOLPS5.2, 31 August 2022, p. 8, factor \(K=1\)). Its factor of \(Z_{eff}\) in the friction on the fuel is not used here.

### Carbon of the wall

`carbon_wall` takes the source of (18) from a wall of carbon and lets all charges act on the plasma. It needs `impurity_charge = 6` and `atom_rounds`, in whose rounds it is solved. Without it
nothing changes. Released atoms per second:

| By | Atoms per particle | Energy of the atom |
|---|---|---|
| ions of the fuel, chemically | `chemical_yield` (0.035) | flux of a gas of the temperature `wall_k`, mean \(2T_w\) |
| ions of the fuel | [Bohdansky](edge-impurities.md) yield \(Y\) over a Maxwellian that fell through the sheath | Thompson with \(E_B=7.37\) eV up to the largest energy of a collision |
| atoms of the fuel that are followed | \(Y\) at the energy of each | the same |
| carbon ions of the charge \(k\), which fall through \(k\) times the sheath with the flow of the fuel, and carbon atoms | \(Y\) of carbon on carbon | Thompson up to the energy of the impact |

All leave with a cosine distribution and fly until they are ionised. Carbon that meets the wall stays there. (18) then has the drifts of the charges: E x B of (17) and
\(\nabla\cdot(\mathbf b\times\nabla G_k/(keB))\) with \(G_k=n_k(T_i+m_zu^2/2)\). Exchange as for the fuel keeps \(n_k>0\), here with the weight \(\delta^2\) and iterated until \(n_k\) changes by less than \(10^{-4}\).
A cell that E x B fills through a surface in the vacuum takes in ions by its own density, and the mean with its neighbours takes too few out. Its faces keep the share of the
exchange that makes up for this, up to the upstream value, or the cell would grow by itself and the iteration would not end.
Behind the inner surface of a plasma [between surfaces](#plasma-between-magnetic-surfaces) no balance sets \(\phi\). Each \(n_k\) has one value there, as \(n\) has, or E x B of that \(\phi\) would pile up charges
at single nodes.

Without a potential \(E_\parallel\) balances the pressure of all electrons, \(r_en\). With that of the fuel alone a place poor in fuel would attract the charges, whose pressure drives out the rest of it.

With \(n\) the density of the fuel, \(r_e=1+\sum kn_k/n\) electrons and \(r_i=1+\sum n_k/n\) ions per ion of the fuel, held within a round:

| Term | With carbon |
|---|---|
| pressure of (2), sound speed, convected heat | \(n(r_eT_e+r_iT_i)\), \(r_e\) and \(r_i\) times that of the fuel |
| heat across the field | \(r_en\chi_e\nabla T_e\), \(r_in\chi_i\nabla T_i\) |
| sheath | \(r_e\) electrons per ion of the fuel |
| sound speed | \(c_s=\sqrt{p/\rho}\), \(\rho=nm_i+m_z\sum n_k\) |
| inertia | \(m_i\) of the fuel, and the force \(-\nabla\cdot\sum_km_z\mathbf\Gamma_ku_k\) |
| thermal force | 0.71 times \(\frac{3.176}{1.485}\frac{Z+0.485}{Z+2.176}\), within 1.3 % of Braginskii |
| rates of atoms and molecules | \(n_e=r_en\) |
| \(\kappa_e\), \(\sigma_\parallel\) | times \(\frac{5.2}{1.24}\frac{Z+0.24}{Z(Z+4.2)}\), \(\frac{1}{Z(0.58+0.74/(0.76+Z))}\), \(Z=Z_{eff}\) |
| \(\kappa_i\), \(\eta\) | relaxation of every kind of ions by collisions with all |
| \(P_{ei}\) | \(n_e\sum_sn_sZ_s^2/m_s\) |
| power of the electrons | \(n_e\sum_k\big[n_k(L_k+P_k)+E_k(I_kn_k-\alpha_{k+1}n_{k+1})\big]\), lines \(L\), continuum \(P\), energy of ionisation \(E_k\) |
| atoms of carbon | their momentum and energy |

The friction on the fuel needs no term of its own. The sum of the balances of all species leaves the gradient of the whole pressure in (2) and the momentum that the charges carry, each with its own speed \(u_k\). The fuel gives it to them (`drag`), held within a round
apart from its slope: where the fuel moves faster by \(\delta u\), the force rises by the mass of the charges that leaves the node per time times \(\delta u\). Its work on the flow is heat of the ions, and the kinetic energy that the charges take from node to node counts at the speed of the fuel,
as do their heat and the work of their pressure. \(u_k\) of a node is the mean of \(\Gamma_k/n_k\) over the legs to other nodes, \(n_k\) from where the ions come, and that of the fuel on closed lines. Flow along the field, E x B, diffusion and the loss at plates and sides carry it, so that
ions reach a plate with the momentum of the last cell. The magnetic drift carries \(m_zu_k\) per ion and not twice as much, and the charges have no viscosity of their own. Carbon that moves with the fuel would have the inertia \(\rho u\). Its speed differs by as much as that of the fuel
itself, so that \(\rho u\) is wrong wherever carbon is a large part of the mass.
The heat of all ions has one \(T_i\). A fifth file in `impurity_files`, ADF11 `ccd`, lets the charges take electrons of the atoms of the fuel.

## Atoms and radiation

Charge exchange gives the atoms the temperature \(T_i\) and the flow of the ions. Their density \(N\) is one more unknown per node, \(\ln N\). With the rate
coefficients \(I\) of ionisation, \(\alpha\) of recombination and \(X\) of charge exchange

$$\nabla\cdot\boldsymbol\Gamma=\alpha n^2-InN,\qquad \boldsymbol\Gamma=\ell\Big(\frac{X}{X+I}Nu\mathbf b-\frac{\nabla(NT_i)}{m_in(X+I)}\Big),\qquad
\ell=\Big[1+\Big(\frac{\Gamma_0}{\alpha_NN\sqrt{T_i/2\pi m_i}}\Big)^2\Big]^{-1/2}, \tag{20}$$

with \(\Gamma_0\) the flux for \(\ell=1\) and \(\alpha_N=0.7\), chosen by the slab below and not by experiments. \(\ell\) holds for each direction of the mesh and contains
the gradient of \(T_i\) in the same way. The atoms carry \(m_iu\) and \(\frac52T_i\) and conduct heat and momentum with the same mean free path. (2) and (3)
hold for ions and atoms together, so that no exchange between them appears. \(p_i\) of the force contains \(NT_i\).

| Loss of the electrons per volume | Data |
|---|---|
| \(13.6\,\mathrm{eV}\,(InN-\alpha n^2)\) | ADF11 `scd`, `acd` |
| light of the atoms \(P_{LT}nN\) | `plt` |
| recombination light and bremsstrahlung \(P_{RB}n^2\) | `prb` |
| impurity \(c\,n^2L(T_e)\) with a given share \(c\) (`radiator`, `radiator_share`, outside of `radiator_rho`, after the time `radiator_ne_tau`) or that of the charge states (18) (`impurity_radiates`) | [cooling rates](edge-impurities.md), the jumps of the fit at the ends of its ranges are blended over \(\pm5\) % in \(T_e\) |

The wall returns the share `recycling` of the ions as atoms at rest with `release_ev`. Atoms that meet the wall beside a cell leave momentum and energy there, the share
`pump` stays, as particles that of the atoms not reflected or, with `pump_of_all`, of all. `density_separatrix_m3` scales the particle source until the density at \(\rho=1\) has the given value, as the mean of \(\ln n\) over the surface or, with `density_place_m` \(=R,Z\), next to that place. A density measured at the midplane needs the place, since drifts and the divertor raise the mean over the surface.

A held \(\ell\) gives steps that converge from any guess, its derivative the last digits. The density at the far end of a leg is taken node by node with positive
weights. With the mean of the logarithms an empty node loses the atoms of its neighbours and the iteration diverges.

Depth of the atoms in a slab of 5·10¹⁹ m⁻³ against [particles](wall-loads.md) with the same rates:

| \(T\) | 2 eV | 10 eV | 20 eV | 100 eV |
|---|---|---|---|---|
| fluid over particles, \(\alpha_N=0.7\) | 1.01 | 0.93 | 1.02 | 1.13 |
| without limit | 1.01 | 1.42 | 1.55 | 1.81 |

`atom_files` takes the ADF11 files of ionisation, recombination, lines, continuum and charge exchange in this order.

### Atoms as particles

Where the mean free path is longer than the plasma is wide, (20) fails. `atom_rounds` then replaces its sources by those of `atom_markers` [particles](wall-loads.md),
which start from the ions into the wall and from recombination, are ionised with \(T_e\) and exchange their charge with ions of \(T_i\) and \(u\). (20) stays in
the matrix as derivative, without the limit \(\alpha_N\), at 10 eV and without momentum and energy, so that it is linear in \(N\). The particles see the plasma \(\bar U\) and give the number \(\bar N^P\) of atoms at a node, (20) gives \(\bar N\) there. The next plasma \(U\) has the ions

$$S=\langle\sigma v\rangle(T_e)\begin{cases}nN+\bar n\,(\bar N^P-\bar N)&\bar N^P>\bar N\\nN\,\bar N^P/\bar N&\bar N^P<\bar N\end{cases} \tag{22}$$

and the electrons the losses of these atoms. \(S\) is that of the particles once \(U=\bar U\). Atoms added with the live \(n\) would not deplete, and \(n\) would grow without bound. Fewer
atoms as a fixed loss of ions, or electrons cooled at a fixed rate, would empty a node. Momentum and heat of the ions are those of the table in \(\bar U\), less
\(k_{cx}\bar nN^Pm_i(u-\bar u)\) and \(k_{cx}\bar nN^P\frac32(T_i-\bar T_i)\) for the response of the ions that exchange their charge. The particles are means over the rounds, weight
\(\frac12\) for the last one, scaled to the atoms born in \(\bar U\). The fluid is always that of \(\bar U\): means of the differences would make or lose ions, up to 8 % in TCV-X21, and
the rounds would alternate. Without a limit (20) moves 70 times the heating power there, so its heat must not enter a difference either. Ions \(A\), momentum along the field \(M\) and energy \(W\) come from every charge exchange
and ionisation, recombination takes \(\alpha n^2\) with \(m_iu\) and \(\frac32T_i+\frac{m_i}2u^2\) each:

| Equation | \(S^P\) per node |
|---|---|
| ions | \(A-\alpha n^2\) |
| momentum | \(M-\alpha n^2m_iu\) |
| heat of the ions | \(W-uM+\frac{m_i}2u^2A-\frac32T_i\alpha n^2\) |
| heat of the electrons | \(-13.6\,\mathrm{eV}\,(A-\alpha n^2)-P_{LT}nN-P_{RB}n^2\) with \(N=\bar N^P\) |

`reflection_files` holds the shares \(R_N\) and \(R_E\) of particles and energy that the wall reflects over energy and angle to the normal, as MILCA tables. An atom of the energy
\(E\) then leaves the wall with \(ER_E/R_N\) in \(R_N\) of all cases and else with `release_ev`. An ion arrives at `ion_angle_deg` with its heat and
\(\frac{T_e}2\ln\frac{m_i}{2\pi m_e(1+T_i/T_e)}\) of the sheath. Below and above the table its last values hold.

With `ion_impact = 'maxwellian'` every ion is drawn from the flux

$$f(\mathbf v)\propto v_n\exp\Big(-\frac{m_i(\mathbf v-c_s\mathbf b)^2}{2T_i}\Big),\qquad v_n>0,$$

at the plate, gains the energy of the calculated sheath in the normal direction and is reflected at its own energy and angle [EIRENE manual, Secs. 1.5.1 and 2.7]. In the published
state of TCV-X21 this reflects 0.345 and 0.361 of the ions at the two targets with 41.8 and 38.0 eV per atom, where EIRENE has 0.341 and 0.359 with 42.6 and 38.7 eV.
`mirror` is the share of the reflected particles that leave as from a mirror. The others leave with a cosine distribution [Maxwell's boundary model, EIRENE manual, Sec. 2.6, `AINTG`]. Ions reach the plate along the field, so a mirror returns their momentum to the plasma in front of it:

$$\langle v_\parallel'\rangle=\texttt{mirror}\,\sqrt{R_E/R_N}\;v_\parallel$$

along the wall. Calculations of the reflection of D on C with TRIM keep a share of 0.4 to 0.7 of it between 10 and 500 eV and 30 and 80° [momentum reflection, www.eirene.de, divided by \(\sin\theta\sqrt{R_NR_E}\) of IPP 9/117]. The comparison with EIRENE therefore takes 0.5, and the default is 0.

`side_release = 'reflected'` treats the ions through the outer boundary like this without drift and sheath, mean energy \(2T_i\). `side_files` gives this boundary the reflection of another material, by default that of `reflection_files`.

`molecule_file = 'amjuel.tex'` lets the ions and atoms that are not reflected leave the wall as [molecules](wall-loads.md#molecules) of the temperature `wall_k` (1160 K) instead of
atoms with `release_ev`. It needs `atom_rounds` and the file of AMJUEL from [eirene.de](https://www.eirene.de), which MILCA does not contain. With the ions \(A_M\) made of molecules less those
used per node and the power \(P_M\) the electrons pay, both of the particles in \(\bar U\),

| Equation | Molecules add |
|---|---|
| ions | \(A_M\,K/\bar K\), a loss also times \(n/\bar n\) |
| momentum, heat of the ions | \(M\) and \(W\) contain the molecules, \(\frac{m_i}2u^2A_M\) in the heat |
| heat of the electrons | \(-P_M\,K/\bar K\) |

with \(K(T_e,n)\) the sum of the rate coefficients at which molecules break. \(P_M\) beyond 13.6 eV per ion leaves the plasma with the atoms and the light and counts as their
power to the wall. Molecules do not sputter, and the fluid (20) does not see them.

`hydrogen_file`, a file in the same layout that MILCA does not contain either, replaces the first four `atom_files`:

| Process | Blocks |
|---|---|
| ions made, recombination | H.4 2.1.5 and 2.1.8 of AMJUEL |
| lines | H.10 2.1.5, all that the electrons pay, less 13.6 eV for each ion made |
| radiation of recombination | H.10 2.1.8, without bremsstrahlung |
| charge exchange of the particles | H.3 3.1.8 of HYDHEL at \(T_im_H/m_i\) and \(\frac{m_H}2\lvert\mathbf v-u\mathbf b\rvert^2\) |

The fluid (20) keeps the fifth of `atom_files`, which only shapes the steps of the rounds. Against ADAS, AMJUEL ionises 1.01 to 1.18 times as fast and radiates 0.99 to 1.27 times as
much in lines at 5 to 60 eV and \(10^{18}\) to \(10^{19}\) m⁻³. Deuterium atoms of the mean energy \(\frac32T_i\) exchange their charge 1.13 to 1.26 times as often at 2 to 60 eV as `ccd96` says at \(T_i\), slow ones 0.90 to 0.98 times.
The ion is drawn from the Maxwellian without the weight of its relative velocity.

With `early_markers` all but the last five rounds follow that many particles instead of `atom_markers`, and their plasmas are solved to \(10^{-3}\), because every later round halves the error of
an earlier one. Once a round has changed the logarithms of density and temperatures and the Mach number nowhere by more than 0.05, the next one solves for the steady plasma at once, without steps in time. With `rounds_settled` only the last five rounds follow once one has changed these quantities by less than this value. Each halves what is left, so an error of about a thirtieth of it remains. Each round leaves `_rounds.dat` with the plasma, the means of the particles and the carbon. `continue_rounds` goes on from there, also to a larger `atom_rounds`.
`particle_balance` in `_summary.csv` compares the ions that the particles make with those that leave, `atoms_pumped_s` counts the particles that the wall keeps.

## Derivatives and probes

The steady plasma \(U\) of the balance \(F(U,c)=0\) with coefficients \(c_j\) has the derivatives

$$\frac{\partial F}{\partial U}\,\frac{\partial U}{\partial\ln c_j}=-\frac{\partial F}{\partial\ln c_j}, \tag{23}$$

at given density with the source as further unknown. The matrix of Newton leaves out how \(n\) and \(T_e\) change the Coulomb logarithm and how the drifts change the stress.
(23) is therefore iterated: differences of all of \(F\) along the last \(\partial U\) give the defect, and the matrix gives its correction, until it is below \(10^{-5}\). `flow_response` does this for
\(\chi_e\), \(\chi_i\), \(D\) with the viscosity across the field, the viscosity alone, the heating, the density at the separatrix, \(1-\) recycling and the share of the
radiating impurity. What the particles add to the fluid of the atoms is held.

`probe_csv` with the columns `r_m,phi_rad,z_m,surface` asks for the plasma at these places. `<case_id>_probes.csv` then holds \(n\), \(T_e\), \(T_i\), \(u\), \(\phi\), their slopes in \(R\) and \(Z\)
and their derivatives (23). Between the nodes they follow from a plane through \(\ln n\), \(\ln T\), \(u\) and \(\phi\) of the nodes within 1.5 cells, by least squares. With the name of a wall in `surface` the density is that at the sheath,
\(n=\Gamma_\parallel/c_s\) with the ions \(\Gamma_\parallel\) that arrive along the field. The field has to be axisymmetric.
[TIAGO](https://github.com/itpplasma/tiago/blob/main/docs/edge-probes.md) fits the coefficients to probes with this file.

## Radius and one dimension

$$-\nabla\cdot(\mathbf bD_\parallel\nabla_\parallel u+D_\perp\nabla_\perp u)=\begin{cases}1&\text{closed lines}\\0&\text{open lines}\end{cases},\qquad
-D_\parallel\nabla_\parallel u=v_wu\ \text{at the wall},\qquad \rho=\sqrt{V(u)/V_a}, \tag{10}$$

with \(V(u)\) the volume where the solution is larger than \(u\) and \(V_a\) that of the closed lines. \(\rho\) follows surfaces, passes over islands and
stochastic regions and continues outside, where \(u\) decays over \(\sqrt{D_\perp L/v_w}\) on lines of half length \(L\). Density is an input inside
\(\rho=1\) and proportional to \(u\) outside. The mesh ends where \(u\) falls below 1 % of its value at \(\rho=1\).

One dimension is the same solver on the mesh reduced to nodes \(\rho_j\):

$$G_{j+1/2}=\int_{\rho_j}^{\rho_{j+1}}\frac{|\nabla_\perp\rho|^2}{(\rho_{j+1}-\rho_j)^2}dV,\qquad
\text{outside }\rho=1:\ A_j=\tfrac12V_j\langle1/L\rangle,\quad s_j=\tfrac12\langle1/L\rangle^{-1}, \tag{11}$$

with \(A_j,s_j\) area and length of the two legs that drain shell \(j\) of volume \(V_j\). The side of the wall in the shell drains it across the field. The heat of a uniform source flows over half of the line.

Newton uses exact derivatives, also those in \(\chi\). The elimination order is searched again only when an entry is new. Field lines couple a plane to its neighbours only. One plane is solved by sparse
elimination, a ring of planes by dense blocks plane by plane. Old factors precondition the later steps.

## Checks

| Check | Result |
|---|---|
| heat into the wall against heating, limiter in a torus | \(10^{-13}\) |
| two-point model, one line between plates | \(5\cdot10^{-7}\) in \(T_u\) and \(T_t\) |
| one line that radiates 30 % and loses 18 % to its sides against the integral of [detachment](divertor-detachment.md), 17 and 51 planes | 3.1 % and 1.3 % in \(T_u\), \(T_t\), order 5/7 from \(n\sim x^{-2/7}\) at a cold plate |
| given \(T\) with gradients along and across the field | order 2.06 with grid and planes refined together |
| boxes per plane and ripple of a coil outside, \(\rho\) | 0.008 |
| circular surfaces, \(\rho\) and \(G\) of (11) | within 0.011 and 5 % with 12 nodes over the radius |
| \(T_e+T_i\) between axis and edge against a cylinder | 1.000 in 2D, 0.981 in 1D |
| derivatives (23) in six coefficients against plasmas solved with others, plasma and ions on the wall | \(10^{-4}\) |
| Jacobian, derivative in \(\chi\) | \(2\cdot10^{-9}\), \(4\cdot10^{-9}\) against differences |
| ions that an empty end of a leg gives to a flow of 0.8, 1.6 and \(2.4\,c_s\) at the other one, ends equal, 10 times as hot, also with a flow of \(0.5\,c_s\) the other way, or with 40 times the pressure and 100 times the mass per ion (`cold_node`) | none |
| heat from a node of \(10^{-3}\) eV beside one of 100 eV, densities 2 to 4096 times as high, \(\chi=3D\), and the carried heat on exponential profiles (`cold_node`) | none leaves, order 2 |
| isothermal flow between two plates, exact solution, 45 planes | \(T\) 0.2 %, \(n\) 2.4 %, Mach number 0.029, orders 1.0, 0.8, 0.75 |
| the same, power on the wall | \(<10^{-8}\) |
| uniform plasma at rest in a varying field, change of \(n\) and \(u\) | \(2\cdot10^{-14}\) |
| ions pushed to 1.3 times the speed of sound between two plates, `wall_density = 'cell'`: momentum at the plate over the push (`density_choices`) | 0.97 |
| isothermal flow of a uniform source between two plates, momentum at the plate with \(u_w\) and with the mean speed: pressure in the middle against \(2\) and \(\frac12(3+u/c_s)\) (`density_choices`) | \(2\cdot10^{-5}\) |
| two flows that meet where the pressure falls, `flow_density = 'upstream'`: largest change of the momentum per step of \(u\), step halved (`density_choices`) | 0.50 of it |
| potential \(2T_e/e\) too high in thin cells at the plates, plasma found again (`potential`) | \(3\cdot10^{-14}\) |
| Jacobian with flow | \(6\cdot10^{-9}\) |
| Jacobian with potential and drifts | \(6\cdot10^{-9}\) |
| potential between the middle of a tube and the plate, (14) | 66.136 V against 66.135 V |
| current of the magnetic drifts in a circular tokamak, \(\phi=-2(qR_0)^2p'\sin\theta/(F\sigma_\parallel)\), both signs of the field | 1.034 of it |
| current and heat of the electrons at the plate against integrals over a cut Maxwellian, \(T_i/T_e\) 0.25 to 4, \(\delta\) 0 and 0.3, current \(-5.5\) to 0.9 of that of the ions | 0.3 %, 0.2 % |
| flow along closed surfaces with \(n\) or \(T_e\) constant on them, weights of open lines, diffusivity of the interpolation at \(h=2.1\) cm, \(u=3\cdot10^4\) m/s, profile of the width \(7h\) and \(h\) | 0.0015, 0.0024 m²/s and 0.07, 0.10 m²/s |
| current across a toroidal field at uniform \(n\) and \(T_e\) from 8 to 115 eV, \(D_\sigma\propto T_e\), two meshes | \(6\cdot10^{-5}\), \(1.5\cdot10^{-5}\) |
| given \(\phi\), \(T\), \(n\) and \(u\approx0.8\,c_s\), all drifts, 16 and 32 cells: particles, momentum, heat | 4.6 and 1.1 %, 4.4 and 1.0 %, 4.8 and 1.2 % |
| magnetic drift into the cells at a flat wall that no ion passes, pressure changing along it: ions, current and charge 1 of an impurity, 16 and 32 cells (`drift_wall`) | 12 and 5.3 % |
| the same at surfaces that the drifts pass, over the flux of the closed wall | 12 and 5.3 % |
| E x B along a surface that the grid meets in steps of three cells, net ions over the flow through the steps (`surface_steps`) | \(4\cdot10^{-4}\), the change of \(R^2\) over a step at most \(1.3\cdot10^{-3}\) |
| change of the flow through a step with the density of its cell, \(\mathrm d\ln\Gamma/\mathrm d\ln n-1\) (`surface_steps`) | below \(10^{-4}\) |
| ions and energy that the cells lose by drifts over what passes the surfaces, with flow and potential | \(2\cdot10^{-12}\) |
| ions at two plates with E x B of 0.4 and 0.8 \(c_sb_n\) towards one of them and a uniform source, exact shares \((2\pm V/c_sb)/4\), 14 and 42 rows (`drift_sheath`) | 0.2 % of all ions, density 4 and 8 % with 42 rows |
| ions into a plate from a plasma at 3 and 0.5 times the speed of sound, exact fluxes \(nu\) and \(n(c_s^2+u^2)/2c_s\) (`sheath`) | 0.03 and 0.001 % |
| power that drifts take from nodes and wall together, with plates and current (`coupled`) | \(2\cdot10^{-15}\) |
| largest cooling over largest heating of ions of 0.01 eV by drifts between cells of different \(n\) and \(u\), also where the drifts set in | \(5\cdot10^{-5}\) |
| net over total flow of particles by magnetic drifts through a circle where they set in, pressures constant on circles, 16 and 32 cells, exact 0 | \(1.3\cdot10^{-3}\), \(3\cdot10^{-5}\) |
| given \(\phi\), \(T\), \(n\) and \(u\): heat, kinetic energy and power of the current together | \(<10^{-11}\) |
| force of the stress (2a) of a given \(u\) and \(T_i\) in a torus, two meshes | 6.6 and 1.4 % |
| stress of \(u\propto B^{-1/2}\), power of the stress and of its heat together | \(3\cdot10^{-12}\), \(10^{-14}\) |
| ions that arrive at 0.5 to 7 times the speed of sound without a potential, current and heat \(\gamma_eT_e\) of the electrons; with one, a balance for \(T_e/T_i\) from 1/243 to 729 and \(\phi=\pm4T_e/e\) (`fast_ions`) | \(10^{-14}\) |
| flow with \(u\propto s\) up to the speed at which it reaches two plates, force of its constant stress on any node, heat and power at the plates (`wall_viscosity`) | \(3\cdot10^{-10}\) of the stress, \(<10^{-6}\) |
| plasma at rest whose stress is at its limit at both plates: slope in \(u\) for the first steps of Newton over \(\alpha p_i/c_s\), the one of a held viscosity (`wall_viscosity`) | \(1+10^{-6}\) |
| stress of a rigid rotation \(\phi=-\omega\psi\) over that without \(W\), two meshes | 0.4 and 0.7 % |
| Coulomb logarithm of the NRL formulary at two states, by hand | 12.03 and 9.68 |
| charge 1 from a uniform source between plates with gradients of all fields, ODE (18), 75 and 225 planes | density in the middle 3.0 % and 0.9 %, largest error 5.8 % and 1.7 % |
| charge 1 from the axis of a torus, \(d_k\) limited by \(L_c=10\) m at 1 keV, \(D=1\) m²/s, slope of the density over the radius, 24 and 48 cells | 1.0003 and 1.0000 of the exact one. With \(d_k\) on \(2\times2\) nodes 1/290 and 1/72 |
| charges with one density behind the inner surface for two potentials there (`charge_drifts`) | the same |
| charge 1 and 2 that stream freely, electrons of the fuel against the same number with up to \(e^2\) from an impurity (`charge_states`) | \(10^{-4}\) |
| a part of the fuel named impurity of its mass and charge, between plates with uneven temperatures and even pressure: share of the fuel, exact constant, 75 and 225 planes (`charge_states`) | \(9\cdot10^{-4}\), \(1.1\cdot10^{-4}\). Without the pressure of \(\nabla T_i\) the test fails |
| ions born at rest in a fuel with the speed \(\alpha x\) between two plates, exact density with inertia twice that without, 75 and 225 planes (`charge_states`) | 2.4 and 0.8 % |
| speeds of two charges in a field and their whole momentum, without and with friction on each other at the known rate (`charge_states`) | 4·10⁻⁴, 2·10⁻⁴ |
| fast ionisation and recombination, ratio of the charges | \(2\cdot10^{-5}\) |
| momentum that ions of charge 1 carry out of each node between plates in a field that drives them at 78 times the speed of the fuel, exact \(m_zu\) per ion made (`charge_states`) | \(10^{-12}\) |
| the same with the speed of the fuel in E x B, diffusion and losses at the side (`charge_drifts`) | \(10^{-6}\) |
| power into the plates from a flow out of balance, with an impurity of uneven mass and its force, over the power given (`mixture`) | \(10^{-13}\) |
| charges that E x B carries through a plasma of 8 cells with a loss of 3 % per cell, 12 directions of the flow (`charge_drifts`) | all found, balance \(10^{-7}\) |
| drifts of charge 1 with the mass of the fuel against those of the fuel, 16 and 32 cells (`charge_drifts`) | 0.033 and 0.002 % |
| \(\kappa_e\) and \(\sigma_\parallel\) for \(Z=2\dots4\) against the coefficients of Braginskii (`mixture`) | 2.0 and 1.4 % |
| a fifth of the fuel named impurity of its own mass and charge, all balances without drifts, electrons and current with drifts | \(10^{-13}\) |
| flow and force in a plasma at rest with uneven shares of an impurity and constant pressure | \(2\cdot10^{-13}\) |
| power that given charges take against the formula, Jacobian with an impurity | \(2\cdot10^{-11}\), \(5\cdot10^{-9}\) |
| current and heat of a sheath with 1.3 electrons and 1.1 ions per ion of the fuel against the integral over a Maxwellian | 0.3, 0.2 % |
| mean energy of atoms released and sputtered by a wall, largest energy of what those sputter (`release`) | 0.4, 0.6 %, statistical error 0.7, 1.2 % |
| particles and energy of ions, electrons and atoms, uniform flow | \(10^{-15}\), \(10^{-14}\) |
| sources of particles (22) at every node and the power they take, given numbers | \(2\cdot10^{-11}\) |
| atoms in a sphere that reflects \(0.2+0.6\cos^2\) of them, impacts and energy, exact | 0.2 %, 0.05 %, statistical error 0.3 % |
| power through a ring of 0.2 m between two surfaces out of \(\beta nc_sTS\), temperature at the inner one, closed form, cells of 40 and 20 mm | 4.9 % and 0.4 % |
| ions through the same ring out of \(\alpha nc_sS\), closed form | 2.3 % and 0.3 % |
| E x B through the inner surface for \(\phi\propto\sin\theta\), energy per particle in units of \(T\) | \(10^{-13}\), 1.5 exactly |
| Jacobian with the conditions at both surfaces and drifts | \(2\cdot10^{-8}\) |
| area of the outer surface of TCV-X21, cells of 4 mm, integral along the contour of the flux | 12.09 and 12.06 m² |
| ions that enter a single-null plasma at the inner surface less the atoms kept there and by the wall, fluid atoms | \(10^{-10}\) |
| impacts on a wall that keeps a tenth of all atoms and reflects \(0.2+0.6\cos^2\) of them, exactly 10 | 10.01 |
| atoms that exchange their charge at a rate by energy and temperature in a flow, energy times life, closed form | ratio 1.0003 |
| Jacobian with atoms | \(5\cdot10^{-9}\) |
| atoms between plates, exact solution, 15 and 45 planes | 10.3 % and 1.1 % |
| line of 10 m with recycling and 2 % impurity against the [line model](divertor-detachment.md) | table below |
| neoclassical ions on a circular surface, \(r/R=0.01\) | \(q\), \(G+\iota I\) \(10^{-5}\), trapped fraction 0.03 % from \(1.46\sqrt\epsilon\), \(\chi_i\) 0.9 % below the banana limit |
| ripple in a circular torus, 0.6 and 1.1 m²/s of ripple next to 1 m²/s, against the profile solver | mean \(T_e\) 0.5 %, \(T_i\) 0.3 % |
| 2/1 island, \(\chi_\parallel/\chi_\perp=10^5\) and \(10^7\) | \(4\cdot10^{-4}\) and \(4\cdot10^{-3}\) of the axis value from [cubic finite elements](../benchmarks/island-heat-jorek/README.md), which agree with JOREK, 32 480 nodes, 21 s |
| the same field with a larger island and an absorbing wall | density of [particles](wall-loads.md#fluid-particles-through-an-island) with the same coefficients |

Line with 50 MW/m², 99 % recycling, a radiator \(L=1.2\cdot10^{-34}\,T_e\) W m³ and rounded rates of hydrogen, 45 cells, 3 s. The line model
replaces the atoms by a fit of the losses in front of the target:

| density upstream, 10¹⁹ m⁻³ | 3 | 5 | 8 |
|---|---|---|---|
| \(T_u\) here, line model | 47.3, 48.5 eV | 45.9, 46.6 eV | 45.0, 45.9 eV |
| \(T_t\) | 23.0, 26.1 eV | 6.3, 6.9 eV | 1.5, 1.2 eV |
| power on the target | 0.88, 0.83 | 0.60, 0.58 | 0.16, 0.14 |
| pressure at the target over upstream | 1.05 | 1.03 | 0.40 |

The line ends at a plane of symmetry. Between two equal targets one end detaches alone: 40 and 14 eV at 3·10¹⁹ m⁻³.

Numerical transport across the field, \(T=1.1-r^2\) on circular surfaces with 8 steps around the torus, largest error of \(T\):

| nodes over the minor radius | \(\chi_\parallel/\chi_\perp=10^6\) | \(10^8\) | \(10^{10}\) |
|---|---|---|---|
| 12 | 0.22 | 1.8 | 19 |
| 24 | \(1.7\cdot10^{-4}\) | 0.0065 | 0.21 |
| 36 | \(9\cdot10^{-6}\) | \(3\cdot10^{-4}\) | 0.012 |

$$\frac{\chi_{num}}{\chi_\perp}\sim\frac{\chi_\parallel}{\chi_\perp}\Big(\frac{c\,h^6\,\partial^6\ln T}{s\,|\nabla\ln T|}\Big)^2, \tag{9}$$

with grid spacing \(h\) and step \(s\) along the line. In a plasma \(\kappa^{fs}\) limits \(\chi_\parallel\) to \(v_eL_c\), \(10^8\) m²/s at 1 keV and 10 m, the default on closed lines.

Island of width \(W=0.18\) in the same field against the critical width \(W_c=\sqrt8\,(\chi_\perp/\chi_\parallel)^{1/4}\sqrt{r_sR_0/(s_sn)}\) of
Fitzpatrick (1995), \(r_s\) radius, \(s_s\) shear, \(n\) toroidal mode number. The gradient at the O point is relative to the one without flattening:

| \(W/W_c\) | 0.17 | 0.55 | 0.97 | 1.7 | 3.1 |
|---|---|---|---|---|---|
| gradient | 1.00 | 0.95 | 0.80 | 0.53 | 0.18 |

## Program

`edge_transport --config CASE` takes `&geometry` of [`edge_divertor`](edge-divertor.md), which covers single and double null, limiter,
G-EQDSK files, coils with island divertor and closed vessels. `saddle_*` adds rows of perturbation coils to a tokamak. `&plasma` holds density, heat and coefficients, `&numerics` the grid.

| File | Content |
|---|---|
| `_profiles.csv` | mean on the surface, spread on it, error from \(\chi\), one-dimensional result |
| `_strips.csv`, `_loads.csv` | heat load of the targets and ions that arrive there, mean and largest value around the torus, value per triangle. `_strips.csv` also \(T_e\), \(T_i\) and \(\phi\) at the entrance of the sheath and the current into the plate |
| `_nodes.csv` | solution on the nodes of one field period |
| `_rounds.dat` | state after the last complete round of `atom_rounds`, read with `continue_rounds` on the same mesh |
| `_summary.csv` | stored energy, confinement time, axis, power per surface, balance, radiation, ionisation |
| `_atoms.csv` | density of the atoms of (20) against `atom_markers` particles in the same plasma. With `atom_rounds` the particles are the atoms of the solution, and (20), also in `_nodes.csv`, has no limit of its flux. Ionisation of both, mean energies, molecules and the ions made of them |
| `_carbon.csv` | with `carbon_wall` the electrons, every charge of carbon, its light and the power it takes, per node |
| `_ions.csv`, `_ion_strips.csv` | density of the ions and their flux on the targets against `ion_markers` guiding centres, with and without drifts. They start where the fluid has its sources, with its temperature, and feel its potential and collisions |

The power of a leg reaches the wall along \(5\times5\) lines through the cell of its node, so that the loads add up to the power that leaves the plasma. They resolve the size of a cell, not more.

Single-null tokamak with major radius 1.65 m, 4 MW and \(\chi=1\) m²/s, in 2D:

| | 68 × 110 nodes | 136 × 220 nodes | 1D |
|---|---|---|---|
| \(T_e\) on the axis | 5430 eV | 5443 eV | 5464 eV |
| stored energy | 643 kJ | 649 kJ | |

The table and the next one were computed with \(L_c=10\) m on every line. \(0.3L\) on the open ones raises the largest loads by 1 to 3 % on all three grids and lowers
the energy by up to 0.3 %, because half of the lines next to the separatrix are 40 to 45 m long.

Target load of this case at the given density against the grid. The width is \(\int q\,ds/q_{max}\), on the target and mapped to the midplane:

| cell | 10 mm | 5 mm | 3.4 mm | 5 mm | 5 mm | 3.4 mm |
|---|---|---|---|---|---|---|
| \(\chi\) outside, m²/s | 1 | 1 | 1 | 0.5 | 0.2 | 0.2 |
| largest load inner, outer, MW/m² | 6.4, 10.5 | 7.8, 10.7 | 8.0, 11.1 | 9.7, 13.2 | 12.0, 16.2 | 13.2, 17.8 |
| width of the outer target | 23.9 mm | 23.4 mm | 22.6 mm | 19.1 mm | 15.5 mm | 14.1 mm |
| at the midplane | 8.8 mm | 8.2 mm | 8.6 mm | 6.7 mm | 5.4 mm | 5.3 mm |

The width grows with \(\chi^{0.26}\). The H-mode scaling \(\lambda_q=0.9\,B^{-0.7}q_{cyl}^{1.2}\) mm of ASDEX Upgrade and JET (Eich et al. 2013) gives 2.5 mm here
with \(q_{95}=4\) in place of \(q_{cyl}\). The width above corresponds to \(\lambda_q+1.64\,S\) there, with the spreading \(S\) along the divertor leg.

The same with \(3\cdot10^{22}\) s⁻¹ particles entering at \(\rho=1\) and \(D=1\) m²/s, 8 steps around the torus, 160 s. Errors from 30 % in \(D\) and \(\chi\):

| | 68 × 110 nodes | 136 × 220 nodes | 1D |
|---|---|---|---|
| \(n\) on the axis, 10¹⁹ m⁻³ | 1.29 | 1.25 | 1.56 to 1.69 |
| \(T_e\), \(T_i\) on the axis | 15.1, 15.1 keV | 15.7, 15.8 keV | 11.7 to 12.7 keV |
| stored energy | 441 ± 85 kJ | 454 ± 91 kJ | 458 to 462 kJ |
| inner, outer target | 5.1, 7.0 MW/m² | 5.9, 7.0 MW/m² | |
| power on the wall against input | \(-1\cdot10^{-4}\) | \(1\cdot10^{-4}\) | |

The same plasma and heating with two nulls and with a limiter on the inner wall, 136 × 220 nodes:

| | one null | two nulls | limiter |
|---|---|---|---|
| stored energy in 2D, 1D | 454, 462 kJ | 431, 426 kJ | 396, 393 kJ |
| largest load | 5.9 inner, 7.0 outer MW/m² | 3.3 inner, 5.7 outer MW/m², upper and lower equal to \(10^{-14}\) | 10.1 MW/m² |
| power on inner and outer targets | 44, 55 % | 32, 68 % | 93 % on the limiter |

Potential with \(D_\sigma=1\) m²/s and drifts outside \(\rho=0.9\) in the case with one null, 68 × 110 nodes:

| | without | potential | potential and drifts |
|---|---|---|---|
| largest load inner, outer, MW/m² | 5.1, 7.0 | 4.3, 6.2 | 3.4, 3.9 |
| power on inner and outer targets | 45, 54 % | 45, 55 % | 42, 55 % |
| stored energy | 441 kJ | 437 kJ | 399 kJ |
| mean density inside \(\rho=0.5\), 10¹⁹ m⁻³ | 1.3 | 1.3 | 0.86 |
| power on the wall against input | \(1\cdot10^{-4}\) | \(1\cdot10^{-4}\) | \(2\cdot10^{-3}\) |

\(\phi\) is 160 V on average for \(1.05<\rho<1.2\), 3 to 4 \(T_e/e\). On 136 × 220 nodes the potential alone gives 453 kJ, 5.5 and
6.1 MW/m². The loss of density through the edge by drifts has not been compared between grids.

Both signs of the field at 40 % of the drifts, 68 × 110 nodes, where the magnetic drift of the ions points up for \(B_\varphi>0\):

| | \(B_\varphi>0\) | \(B_\varphi<0\) |
|---|---|---|
| density above over below the axis plane, \(0.9<\rho<1\) | 0.95 | 1.10 |
| \(T_i\) above over below there | 1.10 | 0.88 |
| Mach number at the outer, inner midplane, \(1<\rho<1.05\) | -0.15, 0.40 | -0.05, 0.29 |
| power on the inner, outer target | 1.722, 2.213 MW | 1.724, 2.211 MW |
| largest load inner, outer | 3.79, 5.15 MW/m² | 3.73, 5.12 MW/m² |
| stored energy | 418 kJ | 404 kJ |

The asymmetry between above and below changes sign with the field, that between the targets does not: it changes by 0.1 % of the power. The targets are
hot, \(T_e\) 60 to 80 eV, and conduction along the lines sets their shares. Neutrals, radiation and the flow of E x B through the sheath are not in the model.
At more than 55 % of the drifts and \(B_\varphi<0\) the iteration fails, \(T_i\) falls to a few eV in single cells above the midplane next to the separatrix.

Carbon in this tokamak without the potential, ionised at \(\rho=1.02\), ADAS rates of 1996. The shares are ions into each surface:

| | 44 × 72 nodes | 68 × 110 nodes | 96 × 156 nodes | 136 × 220 nodes |
|---|---|---|---|---|
| content inside \(\rho=1\) over the source | 17.5 ms | 18.2 ms | 15.5 ms | 15.1 ms |
| the same with \(d_k\) on \(2\times2\) nodes | 3.5 ms | 5.8 ms | | 10.2 ms |
| inner target, outer target, vessel, side | 0.18, 0.26, 0.04, 0.52 | 0.19, 0.33, 0.03, 0.45 | 0.17, 0.38, 0.01, 0.45 | 0.18, 0.40, 0.01, 0.41 |
| radiation at \(10^{20}\) s⁻¹ | 17.2 kW | 16.7 kW | 16.5 kW | 16.3 kW |

With `impurity_radiates` the plasma on 44 × 72 nodes takes up the 17.2 kW in three rounds, which change it by 1.1 % and then by less than \(10^{-4}\).

The content changes by 3 % between the last two grids. With \(d_k\) on the positive weights the numerical diffusivity \(d_kh^2/(8s^2)\) exceeded \(D\) and mixed the
closed lines next to the separatrix with the open ones.

With 12 steps instead of 8 the energy is 437 kJ, the targets take 4.7 and 6.1 MW/m² and the balance is off by 1 %, from flow energy
changed by the interpolation. The axis is hotter than in 1D because the density is lower at the same edge source.

W7-X standard configuration with model plates at the islands, 5 MW, density \(7\cdot10^{19}\) m⁻³, \(\chi_e=\chi_i=1\) m²/s inside and 3 and 1 m²/s
outside, 8 planes per period with 64 × 96 nodes, 9 min on 8 cores:

| | 3D | 1D |
|---|---|---|
| \(T_e\), \(T_i\) on the axis | 1128, 1048 eV | 1127, 1046 eV |
| \(T_e\) at \(\rho=1.03\), mean and spread on the surface | 59 ± 6 eV | 45 eV |
| confinement time | 77 ms | 76 ms |

Load of the plates against the number of nodes in \(R\), largest mean over discs of radius 3, 5 and 8 cm, in MW/m²:

| nodes | 48 | 64 | 80 | 96 | 112 |
|---|---|---|---|---|---|
| 3 cm | 4.6 | 3.1 | 2.6 | 2.6 | 2.4 |
| 5 cm | 2.9 | 2.4 | 2.0 | 1.9 | 1.9 |
| 8 cm | 1.6 | 2.1 | 1.9 | 1.7 | 1.6 |
| area with half of the power | 0.67 m² | 1.02 m² | 1.18 m² | 1.24 m² | 1.34 m² |

Single triangles, finer than a cell, reach 3.3 to 3.6 MW/m² from 80 nodes on.

The same with flow and density from \(7\cdot10^{22}\) s⁻¹ particles at the edge, \(D=0.5\) and 1 m²/s, 48 × 72 nodes, 27 min on 24 cores, with a mesh that ends at 10 %
instead of 3 % of \(u\) at \(\rho=1\):

| | 3D | 1D |
|---|---|---|
| \(n\) on the axis, 10¹⁹ m⁻³ | 1.92 | 1.43 |
| \(T_e\), \(T_i\) on the axis | 3.17, 2.41 keV | 4.43, 3.17 keV |
| stored energy | 251 kJ | 258 kJ |
| disc of 5 cm radius | 2.0 MW/m² | |
| power on the wall against input | \(8\cdot10^{-3}\) | |

The coldest cell of the solution has 7 eV. The cells near 1 eV at the outer end of the mesh, at which this case failed before, belong to the way there.

`ripple` with \(\epsilon_{eff}^{3/2}=8\cdot10^{-4}\), \(b_{10}=0.7\) and \(\chi=1\) m²/s adds at most 0.05 m²/s to \(\chi_i\) at 1 keV and
\(7\cdot10^{19}\) m⁻³ and lowers the energy of 401 kJ by 0.6 % on 64 × 96 nodes.

Largest load over the heating power against EMC3-EIRENE (Sharma et al. 2006, Fig. 4 and text) for the standard configuration:

| | here | EMC3-EIRENE |
|---|---|---|
| largest load per MW | 0.39 m⁻² (disc of 5 cm), 0.7 m⁻² (triangle) | 0.61 m⁻² (one element of the plate) |
| power, \(D\), \(\chi_e\), \(\chi_i\) | 5 MW, given \(n\), 3, 1 m²/s | 10 MW, 1, 3, 3 m²/s |
| field, plates | vacuum, model plates at the islands | \(\beta=4\) %, plates of W7-X |

The published value lies between the two means. Field, plates and recycling differ, so that only the size is tested, not the pattern.

The error of 30 % in \(\chi\) gives ± 236 eV and ± 15 ms. An error of 30 % in \(\chi\) moves \(T_e\) on the axis by 23 %.

STAR_Lite design A, a quasi-axisymmetric stellarator with X points, coils and vessel of [its public files](edge-divertor.md), 500 W, density
\(4\cdot10^{17}\) m⁻³ on the axis, \(\chi=10\) m²/s, about \(T_e/16eB\) at 87 mT:

| | 52 × 60 nodes | 72 × 84 | 96 × 112 |
|---|---|---|---|
| \(T_e\) on the axis | 40.6 eV | 41.0 eV | 43.5 ± 9.8 eV |
| \(T_i\) on the axis | 22.3 eV | 18.9 eV | 18.8 ± 4.4 eV |
| stored energy | 0.285 J | 0.262 J | 0.268 ± 0.042 J |
| power along lines, across the field | 68, 32 % | 53, 47 % | 49, 51 % |

A result of one toroidal angle stands for all of them only inside. The deviation of \(T_e\) and \(T_i\) from their mean over the toroidal angle
at the same \(\rho\) and poloidal angle around the axis is

| \(\rho\) | 0.5 | 0.95 | 1.05 | 1.35 |
|---|---|---|---|---|
| STAR_Lite | 0.4, 0.8 % | 1.0, 3.5 % | 3.0, 7.9 % | 8.8, 21 % |
| W7-X | 0.4, 0.4 % | 1.3, 1.5 % | 4.7, 7.5 % | |
| tokamak with \(n=3\) coils of 5 kA | 0.1, 0.1 % | 1.0, 0.6 % | 2.5, 1.7 % | |

At \(\chi=3\) m²/s and below Newton does not converge in STAR_Lite.

## Strike pattern of STAR_Lite against EMC3-Lite

Harrer et al. (2026) solve the linear equation \(K\nabla_\parallel^2T+\nabla_\perp^2T=0\) with \(K=4\cdot10^7\), 30 kW and the sheath flux
\(\gamma nc_sT\) at 10 eV. `conduction_ratio` selects the same equation here. \(\gamma=7\) is an assumption, the paper gives no value. Toroidal
range of the load on the vessel in the first half period, here above 10 % of the largest load of the leg, there read by eye from Fig. 7(b):

| Leg | 64 × 76 nodes | 96 × 112 nodes | Harrer et al. | share of the power |
|---|---|---|---|---|
| upper outboard | 0 to 38° | 2 to 42° | 0 to 38° | 50 % |
| upper inboard | 14 to 32° | 12 to 32°, 62 to 68° | 18 to 30°, 62 to 68° | 22 % |
| lower outboard | 40 to 46°, 58 to 74° | 44 to 46°, 60 to 74° | 48 to 57°, 62 to 68° | 24 % |
| lower inboard | 70 to 76° | 70 to 76° | 62 to 80° | 3 % |

The largest load of a vessel triangle is 1.6 MW/m², the colour scale of the figure ends at 1 MW/m². The lower legs differ. The outboard one takes
almost no load between 46° and 57°, the inboard one covers a third of the range.

## Measured target load of TCV

TCV-X21 (Oliveira et al. 2021, open data) is an L-mode at 0.93 T measured in both directions of the field. The case takes the settings of the published SOLPS-ITER calibration with kinetic atoms and carbon
([arXiv:2609.27435](https://arxiv.org/abs/2609.27435)): \(D\), \(\chi_e\), \(\chi_i\), viscosity, power to each species, recycling, pump, secondary electrons, current across the field and the harmonic form of all limits. MILCA fits none of them.
The density at the outer midplane is the measured one. The deviation counts all probes and Thomson scattering:

$$d=\Big\langle\Big(\frac{\text{calculated}-\text{measured}}{\text{error}}\Big)^2\Big\rangle^{1/2}.$$

Cases, settings row by row, profiles and \(d\) of MILCA and of other codes are in [plasma-edge](https://github.com/itpplasma/plasma-edge), what the comparison has taught in the [lessons](lessons/edge-transport.md).

## Limits of validity

- The peak load of a tokamak target needs cells of 5 mm, that of the W7-X plates 80 nodes over the radius of a plane.
- A stellarator needs 24 nodes across the narrow section of its surfaces.
- Classical parallel transport needs a mean free path shorter than the line. \(L_c\) reproduces the kinetic heat flux of the electrons within 40 %. For ions \(L_c\), and for both \(\alpha_a\), are not tested against kinetics.
- The cross-field coefficients are inputs. Their error dominates the width of the heat flux.
- The flow is of first order along the field, and (13) adds to \(D\) on open lines. A tokamak with 24 steps around the torus was not converged with weights of \(6\times6\) nodes.
- A trace or a radiator takes energy but no particles and momentum from the plasma. It leaves \(\kappa_0\) and \(\eta\) those of a pure plasma, 8 % too high for \(Z_{eff}=1.25\) in the electrons, and the charge states of (18) do not drift across the field. `carbon_wall` has all of this, with the heat that carbon convects at the flow of the fuel and its magnetic heat flux left out. The fuel carries the whole current across the field. Charge 1 does not recombine to atoms, and collisions between impurities are left out.
- The stress (2a) leaves out the heat flux along the field and its own part in the current.
- The atoms of (20) are a fluid. In TCV, where their mean free path is wider than a divertor leg, they raise the density in the leg by 1.5 against particles (`atom_rounds`). At walls that keep every atom the
  fluid ionises 0.76 of the share of kinetic atoms. Collisions between atoms are missing in both, and molecules unless `molecule_file` is given.

## Sources

- D. S. Oliveira, T. Body et al. (2021), [arXiv:2109.01618](https://arxiv.org/abs/2109.01618), Secs. 3, 4.4 and 5, data [TCV-X21](https://github.com/SPCData/TCV-X21), CC-BY 4.0.
- G. Harrer et al. (2026), STAR_Lite design A, Eqs. (4.2), (4.3), Sec. 4.3 and Fig. 7(b), see [divertor legs](edge-divertor.md#sources).
- T. Eich et al., J. Nucl. Mater. 438, S72 (2013), abstract for the scaling of the power width.
- D. Sharma, Y. Feng, F. Sardei, Nucl. Fusion 46, S127 (2006), [10.1088/0029-5515/46/4/S03](https://doi.org/10.1088/0029-5515/46/4/S03), Sec. 4 and Fig. 4.
- R. Fitzpatrick, Phys. Plasmas 2, 825 (1995), [10.1063/1.871434](https://doi.org/10.1063/1.871434), Eq. (27) as used in [NN2](equilibrium-nonnested-nn2.md).
- ADAS, unresolved coefficients `scd96_c`, `acd96_c`, `plt96_c`, `prb96_c`, [open.adas.ac.uk](https://open.adas.ac.uk/adf11).
- AMJUEL and HYDHEL, data files of EIRENE, [PDF](https://www.eirene.de/Documentation/amjuel.pdf) and [PDF](https://www.eirene.de/Documentation/hydhel.pdf).
- ADAS, hydrogen `scd12_h`, `acd12_h`, `plt12_h`, `prb12_h`, `ccd96_h`, from the same source.
- O. Sauter, C. Angioni, Y. R. Lin-Liu, Phys. Plasmas 6, 2834 (1999), [10.1063/1.873240](https://doi.org/10.1063/1.873240), Eq. (18a).
- Braginskii coefficients: NRL Plasma Formulary (2019), p. 37.
- V. Rozhansky et al., Nucl. Fusion 49, 025007 (2009), [10.1088/0029-5515/49/2/025007](https://doi.org/10.1088/0029-5515/49/2/025007), Eqs. (9), (11), (12) for the stress and the exchange by magnetic drifts, (36) to (41) for few collisions.
