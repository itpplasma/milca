# Alfven eigenmodes and structure-preserving kinetic-MHD (P1h)

Roadmap item P1h extends MILCA's shared 3D equilibrium, ideal-MHD stability
(P1e) and drift-kinetic resonant-transport (P1a) infrastructure to 3D Alfvén
eigenmodes, linear kinetic drive/damping and nonlinear wave-particle saturation
on a single structure-preserving FEEC and guiding-centre foundation.

The goal is an open stellarator benchmark of Alfvén eigenmodes driven by
energetic particles, built like the ITPA-EP TAE benchmark for tokamaks [51]:
published equilibria (Landreman-Paul QA, then W7-X), a prescribed fast-ion
distribution, published inputs and open-source comparators. Stages A1 to A4
each supply one column of that comparison, and each starts once the P1e and
P1b gates of its equilibrium have passed.

## Unified action-angle connection to NTV

In action-angle variables \((J,\theta)\) of the unperturbed guiding-centre
Hamiltonian \(H_0(J)\), any electromagnetic perturbation takes the form

\[
H_1(J,\theta,t) = \sum_m H_m(J)\,e^{i(m\cdot\theta - \omega t)},
\qquad
m_2 \omega_b(J) + n \Omega_{\mathrm{tor}}(J) = \omega.
\]

- At \(\omega = 0\), this operator is resonant 3D neoclassical toroidal
  viscosity (NTV) and error-field torque, with zero net energy exchange
  (\(dE/dp_\varphi = \omega/n = 0\)).
- At \(\omega = \omega_A \neq 0\), the same resonance integral yields the
  perturbed kinetic energy \(\delta W_k(\omega)\), linear Alfvén-eigenmode
  drive and Landau damping, with energy-momentum lock
  \(dE/dp_\varphi = \omega_A/n\).
- Near resonance, both share the pitch-layer broadening operator
  \(i\,\Omega_{\mathrm{res}}(\eta)\,g - \nu\,g'' = S\), linking collisional
  Dupree broadening and nonlinear wave-trapping width
  \(\delta\eta_{\mathrm{NL}} = 2\sqrt{|H_m|/|m\cdot\Omega'|}\).

Extracting \((\omega_b,\Omega_{\mathrm{tor}},H_m)\) directly from MILCA's 3D
guiding-centre orbits generalizes single-well axisymmetric action-angle methods
(NEO-RT) to general multi-well 3D stellarator equilibria, including helically
trapped particle resonances.

## Three-way internal verification benchmark

Every linear and nonlinear kinetic-MHD claim in P1h is checked across three
independent numerical methods sharing the same equilibrium, FortSym kernels
and background distribution \(f_0\):

1. **Method A (zero-noise action-angle / continuum):** deterministic
   \(\delta W_k(\omega)\), growth rate \(\gamma\) and quasilinear diffusion
   from the 3D orbit-spectrum harmonic solver or MILCA \(hp\) drift-kinetic
   discretization.
2. **Method B (prescribed-mode Monte Carlo / symplectic pusher):** an
   independent guiding-centre ensemble pushed in fixed eigenmode fields
   \((\omega_A,\delta\phi,\delta A_\parallel)\). In the small-amplitude limit,
   \(\gamma = -\langle\dot E\rangle/(2 E_{\mathrm{wave}})\) must converge as
   \(1/\sqrt{N_p}\) to Method A. At finite amplitude, Method B measures exact
   wave-particle trapping, resonance overlap and fast-ion loss without field
   feedback.
3. **Method C (self-consistent 3D structure-preserving FEEC / \(\delta f\) PIC hybrid):**
   variational pullback electromagnetic \(\delta f\) PIC [45,46,47,48,49] or
   FEEC MHD-kinetic hybrid [50] on MILCA's curved 3D FortFEM mesh (avoiding
   flux-coordinate axis singularities). Its linear phase must agree with both
   Methods A and B and published benchmarks [51]. Its nonlinear phase is
   checked by replaying C's saved field trace \((\delta\phi(t),\delta A_\parallel(t))\)
   through Method B to separate PIC weight noise, pullback error and charge
   deposition defects from physical saturation.

## P1h stages

| Stage | Content | Exit gate | Needs |
|---|---|---|---|
| A1 | 3D shear-Alfven continua ([continuum](alfven.md)) and gap eigenmodes via shift-invert on MILCA's linearised ideal-MHD operator | analytic cylinder and circular-tokamak continua and TAE gap, the omega -> 0 limit against TERPSICHORE [R1] and AGNI [R10], continua and gap modes against STELLGAP [52,R7] and FAX [R8] on the Landreman-Paul QA and W7-X equilibria | S1, S3 |
| A2 | 3D orbit-spectrum harmonic extractor and pitch-layer kernel for \(\omega = 0\) and \(\omega = \omega_A\) | \(\omega = 0\) matches NEO-RT NTV torque and superbanana plateau in axisymmetry and the near-quasisymmetric limit [53], \(\omega = \omega_A\) reproduces the published ITPA-EP TAE \(\delta W_k\), \(\omega_r\) and \(\gamma\) [51] | A1, P1a |
| A3 | Prescribed-mode Monte Carlo / symplectic guiding-centre energy-exchange and loss harness (Method B) | linear \(\gamma\) at \(\delta B/B \ll 10^{-5}\) converges at \(1/\sqrt{N_p}\) to A2, at \(\delta B/B \sim 10^{-4}\) to \(10^{-3}\) the resonance width \(\delta\eta_{\mathrm{NL}}\), Chirikov overlap and wall losses checked against SIMPLE and ASCOT5 | A1, A2 |
| A4 | Self-consistent 3D structure-preserving FEEC / pullback \(\delta f\) PIC hybrid (Method C) | linear phase matches A2, A3 and [51], nonlinear saturation checked by field-trace replay in A3 and against JOREK3D [54,R9] | A2, A3 |
