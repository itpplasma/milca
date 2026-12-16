# Shear-Alfvén continuum (P1h stage A1)

Stage A1 of [P1h](stability.md#alfven-eigenmodes-and-structure-preserving-kinetic-mhd-p1h)
starts with the continuous spectrum of shear Alfvén waves on the flux surfaces
of a 3D equilibrium given in Boozer coordinates `(s, theta, phi_B)`, with `s`
the normalized toroidal flux, `psi' = dpsi_tor/ds` and the geometric Jacobian
`sqrt g = X_s . (X_theta x X_phiB)` of the [Boozer file](../src/equilibrium/boozer_file.f90).

## Model

Ideal MHD at low beta with the slow sound wave decoupled. On one surface the
potential `Phi(theta, phi_B)` makes the field-line bending and the inertia
stationary [1, eq. 5]:

```
int |sqrt g| (|grad s|^2/B^2) ( |B.grad Phi|^2 - mu0 rho omega^2 |Phi|^2 ) dtheta dphi_B = 0,     (1)
B.grad = (psi'/sqrt g) (iota d_theta + d_phi_B).                                                   (2)
```

With `Phi = sum_j x_j exp(i(m_j theta - n_j phi_B))` and `k_j = m_j iota - n_j`,
(1) is the Hermitian generalized eigenproblem

```
A x = mu0 rho omega^2 M x,                                                                         (3)
A_ij = k_i k_j < psi'^2 |grad s|^2/(B^2 |sqrt g|) e_ij >,    M_ij = < |sqrt g| |grad s|^2/B^2 e_ij >,  (4)
e_ij = exp(i((m_j - m_i) theta - (n_j - n_i) phi_B)),                                              (5)
```

with `< >` the average over one field period. Harmonics whose `n` differ by a
non-multiple of the field period do not couple. On a stellarator-symmetric
surface the real cos (`parity = +1`, as in STELLGAP) or sin (`parity = -1`, as
in AE3D) sector replaces (5) by half the sum of the difference and the sum
phase, `A_ij = k_i k_j (C_b(d) - p C_b(s))/2`, `M_ij = (C_i(d) + p C_i(s))/2`.

The two weights of (4) are FortSym leaves
([gen_alfven_continuum.f90](../gen/gen_alfven_continuum.f90)). Their Fourier
averages come from a uniform `ntheta x nphi` grid, and the dense problem (3)
is solved per surface by FortNum's `zhegv`, in parallel over surfaces.
`alfven_continuum INPUT` prints `s`, `f = omega/2 pi` and the dominant harmonic
of each branch.

## Verification

| check | case | result |
|---|---|---|
| cylinder limit `omega = |k| v_A/R0` | circular file, `R0/a = 2000` | 15 branches within 1e-3 (CTest `alfven_continuum_cylinder`) |
| parity identity | helical stellarator-symmetric file | complex spectrum on `S` and `-S` equals cos plus sin spectra on `S` to 1e-10 |
| CTOK tokamak [2], `n = 2`, `m = 0..12` | public STELLGAP/AE3D test problem | 99 surfaces: ALFVEX [R8] within 9.3e-6 (mean 1.4e-6), STELLGAP [R7] within 0.78 % (mean 0.50 %), the same as ALFVEX against STELLGAP |
| Landreman-Paul QA [3], VMEC++ `ns = 201` | 43 harmonics of the odd family, cos sector | 200 surfaces: ALFVEX within 4.5e-5 (mean 8e-7), STELLGAP within 0.30 % (mean 0.23 %), the same as ALFVEX against STELLGAP |
| W7-X, VMEC++ example deck, beta 4 % | 43 harmonics of the `n = 1` family, cos sector | 98 surfaces: ALFVEX within 2.2e-4 (mean 6.8e-6), STELLGAP within 0.20 % (mean 0.18 %), the same as ALFVEX against STELLGAP |

STELLGAP evaluates the metric on full-grid surfaces by averaging the
neighbouring half surfaces and labels surface `k` as `k/(ns - 1)`. Its
remaining offset of 0.2 to 0.8 % is shared by MILCA and ALFVEX and is not yet
attributed. booz_xform leaves modes above `m = 12` at its noise floor near the
axis, so the Boozer reader divides each mode only by the power of `s`
its data show there (`data_power`), which keeps the radial derivative of
these modes free of amplified noise.

The equilibria, the STELLGAP runs and the comparison scripts are kept outside
this repository. STELLGAP was built from ORNL-Fusion/Stellgap
9be3aa959bb36bd8c47e8598b6ed283e57a45336 with LIBSTELL of STELLOPT
c761def7d7ba6038840a77da6d4c18a503686778 and reproduces the published CTOK
answer to 1.2e-7. ALFVEX ran at uwplasma/fax cb7f1dabe7 (2.1.0), VMEC++ and
booz_xform as PyPI packages, the conversion to `.bc` with libneo's
`booz_xform_to_bc`.

## Next

Gap modes of the global operator by shift-invert inside the gaps found here,
against AE3D on CTOK [2] and the precise QA of Knyazev et al. [4].

## Sources

1. D. A. Spong, R. Sanchez and A. Weller, Phys. Plasmas 10, 3217 (2003),
   doi:10.1063/1.1590316.
2. STELLGAP and AE3D CTOK test problems, ORNL-Fusion/Stellgap (MIT),
   https://github.com/ORNL-Fusion/Stellgap.
3. M. Landreman and E. Paul, Phys. Rev. Lett. 128, 035001 (2022),
   doi:10.1103/PhysRevLett.128.035001, input file from hiddenSymmetries/simsopt
   `tests/test_files/input.LandremanPaul2021_QA` (MIT).
4. Knyazev et al., J. Plasma Phys. (2026), arXiv:2603.03118, data
   doi:10.5281/zenodo.21299908 (CC-BY-4.0).

Comparators [R7] STELLGAP and [R8] FAX, released as ALFVEX since 2.0, as
listed in [stability.md](stability.md#sources).
