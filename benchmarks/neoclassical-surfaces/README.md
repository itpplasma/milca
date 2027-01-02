# Bootstrap current and neoclassical fluxes against SFINCS and NEO-2

`neoclassical_surfaces` ([model](../../docs/bootstrap-current.md#drift-kinetics)) on one surface of published equilibria.
All codes solve the local drift-kinetic equation of electrons and deuterons (2.014 u) with the full linearised collision
operator. Results: [bootstrap current](../../docs/bootstrap-current.md#comparison-with-sfincs-and-neo-2).

| Code | Version | Licence |
| --- | --- | --- |
| [SFINCS](https://github.com/landreman/sfincs) version 3 | 8df54534 | BSD 2-Clause |
| [NEO-2](https://github.com/itpplasma/NEO-2), NEO-2-QL | 81bae31 | MIT |
| [yancc](https://github.com/f0uriest/yancc), on a GPU | ed5871f | MIT |

## Equilibria

The files stay outside the repository.

| Name | File | Source, licence |
| --- | --- | --- |
| `wout_w7x.nc`, W7-X without coil ripple | `tests/test_files/wout_W7-X_without_coil_ripple_beta0p05_d23p4_tm_reference.nc` | [simsopt](https://github.com/hiddenSymmetries/simsopt), MIT |
| `wout_qh.nc`, quasi-helical, beta 5 % | `tests/test_files/wout_20220102-01-053-003_QH_nfp4_aspect6p5_beta0p05_iteratedWithSfincs_reference.nc` | simsopt, MIT |
| `wout_qa.nc`, quasi-axisymmetric, beta 2.5 % | `tests/test_files/wout_beta2.5_QA.nc` | [firm3d](https://github.com/ColumbiaStellaratorTheory/firm3d), MIT |
| `circ.bc`, circular tokamak | `python/tests/circ.bc` | [libneo](https://github.com/itpplasma/libneo), MIT |

## Profiles

Chosen, with \(T_e=T_i=T\), Coulomb logarithm 17 for all pairs and surface s = 0.5. W7-X: potential 0 or 3 kV · s.

| Case | n (m⁻³) | T (keV) |
| --- | --- | --- |
| W7-X | 1e20 (1 - s) | 3 (1 - s) |
| QA | 2.38e20 (1 - s⁵) | 9.45 (1 - s) |
| QH | 2.2e20 (1 - s⁵) | 10 (1 - s) |
| Tokamak | 5e19, d ln n/ds = -1 | 2, d ln T/ds = -2 |

## Stellarators

```sh
python compare.py write w7x 3 35 35 120 w7x35      # case, potential / s in kV, theta, zeta, Legendre, directory
(cd w7x35 && sfincs && neoclassical_surfaces milca.nml)
python compare.py read w7x35                       # SFINCS in SI units, needs h5py
```

A charge and d ln n/drho after the directory add a trace of tungsten:
`python compare.py write w7x 3 15 21 32 w7xw 40 -10`. Two gradients separate its D and V
([results](../../docs/impurity-transport.md#checks)).

SFINCS uses the trajectories of MILCA: electric drift with \(\langle B^2\rangle\), no change of speed or pitch by the electric
field. It reads a VMEC file only under a name that starts with `wout_`.

## Derivatives

`neoclassical_gradient` solves the transposed equation once per output
([equations](../../docs/drift-kinetics.md#derivatives-on-a-surface)). It reads the input of `neoclassical_surfaces` and the
namelist `&gradient`.

```sh
python compare.py write w7x 0 29 29 100 w7x29      # then options%ambipolar = T in milca.nml
(cd w7x29 && neoclassical_gradient milca.nml)
```

| `&gradient` | Meaning | Default |
| --- | --- | --- |
| `m`, `n` | harmonics \(\cos(m\theta-nN\varphi)\) of \(B\), \(N\) field periods, right-handed \((\psi,\theta,\varphi)\) | none |
| `step` | central differences of solved surfaces with this relative change, in addition | 0, none |
| `collisions` | `'full'`, or `'momentum'` for the operator of the moment form | `'full'` |
| `moment` | the moment form in place of `surface_transport` | `F` |
| `errors` | numerical error of every value and derivative from three coarser solutions | `T` |

Units: \(\langle j\cdot B\rangle\) T A/m², \(\Gamma=\langle\Gamma\cdot\nabla\rho\rangle\) m⁻³ s⁻¹,
\(Q=\langle Q\cdot\nabla\rho\rangle\) W/m³, \(d\Phi/d\rho\) V, all at s = 0.5. The derivatives are per T of \(B_{m,n}\), per unit of
\(\iota\) and of the gradients and per T m of \(G\), \(I\).

**W7-X at the ambipolar field**, 43 × 43 points, 100 Legendre polynomials:

| | \(\langle j\cdot B\rangle\) | \(\Gamma_e\) | \(\Gamma_i\) | \(Q_e\) | \(Q_i\) | \(d\Phi/d\rho\) |
|---|---|---|---|---|---|---|
| value | -3.786e+04 | 4.561e+18 | 4.561e+18 | 5.800e+03 | 8.308e+03 | 5.787e+03 |
| \(B_{0,0}\) | -1.370e+04 | -6.369e+18 | -6.369e+18 | -8.151e+03 | -9.587e+03 | 9.057e+02 |
| \(B_{1,0}\) | 6.537e+06 | 1.896e+20 | 1.896e+20 | 2.572e+05 | 8.499e+04 | -6.299e+04 |
| \(B_{0,1}\) | 4.605e+05 | 3.052e+19 | 3.052e+19 | 4.115e+04 | 9.120e+03 | -1.205e+04 |
| \(B_{1,1}\) | -1.230e+06 | -9.874e+19 | -9.874e+19 | -1.313e+05 | -1.228e+05 | 8.593e+03 |
| \(B_{1,-1}\) | -2.304e+06 | -1.606e+20 | -1.606e+20 | -2.113e+05 | -1.598e+05 | 3.072e+04 |
| \(B_{2,1}\) | 2.764e+05 | -9.375e+19 | -9.375e+19 | -1.236e+05 | -8.791e+04 | 1.718e+04 |
| \(\iota\) | -2.186e+05 | -2.918e+18 | -2.918e+18 | -4.016e+03 | 3.613e+03 | 1.968e+03 |
| \(G\) | -1.251e+03 | 3.757e+16 | 3.757e+16 | 2.933e+01 | 4.330e+02 | 2.096e+01 |
| \(I\) | -1.282e+05 | -1.657e+16 | -1.657e+16 | -9.621e+00 | -7.015e+01 | 2.895e+01 |
| \(d\ln n_e/d\rho\) | 1.974e+03 | -2.928e+17 | -2.928e+17 | -3.118e+02 | -2.000e+02 | 8.481e+01 |
| \(d\ln n_i/d\rho\) | 3.743e+03 | -1.503e+17 | -1.503e+17 | -1.282e+02 | 2.965e+02 | -9.308e+02 |
| \(d\ln T_e/d\rho\) | 5.651e+03 | -8.472e+17 | -8.472e+17 | -1.251e+03 | -5.800e+02 | 2.493e+02 |
| \(d\ln T_i/d\rho\) | 4.432e+03 | -1.278e+17 | -1.278e+17 | -1.087e+02 | -1.777e+03 | -7.885e+02 |

From 35 × 35 to 43 × 43 points:

| Change | \(\langle j\cdot B\rangle\) | \(\Gamma_e\) | \(Q_e\) | \(Q_i\) | \(d\Phi/d\rho\) |
|---|---|---|---|---|---|
| value | 0.2 % | 0.1 % | 0.1 % | 1.4 % | 0.5 % |
| harmonics, root mean square | 0.2 % | 0.3 % | 0.2 % | 4.5 % | 4.6 % |
| density and temperature gradients, root mean square | 1.6 % | 0.2 % | 0.1 % | 1.9 % | 0.7 % |
| \(\iota\) | 0.2 % | 0.9 % | 0.7 % | 9 % | 8 % |

The derivatives of \(Q_i\) and \(d\Phi/d\rho\) in the harmonics and in \(\iota\) are therefore not converged to 1 %. Small ones are
worse: that of \(Q_i\) in \(B_{0,1}\) changes by 27 %, that of \(d\Phi/d\rho\) in \(G\) by 47 %. 43 × 43 points need 522 GB of memory.

**QA without electric field**, 31 × 15 points, 100 Legendre polynomials:

| | \(\langle j\cdot B\rangle\) | \(\Gamma_e\) | \(\Gamma_i\) | \(Q_e\) | \(Q_i\) |
|---|---|---|---|---|---|
| value | -2.449e+06 | 4.400e+17 | 9.860e+17 | 1.142e+03 | 2.060e+04 |
| \(B_{0,0}\) | 2.868e+05 | -2.075e+17 | -5.392e+17 | -5.416e+02 | -1.052e+04 |
| \(B_{1,0}\) | 5.847e+06 | -1.127e+18 | -2.752e+18 | -2.903e+03 | -6.579e+04 |
| \(B_{0,1}\) | 7.453e+04 | -3.152e+16 | -1.253e+18 | -1.117e+02 | -4.944e+03 |
| \(B_{1,1}\) | -2.803e+04 | 6.447e+16 | 3.740e+18 | 2.320e+02 | 1.628e+04 |
| \(B_{1,-1}\) | -2.340e+05 | 4.628e+16 | -3.045e+18 | 5.952e+01 | -1.399e+04 |
| \(B_{2,1}\) | -4.946e+04 | 5.528e+16 | 4.580e+18 | 2.206e+02 | 1.512e+04 |
| \(\iota\) | -4.307e+06 | 1.764e+18 | 6.001e+18 | 4.666e+03 | 8.451e+04 |
| \(G\) | -3.130e+04 | 1.259e+16 | 1.438e+16 | 3.279e+01 | 5.021e+02 |
| \(I\) | -3.839e+03 | 6.718e+14 | -1.434e+14 | 1.538e+00 | 4.084e+01 |
| \(d\ln n_e/d\rho\) | 3.637e+05 | -9.042e+16 | -8.949e+16 | -1.491e+02 | -1.510e+02 |
| \(d\ln n_i/d\rho\) | 3.636e+05 | -8.949e+16 | -1.661e+17 | -1.465e+02 | -3.764e+02 |
| \(d\ln T_e/d\rho\) | 4.932e+05 | -6.127e+16 | -5.926e+16 | -2.512e+02 | -9.801e+01 |
| \(d\ln T_i/d\rho\) | 2.555e+05 | -6.529e+16 | -2.481e+17 | -1.049e+02 | -7.101e+03 |

**QH without electric field**, 41 × 21 points, 140 Legendre polynomials:

| | \(\langle j\cdot B\rangle\) | \(\Gamma_e\) | \(\Gamma_i\) | \(Q_e\) | \(Q_i\) |
|---|---|---|---|---|---|
| value | -1.063e+06 | 3.761e+16 | 3.492e+17 | 1.230e+02 | 3.970e+03 |
| \(B_{0,0}\) | 1.059e+05 | -1.793e+16 | -2.139e+17 | -5.952e+01 | -2.100e+03 |
| \(B_{1,0}\) | 1.154e+06 | 8.201e+17 | 8.662e+19 | 3.975e+03 | 3.801e+05 |
| \(B_{0,1}\) | -5.996e+04 | 3.260e+17 | 3.221e+19 | 1.533e+03 | 1.414e+05 |
| \(B_{1,1}\) | 8.309e+05 | -3.728e+16 | -7.844e+17 | -1.467e+02 | -6.483e+03 |
| \(B_{1,-1}\) | 8.047e+03 | -6.069e+17 | -6.305e+19 | -2.924e+03 | -2.859e+05 |
| \(B_{2,1}\) | 6.257e+05 | 7.417e+17 | 7.653e+19 | 3.551e+03 | 3.364e+05 |
| \(\iota\) | -3.613e+05 | 3.194e+16 | 7.588e+17 | 1.080e+02 | 4.940e+03 |
| \(G\) | -1.344e+04 | 9.207e+14 | 1.088e+15 | 2.736e+00 | 6.309e+01 |
| \(I\) | -5.421e+04 | 3.565e+15 | 3.687e+15 | 1.101e+01 | 2.598e+02 |
| \(d\ln n_e/d\rho\) | 2.312e+05 | -1.489e+16 | -1.451e+16 | -1.917e+01 | -2.301e+01 |
| \(d\ln n_i/d\rho\) | 2.311e+05 | -1.451e+16 | -5.261e+16 | -1.786e+01 | -1.530e+02 |
| \(d\ln T_e/d\rho\) | 2.005e+05 | -1.598e+15 | -5.319e+14 | -2.920e+01 | -5.897e-01 |
| \(d\ln T_i/d\rho\) | 1.009e+05 | -6.958e+15 | -1.121e+17 | -8.312e+00 | -1.375e+03 |

Values of the same solutions against SFINCS:

| | \(\langle j\cdot B\rangle\) | \(\Gamma_e\) | \(\Gamma_i\) | \(Q_e\) | \(Q_i\) |
|---|---|---|---|---|---|
| QA, MILCA | -2.449e+06 | 4.4e+17 | 9.86e+17 | 1142 | 2.06e+04 |
| SFINCS | -2.471e+06 | 4.398e+17 | 9.684e+17 | 1140 | 2.06e+04 |
| difference | -0.9 % | +0.1 % | +1.8 % | +0.2 % | +0.0 % |
| QH, MILCA | -1.063e+06 | 3.761e+16 | 3.492e+17 | 123 | 3970 |
| SFINCS | -1.059e+06 | 3.735e+16 | 3.485e+17 | 122.3 | 3960 |
| difference | +0.4 % | +0.7 % | +0.2 % | +0.6 % | +0.3 % |
| W7-X, 3 kV · s, MILCA | -4.532e+04 | 4.311e+18 | 1.078e+19 | 5578 | 1.33e+04 |
| SFINCS | -4.549e+04 | 4.313e+18 | 1.076e+19 | 5581 | 1.333e+04 |
| difference | -0.4 % | -0.1 % | +0.2 % | -0.1 % | -0.2 % |

\(\Gamma_i\) of QA is 1.8 % above SFINCS. 41 × 21 points with 140 polynomials change it by 0.1 %, the derivatives by at most 0.2 %
(root mean square), and 10 × 8 or 24 × 18 in place of 16 × 12 Boozer harmonics change it by less than 1e-5. A part of 0.5 %
comes from \(\lambda\) of the file, whose [radial current](../../docs/stability-flux-coordinates.md#radial-current) MILCA removes and
SFINCS keeps: with \(\lambda\) of the file MILCA gives 9.814e17, 1.3 % above SFINCS. The cause of these 1.3 % is open, so \(\Gamma_i\)
of QA is not verified to 1 %.

Time and memory with 32 threads for all derivatives of a table, transposed solutions included:

| | Points, Legendre | `surface_gradients` | Memory | Moment form, table and derivatives |
| --- | --- | --- | --- | --- |
| QA | 31 × 15, 100 | 170 s | 35 GB | 30 s + 7 s |
| QH | 41 × 21, 140 | 644 s | 161 GB | 213 s + 39 s |
| W7-X, 3 kV · s | 35 × 35, 100 | 1263 s | 231 GB | 381 s + 464 s |
| W7-X, ambipolar | 29 × 29, 100 | 1965 s | 111 GB | |

## GPU

[Method](../../docs/drift-kinetics.md#a-surface-on-the-gpu). A build with `-DMILCA_ENABLE_CUDA=ON` and in the namelist `&neoclassical`:

| `options%gpu%` | Meaning | Default |
| --- | --- | --- |
| `bits` | 32 or 64: precision of the preconditioner on the GPU, 0: CPU | 0 |
| `memory` | memory of the card for its matrices in GB, the rest stays in the memory of the host, 0: what is free | 0 |

```sh
sh gpu.sh 32 w7x 3 35 35 100      # MILCA: bits, case, potential / s in kV or ambipolar, theta, zeta, Legendre
python yancc_surface.py w7x 3 43 43 161 8      # case, potential / s in kV, theta, zeta, pitch angles, speeds
```

**Against the CPU.** Values and derivatives of the three tables above, in total 14 rows of 5 outputs for each equilibrium, agree with those
of the CPU within 1.4e-6 (QA), 4e-7 (QH) and 7e-7 (W7-X, 3 kV · s, 35 × 35 points), which is the last printed digit.

Time of a whole run, with all derivatives. GPU: RTX PRO 6000 Max-Q at 300 W with 24 threads of the host. CPU: one node with two
EPYC 9455, all 96 cores. Both with `options%elements = 6`, 24 nodes per species, and the GPU with the default of 8 Gauss points as well.

| | Points, Legendre | CPU | GPU, 32 bits | Ratio | Memory CPU | GPU, card + host | GPU, 8 speeds |
| --- | --- | --- | --- | --- | --- | --- | --- |
| QA | 31 × 15, 100 | 120 s | 5.8 s | 21 | 35 GB | 16 + 2 GB | 5.1 s |
| QH | 41 × 21, 140 | 367 s | 13.8 s | 27 | 161 GB | 56 + 3 GB | 7.1 s |
| W7-X, 3 kV · s | 35 × 35, 100 | 822 s | 24.2 s | 34 | 231 GB | 78 + 4 GB | 10.4 s |
| W7-X, ambipolar, with the search for the field | 29 × 29, 100 | 1965 s with 32 threads | 275 s | | 111 GB | 60 + 3 GB | 58 s |
| W7-X, 3 kV · s | 43 × 43, 100 | | 359 s | | 522 GB | 81 + 104 GB | 21 s |

The card computes in double precision at a small fraction of its rate in single precision: with `bits = 64` QA takes 28 s and QH 96 s.

With 43 × 43 points and 24 nodes about 70 % of the matrices wait in the memory of the host, and their copies take most of the time. The ratio
is not that of the processors alone: on the GPU the preconditioner is in single precision, stores half as many matrices and
serves all right-hand sides in one pass. The CPU solver does none of this, and it gains only 1.4 to 1.5 from 32 to 96 cores,
since the memory limits it.

**Against other codes.** Fluxes and current of one surface without derivatives, two species. SFINCS with 32 processes on 32 cores, MUMPS
and 8 speed nodes, yancc on the same card with its default solver and residual 1e-6, 8 speed nodes, pitch angles in place of Legendre
polynomials, without its compilation of 240 to 380 s. MILCA: whole program `neoclassical_surfaces` with
`errors = F`, for the error estimate solves three coarser surfaces in addition. Its rows use the default of 8 Gauss points in speed
([method](../../docs/drift-kinetics.md#gauss-points-in-speed)). "24 nodes" is `options%elements = 6`, the former default, and the tables
above use it.

| | Points, Legendre or pitch | Time | Memory | \(\langle j\cdot B\rangle\) | \(\Gamma_e\) | \(\Gamma_i\) | \(Q_e\) | \(Q_i\) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| QA, MILCA | 31 × 15, 60 | 3.8 s | | -2.450e+06 | 4.399e+17 | 9.848e+17 | 1142 | 2.061e+04 |
| MILCA | 31 × 15, 100 | 4.3 s | | -2.450e+06 | 4.399e+17 | 9.849e+17 | 1142 | 2.062e+04 |
| MILCA, 24 nodes | 31 × 15, 100 | 5.7 s | 15 GB | -2.449e+06 | 4.400e+17 | 9.860e+17 | 1142 | 2.060e+04 |
| SFINCS | 31 × 15, 100 | 13.7 s | 11 GB | -2.467e+06 | 4.391e+17 | 9.270e+17 | 1138 | 2.035e+04 |
| SFINCS | 51 × 15, 140 | 46 s | 41 GB | -2.471e+06 | 4.398e+17 | 9.685e+17 | 1140 | 2.060e+04 |
| yancc | 31 × 15, 101 | 4.1 s | 3 GB | -2.596e+06 | 4.512e+17 | 9.5e+16 | 1154 | 1.842e+04 |
| yancc | 51 × 31, 201 | 50 s | 15 GB | -2.470e+06 | 4.406e+17 | 7.369e+17 | 1139 | 1.973e+04 |
| yancc | 61 × 41, 301 | 184 s | 33 GB | -2.460e+06 | 4.400e+17 | 8.221e+17 | 1139 | 2.000e+04 |
| QH, MILCA | 31 × 21, 100 | 2.8 s | | -1.063e+06 | 3.751e+16 | 3.488e+17 | 123.0 | 3971 |
| MILCA | 41 × 21, 140 | 4.5 s | | -1.063e+06 | 3.752e+16 | 3.491e+17 | 123.0 | 3972 |
| MILCA, 24 nodes | 41 × 21, 140 | 9.0 s | 56 GB | -1.063e+06 | 3.761e+16 | 3.492e+17 | 123.0 | 3970 |
| SFINCS | 41 × 21, 140 | 54 s | 52 GB | -1.108e+06 | 3.939e+16 | 3.641e+17 | 127.2 | 4164 |
| SFINCS, table above | 61 × 41, 160 | more than 3.5 h | | -1.059e+06 | 3.735e+16 | 3.485e+17 | 122.3 | 3960 |
| yancc | 41 × 21, 141 | 12 s | 6 GB | -1.079e+06 | 3.767e+16 | 2.102e+17 | 119.8 | 3341 |
| yancc | 61 × 41, 161 | 61 s | 19 GB | -1.059e+06 | 3.672e+16 | 2.566e+17 | 118.7 | 3524 |
| W7-X, 3 kV · s, MILCA | 35 × 35, 100 | 6.3 s | | -4.531e+04 | 4.312e+18 | 1.077e+19 | 5578 | 1.330e+04 |
| MILCA | 43 × 43, 100 | 12.0 s | | -4.515e+04 | 4.310e+18 | 1.058e+19 | 5575 | 1.299e+04 |
| MILCA | 43 × 43, 160 | 18.4 s | | -4.507e+04 | 4.313e+18 | 1.069e+19 | 5580 | 1.317e+04 |
| MILCA, 7 speeds | 51 × 51, 160 | 92 s | | -4.512e+04 | 4.313e+18 | 1.073e+19 | 5580 | 1.324e+04 |
| MILCA, 24 nodes | 35 × 35, 100 | 15.1 s | 78 GB | -4.532e+04 | 4.311e+18 | 1.078e+19 | 5578 | 1.330e+04 |
| MILCA, 24 nodes | 43 × 43, 100 | 200 s | 81 + 92 GB | -4.515e+04 | 4.309e+18 | 1.058e+19 | 5574 | 1.299e+04 |
| SFINCS | 35 × 35, 100 | 27 s | 46 GB | -4.524e+04 | 4.311e+18 | 1.048e+19 | 5579 | 1.294e+04 |
| SFINCS | 43 × 43, 160 | 78 s | 131 GB | -4.549e+04 | 4.313e+18 | 1.076e+19 | 5581 | 1.333e+04 |
| SFINCS, 96 processes | 51 × 51, 160 | 98 s | | -4.513e+04 | 4.313e+18 | 1.074e+19 | 5582 | 1.328e+04 |
| yancc | 35 × 35, 101 | 20 s | 7 GB | -4.199e+04 | 4.158e+18 | 1.185e+19 | 5317 | 1.480e+04 |
| yancc | 43 × 43, 161 | 65 s | 14 GB | -4.384e+04 | 4.245e+18 | 1.113e+19 | 5466 | 1.382e+04 |
| yancc | 59 × 59, 201 | 230 s | 32 GB | -4.479e+04 | 4.288e+18 | 1.086e+19 | 5539 | 1.345e+04 |

SFINCS gains little from more cores: with 96 instead of 32 processes the first rows take 15 s (QA), 53 s (QH), 20 s and 66 s (W7-X).

**At the same error.** The cheapest of the runs tried whose outputs are within 1.5 % of the finest SFINCS solution and that refinement
confirms, \(\Gamma_i\) of QA excepted. Finest: QA 51 × 15, 140; QH 61 × 41, 160; W7-X 51 × 51, 160. MILCA with 8 speeds,
SFINCS with 96 processes on a whole node.

| | MILCA, GPU | Largest deviation | SFINCS | Largest deviation | Ratio |
| --- | --- | --- | --- | --- | --- |
| QA | 31 × 15, 60: 3.8 s | 0.9 %, \(\Gamma_i\) 1.7 % | 51 × 15, 60, 6 speeds: 9.6 s | 0.9 %, \(\Gamma_i\) 1.7 % | 2.5 |
| QH | 31 × 21, 100: 2.8 s | 0.5 % (\(Q_e\)) | 51 × 31, 100: 75 s | 1.1 % (\(Q_i\)) | 27 |
| W7-X, 3 kV · s | 43 × 43, 160: 18.4 s | 0.8 % (\(Q_i\)) | 43 × 43, 100, 6 speeds: 26 s | 1.0 % | 1.4 |

- W7-X needs 43 × 43 points and 160 polynomials: from 35 × 35 points the ion fluxes change by 1.5 to 2.3 %, from 100 to 160
  polynomials by 0.8 to 1.4 %. With 8 speeds the matrices of this case, 70 GB in single precision, fit on the card. With 14 and more
  nodes most of them were copied in every iteration, which took 1007 s. 51 × 51 points exceed the card again.
- \(\Gamma_i\) of QA is the value without agreement to 1 % (above). In SFINCS it depends on the speed grid: 9.845e17, 9.647e17 and
  9.685e17 with 6, 7 and 8 nodes (51 × 15 points, 100 polynomials), 1.0042e18 with 10 nodes (71 × 15). MILCA lies inside of this
  range, and a converged value of SFINCS is missing: 10 and 12 nodes with 51 × 15 points did not finish.
- yancc: \(\Gamma_i\) of QA and QH is still 15 and 26 % off on its finest grids and falls with refinement, in W7-X it is 1 % off.

MONKES is not compared, for its repositories carry no licence. Published is about one minute on one core for the coefficients at one speed
([Escoto et al. 2024](https://doi.org/10.1088/1741-4326/ad3fc9)), without the collision operator that couples the speeds.

**Speed grid.** Change of current and fluxes from one number of Gauss points to the next, and time on the card:

| | 7 to 8 | 8 to 9 | 9 speeds to 24 nodes | 7, 8, 9 speeds | 24 nodes |
| --- | --- | --- | --- | --- | --- |
| QA, 31 × 15, 100 | 0.2 % | 0.1 % | 0.1 % | 4.0, 4.2, 4.4 s | 5.7 s |
| QH, 41 × 21, 140 | 0.2 % | 0.1 % | 0.1 % | 4.1, 4.5, 5.3 s | 9.0 s |
| W7-X, 35 × 35, 100 | 0.1 % | 0.1 % | 0.1 % | 5.7, 6.2, 7.3 s | 15.1 s |

On the CPU, 32 cores of an EPYC 9455, 8 speeds take 15 in place of 26 s (QA), 41 in place of 75 s (QH) and 84 in place of 171 s (W7-X).

## Tokamak

NEO-2-QL: `neo2.in` with `boozer_s = 0.5`, two species with `conl_over_mfp_vec = -kappa`,
\(\kappa=2/l_c\), \(l_c=3T^2/(4\sqrt\pi\,n e^4\cdot17)\) (Gaussian units), `isw_qflux_na = 0`, `lag = leg = legmax = 6` or 8,
`phi_x_max = 5`, `eta_part_trapped = 50` or 70 and `collop_bspline_order = 3` or 4, `neo.in` with `inp_swi = 8`, one MPI
process per species. The flow is

$$
\langle u_a\cdot B\rangle=-\sum_b\big(D^{31}_{ab}A_{1b}+D^{32}_{ab}A_{2b}\big),\qquad
A_1=\frac{d\ln n}{dr}-\frac32\frac{d\ln T}{dr},\quad A_2=\frac{d\ln T}{dr},
$$

with `D31_AX`, `D32_AX` of the output and \(d/dr\) = `av_nabla_stor` \(\cdot\,d/ds\). The printed `ParFlow_AX_spec` contains the
flow of an induced electric field in addition. MILCA: `dk_surface_profile` with `circ.bc`.
