# Manufactured free-boundary benchmark

A free-boundary problem for 3-D MHD equilibrium codes whose answer, the
plasma boundary Gamma, is known by construction. The external field is
computed from a fixed-boundary equilibrium by the virtual-casing principle
and represented by sources outside Gamma, so no free-boundary reference code
enters. Every step is checked by an independent route.

Status (2026-12-08, VMEC++ of [itpplasma/vmecpp](https://github.com/itpplasma/vmecpp)
at 68078b8f): in the CTH-like case free-boundary VMEC++ returns Gamma to
39 um (3e-4 of the minor radius) at the finest resolution, from both
starts. The precise-QA case fails: its external field is not represented to better than 2.5e-3 on
Gamma, and free-boundary VMEC++ settles 9 mm away from Gamma. The
fixed-boundary ladders do not reach the 1e-6 target for B on Gamma.

## Construction

1. Fixed-boundary equilibrium with boundary Gamma, pressure p(s), toroidal
   current profile and toroidal flux Phi_edge (VMEC++, `lfreeb = false`) on
   a resolution ladder in (mpol, ntor, ns).
2. Total field B on Gamma from the finest level.
3. External field B_ext inside the plasma volume V from B on Gamma alone.
4. B_ext as a linked-current term plus point sources on Gamma scaled by k
   about the magnetic axis, fitted by least squares.
5. This field on a cylindrical grid as a VMEC mgrid file.
6. Free-boundary VMEC++ with this mgrid and the same p, current and
   Phi_edge must return Gamma.

Gamma solves the free-boundary problem for B_ext exactly: outside V the
vacuum field is B_v = B_ext + B_p, B_p the field of the plasma currents.
Without surface current both are continuous across Gamma, so B_v = B there,
n . B_v = 0, and with p(1) = 0 the pressure balance |B_v|^2 = |B|^2 holds.
Net toroidal current and Phi_edge agree by input.

## Configurations

| case | boundary | profiles | source |
|---|---|---|---|
| `qa` | precise QA of Landreman and Paul, PRL 128, 035001 (2022), boundary m, abs(n) <= 5, nfp 2 | p = 1e4 Pa (1 - s)^2 (beta 0.85 %), zero net current, Phi_edge 0.0839 Wb | `examples/data/input.LandremanPaul2021_QA_lowres` of [itpplasma/vmex](https://github.com/itpplasma/vmex) at de51954c (MIT) |
| `cth` | CTH-like, nfp 5 | as in the VMEC++ JSON given (beta 0.2 %, zero current) | private input, results stay outside the repository |

`cases.py` builds the VMEC++ inputs; `MFB_QA_PRES` overrides the qa
pressure scale (used for the zero-pressure check below).

## Equations

Notation: V the plasma volume, n the outward unit normal of Gamma, x' a
point of Gamma, r = x - x', dS' the area element, G = 1/(4 pi |r|).

A field F with curl F = 0 and div F = 0 in V equals, inside V, the field of
the surface current -n x F/mu0 and the surface charge -n . F on Gamma (F
jumps from F to 0 across Gamma). Biot-Savart and Coulomb give

    (1)  K[F](x) := -(1/4 pi) oint [ (n' x F') x r + (n' . F') r ] / |r|^3 dS'
                  = F(x) for x in V,   0 for x outside V.

For F curl- and divergence-free outside V and decaying, the same argument
with the exterior normal -n gives

    (2)  K[F](x) = 0 for x in V,   -F(x) for x outside V.

Split B = B_ext + B_p. K is linear, (1) holds for B_ext, (2) for B_p:

    (3)  K[B](x) = B_ext(x)  for x in V,
    (4)  K[B](x) = -B_p(x)   for x outside V,

and with n . B = 0 on Gamma (virtual casing)

    (5)  B_ext(x) = -(1/4 pi) oint (n' x B') x (x - x') / |x - x'|^3 dS',   x in V.

`mfb.virtual_casing` evaluates (5), and (1) with `normal=True`, by the
trapezoidal rule on a uniform (theta, phi) grid of the full torus, which
converges exponentially for targets off Gamma.

B on Gamma, with VMEC angles (theta, phi), x = (R cos phi, R sin phi, Z):

    (6)  B = B^theta dx/dtheta + B^phi dx/dphi,
    (7)  sqrt(g) B^theta = Phi' (iota - d lambda/d phi),
         sqrt(g) B^phi   = Phi' (1 + d lambda/d theta),
         sqrt(g) = R (R_theta Z_s - R_s Z_theta),   Phi' = signgs (dPhi/ds)/(2 pi).

R_s, Z_s at s = 1 are one-sided third-order differences of the full-mesh
R, Z, lambda is extrapolated from the half mesh by
f(1) = (15 f_{ns-1/2} - 10 f_{ns-3/2} + 3 f_{ns-5/2})/8. Only the main
spectrum enters; VMEC's Nyquist B^theta, B^phi (same extrapolation) serve as
a check. B . n = 0 holds by (6).

In the source-free toroidal region around Gamma, B_ext is curl-free with
circulation mu0 I around the torus and none around the tube. Hence

    (8)  B_ext(x) = mu0 I/(2 pi R) e_phi + sum_k q_k (x - y_k)/|x - y_k|^3,
    (9)  I = (1/mu0) oint_axis B_ext . dl.

The monopoles y_k sit on a cell-centred grid on Gamma scaled about the
magnetic axis by k in each phi plane, with all nfp rotations and the
stellarator images (x, y, z) -> (x, -y, -z) of opposite sign, so (8) has
the symmetry of the equilibrium (B_R odd, B_phi and B_Z even). The q_k
solve the least-squares problem on flux surfaces s <= 0.85 (truncated SVD,
relative cutoff 1e-12, unit columns). Check of (9): a toroidal loop on Gamma
bounds a disc that does not cut the plasma, so I = 2 pi bvco(1)/mu0.

## Verification

All errors are max |dB| / max |B| unless marked pointwise.

**Step 1, fixed-boundary ladder** (`fixed_ladder.py`): change of B on Gamma
(96 x 96 points per period) from the previous level; all levels converged
to fsq < 1e-13, output boundary equal to the input to 3e-17.

| level mpol:ntor:ns | qa | cth |
|---|---|---|
| 8:6:101 | | |
| 10:8:201 | 5.3e-4 | 1.6e-4 |
| 12:10:401 (qa), 12:10:201 (cth) | 7.9e-4 | 2.6e-5 |

Not converged to 1e-6. For cth, 12:10 with ns 301 or 401 and 14:12 with
ns 201 stall at fsq 3e-11 to 2e-9. For qa the change does not decrease
with mpol at ns 201 also without pressure (10 -> 12 -> 14: 1.7e-4, 2.0e-4;
p0 = 1e3 Pa: 1.7e-4, 1.9e-4), and between ns 201 and 401 at mpol 12 it is
2.5e-4.

**Step 2, B on Gamma** (`fit_external.py`): max |B . n| / max |B| = 3.7e-16
(qa), 4.3e-16 (cth). B from (7) against VMEC's Nyquist spectra: 5.8e-5
(qa), 3.5e-6 (cth), the size of the half-mesh extrapolation error.

**Step 3, virtual casing** (`vc_test.py`). Surface without symmetry
(major radius 1 m, minor 0.3-0.4 m). (a) external sources: a wire on the z
axis (1 MA, linked), two horizontal rings, a ring linking the tube, a
tilted ring off to the side; (b) internal sources: a ring along the tube
and a small tilted ring. Truth: exact Biot-Savart of 2000-gons (checked on
the axis of a 20000-gon ring against mu0 I R^2/(2 (R^2 + z^2)^1.5):
8e-9). 1632 targets at 0 to 0.75 of the minor radius.

| ntheta x nphi | (a) B_ext reproduced | (b) B_int -> 0 (rel. to max B_int on Gamma) | (a)+(b) -> B_ext |
|---|---|---|---|
| 16 x 32 | 3.0e-1 | 3.9e-1 | 3.5e-1 |
| 32 x 64 | 3.9e-2 | 6.7e-2 | 5.4e-2 |
| 64 x 128 | 9.9e-4 | 1.5e-3 | 1.4e-3 |
| 128 x 256 | 1.5e-6 | 2.2e-6 | 2.0e-6 |
| 256 x 512 | 5.7e-12 | 5.3e-12 | 6.6e-12 |

**Step 4, external field** (`fit_external.py`). Linked current from (9)
and from bvco: qa 5.371008194e6 A against 5.371009633e6 A, cth
-2.282933506e6 A against -2.282934133e6 A, both 2.7e-7 apart.
Quadrature ladder of (5) against the 2048 x 4096-per-period grid, per flux
surface s (the fit uses 1024 x 2048):

| grid per period | case | s = 0.05 | 0.35 | 0.65 | 0.75 | 0.85 | 0.9 | 0.95 |
|---|---|---|---|---|---|---|---|---|
| 256 x 512 | qa | 2e-12 | 1e-10 | 2.9e-5 | 2.5e-3 | 3.2e-2 | 1.8e-1 | 2.9e-1 |
| 512 x 1024 | qa | 2e-12 | 6e-12 | 2.2e-10 | 2.6e-6 | 2.8e-4 | 5.0e-3 | 1.0e-1 |
| 1024 x 2048 | qa | 2e-12 | 6e-12 | 1.2e-11 | 1.6e-11 | 2.3e-7 | 3.6e-5 | 1.0e-2 |
| 256 x 512 | cth | 4e-12 | 3e-11 | 6.1e-5 | 1.0e-3 | 2.2e-2 | 8.8e-2 | 2.1e-1 |
| 512 x 1024 | cth | 5e-12 | 9e-12 | 3.8e-9 | 9.4e-7 | 6.0e-4 | 6.3e-3 | 8.6e-2 |
| 1024 x 2048 | cth | 4e-12 | 2e-11 | 3.4e-11 | 4.8e-11 | 3.6e-7 | 3.8e-5 | 8.3e-3 |

Fit (sources k = 2; qa 64 x 128, cth 64 x 48 per period) against (5) on
points not used in the fit (12 x 12 per surface, full period), and against
an independent fit (k = 2.5, 8 more sources per direction) on Gamma scaled
by c >= 1, where (5) does not apply:

| | qa | cth |
|---|---|---|
| residual on fit points | 1.9e-5 | 3.1e-6 |
| s = 0.05 / 0.35 / 0.65 | 3.4e-6 / 7.8e-6 / 2.1e-5 | 1.4e-7 / 9.0e-7 / 1.8e-6 |
| s = 0.75 / 0.85 / 0.9 | 2.9e-5 / 5.7e-5 / 1.4e-4 | 2.2e-6 / 3.1e-6 / 3.5e-6 |
| s = 0.95 (reference error ~1e-4 to 1e-2) | 6.5e-4 | 7.1e-5 |
| c = 1 (Gamma), fit against fit2 | 2.5e-3 | 4.9e-6 |
| c = 1.1 / 1.25 / 1.5 | 1.5e-1 / 5.4 / 6.8 | 2.1e-4 / 3.5e-2 / 19 |

The two fits agree on Gamma for cth, but neither case has a harmonic
continuation that the two source sets reproduce beyond about 0.1 a outside
Gamma; the target 1e-6 outside Gamma is not met. Closer sources (k = 1.5,
1.3) fitted qa worse (residual 1e-4, 4.5e-4).

**Step 5, mgrid** (`write_mgrid.py`, one coil group, `mgrid_mode` 'S',
extcur 1, 36 planes per period):

| | qa | cth |
|---|---|---|
| grid R x Z | 181 x 181, dR 4.8 mm | 181 x 181, dR 2.4 mm |
| box margin around Gamma | 88 mm | 30 mm |
| nodes within the margin of Gamma outside the source surface | 4700 (min. distance 0) | 0 (min. distance 25.5 mm) |
| read-back (netCDF4 + scipy cubic splines) against the fit, Gamma x 0.9..1.15 | 1.7e-3 | 2.1e-6 |

The box is one rectangle for all planes, so its corners lie outside the
source surface (the qa axis moves by 0.16 m in R); VMEC's four-point
interpolation reaches only nodes near the boundary.

**Step 6, round trip** (`round_trip.py`): free-boundary VMEC++, nzeta 36,
starts from Gamma ('true') and from Gamma with minor radius x 1.05 and
R00 + 5 mm ('pert'); distance of the final boundary from Gamma, point to
curve in both directions on 32 planes per period x 256 points (tool check:
fixed-boundary output against Gamma 6e-13 mm for qa, 4e-13 mm for cth). All runs converged to
fsq < 1e-13.

| level | qa true max / rms [mm] | qa pert | cth true | cth pert |
|---|---|---|---|---|
| 8:6:101 | 2.43 / 0.83 | 2.31 / 0.73 | 0.208 / 0.029 | 0.207 / 0.029 |
| 10:8:201 | 9.35 / 3.55 | 9.31 / 3.53 | 0.046 / 0.0088 | 0.046 / 0.0088 |
| 12:10:201 | 9.23 / 3.42 | 9.41 / 3.50 | 0.039 / 0.0068 | 0.038 / 0.0067 |
| 12:10:401 | 9.20 / 3.39 | 9.38 / 3.48 | | |

qa with the mgrid of the second fit (margin 40 mm): 4.43 / 1.42 mm at
8:6:101 and 10.70 / 4.23 mm at 12:10:201. The qa result depends on the fit
at the 1e-3 level of its uncertainty on Gamma and does not converge to
Gamma; the qa construction is not validated. For cth both starts reach the
same boundary, and its distance from Gamma falls with resolution, from
0.21 mm to 39 um (3e-4 of the minor radius) at the fixed-boundary
resolution 12:10:201. The last step (46 to 39 um) is small, so the floor
of the construction is not resolved.

## Files

| script | step | output under OUT |
|---|---|---|
| `cases.py` | VMEC++ inputs | |
| `fixed_ladder.py` | 1 | `fixed/L*/in.out.h5` |
| `vc_test.py` | 3 | |
| `fit_external.py` | 2, 4 | `boundary.npz`, `fit.npz`, `fit2.npz`, `vc.npz` (cache) |
| `write_mgrid.py` | 5 | `mgrid.nc` |
| `round_trip.py` | 6 | `free/{true,pert}-L*/in.out.h5` |
| `mfb.py` | shared routines | |

`boundary.npz`: Gamma (`xm`, `xn`, `rc`, `zs`; R = sum rc cos(xm theta -
xn phi), Z = sum zs sin(...)), its radial derivative, lambda, iota, Phi'
and the magnetic axis at s = 1. `fit.npz`: I (`current`), all source points
(`pts`) and strengths (`q`) of (8).

## Commands

Python with numpy, scipy, h5py and netCDF4; VMEC++ `vmec_standalone` in
`VMECPP`. Integrals use `MFB_THREADS` threads, VMEC++ runs 8 threads per run
and `MFB_JOBS` runs at a time.

```sh
export OPENBLAS_NUM_THREADS=1 MFB_THREADS=8 MFB_JOBS=2
Q=input.LandremanPaul2021_QA_lowres   # from itpplasma/vmex, see above
python vc_test.py
# qa
python fixed_ladder.py qa $Q OUT/qa 8:6:16,51,101 10:8:16,51,101,201 12:10:16,51,101,201,401
MFB_SRC="64 128" python fit_external.py OUT/qa/fixed/L2/in.out.h5 OUT/qa 2.0 2.5
python write_mgrid.py OUT/qa 36 181 181
python round_trip.py qa $Q OUT/qa/fixed/L2/in.out.h5 OUT/qa \
  8:6:16,51,101 10:8:16,51,101,201 12:10:16,51,101,201 12:10:16,51,101,201,401
# cth
python fixed_ladder.py cth CTH.json OUT/cth 8:6:16,51,101 10:8:16,51,101,201 12:10:16,51,101,201
python fit_external.py OUT/cth/fixed/L2/in.out.h5 OUT/cth 2.0 2.5
python write_mgrid.py OUT/cth 36 181 181 0.03
python round_trip.py cth CTH.json OUT/cth/fixed/L2/in.out.h5 OUT/cth \
  8:6:16,51,101 10:8:16,51,101,201 12:10:16,51,101,201
```

`fit_external.py` takes about 15 min (qa) and 60 min (cth) on 8 threads,
mostly the 2048 x 4096 validation grid.
