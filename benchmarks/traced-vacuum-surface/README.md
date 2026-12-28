# Traced vacuum boundary of the CTH-like mgrid case

At zero pressure and zero plasma current the free boundary of a VMEC-class
code is the closed flux surface of the coil field that carries the toroidal
flux `phiedge`. These scripts trace that surface for the CTH-like case
(`mgrid_cth_like.nc`, `coils.cth_like`, `extcur = [4700, 1000]`, `nfp = 5`,
`phiedge = -0.035 Wb`) without any MILCA code. Free-boundary solutions are to
be compared with it at the 0.1 mm level. Four variants (two tighter
tolerances, quintic interpolation, Biot-Savart of the coils without the mgrid)
stay within 0.8 um of it in all 64 planes per period.

## Model

The field is the mgrid sum used by VMEC2000 (`LIBSTELL_minimal/mgrid_mod.f`,
`read_mgrid_nc` and `sum_bfield`):

    (1)  B(R, phi, Z) = sum_g extcur_g b_g(R, phi, Z),

with `b_g = (br_g, bp_g, bz_g)` the cylindrical components of coil group `g`
on `R_i = rmin + i dR`, `Z_j = zmin + j dZ`, `phi_k = 2 pi k / (nfp kp)`
(MAKEGRID `task_mgrid.f`: `delp = fperiod/kp`), stored as `(phi, zee, rad)`.
VMEC applies `extcur` for any `mgrid_mode` and never uses `raw_coil_cur`.
This file has `mgrid_mode = 'R'`: `b_g` is the field of the currents written
in the coils file, and `extcur` multiplies them. Group 1 holds the helical
field coil (HF, file current 96 A) and two outer vertical-field loops (OVF,
-16 A each), group 2 the vertical-field loops (TVF, -36 A four times and
124 A twice). With `extcur` the HF filament thus carries 4700 x 96 A. `(R, phi, Z)` is right-handed with `phi` counter-clockwise seen
from +Z.

A field line obeys

    (2)  dR/dphi = R B_R / B_phi,   dZ/dphi = R B_Z / B_phi.

The surface through `(R_a + r, Z_a)` on `phi = 0`, with `(R_a, Z_a)` the
magnetic axis, bounds the region `S(r)` of that plane, and

    (3)  Phi(r) = int_S(r) B_phi dR dZ,   Phi(r*) = phiedge.

Sign of `phiedge`: VMEC2000 sets `torflux_edge = signgs phiedge / (2 pi)`
(`profil1d.f`) and `B^zeta = (phi' + d lambda/d theta) / sqrt(g)`
(`bcovar.f`), with `sign(sqrt g) = signgs`. Hence `sign(B^phi) = sign(phiedge)`,
and (3) with the signed `phiedge` is VMEC's flux. Here
`B_phi(0.757 m, 0, 0) = -0.658 T` for `extcur > 0`, so `phiedge < 0` is the
consistent sign: the field points clockwise seen from +Z. The run solves (3)
with the signed value.

## Method

* Field (`field.py`): tensor-product B-spline interpolation of (1)
  (`scipy.ndimage`, order 3, order 5 as a variant), periodic in `phi` by one
  wrapped period on each side. Biot-Savart of the coils file is the
  independent truth: straight segments (Hanson-Hirshman form) and
  single-node circular loops by elliptic integrals, both as read by
  LIBSTELL `biotsavart.f` (current of the first node, loop normal +Z).
* Lines (`trace.py`): (2) with `solve_ivp` DOP853, `rtol = atol = 1e-12`
  (`atol` in m).
* Axis: Newton on the one-period map `P(x) - x = 0`, Jacobian by central
  differences (step 10 um). The rotational transform on the axis follows from
  `tr M = 2 cos(2 pi iota / nfp)` of the linearised map `M`.
* Flux: the Poincare points are ordered by the angle `theta` about the axis,
  `rho_b(theta)` is a periodic cubic spline, and

      (4)  Phi = int_0^2pi dtheta int_0^rho_b(theta) B_phi(R_a + rho cos theta, Z_a + rho sin theta) rho drho

  with 1024 angles and 24 Gauss-Legendre radii. Check: the vector potential
  of the mgrid gives `Phi = - oint (A_R dR + A_Z dZ)` counter-clockwise.
  A scan brackets `r*`, Brent's method solves (3) with 300 periods per line.
* Ordering check ("smoothness"): the largest deviation of the points from a
  60-harmonic least-squares series `rho(theta)`. Islands, chaos or points
  not on one star-shaped curve make it large.
* `iota`: weighted Birkhoff average of the poloidal rotation per period,
  times `nfp`, compared between the full and the half line.
* Output: 1000 periods recorded on 64 planes per period
  (`phi_j = 2 pi j / (64 nfp)`, which contains `0, pi/(2 nfp), pi/nfp,
  3 pi/(2 nfp)` as `j = 0, 16, 32, 48`), resampled at 1024 uniform angles
  about the axis per plane.
* Fourier fit (`fourier.py`): least squares of
  `R = sum rbc(n,m) cos(m theta - n nfp phi)`, `Z = sum zbs(n,m) sin(...)`,
  `0 <= m <= M`, `|n| <= N`, on 256 of the resampled points in each of the 64
  planes. `theta` is either the normalised arclength from the point at angle
  0 or the angle about the axis. Error = distance of the raw Poincare points
  from the fitted curves.
* Distance (`surfdist.py A B`): each plane of B is a periodic cubic spline in
  chord length. The distance of each point of A starts at the nearest dense
  sample and is refined by Newton on the spline parameter. The signed value
  is positive for points outside the curve. Both directions are reported.

## Results

### Field and conventions (step 1, `run.sh field`, after `run.sh base`)

| check | result |
|---|---|
| mgrid `b_1` vs Biot-Savart of group 1, file currents | factor 0.999999719, max dB/B 1.4e-5 |
| mgrid `b_2` vs Biot-Savart of group 2 | factor 1.000000000, max dB/B 8.8e-15 |
| loop by elliptic integrals vs inscribed N-gon | 3.6e-6 (N = 1000), 2.2e-7 (N = 4000) |
| stellarator-symmetry defect of the interpolant | 8.4e-7 of B |
| on the surface: cubic interpolant vs Biot-Savart | rms 6.6e-7, max 1.7e-6 of B |
| on the surface: quintic interpolant vs Biot-Savart | rms 4.9e-7, max 8.8e-7 of B |
| halfway to the axis: cubic vs Biot-Savart | rms 5.5e-7, max 1.0e-6 of B |
| on the surface: div B / B of the cubic interpolant | rms 2.3e-5, max 1.0e-4 1/m |
| halfway to the axis: div B / B | rms 9.1e-6, max 3.6e-5 1/m |
| div B / B of Biot-Savart, same estimator (control) | max 6.8e-8 1/m |
| box R 0.60-0.97 m, Z +-0.25 m: mgrid nodes vs Biot-Savart | rms 8.3e-7, max 1.4e-5 of B |
| box: cubic from every second node, at the omitted nodes | rms 2.4e-3, max 5.1e-2 of B |
| box: cubic vs Biot-Savart at cell centres | rms 1.6e-4, max 9.1e-3 of B |

Multiplied by r* = 73 mm, the largest div B / B on the surface is 7.5e-6.
The box reaches close to the helical coil, where the 6 mm grid does not
resolve the field. Div B uses central differences with a 10 um step, whose
floor the Biot-Savart control shows.

### Field-line integration (step 2, `run.sh conv`)

End point after 20 periods from R = 0.80 m, change to the next looser
tolerance:

| tol | 5e-10 | 1e-10 | 5e-11 | 1e-11 | 5e-12 | 1e-12 | 5e-13 |
|---|---|---|---|---|---|---|---|
| change (m) | 4.8e-6 | 6.7e-6 | 1.5e-6 | 1.3e-6 | 4.2e-7 | 1.8e-7 | 2.0e-9 |

The runs use `tol = 1e-12`. The cubic interpolant is only C2 in the field,
and its kinks limit the integration: the axis Newton iteration stalls at a
residual of 1.6e-10 m and the Poincare points scatter by 6e-8 m, while the
quintic interpolant reaches 8e-15 m in 6 Newton steps and Biot-Savart scatters
by 6e-11 m.

### Axis and surface (step 3, `run.sh base`)

| quantity | value |
|---|---|
| axis on phi = 0 | R_a = 0.6998962 m, Z_a = 1.2e-7 m (Biot-Savart: 2e-12 m) |
| axis map residual | 1.6e-10 m, Newton stopped at 20 iterations |
| iota on the axis | 0.14058 |
| r*, start point | 0.0730984011 m, R = 0.7729946 m, Z = Z_a |
| Phi on planes j = 0, 16, 32, 48 | -0.034999986, -0.034999986, -0.034999983, -0.034999986 Wb |
| Phi from the mgrid vector potential | -0.034999974 Wb |
| iota of the surface | 0.1986682 (half line 0.1986682) |
| rotation per period | 0.0397336, 2.7e-4 from 1/25, no p/q with q <= 24 within 1.9e-3 |
| smoothness on planes j = 0, 16, 32, 48 | 6.2e-8 m or less |

The flux error of 1.4e-8 Wb corresponds to a mean normal shift of 2e-8 m
(B_phi about 0.66 T, perimeter 0.92 m on phi = 0).

Scan, 200 periods per line:

| r (mm) | 10 | 30 | 50 | 70 | 75 | 100 |
|---|---|---|---|---|---|---|
| Phi (Wb) | -0.000585 | -0.005553 | -0.015971 | -0.032013 | -0.036898 | -0.066222 |
| iota | 0.1416 | 0.1500 | 0.1671 | 0.1935 | 0.2020 | 0.2640 |

The nearest resonance, iota = 1/5 (one poloidal turn per 25 field periods),
lies 0.7 mm outside r*. A scan from r = 72.5 mm to 75.0 mm in 0.1 mm steps,
1000 periods per line (`run.sh scan`), gives monotonic iota from 0.19798 to
0.20203 (1/5 between 73.8 and 73.9 mm) and smoothness below 9e-8 m on every
line: no island chain at r* and none wider than the 0.1 mm step.

### Files (step 4), in `$O/base/`

* `surface_s1.00.txt`: `# phi angle R Z |B|`, 64 planes per period x 1024
  points, the layout of MILCA's boundary export `out/surface_s1.00.txt`,
  with `angle` the geometric angle about the axis.
* `axis.txt`: `# phi R Z` on the same planes.
* `poincare.npz`: raw points `R, Z` (1000 x 64), planes, axis, `iota`.
* `fourier_arclength.json`, `boundary_vmec_arclength.txt`: M = 32, N = 24
  (VMEC `mpol = 33`, `ntor = 24`), and the same with the geometric angle.
* `run.json`: all numbers above.

Fit error, maximum distance of the raw points from the fit:

| M, N | 5, 4 | 8, 8 | 12, 12 | 16, 16 | 24, 24 | 32, 24 | 40, 24 |
|---|---|---|---|---|---|---|---|
| arclength angle (m) | 2.1e-3 | 5.5e-4 | 9.5e-5 | 2.4e-5 | 1.9e-6 | 2.2e-7 | 1.4e-7 |
| geometric angle (m) | 6.9e-3 | 8.0e-4 | 1.4e-4 | 2.5e-5 | 1.2e-6 | 1.1e-7 | 1.1e-7 |

At M = 32, N = 24 the fit error approaches the scatter of the points (6e-8 m). With the
resolution of the VMEC deck (M = 5, N = 4) and these angles the error is
2.1 mm.

### Distance tool (step 5, `surfdist.py --test`)

| test | 128 points | 1024 points |
|---|---|---|
| parallel curve at +-0.1 mm of an ellipse (a = 0.2 m, b = 0.12 m): max deviation from 0.1 mm | 2.5e-8 m | 6.0e-12 m |
| ellipse (a + d, b + d) vs (a, b), d = 0.1 mm: max distance, exact d | 1.000144e-4 m | 1.000000e-4 m |

### Accuracy of the reference (step 6, `run.sh accuracy`, `run.sh compare`)

Distance between each variant and the base surface over the 64 planes, the
larger of both directions:

| variant | max (m) | rms (m) | r* (m) | iota |
|---|---|---|---|---|
| base: cubic, tol 1e-12, 1000 periods | - | - | 0.0730984011 | 0.1986682 |
| tol 5e-13 | 1.7e-7 | 4.4e-8 | 0.0730983965 | 0.1986683 |
| tol 2.5e-13, 2000 periods, 600 for the root | 2.0e-7 | 4.6e-8 | 0.0730984025 | 0.1986682 |
| quintic interpolant | 2.4e-7 | 7.9e-8 | 0.0730984250 | 0.1986683 |
| Biot-Savart of the coils file, no mgrid | 5.6e-7 | 2.4e-7 | 0.0730984147 | 0.1986688 |

A repeat on another machine (macOS, arm64) gives at most 0.33, 0.50, 0.47 and
0.80 um for the four variants, r* = 0.0730984042 m and the same iota to 1e-7.
Integration, interpolation and the mgrid itself each move the surface by
less than 1 um, a hundredth of the 0.1 mm comparison level.

## Commands

    ./run.sh conv
    ./run.sh base
    ./run.sh field
    ./run.sh scan
    ./run.sh accuracy
    ./run.sh compare
    ./run.sh fourier
    python surfdist.py OTHER/surface_s1.00.txt $O/base/surface_s1.00.txt

`../configurations/fetch.py cth-like` downloads the mgrid and the coils file.
`run.sh` takes their directory `C`, the output directory `O` and the Python
command `PY` (numpy, scipy, netCDF4) from the environment. It uses at most 8 processes.
Run times: base 4 min, accuracy 9 min, scan 3 min, Fourier 10 min.

## Sources

Conventions were read, not copied, from VMEC2000
([itpplasma/VMEC2000](https://github.com/itpplasma/VMEC2000), fork of
hiddenSymmetries/VMEC2000, commit da725724e485, MIT) and MAKEGRID and
LIBSTELL in [PrincetonUniversity/STELLOPT](https://github.com/PrincetonUniversity/STELLOPT)
(commit 5ddec1c89525, MIT).
