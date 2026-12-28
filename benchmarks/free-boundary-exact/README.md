# Exact free-boundary benchmarks

Two free-boundary problems with a known plasma boundary for every VMEC-class
code: the axisymmetric Solov'ev equilibrium (`solovev_exact.py`) and a
stellarator at finite pressure (`virtual_casing.py`). The first tests the free-boundary solve against a known plasma
boundary, axis and field energy.

## Solov'ev case

The plasma is the Solov'ev equilibrium

    psi = alpha (R^2 - r0^2)^2 + beta R^2 Z^2

with constant F inside D = {psi < psi_b}, beta 1.7 % and iota from 0.39 on
the axis to 0.28 at the edge. 64 ring coils outside the mgrid box hold it. Their currents are fitted to the exact external field

    B_ext = B_Solovev - B_plasma,

with B_plasma from the ring Green's function over D (polar quadrature about
each point). The fit reproduces B_pol to about 1e-7 on independent points
inside D and on its boundary. The field is smooth on the grid, so a coarse mgrid (41 x 41)
suffices.

`solovev_exact.py OUT` writes

- `mgrid_solovev_exact.nc` (one coil group, unit current),
- `input.solovev_exact` (VMEC INDATA: the exact iota and pressure as dense
  cubic splines in s, PHIEDGE, an elliptic starting boundary),
- `coils.solovev_exact` (R, Z, I of the rings),
- `reference.json` (volume, wb, betatotal, axis R = r0, iota at axis and edge,
  psi_b).

## Comparison quantities

`compare.py reference.json RESULT.nc [label]` reads a VMEC wout or a MILCA
`nested_equilibrium` result and prints the relative errors of volume, wb,
beta and edge iota, the axis distance from R = r0 and, for a wout, the
largest distance of the s = 1 surface from the exact boundary.

## Stellarator at finite pressure

A fixed-boundary equilibrium with field B becomes an exact free-boundary case
once coils supply the field that B lacks from its own plasma currents. With n
the outward normal of the boundary S and r = x - y, virtual casing gives it
inside S,

    B_ext(x) = -1/(4 pi) int_S [(n x B) x r + (n . B) r]/|r|^3 dA(y).

`virtual_casing.py` fits it by point sources outside S, with their images under
the field periods and stellarator symmetry, and a current on the z axis. It
writes them as `external_sources` of MILCA, and `reference.py mgrid` tabulates
them for VMEC.

The case is HSX with its boundary cut to m <= 5, |n| <= 4, pressure
p = p0 (1 - s)^2 with p0 = 12 kPa (beta 1.0 %), s the normalised toroidal flux,
and no net toroidal current.

- The fit meets the virtual-casing field to 9e-6 at depth 0.05 a, with a the
  minor radius. At zero pressure, where B_ext = B, the same steps give B on the
  boundary to 6e-5.
- The fixed-boundary solutions on 8 and 12 elements differ by 8e-5 at most in B
  on the boundary.
- Precise QA is unsuitable: at beta 1.7 % without net current its iota crosses
  2/5, and the field on the boundary differs by 5 % between 6 and 8 elements.

The results of MILCA and VMEC++ are in [exterior-solvers](../exterior-solvers/README.md#test-f-full-free-boundary),
whose `fb_prep.sbatch` builds the case.

## Commands

```sh
python solovev_exact.py CASE
python virtual_casing.py BOUNDARY_FIELD NFP OUT   # boundary_field.txt of a MILCA export
ladder.sh CASE XVMEC PYTHON MILCA_BUILD THREADS
```

`ladder.sh` runs the speed and accuracy ladders of VMEC2000, VMEC++ (Python
package) and MILCA on the case directory. The VMEC error decreases at first
order in 1/ns.
