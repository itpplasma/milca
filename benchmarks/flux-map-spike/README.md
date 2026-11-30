# Flux-map prototypes

Python prototypes behind [docs/flux-map.md](../../docs/flux-map.md): `fluxmap.py` (axisymmetric Solov'ev), `fluxmap3d.py` and `fluxmap3d_diag.py` (Landreman–Paul QA, C0 Lagrange hexahedra).
They need numpy, scipy and jax and are not production code. The solvers are `milca_flux_map` and `milca_flux_map_3d`.
