# Boundary error near a rational rotational transform

Recipes for the figures of
[docs/resonant-boundary-certificate.md](../../docs/resonant-boundary-certificate.md).

    build/test_resonant_surface_certificate single.csv
    python benchmarks/resonant-boundary/field_line_toy.py --output several.csv
    python benchmarks/resonant-boundary/displacement_estimate.py --check --nfp 2 \
        --coils biot_savart_opt.json --reference traced.npz --output boundary.npz \
        mpol08.npz mpol12.npz mpol16.npz
    python benchmarks/resonant-boundary/plot.py --single single.csv \
        --several several.csv --boundary boundary.npz

- `field_line_toy.py` needs numpy only and runs in 20 s.
- `displacement_estimate.py` needs simsopt and takes 1 min per boundary on 32 cores.
  Its inputs are not stored here:
  - `biot_savart_opt.json`: `examples/1_Simple/inputs/` of
    [simsopt](https://github.com/hiddenSymmetries/simsopt), commit
    05258a65d5673ae66475fa7eef951bca0e6d123b.
  - `traced.npz`: Fourier fit (`xm`, `xn`, `rc`, `zs`) of the flux surface of
    these coils with toroidal flux 0.0250761 Wb, from field-line tracing.
  - `mpolNN.npz`: boundaries of free-boundary VMEC++ runs with zero current
    and this flux on an mgrid of the same coils, in the same format.
