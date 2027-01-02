# Cyclone case with kinetic electrons and magnetic fluctuations against GX

Results: [docs/gyrokinetics.md](../../docs/gyrokinetics.md#flux-tube-electrons).

`electrons.nml` is the input of `gk_tube_plasma`, `electrons_gx.in` that of [GX](https://bitbucket.org/gyrokinetics/gx) 3865a53 (MIT) with `test/data/gk-cbc/cbc24.eik.out`.
`seeds.sh` runs both codes in a small box with heavier electrons from many initial states. `linear.sh` compares growth rates, frequencies and the zonal potential without the bracket from one initial state.

`test/data/gk-cbc/gx_tiny_box.csv`, the reference of CTest `gk_tube_gx`, comes from GX 3865a53 in single precision with 16 x 16 velocities on an RTX PRO 6000. In two empty folders `l` and `n`:

```sh
export NX=16 NY=10 DAMP=0.01
(cd l; bash linear.sh REPOSITORY GK_TUBE_PLASMA GX PYTHON 0.01 "0.01 0.05" 0.005 4 "16 16")
(cd n; DT=0.005 END=2 MASS=0.01 NUS=0.01,0.05 bash same_state.sh REPOSITORY BUILD_FOLDER GX PYTHON electrons "16 16")
python3 -I tiny_box.py l/g16_16 4.005 n/g16_16 2.005 > gx_tiny_box.csv
```

With GX's default of 0.1 for the damping at the ends one class of chains of this box grows without limit in GX, and `gk_plasma_init` refuses it.

The published reference is the nonlinear case of the GX paper, [arXiv:2209.06731](https://arxiv.org/abs/2209.06731), by N. R. Mandell,
W. Dorland, I. Abel, R. Gaur, P. Kim, M. Martin and T. Qian.

| Setting | MILCA | GX, published |
|---|---|---|
| points in x, y, along the line | 192, 64, 24 | same |
| parallel velocity | 16 Gauss-Hermite nodes | 16 Hermite moments: the same polynomials |
| perpendicular velocity | 4 or 8 Gauss-Laguerre nodes in `mu B_min`, `J0` at the nodes | 4 or 8 Laguerre moments in `mu B(z)`, `J0` by its Laguerre series: other functions |
| box | `y0 = 28.2`, linked by twist and shift | same |
| `a/L_T`, `a/L_n` of both species, `T_i/T_e` | 2.49, 0.8, 1 | same |
| `m_e/m_i` | 2.7e-4 | 1/3670 |
| `beta` | 1e-3, without the change of `B` along the field | 1e-3 with that change: `fbpar` is 1 in GX 3865a53 unless the input sets it, and this input does not. In the comparison from [one initial state](../gk2-cbc-gx/README.md) it makes 0.7 % of the ion heat flux |
| collision frequencies of ions, electrons | 1.65e-4, 0.01, Dougherty operator | same |
| filter along the field | `nu_v_kpar`, `nu_v = 1`, `p_v = 8` | its defaults, power half the number of Hermite moments |
| hyperviscosity | `d_perp = 0.05`, fourth power | same |
| ends of the chains | `damp_ends = 0.1` | its default 0.1 |
| time | RK4, `cfl = 0.9`, to `t = 600` | to `t = 600`, step 0.0012 |
