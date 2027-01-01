# Fusion rates of fuel mixtures against PROCESS and cfspopcon

Result: [docs/fuel-mixture.md](../../docs/fuel-mixture.md#comparison-with-open-codes).

```sh
ninja -C BUILD benchmark_fuel_mixture
BUILD/benchmark_fuel_mixture > milca.csv
python -I compare.py milca.csv > thermal.csv   # with both codes installed
```

`thermal.csv`: 100 (MILCA/code - 1) for 1e20 m⁻³ fuel ions with 60 % D, 20 % T and 20 % He-3.

| Code | Version | Licence |
|---|---|---|
| PROCESS | `9536f7ae69312a578a9f348b19c0ac8d0b276a21` | MIT |
| cfspopcon | `169f447604e207e0d30839d967bf390d1a66899b` | MIT |
