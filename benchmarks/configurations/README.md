# Public equilibria and coil sets

`fetch.py` downloads the files of `manifest.json` into `data/`, which git
ignores, and checks size and checksum. The files keep their upstream licence.
[docs/public-configurations.md](../../docs/public-configurations.md) lists
configurations and sources.

```sh
benchmarks/configurations/fetch.py --list      # cases, sizes, licences
benchmarks/configurations/fetch.py hsx w7x     # named cases
```

`--dest DIR` or `MILCA_CONFIGURATIONS` selects another directory. Files above
1 GB are fetched only by name.
