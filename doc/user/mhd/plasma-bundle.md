---
title: Plasma bundle
---

A plasma bundle is one directory with everything that defines a plasma: equilibrium, coils, walls, profiles, sources, beams, launchers and antennas
([all groups, units and sign conventions](https://github.com/itpplasma/milca/blob/main/docs/plasma-bundle.md)). `milca_bundle` reads it, checks it
and exchanges it with IMAS.

```sh
milca_bundle check examples/bundle/tokamak
milca_bundle import g123456.01000 mine --cocos 1
milca_bundle export mine mine.nc
milca_bundle run mine results
milca_bundle compare results other-results
```

## All models on one plasma

`milca_bundle run mine results` runs every model that the bundle has the input for and writes `results/report.md`: volume, energy, fusion power, heating and current of beams
and waves, ballooning stability, bootstrap current and neutron load, each with its errors. Models that do not apply are listed with what is missing.
The example takes less than a minute on 16 cores.

`milca_bundle compare results other-results` sets two such runs side by side, or a run and the results of
[another code](https://github.com/itpplasma/milca/blob/main/docs/plasma-bundle.md#results). `agree` needs a difference within the errors and errors of at most 1 %. A question mark is an error that nobody
has estimated, not zero.

## From a G-EQDSK file to a bundle

1. `milca_bundle import FILE DIRECTORY --cocos N` copies the equilibrium and writes `bundle.nml`. N is the sign convention of the file. If you do not know
   it, state 1. The message then names the numbers that fit. The file cannot tell the direction of the toroidal angle, odd numbers for counter-clockwise
   seen from above and even ones for clockwise. Ask the author if beams, waves or rotation matter.
2. Add profiles and ions with an editor. The smallest complete addition:

    ```text
    &profiles
      rho = 0 0.25 0.5 0.75 1
      density = 1.0e20 0.98e20 0.9e20 0.7e20 0.3e20
      temperature = 10e3 8e3 5e3 2.5e3 0.2e3
    /
    &ion
      name = 'D' a = 2 z = 1
      density = 1.0e20 0.98e20 0.9e20 0.7e20 0.3e20
      temperature = 9e3 7.5e3 5e3 2.6e3 0.2e3
    /
    ```

3. `milca_bundle check DIRECTORY` says `complete` or what to change.

An IMAS file needs none of this: `milca_bundle import plasma.nc DIRECTORY`, with `--time` if it holds several times.

The [example](https://github.com/itpplasma/milca/tree/main/examples/bundle/tokamak) has every group. It is an exact equilibrium with invented profiles, no real machine.

Messages for a file in keV and one with the wrong sign convention:

```text
milca_bundle: bundle.nml: &profiles: the largest temperature is 21.9000 eV. Temperatures are in eV, not in keV
milca_bundle: bundle.nml: &equilibrium: the flux is given per radian, which cocos = 11 excludes. Use cocos = 1
```
