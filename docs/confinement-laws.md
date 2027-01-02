# Published confinement laws against measured discharges and other codes

The [catalogue](../doc/user/quantities/confinement.md) holds the laws with their data, regime and definitions. This page
compares them with public rows of tokamaks and with the formulas in PROCESS and cfspopcon.

## Rules, fixed before the comparison

1. Nothing is fitted. Every law has the coefficients of its publication.
2. A law is compared only with rows of its regime, inside the range in the tables, and with its own definition of energy,
   power and elongation.
3. Rows of one discharge count once, with their mean deviation. A device counts from 5 discharges on.
4. A law describes a device if the mean of \(\ln(\tau_{\text{measured}}/\tau_{\text{law}})\) is at most twice the printed
   scatter of the law, or 0.40 where no scatter is printed.
5. A device whose data went into the law is no test. Both groups are listed apart. `laws.csv` names the source of the list
   of devices. Where the publication gives none, every device of its database counts as fitted.
6. The laws in the tables and the enhancement factors that the ITPA database stores with each row must agree to
   0.1 % in 95 % of the rows. The stored factors were calculated by the maintainers of the database.
7. A deviation above 1 % from another code is traced to one of the two with the publication.

## Result

The formulas in the tables are those of their authors: they reproduce the enhancement factors stored in the database in
all rows but one, and every deviation from PROCESS and cfspopcon has a known cause. The laws agree with the devices of
their fits within twice their scatter in most cases. Outside of them IPB98(y,2), ITPA20-IL and
the two-term laws fail for TCV (6 discharges), the two-term law with a conductive pedestal fails for PBX-M, the law of
MAST fails for NSTX, and no law without a fitted factor follows the trend of three cases of W7-X.

### Each law against its source

Every law is checked with a number that its own publication, or one of the same database, prints. The test [`confinement_laws`](../test/test_confinement_laws.f90) does it, with
the rounding of the printed digits as limit. Only some publications print a confinement time for given inputs. The others print the exponents in dimensionless
numbers or the ratio of two laws for a device, which depend on every exponent or on the prefactor.

| Law | Printed number | Printed | MILCA |
|---|---|---|---|
| IPB98(y,2), two terms, Petty 2008, ITPA20, ITPA20-IL, both electrostatic laws, spherical gyro-Bohm, Globus-M2, MAST, I-mode of C-Mod, ISS04, both symbolic regressions | confinement times or factors of devices | [list](../doc/user/quantities/confinement.md) | within the rounding |
| ITER89-P | ITER of 1990 in [Yushmanov 1990](https://arxiv.org/abs/1910.02381), ITER of 1997 in [Kaye 1997](https://doi.org/10.1088/0029-5515/37/9/i10) | 1.95 s, 2.3 s | 1.94, 2.26 |
| L-mode thermal | ITER of 1997, full power and before the transition, Kaye 1997 | 2.2 s, 2.4 s | 2.17, 2.39 |
| Goldston | prefactor in A, W and cm, and equation (8) with the pressure in place of the power, [Goldston 1984](https://www.osti.gov/servlets/purl/5208115) | 6.4e-8, 4.3e2 | 6.43e-8, 4.36e2 |
| ohmic, linear | dashed line for C-Mod in figure 2 of [Rice 2020](https://doi.org/10.1088/1741-4326/abac4b), read | 50 ms | 50.7 ms |
| ohmic, saturated | is ITER89-P there | 1 | 1 |
| I-mode of EAST | fit to the power alone at 2 MW | 60 ms | 57 ms, 8 % for current and density that are not printed |
| errors in all variables | powers of \(\rho_*,\beta,\nu_*\) in equation (17b) of [McDonald 2007](https://doi.org/10.1088/0029-5515/47/3/001) | -2.67, -0.57, -0.14 | -2.67, -0.57, -0.14 |
| NSTX, all, with small ELMs and by components | the same, tables of Kaye 2006 and Buxton 2019 | | within 0.03 |
| NSTX with other geometry | equal to IPB98(y,2) for the reference plasma of [Menard 2019](https://doi.org/10.1098/rsta.2017.0440) | 1 | 0.99 |
| pedestal without type III modes | similarity constraint, from which its author fits | 5 | 5.03 |
| ISS95 | powers of \(\rho_*,\beta,\nu_*\) of \(\tau/\tau_{\text{Bohm}}\), table 6 of Yamada 2005 | -0.71, -0.16, -0.04 | -0.71, -0.16, -0.04 |
| ISS04 with other weights | the same, equation (3) of Dinklage 2007 | -1.22, 0.06, -0.11 | -1.22, 0.06, -0.11 |
| ISS04, version 3 | the same, equation (3) of its paper | -0.90, -0.14, -0.01 | -0.90, -0.14, -0.01 |
| gyro-Bohm law of W7-X | the same, by its derivation | -1, 0, 0 | -1, 0, 0 |
| ISS95 with the prefactor of W7-AS | ratio of ISS04 to it in W7-X and ASDEX Upgrade, from the mean deviations in Stroth 2021 | 1.24, 1.25 | 1.25, 1.27 |
| common fit of W7-X, W7-AS and ASDEX Upgrade | measured time over the law above in W7-X and ASDEX Upgrade | 0.87, 0.84 | 0.88, 0.83 |
| W7-AS | the law above describes W7-AS | 1 | 1.0 |
| heliotrons | ratio to ISS95, whose prefactor is the mean of two families | 0.67 | 0.67 |
| LHD law | ISS95 over it in the first year of LHD, [Fujiwara 1999](https://doi.org/10.1088/0029-5515/39/11Y/305) | 2/1.5 | 1.27 |
| Lackner-Gottardi | its own level over ISS95 there | 1.5 | 1.5 |
| LHD at high density | factor of equation (10) for the minor radius of 0.64 m in Miyazawa 2006 | 79.8 | 73.0, 15 % for the minor radius within 7 % |
| LHD in hydrogen and deuterium | ratio of a pair of equal \(\rho_*,\beta,\nu_*\), [below](#stellarators) | 1.65 | 1.64 |
| negative triangularity | mean over 260 phases of its data | 1 | 1.01 |
| NSTX without density, own fit, sum of both symbolic regressions | prefactor in other units; no publication; sum of two laws of the first row | | |

The last three rows and that of LHD at high density are calculated here and not by the test. The mass does not enter the Goldston law: the paper fits it to L-modes with deuterium as target
plasma. The form \((M/1.5)^{1/2}\) in PROCESS came later: Yushmanov 1990 lists the law as \(0.030\,M^{1/2}\), and \(0.037/1.5^{1/2}=0.0302\). In deuterium
it gives 15 % more than the original, for deuterium with tritium 29 %.

### Stored enhancement factors

| Law | Rows | Within 0.1 % |
|---|---|---|
| IPB98(y,2), elongation from the volume | 4117 | 4116 |
| IPB98(y,2), elongation from the volume, all spherical tokamaks | 308 | 308 |
| IPB98(y,2), elongation from the area, all spherical tokamaks | 308 | 0, up to 9 % off |
| ITER89-P, L-mode | 62 | 62 |
| L-mode thermal law of 1997 | 62 | 62 |

The one row is from DIII-D, where the stored factor and the stored inputs differ by 2.6.

### Devices within twice the scatter

Level: root mean square over the devices of the mean \(\ln(\tau_{\text{measured}}/\tau_{\text{law}})\).

| Law | All devices | Level | Devices outside of the fit | Level | Devices that fail, measured over law |
|---|---|---|---|---|---|
| IPB98(y,2) | 16 of 17 | 0.15 | 7 of 8 | 0.19 | TCV 0.69 |
| errors in all variables | 17 of 17 | 0.12 | 2 of 2 | 0.18 | |
| electrostatic gyro-Bohm | 17 of 17 | 0.21 | 2 of 2 | 0.24 | |
| electrostatic | 17 of 17 | 0.14 | 2 of 2 | 0.25 | |
| Petty 2008 | 13 of 17 | 0.30 | 2 of 2 | 0.24 | C-Mod 1.57, COMPASS 1.55, START 1.49, TdeV 1.72 |
| two terms, pedestal limited by conduction | 11 of 13 | 0.42 | 2 of 4 | 0.75 | PBX-M 0.24, TCV 0.66 |
| two terms, pedestal limited by stability | 12 of 13 | 0.18 | 3 of 4 | 0.30 | TCV 0.61 |
| ITPA20, elongation from the area | 16 of 17 | 0.17 | none left | | TCV 0.65 |
| ITPA20-IL, elongation from the area | 9 of 11 | 0.26 | 0 of 1 | 0.63 | COMPASS 0.58, TCV 0.53 |
| spherical gyro-Bohm | NSTX | 0.07 | none in range | | |
| NSTX, five forms | NSTX | 0.16 to 0.24 | none in range | | |
| MAST | MAST | 0.02 | 0 of 1 | 0.65 | NSTX 1.92 |
| L-mode thermal | 2 of 2 | 0.06 | none | | |
| ITER89-P, Goldston | 2 of 2 | 0.13, 0.09 | none | | |
| ohmic, linear | | | 4 of 5 | 0.39 | TEXTOR 0.54 |
| ohmic, saturated | | | 5 of 5 | 0.29 | |
| ohmic, smaller of both | | | 3 of 5 | 0.34 | ASDEX 1.50, JFT-2M 1.67 |
| negative triangularity | DIII-D | 0.01 | none | | |

- Outside of the fit of IPB98(y,2), which used 9 tokamaks, are COMPASS, MAST, NSTX, START, TCV, TdeV and the discharges of
  ASDEX Upgrade and JET with metal walls. The last two are known devices with a new wall. They are the only ones
  outside of the fits with errors in all variables, with electrostatic transport and of Petty 2008.
  7 of 8 has a 95 % interval of 47 to 100 % (binomial, exact), so the count is no measure of a coverage.
- PBX-M and TCV are not among the 11 devices of the two-term fit (figure 4 of Cordey 2003). The shape factor
  \(q_{95}/q_{\text{cyl}}\) enters the conductive pedestal with the power 2.46 and has the median 2.4 in the indented plasmas
  of PBX-M, 1.2 to 1.7 in the devices of the fit. The law is not valid there.
- ITPA20-IL holds for an aspect ratio above 2, so spherical tokamaks are not counted. It also has conditions on the safety
  factor and the effective charge, which are not applied here.
- The ohmic laws are wrong by up to a factor of two for one device. The scatter within JET is 32 to 43 %, for the
  linear law in DIII-D 105 %.
- NSTX laws on NSTX and the negative triangularity law on DIII-D see their own data again. Their level tests the formula
  and the definitions only.

### Elongation of ITPA20

[Verdoolaege 2021](https://doi.org/10.1088/1741-4326/abdb91) defines the elongation of ITPA20 by the volume,
\(V/(2\pi^2a^2R)\). Its public data set STD5 has only the column KAPPAA, which is the area over \(\pi a^2\). The weighted
least squares of the paper, repeated with both, decide for the area:

| | Printed | Area | Volume |
|---|---|---|---|
| factor | 0.053 | 0.0534 | 0.0543 |
| elongation | 0.80 | 0.799 | 0.832 |
| 1 + triangularity | 0.36 | 0.361 | 0.386 |
| largest deviation of the nine exponents from the print | | 0.006 | 0.032 |

The printed exponents of ITPA20-IL follow from the area as well: all of them, and the factor 0.067, as printed. Its rows follow from the limits that the paper names, with
the limits themselves included: the counts per device of its table 1 come out, 5259 of 5260 rows. The one missing row belongs to COMPASS, of which the public table has 15 of 16.
The tables therefore take the area for ITPA20, ITPA20-IL and our own fit to the same column. IPB98(y,2) keeps the volume, which its stored factors confirm. The median ratio of volume to area
elongation is 0.92 to 1.0, in TFTR 1.08, so the wrong one shifts \(\tau\) by up to 6 % in spherical tokamaks.

The two-term laws, equations (2) to (7) of Cordey 2003, agree with the print of the
[conference paper](https://www-pub.iaea.org/mtcd/publications/pdf/csp_019c/pdf/ctp_02.pdf) in every exponent and factor and with its table of ITER and FIRE.

### Printed scatter

| Law | Devices | Rows | Printed | Here |
|---|---|---|---|---|
| IPB98(y,2) | the 11 devices of the two-term fit | 4293 | 0.158 | 0.180 |
| two terms, conduction, equations 2 and 6 | same | 4279 | 0.152 | 0.166 |
| two terms, stability, equations 4 and 7 | same | 4279 | 0.159 | 0.175 |
| spherical gyro-Bohm | NSTX, MAST, START | 308 | 0.20 | 0.232 |
| IPB98(y,2), elongation from the area | same | 308 | 0.27 | 0.268 |
| IPB98(y,2), elongation from the volume | same | 308 | 0.27 | 0.246 |

The data here are a later version with 1.5 times the rows of Cordey 2003. The
two-term law with conduction is the best of the three in both, by 0.006 there and 0.014 here. The
printed advantage of the spherical law over IPB98(y,2), 0.07, is 0.036 with the elongation from the area and 0.014 with the
one from the volume, which belongs to IPB98(y,2).

### Outside of the data

`plasma_chain` and `operating_map` name every law used outside of its tested ranges and multiply its error, if the case states none, by \(1+d\), with \(d\) the largest
distance from a range in half widths of its logarithm. Does the error of a power law grow like that? One to eight devices at either end of
the current, field, density, power or size are left out, and a power law fitted to the other devices, each with the same weight, predicts them. The
constant error is the 0.2 of the accuracy class C, which IPB98(y,2) has. Both the rule and the 0.2 are older than this test.

| Distance \(d\) | Devices | Cases | rms of \(\ln(\tau_{\text{measured}}/\tau_{\text{law}})\) | over the constant error | over the error times \(1+d\) | inside 95 %, constant | inside 95 %, \(1+d\) |
|---|---|---|---|---|---|---|---|
| 0, inside | 7 | 47 | 0.28 | 1.39 | 1.39 | 87 % | 87 % |
| 0 to 0.1 | 15 | 119 | 0.19 | 0.96 | 0.94 | 96 % | 96 % |
| 0.1 to 0.3 | 11 | 40 | 0.26 | 1.28 | 1.05 | 92 % | 95 % |
| 0.3 to 0.6 | 7 | 56 | 0.29 | 1.46 | 1.00 | 82 % | 96 % |
| 0.6 to 1 | 11 | 64 | 0.31 | 1.53 | 0.89 | 81 % | 97 % |
| 1 to 3.5 | 7 | 34 | 0.45 | 2.27 | 1.04 | 62 % | 97 % |

The data agree with the rule. An error \(s\,(1+gd)\) fitted to the deviations, with the 95 % interval from 1000 draws of the devices, gives

| Fitted to | \(s\) | \(g\) | Draws without growth, \(g=0\) |
|---|---|---|---|
| cases outside, \(s=0.2\) given | 0.20 | 0.90 (0.45 to 1.30) | 0.2 % |
| cases outside | 0.20 (0.13 to 0.25) | 0.90 (0.35 to 2.10) | 0.2 % |
| all cases | 0.23 (0.14 to 0.29) | 0.60 (0.05 to 2.00) | 1.6 % |

So the error grows with the distance, and the rule \(s=0.2\), \(g=1\) lies inside of all intervals. The speed of the growth is poorly known: with the devices of the first row, for
which 0.2 is too small, it is anything from almost none to twice the rule.

- The cases share devices and are no independent trials, so the interval draws devices and not cases.
- The 7 devices of the first row lie inside of every single range and are still missed by 1.4 times the error, TCV and PBX-M by more than twice. A range of each input alone does not see an unusual
  combination or shape.
- Tested with a power law of eight inputs for H-modes of tokamaks up to \(d=3.5\), fitted here. The published laws themselves are not refitted. Nothing here tests the laws of stellarators or those that are no confinement law.

### Stellarators

There are no public rows with the inputs. Three published cases of W7-X (table 4 of
[Murari 2021](https://doi.org/10.1088/1741-4326/ac0cbb)) came after the data of all laws here. The table has the law over the middle of
the measured range.

| Law | A, 0.5 MW | B, 1.5 MW | D, 2 MW |
|---|---|---|---|
| ISS95 | 1.25 | 0.78 | 0.63 |
| ISS04, factor 1 | 1.99 | 1.24 | 1.01 |
| Lackner-Gottardi | 1.33 | 0.87 | 0.74 |
| symbolic regression, no shear | 2.02 | 1.21 | 1.00 |

From A to D every law loses a factor of two against the measurement. Three cases cannot tell whether the exponents of
density and power are wrong or the plasma at 0.5 MW differs in kind.

The law of LHD in hydrogen and deuterium, \(\tau=0.072\,M^{0}B^{0.84}n^{0.76}P^{-0.87}\), stands in the tables as printed in equation (1) of
[Yamada 2019](https://doi.org/10.1103/physrevlett.123.185001) ([accepted text](https://nifs-repository.repo.nii.ac.jp/record/10708/files/Phys.Rev.Lett.123_pp185001.pdf)). Erratum: its dimensionless form, equation (2) there, does not follow from it. With \(P=3nTV/\tau\) at fixed size

| | \(M\) | \(\rho_*\) | \(\nu_*\) | \(\beta\) |
|---|---|---|---|---|
| \(\tau\Omega_i\), printed | 0.99 | -2.98 | 0.19 | -0.30 |
| from equation (1) | 0.40 | -2.81 | 1.48 | -2.33 |

The pair of equal \(\rho_*,\nu_*,\beta\) in the same paper decides: \(B\) higher by \(2^{3/4}\), \(n\) by 2, \(T\) by \(2^{1/2}\) and \(P\) by 1.71 in deuterium give \(\tau\) higher by 1.65 and \(\tau\Omega_i\) by
1.39, which is \(M^{0.48}\). \(M^{0.99}\) would need 1.99. So the gain with mass at equal dimensionless numbers is half of the printed one. The exponent of
\(\rho_*\) stays close to -3. Those of \(\nu_*\) and \(\beta\) are uncertain, because \(P^{-0.87}\) turns an error of 0.01 into 8 % of each exponent.

### Other codes

Equal inputs at 200 points, one value for every definition of the elongation.
[PROCESS](https://github.com/ukaea/PROCESS) at 9536f7ae, [cfspopcon](https://github.com/cfs-energy/cfspopcon) at 169f4476.

| Law | Code | MILCA over code | Cause | Left after it |
|---|---|---|---|---|
| IPB98(y,2), ITER89-P, L-mode 1997, electrostatic gyro-Bohm | both | 1.0000 | | |
| Petty 2008, NSTX with other geometry, I-mode, ISS95, ISS04 | PROCESS | 1.0000 | | |
| ITPA20, ohmic linear | cfspopcon | 1.0000 | | |
| Lackner-Gottardi | PROCESS | 0.9985 | rounding | |
| ITPA20, ITPA20-IL | PROCESS | 0.980 to 1.012 | four digits there, two here | |
| ITPA20-IL | cfspopcon | 0.990 to 1.000 | density exponent 0.15 against 0.147 | 0 |
| I-mode | cfspopcon | 0.971 to 1.009 | thesis there, paper here | |
| heliotrons | PROCESS | 0.980 | two roundings of one coefficient | 0 |
| spherical gyro-Bohm | PROCESS | 0.891 | density in 1e20 instead of 1e19 m^-3 there | 0 |
| Goldston | PROCESS | 0.78 to 1.22 | mass factor \((M/1.5)^{1/2}\) there, none in the original | 0 |
| ohmic linear | PROCESS | 1.03 to 1.58 | no elongation there, the review has \(\kappa^{1/2}\) | 0 |
| negative triangularity | PROCESS | 0.17 to 69, median 2.4 | size, shape and mass left out there | 0 |

The printed STEP values (STEP team 2024) decide the unit of the density: they agree with the form here within 0.14 %, and are
12 % away from the other. They also tell the elongation that STEP used, which the paper does not state. At a triangularity of 0.6 all four points give 2.48 to 2.50 from
each of IPB98(y,2), ITPA20 and ITPA20-IL, so one value went into all three. A plasma with the printed \(\kappa=2.8\) at 95 % of the flux and an aspect ratio of 1.8 has
2.44 to 2.52 by its volume and 2.66 to 2.71 by its area (Miller shape, triangularity 0.5 to 0.6): it is the one by the volume. For ITPA20 and ITPA20-IL the
area belongs to the exponents, so the printed times of these two laws are too short by the power of the ratio 1.08, 6 % and 5 %. For negative triangularity the 260 phases of the fit decide: measured over law is 1.01 here.

## Limits

- No public rows of MAST Upgrade, NSTX-U, EAST or of stellarators. No I-mode rows.
- L-modes: two devices. ASDEX L-modes have no total energy in the database.
- Laws for NSTX, MAST, I-mode and negative triangularity come from one device each. Their size dependence is assumed.
- All H-mode laws share most of the database. Their agreement is no confirmation.

## Run

```bash
ninja -C build confinement_laws
benchmarks/confinement-laws/run.sh build DB5.2.3.csv STD5.csv work nt_scaling_shotlist.csv
python3 -I benchmarks/confinement-laws/outside.py STD5.csv
python3 -I benchmarks/confinement-laws/selection.py DB5.2.3.csv STD5.csv
python3 -I benchmarks/confinement-laws/codes.py build/confinement_laws knowledge PROCESS cfspopcon work
```

Data: [ITPA database](https://osf.io/drwcq) (CC-BY 4.0), [negative triangularity](https://github.com/ColumbiaMCF/nt-scaling)
(no licence, read but not copied), `stellarator.csv` from the cited table. The time is 10 s on 8 threads.
