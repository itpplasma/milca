# LHD coil box from public coils

The coil-box apps (`coil_box_vacuum`, NN1; `coil_box_equilibrium`, NN2) on
LHD with the public FOCUS coil set and boundary
(github.com/PrincetonUniversity/FOCUS at
e4bb49b0632c650e326616912e274feb7781a60d, `examples/lhd/coils.lhd` and
`examples/lhd/plasma.boundary`; Zhu et al., Nucl. Fusion 58, 016008 (2018)):
two helical coils and three pairs of poloidal-field coils, 10 field periods,
currents as given (2.98 T at R = 3.67 m). The wall is the boundary offset by
0.15 m along its normal, 0.225 m from the nearest coil filament. The
boundary uses the angle m theta - n P phi of VMEC: a field line started
3 cm inside it stays inside, with the opposite sign it does not. The
heating source is centred on the vacuum magnetic axis, the period-one
field line of the coils (Biot-Savart, mean R = 3.592 m, R = 3.630 m on
phi = 0: the standard R_axV = 3.60 m configuration). The section centroids
of the boundary lie 8 cm outboard of it.

```bash
U=https://raw.githubusercontent.com/PrincetonUniversity/FOCUS/e4bb49b0632c650e326616912e274feb7781a60d/examples/lhd
curl -sO $U/coils.lhd; curl -sO $U/plasma.boundary
python ../coil-box-w7x/make_wall.py plasma.boundary 0.15 wall.txt
sbatch -J eq-vac-m10 --export=ALL,R=$R,BUILD=$B run.sbatch eq 10 0
sbatch -J eq-m10-s8e5 --export=ALL,R=$R,BUILD=$B run.sbatch eq 10 8e5
```
