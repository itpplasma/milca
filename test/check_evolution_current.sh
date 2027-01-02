#!/bin/sh
# check_evolution_current.sh NESTED_EQUILIBRIUM PROFILE_EVOLUTION DATA: the plasma that profile_evolution
# reaches from other temperatures on the surfaces of a steady plasma of nested_equilibrium, which solves for the
# steady current by its loop voltage and iterates both, is that plasma. Bound: 0.3 %, twice the largest change from
# 100 to 400 cells (0.16 %, central T_e)
set -e
cp "$3"/evolution_steady.nml "$3"/evolution_steady-profiles.nml .
"$1" --config evolution_steady.nml > nested.out
sed "s/^&profiles/\&profiles equilibrium = 'wout_steady.nc'/" evolution_steady-profiles.nml > evolution.nml
"$2" evolution.nml > evolution.out
ncdump -p 9,9 -v transport_te_axis,transport_ti_axis,transport_stored,transport_heating,loop_voltage \
    output/nested_equilibrium.nc | sed -n '/^data/,$p' | awk '
    FNR == NR { if ($2 == "=") steady[$1] = $3 + 0; next }
    /^ +60\.0000/ {
        found["transport_te_axis"] = $2; found["transport_ti_axis"] = $3; found["transport_stored"] = $5
        found["transport_heating"] = $7; found["loop_voltage"] = $13
    }
    END {
        for (name in found) {
            n++; d = found[name]/steady[name] - 1
            printf "%s %s %s difference %.3f %%\n", name, found[name], steady[name], 100*d
            if (d*d > 9e-6) bad = 1
        }
        if (bad || n != 5) exit 1
    }' - evolution.out
# A uniform driven <J.B>/B0 carries J V/(2 pi R), V the volume and R the axis, but for the change of R B_toroidal by 3.3 %
sed "s/^&current/\&current driven_current = 1e5/; s/duration = 60, steps = 160/duration = 0.1, steps = 2/" evolution.nml > driven.nml
"$2" driven.nml > driven.out
ncdump -p 9,9 -v volume_p,raxis_cc output/nested_equilibrium.nc | sed -n '/^data/,$p' | awk '
    FNR == NR { if ($2 == "=") at[$1] = $3 + 0; next }
    FNR == 2 { print "driven current", $12, e = 1e5*at["volume_p"]/(6.283185*at["raxis_cc"])
               if (e > 0 && ($12/e - 1)^2 < 1.1e-3) good = 1; exit }
    END { exit !good }' - driven.out
