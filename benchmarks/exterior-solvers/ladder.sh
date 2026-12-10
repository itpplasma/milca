#!/bin/bash
# Resolution ladder of one exterior solver on one surface, all filament sets.
#   ladder.sh CASE METHOD BIN DATA OUT
# METHOD: nystrom, nystrom-mf (matrix-free), sources, sources-offset (MILCA benchmark_exterior), biest, nestor (VMEC++
# main), nestor-fade (VMEC++ with the fade fix). BIN holds the drivers, DATA
# the output of gen.py. One line per run in OUT:
#   case set <driver output>
# Each run is capped at CAP seconds (default 900); a branch of the ladder
# stops at its first run that hits the cap, failed runs are listed.
set -u
c=$1 method=$2 bin=$3 data=$4 out=$5
cap=${CAP:-900}
read -r nfp ratio < <(python3 -c "import json; m=json.load(open('$data/meta.json'))['$c']; \
print(m['nfp'], m['R0']/(m['nfp']*m['a']))")
# toroidal points per period for ntheta poloidal ones, by the aspect of a period
tor() { python3 -c "print(max(4, round($1*$ratio)))"; }
run() { # set args...; returns 1 only when the run hit the cap
    local s=$1 o rc; shift
    o=$(timeout "$cap" "$@" 2>/dev/null); rc=$?
    if [ $rc = 0 ] && [ -n "$o" ]; then echo "$c $s ${o##*$'\n'}" >> "$out"; return 0; fi
    echo "$c $s $method failed exit $rc args ${*:2}" >> "$out"
    [ $rc != 124 ]
}
sets=$(python3 -c "import json; m=json.load(open('$data/meta.json'))['$c']; \
print(' '.join(k for k in m if isinstance(m[k], dict) and 'net_current' in m[k]))")
for s in $sets; do
    cur=$(python3 -c "import json; print(json.load(open('$data/meta.json'))['$c']['$s']['net_current'])")
    f="$data/$c-$s.fil" surf="$data/$c.surf" tg="$data/$c.tgt"
    case $method in
    nystrom | nystrom-mf)
        for q in default "6 12 24 8" "8 16 32 10" "12 24 48 12"; do
            for nt in 24 32 48 64 96 128 160; do
                np=$(tor $nt)
                [ $((nt*np)) -gt 40000 ] && break
                if [ "$q" = default ]; then p=(); else p=($q); fi
                run $s "$bin/benchmark_exterior" $method "$surf" $nfp "$f" $cur - $nt $np ${p[@]+"${p[@]}"} || break
            done
        done ;;
    biest)
        for d in 4 6 8 10 12; do
            for nt in 16 24 32 48 64 96 128; do
                run $s "$bin/biest_bench" "$surf" $nfp "$f" $cur "$tg" $nt $(tor $nt) $d || break
            done
        done ;;
    nestor|nestor-fade)
        b=$bin/nestor_bench; [ $method = nestor-fade ] && b=$bin/nestor_bench_fade
        for o in 1 2; do
            for m in 10 12 16 20 24 32 40; do
                for n in 6 8 12 16 24 32 48 64; do
                    # toroidal modes in proportion to the poloidal ones (factor 2 either way)
                    python3 -c "import sys, math; sys.exit(abs(math.log($n/($m*$ratio))) > math.log(2))" || continue
                    run $s "$b" "$surf" $nfp "$f" $cur $((o*(2*m + 6))) $((o*(2*n + 4))) $m $n || break 2
                done
            done
        done ;;
    sources|sources-offset)
        al="0.3 0.4 0.5 0.6 0.7 0.8"; [ $method = sources-offset ] && al="0.05 0.1 0.2 0.3 0.4 0.5"
        for a in $al; do
            for nst in 16 24 32 48 64 96; do
                for nh in 4 8 12 16 24 32 48; do
                    python3 -c "import sys, math; sys.exit(abs(math.log($nh/(0.5*$nst*$ratio))) > math.log(3))" || continue
                    run $s "$bin/benchmark_exterior" $method "$surf" $nfp "$f" $cur "$tg" $a $nst $nh || break 2
                done
            done
        done ;;
    esac
done
