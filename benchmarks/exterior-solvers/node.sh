#!/bin/bash
# node.sh ROOT CASE BIN CPUS1 ... CPUS6: the six ladders of CASE at once,
# ladder i pinned to the CPU list CPUSi.
R=$1 c=$2 bin=$3; shift 3
for m in nystrom sources sources-offset biest nestor nestor-fade; do
    cpus=$1; shift
    case $m in
        nystrom|sources|sources-offset) exe=benchmark_exterior ;;
        biest) exe=biest_bench ;;
        nestor) exe=nestor_bench ;;
        nestor-fade) exe=nestor_bench_fade ;;
    esac
    [ -x "$bin/$exe" ] || continue
    rm -f "$R/ladders/$c-$m.txt"
    taskset -c "$cpus" bash "$R/ladder.sh" "$c" "$m" "$bin" "$R/data" "$R/ladders/$c-$m.txt" &
done
wait
