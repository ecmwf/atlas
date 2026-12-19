#!/usr/bin/env bash
#
# run-sweep.sh: atlas-benchmark-trans-mp over a set of configurations, results as a table
#
# usage: run-sweep.sh <build-dir> <output-dir> <grid> <truncation> [<configuration>...]
#
#   configuration: benchmark options for one run, quoted (e.g. "--legendre_precision=fp32 --fields=4");
#                  default: fp64 and fp32, one field
#
# The benchmark and libatlas are copied to <output-dir> first, so the build can change while the sweep runs.
# Each run's log is kept in <output-dir>; RESULT lines are collected in <output-dir>/results.tsv.
#
# environment:
#   SWEEP_LIBRARY_PATH  library directories searched first (e.g. another FFTW build): macOS removes DYLD_LIBRARY_PATH
#                       from the environment of scripts (System Integrity Protection), so it cannot be passed directly
#   SWEEP_PRELOAD       libraries preloaded (Linux), replacing those linked (e.g. another FFTW or BLAS)

set -eu

(( $# >= 4 )) || { sed -n '3,17p' "$0" >&2; exit 1; }
build=$(cd "$1" && pwd)
out=$2
grid=$3
truncation=$4
shift 4
configurations=("$@")
(( ${#configurations[@]} )) || configurations=("--legendre_precision=fp64" "--legendre_precision=fp32")

mkdir -p "$out/lib"
out=$(cd "$out" && pwd)
cp "$build/atlas/src/sandbox/benchmark_trans_mp/atlas-benchmark-trans-mp" "$out/"
cp "$build"/lib/libatlas.*.dylib "$build"/lib/libatlas.so.* "$out/lib/" 2>/dev/null || true

libs="$out/lib${SWEEP_LIBRARY_PATH:+:$SWEEP_LIBRARY_PATH}"
export DYLD_LIBRARY_PATH="$libs${DYLD_LIBRARY_PATH:+:$DYLD_LIBRARY_PATH}"
export LD_LIBRARY_PATH="$libs${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
# Linux: the build's RPATH comes before LD_LIBRARY_PATH, so the snapshot of libatlas is preloaded instead
preload=$(ls "$out"/lib/libatlas.so.* 2>/dev/null | head -1 || true)
preload="${preload}${SWEEP_PRELOAD:+${preload:+ }$SWEEP_PRELOAD}"

for c in "${configurations[@]}"; do
    name=$(echo "$grid-T$truncation $c" | tr -s ' =/-' '_')
    echo "+ $grid T$truncation $c" >&2
    # shellcheck disable=SC2086 # configuration is a list of options
    env ${preload:+LD_PRELOAD="$preload"} "$out/atlas-benchmark-trans-mp" --grid="$grid" --truncation="$truncation" --trace-report $c >"$out/$name.log" 2>&1 ||
        { echo "failed: see $out/$name.log" >&2; continue; }
    grep '^RESULT' "$out/$name.log"
done | sed -u 's/^RESULT //' | awk '
    { row = ""; for (i = 1; i <= NF; i++) { split($i, kv, "="); if (NR == 1) head = head (i > 1 ? "\t" : "") kv[1]; row = row (i > 1 ? "\t" : "") kv[2] }
      if (NR == 1) print head; print row; fflush() }' | tee -a "$out/results.tsv"
