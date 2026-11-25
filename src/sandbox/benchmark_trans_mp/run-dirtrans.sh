#!/usr/bin/env bash
#
# run-dirtrans.sh: atlas-benchmark-dirtrans-mp (single-threaded), results in <output-dir>/results.tsv
#
# usage: run-dirtrans.sh <build-dir> <output-dir>
#
#   global   per grid: fp64, fp32 (fp64 accumulation), fp32 (working accumulation); scalars 1, 2, 4, 8, 16, wind
#            pairs 1, 2, 4, 8: one call for all fields against one call per field, and against invtrans
#   europe   T1279 to O1280 cropped to Europe (75/-25/30/45), fp64 and fp32: fill (as global), least_squares (100
#            and 400 iterations: scalars 1, 4, wind pairs 1); accuracy: the area through the inverse transform
#
# environment:
#   GRIDS   "<grid> <truncation> <niter>" entries, ';' separated (default: T1279 to O1280, F900; T639 to O640)
#   SUITES  "global europe" (default)
#
# The benchmark and libatlas are copied to <output-dir> first (libatlas preloaded on Linux, as run-sweep.sh); each
# run's log is kept there, with meta.txt (machine, build, sources).

set -eu

(( $# == 2 )) || { sed -n '3,18p' "$0" >&2; exit 1; }
build=$(cd "$1" && pwd)
mkdir -p "$2/lib"
out=$(cd "$2" && pwd)
default_grids="O1280 1279 3;F900 1279 3;O640 639 5"
IFS=';' read -r -a grids <<<"${GRIDS:-$default_grids}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1

bin=$build/atlas/src/sandbox/benchmark_trans_mp/atlas-benchmark-dirtrans-mp
cp "$bin" "$out/"
cp "$build"/lib/libatlas.*.dylib "$build"/lib/libatlas.so.* "$out/lib/" 2>/dev/null || true
export DYLD_LIBRARY_PATH="$out/lib${DYLD_LIBRARY_PATH:+:$DYLD_LIBRARY_PATH}"
export LD_LIBRARY_PATH="$out/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
preload=$(ls "$out"/lib/libatlas.so.* 2>/dev/null | head -1 || true)

src=$(cd "$(dirname "$0")" && git rev-parse --show-toplevel)/..
{
    echo "date: $(date -u +%Y-%m-%dT%H:%M:%SZ)"
    echo "host: $(hostname)"
    echo "affinity: $(taskset -pc $$ 2>/dev/null | sed 's/.*: *//')"
    if [[ "$(uname -s)" == Darwin ]]; then
        echo "cpu: $(sysctl -n machdep.cpu.brand_string)"
    else
        echo "cpu: $(lscpu | sed -n 's/^Model name: *//p'), load: $(cut -d' ' -f1-3 /proc/loadavg)"
    fi
    for r in atlas eckit; do
        [[ -d "$src/$r/.git" ]] && echo "$r: $(git -C "$src/$r" log -1 --format='%h %s') ($(git -C "$src/$r" status --porcelain | wc -l | tr -d ' ') changed)"
    done
    sed -n -E 's/^(CMAKE_BUILD_TYPE|CMAKE_CXX_COMPILER|CMAKE_CXX_FLAGS_RELWITHDEBINFO|ENABLE_BLAS):[A-Z]*=/\1=/p' "$build/CMakeCache.txt"
} >"$out/meta.txt"

run() {
    local name
    name=$(echo "$*" | tr -s ' =/-' '_')
    echo "+ $*" >&2
    # shellcheck disable=SC2068
    env ${preload:+LD_PRELOAD="$preload"} "$out/atlas-benchmark-dirtrans-mp" --trace-report $@ >"$out/$name.log" 2>&1 ||
        { echo "failed: see $out/$name.log" >&2; return 0; }
    grep '^RESULT' "$out/$name.log"
}

for suite in ${SUITES:-global europe}; do
    for g in "${grids[@]}"; do
        read -r grid T niter <<<"$g"
        base="--grid=$grid --truncation=$T --niter=$niter"
        case $suite in
            global)
                for p in "--precision=fp64" "--precision=fp32" "--precision=fp32 --dirtrans_accumulation=working"; do
                    run $base $p --fields-list=1,2,4,8,16 --vordiv-list=1,2,4,8
                done
                ;;
            europe)
                [[ $grid == O1280 && $T == 1279 ]] || continue
                for p in "--precision=fp64" "--precision=fp32"; do
                    run $base $p --area=75/-25/30/45 --regional_dirtrans=fill --fields-list=1,2,4,8,16 --vordiv-list=1,2,4,8
                    for it in 100 400; do
                        run $base $p --area=75/-25/30/45 --regional_dirtrans=least_squares --least_squares_max_iterations=$it \
                            --niter=1 --fields-list=1,4 --vordiv-list=1
                    done
                done
                ;;
        esac
    done
done | sed -u 's/^RESULT //' | awk '
    { row = ""; for (i = 1; i <= NF; i++) { split($i, kv, "="); if (NR == 1) head = head (i > 1 ? "\t" : "") kv[1]; row = row (i > 1 ? "\t" : "") kv[2] }
      if (NR == 1) print head; print row; fflush() }' | tee -a "$out/results.tsv"
