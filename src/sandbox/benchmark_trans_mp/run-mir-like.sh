#!/usr/bin/env bash
#
# run-mir-like.sh: atlas-benchmark-mirlike-mp (a transform set up from the Legendre cache for each field, as MIR's
# post-processing) with FFTW plans estimated and measured, results as a table
#
# usage: run-mir-like.sh <build-dir> <output-dir>
#
# Per grid, precision and FFT backend, two processes: the first creates the cache file (the Legendre tables if
# LEGENDRE=table, FFTW wisdom with fftw-measure: the cost of the first process ever), the second loads it (every other
# process); results.tsv has both (cache_create_s > 0 on the first).
#
# environment:
#   GRIDS       "<grid> <truncation>" entries, ';' separated (default: T1279 to O1280; T639 to O640)
#   FIELDS      scalar fields (default 70)
#   VORDIV      vorticity/divergence pairs, to u/v (default 15)
#   PRECISIONS  (default "fp64 fp32")
#   FFTS        FFT backends (default "fftw-estimate fftw-measure")
#   LEGENDRE    on-the-fly (default) or table
#
# Thread counts of OpenMP and BLAS libraries are set to 1; pin the process to a core from outside (taskset -c <n>).
# The benchmark and libatlas are copied to <output-dir> first, so the build can change while this runs.

set -eu

(( $# == 2 )) || { sed -n '3,20p' "$0" >&2; exit 1; }
build=$(cd "$1" && pwd)
mkdir -p "$2/lib"
out=$(cd "$2" && pwd)

IFS=';' read -r -a grids <<<"${GRIDS:-O1280 1279;O640 639}"
fields=${FIELDS:-70}
vordiv=${VORDIV:-15}
legendre=${LEGENDRE:-on-the-fly}

export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1

# (atlas in a bundle, or built alone)
bin=$build/atlas/src/sandbox/benchmark_trans_mp/atlas-benchmark-mirlike-mp
[[ -x $bin ]] || bin=$build/src/sandbox/benchmark_trans_mp/atlas-benchmark-mirlike-mp
cp "$bin" "$out/"
cp "$build"/lib/libatlas.*.dylib "$build"/lib/libatlas.so.* "$out/lib/" 2>/dev/null || true
export DYLD_LIBRARY_PATH="$out/lib${DYLD_LIBRARY_PATH:+:$DYLD_LIBRARY_PATH}"
# Linux: the build's RPATH comes before LD_LIBRARY_PATH, so the snapshot of libatlas is preloaded instead
preload=$(ls "$out"/lib/libatlas.so.* 2>/dev/null | head -1 || true)

{
    echo "date: $(date -u +%Y-%m-%dT%H:%M:%SZ)"
    echo "host: $(hostname)"
    echo "environment: GRIDS=${GRIDS:-} FIELDS=$fields VORDIV=$vordiv PRECISIONS=${PRECISIONS:-} FFTS=${FFTS:-} LEGENDRE=$legendre"
    sed -n -E 's/^(CMAKE_BUILD_TYPE|CMAKE_CXX_COMPILER|CMAKE_CXX_FLAGS|FFTW_double_LIB|FFTW_double_threads_LIB|atlas_ENABLE_FFTW_THREADS_defined_value):[A-Z]*=/\1=/p' "$build/CMakeCache.txt"
} >"$out/meta.txt"

rm -f "$out/results.tsv"
for g in "${grids[@]}"; do
    read -r grid T <<<"$g"
    for precision in ${PRECISIONS:-fp64 fp32}; do
        for fft in ${FFTS:-fftw-estimate fftw-measure}; do
            name=$grid-T$T-$precision-$fft-$legendre
            rm -f "$out/$name.legendre"
            for run in create load; do
                echo "+ $grid T$T $precision $fft $legendre ($run)" >&2
                env ${preload:+LD_PRELOAD="$preload"} "$out/atlas-benchmark-mirlike-mp" --grid="$grid" \
                    --truncation="$T" --legendre_precision="$precision" --fft="$fft" --legendre="$legendre" \
                    --fields="$fields" --vordiv="$vordiv" --cache="$out/$name.legendre" >"$out/$name-$run.log" 2>&1 ||
                    { echo "failed: see $out/$name-$run.log" >&2; continue; }
                grep '^RESULT' "$out/$name-$run.log"
            done
        done
    done
done | sed -u 's/^RESULT //' | awk '
    { row = ""; for (i = 1; i <= NF; i++) { split($i, kv, "="); if (NR == 1) head = head (i > 1 ? "\t" : "") kv[1]; row = row (i > 1 ? "\t" : "") kv[2] }
      if (NR == 1) print head; print row; fflush() }' | tee -a "$out/results.tsv"
