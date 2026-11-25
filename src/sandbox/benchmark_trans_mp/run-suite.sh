#!/usr/bin/env bash
#
# run-suite.sh: a set of run-sweep.sh sweeps (all single-threaded, against "local"), results in <output-dir>/<suite>
#
# usage: run-suite.sh <build-dir> <output-dir> <suite>...
#
#   matrix      fp64 (default, matrix_multiply MATRIX_MULTIPLY), fp32 (default);
#               scalars 1..16, wind pairs 1..8
#   scaling     fp64 and fp32 default: scalars 1, 2, 4, ..., 16, wind pairs 1, 2, 4, 6, 8
#   options     per grid: fp64 and fp32 with matrix_multiply auto, builtin-kernel, blas, and polar_cutoff off;
#               scalars 1, 2, 4, 8, 16, wind pairs 1, 2, 4, 8 (fp64 auto against local); T1279 to O1280 also over
#               Europe (75/-25/30/45)
#   techniques  T1279 (O1280, F900), 1 and 8 scalars: polar_cutoff off, separate fields, pointers (and pocketfft if
#               POCKETFFT=1)
#   europe      T1279 to O1280 over Europe (75/-25/30/45): fp64 and fp32;
#               scalars 1, 2, 4, 8, 16, wind pairs 1, 2, 4, 8
#
# environment:
#   GRIDS         "<grid> <truncation> <niter>" entries, ';' separated (default: T1279 to O1280, O800, O640, F900;
#                 T639 to O640, O320, F450)
#   POCKETFFT     1: include pocketfft in techniques (atlas built with it)
#   MATRIX_MULTIPLY  other matrix_multiply choices for fp64 in matrix (e.g. "builtin-kernel blas lapack"; default none)
#
# Each suite directory has meta.txt: machine, build (flags, libraries, source revisions) and environment.
# Thread counts of OpenMP and BLAS libraries are set to 1; pin the process to a core from outside (taskset -c <n>).

set -eu

(( $# >= 3 )) || { sed -n '3,25p' "$0" >&2; exit 1; }
build=$(cd "$1" && pwd)
mkdir -p "$2"
out=$(cd "$2" && pwd)
shift 2

sweep=$(dirname "$0")/run-sweep.sh
default_grids="O1280 1279 5;O800 1279 5;O640 1279 5;F900 1279 5;O640 639 8;O320 639 8;F450 639 8"
IFS=';' read -r -a grids <<<"${GRIDS:-$default_grids}"

export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1

# list <kind> <suite>: numbers of scalars (fields) or wind pairs (vordiv), comma-separated
list() {
    case $1/$2 in
        fields/europe)  echo 1,2,4,8,16 ;;
        vordiv/europe)  echo 1,2,4,8 ;;
        fields/scaling) echo 1,2,4,6,8,10,12,14,16 ;;
        vordiv/scaling) echo 1,2,4,6,8 ;;
        fields/*)       echo 1,2,4,6,8,10,12,14,16 ;;
        vordiv/*)       echo 1,2,3,4,5,6,7,8 ;;
    esac
}

# meta <file>: what the results depend on, besides the configurations (in results.tsv)
meta() {
    local file=$1 src bin
    shift
    src=$(cd "$(dirname "$0")" && git rev-parse --show-toplevel)/..
    bin=$build/atlas/src/sandbox/benchmark_trans_mp/atlas-benchmark-trans-mp
    {
        echo "date: $(date -u +%Y-%m-%dT%H:%M:%SZ)"
        echo "host: $(hostname)"
        echo "suite: $*"
        echo "environment: GRIDS=${GRIDS:-} POCKETFFT=${POCKETFFT:-} MATRIX_MULTIPLY=${MATRIX_MULTIPLY:-}"
        echo "preloaded: ${SWEEP_PRELOAD:-} (library path: ${SWEEP_LIBRARY_PATH:-})"
        echo "affinity: $(taskset -pc $$ 2>/dev/null | sed 's/.*: *//')"
        if [[ "$(uname -s)" == Darwin ]]; then
            echo "cpu: $(sysctl -n machdep.cpu.brand_string)"
        else
            echo "cpu: $(lscpu | sed -n 's/^Model name: *//p'), load: $(cut -d' ' -f1-3 /proc/loadavg)"
        fi
        command -v nvidia-smi >/dev/null && echo "gpu: $(nvidia-smi --query-gpu=name,driver_version --format=csv,noheader)"
        echo "modules: ${LOADEDMODULES:-}"
        for r in atlas eckit mir; do
            [[ -d "$src/$r/.git" ]] && echo "$r: $(git -C "$src/$r" log -1 --format='%h %s') ($(git -C "$src/$r" rev-parse --abbrev-ref HEAD), $(git -C "$src/$r" status --porcelain | wc -l | tr -d ' ') changed)"
        done
        sed -n -E 's/^(CMAKE_BUILD_TYPE|CMAKE_CXX_COMPILER|CMAKE_CXX_FLAGS|CMAKE_CXX_FLAGS_RELWITHDEBINFO|BLA_VENDOR|ENABLE_BLAS|ENABLE_POCKETFFT):[A-Z]*=/\1=/p' "$build/CMakeCache.txt"
        echo "libraries:"
        if [[ "$(uname -s)" == Darwin ]]; then
            otool -L "$bin" "$build"/lib/libatlas.*dylib | grep -i -E 'fftw|blas|lapack|accelerate' | sed 's/ (.*//' | sort -u
        else
            ldd "$bin" "$build"/lib/libatlas.so | grep -i -E 'fftw|blas|lapack|mkl' | sed 's/ (0x.*//' | sort -u
        fi
    } >"$file"
}

suite() {
    local name=$1 g grid T niter kind n base cfgs
    rm -rf "${out:?}/$name"
    mkdir -p "$out/$name"
    meta "$out/$name/meta.txt" "$name"
    for g in "${grids[@]}"; do
        read -r grid T niter <<<"$g"
        cfgs=()
        case $name in
            matrix|scaling|europe)
                if [[ $name == europe ]]; then
                    [[ $T == 1279 && $grid == O1280 ]] || continue
                    base="--area=75/-25/30/45"
                else
                    base=""
                fi
                # all numbers of fields in one run, sharing the setup (and the reference)
                base="$base --fields-list=$(list fields $name) --vordiv-list=$(list vordiv $name) --niter=$niter"
                cfgs+=("--precision=fp64 $base")
                if [[ $name == matrix ]]; then
                    for mm in ${MATRIX_MULTIPLY:-}; do
                        cfgs+=("--precision=fp64 --matrix_multiply=$mm --reference=none $base")
                    done
                fi
                cfgs+=("--precision=fp32 --reference=none $base")
                ;;
            options)
                local p area
                for area in "" "--area=75/-25/30/45"; do
                    [[ -z "$area" || ($T == 1279 && $grid == O1280) ]] || continue
                    base="$area --fields-list=1,2,4,8,16 --vordiv-list=1,2,4,8 --niter=$niter"
                    for p in fp64 fp32; do
                        if [[ $p == fp64 ]]; then
                            cfgs+=("--precision=fp64 $base")
                        else
                            cfgs+=("--precision=fp32 --reference=none $base")
                        fi
                        cfgs+=("--precision=$p --matrix_multiply=builtin-kernel --reference=none $base")
                        cfgs+=("--precision=$p --matrix_multiply=blas --reference=none $base")
                        cfgs+=("--precision=$p --polar_cutoff=off --reference=none $base")
                    done
                done
                ;;
            techniques)
                [[ $T == 1279 && ($grid == O1280 || $grid == F900) ]] || continue
                local p
                for p in fp64 fp32; do
                    base="--precision=$p --fields-list=1,8 --niter=$niter"
                    cfgs+=("$base")
                    cfgs+=("$base --polar_cutoff=off --reference=none")
                    cfgs+=("$base --layout=separate")
                    cfgs+=("$base --layout=separate --pointers --reference=none")
                    [[ "${POCKETFFT:-0}" != 1 ]] || cfgs+=("$base --fft=pocketfft")
                done
                ;;
            *)
                echo "run-suite.sh: unknown suite '$name'" >&2
                return 1
                ;;
        esac
        "$sweep" "$build" "$out/$name" "$grid" "$T" "${cfgs[@]}" >/dev/null
    done
    echo "$name: $(cat "$out/$name/results.tsv" 2>/dev/null | grep -vc '^grid') results in $out/$name" >&2
}

for s in "$@"; do
    suite "$s"
done
