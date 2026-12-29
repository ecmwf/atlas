#!/usr/bin/env bash
# build.sh: legendre-cpu as the atlas build compiles "mp" (-O2, AVX2/FMA on x86), with BLAS (OpenBLAS; macOS: Accelerate)
set -eu
cd "$(dirname "$0")"
if [[ "${ECPLATFORM:-}" == hpc2020 ]]; then
    module load prgenv/gnu gcc/13.2.0 openblas/0.3.26 >/dev/null 2>&1
    g++ -std=c++17 -O2 -march=x86-64-v3 legendre-cpu.cc -o legendre-cpu -L"$OPENBLAS_DIR/lib" -Wl,-rpath,"$OPENBLAS_DIR/lib" -lopenblas
else
    c++ -std=c++17 -O2 legendre-cpu.cc -o legendre-cpu -framework Accelerate
fi
