#!/usr/bin/env bash
# build.sh: legendre-gpu with NVHPC (OpenACC, cuBLAS), for the GPU of this node (ECMWF HPC: module nvidia)
set -eu
cd "$(dirname "$0")"
if [[ "${ECPLATFORM:-}" == hpc2020 ]]; then
    module load nvidia/26.1
fi
# cuBLAS of the NVHPC CUDA (-cudalib does not always add its directory)
math=$(dirname "$(command -v nvc++)")/../../math_libs/lib64
nvc++ -std=c++17 -O3 -acc=gpu -gpu=ccnative -Minfo=accel -cudalib=cublas -L"$math" -Wl,-rpath,"$math" \
    legendre-gpu.cc -o legendre-gpu
