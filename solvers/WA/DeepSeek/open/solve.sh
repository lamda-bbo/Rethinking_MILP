#!/bin/bash
set -euo pipefail

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export PYTHONHASHSEED=0
export MALLOC_ARENA_MAX=2

exec /usr/local/optdev/python/bin/python3 /build/solver.py "$1" "$2" "$3"
