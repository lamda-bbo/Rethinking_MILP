#!/bin/bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
exec /usr/local/optdev/python/bin/python3 -u /build/solver.py "$1/model.mps" "$2"
