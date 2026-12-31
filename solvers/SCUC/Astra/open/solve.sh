#!/bin/bash
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
exec /build/unit "$1/model.mps" "$2"
