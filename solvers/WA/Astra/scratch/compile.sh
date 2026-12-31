#!/bin/bash
set -euo pipefail
export TMPDIR=/tmp
g++ -std=c++20 -O3 -DNDEBUG -march=native -fopenmp-simd -pthread /src/main.cpp -o /build/solver
cp /src/solve.sh /build/solve.sh
