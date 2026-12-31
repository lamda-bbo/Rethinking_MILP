#!/bin/bash
set -eu
cd /src
export TMPDIR=/tmp
g++ -std=c++20 -O3 -DNDEBUG -march=x86-64-v3 solver.cpp -o /build/solver
cp solve.sh /build/solve.sh
