#!/bin/bash
set -e
mkdir -p /build
g++ -O3 -std=c++17 -DNDEBUG -o /build/ic_solver /src/solver.cpp
cp /src/solve.sh /build/solve.sh
chmod +x /build/ic_solver /build/solve.sh
