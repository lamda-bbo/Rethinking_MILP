#!/bin/bash
set -euo pipefail
cd /src
g++ -O3 -std=c++20 -pipe -o /tmp/solver /src/solver.cpp
install -m 0755 /tmp/solver /build/solver
install -m 0755 /src/solve.sh /build/solve.sh
