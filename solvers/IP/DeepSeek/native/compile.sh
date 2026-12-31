#!/bin/bash
set -euo pipefail

cd /src
mkdir -p /build
g++ -O3 -std=c++17 -pipe /src/search.cpp -o /tmp/balanced_search
g++ -O3 -std=c++17 -pipe /src/attach_search.cpp -o /tmp/balanced_attach
g++ -O3 -std=c++17 -pipe /src/pool_opt.cpp -o /tmp/balanced_pool
cp /tmp/balanced_search /build/search
cp /tmp/balanced_attach /build/attach_search
cp /tmp/balanced_pool /build/pool_opt
cp /src/solver.py /build/solver.py
cp /src/solve.sh /build/solve.sh
chmod 755 /build/search /build/attach_search /build/pool_opt /build/solver.py /build/solve.sh
