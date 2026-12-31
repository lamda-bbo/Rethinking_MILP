#!/bin/bash
set -euo pipefail

mkdir -p /build
g++ -O3 -std=c++20 -pipe -DNDEBUG /src/slv.cpp -o /build/slv
cp /src/solve.sh /build/solve.sh
cp /src/fallback.py /build/fallback.py
chmod 755 /build/slv /build/solve.sh /build/fallback.py
