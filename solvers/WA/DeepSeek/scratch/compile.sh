#!/bin/bash
set -euo pipefail
cp /src/solve.sh /build/solve.sh
chmod +x /build/solve.sh
g++ -O3 -std=c++20 -pipe -o /build/solve /src/main.cpp
