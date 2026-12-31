#!/bin/bash
set -euo pipefail
g++ -std=c++20 -O3 -DNDEBUG -fPIC -shared network.cpp -o /build/network.so
cp solve.sh solver.py units.py /build/
