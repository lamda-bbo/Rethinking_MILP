#!/bin/bash
set -euo pipefail
export TMPDIR=/tmp
g++ -std=c++20 -O3 -DNDEBUG -march=x86-64-v3 -mtune=native main.cpp -o /build/balance
cp solve.sh fallback.py /build/
