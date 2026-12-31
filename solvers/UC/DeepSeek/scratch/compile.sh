#!/bin/bash
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
mkdir -p /build
g++ -O3 -std=c++17 -pthread "$SCRIPT_DIR/main.cpp" -o /build/solver
cp "$SCRIPT_DIR/solve.sh" /build/solve.sh
chmod +x /build/solve.sh /build/solver
