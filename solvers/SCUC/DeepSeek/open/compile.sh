#!/bin/bash
set -euo pipefail
mkdir -p /build
cp /src/solve.sh /src/solver.py /build/
chmod +x /build/solve.sh
