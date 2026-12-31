#!/bin/bash
set -euo pipefail

mkdir -p /build
cp "$(dirname "$0")/solve.sh" /build/solve.sh
cp "$(dirname "$0")/solver.py" /build/solver.py
chmod +x /build/solve.sh /build/solver.py
