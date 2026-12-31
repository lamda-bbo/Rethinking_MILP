#!/bin/bash
set -euo pipefail
SRC_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
mkdir -p /build
cp "$SRC_DIR/solve.sh" "$SRC_DIR/solver.py" "$SRC_DIR/coarse_model.py" /build/
chmod 755 /build/solve.sh /build/solver.py
