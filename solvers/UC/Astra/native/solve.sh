#!/bin/bash
set -euo pipefail
exec python3 -B -u /build/solver.py "$1/model.mps" "$2"
