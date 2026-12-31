#!/bin/bash
set -euo pipefail
exec python3 -B /build/solver.py "$1/model.mps" "$2"
