#!/bin/bash
set -eo pipefail
exec python3 -B /build/solver.py "$1" "$2" "${3:-}"
