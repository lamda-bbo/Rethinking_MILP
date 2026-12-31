#!/bin/bash
set -euo pipefail
exec /usr/local/optdev/python/bin/python3 /build/solver.py "$1" "$2" "$3"
