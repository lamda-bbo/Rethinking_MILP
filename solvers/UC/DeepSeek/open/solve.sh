#!/bin/bash
set -euo pipefail
exec /usr/local/optdev/python/bin/python3 -B /build/solve.py "$1" "$2" "${3:-}"
