#!/bin/bash
set -euo pipefail
exec /build/solver "$1/model.mps" "$2"
