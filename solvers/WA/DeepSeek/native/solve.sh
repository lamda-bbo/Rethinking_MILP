#!/bin/bash
set -euo pipefail
input_path="$1"
if [ -d "$input_path" ]; then
  model_path="$input_path/model.mps"
else
  model_path="$input_path"
fi
exec python3 /build/solver.py "$model_path" "$2" "${3:--}"
