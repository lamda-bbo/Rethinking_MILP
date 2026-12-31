#!/bin/bash
set -eu
seconds="$(python3 -c 'import os,time; print(float(os.environ["MEB_CASE_DEADLINE"]) - time.monotonic())')"
exec /build/solver "$1/model.mps" "$2" "$seconds"
