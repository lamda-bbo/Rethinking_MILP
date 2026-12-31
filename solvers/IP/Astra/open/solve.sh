#!/bin/bash
set -eu
if ! /build/balance "$1/model.mps" "$2"; then
    exec /usr/local/optdev/python/bin/python3 /build/fallback.py "$1/model.mps" "$2"
fi
