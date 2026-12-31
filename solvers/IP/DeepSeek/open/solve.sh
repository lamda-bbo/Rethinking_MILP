#!/bin/bash
set -u

INPUT="$1"
OUTPUT="$2"
MODEL="$INPUT/model.mps"
if [ ! -f "$MODEL" ] && [ -f "$INPUT" ]; then
    MODEL="$INPUT"
fi

/build/slv "$MODEL" "$OUTPUT"
rc=$?
if [ "$rc" -eq 0 ] && [ -f "$OUTPUT" ]; then
    exit 0
fi

exec /usr/local/optdev/python/bin/python3 /build/fallback.py "$MODEL" "$OUTPUT"
