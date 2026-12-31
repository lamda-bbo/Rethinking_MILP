#!/bin/bash
set -euo pipefail
INPUT="$1"
OUTPUT="$2"
TOOL="${3:-dash}"
exec /build/solver "$INPUT" "$OUTPUT" "$TOOL"
