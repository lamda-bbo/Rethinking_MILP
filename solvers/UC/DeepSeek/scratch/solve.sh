#!/bin/bash
set -euo pipefail
INPUT="$1"
OUTPUT="$2"
TOOL="${3:--}"
SOLVER="${SOLVER_BIN:-/build/solver}"
budget="${SOLVER_BUDGET:-1150}"
tmpdir="$(pwd)/scuc_$$"
mkdir -p "$tmpdir"
out0="$tmpdir/run0.json"
out1="$tmpdir/run1.json"
SOLVER_BUDGET="$budget" PIPE_CFG=0 WRITE_SCORE=1 "$SOLVER" "$INPUT" "$out0" "$TOOL" >"$tmpdir/stdout0.txt" 2>"$tmpdir/log0.txt" &
p0=$!
SOLVER_BUDGET="$budget" PIPE_CFG=1 WRITE_SCORE=1 "$SOLVER" "$INPUT" "$out1" "$TOOL" >"$tmpdir/stdout1.txt" 2>"$tmpdir/log1.txt" &
p1=$!
rc0=0
rc1=0
wait "$p0" || rc0=$?
wait "$p1" || rc1=$?
have0=0
have1=0
if [[ -s "$out0" && -s "$out0.score" ]]; then have0=1; fi
if [[ -s "$out1" && -s "$out1.score" ]]; then have1=1; fi
best=""
if (( have0 && have1 )); then
    s0="$(cat "$out0.score")"
    s1="$(cat "$out1.score")"
    best="$(awk -v a="$s0" -v b="$s1" -v pa="$out0" -v pb="$out1" 'BEGIN { if (a+0 <= b+0) print pa; else print pb }')"
elif (( have0 )); then
    best="$out0"
elif (( have1 )); then
    best="$out1"
fi
if [[ -z "$best" ]]; then exit 1; fi
tmp_out="${OUTPUT}.tmp.$$"
cp "$best" "$tmp_out"
mv -f "$tmp_out" "$OUTPUT"
