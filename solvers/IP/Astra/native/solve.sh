#!/bin/bash
set -eu
exec python3 -B /build/run.py "$1/model.mps" "$2"
