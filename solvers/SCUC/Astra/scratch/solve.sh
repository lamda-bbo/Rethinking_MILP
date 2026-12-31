#!/bin/bash
set -eu
exec /build/commit "$1/model.mps" "$2"
