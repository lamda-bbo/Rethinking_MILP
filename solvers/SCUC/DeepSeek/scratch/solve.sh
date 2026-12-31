#!/bin/bash
set -e
exec /build/ic_solver "$1/model.mps" "$2" "$3"
